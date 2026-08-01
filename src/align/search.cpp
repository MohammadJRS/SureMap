#include "search.h"

#include <algorithm>
#include <cstdlib>

#include "dna.h"
#include "fm_search.h"
#include "row_cache.h"

namespace {

bool bottomUpMapping(bwtNode curMap, std::vector<pInterval>& path, int idxPath, int preLeftToRight,
                     int tIdx);

/**
 * A complete alignment of the whole read reached the root of the recursion.
 * Turn the surviving BWT interval into individual genome positions, dropping
 * any that duplicate a hit we already have (keeping the better one).
 */
bool processResult(bwtNode& curMap, int tIdx, int preLeftToRight) {
	ThreadState& ts = threads[tIdx];
	if (preLeftToRight == 1) {
		puu nx = toForwardInterval(tIdx);
		curMap.first = nx.first, curMap.second = nx.second;
	}
	for (long long bwtIdx = curMap.first; bwtIdx <= (long long)curMap.second; bwtIdx++) {
		bwtNode newCurMap = curMap;
		newCurMap.first = newCurMap.second = bwtIdx;
		newCurMap.refRow = fmIdx.locateRow(newCurMap.first);
		bool valid = true;
		for (int i = 0; i < ts.hitCount; i++) {
			if (llabs((long long)ts.hits[i].refRow - (long long)newCurMap.refRow) <=
			    (long long)ts.read.length()) {
				if (newCurMap.acceptedValue >= ts.hits[i].acceptedValue) {
					valid = false;
					break;
				}
				std::swap(ts.hits[ts.hitCount - 1], ts.hits[i]);
				ts.hits.pop_back();
				ts.hitCount--;
				i--;
			}
		}
		if (!valid)
			continue;
		newCurMap.flag = (ts.direction == 0) ? 0 : 16;
		ts.hits.push_back(newCurMap);
		ts.hitCount++;
		if (ts.uniqueOption && ts.hitCount > 1) {
			ts.forceStop = true;
			ts.hitCount = 0;
			return true;
		}
		if (ts.hitCount >= ts.maxReport)
			return true;
	}
	return false;
}

/**
 * Mismatch-only extension (`-g` off): no DP row is needed, just a running
 * mismatch count.
 */
bool dfsMismatch(bwtNode curMap, int leftIdx, int rightIdx, int curRow, int tIdx, int curError,
                 int maxEditDistance, int leftToRight, const BWT& fm, std::vector<pInterval>& path,
                 int idxPath, int DArray[], int lastAc, int lower, bool isChecked) {
	ThreadState& ts = threads[tIdx];
	int mask = path[idxPath].first.mask;
	int cm = curError;
	if (ts.failedTry[mask][pii(curRow, cm)] >= ts.maxFailedTries && ts.failedDepth(mask, curRow) < cm)
		return false;
	if (ts.hitCount >= ts.maxReport)
		return false;

	int len = (rightIdx - leftIdx + 1);
	int nextRowNum = curRow + 1;
	MismatchStep nxState[10];
	if (curMap.first > curMap.second || fm.bwt.charAt(curMap.first) == 0)
		return false;
	char on = (curMap.first == curMap.second) ? fm.remap[fm.bwt.charAt(curMap.first)] : -1;
	int lch = 1, rch = totChar - 1;
	if (on != -1)
		lch = rch = on;
	for (int nextChar = lch; nextChar <= rch; nextChar++) {
		if (fm.remap_reverse[nextChar] == 'n')
			continue;
		puu nxInterval = nextInterval(curMap, fm, nextChar);
		if (nxInterval.first > nxInterval.second)
			continue;
		int col = nextRowNum;
		nxState[nextChar].nxInterval = nxInterval;
		int ref = curError + 1;
		if (leftToRight == 1)
			ref = std::min(((nextChar == fm.remap[(uint8_t)ts.read[leftIdx + col - 1]]) ? 0 : 1) + curError, ref);
		else
			ref = std::min(((nextChar == fm.remap[(uint8_t)ts.read[rightIdx - col + 1]]) ? 0 : 1) + curError, ref);
		if (ref <= maxEditDistance) {
			nxState[nextChar].valid = true;
			nxState[nextChar].error = ref;
			if (col == len)
				nxState[nextChar].acceptedValue = ref;
		}
	}
	if (on == -1) {
		lch = 1, rch = totChar - 1;
	}
	for (int nextChar = lch; nextChar <= rch; nextChar++) {
		if (!nxState[nextChar].valid)
			continue;
		if (nxState[nextChar].acceptedValue != -1 && nxState[nextChar].acceptedValue > lower) {
			if (leftToRight)
				ts.extension[ts.extRight++] = fm.remap_reverse[nextChar];
			else
				ts.extension[--ts.extLeft] = fm.remap_reverse[nextChar];

			bwtNode nextMap = curMap;
			nextMap.first = nxState[nextChar].nxInterval.first;
			nextMap.second = nxState[nextChar].nxInterval.second;
			nextMap.len++;
			nextMap.acceptedValue = nxState[nextChar].acceptedValue;
			bool nx = bottomUpMapping(nextMap, path, idxPath - 1, leftToRight, tIdx);
			if (leftToRight)
				ts.extRight--;
			else
				ts.extLeft++;
			if (nx)
				return true;
		}
		{
			if (nxState[nextChar].acceptedValue != -1)
				continue;
			if (leftToRight)
				ts.extension[ts.extRight++] = fm.remap_reverse[nextChar];
			else
				ts.extension[--ts.extLeft] = fm.remap_reverse[nextChar];
			bwtNode nextMap = curMap;
			nextMap.first = nxState[nextChar].nxInterval.first;
			nextMap.second = nxState[nextChar].nxInterval.second;
			nextMap.len++;
			bool nx = dfsMismatch(nextMap, leftIdx, rightIdx, nextRowNum, tIdx,
			                      nxState[nextChar].error, maxEditDistance, leftToRight, fm, path,
			                      idxPath, DArray,
			                      (nxState[nextChar].acceptedValue == -1) ? lastAc
			                                                             : nxState[nextChar].acceptedValue,
			                      lower, isChecked);
			if (leftToRight)
				ts.extRight--;
			else
				ts.extLeft++;
			if (nx)
				return true;
		}
	}
	return false;
}

/**
 * Gapped extension with an unpacked DP row.  Used when the edit budget is too
 * large for a row to be packed into PackedRow (and therefore too large for the
 * row cache to help).
 */
bool dfsGapWide(bwtNode curMap, int leftIdx, int rightIdx, int curRow, int tIdx,
                std::vector<unsigned short>& curRowDp, int maxEditDistance, int leftToRight,
                const BWT& fm, std::vector<pInterval>& path, int idxPath, int DArray[], int lastAc,
                int lower, bool isChecked) {
	ThreadState& ts = threads[tIdx];
	int mask = path[idxPath].first.mask;
	int cm = curRowDp[maxEditDistance];
	if (ts.hitCount >= ts.maxReport)
		return true;
	int nextRowNum = curRow + 1;
	int len = rightIdx - leftIdx + 1;
	DpStepWide nxState[6];
	for (int i = 0; i < totChar; i++)
		nxState[i] = DpStepWide(maxEditDistance);
	char on = (curMap.first == curMap.second) ? fm.remap[fm.bwt.charAt(curMap.first)] : -1;
	if (on == 0)
		return false;
	int lch = 1, rch = totChar - 1;
	if (on != -1)
		lch = rch = on;
	for (int nextChar = lch; nextChar <= rch; nextChar++) {
		if (fm.remap_reverse[nextChar] == 'n')
			continue;
		puu nxInterval = nextInterval(curMap, fm, nextChar);
		if (nxInterval.first > nxInterval.second)
			continue;
		nxState[nextChar].nxInterval = nxInterval;
		int minAcVal = maxEditDistance + 1;
		for (int k = 0; k < 2 * maxEditDistance + 1; k++) {
			int col = nextRowNum + (k - maxEditDistance);
			unsigned short& ref = nxState[nextChar].nextRowDp[k];
			ref = maxEditDistance + 1;
			if (col >= 0 && col <= len) {
				if (k > 0)
					ref = std::min((unsigned short)(1 + nxState[nextChar].nextRowDp[k - 1]), ref);
				if (k < (int)curRowDp.size() && col > 0) {
					if (leftToRight == 1)
						ref = std::min((unsigned short)(((nextChar == fm.remap[(uint8_t)ts.read[leftIdx + col - 1]]) ? 0 : 1) + curRowDp[k]), ref);
					else
						ref = std::min((unsigned short)(((nextChar == fm.remap[(uint8_t)ts.read[rightIdx - col + 1]]) ? 0 : 1) + curRowDp[k]), ref);
				}
				if (k + 1 < (int)curRowDp.size())
					ref = std::min((unsigned short)(1 + curRowDp[k + 1]), ref);
				if (col < len)
					minAcVal = std::min(minAcVal, ref + DArray[len - col - 1]);
				else
					minAcVal = std::min(minAcVal, (int)ref);
				if (col == len && ref <= maxEditDistance)
					nxState[nextChar].acceptedValue = ref;
			}
		}
		nxState[nextChar].valid = minAcVal <= maxEditDistance;
	}
	if (on == -1) {
		lch = 0, rch = totChar - 1;
	}
	int preVal = ts.hitCount;
	bool cn = false;
	bool shTry = false;
	for (int nextChar = lch; nextChar <= rch; nextChar++) {
		if (!nxState[nextChar].valid)
			continue;
		cn = true;
		bwtNode nextMap = curMap;
		nextMap.first = nxState[nextChar].nxInterval.first;
		nextMap.second = nxState[nextChar].nxInterval.second;
		nextMap.acceptedValue = nxState[nextChar].acceptedValue;
		nextMap.len++;
		bool cc = true;
		if (nxState[nextChar].acceptedValue != -1 && nxState[nextChar].acceptedValue >= lastAc)
			shTry = true;
		if (nxState[nextChar].acceptedValue != -1 && nxState[nextChar].acceptedValue > lastAc)
			cc = false;
		if (leftToRight)
			ts.extension[ts.extRight++] = fm.remap_reverse[nextChar];
		else
			ts.extension[--ts.extLeft] = fm.remap_reverse[nextChar];

		bool nx = dfsGapWide(nextMap, leftIdx, rightIdx, nextRowNum, tIdx,
		                     nxState[nextChar].nextRowDp, maxEditDistance, leftToRight, fm, path,
		                     idxPath, DArray,
		                     (nxState[nextChar].acceptedValue == -1) ? lastAc
		                                                            : nxState[nextChar].acceptedValue,
		                     lower, cc);
		if (nx)
			return true;
		if (leftToRight)
			ts.extRight--;
		else
			ts.extLeft++;
	}
	if (isChecked && (shTry || !cn) && curMap.acceptedValue != -1 &&
	    curMap.acceptedValue <= maxEditDistance && curMap.acceptedValue > lower) {
		bwtNode nextMap = curMap;
		if (bottomUpMapping(nextMap, path, idxPath - 1, leftToRight, tIdx))
			return true;
	}
	if (ts.hitCount <= preVal) {
		ts.failedDepth(mask, curRow) = std::min(ts.failedDepth(mask, curRow), cm);
		ts.failedTry[mask][pii(curRow, cm)]++;
	}
	return false;
}

/**
 * Gapped extension with a packed DP row, memoised through the row cache.
 * This is the path the short and hard algorithms actually run on.
 */
bool dfsGap(bwtNode curMap, int leftIdx, int rightIdx, int curRow, int tIdx, PackedRow& dpRow,
            int maxEditDistance, int leftToRight, const BWT& fm, std::vector<pInterval>& path,
            int idxPath, int DArray[], int lastAc, int lower, bool isChecked) {
	ThreadState& ts = threads[tIdx];
	int mask = path[idxPath].first.mask;

	// Give up on this subtree if any ancestor has already been searched more
	// times than its budget without producing a hit.
	int tmask = mask;
	std::vector<int> ups;
	while (tmask) {
		ups.push_back(tmask);
		tmask /= 2;
	}
	std::reverse(ups.begin(), ups.end());
	for (size_t i = 1; i < ups.size(); i++)
		if (ts.searchAttempts[ups[i]] > (unsigned int)(((int)i / 2 + searchBudgetBase) * searchBudgetScale))
			return false;

	if (ts.hitCount >= ts.maxReport)
		return true;
	int nextRowNum = curRow + 1;
	int len = rightIdx - leftIdx + 1;
	DpStep nxState[6];
	char on = (curMap.first == curMap.second) ? fm.remap[fm.bwt.charAt(curMap.first)] : -1;
	if (on == 0)
		return false;
	int lch = 1, rch = totChar - 1;
	if (on != -1)
		lch = rch = on;
	int mid = (leftToRight) ? (leftIdx + nextRowNum - 1) : (rightIdx - nextRowNum + 1);
	for (int nextChar = lch; nextChar <= rch; nextChar++) {
		if (fm.remap_reverse[nextChar] == 'n' || nextChar == 0)
			continue;
		puu nxInterval = nextInterval(curMap, fm, nextChar);
		if (nxInterval.first > nxInterval.second)
			continue;
		nxState[nextChar].nxInterval = nxInterval;
		const unsigned long long step = RowCache::stepKey(mask, mid, nextChar);
		RowCacheEntry& slot = ts.cache.slotFor(dpRow.hashCode, step);

		if (!ts.cache.holds(slot, dpRow.hashCode, step, maxEditDistance)) {
			std::vector<unsigned short> curRowDp = dpRow.getRow(maxEditDistance);
			std::vector<unsigned short> nextRowDp(2 * maxEditDistance + 1, maxEditDistance + 1);
			int minAcVal = maxEditDistance + 1;
			for (int k = 0; k < 2 * maxEditDistance + 1; k++) {
				int col = nextRowNum + (k - maxEditDistance);
				unsigned short& ref = nextRowDp[k];
				ref = std::min((unsigned short)(maxEditDistance + 1), (unsigned short)(1 + curRowDp[k]));
				if (k > 0)
					ref = std::min((unsigned short)(1 + nextRowDp[k - 1]), ref);
				int rIdx = (leftToRight) ? (leftIdx + col - 1) : (rightIdx - col + 1);
				if (rIdx >= leftIdx && rIdx <= rightIdx)
					ref = std::min((unsigned short)(((nextChar == fm.remap[(uint8_t)ts.read[rIdx]]) ? 0 : 1) + curRowDp[k]), ref);
				if (k + 1 < (int)curRowDp.size())
					ref = std::min((unsigned short)(1 + curRowDp[k + 1]), ref);
				minAcVal = std::min(minAcVal, (int)ref);
				if (col == len && ref <= maxEditDistance)
					nxState[nextChar].acceptedValue = ref;
			}

			ts.cache.fill(slot, dpRow.hashCode, step, maxEditDistance,
			              PackedRow(nextRowDp, maxEditDistance), minAcVal <= maxEditDistance);
		}
		if (!slot.valid)
			continue;
		nxState[nextChar].valid = true;
		nxState[nextChar].nextRowDp = slot.to;
		if (abs(len - nextRowNum) <= maxEditDistance) {
			int val = slot.to.getCell(len - nextRowNum + maxEditDistance);
			if (val <= maxEditDistance)
				nxState[nextChar].acceptedValue = val;
		}
	}
	if (on == -1) {
		lch = 1, rch = totChar - 1;
	}
	bool cn = false;
	bool shTry = false;
	for (int nextChar = lch; nextChar <= rch; nextChar++) {
		if (!nxState[nextChar].valid)
			continue;
		cn = true;
		bwtNode nextMap = curMap;
		nextMap.first = nxState[nextChar].nxInterval.first;
		nextMap.second = nxState[nextChar].nxInterval.second;
		nextMap.acceptedValue = nxState[nextChar].acceptedValue;
		nextMap.len++;
		bool cc = true;
		if (nxState[nextChar].acceptedValue != -1 && nxState[nextChar].acceptedValue >= lastAc)
			shTry = true;
		if (nxState[nextChar].acceptedValue != -1 && nxState[nextChar].acceptedValue > lastAc)
			cc = false;
		if (leftToRight)
			ts.extension[ts.extRight++] = fm.remap_reverse[nextChar];
		else
			ts.extension[--ts.extLeft] = fm.remap_reverse[nextChar];
		bool nx = dfsGap(nextMap, leftIdx, rightIdx, nextRowNum, tIdx, nxState[nextChar].nextRowDp,
		                 maxEditDistance, leftToRight, fm, path, idxPath, DArray,
		                 (nxState[nextChar].acceptedValue == -1) ? lastAc
		                                                        : nxState[nextChar].acceptedValue,
		                 lower, cc);
		if (leftToRight)
			ts.extRight--;
		else
			ts.extLeft++;
		if (nx)
			return true;
	}
	if (isChecked && (shTry || !cn) && curMap.acceptedValue != -1 &&
	    curMap.acceptedValue <= maxEditDistance && curMap.acceptedValue > lower) {
		bwtNode nextMap = curMap;
		if (bottomUpMapping(nextMap, path, idxPath - 1, leftToRight, tIdx))
			return true;
	}
	return false;
}

/**
 * Merge step: `curMap` matched everything below `idxPath` in the recursion
 * tree, so extend it over the sibling segment recorded at path[idxPath].
 */
bool bottomUpMapping(bwtNode curMap, std::vector<pInterval>& path, int idxPath, int preLeftToRight,
                     int tIdx) {
	ThreadState& ts = threads[tIdx];
	if (ts.hitCount >= ts.maxReport)
		return false;
	if (idxPath == -1)
		return processResult(curMap, tIdx, preLeftToRight);

	const intervalNode& target = path[idxPath].second;
	int curLeftToRight = (path[idxPath].first.left < target.left) ? 1 : 0;
	if (curLeftToRight == 1 && preLeftToRight == 0) {
		puu nx = toReverseInterval(tIdx);
		curMap.first = nx.first, curMap.second = nx.second;
	}
	if (curLeftToRight == 0 && preLeftToRight == 1) {
		puu nx = toForwardInterval(tIdx);
		curMap.first = nx.first, curMap.second = nx.second;
	}
	int curMask = path[idxPath].first.mask;
	int edit = target.editDistance;
	int len = target.right - target.left + 1;
	std::vector<int> dArray(len);
	if (curLeftToRight == 1)
		buildDArray(target.left, target.right, target.left, 1, tIdx, &dArray[0], revIdx, edit);
	else
		buildDArray(target.left, target.right, target.right, -1, tIdx, &dArray[0], fmIdx, edit);

	if (dArray[len - 1] > edit)
		return false;

	bool nx = false;
	int prePtVal = ts.hitCount;
	if (ts.gap) {
		std::vector<unsigned short> root(2 * edit + 1, edit + 1);
		for (int i = edit; i < (int)root.size(); i++)
			root[i] = std::min(edit + 1, abs(i - edit) + curMap.acceptedValue);
		// Left extensions must cost strictly more than half the budget: anything
		// cheaper was already produced by the mirrored right extension.
		int lower = (curLeftToRight == 0) ? (curMap.acceptedValue + edit / 2) : -1;
		curMap.acceptedValue = -1;

		if (edit <= MAX_PACKED_EDIT) {
			PackedRow tmp(root, edit);
			nx = dfsGap(curMap, target.left, target.right, 0, tIdx, tmp, edit, curLeftToRight,
			            (curLeftToRight == 1) ? revIdx : fmIdx, path, idxPath, &dArray[0], edit + 10,
			            lower, false);
		} else {
			nx = dfsGapWide(curMap, target.left, target.right, 0, tIdx, root, edit, curLeftToRight,
			                (curLeftToRight == 1) ? revIdx : fmIdx, path, idxPath, &dArray[0],
			                edit + 10, lower, false);
		}
	} else {
		nx = dfsMismatch(curMap, target.left, target.right, 0, tIdx, curMap.acceptedValue, edit,
		                 curLeftToRight, (curLeftToRight == 1) ? revIdx : fmIdx, path, idxPath,
		                 &dArray[0], edit + 10,
		                 (curLeftToRight == 0) ? (curMap.acceptedValue + edit / 2) : -1, false);
	}
	if (ts.hitCount == prePtVal)
		ts.searchAttempts[curMask]++;
	return nx;
}

}  // namespace

void resetExtensionBuffers(int tIdx) {
	threads[tIdx].extLeft = threads[tIdx].extRight = 2 * MAX_READ_LEN;
}

bool topDownMapping(int leftIdx, int rightIdx, int editDistance, int leftToRight, int tIdx,
                    std::vector<pInterval> path, int curMask) {
	ThreadState& ts = threads[tIdx];
	int mid = (leftIdx + rightIdx) / 2;
	int minEditLeft = minEditBound(leftIdx, mid, tIdx);
	int minEditRight = minEditBound(mid + 1, rightIdx, tIdx);
	int minEditAll = minEditBound(leftIdx, rightIdx, tIdx);
	if (editDistance < minEditAll)
		return false;
	if (editDistance > EXACT_MATCH_EDIT) {
		// Either the left half fits in half the budget ...
		{
			intervalNode left(leftIdx, mid, editDistance / 2, 1, curMask * 2);
			intervalNode right(mid + 1, rightIdx, editDistance, 0, 0);
			path.push_back(pInterval(left, right));
			if (editDistance / 2 >= minEditLeft) {
				if (topDownMapping(left.left, left.right, left.editDistance, left.leftToRight, tIdx,
				                   path, curMask * 2))
					return true;
			}
		}
		path.pop_back();
		// ... or the right half does.
		{
			intervalNode left(leftIdx, mid, editDistance, 1, 0);
			intervalNode right(mid + 1, rightIdx, editDistance / 2, 0, curMask * 2 + 1);
			path.push_back(pInterval(right, left));
			if (editDistance / 2 >= minEditRight) {
				if (topDownMapping(right.left, right.right, right.editDistance, right.leftToRight,
				                   tIdx, path, curMask * 2 + 1))
					return true;
			}
		}
		return false;
	}

	ts.seeds.clear();
	std::string q = ts.read.substr(leftIdx, rightIdx - leftIdx + 1);
	if (leftToRight == 1)
		collectExactSeeds(q, false, tIdx, revIdx);
	else
		collectExactSeeds(q, true, tIdx, fmIdx);
	for (size_t i = 0; i < ts.seeds.size(); i++) {
		for (int j = leftIdx; j <= rightIdx; j++)
			ts.extension[ts.extRight++] = ts.read[j];
		if (bottomUpMapping(ts.seeds[i], path, path.size() - 1, leftToRight, tIdx))
			return true;
		ts.extLeft = ts.extRight = 2 * MAX_READ_LEN;
	}
	return false;
}

namespace {

bool byAcceptedValue(const bwtNode& a, const bwtNode& b) {
	return a.acceptedValue < b.acceptedValue;
}

}  // namespace

std::vector<mappingInfo> getAllMapping(int tIdx, readMappingInfo& rm) {
	ThreadState& ts = threads[tIdx];
	ts.maxReport = rm.maxReport;
	ts.bestOne = rm.bestOne;
	ts.maxDiffMismatch = rm.maxDiffMismatch;
	ts.maxDiffEdit = rm.maxDiffEdit;
	ts.gap = rm.gap;
	ts.uniqueOption = rm.uniqueOption;
	ts.noisePercent = rm.noisePercent;

	std::vector<mappingInfo> ret;
	ts.cache.beginRead();
	ts.forceStop = false;
	std::string qual = rm.qual;
	for (size_t j = 0; j < rm.read.length(); j++) {
		char c = rm.read[j];
		if (c != 'a' && c != 'c' && c != 'g' && c != 't')
			rm.read[j] = 'a';
	}
	std::string curRead = rm.read;
	std::string curReadRev = reverseComplement(rm.read);
	std::string curName = rm.readName;
	ts.read = rm.read;
	std::vector<pInterval> path;
	ts.hitCount = 0;
	ts.hits.clear();
	int allowedEdit = 0;
	const size_t attemptsUsed = std::min(rm.read.length() * 4 + 1, ts.searchAttempts.size());
	for (size_t j = 0; j < attemptsUsed; j++)
		ts.searchAttempts[j] = 0;
	if (ts.noisePercent >= 0) {
		ts.noisePercent = std::min(ts.noisePercent, 0.2);
		allowedEdit = (int)((double)rm.read.length() * ts.noisePercent);
	} else if (ts.maxDiffEdit >= 0) {
		allowedEdit = ts.maxDiffEdit;
	} else {
		allowedEdit = 1;
	}

	resetExtensionBuffers(tIdx);
	ts.direction = 0;
	topDownMapping(0, rm.read.length() - 1, allowedEdit, 1, tIdx, path, 1);
	if (ts.hitCount < ts.maxReport && !ts.forceStop) {
		ts.direction = 1;
		for (size_t j = 0; j < attemptsUsed; j++)
			ts.searchAttempts[j] = 0;
		path.clear();
		ts.read = reverseComplement(ts.read);
		// the two strands reuse the same recursion-tree node ids, so the cache
		// must not carry entries across the strand switch
		ts.cache.beginRead();
		resetExtensionBuffers(tIdx);
		topDownMapping(0, rm.read.length() - 1, allowedEdit, 1, tIdx, path, 1);
		ts.read = reverseComplement(ts.read);
	}
	if (ts.forceStop)
		ts.hitCount = 0;

	if (ts.hitCount == 0) {
		ret.push_back(mappingInfo(curName, curRead, 0, 0, 0, 4, qual));
	} else if (ts.bestOne) {
		std::sort(ts.hits.begin(), ts.hits.end(), byAcceptedValue);
		for (size_t i = 0; i < ts.hits.size(); i++)
			if (ts.hits[i].acceptedValue <= 7 && ts.hits[i].acceptedValue >= 5)
				ret.push_back(mappingInfo(curName, (ts.hits[i].flag == 0) ? curRead : curReadRev,
				                          fmIdx.locateRow(ts.hits[i].first), ts.hits[i].len,
				                          ts.hits[i].acceptedValue, ts.hits[i].flag, qual));
	} else {
		for (int i = 0; i < ts.hitCount; i++)
			for (uint32_t j = ts.hits[i].first;
			     j <= std::min(ts.hits[i].first + ts.maxReport - 1, ts.hits[i].second); j++)
				ret.push_back(mappingInfo(curName, (ts.hits[i].flag == 0) ? curRead : curReadRev,
				                          fmIdx.locateRow(j), ts.hits[i].len,
				                          ts.hits[i].acceptedValue, ts.hits[i].flag, qual));
	}
	return ret;
}
