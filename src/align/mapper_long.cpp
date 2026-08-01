#include <algorithm>
#include <cstdlib>

#include "cigar.h"
#include "dna.h"
#include "mappers.h"
#include "search.h"

namespace {

/**
 * Approximate global alignment of a long read anchored at `appPos`.
 *
 * Optimal DP over a 10kb+ read is far too slow, so the read is cut into
 * fragments of `segLen` and aligned one at a time, each starting where the
 * previous one ended.  The fragment boundaries end up slightly off, so a second
 * pass re-aligns a `2 * repairLen` window straddling every boundary and splices
 * the correction back in.
 *
 * Returns (number of edits in the final alignment, start position on the genome)
 * and leaves the tokenised CIGAR in `repairCigar`.
 */
pll longReadAlignment(long long appPos, std::string& mos, int FLAG, std::string& rev, int segLen,
                      int repairLen, int tIdx, std::string& repairCigar) {
	const long long tol = (opt.longReadNoise * (long long)mos.length()) / 100;
	// appSt may go negative near the start of the genome; buildCigar clamps it.
	long long appSt = appPos - tol;

	long long preR = -1;
	long long realPos = -1;
	std::string finCig;
	std::string realRead = (FLAG == 0) ? mos : rev;

	std::vector<pll> segs;
	for (int startPos = 0; startPos < (int)realRead.length(); startPos += segLen) {
		int endPos = std::min((int)realRead.length(), startPos + segLen);
		if (startPos)
			segs.push_back(pll(std::max(0, startPos - repairLen),
			                   std::min(startPos + repairLen, (int)realRead.length() - 1)));
		std::string curSubRead = realRead.substr(startPos, endPos - startPos);
		long long L = (startPos == 0) ? appSt : preR;
		long long R = L + 4 * (endPos - startPos + 2) / 3;
		if (startPos == 0)
			R += tol;
		psu curCig = buildCigar(appPos, curSubRead, tol, tIdx, L, R, startPos == 0);
		if (startPos == 0)
			realPos = L + curCig.second;
		finCig += curCig.first;
		preR = L + cigarRefLen(curCig.first);
		if (startPos == 0)
			preR += curCig.second;
	}
	if (realPos == -1 || realPos >= (long long)Ref.sz)
		return pll(realRead.length(), 0);

	std::string tokCig = tokenizeCigar(finCig);
	size_t segPtr = 0;
	size_t cigPtr = 0;
	long long readPos = 0;
	long long refPos = realPos;
	while (readPos < (long long)realRead.length()) {
		if (segPtr < segs.size() && readPos == segs[segPtr].first) {
			long long lRef = refPos;
			while (readPos <= segs[segPtr].second) {
				char ch = tokCig[cigPtr++];
				if (ch == 'M')
					readPos++, refPos++;
				else if (ch == 'D')
					refPos++;
				else if (ch == 'I')
					readPos++;
			}
			long long rRef = refPos;
			std::string sread =
			    realRead.substr(segs[segPtr].first, segs[segPtr].second - segs[segPtr].first + 1);
			std::string curCig = buildCigar(0, sread, 0, tIdx, lRef, rRef, false, false).first;
			repairCigar += tokenizeCigar(curCig);
			segPtr++;
			continue;
		}
		char ch = tokCig[cigPtr++];
		repairCigar += ch;
		if (ch == 'M')
			readPos++, refPos++;
		else if (ch == 'D')
			refPos++;
		else if (ch == 'I')
			readPos++;
	}

	readPos = 0;
	refPos = realPos;
	int mpError = 0;
	for (size_t i = 0; i < repairCigar.length(); i++) {
		char ch = repairCigar[i];
		if (ch == 'M') {
			if (realRead[readPos] != (char)Ref.charAt(refPos))
				mpError++;
			readPos++, refPos++;
		} else if (ch == 'D')
			refPos++, mpError++;
		else if (ch == 'I')
			readPos++, mpError++;
	}
	return pll(mpError, realPos);
}

}  // namespace

void longReadsMapping(int tIdx, readMappingInfo& rm, int ii) {
	ThreadState& ts = threads[tIdx];
	std::string whole = rm.read;
	std::string mos = rm.read;
	std::string rev = reverseComplement(rm.read);

	if (whole.length() + (4 * whole.length() + 9) / 10 >= MAX_READ_LEN) {
		mappingInfo mi(batch.name[ii], batch.seq[ii], 0, 0, 0, 4, batch.qual[ii]);
		mi.order = ii;
		ts.results.push_back(mi);
		return;
	}

	const int partSize = 20;   // seed length
	const int step = 1;        // seeds are taken at every offset
	const int minMatched = 2;  // two agreeing neighbours, i.e. three seeds in a row
	const int segLen = opt.fragLen;
	const int repairLen = segLen / 2;

	ts.noisePercent = -1;
	ts.maxReport = 3;
	ts.uniqueOption = 0;
	ts.gap = 1;
	ts.maxDiffEdit = 1;
	ts.maxFailedTries = 1000;
	searchBudgetBase = 1000, searchBudgetScale = 1000;

	std::vector<int> startPos;
	for (int i = 0; i + partSize <= (int)batch.seq[ii].length(); i += step)
		startPos.push_back(i);
	std::random_shuffle(startPos.begin(), startPos.end());

	std::vector<mappingInfo> curMapping;
	long long appPos = -1;
	int FLAG = 0;
	const int maxCheck = 3000000;
	int curCheck = 0;
	int Lidx = 0, Ridx = 0;

	for (size_t i = 0; i < startPos.size() && appPos == -1 && curCheck < maxCheck; i++) {
		std::string subRead, subQc;
		curCheck++;
		for (int j = startPos[i]; j < startPos[i] + partSize; j++)
			subRead += batch.seq[ii][j], subQc += batch.qual[ii][j];
		readMappingInfo seed(subRead, subQc, "11", ts.maxReport, 0, 0, ts.maxDiffEdit, ts.gap,
		                     ts.uniqueOption, -1);
		std::vector<mappingInfo> A = getAllMapping(tIdx, seed);
		for (size_t j = 0; j < A.size(); j++) {
			if (A[j].flag & 4)
				continue;
			A[j].startPos = startPos[i];
			int cnt = 0;
			int lidx = 1000000000, ridx = 0;
			for (size_t k = 0; k < curMapping.size(); k++) {
				if (curMapping[k].flag == A[j].flag &&
				    llabs((long long)A[j].refPos - (long long)curMapping[k].refPos) <=
				        (13 * (long long)batch.seq[ii].length()) / 10 &&
				    abs(A[j].startPos - curMapping[k].startPos) >= partSize) {
					long long m1 = llabs((long long)A[j].refPos - (long long)curMapping[k].refPos);
					long long m2 = abs(A[j].startPos - curMapping[k].startPos);
					// Seeds agree when their spacing on the read and on the
					// genome match to within 40%.
					if (m1 >= 2 * partSize && m2 >= 2 * partSize &&
					    (double)std::max(m1, m2) / (double)std::min(m1, m2) <= 1.4) {
						cnt++;
						lidx = std::min(lidx, std::min(A[j].startPos, curMapping[k].startPos));
						ridx = std::max(ridx, std::max(A[j].startPos, curMapping[k].startPos) + partSize);
						if (cnt >= minMatched)
							break;
					}
				}
			}
			if (cnt >= minMatched) {
				Lidx = lidx;
				Ridx = ridx;
				FLAG = A[j].flag;
				if (FLAG == 0)
					appPos = std::max(0LL, (long long)(A[j].refPos - startPos[i]));
				else
					appPos = std::max(
					    0LL, (long long)(A[j].refPos - (batch.seq[ii].length() - startPos[i])));
			}
		}
		for (size_t j = 0; j < A.size(); j++)
			curMapping.push_back(A[j]);
	}

	if (appPos == -1) {
		mappingInfo mi(batch.name[ii], batch.seq[ii], 0, 0, 0, 4, batch.qual[ii]);
		mi.order = ii;
		ts.results.push_back(mi);
		return;
	}

	std::string repairCigar;
	std::string realRead = (FLAG == 0) ? mos : rev;
	pll alg = longReadAlignment(appPos, mos, FLAG, rev, segLen, repairLen, tIdx, repairCigar);
	if (alg.first <= 0.3 * realRead.length()) {
		mappingInfo mps(batch.name[ii], realRead, appPos, batch.seq[ii].length(), -1, FLAG,
		                batch.qual[ii]);
		mps.refPos = alg.second;
		mps.cigar.first = packCigar(repairCigar);
		mps.order = ii;
		ts.results.push_back(mps);
		ts.hitCount = 1;
		ts.mappedReads++;
		return;
	}

	// The read as a whole did not align: retry over just the stretch the seeds
	// agreed on, and soft-clip (H) the rest.
	mos = mos.substr(Lidx, Ridx - Lidx);
	rev = rev.substr(rev.length() - Ridx, Ridx - Lidx);
	realRead = (FLAG == 0) ? mos : rev;
	repairCigar = "";
	int LH = 0, RH = 0;
	if (FLAG == 0) {
		batch.qual[ii] = batch.qual[ii].substr(Lidx, Ridx - Lidx);
		LH = Lidx, RH = whole.length() - Ridx;
		appPos += Lidx;
	} else {
		batch.qual[ii] = batch.qual[ii].substr(batch.qual[ii].length() - Ridx, Ridx - Lidx);
		std::reverse(batch.qual[ii].begin(), batch.qual[ii].end());
		LH = whole.length() - Ridx;
		RH = whole.length() - LH - (Ridx - Lidx);
		appPos += whole.length() - Ridx;
	}
	alg = longReadAlignment(appPos, mos, FLAG, rev, segLen, repairLen, tIdx, repairCigar);
	if (alg.first <= 0.3 * realRead.length()) {
		std::string cig = packCigar(repairCigar);
		if (LH)
			cig = std::to_string(LH) + "H" + cig;
		if (RH)
			cig += (std::to_string(RH) + "H");

		mappingInfo mps(batch.name[ii], realRead, appPos, mos.length(), -1, FLAG, batch.qual[ii]);
		mps.refPos = alg.second;
		mps.cigar.first = cig;
		mps.order = ii;
		ts.results.push_back(mps);
		ts.hitCount = 1;
		ts.mappedReads++;
		return;
	}

	mappingInfo mi(batch.name[ii], batch.seq[ii], 0, 0, 0, 4, batch.qual[ii]);
	mi.order = ii;
	ts.results.push_back(mi);
}
