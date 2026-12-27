#include "mapper.h"

#include <algorithm>
#include <climits>

namespace {
const int NEVER = INT_MAX / 2;

/** Is the text suffix at tp smaller than read[from..len)? A suffix the read is a prefix of is not. */
inline bool suffixLess(PackedView text, int64_t tp, PackedView r, int from, int len) {
	for (int i = from; i < len; i += 32) {
		uint64_t x = r.load(i), y = text.load(tp + i - from);
		if (len - i < 32) {
			const uint64_t mask = ~0ULL << (64 - 2 * (len - i));
			x &= mask, y &= mask;
		}
		if (x != y) return y < x;
	}
	return false;
}

}  // namespace

/**
 * Common prefix of read[from..] and a suffix. Suffixes running off the end of
 * the text continue into its 'A' padding, which is also how they are sorted.
 */
int ReadMapper::lcp(const Query& q, const Query::Strand& s, int from, int64_t saRow) const {
	if (saRow < 0 || saRow >= idx.n) return -1;
	const int64_t tp = idx.sa[saRow];
	const PackedView r = s.seq.view();
	const int limit = q.runEnd(s, from) - from;
	for (int i = 0; i < limit; i += 32) {
		const uint64_t x = r.load(from + i) ^ text.load(tp + i);
		if (x) return std::min(limit, i + (__builtin_clzll(x) >> 1));
	}
	return limit;
}

/** First SA row whose suffix is not smaller than read[from..]. */
int64_t ReadMapper::rankOf(Query& q, Query::Strand& s, int from) {
	int64_t& known = s.rank[from];
	if (known >= 0) return known;
	stats.lookups++;
	const PackedView r = s.seq.view();
	const int k = idx.k, end = q.runEnd(s, from), left = end - from;
	const uint64_t first = r.load(from);
	uint64_t a = first >> (64 - 2 * k), b = a;
	if (left < k) b |= (1ULL << (2 * (k - left))) - 1;
	int64_t lo = idx.table[a], hi = idx.table[b + 1];
	while (lo < hi) {
		const int64_t mid = (lo + hi) / 2;
		if (suffixLess(text, idx.sa[mid], r, from, end)) lo = mid + 1;
		else hi = mid;
	}
	return known = lo;
}

/** Shortest prefix of read[from..] with at most `freq` occurrences, or NEVER. */
int ReadMapper::rareLength(Query& q, Query::Strand& s, int from, int64_t freq) {
	if (from >= q.len) return NEVER;
	const int64_t p = rankOf(q, s, from);
	// Suffixes get less similar walking away from p on either side. The
	// (freq+1)-th largest LCP is the longest prefix that is still too common.
	int64_t lo = 0, hi = freq + 1;  // how many of the freq+1 closest suffixes lie above p
	while (lo < hi) {
		const int64_t up = (lo + hi) / 2;
		if (lcp(q, s, from, p - 1 - up) > lcp(q, s, from, p + freq - up)) lo = up + 1;
		else hi = up;
	}
	int common = NEVER;
	if (lo > 0) common = std::min(common, lcp(q, s, from, p - lo));
	if (lo < freq + 1) common = std::min(common, lcp(q, s, from, p + freq - lo));
	// a prefix running into an unknown base is absent as well, so only the read end stops it
	return common >= q.len - from ? NEVER : common + 1;
}

void ReadMapper::interval(Query& q, Query::Strand& s, int from, int length, int64_t& lo, int64_t& hi) {
	if (from + length > q.runEnd(s, from)) {
		lo = hi = 0;
		return;
	}
	const int64_t p = rankOf(q, s, from);
	auto reach = [&](int dir, int64_t first) {
		int64_t good = 0, step = 1;
		while (lcp(q, s, from, first + dir * (good + step - 1)) >= length) good += step, step *= 2;
		while (step > 1) {
			step /= 2;
			if (lcp(q, s, from, first + dir * (good + step - 1)) >= length) good += step;
		}
		return good;
	};
	lo = p - reach(-1, p - 1);
	hi = p + reach(1, p);
}

namespace {

/** Progress of one query through cutBatch(): a resumable rankOf() + rareLength(.., 0). */
struct Cutter {
	enum Step { PICK, TABLE, PROBE, COMPARE, ENDS, FINISH, DONE } step = PICK;
	int strand = 0, from = 0;
	int64_t lo = 0, hi = 0;
	uint64_t key = 0;
};

}  // namespace

/**
 * Cut every query into absent pieces, switching to the next query whenever one
 * is about to wait for memory. In the first pass both strands advance together,
 * the more promising one first, until either is cut completely; the second
 * pass finishes the other strand as far as the best hit so far requires.
 */
void ReadMapper::cutBatch(Query* queries, int count, bool secondStrand) {
	Cutter cutters[BATCH];
	const int k = idx.k;
	int running = count;
	while (running) {
		for (int i = 0; i < count; i++) {
			Cutter& c = cutters[i];
			Query& q = queries[i];
			switch (c.step) {
			case Cutter::PICK: {
				Query::Strand* s = q.strands;
				if (secondStrand) {
					c.strand = q.first ^ 1;
				} else {
					// expected number of cuts at the current pace; the first strand starts
					const int64_t a = (int64_t)s[0].cuts.size() * std::max(1, s[1].reached());
					const int64_t b = (int64_t)s[1].cuts.size() * std::max(1, s[0].reached());
					c.strand = a == b ? s[1].cuts.size() < s[0].cuts.size() : b < a;
					if ((int)s[c.strand].cuts.size() > q.opt.maxEdits) c.strand ^= 1;
				}
				Query::Strand& cur = s[c.strand];
				if (cur.complete || (int)cur.cuts.size() > (secondStrand ? q.bound() : q.opt.maxEdits)) {
					if (!secondStrand) q.first = c.strand;
					c.step = Cutter::DONE;
					running--;
					break;
				}
				c.from = cur.reached();
				if (c.from >= q.len) {
					cur.complete = true;
					break;
				}
				c.key = cur.seq.view().load(c.from) >> (64 - 2 * k);
				__builtin_prefetch(&idx.table[c.key]);
				stats.lookups++;
				c.step = Cutter::TABLE;
				break;
			}
			case Cutter::TABLE: {
				const int left = q.runEnd(q.strands[c.strand], c.from) - c.from;
				const uint64_t last = left < k ? c.key | ((1ULL << (2 * (k - left))) - 1) : c.key;
				c.lo = idx.table[c.key], c.hi = idx.table[last + 1];
				c.step = c.lo < c.hi ? Cutter::PROBE : Cutter::ENDS;
				__builtin_prefetch(&idx.sa[c.lo < c.hi ? (c.lo + c.hi) / 2 : std::max<int64_t>(c.lo - 1, 0)]);
				break;
			}
			case Cutter::PROBE:
				text.prefetch(idx.sa[(c.lo + c.hi) / 2]);
				c.step = Cutter::COMPARE;
				break;
			case Cutter::COMPARE: {
				const int64_t mid = (c.lo + c.hi) / 2;
				if (suffixLess(text, idx.sa[mid], q.strands[c.strand].seq.view(), c.from,
				               q.runEnd(q.strands[c.strand], c.from))) c.lo = mid + 1;
				else c.hi = mid;
				c.step = c.lo < c.hi ? Cutter::PROBE : Cutter::ENDS;
				__builtin_prefetch(&idx.sa[c.lo < c.hi ? (c.lo + c.hi) / 2 : std::max<int64_t>(c.lo - 1, 0)]);
				break;
			}
			case Cutter::ENDS:
				q.strands[c.strand].rank[c.from] = c.lo;
				if (c.lo > 0) text.prefetch(idx.sa[c.lo - 1]);
				if (c.lo < idx.n) text.prefetch(idx.sa[c.lo]);
				c.step = Cutter::FINISH;
				break;
			case Cutter::FINISH: {
				Query::Strand& s = q.strands[c.strand];
				const int l = rareLength(q, s, c.from, 0);
				if (l == NEVER) s.complete = true;
				else s.cuts.push_back(c.from + l);
				c.step = Cutter::PICK;
				break;
			}
			case Cutter::DONE: break;
			}
		}
	}
}

/** Pick `count` disjoint pieces with few occurrences in total. */
void ReadMapper::choosePieces(Query& q, Query::Strand& s, int count) {
	int64_t bestCost = INT64_MAX;
	auto consider = [&]() {
		int64_t cost = 0;
		for (const Piece& p : pieces) cost += p.hi - p.lo;
		if (cost < bestCost) bestCost = cost, bestPieces = pieces;
	};
	if ((int)s.cuts.size() == count - 1) {
		const int from = s.cuts.empty() ? 0 : s.cuts.back();
		if (from < q.len) {
			Piece p{from, q.len, 0, 0};
			interval(q, s, from, q.len - from, p.lo, p.hi);
			pieces.assign(1, p);
			consider();
			if (bestCost <= 4) return;
		}
	}
	for (int64_t freq = 1; freq < 2 * idx.n; freq *= 2) {
		pieces.clear();
		int at = 0;
		while ((int)pieces.size() < count) {
			if (at >= q.len) break;
			int l = rareLength(q, s, at, freq);
			if (l == NEVER) break;
			if ((int)pieces.size() == count - 1) l = q.len - at;
			pieces.push_back(Piece{at, at + l, 0, 0});
			at += l;
		}
		if ((int)pieces.size() < count) continue;
		for (Piece& p : pieces) interval(q, s, p.begin, p.end - p.begin, p.lo, p.hi);
		consider();
		return;
	}
	if (bestCost == INT64_MAX) {  // more pieces than the read can be cut into: check single bases
		pieces.clear();
		for (int i = 0; i < count && i < q.len; i++) {
			Piece p{i, i + 1, 0, 0};
			interval(q, s, i, 1, p.lo, p.hi);
			pieces.push_back(p);
		}
		consider();
	}
}

/** Check the hits of one of bestPieces for alignments with at most `target` edits. */
void ReadMapper::verify(Query& q, int strand, size_t piece, int target) {
	const Piece& p = bestPieces[piece];
	int mustReach[MAX_EDITS + 1], checkpoints = 0;
	// the principle needs target+1 pieces; absent ones may have been left out
	if (!q.opt.maxCandidates && (int)bestPieces.size() == target + 1)
		for (size_t i = piece + 1; i < bestPieces.size(); i++)
			mustReach[checkpoints++] = bestPieces[i].end - p.end;
	const std::vector<int>& cuts = q.strands[strand].cuts;
	const int leftEdits = (int)(std::upper_bound(cuts.begin(), cuts.end(), p.begin) - cuts.begin());
	const ReadView r = q.strands[strand].view();
	const int right = q.len - p.end;
	for (int64_t row = p.lo; row < p.hi; row++) {
		if (row + 16 < p.hi) __builtin_prefetch(&idx.sa[row + 16]);
		if (row + 8 < p.hi) text.prefetch(idx.sa[row + 8]);
		const int64_t tp = idx.sa[row], te = tp + (p.end - p.begin);
		stats.candidates++;
		const int budget = q.opt.maxCandidates ? q.bound() : std::min(target, q.bound());
		int64_t availL = tp, availR = idx.n - te;
		if (availR < 0) continue;
		for (int pass = 0; pass < 2; pass++) {
			const Extension er = Extender<true>::run(r, p.end, right, text, te, availR, budget - leftEdits,
			                                              mustReach, checkpoints);
			if (er.edits < 0) break;
			const Extension el =
			    Extender<false>::run(r, p.begin, p.begin, text, tp, availL, budget - er.edits);
			if (el.edits < 0) break;
			const uint64_t start = tp - el.textLen, end = te + er.textLen;
			const Segment& seg = idx.segmentAt(tp);
			const uint64_t segEnd = seg.textStart + seg.length;
			if (start < seg.textStart || end > segEnd) {
				if ((uint64_t)te > segEnd) break;
				availL = tp - seg.textStart, availR = segEnd - te;
				continue;
			}
			const int edits = el.edits + er.edits;
			q.hits.push_back(Hit{start, end, (uint64_t)tp, p.begin, p.end - p.begin, edits, strand == 1});
			q.best = std::min(q.best, edits);
			break;
		}
	}
}

/** Find every hit on one strand that is within q.bound() edits. */
void ReadMapper::searchStrand(Query& q, int strand) {
	Query::Strand& s = q.strands[strand];
	if (!s.complete) return;
	int target = (int)s.cuts.size();
	while (target <= q.bound()) {
		stats.rounds++;
		choosePieces(q, s, target + 1);
		if (q.opt.maxCandidates) {
			int64_t cost = 0;
			for (const Piece& p : bestPieces) cost += p.hi - p.lo;
			if (cost > q.opt.maxCandidates) break;
		}
		for (size_t i = 0; i < bestPieces.size(); i++) verify(q, strand, i, target);
		if (q.bound() <= target) break;
		target = q.best <= q.opt.maxEdits ? q.bound() : target + 1;
	}
}

void ReadMapper::removeDuplicates(std::vector<Hit>& hits) {
	std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
		if (a.reverse != b.reverse) return a.reverse < b.reverse;
		if (a.start != b.start) return a.start < b.start;
		return a.edits < b.edits;
	});
	size_t out = 0;
	for (size_t i = 0; i < hits.size(); i++) {
		if (out) {
			Hit& last = hits[out - 1];
			const Hit& h = hits[i];
			const uint64_t slack = std::max(last.edits, h.edits);
			if (last.reverse == h.reverse && (h.start - last.start <= slack || h.end == last.end)) {
				if (h.edits < last.edits) last = h;
				continue;
			}
		}
		hits[out++] = hits[i];
	}
	hits.resize(out);
}

void Query::init(const char* read, int length, const MapOptions& options) {
	len = length;
	opt = options;
	best = opt.maxEdits + 1;
	first = 0;
	hits.clear();
	for (Strand& s : strands) {
		s.seq.reset(len);
		s.rank.assign(len, -1);
		s.cuts.clear();
		s.complete = false;
		s.stop.clear();
	}
	bool unknown = false;
	for (int i = 0; i < len; i++) {
		int c = baseCode(read[i]);
		if (c < 0) unknown = true, c = 0;
		strands[0].seq.set(i, c);
		strands[1].seq.set(len - 1 - i, 3 - c);
	}
	if (!unknown) return;
	for (int t = 0; t < 2; t++) {
		Strand& s = strands[t];
		s.unknown.reset(len);
		s.stop.assign(len, len);
		for (int i = len - 1, next = len; i >= 0; i--) {
			if (baseCode(read[t ? len - 1 - i : i]) < 0) s.unknown.set(next = i, 3);
			s.stop[i] = next;
		}
	}
}

void ReadMapper::map(Query* queries, int count) {
	cutBatch(queries, count, false);
	for (int i = 0; i < count; i++) searchStrand(queries[i], queries[i].first);
	cutBatch(queries, count, true);
	for (int i = 0; i < count; i++) {
		Query& q = queries[i];
		searchStrand(q, q.first ^ 1);
		if (q.hits.empty()) continue;
		const int keep = q.bound();
		q.hits.erase(std::remove_if(q.hits.begin(), q.hits.end(),
		                            [&](const Hit& h) { return h.edits > keep; }),
		             q.hits.end());
		removeDuplicates(q.hits);
		std::stable_sort(q.hits.begin(), q.hits.end(),
		                 [](const Hit& a, const Hit& b) { return a.edits < b.edits; });
	}
}

void ReadMapper::cigar(const Query& q, const Hit& h, std::string& out) const {
	if (h.edits == 0) {
		out += std::to_string(q.len) + 'M';
		return;
	}
	const ReadView r = q.strands[h.reverse].view();
	const Segment& seg = idx.segmentAt(h.seedText);
	const int seedEnd = h.seedRead + h.seedLen;
	const int64_t te = h.seedText + h.seedLen;
	opsLeft.clear(), opsRight.clear();
	Extender<false>::trace(r, h.seedRead, h.seedRead, text, h.seedText, h.seedText - seg.textStart,
	                       h.edits, opsLeft);
	std::reverse(opsLeft.begin(), opsLeft.end());
	opsLeft.append(h.seedLen, 'M');
	Extender<true>::trace(r, seedEnd, q.len - seedEnd, text, te, seg.textStart + seg.length - te,
	                      h.edits, opsRight);
	opsLeft += opsRight;
	for (size_t i = 0, j; i < opsLeft.size(); i = j) {
		for (j = i; j < opsLeft.size() && opsLeft[j] == opsLeft[i];) j++;
		out += std::to_string(j - i) + opsLeft[i];
	}
}
