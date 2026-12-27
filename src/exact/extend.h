/**
 * @file    extend.h
 *
 * Edit-distance extension from an exact seed, run as a Levenshtein automaton
 * in diagonal-transition form (Landau & Vishkin; Ukkonen): the state after e
 * edits is, for every diagonal, the furthest read position reached. Runs of
 * matches are consumed 32 bases at a time by XOR on the packed sequences.
 */
#pragma once

#include <algorithm>
#include <string>

#include "packed.h"

const int MAX_EDITS = 40;

struct Extension {
	int edits;    //!< -1 if the budget was exceeded
	int textLen;  //!< text bases consumed
};

/** A read strand: its bases, and a mask that is non-zero at every base that is not A, C, G or T. */
struct ReadView {
	PackedView bases, unknown;
	/** Non-zero in the bit pairs where 32 read bases differ from 32 text bases; unknowns always do. */
	inline uint64_t differ(int64_t pos, uint64_t textBases) const {
		const uint64_t x = bases.load(pos) ^ textBases;
		return unknown.words ? x | unknown.load(pos) : x;
	}
};

/**
 * Align `len` read bases against the text, both walking away from the seed:
 * rightwards from (rp, tp) if Forward, leftwards from (rp-1, tp-1) otherwise.
 * The text end is free, but at most `avail` text bases may be consumed.
 *
 * `mustReach`, if given, lists read offsets: a path is only wanted if with e
 * edits it can get at least as far as mustReach[e-1], for e = 1..checkpoints.
 */
template <bool Forward>
class Extender {
public:
	static Extension run(ReadView read, int64_t rp, int len, PackedView text, int64_t tp,
	                     int64_t avail, int budget, const int* mustReach = nullptr,
	                     int checkpoints = 0) {
		int bufA[2 * MAX_EDITS + 5], bufB[2 * MAX_EDITS + 5];
		int *prev = bufA + MAX_EDITS + 2, *cur = bufB + MAX_EDITS + 2;
		return search(read, rp, len, text, tp, avail, budget,
		              [&](int e) { if (e) std::swap(prev, cur); return cur; },
		              [&](int) { return prev; }, mustReach, checkpoints);
	}

	/** As run(), appending edit operations (M/I/D) in order of distance from the seed. */
	static Extension trace(ReadView read, int64_t rp, int len, PackedView text, int64_t tp,
	                       int64_t avail, int budget, std::string& ops) {
		static thread_local int rows[MAX_EDITS + 1][2 * MAX_EDITS + 5];
		auto row = [&](int e) { return rows[e] + MAX_EDITS + 2; };
		const Extension ext = search(read, rp, len, text, tp, avail, budget, row,
		                             [&](int e) { return row(e - 1); }, nullptr, 0);
		if (ext.edits < 0) return ext;
		std::string rev;
		int d = ext.textLen - len, r = len;
		for (int e = ext.edits; e > 0; e--) {
			const int* p = row(e - 1);
			const int sub = legal(p[d] + 1, 1, r), del = legal(p[d - 1], 0, r);
			const int ins = legal(p[d + 1] + 1, 1, r);
			if (sub >= del && sub >= ins) {
				rev.append(r - sub + 1, 'M');
				r = sub - 1;
			} else if (del >= ins) {
				rev.append(r - del, 'M');
				rev += 'D';
				r = del, d--;
			} else {
				rev.append(r - ins, 'M');
				rev += 'I';
				r = ins - 1, d++;
			}
		}
		rev.append(r, 'M');
		ops.append(rev.rbegin(), rev.rend());
		return ext;
	}

private:
	static const int NONE = -1000000;

	static inline int legal(int reached, int least, int limit) {
		return reached >= least && reached <= limit ? reached : NONE;
	}

	static inline int slide(ReadView read, int64_t rp, int len, PackedView text, int64_t tp,
	                        int64_t avail, int r, int d) {
		const int limit = (int)std::min<int64_t>(len, avail - d);
		while (r < limit) {
			uint64_t x;
			int run;
			if (Forward) {
				x = read.differ(rp + r, text.load(tp + r + d));
				run = x ? __builtin_clzll(x) >> 1 : 32;
			} else {
				x = read.differ(rp - r - 32, text.load(tp - r - d - 32));
				run = x ? __builtin_ctzll(x) >> 1 : 32;
			}
			r += run;
			if (run < 32) break;
		}
		return std::min(r, limit);
	}

	template <class Cur, class Prev>
	static inline Extension search(ReadView read, int64_t rp, int len, PackedView text, int64_t tp,
	                               int64_t avail, int budget, Cur curRow, Prev prevRow,
	                               const int* mustReach, int checkpoints) {
		if (budget < 0) return Extension{-1, 0};
		int* row = curRow(0);
		row[-2] = row[-1] = row[1] = row[2] = NONE;
		row[0] = slide(read, rp, len, text, tp, avail, 0, 0);
		if (row[0] >= len) return Extension{0, len};
		for (int e = 1; e <= budget; e++) {
			int* c = curRow(e);
			const int* p = prevRow(e);
			c[-e - 2] = c[-e - 1] = c[e + 1] = c[e + 2] = NONE;
			int done = NONE, furthest = NONE;
			for (int d = -e; d <= e; d++) {
				const int sub = p[d] + 1, del = p[d - 1], ins = p[d + 1] + 1;
				int r = NONE;
				if (sub > 0 && sub <= len && sub + d <= avail) r = sub;
				if (del >= 0 && del + d <= avail) r = std::max(r, del);
				if (ins > 0 && ins <= len) r = std::max(r, ins);
				if (r < 0) {
					c[d] = NONE;
					continue;
				}
				c[d] = r = slide(read, rp, len, text, tp, avail, r, d);
				furthest = std::max(furthest, r);
				if (r >= len && (done == NONE || abs(d) < abs(done))) done = d;
			}
			if (done != NONE) return Extension{e, len + done};
			if (e <= checkpoints && furthest < mustReach[e - 1]) break;
		}
		return Extension{-1, 0};
	}
};
