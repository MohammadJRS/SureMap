/**
 * @file    fm_search.h
 *
 * Primitives over the two FM-indexes: exact search, interval hand-off between
 * the forward and reverse index, and the lower bounds that prune the search.
 */
#pragma once

#include <string>

#include "../index/bwt.h"
#include "globals.h"
#include "types.h"

/**
 * Lower bound on the number of edits needed to align read[leftIdx..rightIdx]
 * anywhere in the reference: greedily cut the segment into maximal pieces that
 * still occur in the genome; k cuts means at least k edits.
 */
int minEditBound(int leftIdx, int rightIdx, int tIdx);

/** Re-search the characters consumed so far to get the forward-index interval. */
puu toForwardInterval(int tIdx);

/** Re-search the characters consumed so far to get the reverse-index interval. */
puu toReverseInterval(int tIdx);

/** One backward-search step from `cur` over character `id`. */
puu nextInterval(const bwtNode& cur, const BWT& fm, int id);

/**
 * Exact-match leaf of the divide-and-merge recursion: record the interval of
 * `q` if it occurs in the genome at all.
 */
void collectExactSeeds(std::string q, bool reversed, int tIdx, const BWT& fm);

/**
 * Fill DArr so that DArr[i] is a lower bound on the edits needed by the piece
 * of read[leftIdx..rightIdx] covered by the first i+1 characters scanned from
 * `st` in direction `dir`.  `fm` must be the index that searches that piece.
 */
void buildDArray(int leftIdx, int rightIdx, int st, int dir, int tIdx, int DArr[], const BWT& fm, int D);
