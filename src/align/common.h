/**
 * @file    common.h
 *
 * Shared aliases and compile-time limits for the aligner.
 */
#pragma once

#include <cstdint>
#include <string>
#include <utility>

typedef std::pair<unsigned int, unsigned int> puu;  //!< BWT row interval [l, r]
typedef std::pair<long long, long long> pll;
typedef std::pair<int, int> pii;
typedef std::pair<std::string, std::string> pss;  //!< aligned (reference, read) rows
typedef std::pair<std::string, uint32_t> psu;     //!< (cigar, offset) or (chromosome, position)

/** Hard upper bound on worker threads; `-t` is clamped to this. */
const int MAX_THREADS = 40;
/** Longest read the extension buffers can hold. */
const int MAX_READ_LEN = 100000;
/** Reads buffered per batch. */
const int MAX_BATCH_READS = 100000;
/** Value `-a` gives to the per-read report limit. */
const int MAX_REPORTS = 409600;
/** Bound on read positions and mask ids used by the sliding window tables. */
const int MAX_MASK = 500;

/**
 * Slots in each worker's dynamic-programming row cache (see row_cache.h).
 * The table is scoped to one read, so it only has to hold that read's search
 * tree; at ~96 bytes per slot this costs about 6 MB per thread.
 */
const int ROW_CACHE_SLOTS = 65536;
/** Mixing constants for the row-cache hash. */
const unsigned long long ROW_HASH_SEED = 100000007ULL;
const unsigned long long ROW_CACHE_SEED = 1000000007ULL;
