/**
 * @file    cigar.h
 *
 * Turning a reported position into an explicit alignment.
 */
#pragma once

#include <string>

#include "common.h"

/** Reference bases spanned by a run-length encoded CIGAR (M and D). */
int cigarRefLen(const std::string& cigar);

/** "3M1I" -> "MMMI". */
std::string tokenizeCigar(const std::string& cigar);

/** "MMMI" -> "3M1I". */
std::string packCigar(const std::string& cigar);

/**
 * Align `read` against the reference window around `refPos` and return the
 * CIGAR together with the offset of the alignment inside that window.
 *
 * `diff` bounds the expected number of edits and therefore how far the window
 * is widened.  L/R override the window explicitly (used when stitching the
 * fragments of a long read).  The edit count of the result is left in
 * threads[tIdx].cigarErrors.
 */
psu buildCigar(long long refPos, std::string read, int diff, int tIdx, long long L = -1,
               long long R = -1, bool canCutFirst = true, bool canCutEnd = true);
