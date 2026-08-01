/**
 * @file    pairwise_align.h
 *
 * Explicit edit-distance alignment between a read and the slice of reference it
 * was anchored to.  The search itself never materialises an alignment - it only
 * reports positions - so this is what turns a position into a CIGAR.
 */
#pragma once

#include <string>
#include <vector>

#include "common.h"

/**
 * Last row of the edit-distance table between s1 and s2.
 * `mode` 0 lets the alignment start anywhere in s1 (free prefix), mode 1 pins
 * it to the start.  `bestEnd` receives the row that ends closest to s2.
 */
std::vector<int> getLastRow(std::string s1, std::string s2, int maxDiff, int& bestEnd, int mode = 0);

/**
 * Trim s1 down to the window that actually aligns against s2 and return how
 * many reference bases were dropped from its front.
 */
int getBestStartingPos(std::string& s1, std::string& s2, int maxDiff, bool canCutFirst = true,
                       bool canCutLast = true);

/** Hirschberg alignment; returns the gapped rows as (read, reference). */
pss hirschberg(std::string s1, std::string s2, int maxDiff);
