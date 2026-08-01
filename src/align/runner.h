/**
 * @file    runner.h
 */
#pragma once

#include <string>

/**
 * Resolve a user-supplied reference path to the prefix the index files were
 * written under, by looking for a sibling <prefix>.rinfo.  Empty on failure.
 */
std::string findIndexPrefix(const std::string& path);

/** Load the packed reference sequence and chromosome offsets. */
void loadRef(const std::string& prefix);

/** Align every read in `fastqPath`, batch by batch, writing to opt.outputPath. */
void alignFastq(const std::string& fastqPath);
