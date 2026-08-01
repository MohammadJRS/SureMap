/**
 * @file    sam_output.h
 */
#pragma once

#include <string>

#include "common.h"
#include "types.h"

/** Map a genome-wide offset back to (chromosome, 1-based position). */
psu refPosition(uint32_t offset);

/** One SAM record. */
std::string samFormatString(const mappingInfo& mi);

/** Append every worker's results to the output file, in input order. */
void flushResults();
