/**
 * @file    index.h
 *
 * Full suffix array of the reference plus a k-mer lookup table and the packed
 * text. Runs of non-ACGT characters are cut out: the text is a concatenation
 * of ACGT-only segments, and no alignment may cross a segment boundary.
 */
#pragma once

#include <string>
#include <vector>

#include "packed.h"

struct Contig {
	std::string name;
	uint64_t length;
};

struct Segment {
	uint64_t textStart;    //!< first base in the concatenated text
	uint64_t length;
	uint32_t contig;
	uint64_t contigStart;  //!< 0-based offset of the first base in its contig
};

class ReferenceIndex {
public:
	std::vector<Contig> contigs;
	std::vector<Segment> segments;
	int64_t n = 0;
	int k = 0;
	PackedSeq text;
	std::vector<uint32_t> sa;
	std::vector<uint32_t> table;  //!< table[x]..table[x+1] is the SA interval of k-mer x

	void build(const std::string& fasta, int threads);
	void save(const std::string& path) const;
	void load(const std::string& path);

	const Segment& segmentAt(uint64_t textPos) const;
};
