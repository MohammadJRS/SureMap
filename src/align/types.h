/**
 * @file    types.h
 *
 * Value types passed around the search and the reporting layer.
 */
#pragma once

#include <string>
#include <vector>

#include "common.h"
#include "dp_row.h"

/**
 * A BWT interval together with how the read matched on the way to it.
 *
 * [first, second] are the BWT rows still consistent with what has been
 * consumed so far; `acceptedValue` is the edit distance of a complete
 * alignment of the current segment, or -1 while the segment is unfinished.
 */
struct bwtNode {
	unsigned int first, second, len;
	int acceptedValue;
	uint32_t refRow;
	char flag;

	bwtNode() : first(0), second(0), len(0), acceptedValue(-1), refRow(0), flag(0) {}
	bwtNode(unsigned int _f, unsigned int _s, unsigned int _l, int _ac)
	    : first(_f), second(_s), len(_l), acceptedValue(_ac), refRow(0), flag(0) {}

	bool operator<(const bwtNode& m) const {
		if (first != m.first) return first < m.first;
		if (second != m.second) return second < m.second;
		return len < m.len;
	}
	bool operator==(const bwtNode& m) const {
		return first == m.first && second == m.second && len == m.len;
	}
};

/**
 * One half of a divide-and-merge split: the read range [left, right], the edit
 * budget it must be matched within, the direction it is extended in, and the
 * id of the node in the recursion tree (`mask`).
 */
struct intervalNode {
	unsigned int left, right;
	int editDistance, leftToRight;
	int mask;

	intervalNode() : left(0), right(0), editDistance(0), leftToRight(0), mask(0) {}
	intervalNode(unsigned int _l, unsigned int _r, int _ed, int _lr, int _m)
	    : left(_l), right(_r), editDistance(_ed), leftToRight(_lr), mask(_m) {}
};

/** (segment that was matched, segment that still has to be extended over). */
typedef std::pair<intervalNode, intervalNode> pInterval;

/** One alignment record, on its way to becoming a SAM line. */
struct mappingInfo {
	std::string qName, read, QC;
	uint32_t refPos;
	psu cigar;
	int len, acceptedValue, flag;
	int startPos;
	int order;

	mappingInfo() : refPos(0), len(0), acceptedValue(0), flag(0), startPos(0), order(0) {}
	mappingInfo(const std::string& _q, const std::string& _r, uint32_t _rf, int _len, int _ac,
	            int _flag, const std::string& _QC, psu _c = psu("", 0))
	    : qName(_q), read(_r), QC(_QC), refPos(_rf), cigar(_c), len(_len), acceptedValue(_ac),
	      flag(_flag), startPos(0), order(0) {}

	/** Reads are emitted in input order, not in the order threads finish them. */
	bool operator<(const mappingInfo& m) const { return order < m.order; }
};

/** Candidate successor of a DP node, gapped search, wide (unpacked) row. */
struct DpStepWide {
	int acceptedValue;
	std::vector<unsigned short> nextRowDp;
	bool valid;
	puu nxInterval;

	DpStepWide() : acceptedValue(-1), valid(false) {}
	explicit DpStepWide(int edit) : acceptedValue(-1), valid(false) {
		nextRowDp.resize(2 * edit + 1, edit + 1);
	}
};

/** Candidate successor of a DP node, gapped search, packed row. */
struct DpStep {
	int acceptedValue;
	PackedRow nextRowDp;
	bool valid;
	puu nxInterval;

	DpStep() : acceptedValue(-1), valid(false) {}
};

/** Candidate successor of a DP node, mismatch-only search (no row needed). */
struct MismatchStep {
	int acceptedValue, error;
	bool valid;
	puu nxInterval;

	MismatchStep() : acceptedValue(-1), error(0), valid(false) {}
};

/** Per-read request handed to the mappers. */
struct readMappingInfo {
	std::string read, qual, readName;
	int maxReport, bestOne, maxDiffMismatch, maxDiffEdit, gap, uniqueOption;
	double noisePercent;

	readMappingInfo(const std::string& _read, const std::string& _qual, const std::string& _readName,
	                int _maxReport, int _bestOne, int _maxDiffMismatch, int _maxDiffEdit, int _gap,
	                int _uniqueOption, double _noisePercent)
	    : read(_read), qual(_qual), readName(_readName), maxReport(_maxReport), bestOne(_bestOne),
	      maxDiffMismatch(_maxDiffMismatch), maxDiffEdit(_maxDiffEdit), gap(_gap),
	      uniqueOption(_uniqueOption), noisePercent(_noisePercent) {}
};
