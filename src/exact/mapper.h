/**
 * @file    mapper.h
 *
 * Lossless mapping of one read: the smallest edit distance d <= maxEdits
 * and the loci that attain it, on both strands. Nearby same-strand hits
 * are collapsed to one locus.
 *
 * Any string absent from the reference must contain an edit in every
 * occurrence of the read. Cutting the read greedily into minimal absent
 * strings therefore gives a lower bound z on d, usually equal to d itself.
 * To find everything within s edits it is enough to verify the hits of s+1
 * disjoint pieces (one of them has to be edit-free); absent pieces have no
 * hits, so in the common case a single rare piece is all that is verified.
 * Verification itself is cut short by the strong pigeonhole principle: some
 * edit-free piece is followed by at most n edits in the next n pieces, for
 * every n up to the end of the read.
 */
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "extend.h"
#include "index.h"

struct Hit {
	uint64_t start, end;  //!< text interval, half open
	uint64_t seedText;    //!< anchor used to rebuild the alignment
	int seedRead, seedLen;
	int edits;
	bool reverse;
};

struct MapOptions {
	int maxEdits = 7;
	int64_t maxCandidates = 0;  //!< give up on a strand rather than verify more hits in one round; 0 = lossless
	int strata = 0;  //!< also report hits up to this many edits above the best
};

struct MapStats {
	uint64_t lookups = 0, candidates = 0, rounds = 0;
};

/** One read being mapped. Reused across reads to avoid reallocating. */
struct Query {
	struct Strand {
		PackedSeq seq, unknown;
		std::vector<int> stop;      //!< next non-ACGT base at or after each position; empty if none
		std::vector<int64_t> rank;  //!< SA insertion point of each read suffix, -1 = not yet known
		std::vector<int> cuts;      //!< ends of the greedy absent pieces
		bool complete;              //!< no further absent piece exists
		ReadView view() const {
			return ReadView{seq.view(), stop.empty() ? PackedView() : unknown.view()};
		}
		int reached() const { return cuts.empty() ? 0 : cuts.back(); }
	};
	int len = 0;
	MapOptions opt;
	Strand strands[2];
	int first = 0;           //!< strand searched first
	/** End of the run of known bases that starts at `from`. */
	int runEnd(const Strand& s, int from) const { return s.stop.empty() ? len : s.stop[from]; }
	int best = 0;            //!< smallest edit distance found, maxEdits+1 if none
	std::vector<Hit> hits;   //!< result: sorted by edit distance, then strand and position

	void init(const char* read, int length, const MapOptions& options);
	/** Hits with more edits than this are not wanted. */
	int bound() const { return std::min(opt.maxEdits, best + opt.strata); }
};

class ReadMapper {
public:
	/** Queries mapped together so that their index lookups can overlap in time. */
	static const int BATCH = 32;

	explicit ReadMapper(const ReferenceIndex& index) : idx(index), text(index.text.view()) {}

	/** Map up to BATCH initialised queries. */
	void map(Query* queries, int count);

	/** CIGAR of one of the hits of q. */
	void cigar(const Query& q, const Hit& h, std::string& out) const;

	MapStats stats;

private:
	struct Piece {
		int begin, end;
		int64_t lo, hi;  //!< SA interval
	};

	const ReferenceIndex& idx;
	const PackedView text;
	std::vector<Piece> pieces, bestPieces;
	mutable std::string opsLeft, opsRight;

	int lcp(const Query& q, const Query::Strand& s, int from, int64_t saRow) const;
	int64_t rankOf(Query& q, Query::Strand& s, int from);
	int rareLength(Query& q, Query::Strand& s, int from, int64_t freq);
	void interval(Query& q, Query::Strand& s, int from, int length, int64_t& lo, int64_t& hi);
	void cutBatch(Query* queries, int count, bool secondStrand);
	void choosePieces(Query& q, Query::Strand& s, int count);
	void searchStrand(Query& q, int strand);
	void verify(Query& q, int strand, size_t piece, int target);
	static void removeDuplicates(std::vector<Hit>& hits);
};
