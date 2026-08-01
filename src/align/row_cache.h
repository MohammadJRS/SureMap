/**
 * @file    row_cache.h
 *
 * Memo table for dynamic-programming row transitions.
 *
 * Extending a BWT interval by one character produces the same DP row for every
 * genomic position under that interval, and the same row shows up again and
 * again across the search tree.  Caching the transition keyed on (row, the read
 * characters it is compared against) is what the paper means by "the parent
 * table is only constructed once throughout the algorithm".
 *
 * One cache per worker thread: it is on the hottest path in the program, it
 * would otherwise need a lock on every probe, and sharing it makes the output
 * depend on how reads happen to be distributed across threads.  Entries are
 * also scoped to a single read - `beginRead()` invalidates the whole table in
 * constant time by bumping a generation counter - so a read is aligned the same
 * way no matter what ran before it.
 */
#pragma once

#include <vector>

#include "common.h"
#include "dp_row.h"

struct RowCacheEntry {
	PackedRow to;                //!< the row the transition produces
	unsigned long long rowHash;  //!< fingerprint of the source row
	unsigned long long step;     //!< which DP step produced it, see RowCache::stepKey
	unsigned int epoch;
	int base;                    //!< edit budget the row was packed for
	bool valid;                  //!< can `to` still reach an alignment within `base`?

	RowCacheEntry() : rowHash(0), step(0), epoch(0), base(0), valid(false) {}
};

class RowCache {
public:
	RowCache() : slots_(ROW_CACHE_SLOTS), epoch_(1) {}

	RowCache(const RowCache&) = delete;
	RowCache& operator=(const RowCache&) = delete;

	/** Drop every entry. O(1) unless the generation counter wraps. */
	void beginRead() {
		if (++epoch_ == 0) {
			slots_.assign(ROW_CACHE_SLOTS, RowCacheEntry());
			epoch_ = 1;
		}
	}

	/**
	 * Identity of a DP step within the current read: which node of the
	 * recursion tree, which row of its table, and which character is being
	 * appended.  Two steps with the same key and the same source row compare
	 * the same characters, so they must produce the same next row.
	 */
	static unsigned long long stepKey(int mask, int mid, int nextChar) {
		return ((unsigned long long)(unsigned int)mid << 24) |
		       ((unsigned long long)(unsigned int)mask << 8) | (unsigned long long)nextChar;
	}

	RowCacheEntry& slotFor(unsigned long long rowHash, unsigned long long step) {
		const unsigned long long h = rowHash * ROW_CACHE_SEED + step;
		return slots_[h % (unsigned long long)ROW_CACHE_SLOTS];
	}

	bool holds(const RowCacheEntry& e, unsigned long long rowHash, unsigned long long step,
	           int base) const {
		return e.epoch == epoch_ && e.rowHash == rowHash && e.step == step && e.base == base;
	}

	void fill(RowCacheEntry& e, unsigned long long rowHash, unsigned long long step, int base,
	          const PackedRow& to, bool valid) {
		e.epoch = epoch_;
		e.rowHash = rowHash;
		e.step = step;
		e.base = base;
		e.to = to;
		e.valid = valid;
	}

private:
	std::vector<RowCacheEntry> slots_;
	unsigned int epoch_;
};
