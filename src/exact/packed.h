/**
 * @file    packed.h
 *
 * 2-bit packed DNA. The first base sits in the most significant bits, so 32
 * bases loaded as one integer compare in lexicographic order.
 */
#pragma once

#include <cstdint>
#include <vector>

/** Bases of padding on either side of a sequence, so loads never need bounds checks. */
const int64_t PACK_PAD = 1024;

inline int baseCode(char c) {
	switch (c) {
		case 'A': case 'a': return 0;
		case 'C': case 'c': return 1;
		case 'G': case 'g': return 2;
		case 'T': case 't': case 'U': case 'u': return 3;
		default: return -1;
	}
}

/** Read-only view; positions are relative to the first real base. */
struct PackedView {
	const uint64_t* words = nullptr;

	/** 32 bases starting at `pos`. */
	inline uint64_t load(int64_t pos) const {
		pos += PACK_PAD;
		const uint64_t* w = words + (pos >> 5);
		const unsigned shift = (pos & 31) * 2;
		return (w[0] << shift) | ((w[1] >> 1) >> (63 - shift));
	}
	inline int at(int64_t pos) const {
		pos += PACK_PAD;
		return (words[pos >> 5] >> (62 - 2 * (pos & 31))) & 3;
	}
	inline void prefetch(int64_t pos) const { __builtin_prefetch(words + ((pos + PACK_PAD) >> 5)); }
};

struct PackedSeq {
	std::vector<uint64_t> words;
	int64_t length = 0;

	static size_t wordsFor(int64_t n) { return (n + 2 * PACK_PAD + 31) / 32 + 1; }

	void reset(int64_t n) {
		length = n;
		words.assign(wordsFor(n), 0);
	}
	void set(int64_t pos, int code) {
		pos += PACK_PAD;
		words[pos >> 5] |= (uint64_t)code << (62 - 2 * (pos & 31));
	}
	PackedView view() const { return PackedView{words.data()}; }
};
