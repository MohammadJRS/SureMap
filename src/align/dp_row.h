/**
 * @file    dp_row.h
 *
 * One row of the banded edit-distance table, packed into 64-bit words.
 *
 * The search keeps a DP row alive at every node of the BWT traversal, so rows
 * have to be small and cheap to copy: with an edit budget of d a row holds
 * 2d+1 cells and every cell fits in ceil(log2(d+2)) bits.  Storage is inline,
 * so copying a row is a fixed-size memcpy and never touches the allocator.
 */
#pragma once

#include <algorithm>
#include <cstring>
#include <vector>

#include "common.h"

/** Largest edit budget a row can be packed for; above this the search uses plain vectors. */
const int MAX_PACKED_EDIT = 30;
/** 2*30+1 cells at 5 bits each. */
const int MAX_ROW_WORDS = 6;

struct PackedRow {
	unsigned long long words[MAX_ROW_WORDS];
	unsigned long long hashCode;
	unsigned short rowSize;
	unsigned char cellWidth;
	unsigned char cellsPerWord;

	PackedRow() : hashCode(0), rowSize(0), cellWidth(1), cellsPerWord(64) {
		memset(words, 0, sizeof(words));
	}

	PackedRow(const std::vector<unsigned short>& cells, unsigned short base) {
		cellWidth = widthFor(base);
		cellsPerWord = 64 / cellWidth;
		rowSize = (cells.size() + cellsPerWord - 1) / cellsPerWord;
		memset(words, 0, sizeof(words));
		for (int i = 0; i < (int)cells.size(); i += cellsPerWord) {
			int idx = i / cellsPerWord;
			for (int j = std::min((int)cells.size() - 1, (int)(i + cellsPerWord - 1)); j >= i; j--) {
				words[idx] <<= cellWidth;
				words[idx] += cells[j];
			}
		}
		hashCode = 0;
		for (int i = 0; i < rowSize; i++)
			hashCode = hashCode * ROW_HASH_SEED + words[i];
	}

	unsigned short getCell(int pos) const {
		return (words[pos / cellsPerWord] >> (cellWidth * (pos % cellsPerWord))) &
		       ((1u << cellWidth) - 1);
	}

	std::vector<unsigned short> getRow(unsigned short base) const {
		std::vector<unsigned short> ret(2 * base + 1);
		for (int i = 0; i < (int)ret.size(); i++)
			ret[i] = getCell(i);
		return ret;
	}

	bool sameAs(const PackedRow& m) const {
		return rowSize == m.rowSize && memcmp(words, m.words, rowSize * sizeof(words[0])) == 0;
	}

	/** Bits per cell, enough to represent every value in 0..base+1. */
	static unsigned char widthFor(unsigned short base) {
		unsigned char cellWidth = 0;
		while ((1 << cellWidth) - 1 < base + 1)
			cellWidth++;
		return cellWidth;
	}
};
