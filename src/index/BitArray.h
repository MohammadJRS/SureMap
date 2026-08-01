/**
 * @file    BitArray.h
 * @author  MohammadJavad Rezaei Seraji <mjrezaei (at) ce.sharif.edu>
 *
 * @section LICENCE
 *
 *
 * Copyright (C) 2017-2020
 *   MohammadJavad Rezaei Seraji <mjrezaei (at) ce.sharif.edu>
 *	 Seyed Abolfazl Motahari <motahari (at) sharif.edu
 *
 * Permission is hereby granted, free of charge, to any person
 * obtaining a copy of this software and associated documentation
 * files (the "Software"), to deal in the Software without
 * restriction, including without limitation the rights to use,
 * copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the
 * Software is furnished to do so, subject to the following
 * conditions:
 *
 * The above copyright notice and this permission notice shall be
 * included in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 * EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
 * OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
 * NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
 * HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
 * WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
 * OTHER DEALINGS IN THE SOFTWARE.
 **/
#pragma once

#include <cstdint>
#include <cstdio>
#include <vector>

/** Suffix-array sample rate; must stay a power of two. */
const uint32_t SA_SAMPLERATE = 128;
/** 64-bit blocks per entry of the rank superblock table; must stay a power of two. */
const uint32_t BT_SAMPLERATE = 8;

/**
 * Bit vector with constant-time rank.
 *
 * Layout is three levels: the raw bits in 64-bit blocks, a popcount per block
 * (`pc`), and a running total every BT_SAMPLERATE blocks (`sum`).  A rank query
 * therefore costs one masked popcount plus at most BT_SAMPLERATE-1 byte adds.
 */
struct BitArray {
	static const int blockLog2 = 6;
	static const int block = (1 << blockLog2);

	uint32_t smRate;             //!< blocks per superblock, 0 until setSum()/load()
	std::vector<uint64_t> arr;   //!< the bits
	std::vector<uint8_t> pc;     //!< popcount of each block
	std::vector<uint32_t> sum;   //!< running popcount at every smRate-th block
	uint32_t sz;                 //!< number of 64-bit blocks

	BitArray() : smRate(0), sz(0) {}

	static int myPopcount(uint64_t x) {
		x = (x & 0x5555555555555555ULL) + ((x >> 1) & 0x5555555555555555ULL);
		x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
		x = (x & 0x0F0F0F0F0F0F0F0FULL) + ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL);
		return (x * 0x0101010101010101ULL) >> 56;
	}

	/** Mask selecting bits 0..i of a block. */
	static uint64_t prefixMask(unsigned int i) {
		return (i == 63) ? ~0ULL : ((1ULL << (i + 1)) - 1);
	}

	void reset(uint64_t bitCount) {
		sz = (bitCount + block - 1) / block;
		arr.assign(sz, 0);
	}

	void setBit(uint32_t pos) {
		arr[pos >> blockLog2] |= (1ULL << (pos & (block - 1)));
	}

	/** Build the two rank summaries; call once after all setBit()s. */
	void setSum() {
		smRate = BT_SAMPLERATE;
		const unsigned int smSize = (sz + smRate - 1) / smRate;
		sum.assign(smSize, 0);
		pc.resize(sz);
		for (uint32_t i = 0; i < sz; i++)
			pc[i] = myPopcount(arr[i]);
		if (sz == 0)
			return;
		sum[0] = myPopcount(arr[0]);
		for (long long i = smRate; i < (long long)sz; i += smRate) {
			uint32_t idx = i / smRate;
			sum[idx] = sum[idx - 1];
			for (unsigned int j = (idx - 1) * smRate + 1; j <= (unsigned int)i; j++)
				sum[idx] += myPopcount(arr[j]);
		}
	}

	int getPos(uint32_t pos) const {
		return (arr[pos >> blockLog2] & (1ULL << (pos & (block - 1)))) ? 1 : 0;
	}

	/** Number of set bits in [0, pos]. */
	inline uint32_t getRank(uint32_t pos) const {
		if (sz == 0)
			return 0;
		const int idx = (pos >> blockLog2);
		uint32_t ret = myPopcount(arr[idx] & prefixMask(pos & (block - 1)));
		if (idx == 0)
			return ret;
		int pre = idx - 1;
		while (pre >= 0 && (pre & (smRate - 1))) {
			ret += pc[pre];
			pre--;
		}
		if (pre >= 0 && (pre & (smRate - 1)) == 0)
			ret += sum[pre / smRate];
		return ret;
	}

	void save(FILE* fout) const {
		fwrite((const void*)&sz, sizeof(uint32_t), 1, fout);
		if (sz > 0) {
			fwrite((const void*)arr.data(), sizeof(uint64_t), sz, fout);
			fwrite((const void*)&smRate, sizeof(uint32_t), 1, fout);
			if (smRate > 0) {
				const unsigned int smSize = (sz + smRate - 1) / smRate;
				fwrite((const void*)sum.data(), sizeof(uint32_t), smSize, fout);
			}
		}
	}

	void load(FILE* fin) {
		size_t rd = fread(&sz, sizeof(uint32_t), 1, fin);
		if (sz > 0) {
			arr.resize(sz);
			rd += fread(arr.data(), sizeof(uint64_t), sz, fin);
			rd += fread(&smRate, sizeof(uint32_t), 1, fin);
			if (smRate > 0) {
				const unsigned int smSize = (sz + smRate - 1) / smRate;
				sum.resize(smSize);
				rd += fread(sum.data(), sizeof(uint32_t), smSize, fin);
				pc.resize(sz);
				for (uint32_t i = 0; i < sz; i++)
					pc[i] = myPopcount(arr[i]);
			}
		}
		(void)rd;
	}

	long long getBytes() const {
		long long ret = sz / 8;
		if (!sum.empty())
			ret += (sz / smRate) * 4;
		return ret;
	}
};
