/**
 * @file    CompressedString.h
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

#include "BitArray.h"

/**
 * A DNA string at two bits per base.
 *
 * Bases outside {a,c,g,t} do not fit in two bits, so 'n' is tracked in a side
 * bit vector and the single 0 sentinel by its position.
 */
struct CompressedString {
	BitArray invalidPos;          //!< set where the base is 'n'
	std::vector<uint8_t> encodedStr;
	uint32_t sz;
	uint32_t zeroPos;             //!< index of the 0 sentinel, or sz if there is none

	CompressedString() : sz(0), zeroPos(0) {}

	void save(FILE* fout) const {
		fwrite((const void*)&sz, sizeof(uint32_t), 1, fout);
		if (sz > 0) {
			invalidPos.save(fout);
			fwrite((const void*)encodedStr.data(), sizeof(uint8_t), (sz + 3) / 4, fout);
			fwrite((const void*)&zeroPos, sizeof(uint32_t), 1, fout);
		}
	}

	void load(FILE* fin) {
		size_t rd = fread(&sz, sizeof(uint32_t), 1, fin);
		if (sz > 0) {
			invalidPos.load(fin);
			encodedStr.resize((sz + 3) / 4);
			rd += fread(encodedStr.data(), sizeof(uint8_t), (sz + 3) / 4, fin);
			rd += fread(&zeroPos, sizeof(uint32_t), 1, fin);
		}
		(void)rd;
	}

	void set(const uint8_t* T, uint32_t n) {
		sz = n;
		zeroPos = n;
		invalidPos.reset(n);
		encodedStr.assign((n + 3) / 4, 0);
		for (uint32_t i = 0; i < n; i++) {
			if (T[i] == 'n') {
				invalidPos.setBit(i);
			} else if (T[i] == 0) {
				zeroPos = i;
			} else {
				int idx = 0;
				while (baseFor(idx) != (char)T[i])
					idx++;
				encodedStr[i >> 2] |= (idx << ((i & 3) << 1));
			}
		}
	}

	uint8_t charAt(uint32_t pos) const {
		if (pos == zeroPos)
			return 0;
		if (invalidPos.getPos(pos))
			return 'n';
		return baseFor((encodedStr[pos >> 2] >> ((pos & 3) << 1)) & 3);
	}

	uint32_t getBytes() const { return sz / 4 + (uint32_t)invalidPos.getBytes(); }

	/** The two-bit alphabet, in encoding order. */
	static char baseFor(int idx) {
		static const char kDna[4] = {'a', 'c', 'g', 't'};
		return kDna[idx];
	}
};
