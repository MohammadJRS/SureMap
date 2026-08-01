/**
 * @file    make_test_index.cpp
 *
 * Test-only index builder.
 *
 * SureMap-Indexer needs pSAscan, OpenMP and libdivsufsort, which is far more
 * machinery than a smoke test should require.  This produces the exact same
 * on-disk index for a small reference by sorting the suffixes directly, so the
 * end-to-end test runs anywhere a C++11 compiler does.  Do not use it on real
 * genomes: suffix sorting here is O(n^2 log n) in the worst case.
 */
#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "index/bwt.h"

namespace {

std::vector<unsigned int> buildSuffixArray(const std::vector<uint8_t>& X) {
	const unsigned int n = X.size();
	std::vector<unsigned int> sa(n);
	for (unsigned int i = 0; i < n; i++)
		sa[i] = i;
	std::sort(sa.begin(), sa.end(), [&](unsigned int a, unsigned int b) {
		while (a < n && b < n) {
			if (X[a] != X[b])
				return X[a] < X[b];
			a++, b++;
		}
		return a > b;
	});
	return sa;
}

/** Same field-by-field construction as BwtBuilder, minus pSAscan. */
class TestIndexBuilder : public BWT {
public:
	void build(std::vector<uint8_t>& T) {
		n = T.size();

		std::vector<uint32_t> freqs(size_uchar, 0);
		uint32_t size = 0;
		for (uint32_t i = 0; i < n; i++)
			if (freqs[T[i]]++ == 0)
				size++;
		sigma = size;
		uint32_t next = 0;
		if (freqs[0] > 1) {
			next = 1;
			sigma++;
		}
		remap_reverse.assign(size, 0);
		for (uint32_t j = 0; j < size_uchar; j++)
			if (freqs[j] != 0) {
				remap[j] = next;
				remap_reverse[next++] = j;
			}

		std::vector<uint8_t> X(n);
		for (uint32_t i = 0; i + 1 < n; i++)
			X[i] = remap[T[i]];
		X[n - 1] = 0;

		for (uint32_t i = 0; i < sigma; i++)
			if (isBase(remap_reverse[i]))
				bit[i].reset(n);

		for (unsigned int i = 0; i <= (unsigned)size_uchar; i++) C[i] = 0;
		for (unsigned int i = 0; i < n; i++) C[X[i]]++;
		uint32_t prev = C[0];
		C[0] = 0;
		for (unsigned int i = 1; i <= (unsigned)size_uchar; i++) {
			uint32_t tmp = C[i];
			C[i] = C[i - 1] + prev;
			prev = tmp;
		}

		const std::vector<unsigned int> sa = buildSuffixArray(X);
		for (unsigned int i = 0; i < n; i++) {
			T[i] = (sa[i] == 0) ? 0 : remap_reverse[X[sa[i] - 1]];
			if (T[i] == 0)
				zeroPos = i;
		}
		for (uint32_t i = 0; i < n; i++)
			if (isBase(T[i]))
				bit[remap[T[i]]].setBit(i);
		for (uint32_t i = 0; i < sigma; i++)
			if (isBase(remap_reverse[i]))
				bit[i].setSum();

		bwt.set(T.data(), n);
		suffixes.resize((n + SA_SAMPLERATE - 1) / SA_SAMPLERATE);
		for (unsigned int i = 0; i < n; i += SA_SAMPLERATE)
			suffixes[i / SA_SAMPLERATE] = sa[i];
	}

private:
	static bool isBase(uint8_t ch) { return ch == 'a' || ch == 'c' || ch == 'g' || ch == 't'; }
};

}  // namespace

int main(int argc, char** argv) {
	if (argc != 3) {
		std::cerr << "usage: " << argv[0] << " <ref.fa> <out-prefix>\n";
		return 1;
	}
	const std::string inname = argv[1], refPrefix = argv[2];

	unsigned int offSet = 0;
	std::vector<std::string> refNames;
	std::vector<unsigned int> refOffset;
	std::ifstream fin(inname.c_str());
	if (!fin) {
		std::cerr << "can not open " << inname << std::endl;
		return 1;
	}
	std::string line, Ref;
	while (fin >> line) {
		if (line[0] == '>') {
			refNames.push_back(line.substr(1));
			refOffset.push_back(offSet);
		} else {
			for (size_t i = 0; i < line.length(); i++)
				if (line[i] >= 'A' && line[i] <= 'Z')
					line[i] = 'a' + line[i] - 'A';
			Ref += line;
			offSet += line.length();
		}
	}

	{
		std::vector<uint8_t> T(Ref.begin(), Ref.end());
		FILE* fout = fopen((refPrefix + ".rinfo").c_str(), "wb");
		std::ofstream fout2((refPrefix + ".cinfo").c_str());
		CompressedString ref;
		ref.set(T.data(), T.size());
		ref.zeroPos = T.size();
		ref.save(fout);
		fclose(fout);
		for (size_t i = 0; i < refNames.size(); i++)
			fout2 << refNames[i] << ' ' << refOffset[i] << std::endl;
	}

	const uint32_t n = Ref.length();
	std::cerr << "ref len = " << n << std::endl;
	{
		std::vector<uint8_t> T(Ref.begin(), Ref.end());
		T.push_back(0);
		TestIndexBuilder fm;
		fm.build(T);
		fm.save(refPrefix + ".fm");
	}
	{
		std::vector<uint8_t> T(Ref.rbegin(), Ref.rend());
		T.push_back(0);
		TestIndexBuilder rev;
		rev.build(T);
		rev.save(refPrefix + ".rev.fm");
	}
	std::cerr << "index written to " << refPrefix << ".{rinfo,cinfo,fm,rev.fm}\n";
	return 0;
}
