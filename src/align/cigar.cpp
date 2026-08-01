#include "cigar.h"

#include <algorithm>

#include "globals.h"
#include "pairwise_align.h"

int cigarRefLen(const std::string& cigar) {
	int ret = 0;
	for (size_t i = 0; i < cigar.length(); i++) {
		int lenCheck = 0;
		size_t j = i;
		if (cigar[i] <= '9' && cigar[i] >= '0') {
			while (j < cigar.length() && cigar[j] <= '9' && cigar[j] >= '0') {
				lenCheck = 10 * lenCheck + (cigar[j] - '0');
				j++;
			}
		}
		i = j;
		if (cigar[i] == 'M' || cigar[i] == 'D')
			ret += lenCheck;
	}
	return ret;
}

std::string tokenizeCigar(const std::string& cigar) {
	std::string ret;
	for (size_t i = 0; i < cigar.length(); i++) {
		int lenCheck = 0;
		size_t j = i;
		if (cigar[i] <= '9' && cigar[i] >= '0') {
			while (j < cigar.length() && cigar[j] <= '9' && cigar[j] >= '0') {
				lenCheck = 10 * lenCheck + (cigar[j] - '0');
				j++;
			}
		}
		i = j;
		for (int k = 0; k < lenCheck; k++)
			ret += cigar[i];
	}
	return ret;
}

std::string packCigar(const std::string& cigar) {
	std::string ret;
	for (size_t i = 0; i < cigar.length(); i++) {
		size_t j = i;
		while (j < cigar.length() && cigar[j] == cigar[i])
			j++;
		ret += (std::to_string(j - i) + cigar[i]);
		i = j - 1;
	}
	return ret;
}

psu buildCigar(long long refPos, std::string read, int diff, int tIdx, long long L, long long R,
               bool canCutFirst, bool canCutEnd) {
	threads[tIdx].cigarErrors = 0;
	std::string refSub;
	long long leftPos = std::max(0LL, refPos - diff);
	long long rightPos = (long long)std::min(
	    (unsigned long long)Ref.sz, (unsigned long long)(refPos + (long long)read.length() + diff));
	if (L != -1)
		leftPos = L, rightPos = R;
	leftPos = std::max(leftPos, 1LL);
	rightPos = std::min(rightPos, (long long)Ref.sz);
	for (long long i = leftPos; i < rightPos; i++)
		refSub += Ref.charAt(i);

	int curRow = getBestStartingPos(refSub, read, diff, canCutFirst, canCutEnd);
	pss hs = hirschberg(refSub, read, diff);

	std::string ops;
	for (size_t i = 0; i < hs.first.length(); i++) {
		char c1 = hs.first[i];
		char c2 = hs.second[i];
		if (c1 == '-')
			ops += 'D';
		else if (c2 == '-')
			ops += 'I';
		else
			ops += 'M';
		if (c1 != c2)
			threads[tIdx].cigarErrors++;
	}
	return psu(packCigar(ops), curRow);
}
