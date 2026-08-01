#include "pairwise_align.h"

#include <algorithm>

namespace {

std::string reversed(std::string s) {
	std::reverse(s.begin(), s.end());
	return s;
}

std::vector<int> reversed(std::vector<int> v) {
	std::reverse(v.begin(), v.end());
	return v;
}

}  // namespace

std::vector<int> getLastRow(std::string s1, std::string s2, int maxDiff, int& bestEnd, int mode) {
	std::vector<int> lastRows[2];
	lastRows[0] = std::vector<int>(s2.length() + 1, 10 * maxDiff + 1);
	lastRows[1] = std::vector<int>(s2.length() + 1, 10 * maxDiff + 1);
	int turn = 1;
	int curBest = 10000000;
	for (size_t i = 0; i < lastRows[turn].size(); i++)
		lastRows[1 - turn][i] = i;
	for (size_t i = 1; i <= s1.length(); i++) {
		int preRow = 1 - turn;
		for (size_t j = 0; j <= s2.length(); j++) {
			if (j == 0) {
				lastRows[turn][j] = (mode == 0) ? 0 : (int)i;
			} else {
				lastRows[turn][j] = 10 * maxDiff + 1;
				lastRows[turn][j] = std::min(lastRows[preRow][j] + 1, lastRows[turn][j - 1] + 1);
				lastRows[turn][j] = std::min(lastRows[turn][j], lastRows[preRow][j - 1] + 1);
				if (s1[i - 1] == s2[j - 1])
					lastRows[turn][j] = std::min(lastRows[turn][j], lastRows[preRow][j - 1]);
			}
		}
		if (lastRows[turn][s2.length()] < curBest) {
			bestEnd = i;
			curBest = lastRows[turn][s2.length()];
		}
		turn = 1 - turn;
	}
	return lastRows[1 - turn];
}

int getBestStartingPos(std::string& s1, std::string& s2, int maxDiff, bool canCutFirst,
                       bool canCutLast) {
	int bestEnd = 0;
	if (canCutLast) {
		getLastRow(s1, s2, maxDiff, bestEnd, 0);
		s1 = s1.substr(0, bestEnd);
	}
	if (!canCutFirst)
		return 0;
	std::reverse(s1.begin(), s1.end());
	std::reverse(s2.begin(), s2.end());
	getLastRow(s1, s2, maxDiff, bestEnd, 0);

	int ret = s1.length() - bestEnd;
	s1 = s1.substr(0, bestEnd);
	std::reverse(s1.begin(), s1.end());
	std::reverse(s2.begin(), s2.end());
	return ret;
}

pss hirschberg(std::string s1, std::string s2, int maxDiff) {
	std::string Z, W;
	int tmp = 0;
	if (s1.length() == 0) {
		for (size_t i = 0; i < s2.length(); i++) {
			Z += s2[i];
			W += '-';
		}
		return pss(Z, W);
	}
	if (s2.length() == 0) {
		for (size_t i = 0; i < s1.length(); i++) {
			Z += '-';
			W += s1[i];
		}
		return pss(Z, W);
	}
	if (s1.length() == 1) {
		for (size_t i = 0; i < s2.length(); i++) {
			Z += s2[i];
			W += '-';
		}
		if (s2.find(s1[0]) != std::string::npos)
			W[s2.find(s1[0])] = s1[0];
		else
			W[0] = s1[0];
		return pss(Z, W);
	}
	if (s2.length() == 1) {
		for (size_t i = 0; i < s1.length(); i++) {
			Z += '-';
			W += s1[i];
		}
		if (s1.find(s2[0]) != std::string::npos)
			Z[s1.find(s2[0])] = s2[0];
		else
			Z[0] = s2[0];
		return pss(Z, W);
	}
	int xmid = s1.length() / 2;
	std::vector<int> scoreL = getLastRow(s1.substr(0, xmid), s2, maxDiff, tmp, 1);
	std::vector<int> scoreR = reversed(getLastRow(reversed(s1.substr(xmid)), reversed(s2), maxDiff, tmp, 1));
	int ymid = 0, best = 10000000;
	for (size_t i = 0; i <= s2.length(); i++)
		if (scoreL[i] + scoreR[i] < best) {
			ymid = i;
			best = scoreL[i] + scoreR[i];
		}
	pss h1 = hirschberg(s1.substr(0, xmid), s2.substr(0, ymid), maxDiff);
	pss h2 = hirschberg(s1.substr(xmid), s2.substr(ymid), maxDiff);
	return pss(h1.first + h2.first, h1.second + h2.second);
}
