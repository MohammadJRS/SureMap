#include "dna.h"

#include <algorithm>

std::string reverseComplement(std::string s) {
	std::reverse(s.begin(), s.end());
	for (size_t i = 0; i < s.length(); i++) {
		switch (s[i]) {
			case 'a': s[i] = 't'; break;
			case 't': s[i] = 'a'; break;
			case 'c': s[i] = 'g'; break;
			case 'g': s[i] = 'c'; break;
			default: break;
		}
	}
	return s;
}
