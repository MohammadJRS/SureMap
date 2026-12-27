// Turn the unmapped records of a SAM stream back into FASTQ. With an argument, also
// drops reads with mean quality < 20, more than 2 unknown bases, or very low complexity.
#include <cstdio>
#include <cstring>
#include <set>
#include <string>
#include <vector>
int main(int argc, char**) {
	static char line[1 << 16];
	static char outBuf[1 << 20];
	setvbuf(stdout, outBuf, _IOFBF, sizeof(outBuf));
	unsigned long total = 0, kept = 0, junk = 0;
	while (fgets(line, sizeof(line), stdin)) {
		if (line[0] == '@' && line[3] == '\t') continue;
		char* f[11];
		int n = 0;
		for (char* p = strtok(line, "\t\n"); p && n < 11; p = strtok(nullptr, "\t\n")) f[n++] = p;
		if (n < 11) return fprintf(stderr, "malformed SAM\n"), 1;
		total++;
		if (strcmp(f[1], "4")) continue;
		if (argc > 1) {
			const size_t len = strlen(f[9]);
			unsigned long q = 0, unknown = 0;
			std::set<std::string> words;
			for (size_t i = 0; i < len; i++) {
				q += f[10][i] - 33, unknown += f[9][i] == 'N';
				if (i + 3 <= len) words.insert(std::string(f[9] + i, 3));
			}
			if (q < 20 * len || unknown > 2 || words.size() < 16) { junk++; continue; }
		}
		kept++;
		printf("@%s\n%s\n+\n%s\n", f[0], f[9], f[10]);
	}
	fprintf(stderr, "records %lu, passed on %lu, junk %lu\n", total, kept, junk);
}
