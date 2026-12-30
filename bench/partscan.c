// partscan: scan one SAM part, classify each read's primary record against lifted truth.
// usage: partscan samfile truth.bin out.bin
// out.bin: nreads x 8 bytes {mapped u8, correct u8, nm u16, pad u32}
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <stdint.h>

typedef struct { uint32_t chrom, t0, t1; uint16_t div, flags; } TRec;

static char *tbuf;
static size_t tlen;
static TRec *trecs;
static uint32_t nreads, nchroms;

// chrom hash: simple open addressing, names up to 31 chars
#define HBITS 12
#define HSIZE (1 << HBITS)
static uint32_t htab[HSIZE];

static uint32_t chrom_id(const char *s, int len) {
    uint32_t h = 5381;
    for (int i = 0; i < len; i++) h = h * 33 + (uint8_t)s[i];
    h &= (HSIZE - 1);
    while (htab[h] != 0xFFFFFFFF) {
        const char *nm = tbuf + 16 + (size_t)htab[h] * 32;
        if ((int)strlen(nm) == len && memcmp(nm, s, len) == 0) return htab[h];
        h = (h + 1) & (HSIZE - 1);
    }
    return 0xFFFFFFFF;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: partscan sam truth.bin out.bin\n"); return 1; }
    int fd = open(argv[2], O_RDONLY);
    struct stat st; fstat(fd, &st);
    tlen = st.st_size;
    tbuf = mmap(NULL, tlen, PROT_READ, MAP_SHARED, fd, 0);
    uint32_t *hdr = (uint32_t *)tbuf;
    nreads = hdr[1]; nchroms = hdr[2];
    trecs = (TRec *)(tbuf + 16 + (size_t)nchroms * 32);

    memset(htab, 0xFF, sizeof(htab));
    for (uint32_t i = 0; i < nchroms; i++) {
        const char *nm = tbuf + 16 + (size_t)i * 32;
        uint32_t h = 5381;
        for (const char *p = nm; *p; p++) h = h * 33 + (uint8_t)*p;
        h &= (HSIZE - 1);
        while (htab[h] != 0xFFFFFFFF) h = (h + 1) & (HSIZE - 1);
        htab[h] = i;
    }

    uint8_t *out = calloc((size_t)nreads, 8);
    FILE *f = fopen(argv[1], "r");
    if (!f) { fprintf(stderr, "cannot open %s\n", argv[1]); return 1; }
    // big IO buffer
    setvbuf(f, NULL, _IOFBF, 4 << 20);

    char *line = NULL; size_t cap = 0;
    ssize_t L;
    uint64_t mapped = 0, correct = 0, unmapped = 0, skipped = 0;
    while ((L = getline(&line, &cap, f)) > 0) {
        if (line[0] == '@') continue;
        // parse read index: r<i>| or r<i>\t
        if (line[0] != 'r') { skipped++; continue; }
        char *p = line + 1;
        uint32_t ri = 0;
        while (*p >= '0' && *p <= '9') ri = ri * 10 + (*p++ - '0');
        if (ri >= nreads) { skipped++; continue; }
        // field extraction: flag(f2), rname(f3), pos(f4), cigar(f6)
        char *tab = memchr(p, '\t', L - (p - line));
        if (!tab) { skipped++; continue; }
        p = tab + 1;
        // flag
        uint32_t flag = 0;
        while (*p >= '0' && *p <= '9') flag = flag * 10 + (*p++ - '0');
        if (flag & 0x900) continue;  // secondary/supplementary
        p++; // skip tab
        if (flag & 4) {
            out[(size_t)ri * 8 + 0] = 0;  // unmapped; nm large
            uint16_t z = 0xFFFF; memcpy(out + (size_t)ri * 8 + 2, &z, 2);
            unmapped++;
            continue;
        }
        // rname
        char *rs = p;
        char *rt = memchr(p, '\t', line + L - p);
        if (!rt) { skipped++; continue; }
        int rlen = rt - rs;
        p = rt + 1;
        // pos (1-based)
        uint32_t pos = 0;
        while (*p >= '0' && *p <= '9') pos = pos * 10 + (*p++ - '0');
        pos--;
        // parse mapq (p is at the tab after pos)
        char *mq = p + 1;
        uint32_t mapq = 0;
        while (*mq >= '0' && *mq <= '9') mapq = mapq * 10 + (*mq++ - '0');
        p = memchr(p + 1, '\t', line + L - p - 1) + 1;
        // cigar
        char *cs = p;
        char *ct = memchr(p, '\t', line + L - p);
        if (!ct) { skipped++; continue; }
        // alen: sum M D N = X
        uint32_t alen = 0, num = 0;
        for (char *c = cs; c < ct; c++) {
            if (*c >= '0' && *c <= '9') num = num * 10 + (*c - '0');
            else {
                if (*c == 'M' || *c == 'D' || *c == 'N' || *c == '=' || *c == 'X') alen += num;
                num = 0;
            }
        }
        // NM tag
        uint32_t nm = 0xFFFF;
        char *nmt = strstr(ct, "NM:i:");
        if (nmt) {
            nm = 0; nmt += 5;
            while (*nmt >= '0' && *nmt <= '9') nm = nm * 10 + (*nmt++ - '0');
        }
        // truth compare
        TRec *t = trecs + ri;
        int ok = 0;
        if (t->flags & 1) {
            uint32_t cid = chrom_id(rs, rlen);
            if (cid == t->chrom) {
                int64_t lo = (int64_t)pos > (int64_t)t->t0 ? pos : t->t0;
                int64_t hi = (int64_t)(pos + alen) < (int64_t)t->t1 ? (pos + alen) : t->t1;
                int64_t ov = hi - lo;
                if (ov < 0) ov = 0;
                ok = ov * 2 >= (int64_t)(t->t1 - t->t0 + 1);
            }
        }
        out[(size_t)ri * 8 + 0] = 1;
        out[(size_t)ri * 8 + 1] = ok;
        uint16_t nmv = nm > 0xFFFE ? 0xFFFE : nm;
        memcpy(out + (size_t)ri * 8 + 2, &nmv, 2);
        uint16_t mqv = mapq > 255 ? 255 : mapq;
        memcpy(out + (size_t)ri * 8 + 4, &mqv, 2);
        mapped++;
        correct += ok;
    }
    fclose(f);
    FILE *o = fopen(argv[3], "wb");
    fwrite(out, 8, nreads, o);
    fclose(o);
    fprintf(stderr, "%s: mapped %lu correct %lu unmapped %lu skipped %lu\n",
            argv[1], (unsigned long)mapped, (unsigned long)correct, (unsigned long)unmapped, (unsigned long)skipped);
    return 0;
}
