"""Tests whether the chr1:36,319,919 cluster is a 90 bp deletion. Run in bench/work."""
import pysam,glob,collections
fa=pysam.FastaFile("real/ref.fa"); ch="chr1"; o=36319300; q=fa.fetch(ch,o,o+1300).upper()
i=36319918-o
print("self-similarity at 90bp shift around cluster:")
for a in range(i-220,i+140,45):
    print(a+o+1, sum(q[j]==q[j-90] for j in range(a,a+45)),"/45")
calls=[l.split() for l in open("real/validated.tsv") if l.startswith("308\t")]
alt=list(q)
for r in calls: alt[int(r[2])-1-o]=r[4]
alt="".join(alt)
# extent over which alt == upstream copy, and == reference to the right
ps=[int(r[2])-1-o for r in calls]
last=ps[-1]
print("alt equals ref[-90] through cluster:", alt[ps[0]-20:last+1]==q[ps[0]-110:last-89])
# deletion haplotype: ref up to b-90, then ref from b
b=last+1
hap=q[:b-90]+q[b:]
w=hap[b-90-60:b-90+60]
print("called haplotype window contained in 90bp-deletion haplotype:", alt[ps[0]-5:b+25] in hap)
j=[k for k in {hap[k:k+31] for k in range(b-200,b+20)} if k not in q]
print("junction 31-mers unique to deletion haplotype:",len(j))
def rc(s): return s[::-1].translate(str.maketrans("ACGTN","TGCAN"))
K=set(j)|{rc(k) for k in j}
for bam in glob.glob("**/*.bam",recursive=True):
    try: f=pysam.AlignmentFile(bam); n=ns=0; cig=collections.Counter(); ex=0
    except Exception as e: print(bam,e); continue
    try: it=list(f.fetch(until_eof=True))
    except Exception as e: print(bam,e); continue
    for r in it:
        s=r.query_sequence
        if not s: continue
        n+=1
        if any(s[k:k+31] in K for k in range(len(s)-30)):
            ns+=1; ex+= (s in hap); cig[r.cigarstring]+=1
    print(bam,"reads",n,"with deletion-junction k-mers",ns,"; full read matches deletion haplotype exactly:",ex); print(cig.most_common(12))
