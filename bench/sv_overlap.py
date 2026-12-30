"""Structural variants carried by the donor near each cluster. Run in bench/work/real after
haplotype_origin.py has written origin.tsv."""
import pysam,collections
u="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20210124.SV_Illumina_Integration/1KGP_3202.gatksv_svtools_novelins.freeze_V3.wAF.vcf.gz"
import urllib.request; urllib.request.urlretrieve(u+".tbi","/tmp/sv.tbi")
t=pysam.TabixFile(u,index="/tmp/sv.tbi"); h=list(t.header)[-1].split("\t"); s={x:h.index(x) for x in("HG01094","HG01095","HG01096")}
tot=collections.Counter()
for l in open("origin.tsv"):
    f=l.rstrip().split("\t")
    if f[0]=="cluster": continue
    a,b=int(f[3]),int(f[4]); hits=[]
    for k in range(5):
        try: recs=list(t.fetch(f[2],max(0,a-200),b+200)); break
        except ValueError: recs=[]; break
        except OSError: t=pysam.TabixFile(u,index="/tmp/sv.tbi")
    else: print("FAILED",f[0]); continue
    for r in recs:
        r=r.split("\t"); g={x:r[i].split(":")[0] for x,i in s.items()}
        inf=dict(x.split("=",1) for x in r[7].split(";") if "=" in x); L=abs(int(inf.get("SVLEN",0)))
        if "1" in g["HG01095"] and L<20000: hits.append((r[1],r[2],inf.get("SVTYPE"),L,r[6],g))
        elif f[0]=="308": print("308 other record",r[1],r[2],inf.get("SVTYPE"),L,g)
    tot[f[1],"n"]+=1; tot[f[1],"SV carried by donor"]+=bool(hits)
    if hits and f[1]=="not_in_panel": print(f[0],f[2],a,b,hits)
print(dict(tot))
