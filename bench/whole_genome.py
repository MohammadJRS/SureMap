#!/usr/bin/env python3
"""Whole-genome benchmark on one Linux machine: whole_genome.py <dir> <stage>...
Stages, in order: check index reads speed others. Finished work is skipped, so a stage can be rerun.
<dir> holds ref.fa, real150.fq and bin/ with suremap, columba, columba_build and, for `others`,
gem-indexer, gem-mapper, yara_indexer, yara_mapper, samtools. THREADS (default "1 8") and REPS (5) are optional.
Everything measured is appended to results.jsonl; tool logs are kept in logs/."""
import json, os, random, re, statistics, subprocess, sys, time
H = os.path.dirname(os.path.abspath(__file__))
os.chdir(sys.argv[1]); os.makedirs("logs", exist_ok=True)
THREADS = [int(x) for x in os.environ.get("THREADS", "1 8").split()]; REPS = int(os.environ.get("REPS", 5))
SETS = ["w_0.01", "w_0.03", "w_0.05", "real150"]
DROP = {ord(c): None for c in "ACGT"}
B = os.path.abspath("bin") + "/"

def record(**r):
    with open("results.jsonl", "a") as f: f.write(json.dumps(r) + "\n")
    print(r, flush=True)

def run(name, cmd, stdout=None):
    """wall seconds, peak memory in GB and combined log of one command"""
    log = "logs/%s.log" % name; t = time.time()
    with open(log, "wb") as f:
        p = subprocess.Popen(cmd, stdout=open(stdout, "wb") if stdout else f, stderr=f)
        _, status, ru = os.wait4(p.pid, 0); p.returncode = status
    wall = time.time() - t
    if status: sys.exit("FAILED (%d): %s\nsee %s" % (status, " ".join(cmd), log))
    return wall, ru.ru_maxrss / (1e9 if sys.platform == "darwin" else 1e6), open(log, errors="replace").read()

def steal():
    v = [int(x) for x in open("/proc/stat").readline().split()[1:9]]
    return v[7], sum(v)

def check():
    if os.path.exists("/proc/stat"):
        print(subprocess.check_output("lscpu; free -g; df -h .", shell=True).decode())
        subprocess.call("dmesg 2>/dev/null | tail -3", shell=True)
    job = "import time;t=time.time();s=0\nfor i in range(20000000): s+=i*i\nprint(time.time()-t)"
    a = steal() if os.path.exists("/proc/stat") else None
    for n in THREADS:
        ts = []
        for _ in range(8):
            ps = [subprocess.Popen([sys.executable, "-c", job], stdout=subprocess.PIPE) for _ in range(n)]
            ts.append(max(float(p.communicate()[0]) for p in ps))
        record(stage="check", jobs=n, seconds=[round(x, 2) for x in ts], spread_percent=round(100 * (max(ts) - min(ts)) / min(ts), 1))
    if a:
        b = steal(); record(stage="check", steal_percent=round(100 * (b[0] - a[0]) / max(1, b[1] - a[1]), 2))

def once(out, name, cmd):
    if os.path.exists(out + ".ok"): return
    w, m, _ = run(name, cmd); open(out + ".ok", "w").close()
    record(stage="index", tool=name, seconds=round(w, 1), peak_gb=round(m, 2))

def index():
    once("ref.sm", "suremap_index", [B + "suremap", "index", "ref.fa", "ref.sm"])
    once("ref.col", "columba_index", [B + "columba_build", "-r", "ref.col", "-f", "ref.fa"])

def reads():
    for i, e in enumerate((0.01, 0.03, 0.05)):
        f = "w_%s.fq" % e
        if not os.path.exists(f):
            subprocess.check_call([sys.executable, H + "/simulate.py", "ref.fa", f + ".tmp", "200000", "150", str(e), "0.1", str(11 + i)])
            os.rename(f + ".tmp", f)

SM = lambda t, f, o: [B + "suremap", "map", "-a", "-t", str(t), "-e", "0.05", "-o", o, "ref.sm", f]
CO = lambda t, f, o: [B + "columba", "-r", "ref.col", "-f", f, "-I", "95", "-t", str(t), "-o", o]

def speed():
    for s in SETS:
        f = s + ".fq"
        for t in THREADS:
            T, M = {"suremap": [], "columba": []}, {"suremap": 0, "columba": 0}
            for r in range(REPS):
                jobs = [("suremap", SM(t, f, "S.sam"), r"reads in ([\d.e+-]+) s"), ("columba", CO(t, f, "C.sam"), r"finished mapping in ([\d.]+)s")]
                for tool, cmd, pat in jobs if r % 2 else jobs[::-1]:
                    _, m, log = run("%s_%s_t%d_r%d" % (tool, s, t, r), cmd)
                    T[tool].append(float(re.search(pat, log).group(1))); M[tool] = max(M[tool], m)
            med = {k: statistics.median(v) for k, v in T.items()}
            record(stage="speed", reads=s, threads=t, seconds=T, median=med, ratio=round(med["columba"] / med["suremap"], 2), peak_gb={k: round(v, 2) for k, v in M.items()})
        out = subprocess.check_output([sys.executable, H + "/compare_sam.py", "S.sam", "C.sam"]).decode()
        open("logs/agree_%s.txt" % s, "w").write(out); print(out.split("\n  ")[0], flush=True)
        record(stage="agreement", reads=s, **extra_locations())

def best_hits(path):
    out = {}
    for l in open(path):
        if l[0] == "@": continue
        g = l.rstrip("\n").split("\t"); hits = out.setdefault(g[0], [])
        if int(g[1]) & 4: continue
        span = sum(int(n) for n, o in re.findall(r"(\d+)([MIDNSHP=X])", g[5]) if o in "MDN=X")
        hits.append((int(re.search(r"NM:i:(\d+)", l).group(1)), g[2], int(g[1]) & 16, int(g[3]), span))
    return {k: [h for h in v if h[0] == min(x[0] for x in v)] for k, v in out.items()}

def extra_locations():
    """Best locations only one tool reports, and how many cover a reference letter other than ACGT
    (SureMap 2 counts those as mismatches; Columba replaces them with a base)."""
    a, b = best_hits("S.sam"), best_hits("C.sam"); r = dict(total=len(a), same=0, distance_differs=0); extra = {}
    for name, x, y in (("only_suremap", a, b), ("only_columba", b, a)):
        extra[name] = [(k, h) for k in x for h in x[k] if x[k] and y.get(k) and x[k][0][0] == y[k][0][0]
                       and not any(h[1:3] == g[1:3] and abs(h[3] - g[3]) <= 10 for g in y[k])]
    bad = {k for v in extra.values() for k, _ in v}
    for k in a:
        d = [v[k][0][0] if v.get(k) else None for v in (a, b)]
        if d[0] != d[1]: r["distance_differs"] += 1
        elif k not in bad: r["same"] += 1
    need = {}
    for v in extra.values():
        for _, h in v: need.setdefault(h[1], []).append(h)
    odd = set()
    def scan(name, seq):
        for h in need.get(name, []):
            if seq[h[3] - 1:h[3] - 1 + h[4]].upper().translate(DROP):odd.add(h)
    name, parts = None, []
    for l in open("ref.fa") if need else []:
        if l[0] == ">":
            if name in need: scan(name, "".join(parts))
            name, parts = l[1:].split()[0], []
        elif name in need: parts.append(l.strip())
    if name in need: scan(name, "".join(parts))
    for n, v in extra.items(): r[n] = len(v); r[n + "_with_unknown_base"] = sum(h in odd for _, h in v)
    return r

def alignments(path):
    """read -> (contig, 0-based position, reverse, NM) of the primary alignment"""
    p = subprocess.Popen([B + "samtools", "view", "-F", "2308", path], stdout=subprocess.PIPE, universal_newlines=True)
    out = {}
    for l in p.stdout:
        g = l.rstrip("\n").split("\t"); nm = re.search(r"\tNM:i:(\d+)", l)
        clip = sum(int(n) for n in re.findall(r"(\d+)[SH]", g[5]))
        out[g[0]] = (g[2], int(g[3]) - 1, bool(int(g[1]) & 16), int(nm.group(1)) if nm else None, clip)
    if p.wait(): sys.exit("samtools failed on " + path)
    return out

def others():
    once("ref.gem", "gem_index", [B + "gem-indexer", "-i", "ref.fa", "-o", "ref"])
    os.makedirs("ytmp", exist_ok=True)
    once("ref.yara", "yara_index", [B + "yara_indexer", "ref.fa", "-o", "ref.yara", "-td", "ytmp"])
    tools = {"suremap": lambda t, f: (SM(t, f, "o.sam"), "o.sam"), "columba": lambda t, f: (CO(t, f, "o.sam"), "o.sam"),
             "gem3": lambda t, f: ([B + "gem-mapper", "-I", "ref.gem", "-i", f, "-t", str(t), "-e", "0.05", "-o", "o.sam"], "o.sam"),
             "yara": lambda t, f: ([B + "yara_mapper", "ref.yara", f, "-t", str(t), "-e", "5", "-o", "o.bam"], "o.bam")}
    for s in SETS:
        few = s + ".few.fq"
        with open(s + ".fq") as f, open(few, "w") as g: g.writelines(next(f) for _ in range(400))
        n = sum(1 for _ in open(s + ".fq")) // 4; best = None
        for tool, make in tools.items():
            for t in THREADS:
                full, load, mem = [], [], 0
                for r in range(3):
                    w0, _, _ = run("%s_%s_few" % (tool, s), make(t, few)[0]); cmd, out = make(t, s + ".fq")
                    w, m, _ = run("%s_%s_t%d_wall" % (tool, s, t), cmd); full.append(w); load.append(w0); mem = max(mem, m)
                record(stage="others", tool=tool, reads=s, threads=t, wall=full, wall_100_reads=load,
                       mapping_seconds=round(statistics.median(full) - statistics.median(load), 2), peak_gb=round(mem, 2))
            a = alignments(out)
            if tool == "suremap": best = a
            r = dict(stage="accuracy", tool=tool, reads=s, total=n, mapped=len(a))
            if s != "real150":
                near = 0
                for k, v in a.items():
                    q = k.split("|"); near += q[1] == v[0] and abs(int(q[2]) - v[1]) <= 100
                r["within_100bp"] = near
            r["mapped_where_suremap_maps"] = sum(k in a for k in best)
            r["same_distance_unclipped"] = sum(k in a and a[k][3] == v[3] and a[k][4] == 0 for k, v in best.items())
            record(**r)

for stage in sys.argv[2:]:
    {"check": check, "index": index, "reads": reads, "speed": speed, "others": others}[stage]()
    print("STAGE_DONE", stage, time.strftime("%F %T"), flush=True)
