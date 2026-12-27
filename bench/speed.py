#!/usr/bin/env python3
"""Time suremap against Columba (all-best, <=5% edits). Reports median mapping time
excluding index loading, as logged by each tool. speed.py suremap columba sm_index col_index reads..."""
import re, statistics, subprocess, sys
sm, col, smi, coli, files = *sys.argv[1:5], sys.argv[5:]
for f in files:
    for t in (1, 8):
        a, b = [], []
        for rep in range(5):
            e = subprocess.run([sm, "map", "-a", "-t", str(t), "-e", "0.05", "-o", "S.sam", smi, f], stderr=subprocess.PIPE, universal_newlines=True).stderr
            a.append(float(re.search(r"reads in ([\d.]+) s", e).group(1)))
            o = subprocess.run([col, "-r", coli, "-f", f, "-I", "95", "-t", str(t), "-o", "C.sam"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True).stdout
            b.append(float(re.search(r"finished mapping in ([\d.]+)s", o).group(1)))
        x, y = statistics.median(a), statistics.median(b)
        print("%-12s t=%d  suremap %.2f [%.2f-%.2f] s  columba %.2f [%.2f-%.2f] s  ratio %.2f" % (f, t, x, min(a), max(a), y, min(b), max(b), y / x), flush=True)
    print(subprocess.check_output(["python3", sys.path[0] + "/compare_sam.py", "S.sam", "C.sam"]).decode().split("\n  ")[0], flush=True)
