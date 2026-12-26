#!/usr/bin/env python3
"""timeit.py OUT.tsv LABEL CMD...  Records wall s, CPU s and peak RSS (GiB) of the largest process."""
import resource, subprocess, sys, time
out, label, cmd = sys.argv[1], sys.argv[2], sys.argv[3:]
t = time.time()
rc = subprocess.call(cmd)
wall = time.time() - t
r = resource.getrusage(resource.RUSAGE_CHILDREN)
line = "%s\trc=%d\twall_s=%.1f\tcpu_s=%.1f\tpeak_gib=%.2f" % (
    label, rc, wall, r.ru_utime + r.ru_stime, r.ru_maxrss / 2**20)
with open(out, "a") as f:
    f.write(line + "\n")
print(line)
sys.exit(rc if rc >= 0 else 128 - rc)
