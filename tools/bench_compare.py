#!/usr/bin/env python3
# CamClip v1. SPDX-License-Identifier: MIT
#
# bench_compare.py: two builds of the benchmark workload set side by side (tools/bench_workload).
#
#   bench_compare.py A B           two files (CSV of --csv, or logs with BENCHCSV lines), A the
#                                  reference, B the build under test
#   bench_compare.py LOG           one log with both builds (CTest bench_workload_ab): A is the
#                                  build "ref", B the build "current"
#   --a NAME --b NAME              the build names to take as A and B (from the build column)
#   --sort ratio                   rows by the ratio B / A of the medians, the largest first
#
# For each workload and size: the median and min of A and B in ms (over several runs of a build,
# the median of their medians and the min of their mins), B / A of the medians and of the mins,
# and whether the digests of the results are the same (bit-identical results; compare digests
# only within one host). At the end the geometric mean of the ratios of the medians, and the rows
# whose digest or status differs. Python 3 standard library only.

import math
import sys


def read(path):
    rows = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            i = line.find("BENCHCSV,")
            if i >= 0:
                line = line[i + len("BENCHCSV,"):]
            elif line.startswith("build,") or line.count(",") != 9:
                continue
            p = line.split(",")
            if len(p) != 10:
                continue
            try:
                rows.append({"build": p[0], "name": p[1], "size": int(p[2]), "runs": int(p[3]),
                             "median": float(p[4]), "min": float(p[5]), "in": int(p[6]), "out": int(p[7]),
                             "status": p[8], "digest": p[9]})
            except ValueError:
                continue
    return rows


def combine(rows):
    """(name, size) -> summary over every run of one build, in the order first seen."""
    out = {}
    for r in rows:
        k = (r["name"], r["size"])
        s = out.setdefault(k, {"medians": [], "min": math.inf, "digests": set(), "status": set(), "out": r["out"]})
        s["medians"].append(r["median"])
        s["min"] = min(s["min"], r["min"])
        s["digests"].add(r["digest"])
        s["status"].add(r["status"])
    for s in out.values():
        m = sorted(s["medians"])
        n = len(m)
        s["median"] = m[n // 2] if n % 2 else 0.5 * (m[n // 2 - 1] + m[n // 2])
    return out


def main(argv):
    args, files, a_name, b_name, sort = list(argv), [], None, None, None
    while args:
        x = args.pop(0)
        if x == "--a" and args:
            a_name = args.pop(0)
        elif x == "--b" and args:
            b_name = args.pop(0)
        elif x == "--sort" and args:
            sort = args.pop(0)
        elif x in ("-h", "--help"):
            print(__doc__ or open(__file__).read().split("\n\n")[0])
            return 0
        else:
            files.append(x)
    if len(files) == 1:
        rows = read(files[0])
        a_rows = [r for r in rows if r["build"] == (a_name or "ref")]
        b_rows = [r for r in rows if r["build"] == (b_name or "current")]
    elif len(files) == 2:
        a_rows, b_rows = read(files[0]), read(files[1])
        if a_name:
            a_rows = [r for r in a_rows if r["build"] == a_name]
        if b_name:
            b_rows = [r for r in b_rows if r["build"] == b_name]
    else:
        print("usage: bench_compare.py A B | LOG [--a NAME] [--b NAME] [--sort ratio]", file=sys.stderr)
        return 2
    if not a_rows or not b_rows:
        print("bench_compare.py: no rows for A (%d) or B (%d)" % (len(a_rows), len(b_rows)), file=sys.stderr)
        return 2
    A, B = combine(a_rows), combine(b_rows)
    keys = [k for k in A if k in B]
    ratio = lambda k: B[k]["median"] / A[k]["median"] if A[k]["median"] > 0 else math.inf
    if sort == "ratio":
        keys.sort(key=ratio, reverse=True)
    w = max([len(k[0]) for k in keys] + [8])
    print("%-*s %7s %12s %12s %12s %12s %8s %8s  %s" % (w, "workload", "size", "A median", "B median", "A min", "B min",
                                                       "B/A med", "B/A min", "result"))
    logs, differ = [], []
    for k in keys:
        a, b = A[k], B[k]
        rm = ratio(k)
        rn = b["min"] / a["min"] if a["min"] > 0 else math.inf
        same = len(a["digests"]) == 1 and a["digests"] == b["digests"]
        stat = "/".join(sorted(b["status"]))
        note = "same" if same else "DIFFERS"
        if a["status"] != b["status"]:
            note += " status %s -> %s" % ("/".join(sorted(a["status"])), stat)
        if not same or a["status"] != b["status"]:
            differ.append(k)
        if rm > 0 and math.isfinite(rm):
            logs.append(math.log(rm))
        print("%-*s %7d %12.4f %12.4f %12.4f %12.4f %8.3f %8.3f  %s" % (w, k[0], k[1], a["median"], b["median"],
                                                                      a["min"], b["min"], rm, rn, note))
    only_a = [k for k in A if k not in B]
    only_b = [k for k in B if k not in A]
    gm = math.exp(sum(logs) / len(logs)) if logs else float("nan")
    print("%d workloads compared; geometric mean of B/A (medians) %.3f; %d with a different result or status"
          % (len(keys), gm, len(differ)))
    if only_a or only_b:
        print("only in A: %d, only in B: %d" % (len(only_a), len(only_b)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
