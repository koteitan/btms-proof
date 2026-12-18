#!/usr/bin/env python3
"""Where the row-1 jump edges of new columns come from, in the 2-row steps reachable from T^(1..4).

For each expansion S -> S[n] (brackets 1 and 2, breadth-first, results cut to LEN columns) it names the case
of btms-wf.md (A: t = 0, k = 1; B: t = 0, k >= 2; C: t = 1, k = 1; D: t = 1, k >= 2) and, for each new
column z' whose own expansion has t = 1, S_{z'1} = 1 and k >= 2 (a row-1 jump edge of Pi), the column u of
S it copies (u = r + ((z' - r) mod L)):
  copy, same k and |Q|   u != r, and u has a row-1 jump with the same k and the same |Q|
  copy, different        u != r otherwise
  seam                   u = r

usage: jump_sources.py LEN
"""
import sys
from collections import Counter, deque

import btms


def jump(S, z):
    _, inf = btms.expand([tuple(c) for c in S[: z + 1]], 1)
    return inf


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 1
    LEN = int(argv[1])
    stat, example = Counter(), {}
    seen, queue = set(), deque()
    for i in range(1, 5):
        T = tuple(tuple(c) for c in btms.initial(i))
        seen.add(T)
        queue.append(T)
    while queue:
        S = queue.popleft()
        if S and S[-1]:
            X = len(S)
            for n in (1, 2):
                R, inf = btms.expand(list(S), n)
                t, k, r = inf["t"], inf["k"], inf["r"]
                L = X - 1 - r
                case = "case t=%d %s" % (t, "k=1" if k == 1 else "k>=2")
                if t <= 1:
                    case = "ABCD"[2 * t + (k >= 2)]
                stat[case] += 1
                for z in range(X - 1, len(R)):
                    if len(R[z]) < 2 or R[z][1] != 1:
                        continue
                    j = jump(R, z)
                    if j["t"] != 1 or j["k"] < 2:
                        continue
                    u = r + (z - r) % L
                    if u == r:
                        key = (case, "seam")
                    else:
                        ju = jump(S, u)
                        same = (ju["t"] == 1 and ju["k"] == j["k"]
                                and z + 1 - j["c"][0] == u + 1 - ju["c"][0])
                        key = (case, "copy, same k and |Q|" if same else "copy, different")
                    stat[key] += 1
                    example.setdefault(key, "%s[%d] column %d" % (btms.show(S), n, z))
                R = tuple(tuple(c) for c in R)[:LEN]
                if R not in seen:
                    seen.add(R)
                    queue.append(R)
        if S[:-1] and S[:-1] not in seen:
            seen.add(S[:-1])
            queue.append(S[:-1])
    print("2-row steps from T^(1..4), cut to %d columns:" % LEN)
    for key in sorted(stat, key=str):
        print("  %-40s %7d  %s" % (key, stat[key], example.get(key, "")))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
