#!/usr/bin/env python3
"""The smallest table over all histories (Pi_BFS of btms-wf.md) and the shape of its edges.

Pi_BFS is the table of reflect_check.search with the omega initial table and the cut nu = X: a breadth-first
search from T^(1..INIT) over brackets 1 and 2 and deletions, cutting matrices longer than LEN columns,
where a matrix reached again takes the componentwise minimum and is searched again when it changed.

For every matrix (other than T^(i)) and every column z it classifies the edges z -> n by the shape of the
matrix (h = height of z, the number of nonzero entries):

  parent      n = P_y(z), y < h                                   is the strength >= omega*(y+1)?
  sibling     n on the P_{y-1}-chain of z (all p < z for y = 0) before P_y(z), S_ny = S_zy > 0
                                                                   is the strength >= omega*(y+1)?
  height-row  n on the P_{h-1}-chain of z with S_nh = 0 (n has height <= h)
                                                                   finite part above omega*h: 0 or >= 1?
              split by height(n) = h or < h
  taller      n on the P_{h-1}-chain of z, height(n) > h, before the first column of height <= h
                                                                   finite part above omega*h: 0 or >= 1?

It then lists, for the same-height relations (H: n on the P_{h-1}-chain of z with height h, before the first
column of height < h; sib: n on the P_{h-2}-chain of z (all p < z for h = 1) before P_{h-1}(z), with height h and
S_{n,h-1} = S_{z,h-1}), the least budget d (strength - omega*h) and the least d - f for candidate formulas f.

usage: bfsmin_check.py INIT LEN [SECONDS]
"""
import sys
from collections import Counter, defaultdict

import btms
import reflect_check as rc
import tree_cmp

M = rc.M


def chain(P, y, z):
    """the P_{y-1}-chain of z from its first element (all p < z, nearest first, for y = 0)"""
    if y == 0:
        return list(range(z - 1, -1, -1))
    out = []
    p = P[y - 1][z] if y - 1 < len(P) else None
    while p is not None:
        out.append(p)
        p = P[y - 1][p]
    return out


def classify(tab):
    stat = defaultdict(Counter)
    example = {}

    def note(key, ok, S, z, n, v):
        stat[key][ok] += 1
        example.setdefault((key, ok), "%s: column %d -> %d at %s" % (btms.show(S), z, n, "w*%d+%d" % divmod(v, M)))

    for S, sig in tab.items():
        if len(S) < 2 or S == tuple(tuple(c) for c in btms.initial(len(S))):
            continue
        P = tree_cmp.parents(S)
        s = lambda x, y: S[x][y] if y < len(S[x]) else 0
        for z in range(len(S)):
            h = len(S[z])
            for y in range(h):
                par = P[y][z]
                v = sig[z][par]
                note(("parent", y), "full" if v >= (y + 1) * M else "below", S, z, par, v)
                for n in chain(P, y, z):
                    if n == par:
                        break
                    if s(n, y) == s(z, y):
                        v = sig[z][n]
                        note(("sibling", y), "full" if v >= (y + 1) * M else "below", S, z, n, v)
            if h == 0:
                continue
            reached_low = False
            for n in chain(P, h, z):
                v = sig[z][n]
                d = v - h * M
                if len(S[n]) > h:
                    if not reached_low:
                        note(("taller", h), "d>=1" if d >= 1 else "d=0", S, z, n, v)
                    continue
                kind = "same height" if len(S[n]) == h else "lower"
                note(("height-row", h, kind), "d>=1" if d >= 1 else "d=0", S, z, n, v)
                reached_low = True
    return stat, example


CANDIDATES = {
    "0": lambda S, z, n: 0,
    "z - n": lambda S, z, n: z - n,
    "S_z0 - S_n0": lambda S, z, n: S[z][0] - S[n][0],
    "S_z0": lambda S, z, n: S[z][0],
    "X - n": lambda S, z, n: len(S) - n,
    "X - z": lambda S, z, n: len(S) - z,
}


def budgets(tab):
    least = {}
    for S, sig in tab.items():
        if len(S) < 2 or S == tuple(tuple(c) for c in btms.initial(len(S))):
            continue
        P = tree_cmp.parents(S)
        for z in range(len(S)):
            h = len(S[z])
            if h == 0:
                continue
            rel = []
            for n in chain(P, h, z):
                if len(S[n]) < h:
                    break
                if len(S[n]) == h:
                    rel.append(("H", n))
            for n in chain(P, h - 1, z):
                if n == P[h - 1][z]:
                    break
                if len(S[n]) == h and S[n][h - 1] == S[z][h - 1]:
                    rel.append(("sib", n))
            for kind, n in rel:
                d = sig[z][n] - h * M
                for name, f in CANDIDATES.items():
                    key = (kind, h, name)
                    v = d - f(S, z, n)
                    if key not in least or v < least[key][0]:
                        least[key] = (v, "%s: column %d -> %d, d = %d" % (btms.show(S), z, n, d))
    return least


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 1
    INIT, LEN = int(argv[1]), int(argv[2])
    seconds = int(argv[3]) if len(argv) > 3 else 3600
    rc.CUT_T = "X"
    tab, fails, _, steps, left, sec = rc.search(rc.RULES["btms"], INIT, 2, LEN, seconds, "omega", cut=True)
    print("Pi_BFS from T^(1..%d), cut to %d columns: %d matrices, %d steps, %s, %.0fs; steps without a pivot edge: %d"
          % (INIT, LEN, len(tab), steps, "complete" if left == 0 else "stopped with %d in the queue" % left,
             sec, len(fails)))
    stat, example = classify(tab)
    for key in sorted(stat, key=str):
        print(key, dict(stat[key]))
        for ok in stat[key]:
            print("    %s e.g. %s" % (ok, example[(key, ok)]))
    print("least budget d - f of same-height relations:")
    for key, (v, ex) in sorted(budgets(tab).items(), key=str):
        print("  %-4s h=%d  f = %-12s %3d   e.g. %s" % (key + (v, ex)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
