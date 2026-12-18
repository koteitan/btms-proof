#!/usr/bin/env python3
"""A history from T^(3) along which the pivot depth of reflect_check.py grows without bound. See btms-wf.md.

    T^(3)[2] = (0)(1)(2)(3)
    [1]      = (0)(1)(2)(2)
    [1]      = (0)(1)(2)(1)(2)
    [m], cut to m+4 columns: (0)(1)(2)(1)(1)^m        (one zero column, last column (1))
then repeat: S -> S[1], cut S[1] at the longest prefix whose last column (1) jumps over the seam
(bad root before column X-1) with the deepest pivot edge. Cutting is a sequence of [0] steps.

The table starts as the rows table of reflect_check.py with K sublevels. The depth grows by 1 at each
round and reaches m+1; with K <= m the pivot edge is missing at some round.
With "omega" (ordinal rows, the cut below a limit row leaves T = number of columns finite rows; see
reflect_check.py) the finite part of the pivot strength is printed instead; it stays positive.

usage: depth_chain.py M [K | omega | omegaN]   (omegaN: the cut below a limit leaves the constant N finite rows)
"""
import sys

import btms
import reflect_check as rc


def pivot_depth(T, sig):
    r = rc.rule_btms(T, 1)[1]
    t = len(T[-1]) - 1
    v = sig[len(T) - 1][r]
    if v < 0:
        return r, None
    if rc.CUT_T is not None:
        return r, "w*%d+%d" % divmod(v, rc.M)
    return r, t * rc.K + rc.K - 1 - v


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 1
    m = int(argv[1])
    omega = len(argv) > 2 and argv[2].startswith("omega")
    if omega:
        rc.CUT_T = "X" if argv[2] == "omega" else int(argv[2][5:])
    else:
        rc.K = int(argv[2]) if len(argv) > 2 else 100
    S = tuple(tuple(c) for c in btms.initial(3))
    sig = rc.initial_table(3, "omega" if omega else "rows")
    for a, keep in [(2, 4), (1, 4), (1, 5), (m, m + 4)]:
        R, r = rc.rule_btms(S, a)
        sig, _ = rc.step_table(sig, len(S), r, a)
        S, sig = tuple(tuple(c) for c in R)[:keep], sig[:keep]
        print("%5d columns  %s" % (len(S), btms.show(S)))
    while True:
        R, r = rc.rule_btms(S, 1)
        new, _ = rc.step_table(sig, len(S), r, 1)
        if new is None:
            print("no pivot edge at %s[1]" % btms.show(S))
            return 0
        R = tuple(tuple(c) for c in R)
        best = None
        for z in range(len(S) - 1, len(R)):
            P = R[: z + 1]
            if P[-1] != (1,):
                continue
            rr, d = pivot_depth(P, new[: z + 1])
            if rr >= len(S) - 1:
                continue
            if d is None:
                best = (None, z, rr)
                break
            v = new[z][rr]
            if best is None or v <= best[3]:
                best = (d, z, rr, v)
        if best is None:
            print("no jump over the seam; stop")
            return 0
        d, z, rr = best[:3]
        S, sig = R[: z + 1], new[: z + 1]
        print("%5d columns  bad root %d  pivot depth %s  last block %s"
              % (len(S), rr, "none (pivot edge missing)" if d is None else d,
                 btms.show(S[max(i for i, c in enumerate(S) if not c):])))
        if d is None:
            return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
