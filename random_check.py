#!/usr/bin/env python3
"""Random long histories for the ordinal-row tables of reflect_check.py. See btms-wf.md.

Each trial starts at T^(INIT) with the omega initial table. Each step expands S -> S[a] (a = 1, 1, 2, 3
chosen at random) and cuts the result to a random length between len(S) and min(len(S[a]), CAP); the cut
is a sequence of [0] steps. A zero last column is deleted first. When S[a] is longer than CAP, the step
instead cuts S to a random shorter prefix. A failure is a step whose pivot edge is missing.

The cut below a limit row omega*y uses omega*(y-1) + nu with nu = the number of columns ("X") or a
constant nu.

usage: random_check.py NU INIT TRIALS STEPS CAP SEED     (NU = X or an integer)
"""
import random
import sys
import time

import btms
import reflect_check as rc


def main(argv):
    if len(argv) < 7:
        print(__doc__)
        return 1
    nu = argv[1]
    INIT, TRIALS, STEPS, CAP, SEED = map(int, argv[2:7])
    rc.CUT_T = "X" if nu == "X" else int(nu)
    random.seed(SEED)
    fails = 0
    least = None
    t0 = time.time()
    for trial in range(TRIALS):
        S = tuple(tuple(c) for c in btms.initial(INIT))
        sig = rc.initial_table(INIT, "omega")
        for step in range(STEPS):
            while S and not S[-1]:
                S, sig = S[:-1], sig[:-1]
            if len(S) < 2:
                break
            a = random.choice((1, 1, 2, 3))
            R, r = rc.rule_btms(S, a)
            new, rho = rc.step_table(sig, len(S), r, a)
            if new is None:
                fails += 1
                print("no pivot edge: trial %d step %d: %s[%d]" % (trial, step, btms.show(S), a))
                break
            y, d = divmod(rho, rc.M)
            if y == 0 and (least is None or d < least[0]):
                least = (d, btms.show(S))
            R = tuple(tuple(c) for c in R)
            lo, hi = len(S), min(len(R), CAP)
            if hi < lo:
                k = random.randint(2, len(S) - 1)
                S, sig = S[:k], sig[:k]
                continue
            k = random.randint(lo, hi)
            S, sig = R[:k], new[:k]
    print("nu=%s T^(%d): %d trials x %d steps, at most %d columns, seed %d: %d steps without a pivot edge"
          % (nu, INIT, TRIALS, STEPS, CAP, SEED, fails))
    if least:
        print("smallest pivot strength below omega: %d at %s" % least)
    print("%.0fs" % (time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
