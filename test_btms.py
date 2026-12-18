#!/usr/bin/env python3
"""Exhaustive (non-random) tests of btms.py with branch coverage.

S1: every matrix reachable from T^(0..INIT_MAX) by steps S -> S[a], a in 0..A_MAX, whose length
    stays <= LEN_MAX along the way (breadth-first, complete within these bounds).
S2: every matrix whose column 0 is zero and whose columns are positive prefixes, with at most
    S2_COLS columns, column height <= S2_H and entries <= S2_V, for each a in 0..S2_A.
S3: hand-picked inputs for the branches S1 and S2 miss.
S4: hand-picked standard matrices for the branches the standard inputs of the closure check miss.

For every test case (S, a) this script
  * runs a literal transcription of BashicuHyudora's code (rev 68127) and btms.expand(),
    checks that they agree, and records which branches of each were taken;
  * on S1, checks the lemmas used by the standard-form checker.
Then it validates the standard-form checker (derivations are replayed; the accepted set is
compared with all prefixes reached by a larger forward search) and the comparator, and checks
that every expansion goes strictly down (S[a] < S) and that standard forms are closed under
expansion (S standard => S[a] standard, with a replayed derivation).
"""
import itertools
import sys
import time
from collections import Counter, defaultdict, deque

import btms

INIT_MAX, A_MAX, LEN_MAX = 6, 3, 7
S2_COLS, S2_H, S2_V, S2_A = 4, 3, 2, 2
# S3: hand-picked inputs for branches that S1 and S2 do not reach (found by a targeted search)
S3 = ["(0)(1,1)(2,2)(3,1)(3,3,1)"]  # M_j cell with j<l<inf
# S4: standard matrices for branches that the small standard inputs of the closure check miss
# (found by a breadth-first search from T^(0..9), brackets <= 3, length <= 12)
S4 = ["(0)(1)(2,1)(3,2,1)(4,1)(3,2,1)(3,2)(4,3,1)(5,2)(4,3,1)",  # M_j cell with l=j
      "(0)(1)(2,1)(3,2,1)(4,2)(5,3,1)(6)(7,1)(5,3,1)",          # M_j cell with l=inf
      "(0)(1)(2,1)(3,2,1)(4,3,2)(5,1)(4,3,2)"]                  # A=0 with q<kappa<inf
# prefix cross-check: forward search up to length PRE_BFS_LEN, all prefixes of length <= PRE_LEN
PRE_BFS_LEN, PRE_LEN = 11, 6
# monotone decrease and closure under expansion: brackets 0..CL_A
CL_A = 4

# ------------------------------------------------------------------ literal transcription of the code
CODE_BRANCHES = [
    "C01 if 0<B[D4,D5] & B[D4,D5+1]=0",
    "C02 if B[D4-D6,D7]<B[D4,D7]-C[D7]",
    "C03 if D7<D5",
    "C04 if D8=0",
    "C05 if B[D13,D14]<B[D12,D14]-C3[D14]",
    "C06 if D11=D14",
    "C07 if 0<B2[D13,D11] & B2[D12,D11]=0",
    "C08 if B[D4,D5]=1 & D9>1",
    "C09 if 0<B2[D4-D8+D16,D17]",
    "C10 if D17<D5 (D18)",
    "C11 if B[D4-D6+D16,D17]=B[D4-D8+D16,D17]-D18",
    "C12 if D16=D8 & D17=D5",
    "C13 if D19=0",
    "C14 if B(D4,D5)>1",
    "C15 if 0<B[D4,D21+1]",
    "C16 if 0<B2[D4-D20,D23]",
    "L22 for D22=1 to A*D20",
]
CCOV = Counter()


def br(label, cond):
    CCOV[label + (" : T" if cond else " : F")] += 1
    return cond


def code_step(cols, A):
    B = defaultdict(int)
    B2 = defaultdict(int)
    C = defaultdict(int)
    C2 = defaultdict(int)
    C3 = defaultdict(int)
    D3 = max([len(c) for c in cols] + [0]) + 2
    for x, c in enumerate(cols, 1):
        for y, v in enumerate(c, 1):
            B[x, y] = v
    D4 = len(cols)
    D8 = D9 = D19 = D20 = 0
    D5 = 1
    while D5 <= D3:
        if br(CODE_BRANCHES[0], 0 < B[D4, D5] and B[D4, D5 + 1] == 0):
            D6 = 0
            while D6 <= D4 - 1:
                D7 = 1
                while D7 <= D5:
                    if br(CODE_BRANCHES[1], B[D4 - D6, D7] < B[D4, D7] - C[D7]):
                        if br(CODE_BRANCHES[2], D7 < D5):
                            C[D7] = B[D4, D7] - B[D4 - D6, D7]
                        else:
                            if br(CODE_BRANCHES[3], D8 == 0):
                                D8 = D6
                            D9 += 1
                            C2[D9] = D6
                            for D10 in range(1, D5 + 1):
                                B2[D4 - D6, D10] = D9
                            for D11 in range(1, D5 + 1):
                                for D12 in range(D4 - D6, D4 + 1):
                                    D13 = D12
                                    while D13 >= D4 - D6:
                                        D14 = 1
                                        while D14 <= D11:
                                            if br(CODE_BRANCHES[4], B[D13, D14] < B[D12, D14] - C3[D14]):
                                                if br(CODE_BRANCHES[5], D11 == D14):
                                                    if br(CODE_BRANCHES[6], 0 < B2[D13, D11] and B2[D12, D11] == 0):
                                                        B2[D12, D11] = D9
                                                    D13 = D4 - D6
                                                else:
                                                    C3[D14] = B[D12, D14] - B[D13, D14]
                                            else:
                                                D14 = D11
                                            D14 += 1
                                        D13 -= 1
                                    for D15 in range(1, D5 + 1):
                                        C3[D15] = 0
                            if br(CODE_BRANCHES[7], B[D4, D5] == 1 and D9 > 1):
                                D16 = 0
                                while D16 <= D8:
                                    D17 = 1
                                    while D17 <= D5:
                                        D18 = 0
                                        if br(CODE_BRANCHES[8], 0 < B2[D4 - D8 + D16, D17]):
                                            if br(CODE_BRANCHES[9], D17 < D5):
                                                D18 = B[D4 - C2[B2[D4 - D8 + D16, D17]], D17] - B[D4 - D6, D17]
                                        if br(CODE_BRANCHES[10], B[D4 - D6 + D16, D17] == B[D4 - D8 + D16, D17] - D18):
                                            if br(CODE_BRANCHES[11], D16 == D8 and D17 == D5):
                                                D19 = 0
                                        else:
                                            D16 = D8
                                            D17 = D5
                                            D6 = D4
                                            D19 = 1
                                        D17 += 1
                                    D16 += 1
                                if br(CODE_BRANCHES[12], D19 == 0):
                                    D20 = D6
                                else:
                                    D19 = 0
                            else:
                                if br(CODE_BRANCHES[13], B[D4, D5] > 1):
                                    D20 = D6
                                    D6 = D4
                                else:
                                    D20 = D6
                    else:
                        D7 = D5
                    D7 += 1
                D6 += 1
            D5 = D3
        D5 += 1
    for D21 in range(1, D3 + 1):
        if br(CODE_BRANCHES[14], 0 < B[D4, D21 + 1]):
            C[D21] = B[D4, D21] - B[D4 - D20, D21]
    br(CODE_BRANCHES[16], A * D20 >= 1)
    for D22 in range(1, A * D20 + 1):
        for D23 in range(1, D3 + 1):
            if br(CODE_BRANCHES[15], 0 < B2[D4 - D20, D23]):
                B[D4, D23] = B[D4 - D20, D23] + C[D23]
                B2[D4, D23] = B2[D4 - D20, D23]
            else:
                B[D4, D23] = B[D4 - D20, D23]
        D4 += 1
    D4 -= 1
    out = []
    for x in range(1, D4 + 1):
        col = [B[x, y] for y in range(1, D3 + 1)]
        while col and col[-1] == 0:
            col.pop()
        out.append(tuple(col))
    return out


# ------------------------------------------------------------------ test sets
def build_S1():
    seen = set()
    cases = []
    dq = deque(tuple(btms.initial(m)) for m in range(INIT_MAX + 1))
    while dq:
        S = dq.popleft()
        if S in seen:
            continue
        seen.add(S)
        if not S:
            continue
        for a in range(A_MAX + 1):
            R, _ = btms.expand(list(S), a)
            cases.append((S, a))
            R = tuple(R)
            if len(R) <= LEN_MAX and R not in seen:
                dq.append(R)
    return seen, cases


def build_S2():
    cols = [()]
    for h in range(1, S2_H + 1):
        cols += [tuple(c) for c in itertools.product(range(1, S2_V + 1), repeat=h)]
    cases = []
    for X in range(1, S2_COLS + 1):
        for rest in itertools.product(cols, repeat=X - 1):
            S = ((),) + rest
            for a in range(S2_A + 1):
                cases.append((S, a))
    return cases


def run_cases(name, cases):
    btms.COV = Counter()
    CCOV.clear()
    bad = 0
    for S, a in cases:
        x = code_step(list(S), a)
        y, _ = btms.expand(list(S), a)
        if x != y:
            bad += 1
            if bad <= 3:
                print("  MISMATCH", btms.show(S), a, btms.show(x), btms.show(y))
    return bad, btms.COV, Counter(CCOV)


def table(title, labels, covs, suffixes=("",)):
    print("\n" + title)
    names = list(covs)
    print("  %-62s" % "branch" + "".join("%12s" % n for n in names))
    missing = []
    for lab in labels:
        for suf in suffixes:
            key = lab + suf
            row = [covs[n][key] for n in names]
            if sum(row) == 0:
                missing.append(key)
            print("  %-62s" % key + "".join("%12d" % v for v in row))
    return missing


def main():
    sys.setrecursionlimit(100000)
    t0 = time.time()
    S1_set, S1 = build_S1()
    S2 = build_S2()
    print("S1: %d standard matrices, %d cases (init<=%d, a<=%d, len<=%d)" % (len(S1_set), len(S1), INIT_MAX, A_MAX, LEN_MAX))
    print("S2: %d cases (cols<=%d, height<=%d, entries<=%d, a<=%d)" % (len(S2), S2_COLS, S2_H, S2_V, S2_A))

    bad1, cov1, ccov1 = run_cases("S1", S1)
    bad2, cov2, ccov2 = run_cases("S2", S2)
    S3c = [(tuple(btms.parse(m)), a) for m in S3 for a in range(S2_A + 1)]
    bad3, cov3, ccov3 = run_cases("S3", S3c)
    print("S3: %d cases (hand-picked)" % len(S3c))
    print("\ncode vs definition: S1 mismatches %d, S2 mismatches %d, S3 mismatches %d" % (bad1, bad2, bad3))
    miss_m = table("Branch coverage of btms.expand (the definition):", btms.BRANCHES, {"S1": cov1, "S2": cov2, "S3": cov3})
    miss_c = table("Branch coverage of the code transcription:", CODE_BRANCHES, {"S1": ccov1, "S2": ccov2, "S3": ccov3}, (" : T", " : F"))
    print("\nuncovered definition branches:", miss_m or "none")
    print("uncovered code branches:", miss_c or "none")

    # lemmas used by the standard-form checker, on every matrix of S1
    viol = Counter()
    for S in S1_set:
        if not btms.necessary(list(S)):
            viol["necessary()"] += 1
        if S and S[-1]:
            _, info = btms.expand(list(S), 1)
            t, r = info["t"], info["r"]
            D = [S[-1][y] - (S[r][y] if y < len(S[r]) else 0) for y in range(t)]
            if any(D[y] > D[y - 1] for y in range(1, t)):
                viol["Delta non-increasing"] += 1
    print("\nlemmas on S1: violations", dict(viol) or "none")

    # standard-form checker: every S1 matrix is standard, with a verified derivation
    memo = {}
    fail = 0
    for S in S1_set:
        der = btms.standard(list(S), memo)
        if der is None or not btms.verify(list(S), der):
            fail += 1
            if fail <= 3:
                print("  CHECKER MISSED", btms.show(S))
    print("standard(): S1 matrices accepted with verified derivation: %d/%d" % (len(S1_set) - fail, len(S1_set)))

    # standard-form checker on all small matrices of S2: accepted ones must verify; compare
    # with S1 (reachable within bounds) for the rejected ones
    smalls = sorted({S for S, a in S2})
    acc = rej = unver = rej_but_reach = 0
    for S in smalls:
        der = btms.standard(list(S), memo)
        if der is None:
            rej += 1
            if S in S1_set:
                rej_but_reach += 1
        else:
            acc += 1
            if not btms.verify(list(S), der):
                unver += 1
    print("standard(): S2 matrices %d: accepted %d (unverifiable %d), rejected %d (of which reachable in S1: %d)"
          % (len(smalls), acc, unver, rej, rej_but_reach))

    # comparator: each step goes strictly down, and S[a] < S[a+1]
    down = up = 0
    for S, a in S1:
        R, _ = btms.expand(list(S), a)
        if btms.compare(R, S) != -1:
            down += 1
        if S[-1]:  # (a zero last column is deleted whatever a is)
            R2, _ = btms.expand(list(S), a + 1)
            if btms.compare(R, R2) != -1:
                up += 1
    print("compare(): S[a] < S failed %d, S[a] < S[a+1] failed %d (of %d)" % (down, up, len(S1)))
    # completeness cross-check of standard(): all prefixes (length <= PRE_LEN) of everything a
    # larger forward search reaches, against all matrices of length <= PRE_LEN that pass necessary()
    seen = set()
    dq = deque(tuple(btms.initial(m)) for m in range(PRE_LEN + 1))
    reach = set()
    while dq:
        S = dq.popleft()
        if S in seen:
            continue
        seen.add(S)
        for i in range(min(len(S), PRE_LEN) + 1):
            reach.add(S[:i])
        if not S:
            continue
        for a in range(A_MAX + 1):
            R = tuple(btms.expand(list(S), a)[0])
            if len(R) <= PRE_BFS_LEN and R not in seen:
                dq.append(R)
    universe = [()]
    frontier = [()]
    for X in range(1, PRE_LEN + 1):
        nxt = []
        for M in frontier:
            top = (M[-1][0] if M and M[-1] else 0) + 1 if M else 0
            cols = [()]
            stack = [()]
            while stack:
                c = stack.pop()
                lim = top if not c else c[-1] - 1
                for v in range(1, lim + 1):
                    cols.append(c + (v,)); stack.append(c + (v,))
            for col in cols:
                N = M + (col,)
                if btms.necessary(list(N)):
                    nxt.append(N)
        universe += nxt
        frontier = nxt
    acc = {M for M in universe if btms.standard(list(M), memo) is not None}
    miss = [M for M in universe if M in reach and M not in acc]
    extra = [M for M in acc if M not in reach]
    print("standard() vs forward search (length <= %d; search up to length %d): universe %d, accepted %d, "
          "reached %d, reached-but-rejected %d, accepted-but-not-reached %d"
          % (PRE_LEN, PRE_BFS_LEN, len(universe), len(acc), len(reach & set(universe)), len(miss), len(extra)))
    for M in extra[:5]:
        print("  accepted, not reached by the bounded search:", btms.show(M))

    # (1) every expansion goes strictly down: S[a] < S
    # (2) standard forms are closed under expansion: S standard => S[a] accepted by standard()
    #     with a derivation that replays
    # inputs: all standard matrices found above (S1 and the accepted part of the universe) and S4
    S4set = {tuple(btms.parse(m)) for m in S4}
    for S in S4set:
        der = btms.standard(list(S), memo)
        assert der is not None and btms.verify(list(S), der), btms.show(S)
    std_in = sorted(S for S in (S1_set | acc | S4set) if S)
    n_std = down_std = closed_bad = 0
    longest = 0
    for S in std_in:
        for a in range(CL_A + 1):
            R = tuple(btms.expand(list(S), a)[0])
            n_std += 1
            longest = max(longest, len(R))
            if btms.compare(R, S) != -1:
                down_std += 1
                if down_std <= 3:
                    print("  NOT DECREASING", btms.show(S), a)
            der = btms.standard(list(R), memo)
            if der is None or not btms.verify(list(R), der):
                closed_bad += 1
                if closed_bad <= 3:
                    print("  NOT CLOSED", btms.show(S), a, "->", btms.show(R))
    # (1) also on every input of S2 and of the universe, standard or not
    n_all = down_all = 0
    for S in sorted({S for S, a in S2} | set(universe)):
        if not S:
            continue
        for a in range(CL_A + 1):
            n_all += 1
            if btms.compare(btms.expand(list(S), a)[0], S) != -1:
                down_all += 1
    # (3) is the set of matrices passing necessary() closed under expansion?
    #     (if so, the unproved condition (d) follows by induction from the initial matrices)
    n_nec = nec_bad = nec_bad_std = 0
    nec_ex = []
    for S in universe:
        if not S:
            continue
        for a in range(CL_A + 1):
            n_nec += 1
            R = btms.expand(list(S), a)[0]
            if not btms.necessary(R):
                nec_bad += 1
                if btms.standard(list(S), memo) is not None:
                    nec_bad_std += 1
                if len(nec_ex) < 3:
                    nec_ex.append((S, a, R))
    print("\nmonotone decrease S[a] < S: standard inputs failed %d of %d; all inputs (S2 and universe) failed %d of %d"
          % (down_std, n_std, down_all, n_all))
    print("closure under expansion: S standard => standard(S[a]) verified: failed %d of %d "
          "(%d standard inputs, a <= %d, longest S[a] %d columns)" % (closed_bad, n_std, len(std_in), CL_A, longest))
    print("closure of necessary() under expansion (universe, a <= %d): failed %d of %d, of which standard inputs %d"
          % (CL_A, nec_bad, n_nec, nec_bad_std))
    for S, a, R in nec_ex:
        print("  necessary() lost:", btms.show(S), a, "->", btms.show(R), "(standard: %s)"
              % (btms.standard(list(S), memo) is not None))

    # branch coverage of the inputs of (1) and (2) (also re-checks code vs definition on them)
    std_cases = [(S, a) for S in std_in for a in range(CL_A + 1)]
    all_cases = [(S, a) for S in sorted({S for S, a in S2} | set(universe)) if S for a in range(CL_A + 1)]
    bad_s, cov_s, ccov_s = run_cases("std", std_cases)
    bad_a, cov_a, ccov_a = run_cases("all", all_cases)
    print("\ncode vs definition on these inputs: standard mismatches %d, all mismatches %d" % (bad_s, bad_a))
    covs = {"standard": cov_s, "all": cov_a}
    ccovs = {"standard": ccov_s, "all": ccov_a}
    miss_m = table("Branch coverage of btms.expand on the inputs of (1)(2):", btms.BRANCHES, covs)
    miss_c = table("Branch coverage of the code transcription on the inputs of (1)(2):", CODE_BRANCHES, ccovs,
                   (" : T", " : F"))
    for name in covs:
        um = [b for b in btms.BRANCHES if covs[name][b] == 0]
        uc = [b + s for b in CODE_BRANCHES for s in (" : T", " : F") if ccovs[name][b + s] == 0]
        print("uncovered on %s inputs: definition %d/%d %s; code %d/%d %s"
              % (name, len(um), len(btms.BRANCHES), um or "", len(uc), 2 * len(CODE_BRANCHES), uc or ""))
    print("\ntime %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
