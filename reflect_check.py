#!/usr/bin/env python3
"""Check BTMS steps against a generalized form of the reflection argument of
https://github.com/hzyhhzy/column-ordinal-notations-hzy/blob/main/proofs/paper/wbm/matrix.md (section 3;
Lean: lean/WBM/Matrix.lean and lean/WBM/Passive.lean of the same repository). See btms-wf.md.

Strength tables. For a matrix with X columns, sig[A][B] (B < A) is the largest row s such that the
table has an edge A -> B on row s, or -1 if there is none. Tables are closed under paths: a path has
the strength of its weakest edge (each row relation is transitive, and a row implies every lower row).

Generalized insertion (pivot p, tip x, cut row rho = sig[x][p] >= 0). The new column z = x + (i - p),
p <= i <= x (i = x gives the new virtual tip), gets
    sig'[z][x + (j - p)] = sig[i][j]                                        (p <= j < i)
    sig'[z][B]           = max( sig[i][B]                      if B < p,
                                min(rho - 1, sig[x][B], sig[i][p] if i > p) )   (B < x)
and the columns before x keep their rows.

A BTMS step S -> S[n] (n >= 1, nonzero last column) is n insertions with pivot r + (a-1)L and tip
X-1 + (a-1)L (a = 1..n), where r is the BTMS bad root and L = X-1-r; then the virtual tip is dropped.
S[0] and the deletion of a zero column drop the last column. The step is allowed iff the pivot edge
exists at every insertion.

Ordinal rows (INITKIND omega). Strengths are ordinals below omega^2, encoded as yM + d (d < M).
yM with y >= 1 is the limit row omega*y. The cut uses the largest row strictly below rho; when rho is a
limit omega*y, any row below it may be used, and we take omega*(y-1) + T with T = the number of columns
of S (strategy "X"), or a constant T. In the other modes the row below rho is rho - 1.

Initial tables (INITKIND):
    full  T^(m) with every pair at strength H; the depth of a pivot edge is H - rho.
    rowsK column z of T^(m) has one edge, to z-1, at strength (z-1)K + K-1 (the BMS rows, with K
          sublevels per row; the closure adds the paths). The depth of a pivot edge of a last
          column with lowest nonzero row t is tK + K-1 - rho (it can be negative).
          "rows" means K = 100.
    omega column z of T^(m) has one edge, to z-1, at the limit row omega*z. The depth of a pivot edge
          is reported as the finite part d of its strength yM + d (smaller is closer to failure);
          limit strengths are reported as "limit". omega uses T = the number of columns; omegaC uses
          the constant T = C.
The search visits the matrices reachable from
T^(1..INIT) with brackets 0..A and at most LEN columns. With -t, a longer S[n] is not dropped: it is
cut to its first LEN columns (cutting is a sequence of [0] steps, so the cut matrix and its table are
reached too). When a matrix is reached by several histories,
the pointwise minimum of their tables is kept: the insertion is monotone in the table, so this is a
lower bound for the table of every history.

Output: the steps without a pivot edge, and the largest depth H - rho of a pivot edge.

usage: reflect_check.py [-t] RULE INIT A LEN [SECONDS] [INITKIND] [MATRIX ...]
    RULE  btms    BTMS as defined in btms-def.md
          btms_k  BTMS with q replaced by k
          bm4     the BM4 rule on the same matrices (Dimensional BMS)
          zero    an ill-founded 1-row rule: a last column (1) takes the bad root 0, so
                  (0)(1)(0)^j(1) -> (0)(1)(0)^(j+1)(1) -> ... descends forever
    MATRIX       print the depths H - sig of the parent edges and of the pivot edge of each column
"""
import sys
import time
from collections import deque

import btms
import tree_cmp

H = 1000
K = 100
M = 10 ** 6
INF = 10 ** 12
CUT_T = None      # None: rho - 1; "X": omega rows with T = number of columns; int: omega rows with that T


# ------------------------------------------------------------------ rules: (S, n) -> (S[n], bad root)
def rule_btms(S, n):
    R, info = btms.expand(list(S), n)
    return R, (info["r"] if info else None)


def rule_btms_k(S, n):
    R, info = btms.expand(list(S), n, q_rule=False)
    return R, (info["r"] if info else None)


def rule_bm4(S, n):
    S = [tuple(c) for c in S]
    R = tree_cmp.dbms_expand(S, n)
    if not S[-1]:
        return R, None
    return R, tree_cmp.parents(S)[len(S[-1]) - 1][len(S) - 1]


def rule_zero(S, n):
    S = [tuple(c) for c in S]
    if S[-1] == (1,):
        return S[:-1] + S[:-1] * n, 0
    return rule_btms(S, n)


RULES = {"btms": rule_btms, "btms_k": rule_btms_k, "bm4": rule_bm4, "zero": rule_zero}


# ------------------------------------------------------------------ tables
def initial_table(m, kind="full"):
    if kind == "full":
        return [[H] * z for z in range(m)]
    if kind == "omega":
        sig = []
        for z in range(m):
            row = [-1] * z
            if z:
                row[z - 1] = z * M
            sig.append(row)
            close_column(sig, z)
        return sig
    sig = []
    for z in range(m):
        row = [-1] * z
        if z:
            row[z - 1] = (z - 1) * K + K - 1
        sig.append(row)
        close_column(sig, z)
    return sig


def depth_of(kind, S, rho):
    if kind == "full":
        return H - rho
    if kind == "omega":
        y, d = divmod(rho, M)
        return "limit" if (d == 0 and y > 0) else d
    return (len(S[-1]) - 1) * K + K - 1 - rho


def close_column(sig, z):
    """widest-path closure of sig[z]; the columns before z are already closed"""
    row = sig[z]
    for B in range(z - 1, -1, -1):
        best = row[B]
        for C in range(B + 1, z):
            v = min(row[C], sig[C][B])
            if v > best:
                best = v
        row[B] = best


def row_below(rho, X):
    """the row used strictly below the pivot row rho (-1 if there is none)"""
    if CUT_T is None or rho <= 0:
        return rho - 1
    y, d = divmod(rho, M)
    if d > 0:
        return rho - 1
    T = X if CUT_T == "X" else CUT_T
    return (y - 1) * M + min(T, M - 1)


def step_table(sig, X, r, n):
    """table of S[n] from the table of S (X columns, bad root r); (None, None) if a pivot edge is missing.
    Also returns the smallest pivot row used."""
    x0 = X - 1
    L = x0 - r
    sig = [list(row) for row in sig]
    rho_min = INF
    for a in range(1, n + 1):
        p, x = r + (a - 1) * L, x0 + (a - 1) * L
        rho = sig[x][p]
        if rho < 0:
            return None, None
        rho_min = min(rho_min, rho)
        cut = row_below(rho, X)
        new = []
        for i in range(p, x + 1):
            z = x + (i - p)
            row = [-1] * z
            for B in range(x):
                v = sig[i][B] if B < p else -1
                c = min(cut, sig[x][B], INF if i == p else sig[i][p])
                row[B] = max(v, c)
            for j in range(p, i):
                row[x + (j - p)] = sig[i][j]
            new.append(row)
        sig = sig[:x] + new
        for z in range(x, len(sig)):
            close_column(sig, z)
    return sig[: x0 + n * L], rho_min


# ------------------------------------------------------------------ search
def search(rule, INIT, A, LEN, seconds, kind="full", cut=False):
    tab = {}
    dq = deque()
    for m in range(1, INIT + 1):
        T = tuple(tuple(c) for c in btms.initial(m))
        tab[T] = initial_table(m, kind)
        dq.append(T)
    fails, depth, steps = [], {}, 0
    t0 = time.time()
    while dq and time.time() - t0 < seconds:
        S = dq.popleft()
        sig = tab[S]
        succ = []
        if S and S[-1]:
            for a in range(1, A + 1):
                R, r = rule(S, a)
                steps += 1
                new, rho = step_table(sig, len(S), r, a)
                if new is None:
                    fails.append((S, a))
                    continue
                d = depth_of(kind, S, rho)
                if d == "limit":
                    d = 10 ** 9
                depth[S] = max(depth.get(S, d), d) if kind != "omega" else min(depth.get(S, d), d)
                succ.append((tuple(tuple(c) for c in R), new))
        if S:
            succ.append((S[:-1], [list(row) for row in sig[:-1]]))
        for R, new in succ:
            if cut and len(R) > LEN:
                R, new = R[:LEN], new[:LEN]
            if not R or len(R) > LEN:
                continue
            old = tab.get(R)
            if old is None:
                tab[R] = new
                dq.append(R)
                continue
            changed = False
            for z in range(len(R)):
                for B in range(z):
                    if new[z][B] < old[z][B]:
                        old[z][B] = new[z][B]
                        changed = True
            if changed:
                dq.append(R)
    return tab, fails, depth, steps, len(dq), time.time() - t0


def describe(rule, S, sig, kind="full"):
    P = tree_cmp.parents([tuple(c) for c in S])
    lines = []
    for i, c in enumerate(S):
        if kind == "full":
            show = lambda v: "%d" % (H - v)
        elif kind == "omega":
            show = lambda v: ("w*%d+%d" % divmod(v, M)) if v >= 0 else "none"
        else:
            show = lambda v: "(%d,%d)" % divmod(v, K) if v >= 0 else "none"
        items = ["P%d=%d:%s" % (y, P[y][i], show(sig[i][P[y][i]])) for y in range(len(c))]
        if c:
            r = rule(S[: i + 1], 1)[1]
            items.append("pivot=%d:%s" % (r, show(sig[i][r])))
        lines.append("%3d %-10s %s" % (i, btms.show([c]), " ".join(items)))
    return lines


def main(argv):
    cut = "-t" in argv
    argv = [a for a in argv if a != "-t"]
    if len(argv) < 5:
        print(__doc__)
        return 1
    rule = RULES[argv[1]]
    INIT, A, LEN = int(argv[2]), int(argv[3]), int(argv[4])
    seconds = float(argv[5]) if len(argv) > 5 else 600.0
    kind = argv[6] if len(argv) > 6 else "full"
    global K, CUT_T
    if kind.startswith("rows"):
        K = int(kind[4:]) if len(kind) > 4 else 100
        kind = "rows"
    if kind.startswith("omega"):
        CUT_T = int(kind[5:]) if len(kind) > 5 else "X"
        kind = "omega"
    tab, fails, depth, steps, left, sec = search(rule, INIT, A, LEN, seconds, kind, cut)
    print("rule=%s init=%s%s T^(1..%d), brackets <= %d, <= %d columns: %d matrices, %d steps, %s, %.0fs"
          % (argv[1], kind, " (cut)" if cut else "", INIT, A, LEN, len(tab), steps,
             "complete" if left == 0 else "stopped with %d in the queue" % left, sec))
    print("steps without a pivot edge: %d" % len(fails))
    for S, a in sorted(set(fails), key=lambda f: (len(f[0]), f))[:5]:
        print("   %s[%d]" % (btms.show(S), a))
    hist = {}
    for d in depth.values():
        hist[d] = hist.get(d, 0) + 1
    if kind == "omega":
        fin = sorted(d for d in hist if d < 10 ** 9)
        print("finite parts of pivot strengths (smallest over the brackets) and their counts:",
              {d: hist[d] for d in fin[:8]}, "; limit:", hist.get(10 ** 9, 0))
        worst = min(depth.values()) if depth else 0
        ex = min((S for S in depth if depth[S] == worst), key=lambda S: (len(S), S), default=None)
        print("smallest finite part: %s%s" % (worst, "  e.g. " + btms.show(ex) if ex else ""))
        worst = None
    else:
        worst = max(depth.values()) if depth else 0
        print("pivot depths (largest over the brackets) and their counts:", dict(sorted(hist.items())))
    if worst is not None:
        ex = min((S for S in depth if depth[S] == worst), key=lambda S: (len(S), S), default=None)
        print("largest depth of a pivot edge: %d%s" % (worst, "  e.g. " + btms.show(ex) if ex else ""))
    for m in argv[7:]:
        S = tuple(tuple(c) for c in btms.parse(m))
        if S not in tab:
            print(m, "not reached")
            continue
        print(m)
        for line in describe(rule, S, tab[S], kind):
            print("   " + line)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
