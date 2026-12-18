#!/usr/bin/env python3
"""A candidate inductive invariant for the ordinal-row tables of reflect_check.py. See btms-wf.md.

Strengths are ordinals omega*y + d below omega^2, encoded as y*M + d (M = reflect_check.M). For a matrix S,
Pi(S) is the path closure of these generator edges, for every column z (read as the last column of
S_0 ... S_z):

  P:  z -> P_y(z)  at omega*(y+1)                for every row y < len(S_z)
  J:  z -> r_z     at omega*(t_z+1)              if k_z = 1
                   at omega*t_z + room_z + 1     if k_z >= 2

where t_z, k_z, r_z = c_{k_z} and the candidates c_1 > c_2 > ... are those of btms-def.md for S_0 ... S_z.
The room is

  t_z = 0:   min{ c_{j-1} - c_j : 2 <= j <= k_z }   (shortest gap between consecutive candidates)
  t_z >= 1:  z + 1 - c_1                             (length of the last block)

The checks:
  (1) Pi(T^(i)) <= the omega initial table of reflect_check.py;
  (2) for an expansion S -> S[n], every generator edge of a new column of S[n] has at most the strength
      that the Insert+ steps (cut below a limit omega*y at omega*(y-1) + X) give from the table Pi(S).
If (1) and (2) hold for all reachable S, the table attached to S can be Pi(S) itself: the pivot edge
X-1 -> r is in Pi(S) (it is the J edge of the last column); the steps turn a representation of Pi(S) into
one of a table that is at least Pi(S[n]), hence one of Pi(S[n]) (a representation of a table is one of
every weaker table); and deleting the last column restricts Pi(S) to Pi(S_0 ... S_{X-2}). This gives
conjecture (U_omega) of btms-wf.md.

With option -z (the table Pi_2 of btms-wf.md), the jump edges for t_z = 0 are replaced by zero-column edges:

  Z:  c' -> c  at (c' - c) + 1   for consecutive zero columns c < c'

and the jump edge of a column with t_z = 0, k_z >= 2 is the path z -> c_1 -> c_2 -> ... -> c_{k_z}.

With option -s (implies -z), these sibling edges are added:

  S': for z and a row y < height(z), walk the P_{y-1}-chain of z (all p < z for y = 0); the columns with a
      larger row-y value are passed; if the first column with row-y value <= S_zy has value S_zy, then
      z -> (each passed column and that column) at omega*(y+1).
  H': for z of height h >= 1, walk the P_{h-1}-chain; taller columns are passed; if the first column of
      height <= h has height h, then z -> (each passed column and that column) at omega*h + 1.

With option -y (implies -z), the row-y zero edges are added (y >= 1):

  Z_y: c' of height exactly y; c = the nearest P_{y-1}-ancestor of c' with S_cy = 0; if c also has height y
       and every column strictly between c and c' has S_y > 0, then c' -> c at omega*y + (c' - c) + 1.

With option -k, the k version of BTMS is used (the ascension matrix by c_1, ..., c_k instead of c_1, ..., c_q).

usage: invariant_check.py [-k] [-z | -s] [-y] bfs INIT LEN               (T^(1..INIT), brackets 1 and 2, cut to LEN columns)
       invariant_check.py [-k] [-z | -s] [-y] random INIT TRIALS STEPS CAP SEED
       invariant_check.py onerow LEN                       (lemmas 1 and 2 of the one-row case)

onerow checks, on the 1-row matrices reachable from T^(1..3) (cut to LEN columns):
  lemma 1: Pi(S)(z, u) = omega for an ancestor u of z; e_v + 1 for u = c_{k_v}(v), where v is the column of
           value 1 among z and its ancestors and k_v >= 2; -1 otherwise.
  lemma 2 (D): for consecutive 0-segments E, F (E on the left), at the first position where both are
           defined and differ, the value in E is larger.
"""
import random
import sys
import time
from collections import Counter, deque

import btms
import reflect_check as rc
import tree_cmp

M = rc.M


def room(z, inf):
    c, k = inf["c"], inf["k"]
    if inf["t"] == 0:
        return min(c[j - 2] - c[j - 1] for j in range(2, k + 1))
    return z + 1 - c[0]


ZERO_EDGES = False   # option -z


def generators(S):
    S = [tuple(c) for c in S]
    P = tree_cmp.parents(S)
    out = []
    last0 = None
    for z, col in enumerate(S):
        for y in range(len(col)):
            out.append((z, P[y][z], (y + 1) * M, "P"))
        if not col:
            if ZERO_EDGES and last0 is not None:
                out.append((z, last0, z - last0 + 1, "Z"))
            last0 = z
            continue
        _, inf = btms.expand(S[: z + 1], 1)
        t = inf["t"]
        if inf["k"] == 1:
            out.append((z, inf["r"], (t + 1) * M, "J"))
        elif t >= 1 or not ZERO_EDGES:
            out.append((z, inf["r"], t * M + room(z, inf) + 1, "J(t=%d)" % t))
    if SIBLING_EDGES:
        out += sibling_generators(S, P)
    if ROW_ZERO_EDGES:
        out += row_zero_generators(S, P)
    return out


ROW_ZERO_EDGES = False   # option -y (implies -z)


def row_zero_generators(S, P):
    """the row-y zero edges Z_y (y >= 1) of btms-wf.md"""
    s = lambda x, y: S[x][y] if y < len(S[x]) else 0
    out = []
    for c2 in range(len(S)):
        y = len(S[c2])
        if y == 0:
            continue
        c = P[y - 1][c2]
        while c is not None and s(c, y) != 0:
            c = P[y - 1][c]
        if c is not None and len(S[c]) == y and all(s(x, y) > 0 for x in range(c + 1, c2)):
            out.append((c2, c, y * M + (c2 - c) + 1, "Z%d" % y))
    return out


SIBLING_EDGES = False   # option -s (implies -z)


def sibling_generators(S, P):
    """the sibling edges S' and H' of btms-wf.md"""
    s = lambda x, y: S[x][y] if y < len(S[x]) else 0
    out = []
    for z in range(len(S)):
        h = len(S[z])
        for y in range(h):
            p = z - 1 if y == 0 else P[y - 1][z]
            passed = []
            while p is not None and p >= 0:
                if s(p, y) < s(z, y):
                    break
                if s(p, y) == s(z, y):
                    out += [(z, q, (y + 1) * M, "S%d" % y) for q in passed + [p]]
                    break
                passed.append(p)
                p = p - 1 if y == 0 else P[y - 1][p]
        if h >= 1:
            p = P[h - 1][z]
            passed = []
            while p is not None:
                if len(S[p]) == h:
                    out += [(z, q, h * M + 1, "H%d" % h) for q in passed + [p]]
                    break
                if len(S[p]) < h:
                    break
                passed.append(p)
                p = P[h - 1][p]
    return out


def table(S):
    X = len(S)
    sig = [[-1] * z for z in range(X)]
    for z, u, s, _ in generators(S):
        sig[z][u] = max(sig[z][u], s)
    for z in range(X):
        rc.close_column(sig, z)
    return sig


def initial_ok(i):
    a = table(btms.initial(i))
    b = rc.initial_table(i, "omega")
    return all(a[z][u] <= b[z][u] for z in range(i) for u in range(z))


def check_step(S, n, stat, example):
    sig = table(S)
    R, r = rc.rule_btms(S, n)
    new, rho = rc.step_table(sig, len(S), r, n)
    if new is None:
        stat["no pivot edge"] += 1
        example.setdefault("no pivot edge", "%s[%d]" % (btms.show(S), n))
        return None
    R = tuple(tuple(c) for c in R)
    for z, u, s, kind in generators(R):
        if z >= len(S) - 1 and new[z][u] < s:
            stat[kind] += 1
            have = divmod(new[z][u], M) if new[z][u] >= 0 else None
            example.setdefault(kind, "%s[%d]: column %d -> %d needs (y, d) = %s, the step gives %s"
                               % (btms.show(S), n, z, u, divmod(s, M), have))
    return R


def zero_segments(s):
    zs = [i for i, v in enumerate(s) if v == 0]
    return [s[a:b] for a, b in zip(zs, zs[1:] + [len(s)])]


def property_D(s):
    g = zero_segments(s)
    for E, F in zip(g, g[1:]):
        for a, b in zip(E, F):
            if a != b:
                if a < b:
                    return False
                break
    return True


def lemma1(S):
    """None if Pi(S) has the form of lemma 1, else the first column where it does not"""
    s = [c[0] if c else 0 for c in S]
    X = len(s)
    sig = table(S)
    par = [max(p for p in range(z) if s[p] < s[z]) if s[z] > 0 else None for z in range(X)]
    extra = {}
    for z in range(X):
        if s[z] == 1:
            _, inf = btms.expand(list(S[: z + 1]), 1)
            if inf["k"] >= 2:
                extra[z] = (inf["r"], room(z, inf) + 1)
    for z in range(X):
        expect = [-1] * z
        v = z
        while par[v] is not None:
            v = par[v]
            expect[v] = M
        v = z
        while v is not None and s[v] != 1:
            v = par[v]
        if v in extra:
            u, e = extra[v]
            expect[u] = max(expect[u], e)
        if expect != sig[z]:
            return z
    return None


def onerow(LEN):
    seen, queue = set(), deque()
    for i in (1, 2, 3):
        T = tuple(tuple(c) for c in btms.initial(i))
        seen.add(T)
        queue.append(T)
    count, bad = 0, Counter()
    while queue:
        S = queue.popleft()
        if all(len(c) <= 1 for c in S):
            count += 1
            if not property_D([c[0] if c else 0 for c in S]):
                bad["(D)"] += 1
                print("(D) fails:", btms.show(S))
            z = lemma1(S)
            if z is not None:
                bad["lemma 1"] += 1
                print("lemma 1 fails at column %d: %s" % (z, btms.show(S)))
        if S and S[-1]:
            for n in (1, 2):
                R, _ = btms.expand(list(S), n)
                R = tuple(tuple(c) for c in R)[:LEN]
                if R not in seen:
                    seen.add(R)
                    queue.append(R)
        if S[:-1] and S[:-1] not in seen:
            seen.add(S[:-1])
            queue.append(S[:-1])
    print("1-row matrices reachable from T^(1..3), cut to %d columns: %d; failures: %s"
          % (LEN, count, dict(bad) if bad else 0))


def main(argv):
    global ZERO_EDGES, SIBLING_EDGES, ROW_ZERO_EDGES
    while len(argv) > 1 and argv[1] in ("-z", "-s", "-y", "-k"):
        if argv[1] == "-k":
            expand_q = btms.expand
            btms.expand = lambda S, n, q_rule=False: expand_q(S, n, q_rule=False)
        else:
            ZERO_EDGES = True
            SIBLING_EDGES = SIBLING_EDGES or argv[1] == "-s"
            ROW_ZERO_EDGES = ROW_ZERO_EDGES or argv[1] == "-y"
        argv = argv[:1] + argv[2:]
    if len(argv) < 2:
        print(__doc__)
        return 1
    rc.CUT_T = "X"
    if argv[1] == "onerow":
        onerow(int(argv[2]))
        return 0
    print("Pi(T^(i)) <= initial table for i = 1..7:", all(initial_ok(i) for i in range(1, 8)))
    stat, example, steps, t0 = Counter(), {}, 0, time.time()
    if argv[1] == "bfs":
        INIT, LEN = int(argv[2]), int(argv[3])
        seen, queue = set(), deque()
        for i in range(1, INIT + 1):
            T = tuple(tuple(c) for c in btms.initial(i))
            seen.add(T)
            queue.append(T)
        while queue:
            S = queue.popleft()
            if S and S[-1]:
                for n in (1, 2):
                    R = check_step(S, n, stat, example)
                    steps += 1
                    if R is None:
                        continue
                    R = R[:LEN]
                    if R and R not in seen:
                        seen.add(R)
                        queue.append(R)
            if S[:-1] and S[:-1] not in seen:
                seen.add(S[:-1])
                queue.append(S[:-1])
        print("bfs from T^(1..%d), cut to %d columns: %d matrices, %d steps" % (INIT, LEN, len(seen), steps))
    else:
        INIT, TRIALS, STEPS, CAP, SEED = map(int, argv[2:7])
        random.seed(SEED)
        for _ in range(TRIALS):
            S = tuple(tuple(c) for c in btms.initial(INIT))
            for _ in range(STEPS):
                while S and not S[-1]:
                    S = S[:-1]
                if len(S) < 2:
                    break
                n = random.choice((1, 1, 2, 3))
                R = check_step(S, n, stat, example)
                steps += 1
                if R is None:
                    break
                lo, hi = len(S), min(len(R), CAP)
                if hi < lo:
                    S = S[: random.randint(2, len(S) - 1)]
                    continue
                S = R[: random.randint(lo, hi)]
        print("random histories from T^(%d): %d steps, at most %d columns, seed %d" % (INIT, steps, CAP, SEED))
    print("failures:", dict(stat) if stat else 0, "[%.0fs]" % (time.time() - t0))
    for kind, text in example.items():
        print("  %s: %s" % (kind, text))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
