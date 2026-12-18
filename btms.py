#!/usr/bin/env python3
"""BTMS (Bashicu triangular matrix system) tools: expander, standard-form checker, comparator.

The expansion follows btms-def.md (chapter "バシク三角行列システム(BTMS)").
A matrix is written in one line, e.g. (0)(1)(2,1)(3,2,1); trailing zeros of a column are omitted.

    btms.py expand "<matrix>" n      one expansion step  S -> S[n] = G B^(0) ... B^(n)
    btms.py std    "<matrix>" [-p]   is the matrix standard?  (-p: print the derivation)
    btms.py cmp    "<A>" "<B>"       compare two matrices (prints <, = or >)

Standard form: a matrix reachable from an initial matrix T^(m) = (0)(1)(2,1)...(m-1,...,1)
by finitely many steps S -> S[a] with any a in N (a = 0 removes the last column).

Comparison: lexicographic order of the one-line notation, i.e. columns from left to right,
entries of a column from top to bottom, numbers compared as numbers, and a proper prefix is
smaller (a column (2) < (2,1), a matrix (0)(1) < (0)(1)(0)).
"""
import sys

INF = float("inf")

# ------------------------------------------------------------------ branch coverage
COV = None  # set to a collections.Counter() to record which branches of expand() are taken


def _hit(label):
    if COV is not None:
        COV[label] += 1


# Every branch label that expand() can record.
BRANCHES = [
    "delete: last column zero",
    "expand: last column nonzero",
    "t=0",
    "t>0",
    "P_0 defined",
    "P_0 undefined",
    "P_y (y>0) defined",
    "P_y (y>0) undefined",
    "S_(X-1)t>1: k=q=1",
    "S_(X-1)t=1, m=1: k=q=1",
    "S_(X-1)t=1, M_2 false: k=1, q=2",
    "S_(X-1)t=1, M_2..M_k true, M_(k+1) false: 2<=k<m, q=k+1",
    "S_(X-1)t=1, all M_j true: k=q=m>=2",
    "M_j cell: y=t (delta=0)",
    "M_j cell: y<t, l=j (delta=0)",
    "M_j cell: y<t, l<j (delta=S_(c_l)y-S_(c_j)y)",
    "M_j cell: y<t, j<l<inf (delta=0)",
    "M_j cell: y<t, l=inf (delta=0)",
    "M_j mismatch at y<t",
    "M_j mismatch at y=t",
    "Delta_y, y<t",
    "A=1: kappa<=k",
    "A=1: k<kappa<=q (rejected candidate)",
    "A=0: q<kappa<inf",
    "A=0: kappa=inf",
    "n=0: G B^(0) only",
    "n>=1: copies",
]


# ------------------------------------------------------------------ notation
def parse(txt):
    """'(0)(1)(2,1)' -> [(), (1,), (2, 1)]  (columns as tuples, trailing zeros stripped)."""
    txt = txt.strip()
    if "[" in txt:
        txt = txt[: txt.index("[")]
    txt = txt.replace(" ", "")
    if txt in ("", "()"):
        return []
    if not (txt.startswith("(") and txt.endswith(")")):
        raise ValueError("matrix must look like (0)(1)(2,1)")
    out = []
    for part in txt[1:-1].split(")("):
        col = [int(v) for v in part.split(",")] if part else [0]
        if any(v < 0 for v in col):
            raise ValueError("negative entry")
        while col and col[-1] == 0:
            col.pop()
        out.append(tuple(col))
    return out


def show(S):
    return "".join("(" + ",".join(map(str, c)) + ")" if c else "(0)" for c in S)


def initial(m):
    """T^(m) = (0)(1)(2,1)...(m-1,...,1)."""
    return [tuple(range(x, 0, -1)) for x in range(m)]


# ------------------------------------------------------------------ expansion
def expand(S, n, q_rule=True):
    """One step S -> S[n] (n = f(previous bracket), the number of extra copies).
    S: list of columns (tuples, trailing zeros stripped). Returns (new matrix, info dict or None).
    Assumes column 0 is zero and every column is a positive prefix (true for standard matrices).
    q_rule=False replaces q = min(k+1, m) by q = k (a variant used only for comparison)."""
    X = len(S)
    if X == 0:
        raise ValueError("empty matrix has no expansion")
    last = S[-1]
    if not last:
        _hit("delete: last column zero")
        return S[:-1], None
    _hit("expand: last column nonzero")
    t = len(last) - 1
    _hit("t=0" if t == 0 else "t>0")

    def s(x, y):
        c = S[x]
        return c[y] if y < len(c) else 0

    # parents P[y][x] (None = undefined) for rows 0..t
    P0 = [None] * X
    stack = []
    for x in range(X):
        v = s(x, 0)
        while stack and s(stack[-1], 0) >= v:
            stack.pop()
        P0[x] = stack[-1] if stack else None
        _hit("P_0 defined" if P0[x] is not None else "P_0 undefined")
        stack.append(x)
    P = [P0]
    for y in range(1, t + 1):
        Pp = P[y - 1]
        Py = [None] * X
        for x in range(X):
            v = s(x, y)
            p = Pp[x]
            while p is not None and s(p, y) >= v:
                p = Pp[p]
            Py[x] = p
            _hit("P_y (y>0) defined" if p is not None else "P_y (y>0) undefined")
        P.append(Py)

    # bad-root candidates c_1 > c_2 > ... > c_m
    if t == 0:
        cand = [p for p in range(X - 2, -1, -1) if s(p, 0) < last[0]]
    else:
        cand = []
        p = P[t - 1][X - 1]
        while p is not None:
            if s(p, t) < last[t]:
                cand.append(p)
            p = P[t - 1][p]
    m = len(cand)
    if m == 0:
        raise ValueError("no bad-root candidate (not a standard matrix): " + show(S))
    c = [None] + cand
    rank = {cand[i]: i + 1 for i in range(m)}
    lo = cand[-1]

    # kappa[y][x] = min{ l | c_l = (P_y)^d(x), d>=0 } for x >= c_m, y < t
    kap = []
    for y in range(t):
        ky = {}
        for x in range(lo, X):
            if x in rank:
                ky[x] = rank[x]
            else:
                p = P[y][x]
                ky[x] = ky.get(p, INF) if (p is not None and p >= lo) else INF
        kap.append(ky)

    def M(j):
        cj, c1 = c[j], c[1]
        for x in range(0, X - 1 - c1 + 1):
            for y in range(t + 1):
                d = 0
                if y == t:
                    _hit("M_j cell: y=t (delta=0)")
                else:
                    l = kap[y][c1 + x]
                    if l == INF:
                        _hit("M_j cell: y<t, l=inf (delta=0)")
                    elif l > j:
                        _hit("M_j cell: y<t, j<l<inf (delta=0)")
                    elif l == j:
                        _hit("M_j cell: y<t, l=j (delta=0)")
                    else:
                        _hit("M_j cell: y<t, l<j (delta=S_(c_l)y-S_(c_j)y)")
                        d = s(c[l], y) - s(cj, y)
                if s(cj + x, y) != s(c1 + x, y) - d:
                    _hit("M_j mismatch at y=t" if y == t else "M_j mismatch at y<t")
                    return False
        return True

    if last[t] > 1:
        _hit("S_(X-1)t>1: k=q=1")
        k = q = 1
    else:
        k = 1
        for j in range(2, m + 1):
            if M(j):
                k = j
            else:
                break
        q = min(k + 1, m) if q_rule else k
        if m == 1:
            _hit("S_(X-1)t=1, m=1: k=q=1")
        elif k == 1:
            _hit("S_(X-1)t=1, M_2 false: k=1, q=2")
        elif k < m:
            _hit("S_(X-1)t=1, M_2..M_k true, M_(k+1) false: 2<=k<m, q=k+1")
        else:
            _hit("S_(X-1)t=1, all M_j true: k=q=m>=2")
    r = c[k]
    Delta = []
    for y in range(t):
        _hit("Delta_y, y<t")
        Delta.append(last[y] - s(r, y))
    blk = []
    for x in range(r, X - 1):
        inc = []
        for y in range(t):
            kv = kap[y][x]
            if kv <= k:
                _hit("A=1: kappa<=k")
                inc.append(Delta[y])
            elif kv <= q:
                _hit("A=1: k<kappa<=q (rejected candidate)")
                inc.append(Delta[y])
            elif kv < INF:
                _hit("A=0: q<kappa<inf")
                inc.append(0)
            else:
                _hit("A=0: kappa=inf")
                inc.append(0)
        blk.append((S[x], inc))
    _hit("n=0: G B^(0) only" if n == 0 else "n>=1: copies")
    out = list(S[: X - 1])  # G B^(0)
    for a in range(1, n + 1):
        for col, inc in blk:
            h = max(len(col), t)
            new = [(col[y] if y < len(col) else 0) + (a * inc[y] if y < t else 0) for y in range(h)]
            while new and new[-1] == 0:
                new.pop()
            out.append(tuple(new))
    return out, dict(t=t, m=m, k=k, q=q, r=r, c=cand)


# ------------------------------------------------------------------ comparison
def compare(A, B):
    """-1, 0, 1 by the lexicographic order of the one-line notation."""
    A = [tuple(c) for c in A]
    B = [tuple(c) for c in B]
    return (A > B) - (A < B)


# ------------------------------------------------------------------ standard form
def necessary(M):
    """Necessary conditions for standard matrices, used to prune the search.
    (a) column 0 is zero; (b) positive entries of a column form a prefix;
    (c) S_x0 <= S_(x-1)0 + 1; (d) entries strictly decrease down a column
    (so a column is at most as tall as its top entry, and the search below is finite)."""
    if not M:
        return True
    if M[0] != ():
        return False
    for x, col in enumerate(M):
        if any(v <= 0 for v in col):
            return False
        if any(col[y] >= col[y - 1] for y in range(1, len(col))):
            return False
        if x and (col[0] if col else 0) > (M[x - 1][0] if M[x - 1] else 0) + 1:
            return False
    return True


def _is_initial(M):
    return all(M[x] == tuple(range(x, 0, -1)) for x in range(len(M)))


def standard(M, _memo=None):
    """Return a derivation if M is standard, else None.
    Derivation: ('init', m) for M = T^(m), or ('exp', Q, a, derivation of Q) meaning that
    M is the prefix of Q[a] of length |M| (reached from Q[a] by a = 0 steps)."""
    M = tuple(tuple(c) for c in M)
    memo = {} if _memo is None else _memo
    if M in memo:
        return memo[M]
    memo[M] = None  # guard (the search only descends to shorter or same-length-larger matrices)
    res = None
    if not M or (_is_initial(M)):
        res = ("init", len(M))
    elif necessary(M):
        X = len(M)
        for Y in range(2, X + 1):  # Q = M[:Y-1] + d produced column M[Y-1] as its first new column
            cY = M[Y - 1]
            h = len(cY)
            prev0 = M[Y - 2][0] if M[Y - 2] else 0
            for t in range(0, h + 1):
                lo = (cY[t] if t < h else 0) + 1
                hi = cY[t - 1] - 1 if t >= 1 else prev0 + 1
                for v in range(lo, hi + 1):
                    d = cY[:t] + (v,)
                    Q = M[: Y - 1] + (d,)
                    if not necessary(Q):
                        continue
                    try:
                        _, info = expand(list(Q), 1)
                    except ValueError:
                        continue
                    L = Y - 1 - info["r"]
                    a = -(-(X - Y + 1) // L)
                    R, _ = expand(list(Q), a)
                    if tuple(R[:X]) != M:
                        continue
                    sub = standard(Q, memo)
                    if sub is not None:
                        res = ("exp", Q, a, sub)
                        break
                if res:
                    break
            if res:
                break
    memo[M] = res
    return res


def verify(M, der):
    """Check a derivation by replaying it; returns True if it really reaches M."""
    def go(der, target_len):
        if der[0] == "init":
            S = initial(der[1])
        else:
            _, Q, a, sub = der
            S = go(sub, len(Q))
            if tuple(S) != tuple(Q):
                return None
            S, _ = expand(S, a)
        while len(S) > target_len:  # a = 0 steps
            S, _ = expand(S, 0)
        return S
    S = go(der, len(M))
    return S is not None and tuple(S) == tuple(tuple(c) for c in M)


def derivation_lines(der, M):
    """Human-readable derivation of M: each line is 'first L columns of Q[a] = next matrix'."""
    if der[0] == "init":
        T = initial(der[1])
        lines = ["T^(%d) = %s" % (der[1], show(T) or "()")]
        if len(M) < len(T):
            lines.append("first %d columns = %s" % (len(M), show(M) or "()"))
        return lines
    _, Q, a, sub = der
    return derivation_lines(sub, Q) + ["first %d columns of %s[%d] = %s" % (len(M), show(Q), a, show(M))]


# ------------------------------------------------------------------ CLI
def main(argv):
    sys.setrecursionlimit(100000)
    if len(argv) < 2 or argv[1] in ("-h", "--help"):
        print(__doc__)
        return 0
    cmd = argv[1]
    if cmd == "expand":
        S = parse(argv[2])
        n = int(argv[3])
        R, info = expand(S, n)
        print(show(R) + "[%d]" % n)
        return 0
    if cmd == "std":
        M = parse(argv[2])
        der = standard(M)
        if der is None:
            print("0")
            return 0
        assert verify(M, der)
        print("1")
        if "-p" in argv[3:]:
            for line in derivation_lines(der, [tuple(c) for c in M]):
                print("  " + line)
        return 0
    if cmd == "cmp":
        r = compare(parse(argv[2]), parse(argv[3]))
        print({-1: "<", 0: "=", 1: ">"}[r])
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
