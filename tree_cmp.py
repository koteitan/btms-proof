#!/usr/bin/env python3
"""Compare the standard-form trees of BTMS and DBMS (Dimensional BMS = BM4 rule on the same matrices).

Each standard matrix P has children: the columns c (in lexicographic order) such that P c is standard.
Numbering the children 1, 2, ... and writing the numbers of the columns of a matrix gives its rank
sequence. For DBMS the rank sequences are the Y sequences below Y(1,3) (0-Y).
Two systems correspond in this way iff their trees have the same number of children at every node.

Standardness is decided exactly: both systems change only the last column and then append columns,
so a matrix T is reachable from T^(|T|+1) iff the greedy procedure in reach_std() reaches it.

usage: python3 tree_cmp.py DEPTH
"""
import sys

import btms


def parents(S):
    """P[y][x] of btms-def.md (None if undefined)"""
    X = len(S)
    s = lambda x, y: S[x][y] if y < len(S[x]) else 0
    H = max([len(c) for c in S] + [0])
    P = [[None] * X for _ in range(H)]
    for y in range(H):
        for x in range(X):
            if s(x, y) == 0:
                continue
            if y == 0:
                cand = range(x - 1, -1, -1)
            else:
                cand = []
                p = P[y - 1][x]
                while p is not None:
                    cand.append(p)
                    p = P[y - 1][p]
            for p in cand:
                if s(p, y) < s(x, y):
                    P[y][x] = p
                    break
    return P


def dbms_expand(S, n):
    """BM4 rule (Koteitan, Dimensional BMS): r = P_t(X-1); A_xy = 1 iff r = (P_y)^d(r+x) for some d >= 0."""
    S = [tuple(c) for c in S]
    X = len(S)
    if not S[-1]:
        return S[:-1]
    s = lambda x, y: S[x][y] if y < len(S[x]) else 0
    t = len(S[-1]) - 1
    P = parents(S)
    r = P[t][X - 1]
    D = [S[-1][y] - s(r, y) for y in range(t)]
    out = S[:X - 1]
    for a in range(1, n + 1):
        for x in range(r, X - 1):
            col = []
            for y in range(max(len(S[x]), t)):
                v = s(x, y)
                if y < t:
                    p = x
                    while p is not None and p > r:
                        p = P[y][p]
                    if p == r:
                        v += a * D[y]
                col.append(v)
            while col and col[-1] == 0:
                col.pop()
            out.append(tuple(col))
    return out


def btms_expand(S, n):
    return btms.expand(list(S), n)[0]


def reach_std(T, expand):
    """exact: is T reachable from T^(|T|+1)?"""
    T = [tuple(c) for c in T]
    G = [tuple(c) for c in btms.initial(len(T) + 1)]
    while True:
        if len(G) >= len(T) and G[:len(T)] == T:
            return True
        i = next((j for j in range(min(len(G), len(T))) if G[j] != T[j]), None)
        if i is None or T[i] > G[i]:
            return False
        H = G[:i + 1]
        if not H[-1]:
            return False
        L = len(expand(H, 1)) - i  # copy width
        m = max(1, -(-(len(T) - i) // L))
        G = [tuple(c) for c in expand(H, m)]


def children(P, expand):
    """standard children of P among columns with strictly decreasing entries and top <= previous top + 1"""
    top = ((P[-1][0] if P[-1] else 0) + 1) if P else 0
    cand, stack = [()], [()]
    while stack:
        c = stack.pop()
        for v in range(1, (top if not c else c[-1] - 1) + 1):
            cand.append(c + (v,))
            stack.append(c + (v,))
    return [c for c in sorted(cand) if reach_std(list(P) + [c], expand)]


def tree(expand, depth):
    """rank sequence -> (matrix, number of children), for matrices with fewer than depth columns"""
    out = {}
    level = [((), ())]
    for _ in range(depth):
        nxt = []
        for P, y in level:
            ch = children(P, expand)
            out[y] = (P, len(ch))
            nxt += [(P + (c,), y + (i,)) for i, c in enumerate(ch, 1)]
        level = nxt
    return out


def main():
    depth = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    tb, td = tree(btms_expand, depth), tree(dbms_expand, depth)
    print("standard matrices with < %d columns: BTMS %d, DBMS %d" % (depth, len(tb), len(td)))
    for n in range(1, min(depth, 6)):
        T = tuple(tuple(c) for c in btms.initial(n))
        yb = [y for y, v in tb.items() if v[0] == T]
        yd = [y for y, v in td.items() if v[0] == T]
        print("  T^(%d): rank sequence BTMS %s, DBMS %s" % (n, yb, yd))
    diff = [y for y in sorted(set(tb) & set(td), key=lambda y: (len(y), y)) if tb[y][1] != td[y][1]]
    print("nodes with the same rank sequence but different numbers of children: %d" % len(diff))
    for y in diff:
        print("  Y%s: BTMS %s has %d, DBMS %s has %d"
              % (y, btms.show(tb[y][0]) or "()", tb[y][1], btms.show(td[y][0]) or "()", td[y][1]))


if __name__ == "__main__":
    main()
