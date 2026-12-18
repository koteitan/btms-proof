"""Evolve the omega table (cut nu = X) along a shortest history to a start matrix, then search breadth-first
from the start (brackets 1, 2 and deletions not below KEEP columns, results cut to LEN columns), keeping the
componentwise minimum table per matrix, and report steps without a pivot edge.
usage: local_search.py I LEN0 START KEEP LEN SECONDS
  (I: the history starts from T^(1..I); LEN0: the history search cuts matrices to LEN0 columns)"""
import sys, time
from collections import deque
import btms, reflect_check as rc
rc.CUT_T = "X"; M = rc.M
f = lambda v: "w*%d+%d" % divmod(v, M) if v >= 0 else "-"
I, LEN0 = int(sys.argv[1]), int(sys.argv[2])
target = tuple(tuple(c) for c in btms.parse(sys.argv[3]))
KEEP, LEN, SEC = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
prev = {}; dq = deque()
for i in range(1, I + 1):
    T = tuple(tuple(c) for c in btms.initial(i)); prev[T] = None; dq.append(T)
while dq and target not in prev:
    S = dq.popleft(); succ = []
    if S and S[-1]:
        for n in (1, 2):
            R, _ = btms.expand(list(S), n); succ.append((tuple(tuple(c) for c in R), ("x", n)))
    if S[:-1]: succ.append((S[:-1], ("d", 0)))
    for R, op in succ:
        if len(R) > LEN0: R = R[:LEN0]
        if R not in prev: prev[R] = (S, op); dq.append(R)
path = []; x = target
while prev[x] is not None:
    S, op = prev[x]; path.append((S, op, x)); x = S
path.reverse()
sig = rc.initial_table(len(x), "omega")
for S0, op, S1 in path:
    if op[0] == "x":
        R, r = rc.rule_btms(S0, op[1]); new, rho = rc.step_table(sig, len(S0), r, op[1]); sig = new[: len(S1)]
    else:
        sig = sig[: len(S1)]
print("start", btms.show(target), "after", len(path), "steps")
tab = {target: [list(row) for row in sig]}; dq = deque([target]); fails = []; steps = 0; t0 = time.time()
minrho = {}
while dq and time.time() - t0 < SEC:
    S = dq.popleft(); sig = tab[S]; succ = []
    if S and S[-1]:
        for n in (1, 2):
            R, r = rc.rule_btms(S, n); steps += 1
            new, rho = rc.step_table(sig, len(S), r, n)
            if new is None:
                fails.append((S, n)); continue
            succ.append((tuple(tuple(c) for c in R), new))
    if len(S) > KEEP:
        succ.append((S[:-1], [list(row) for row in sig[:-1]]))
    for R, new in succ:
        R, new = R[:LEN], new[:LEN]
        old = tab.get(R)
        if old is None:
            tab[R] = new; dq.append(R); continue
        ch = False
        for z in range(len(R)):
            for B in range(z):
                if new[z][B] < old[z][B]: old[z][B] = new[z][B]; ch = True
        if ch: dq.append(R)
print("matrices %d, steps %d, queue %d, %.0fs, steps without a pivot edge: %d" % (len(tab), steps, len(dq), time.time() - t0, len(fails)))
for S, n in fails[:5]:
    print("  ", btms.show(S), "[%d]" % n)
