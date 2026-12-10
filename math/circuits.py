"""Smallest circuits: the exact gate count C(f) of every n-input Boolean function, n <= 4 (P vs NP track, item 1).

Basis: all two-input gates, each costing 1; constants and literals cost 0, and C(~f) = C(f). A depth-first search
over chains of at most D steps keeps only normal functions (f(0) = 0, five gate types), fixes the first step to
x0 & x1 or x0 ^ x1, orders independent steps canonically and requires every step to be used. Costs are then spread
over input permutations, input complements and output complement. With n = 4, D = 6 the search settles every
function of cost <= 6; each leftover gets a 7-step chain from one more gate with a literal.

Reference: Knuth, TAOCP 4A, Section 7.1.2 (4 inputs: 10, 60, 456, 2474, 10624, 24184, 25008, 2720 functions of
cost 0..7; 222 classes). The page has not been checked against the book yet.

  nice -n 20 python3 circuits.py 4 6     about 20 s, 10 MB
"""
import sys, time, itertools
n = int(sys.argv[1]); D = int(sys.argv[2])
N = 1 << n; M = (1 << N) - 1
X = [sum(1 << j for j in range(N) if (j >> i) & 1) for i in range(n)]
INF = 99
best = bytearray([INF]) * (1 << N)
best[0] = 0
for x in X: best[x] = 0
nodes = [0] * (D + 1)

def dfs(vals, dang, d, prev):
    # vals: list of truth tables (inputs then steps); dang: bitmask of dangling step indices; d: steps done
    nodes[d] += 1
    dn = d + 1                      # depth of the new step
    m = len(vals)
    need = bin(dang).count('1') + dn - D  # dangling that must be consumed
    if need > 2: return
    present = set(vals)
    seen = set()
    last = m - 1
    for j in range(m):
        bj = (dang >> j) & 1
        a = vals[j]
        for k in range(j + 1, m):
            c = bj + ((dang >> k) & 1)
            if c < need: continue
            b = vals[k]
            usesprev = (k == last)
            for v in (a & b, a & ~b & M, b & ~a & M, a | b, a ^ b):
                if v == 0 or v in present: continue
                if not usesprev and d >= 2 and v < prev: continue
                if best[v] > dn: best[v] = dn
                if dn < D:
                    key = (v, (dang >> j & 1) << j | (dang >> k & 1) << k)
                    if key in seen: continue
                    seen.add(key)
                    nd = (dang & ~(1 << j) & ~(1 << k)) | (1 << m)
                    vals.append(v); dfs(vals, nd, dn, v); vals.pop()

t = time.time()
for first in (X[0] & X[1], X[0] ^ X[1]):
    if best[first] > 1: best[first] = 1
    if D > 1: dfs(X + [first], 1 << n, 1, first)
t1 = time.time()
# NP group closure (input permutations and complementations), and output complement
perms = []
for p in itertools.permutations(range(n)):
    for s in range(N):
        idx = []
        for j in range(N):
            y = 0
            for i in range(n):
                if ((j >> i) & 1) ^ ((s >> i) & 1): y |= 1 << p[i]
            idx.append(y)
        perms.append(idx)
def apply(f, idx):
    r = 0
    for j in range(N):
        if (f >> idx[j]) & 1: r |= 1 << j
    return r
cost = bytearray([INF]) * (1 << N)
vis = bytearray(1 << N)
classes = {}
for f in range(1 << N):
    if vis[f]: continue
    orb = set()
    for idx in perms:
        g = apply(f, idx); orb.add(g); orb.add(g ^ M)
    c = min(best[g] for g in orb)          # best only holds normal reps found
    for g in orb: cost[g] = c; vis[g] = 1
    classes[c] = classes.get(c, 0) + 1
dist = {}
for f in range(1 << N): dist[cost[f]] = dist.get(cost[f], 0) + 1
print('n', n, 'D', D, 'dfs %.1fs total %.1fs' % (t1 - t, time.time() - t))
print('nodes per depth', nodes)
print('functions by cost', sorted(dist.items()))
print('NPN classes by cost', sorted(classes.items()))
# upper bound 7 for the leftovers: f = g op l, l a literal, cost(g) <= 6
if D == 6 and n == 4:
    lits = X + [x ^ M for x in X]
    def sub(mask):            # all g that are free on mask bits
        s = mask
        while True:
            yield s
            if s == 0: break
            s = (s - 1) & mask
    bad = 0
    for f in range(1 << N):
        if cost[f] != INF: continue
        ok = False
        for l in lits:
            if cost[f ^ l] <= 6: ok = True; break
            if f & ~l & M == 0:      # f = g & l : g fixed on l, free off l
                if any(cost[(f & l) | s] <= 6 for s in sub(~l & M)): ok = True; break
            if l & ~f & M == 0:      # f = g | l : g fixed off l, free on l
                if any(cost[(f & ~l & M) | s] <= 6 for s in sub(l)): ok = True; break
        if ok: cost[f] = 7
        else: bad += 1
    print('leftovers given cost 7 by one extra step:', sum(1 for f in range(1 << N) if cost[f] == 7), 'unresolved:', bad)
