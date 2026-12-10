"""Lagarias's criterion, checked directly for every n up to a bound.

Lagarias (2002): sigma(n) <= H_n + exp(H_n) ln H_n for every n >= 1, with equality only at n = 1, if and only if
the Riemann hypothesis holds. This study checks it one n at a time and computes the integer gap
a(n) = floor(H_n + exp(H_n) ln H_n) - sigma(n), which is OEIS A057641 (b-file to n = 20000). A finite check is
never a claim about every n.

H_n for n < 64 is the exact rational rounded once; for n >= 64 it is ln n + gamma + 1/(2n) - 1/(12n^2)
+ 1/(120n^4) - 1/(252n^6), whose error is below 1/(240 n^8). Rejection rule: a violation is n >= 2 with
sigma(n) >= the bound. Any case within 1e-9 (relative) of the line, or whose floor sits within 1e-6 of an
integer, is re-decided in 50-digit decimal from a direct sum.

Second check, sharing no code with the walk: H_n by direct 50-digit decimal summation (no asymptotic formula),
sigma by trial division, for every listed case, the 25 closest and a seeded sample; and a(n) against the
OEIS b-file.

  python3 lagarias.py [N] [bfile]   default N = 10**6, writes benchmarks/lagarias-latest.json
"""
import heapq
import json
import math
import os
import random
import sys
import time
from array import array
from decimal import Decimal, getcontext
from fractions import Fraction

from robin import GAMMA, sigma_table, sigma_trial

HERE = os.path.dirname(os.path.abspath(__file__))
LATEST = os.path.join(HERE, 'benchmarks', 'lagarias-latest.json')
G = float(GAMMA)
EXACT_BELOW = 64


def harmonic_exact(n):
    return Fraction(sum(Fraction(1, k) for k in range(1, n + 1)))


def harmonic_float(n):
    if n < EXACT_BELOW:
        return float(harmonic_exact(n))
    inv = 1.0 / n
    inv2 = inv * inv
    return math.log(n) + G + 0.5 * inv - inv2 / 12 + inv2 * inv2 / 120 - inv2 * inv2 * inv2 / 252


def bound(h):
    return h + math.exp(h) * math.log(h)


def decimal_harmonics(points):
    """H_n in 50-digit decimal by direct summation, for each n in points (one pass)."""
    getcontext().prec = 50
    want = sorted(set(points))
    out, h, k = {}, Decimal(0), 0
    for n in want:
        while k < n:
            k += 1
            h += Decimal(1) / k
        out[n] = h
    return out


def decimal_bound(h):
    getcontext().prec = 50
    return h + h.exp() * h.ln()


def check(n, sig=None, top=25):
    """Walk 1..n. Returns violations, near ties (re-decided), the a(n) values, zeros of a(n), closest cases."""
    if sig is None:
        sig = sigma_table(n)
    gaps = array('q', bytes(8 * (n + 1)))  # a(k); a(1) = 0 (equality, allowed)
    violations, near, zeros, closest = [], [], [1] if n >= 1 else [], []
    for k in range(2, n + 1):
        h = harmonic_float(k)
        rhs = bound(h)
        s = sig[k]
        f = math.floor(rhs)
        if abs(s - rhs) < 1e-9 * rhs or abs(rhs - round(rhs)) < 1e-6:
            near.append(k)
        if s >= rhs:
            violations.append(k)
        gaps[k] = f - s
        if gaps[k] == 0:
            zeros.append(k)
        ratio = s / rhs
        if len(closest) < top:
            heapq.heappush(closest, (ratio, k))
        elif ratio > closest[0][0]:
            heapq.heapreplace(closest, (ratio, k))
    if near:  # re-decide in decimal from a direct sum
        hs = decimal_harmonics(near)
        for k in near:
            rhs = decimal_bound(hs[k])
            s = sig[k]
            if k in violations and s < rhs:
                violations.remove(k)
            elif k not in violations and s >= rhs:
                violations.append(k)
            f = int(rhs.to_integral_value(rounding='ROUND_FLOOR'))
            if (gaps[k] == 0) != (f - s == 0):
                zeros = sorted(set(zeros) ^ {k})
            gaps[k] = f - s
    closest = sorted(((k, r) for r, k in closest), key=lambda t: -t[1])
    return {'violations': sorted(violations), 'near_ties': near, 'gaps': gaps, 'zeros': zeros, 'closest': closest}


def second_check(n, sig, result, sample=300, seed=20261210):
    picks = set(result['violations']) | set(result['near_ties']) | set(result['zeros'])
    picks |= {k for k, _ in result['closest']}
    rng = random.Random(seed)
    picks |= {rng.randint(2, n) for _ in range(sample)}
    picks.discard(1)
    hs = decimal_harmonics(picks)
    mismatches = []
    for k in sorted(picks):
        s = sigma_trial(k)
        rhs = decimal_bound(hs[k])
        gap = int(rhs.to_integral_value(rounding='ROUND_FLOOR')) - s
        if s != sig[k] or gap != result['gaps'][k] or (s >= rhs) != (k in result['violations']):
            mismatches.append(k)
    return {'checked': len(picks), 'mismatches': mismatches}


def against_bfile(gaps, path):
    rows = [tuple(map(int, line.split())) for line in open(path) if line.strip() and not line.startswith('#')]
    upto = min(len(gaps) - 1, rows[-1][0])
    bad = [k for k, v in rows if k <= upto and gaps[k] != v]
    return {'terms_compared': sum(1 for k, _ in rows if k <= upto), 'mismatches': bad[:20]}


def study(n, bfile=None):
    t0 = time.time()
    sig = sigma_table(n)
    result = check(n, sig)
    t1 = time.time()
    second = second_check(n, sig, result)
    t2 = time.time()
    gaps = result['gaps']
    small = {g: [k for k in range(1, n + 1) if gaps[k] == g][:12] for g in range(0, 4)}
    out = {
        'bound': n,
        'claim': 'sigma(k) < H_k + exp(H_k) ln H_k for every 2 <= k <= bound' if not result['violations'] else 'violations found',
        'violations': result['violations'],
        'near_ties': result['near_ties'],
        'zeros_of_A057641': result['zeros'],
        'first_n_with_gap': {str(g): v for g, v in small.items()},
        'closest': [[k, round(r, 9)] for k, r in result['closest']],
        'second_check': second,
        'oeis_A057641': against_bfile(gaps, bfile) if bfile else None,
        'seconds': {'walk': round(t1 - t0, 1), 'second': round(t2 - t1, 1)},
    }
    return out


def main(argv):
    n = int(argv[1]) if len(argv) > 1 else 10 ** 6
    out = study(n, argv[2] if len(argv) > 2 else None)
    with open(LATEST, 'w') as f:
        json.dump(out, f, indent=1)
        f.write('\n')
    print(f"bound {n}: {out['claim']}")
    print(f"violations: {out['violations']}  near ties: {len(out['near_ties'])}")
    print(f"a(n) = 0 at: {out['zeros_of_A057641']}")
    print(f"first n with gap 0..3: {out['first_n_with_gap']}")
    print(f"closest: {out['closest'][:8]}")
    print(f"second check: {out['second_check']}  OEIS: {out['oeis_A057641']}  seconds: {out['seconds']}")


if __name__ == '__main__':
    main(sys.argv)
