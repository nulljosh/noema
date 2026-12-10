"""Robin's inequality, checked directly for every n up to a bound.

Robin (1984): sigma(n) < e^gamma n ln ln n for every n > 5040 if and only if the Riemann
hypothesis holds. This study checks the inequality one n at a time, lists the n <= 5040 that
fail it (OEIS A067698 lists 27), and records where n > 5040 comes closest. A finite check is
never a claim about every n.

Rejection rule: a violation is any n > 5040 with sigma(n) >= e^gamma n ln ln n. Every case the
float test puts within 1e-9 of the line is re-decided in 50-digit decimal.

Second check, sharing no code with the sieve: sigma by trial division and the inequality in
50-digit decimal, for every exception, every record, the closest cases and a seeded sample.

  python3 robin.py [N]     default N = 10**6, writes benchmarks/robin-latest.json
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

HERE = os.path.dirname(os.path.abspath(__file__))
LATEST = os.path.join(HERE, 'benchmarks', 'robin-latest.json')

GAMMA = '0.57721566490153286060651209008240243104215933593992'
EG = math.exp(float(GAMMA))
ROBIN_START = 5040
TOLERANCE = 1e-9

# OEIS A067698, fetched 2026-12-10: n with sigma(n) >= e^gamma n log log n.
A067698 = (2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24, 30, 36, 48, 60, 72, 84, 120, 180, 240,
           360, 720, 840, 2520, 5040)
# OEIS A004394 (superabundant numbers), fetched 2026-12-10, terms up to 21621600.
A004394 = (1, 2, 4, 6, 12, 24, 36, 48, 60, 120, 180, 240, 360, 720, 840, 1260, 1680, 2520, 5040,
           10080, 15120, 25200, 27720, 55440, 110880, 166320, 277200, 332640, 554400, 665280,
           720720, 1441440, 2162160, 3603600, 4324320, 7207200, 8648640, 10810800, 21621600)
# OEIS A004490 (colossally abundant numbers), fetched 2026-12-10, terms up to 21621600.
A004490 = (2, 6, 12, 60, 120, 360, 2520, 5040, 55440, 720720, 1441440, 4324320, 21621600)


def sigma_table(n):
    """sigma(k) for 0 <= k <= n, built multiplicatively from smallest prime factors."""
    spf = array('I', range(n + 1))
    root = math.isqrt(n)
    small = bytearray([1]) * (root + 1)
    primes = []
    for p in range(2, root + 1):
        if small[p]:
            primes.append(p)
            small[p * p::p] = bytes(len(range(p * p, root + 1, p)))
    for p in reversed(primes):  # smaller primes overwrite larger ones
        start = p * p
        spf[start::p] = array('I', [p]) * len(range(start, n + 1, p))
    sig = array('Q' if n > 2 * 10 ** 8 else 'I', bytes((8 if n > 2 * 10 ** 8 else 4) * (n + 1)))
    if n >= 1:
        sig[1] = 1
    for k in range(2, n + 1):
        p = spf[k]
        m = k // p
        q = p
        while m % p == 0:
            m //= p
            q *= p
        sig[k] = sig[m] * ((q * p - 1) // (p - 1))
    return sig


def sigma_trial(k):
    """sigma(k) by trial division. Independent of sigma_table."""
    total, d = 1, 2
    while d * d <= k:
        if k % d == 0:
            term, power = 1, 1
            while k % d == 0:
                k //= d
                power *= d
                term += power
            total *= term
        d += 1
    return total * (k + 1) if k > 1 else total


def exact_ratio(k, s):
    """s / (e^gamma k ln ln k) in 50-digit decimal; below 1 means the inequality holds."""
    getcontext().prec = 50
    return Decimal(s) / (Decimal(GAMMA).exp() * k * Decimal(k).ln().ln())


def check(n, sig=None, top=25):
    """Walk 2..n once. Returns exceptions (n <= 5040 failing), violations (n > 5040 failing),
    records (each new high of the ratio past 5040), the top closest cases and the near-ties."""
    if sig is None:
        sig = sigma_table(n)
    log = math.log
    exceptions, violations, records, near = [], [], [], []
    closest = []
    best = 0.0
    if n >= 2:
        exceptions.append(2)  # ln ln 2 < 0, so the right side is negative
    for k in range(3, n + 1):
        ratio = sig[k] / (EG * k * log(log(k)))
        if abs(ratio - 1.0) < TOLERANCE:
            near.append(k)
            ratio = float(exact_ratio(k, sig[k]))
        if ratio >= 1.0:
            (exceptions if k <= ROBIN_START else violations).append(k)
        elif k > ROBIN_START:
            if ratio > best:
                best = ratio
                records.append((k, ratio))
            if len(closest) < top:
                heapq.heappush(closest, (ratio, k))
            elif ratio > closest[0][0]:
                heapq.heapreplace(closest, (ratio, k))
    closest = sorted(((k, r) for r, k in closest), key=lambda t: -t[1])
    return {'exceptions': exceptions, 'violations': violations, 'records': records,
            'closest': closest, 'near_ties': near}


def second_check(n, sig, result, sample=2000, seed=20261210):
    """Recompute sigma by trial division and the verdict in decimal for the cases that matter."""
    picks = set(result['exceptions']) | set(result['violations']) | set(result['near_ties'])
    picks |= {k for k, _ in result['records']} | {k for k, _ in result['closest']}
    rng = random.Random(seed)
    picks |= {rng.randint(3, n) for _ in range(sample)} if n >= 3 else set()
    picks.discard(2)
    mismatches = []
    for k in sorted(picks):
        s = sigma_trial(k)
        fails = exact_ratio(k, s) >= 1
        listed = k in result['exceptions'] or k in result['violations']
        if s != sig[k] or fails != listed:
            mismatches.append(k)
    return {'checked': len(picks), 'mismatches': mismatches}


def study(n):
    t0 = time.time()
    sig = sigma_table(n)
    t1 = time.time()
    result = check(n, sig)
    t2 = time.time()
    second = second_check(n, sig, result)
    t3 = time.time()
    ca = [k for k in A004490 if ROBIN_START < k <= n]
    out = {
        'bound': n,
        'claim': 'sigma(k) < e^gamma k ln ln k for every 5040 < k <= bound' if not result['violations']
                 else 'violations found',
        'exceptions': result['exceptions'],
        'exceptions_match_A067698': tuple(result['exceptions']) == A067698[:len(result['exceptions'])]
                                     and (n < 5040 or tuple(result['exceptions']) == A067698),
        'violations': result['violations'],
        'near_ties': result['near_ties'],
        'records': [[k, round(r, 9)] for k, r in result['records']],
        'closest_superabundant': [k for k, _ in result['closest'] if k in A004394],
        'max_past_5040': result['records'][-1] if result['records'] else None,
        'colossally_abundant_in_range': ca,
        'closest': [[k, round(r, 9)] for k, r in result['closest']],
        'second_check': second,
        'seconds': {'sieve': round(t1 - t0, 1), 'walk': round(t2 - t1, 1), 'second': round(t3 - t2, 1)},
    }
    return out


def main(argv):
    n = int(argv[1]) if len(argv) > 1 else 10 ** 6
    out = study(n)
    with open(LATEST, 'w') as f:
        json.dump(out, f, indent=1)
        f.write('\n')
    print(f"bound {n}: {out['claim']}")
    print(f"exceptions <= 5040: {len(out['exceptions'])}, match A067698: {out['exceptions_match_A067698']}")
    print(f"violations: {out['violations']}  near ties: {out['near_ties']}")
    print(f"records past 5040: {[k for k, _ in out['records']]}")
    print(f"closest: {out['closest'][:5]}")
    print(f"max past 5040: {out['max_past_5040']}; closest that are superabundant: {out['closest_superabundant']}")
    print(f"second check: {out['second_check']}  seconds: {out['seconds']}")


if __name__ == '__main__':
    main(sys.argv)
