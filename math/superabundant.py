"""Robin's inequality past 10^7, through superabundant numbers only.

Akbary and Friggstad (Amer. Math. Monthly 116, 2009, Theorem 3): if Robin's inequality sigma(n) < e^gamma n ln ln n
fails for some n > 5040, the least such n is superabundant (sigma(m)/m < sigma(n)/n for every m < n). So checking
every superabundant number up to X checks every n up to X.

Domain: superabundant numbers up to X (default 10^30). Every superabundant number has non-increasing exponents on
consecutive primes (Alaoglu and Erdos 1944), so the candidates are those integers (OEIS A025487), generated
exactly, sorted, and kept when sigma(n)/n sets a record (exact integer cross-multiplication). The list is checked
against the OEIS A004394 b-file, and Robin's inequality is decided for each one in 60-digit decimal.

  python3 superabundant.py [X] [A004394 b-file]
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
getcontext().prec = 60
# Euler's constant to 60 digits
GAMMA = Decimal('0.577215664901532860606512090082402431042159335939923598805767')
E_GAMMA = GAMMA.exp()
PRIMES = [p for p in range(2, 200) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def candidates(limit):
    """Every n <= limit with non-increasing exponents on 2, 3, 5, ..., as (n, sigma(n))."""
    out = [(1, 1)]

    def walk(i, n, sigma, cap):
        p = PRIMES[i]
        q, pk, sig_pk = n, 1, 1
        for e in range(1, cap + 1):
            q *= p
            if q > limit:
                return
            pk *= p
            sig_pk += pk
            s = sigma * sig_pk
            out.append((q, s))
            walk(i + 1, q, s, e)

    walk(0, 1, 1, 200)
    out.sort()
    return out


def superabundant(limit):
    sa, best_n, best_s = [(1, 1)], 1, 1  # 1 counts as superabundant by convention (A004394)
    for n, s in candidates(limit):
        if n > 1 and s * best_n > best_s * n:  # sigma(n)/n > best so far
            sa.append((n, s))
            best_n, best_s = n, s
    return sa


def robin_ratio(n, s):
    """sigma(n) / (e^gamma n ln ln n) in 60-digit decimal."""
    d = Decimal(n)
    return Decimal(s) / (E_GAMMA * d * d.ln().ln())


def study(limit, bfile=None):
    t0 = time.time()
    sa = superabundant(limit)
    over = [(n, robin_ratio(n, s)) for n, s in sa if n > 5040]
    fails = [n for n, r in over if r >= 1]
    closest = sorted(over, key=lambda x: -x[1])[:5]
    out = {'limit': str(limit), 'superabundant_found': len(sa), 'checked_past_5040': len(over),
           'robin_failures_past_5040': [str(n) for n in fails],
           'closest': [[str(n), float(r)] for n, r in closest],
           'largest_ratio_at_top': float(over[-1][1]) if over else None,
           'seconds': round(time.time() - t0, 1)}
    if bfile:
        ref = [int(line.split()[1]) for line in open(bfile) if line.strip() and not line.startswith('#')]
        want = [x for x in ref if x <= limit]
        out['oeis_A004394'] = {'terms_in_range': len(want), 'match': want == [n for n, _ in sa]}
    return out


def main(argv):
    arg = argv[1] if len(argv) > 1 else '1e30'
    limit = 10 ** int(arg[2:]) if arg.startswith('1e') else int(arg)
    out = study(limit, argv[2] if len(argv) > 2 else None)
    with open(os.path.join(HERE, 'benchmarks', 'superabundant-latest.json'), 'w') as f:
        json.dump(out, f, indent=1)
        f.write('\n')
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main(sys.argv)
