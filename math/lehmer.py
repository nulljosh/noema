"""Lehmer pairs among the zeros of zeta, by the Csordas-Smith-Varga definition.

Two consecutive zeros g- < g+ on the critical line, Delta = g+ - g-, form a Lehmer pair when
Delta^2 * G < 4/5, with G = sum over every other zero g (both signs, since zeros come in pairs +-g) of
1/(g- - g)^2 + 1/(g+ - g)^2 (Csordas, Smith and Varga 1994; restated by Stopple, arXiv:1508.05870).

Every term is positive, so a partial sum is a lower bound: a pair is rejected once its nearest neighbours alone
push Delta^2 * G past 4/5, and only the survivors get the full sum over the table plus an integral bound for the
zeros past its end (density log(t/2 pi) / 2 pi). Reference: Stopple finds 29 Lehmer pairs among the first 649
zeros (t < 1000).

  python3 lehmer.py zeros-file [K]     pairs among the first K zeros (default 649)
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def lehmer_pairs(zeros, k):
    top = zeros[-1]

    def tail(x):  # zeros beyond the table, both signs, as an upper bound
        d = math.log(top / (2 * math.pi)) / (2 * math.pi)
        return d / (top - x) + d / (top + x)

    def g_sum(i, lo, hi):
        a, b = zeros[i], zeros[i + 1]
        s = 0.0
        for j in range(lo, hi):
            if j != i and j != i + 1:
                c = zeros[j]
                s += 1 / (a - c) ** 2 + 1 / (b - c) ** 2
            c = -zeros[j]
            s += 1 / (a - c) ** 2 + 1 / (b - c) ** 2
        return s

    pairs, scanned, full = [], 0, 0
    for i in range(k - 1):
        scanned += 1
        delta2 = (zeros[i + 1] - zeros[i]) ** 2
        if delta2 * g_sum(i, max(0, i - 50), min(len(zeros), i + 52)) >= 0.8:
            continue  # rejected on a lower bound
        full += 1
        g = g_sum(i, 0, len(zeros))
        lo, hi = delta2 * g, delta2 * (g + tail(zeros[i]) + tail(zeros[i + 1]))
        if hi < 0.8:
            pairs.append([i + 1, zeros[i], zeros[i + 1], round(lo, 6)])
        elif lo < 0.8:
            pairs.append([i + 1, zeros[i], zeros[i + 1], 'undecided'])
    return pairs, scanned, full


def main(argv):
    zeros = [float(x) for x in open(argv[1]).read().split()]
    k = int(argv[2]) if len(argv) > 2 else 649
    pairs, scanned, full = lehmer_pairs(zeros, k)
    out = {'first_zeros': k, 'table_size': len(zeros), 'pairs_checked': scanned, 'full_sums': full,
           'lehmer_pairs': len(pairs), 'list': pairs}
    with open(os.path.join(HERE, 'benchmarks', f'lehmer-{k}.json'), 'w') as f:
        json.dump(out, f, indent=1)
        f.write('\n')
    print(f"first {k} zeros: {len(pairs)} Lehmer pairs ({full} of {scanned} needed the full sum)")
    tight = sorted(pairs, key=lambda p: p[3] if isinstance(p[3], float) else -1)[:5]
    print('tightest:', tight)


if __name__ == '__main__':
    main(sys.argv)
