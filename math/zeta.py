"""The first zeros of the Riemann zeta function on the critical line, and Gram's law, computed from scratch.

Z(t) = e^{i theta(t)} zeta(1/2 + it) is real, and its sign changes are zeros on the critical line. zeta is
summed by Euler-Maclaurin (N = t/2 + 20 terms, ten Bernoulli corrections), theta by its asymptotic series
to t^-9. Both are standard library floats. The imaginary part of e^{i theta} zeta, which should vanish, is
tracked as a check on both.

Domain: t from 10 to just past the 1000th zero. Rejection rule: a zero is a sign change of Z bracketed on a
grid of 12 points per Gram interval and refined to 1e-10; a zero counts as matched if it lies within 1e-6 of
the same-index zero in Odlyzko's table (accurate to 3e-9). Gram's law at g_n is (-1)^n Z(g_n) > 0.

Second check: Gram's law failures are also read off Odlyzko's zeros alone (Z(t) < 0 below the first zero, so
the sign of Z(g_n) is (-1)^(N(g_n) + 1)) and both lists are compared with OEIS A114856. A sign-change scan
cannot see two zeros inside one grid step, so this is observed, not a rigorous count (that needs Turing's
method). Finite checks say nothing about RH itself.

  python3 zeta.py [K] [odlyzko-file] [A114856 b-file]   default K = 1000

Writes benchmarks/zeta-K.json when checked against Odlyzko, else benchmarks/zeta-K-unchecked.json.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, 'benchmarks')
TWO_PI = 2 * math.pi
# B_2 .. B_20 over (2k)!
BERN = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6, -3617 / 510, 43867 / 798, -174611 / 330]
BERN_F = [b / math.factorial(2 * k + 2) for k, b in enumerate(BERN)]


def theta(t):
    """Riemann-Siegel theta, asymptotic series through t^-9 (error about 1e-12 at t = 10)."""
    return (t / 2 * math.log(t / TWO_PI) - t / 2 - math.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)
            + 31 / (80640 * t ** 5) + 127 / (430080 * t ** 7) + 511 / (1216512 * t ** 9))


def zeta_half(t):
    """zeta(1/2 + it) by Euler-Maclaurin."""
    s = complex(0.5, t)
    n_terms = int(t / 2) + 20
    re = im = 0.0
    for n in range(1, n_terms):
        ln = math.log(n)
        a = n ** -0.5
        re += a * math.cos(t * ln)
        im -= a * math.sin(t * ln)
    total = complex(re, im)
    big = complex(n_terms)
    nps = big ** (-s)
    total += big * nps / (s - 1) + nps / 2
    term = s * nps / big
    for k, bf in enumerate(BERN_F, start=1):
        total += bf * term
        term *= (s + 2 * k - 1) * (s + 2 * k) / (n_terms * n_terms)
    return total


U = 2.0 ** -53  # unit roundoff
B22_F = (854513 / 138) / math.factorial(22)


def z_error_bound(t):
    """A worst-case bound on |computed Z(t) - Z(t)|, assuming libm log, exp, sin and cos are within 2 ulp.

    Main sum, N - 1 terms: each argument t ln n carries at most 3u t ln N, each term 6u more, and recursive
    summation adds N u times the sum of |terms| (at most 2 sqrt N). Euler-Maclaurin remainder after ten
    Bernoulli terms: |s + 21| / 21.5 times the first omitted term (Rubinstein's bound). The tail terms and the
    rotation by e^{i theta} are bounded loosely; every piece is rounded up."""
    n_terms = int(t / 2) + 20
    s_abs = 2 * math.sqrt(n_terms)
    ln_n = math.log(n_terms)
    main = 2 * (s_abs * (3 * U * t * ln_n + 6 * U) + n_terms * U * s_abs)
    log_rem = math.log(B22_F) + sum(math.log(math.hypot(0.5 + j, t)) for j in range(21)) - 21.5 * ln_n
    em = 2 * math.hypot(21.5, t) / 21.5 * math.exp(log_rem)
    tail = 100 * U * t * ln_n * (1 + n_terms / t + 10) / math.sqrt(n_terms)
    rot = (s_abs + 2) * (20 * U * abs(theta(t)) + t ** -11 + 4 * U)
    return main + em + tail + rot


def z_complex(t):
    return complex(math.cos(theta(t)), math.sin(theta(t))) * zeta_half(t)


def Z(t):
    return z_complex(t).real


def gram_point(n):
    """g_n with theta(g_n) = n pi, by Newton from a bracket."""
    g = 2 * math.pi * math.exp(1 + max(0.0, math.log(max(n + 1.125, 1e-9) / math.e)))  # rough start
    g = max(g, 9.0)
    for _ in range(60):
        step = (theta(g) - n * math.pi) / (0.5 * math.log(g / TWO_PI))
        g -= step
        if abs(step) < 1e-13:
            break
    return g


def refine(a, fa, b, fb, tol=1e-10):
    """Illinois false position on a sign change."""
    side = 0
    for _ in range(200):
        c = (a * fb - b * fa) / (fb - fa)
        fc = Z(c)
        if fc == 0 or (b - a) < tol:
            return c
        if (fc > 0) == (fb > 0):
            b, fb = c, fc
            if side == -1:
                fa /= 2
            side = -1
        else:
            a, fa = c, fc
            if side == 1:
                fb /= 2
            side = 1
        if abs(b - a) < tol:
            break
    return (a + b) / 2


def dip(a, m, b, sign, tol=1e-9):
    """Golden-section minimum of sign * Z on [a, b] around m. Returns (t, sign * Z(t))."""
    r = (math.sqrt(5) - 1) / 2
    c, d = b - r * (b - a), a + r * (b - a)
    fc, fd = sign * Z(c), sign * Z(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - r * (b - a)
            fc = sign * Z(c)
        else:
            a, c, fc = c, d, fd
            d = a + r * (b - a)
            fd = sign * Z(d)
        if min(fc, fd) < 0:
            break
    return (c, fc) if fc < fd else (d, fd)


def scan(k_zeros, t_end, per_interval=12, t_start=10.0):
    """Zeros of Z on (10, t_end] and Z at every Gram point there. Returns zeros, gram list, max |Im|, dips.

    A grid step can hold two close zeros (a Lehmer pair) with no sign change at the grid points. Every local
    minimum of |Z| on the grid with no sign change either side is searched by golden section; if Z crosses
    there, the two zeros are refined on either side of the dip."""
    # min_abs_Z_grid: every sign the count rests on is read at a grid point, so this is the margin over float error
    # cert_ratio: min over every sign the zero count rests on of |Z| / z_error_bound; above 1 the sign is certain
    zeros, grams, worst_im, dips = [], [], 0.0, {'searched': 0, 'pairs': [], 'min_abs_Z_grid': math.inf, 'cert_ratio': math.inf}
    n = -1
    prev_t, prev_z = t_start, Z(t_start)
    back = None  # the grid point before prev
    while True:
        g = gram_point(n)
        if g <= prev_t:
            n += 1
            continue
        if g > t_end:  # the tail past the last Gram point, on the same grid
            g = t_end
        start = prev_t
        for j in range(1, per_interval + 1):
            t = start + (g - start) * j / per_interval if j < per_interval else g
            zc = z_complex(t)
            worst_im = max(worst_im, abs(zc.imag))
            dips['min_abs_Z_grid'] = min(dips['min_abs_Z_grid'], abs(zc.real))
            z = zc.real
            if (z > 0) != (prev_z > 0):
                zeros.append(refine(prev_t, prev_z, t, z))
                dips['cert_ratio'] = min(dips['cert_ratio'], abs(prev_z) / z_error_bound(prev_t), abs(z) / z_error_bound(t))
            elif back and abs(prev_z) < abs(back[1]) and abs(prev_z) < abs(z):
                dips['searched'] += 1
                sign = 1 if prev_z > 0 else -1
                # search from back unless a zero lies between back and prev
                a, fa = back if (back[1] > 0) == (prev_z > 0) else (prev_t, prev_z)
                tm, fm = dip(a, prev_t, t, sign)
                if fm < 0:
                    dips['cert_ratio'] = min(dips['cert_ratio'], abs(fm) / z_error_bound(tm), abs(fa) / z_error_bound(a), abs(z) / z_error_bound(t))
                    lo = refine(a, fa, tm, sign * fm)
                    hi = refine(tm, sign * fm, t, z)
                    ins = len(zeros)
                    while ins and zeros[ins - 1] > lo:  # the dip may span the previous step
                        ins -= 1
                    zeros[ins:ins] = [lo, hi]
                    dips['pairs'].append([round(lo, 9), round(hi, 9)])
            back = (prev_t, prev_z)
            prev_t, prev_z = t, z
        if g == t_end:
            break
        grams.append((n, g, prev_z))
        n += 1
    return zeros, grams, worst_im, dips


def gram_failures_from_zeros(grams, zeros):
    """Bad Gram points read off a zero list alone: sign Z(g) = (-1)^(N(g) + 1)."""
    bad, i = [], 0
    for n, g, _ in grams:
        while i < len(zeros) and zeros[i] < g:
            i += 1
        if (n + i + 1) % 2 == 1:  # (-1)^n * (-1)^(i+1) < 0
            bad.append(n)
    return bad


def brent_k(g):
    """Gram blocks needed after g (Brent 1979, Theorem 3.2, from Lehman's bound on the integral of S(t))."""
    return 0.0061 * math.log(g) ** 2 + 0.08 * math.log(g)


def turing(zeros, grams, t_end, extra=40):
    """Make the zero count below the last good Gram point g_m exact.

    Brent: if K consecutive Gram blocks with union [g_m, g_p) satisfy Rosser's rule (a block [g_a, g_b) between
    good Gram points holds at least b - a zeros) and K >= brent_k(g_p), then N(g_m) <= m + 1. The sign changes
    already found give N(g_m) >= m + 1, so equality holds: every zero with 0 < t < g_m is on the critical line
    and simple. Floating-point Z is trusted at the margin reported as min_abs_Z_at_block_ends."""
    good = [(n, g, z) for n, g, z in grams if (z > 0) == (n % 2 == 0) and g < t_end]
    m0, g0, z0 = good[-1]
    tail_zeros, tail_grams, _, tail_dips = scan(0, gram_point(m0 + extra), t_start=g0)
    all_zeros = [z for z in zeros if z < g0] + tail_zeros
    tail_good = [(m0, g0, z0)] + [(n, g, z) for n, g, z in tail_grams if (z > 0) == (n % 2 == 0)]
    # start the chain at the first good Gram point above every zero of the main scan, so the count covers them all
    start = next(i for i, e in enumerate(tail_good) if e[1] > zeros[-1])
    m, gm, zm = tail_good[start]
    below = sum(1 for z in all_zeros if z < gm)
    ends = tail_good[start:]
    used, need, margin = 0, None, abs(zm)
    cert = min(tail_dips['cert_ratio'], abs(zm) / z_error_bound(gm))
    for (a, ga, _), (b, gb, zb) in zip(ends, ends[1:]):
        if sum(1 for z in tail_zeros if ga < z < gb) < b - a:
            break  # Rosser's rule fails; the chain is broken
        used += 1
        margin = min(margin, abs(zb))
        cert = min(cert, abs(zb) / z_error_bound(gb))
        if used >= brent_k(gb):
            need = brent_k(gb)
            break
    return {'m': m, 'g_m': gm, 'zeros_found_below': below, 'blocks_used': used,
            'brent_K': None if need is None else round(need, 3), 'min_abs_Z_at_block_ends': margin, 'cert_ratio': cert,
            'exact': need is not None and below == m + 1}


def study(k=1000, odlyzko=None, bfile=None):
    t0 = time.time()
    ref = [float(x) for x in open(odlyzko).read().split()][:k] if odlyzko else None
    t_end = (ref[-1] + 0.5) if ref else gram_point(k)  # about k zeros without a table
    zeros, grams, worst_im, dips = scan(k, t_end)
    t1 = time.time()
    bad = [n for n, _, z in grams if (z > 0) == (n % 2 == 1)]  # (-1)^n Z(g_n) < 0
    out = {'zeros_found': len(zeros), 't_end': t_end, 'max_imag_of_Z': worst_im,
           'gram_points': len(grams), 'gram_range': [grams[0][0], grams[-1][0]],
           'bad_gram_points': bad, 'dips': dips, 'seconds': round(t1 - t0, 1)}
    gaps = [(zeros[i + 1] - zeros[i]) * math.log(zeros[i] / TWO_PI) / TWO_PI for i in range(len(zeros) - 1)]
    order = sorted(range(len(gaps)), key=gaps.__getitem__)[:5]
    out['closest_pairs'] = [[i + 1, round(zeros[i], 6), round(zeros[i + 1], 6), round(gaps[i], 4)] for i in order]
    if ref:
        m = min(len(ref), len(zeros))
        diffs = [abs(zeros[i] - ref[i]) for i in range(m)]
        out['odlyzko'] = {'compared': m, 'max_abs_diff': max(diffs), 'over_1e-6': [i + 1 for i, d in enumerate(diffs) if d > 1e-6],
                          'count_matches': len(zeros) == len(ref)}
        out['bad_from_odlyzko_zeros'] = gram_failures_from_zeros(grams, ref)
        out['bad_lists_agree'] = out['bad_from_odlyzko_zeros'] == bad
    if bfile:
        oeis = [int(line.split()[1]) for line in open(bfile) if line.strip() and not line.startswith('#')]
        top = grams[-1][0]
        want = [x for x in oeis if x <= top]
        out['oeis_A114856'] = {'terms_in_range': len(want), 'match': want == bad}
    out['turing'] = turing(zeros, grams, t_end)
    return out, zeros


def main(argv):
    k = int(argv[1]) if len(argv) > 1 else 1000
    out, zeros = study(k, argv[2] if len(argv) > 2 else None, argv[3] if len(argv) > 3 else None)
    path = os.path.join(BENCH, f'zeta-{k}.json' if len(argv) > 2 else f'zeta-{k}-unchecked.json')
    with open(path, 'w') as f:
        json.dump(out, f, indent=1)
        f.write('\n')
    print(f"zeros found to t = {out['t_end']:.3f}: {out['zeros_found']}  max |Im Z| = {out['max_imag_of_Z']:.2e}  ({out['seconds']} s)")
    print(f"first zeros: {[round(z, 9) for z in zeros[:3]]}")
    if 'odlyzko' in out:
        print(f"vs Odlyzko: {out['odlyzko']}")
        print(f"bad Gram points agree with Odlyzko-derived list: {out['bad_lists_agree']}")
    tu = out['turing']
    cert = min(out['dips']['cert_ratio'], out['turing']['cert_ratio'])
    print(f"signs certified: {cert > 1} (smallest |Z| / error bound = {cert:.3g}; bound at t_end {z_error_bound(out['t_end']):.2g})")
    print(f"smallest |Z| at a grid point: {out['dips']['min_abs_Z_grid']:.3g} (float error about {out['max_imag_of_Z']:.0e})")
    print(f"Turing (Brent): N(g_{tu['m']}) = {tu['zeros_found_below']} exact: {tu['exact']} "
          f"(blocks {tu['blocks_used']}, K {tu['brent_K']}, min |Z| {tu['min_abs_Z_at_block_ends']:.3g})")
    print(f"Gram points g_{out['gram_range'][0]}..g_{out['gram_range'][1]}: {len(out['bad_gram_points'])} bad, first {out['bad_gram_points'][:6]}")
    if out.get('oeis_A114856'):
        print(f"OEIS A114856: {out['oeis_A114856']}")
    print(f"dips searched: {out['dips']['searched']}, pairs inside one grid step: {out['dips']['pairs']}")
    print(f"closest normalized pairs: {out['closest_pairs']}")


if __name__ == '__main__':
    main(sys.argv)
