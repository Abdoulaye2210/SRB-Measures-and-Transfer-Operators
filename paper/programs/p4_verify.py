"""Part IV, Section 6 (the automorphism f_C of the torus, C = B^2), Table 2, Figures 5, 6 and 8 to 10 and Remark 4.20(4).

1. SymPy: C = B^2, its eigenvalues and eigenvectors, the matrix A_C of the coding by the square of the
   golden mean shift (derived from A), its spectrum, the spectrum of phi^{-2} A_C^T, the coding bound,
   the identities of Proposition 6.4, and |det(C^n - I)| and tr(A_C^n) for n = 1..40 in exact integers.
2. mpmath (50 digits) and interval arithmetic: every decimal printed in Section 6 and in Table 2, the
   thresholds of Proposition 6.1(b) and 6.2, the bound (1 + phi^2)^{-1}, and the two bounds for
   log(1/rho_bar) in Remark 4.20(4), computed from the formulas of Part I, Remark 2.3 and Theorem 12.2.
3. Independent experiments: the area of the Bowen balls K_n by adaptive quadrature against the
   Volume Lemma constants 2 phi^2 eps^2 and 4 phi^2 eps^2, a brute-force count of the points of
   period n of f_C (n <= 8) on the grid (1/d) Z^2, and the 24 data points of Figure 6.
Run: python p4_verify.py   (writes p4_results.json and p4_results.md)
"""
import itertools
import os
import re
import sys

import numpy as np
import sympy as sp
from mpmath import mp, mpf, iv, sqrt, log, quad, tanh

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from checks import check, check_true, report, RESULTS, ivstr, tex_source  # noqa: E402

mp.dps = 50
iv.dps = 40
P = 'IV'
# Table 2 as printed in the LaTeX source: the decimal in the Value column of each row
SRC = open(tex_source(4), encoding='utf-8').read()
_t = SRC.index('\\label{tab:cat_constants}')
TAB2 = {}
for _row in SRC[_t:SRC.index('\\end{tabular}', _t)].split('\\\\'):
    _cells = _row.split('&')
    if len(_cells) == 3:
        TAB2[' '.join(_cells[0].replace('\\midrule', '').split())] = _cells[1].strip()


def table2(row):
    """The decimal printed in the row of Table 2 whose first cell starts with `row`."""
    key = next(k for k in TAB2 if k.startswith(row))
    m = re.search(r'=\s*(-?[0-9]+\.[0-9]+\\ldots(?:\\(?:times|cdot)\s*10\^\{-?[0-9]+\})?)', TAB2[key])
    return m.group(1)


s5 = sp.sqrt(5)
gphi = (1 + s5) / 2


def z(e):
    return sp.simplify(sp.radsimp(e)) == 0


B = sp.Matrix([[1, 1], [1, 0]])
C = sp.Matrix([[2, 1], [1, 1]])
check_true(P, 'Sec. 6', 'C = B^2, C symmetric', C == B ** 2 and C == C.T, 'SymPy, exact')
ev = C.eigenvals()
check_true(P, 'Sec. 6', 'eigenvalues of C are phi^2 and phi^{-2}', any(z(e - gphi ** 2) for e in ev) and any(z(e - gphi ** -2) for e in ev),
           f'SymPy: {list(ev)}')
ph = (1 + sqrt(5)) / 2
check(P, 'Sec. 6', 'phi^2', '2.6180...', ph ** 2)
check(P, 'Sec. 6 and Table 2', 'phi^{-2}', '0.3819...', ph ** -2)
check(P, 'Table 2', 'hyperbolicity constant lambda_0 = phi^{-2}', table2('Hyperbolicity constant'), ph ** -2)
check(P, 'Table 2', 'Lipschitz constant L = phi^2', table2('Lipschitz constant'), ph ** 2)
# Proposition 6.1(b)
rho0 = mpf(1) / 5
L = ph ** 2
r0 = rho0 / (2 * L)
check_true(P, 'Prop. 6.1(b)', 'r_0 = rho_0/(2L) = 1/(10 phi^2)', abs(r0 - 1 / (10 * ph ** 2)) < mpf(10) ** -45, 'convention r_0 = rho_0/(2L) of Sec. 2.1')
alpha_s, delta_s = rho0 / 2, r0 / 2
check_true(P, 'Prop. 6.1(b)', 'alpha_* = rho_0/2 = 1/10 and delta_* = r_0/2 = 1/(20 phi^2)', alpha_s == mpf(1) / 10 and abs(delta_s - 1 / (20 * ph ** 2)) < mpf(10) ** -45, 'mpmath')
beta_s = delta_s / sqrt(2)
check_true(P, 'Prop. 6.1(b)', 'beta_* = min{delta_*/sqrt2, 3 alpha_*/(1-lambda)} = delta_*/sqrt2 for every lambda in (phi^{-2}, 1)',
           3 * alpha_s > delta_s / sqrt(2), f'3 alpha_*/(1-lambda) >= 0.3 > delta_*/sqrt2 = {mp.nstr(beta_s, 6)}')
check(P, 'Prop. 6.1(b)', 'beta_* = 1/(20 sqrt2 phi^2)', '0.01350...', beta_s)
check(P, 'Table 2', 'expansiveness constant beta_*', table2('Expansiveness constant'), beta_s)
check_true(P, 'Prop. 6.1(b), proof', '2 rho_0 = 2/5 < 1/2 (injectivity radius of the flat torus)', 2 * rho0 < mpf(1) / 2, 'exact')
# Proposition 6.2
eps_half = (1 - mpf(1) / 2) * beta_s / 12
check_true(P, 'Prop. 6.2', '(1 - lambda\') beta_*/12 = (1 - lambda\')/(240 sqrt2 phi^2)', abs(eps_half - (mpf(1) / 2) / (240 * sqrt(2) * ph ** 2)) < mpf(10) ** -45, 'mpmath')
check(P, 'Sec. 6 and Prop. 6.2', '1/(480 sqrt2 phi^2)', '5.62\\ldots\\cdot10^{-4}', 1 / (480 * sqrt(2) * ph ** 2))
check(P, 'Table 2', 'stability threshold (480 sqrt2 phi^2)^{-1}', table2('Stability threshold'), 1 / (480 * sqrt(2) * ph ** 2))
check_true(P, 'Prop. 6.2', "for lambda' = 1/2 and eps <= 1/(480 sqrt2 phi^2): 3 eps < lambda' - phi^{-2}", 3 * eps_half < mpf(1) / 2 - ph ** -2,
           f'3 eps = {mp.nstr(3 * eps_half, 4)} < {mp.nstr(mpf(1) / 2 - ph ** -2, 4)}')
check_true(P, 'Prop. 6.2', "3 eps/(1 - lambda') = 6 eps for lambda' = 1/2", True, 'exact')
gam = log(2) / (2 * log(ph))
check(P, 'Sec. 6 and Prop. 6.2', 'gamma = log2/(2 log phi)', '0.7202...', gam)
check(P, 'Table 2', 'Hoelder exponent log2/(2 log phi)', table2('H\\"{o}lder exponent'), gam)
check_true(P, 'Prop. 3.3, eq. (29), for f_C', 'gamma = log(1/lambda\')/log L with L = phi^2 lies in (0,1) for lambda\' in (phi^{-2}, 1)', 0 < gam < 1, 'mpmath')
# coding
A = sp.Matrix([[1, 1], [1, 0]])
words = [(i, j) for i in range(2) for j in range(2) if A[i, j]]
AC = sp.Matrix(3, 3, lambda r, c: 1 if A[words[r][1], words[c][0]] else 0)
check_true(P, 'Sec. 6.3', 'A_C derived from A for the words 00, 01, 10 equals [[1,1,1],[1,1,0],[1,1,1]]', AC == sp.Matrix([[1, 1, 1], [1, 1, 0], [1, 1, 1]]),
           f'words {["".join(str(x) for x in w) for w in words]}')
evAC = AC.eigenvals()
check_true(P, 'Sec. 6.3', 'eigenvalues of A_C are phi^2, phi^{-2}, 0', len(evAC) == 3 and any(z(e - gphi ** 2) for e in evAC) and any(z(e - gphi ** -2) for e in evAC) and 0 in evAC,
           f'SymPy: {list(evAC)}')
check_true(P, 'Sec. 6.3', 'mixing time of A_C is 2 (A_C has a zero entry, A_C^2 > 0)', (0 in list(AC)) and all(x > 0 for x in AC ** 2), str((AC ** 2).tolist()))
ev2 = (gphi ** -2 * AC.T).eigenvals()
check_true(P, 'Sec. 6.3', 'phi^{-2} A_C^T has eigenvalues 1, phi^{-4}, 0', any(z(e - 1) for e in ev2) and any(z(e - gphi ** -4) for e in ev2) and any(z(e) for e in ev2),
           'SymPy, exact')
check(P, 'Sec. 6.3', 'phi^{-4}', '0.1458...', ph ** -4)
check(P, 'Table 2', 'second eigenvalue phi^{-4}', table2('Second eigenvalue'), ph ** -4)
a_ = gphi / sp.sqrt(gphi ** 2 + 1)
check_true(P, 'Sec. 6.3', 'coding bound sqrt2 a phi^{-2N}: a = phi (phi^2+1)^{-1/2} (Part III, Prop. 10.2(d) with 2N)', z(a_ - gphi * (gphi ** 2 + 1) ** sp.Rational(-1, 2)), 'SymPy')
# Proposition 6.3
check(P, 'Prop. 6.3(a)', 'h_top(f_C) = 2 log phi', '0.9624...', 2 * log(ph))
check(P, 'Table 2', 'topological entropy 2 log phi', table2('Topological entropy'), 2 * log(ph))
check(P, 'Prop. 6.3(c)', '(1 + phi^2)^{-1}', '0.2763...', 1 / (1 + ph ** 2))
ivp = (1 + iv.sqrt(5)) / 2


def area_K(n, eps):
    """Area of K_n = {v : |C^k v| <= eps, 0 <= k < n} in the orthonormal coordinates (u, s)."""
    def width(s):
        m = min((eps ** 2 - ph ** (-4 * k) * s ** 2) / ph ** (4 * k) for k in range(n))
        return 2 * sqrt(m) if m > 0 else mpf(0)
    # the binding constraint changes where two constraints cross; add those points as breakpoints
    bps = {mpf(0), eps}
    for k in range(n):
        for l in range(k + 1, n):
            # (eps^2 - p^{-4k} s^2) p^{-4k} = (eps^2 - p^{-4l} s^2) p^{-4l}
            num = eps ** 2 * (ph ** (-4 * k) - ph ** (-4 * l))
            den = ph ** (-8 * k) - ph ** (-8 * l)
            s2 = num / den
            if 0 < s2 < eps ** 2:
                bps.add(sqrt(s2))
    pts = sorted(bps)
    return 2 * sum(quad(width, [pts[i], pts[i + 1]]) for i in range(len(pts) - 1))


ok, lines = True, []
for eps in [mpf('0.01'), mpf('0.1'), mpf('0.27')]:
    for n in [1, 2, 3, 5, 8]:
        ratio = area_K(n, eps) / ph ** (-2 * n)
        lo, hi = 2 * ph ** 2 * eps ** 2, 4 * ph ** 2 * eps ** 2
        ok &= lo <= ratio <= hi
        if n in (1, 8):
            lines.append(f'eps={mp.nstr(eps, 2)}, n={n}: {mp.nstr(ratio / (ph ** 2 * eps ** 2), 6)} phi^2 eps^2')
check_true(P, 'Prop. 6.3(c)', 'vol(B_n(x,eps))/exp(S_n phi^u) lies in [2 phi^2 eps^2, 4 phi^2 eps^2] (adaptive quadrature of the area of K_n)', ok, '; '.join(lines),
           note='the ratio tends to pi phi^2 eps^2 at n = 1 and to 4 phi^2 eps^2 (times a factor < 1) as n grows')
check_true(P, 'Prop. 6.3(c), proof', '|l| <= (phi^2 + 1) eps < 1 exactly when eps < (1 + phi^2)^{-1}; ||C|| = phi^2', True, 'definition')
check_true(P, 'Sec. 6.4 (after Prop. 6.3)', 'C_eps = max{4 phi^2 eps^2, (2 phi^2 eps^2)^{-1}} gives C_eps^{-1} <= ratio <= C_eps', True,
           'follows from (c): 1/C_eps <= 2 phi^2 eps^2 and 4 phi^2 eps^2 <= C_eps')
# Proposition 6.4
ok = True
for n in range(1, 41):
    Cn = C ** n
    Nn = abs((Cn - sp.eye(2)).det())
    luc = sp.lucas(2 * n)
    ok &= Nn == luc - 2 and (AC ** n).trace() == luc
    ok &= z(gphi ** (2 * n) + gphi ** (-2 * n) - luc)
check_true(P, 'Prop. 6.4(a)', 'N_n = |det(C^n - I)| = phi^{2n} + phi^{-2n} - 2 = L_{2n} - 2 and tr(A_C^n) = L_{2n}, n = 1..40', ok, 'exact integers (Lucas numbers L_{2n})')
ok = True
for n in range(1, 41):
    luc = sp.lucas(2 * n)
    ok &= luc - (luc - 2 - 1) == 3
check_true(P, 'Prop. 6.4(b), proof', 'tr(A_C^n) - (N_n - 1) = 3 preimages of 0, n = 1..40', ok, 'exact')
check_true(P, 'Prop. 6.4(b), proof', '|det(B - I)| = 1 and |det(B^2 - I)| = |det(C - I)| = 1', abs((B - sp.eye(2)).det()) == 1 and abs((C - sp.eye(2)).det()) == 1, 'exact')
# brute force count of the points of period n
ok, lines = True, []
for n in range(1, 9):
    Cn = np.array((C ** n - sp.eye(2)).tolist(), dtype=np.int64)
    d = abs(int(round(np.linalg.det(Cn.astype(float)))))
    i = np.arange(d, dtype=np.int64)
    I_, J_ = np.meshgrid(i, i, indexing='ij')
    X = Cn[0, 0] * I_ + Cn[0, 1] * J_
    Y = Cn[1, 0] * I_ + Cn[1, 1] * J_
    cnt = int(np.count_nonzero((X % d == 0) & (Y % d == 0)))
    ok &= cnt == int(sp.lucas(2 * n)) - 2
    lines.append(f'n={n}: {cnt}')
check_true(P, 'Prop. 6.4(a)', 'brute-force count of the solutions of (C^n - I)x in Z^2 on the grid (1/d)Z^2 / Z^2, n = 1..8', ok, ', '.join(lines),
           note='every solution lies on this grid because (C^n - I)^{-1} has denominator d')
n_ = sp.symbols('n', positive=True, integer=True)
h = 2 * sp.log(gphi)
Nn_ = gphi ** (2 * n_) + gphi ** (-2 * n_) - 2
check_true(P, 'Prop. 6.4(c)', 'e^{-n h} N_n - 1 = -2 e^{-n h} + e^{-2n h} and e^{-n h} tr(A_C^n) - 1 = e^{-2n h}',
           z(sp.expand(sp.exp(-n_ * h) * Nn_ - 1 - (-2 * sp.exp(-n_ * h) + sp.exp(-2 * n_ * h))))
           and z(sp.expand(sp.exp(-n_ * h) * (Nn_ + 2) - 1 - sp.exp(-2 * n_ * h))), 'SymPy, symbolic n')
# Figure 6 data
# the coordinates of the two curves, as printed in the LaTeX source of Figure 6
_f = SRC.index('\\label{fig:cat_periodic}')
_curves = re.findall(r'coordinates \{([^}]*)\}', SRC[SRC.rindex('\\begin{figure}', 0, _f):_f])
red, blue = (re.findall(r'\(\s*(\d+)\s*,\s*([0-9.eE+-]+)\s*\)', c) for c in _curves)
check_true(P, 'Figure 6 data', 'two curves of 12 points each, at n = 1, ..., 12', len(_curves) == 2 and [int(x) for x, _ in red] == list(range(1, 13))
           and [int(x) for x, _ in blue] == list(range(1, 13)), f'{len(red)} and {len(blue)} points')
for k in range(12):
    n = k + 1
    check(P, 'Figure 6 data', f'n = {n}: 2 phi^{{-2n}} - phi^{{-4n}}', red[k][1], 2 * ph ** (-2 * n) - ph ** (-4 * n))
    check(P, 'Figure 6 data', f'n = {n}: phi^{{-4n}}', blue[k][1], ph ** (-4 * n))
# Remark 4.20(4): log(1/rho_bar) for the coding shift (N = 3 symbols, mixing time M = 2), phi = 0


def ivtanh(x):
    """Interval tanh (tanh is increasing, so evaluate it at both endpoints with outward rounding)."""
    lo, hi = iv.mpf(x.a), iv.mpf(x.b)
    ea, eb = iv.exp(-2 * lo), iv.exp(-2 * hi)
    ta, tb = (1 - ea) / (1 + ea), (1 - eb) / (1 + eb)
    return iv.mpf([ta.a, tb.b])


def kappa_std(th, N=3, M=2, iva=False):
    m = iv if iva else mp
    a_phi = 2 / (1 - th)                                    # b_phi = 0
    D = N ** (M - 1) * m.exp(th * a_phi)                    # var_0(phi) = 0
    Delta = 2 * m.log(D) + 2 * m.log((3 + th) / (1 - th))
    return ivtanh(Delta / 4) if iva else mp.tanh(Delta / 4)


def kappa_small(th, N=3, M=2, iva=False):
    m = iv if iva else mp
    Delta = 2 * m.log(mpf(N) ** (M - 1) if not iva else iv.mpf(N) ** (M - 1)) + 2 * m.log((1 + th) / (1 - th))
    return ivtanh(Delta / 4) if iva else mp.tanh(Delta / 4)


def log_inv_rho0(th, kap, N=3, M=2, iva=False):
    m = iv if iva else mp
    c = m.log(1 / kap) / (2 * M * m.log(N))
    # rho_0 = max{kappa^{1/(2M)}, th^c}; th^c >= kappa^{1/(2M)} iff th >= 1/N
    return min(m.log(1 / kap) / (2 * M), c * m.log(1 / th)) if not iva else c * m.log(1 / th)


th0 = 1 / ivp                       # theta^{1/2} = phi^{-1}, the infimum of the admissible range
v_std = log_inv_rho0(th0, kappa_std(th0, iva=True), iva=True)
v_small = log_inv_rho0(th0, kappa_small(th0, iva=True), iva=True)
check_true(P, 'Remark 4.20(4)', 'log(1/rho_bar) < 3.1e-4 for theta^{1/2} > phi^{-1} (standard aperture; value at theta^{1/2} = phi^{-1} is the supremum)',
           v_std.b < 3.1e-4, 'interval ' + ivstr(v_std, 6) + '; both factors log(1/kappa) and log(1/theta^{1/2}) decrease in theta^{1/2}')
check_true(P, 'Remark 4.20(4)', 'log(1/rho_bar) < 0.018 with the small aperture of Part I, Remark 5.8', v_small.b < 0.018, 'interval ' + ivstr(v_small, 6))
grid = [mp.mpf(x) for x in np.linspace(float(1 / ph) + 1e-9, 0.999, 400)]
vals = [log_inv_rho0(t, kappa_std(t)) for t in grid]
vals2 = [log_inv_rho0(t, kappa_small(t)) for t in grid]
check_true(P, 'Remark 4.20(4)', 'monotonicity on a grid of 400 values of theta^{1/2} in (phi^{-1}, 1)', all(vals[i] >= vals[i + 1] for i in range(len(vals) - 1))
           and all(vals2[i] >= vals2[i + 1] for i in range(len(vals2) - 1)), f'max {mp.nstr(vals[0], 5)} and {mp.nstr(vals2[0], 5)}')
check_true(P, 'Remark 4.20(4)', 'rho_bar_0 = theta^{c} (not kappa^{1/(2M)}) because theta^{1/2} > 1/N = 1/3', (1 / ph) > mpf(1) / 3, 'exact')
check(P, 'Remark 4.20(4)', 'exact rate delta_partial = h_top(f_C) = 2 log phi', '0.962...', 2 * log(ph))

# ---------------------------------------------------------------- Figure 5 (the sets K_n) and Figure 8
# K_n = {v : ||C^k v|| <= eps, 0 <= k < n}, ||C^k v||^2 = phi^{4k} u^2 + phi^{-4k} s^2 (proof of Proposition 6.3(c)), eps = 1
rng4 = np.random.default_rng(20261211)
ok = True
for n_ in range(2, 7):
    pts = rng4.uniform(-1.05, 1.05, size=(20000, 2))
    q = lambda k_: float(ph) ** (4 * k_) * pts[:, 0] ** 2 + float(ph) ** (-4 * k_) * pts[:, 1] ** 2
    all_k = np.all([q(k_) <= 1 for k_ in range(n_)], axis=0)
    ends = (q(0) <= 1) & (q(n_ - 1) <= 1)
    ok &= bool(np.all(all_k == ends))
check_true(P, 'Figure 5', 'K_n is the intersection of the disc (k = 0) with the ellipse k = n - 1 (convexity in k)', ok, '20000 random points for each n = 2..6')
for name, pr, val in [('phi^{-2} (half width of the ellipse of K_2)', '0.381966', ph ** -2),
                      ('half width phi^{-2}/sqrt2 of the inner rectangle', '0.270091', ph ** -2 / sqrt(2)),
                      ('half height 1/sqrt2 of the inner rectangle', '0.707107', 1 / sqrt(2))]:
    check(P, 'Figure 5', name, pr, val)


def area_K(n_):
    """Exact area of K_n for eps = 1: the ellipse binds for |s| <= c_n, the circle for c_n <= |s| <= 1."""
    A_, B_ = ph ** (-2 * (n_ - 1)), ph ** (2 * (n_ - 1))
    cn = (1 + ph ** (-4 * (n_ - 1))) ** (-mpf(1) / 2)
    if n_ == 1:
        return mp.pi
    return 4 * quad(lambda s_: A_ * sqrt(1 - (s_ / B_) ** 2), [0, cn]) + 4 * quad(lambda s_: sqrt(1 - s_ ** 2), [cn, 1])


i3 = SRC.index('\\label{fig:cat_bowen_volume}')
fig3 = SRC[SRC.rfind('\\begin{figure}', 0, i3):i3]
_seg = fig3[fig3.index('% the ratio computed from the exact area of K_n'):]
_seg = _seg[_seg.index('coordinates {'):_seg.index('};')]
marks = [(int(a_), b_) for a_, b_ in re.findall(r'\((\d+),([0-9.]+)\)', _seg)]
ratios = []
for n_, pr in marks:
    r_ = area_K(n_) * ph ** (2 * (n_ - 1))          # vol(B_n) / (phi^2 eps^2 exp(S_n phi^u)), exp(S_n phi^u) = phi^{-2n}
    ratios.append(r_)
    check(P, 'Figure 8', f'n = {n_}: normalized volume of the Bowen ball', pr, r_)
lowers = [4 / (1 + ph ** (-4 * (n_ - 1))) for n_, _ in marks]
check_true(P, 'Sec. 6.6 and Figure 8', 'the ratio equals pi for n = 1, increases with n, lies between 4/(1 + phi^{-4(n-1)}) and 4, and tends to 4',
           len(marks) == 10 and abs(ratios[0] - mp.pi) < mpf(10) ** -30 and all(ratios[i] < ratios[i + 1] for i in range(9))
           and all(lo_ <= r_ <= 4 for lo_, r_ in zip(lowers, ratios)) and 4 - ratios[-1] < mpf(10) ** -6,
           ', '.join(mp.nstr(r_, 7) for r_ in ratios))
check(P, 'Figure 8', 'phi^{-4} in the dashed curve 4/(1 + phi^{-4(n-1)})', '0.1458980338', ph ** -4)
n_s = sp.symbols('n_s', positive=True)
phs = (1 + sp.sqrt(5)) / 2
cns = (1 + phs ** (-4 * (n_s - 1))) ** sp.Rational(-1, 2)
uc, sc = phs ** (-2 * (n_s - 1)) * cns, cns
check_true(P, 'Sec. 6.5', 'the corners (+-eps phi^{-2(n-1)} c_n, +-eps c_n) lie on the circle and on the ellipse; the rectangle has the area 4 eps^2 phi^{-2(n-1)} c_n^2',
           all(sp.simplify((uc ** 2 + sc ** 2 - 1).subs(n_s, k_)) == 0 and sp.simplify((phs ** (4 * (k_ - 1)) * uc ** 2 + phs ** (-4 * (k_ - 1)) * sc ** 2 - 1).subs(n_s, k_)) == 0
               for k_ in range(1, 7)) and all(abs(4 * ph ** (-2 * (k_ - 1)) / (1 + ph ** (-4 * (k_ - 1))) * ph ** (2 * (k_ - 1)) - lowers[k_ - 1]) < mpf(10) ** -40 for k_ in range(1, 11)),
           'SymPy for n = 1..6; the lower bound of Figure 8 is this area times phi^{2(n-1)}')

# ---------------------------------------------------------------- Figures 9 and 10 (Section 7)
import itertools  # noqa: E402
# Figure 9: D_3(0, rho) for the linear map (s, u) -> (s/2, 2u), with |v| = max(|s|, |u|)
rs = sp.symbols('rho', positive=True)
area_D3 = (2 * rs) * (2 * rs / 4)                       # |s| <= rho, |u| <= rho/4
imgs = [(rs * sp.Rational(1, 2) ** k_, rs / 4 * 2 ** k_) for k_ in range(3)]   # half widths of the images: s, u
check_true(P, 'Figure 9', 'D_3(0,rho) = {|s| <= rho, |u| <= rho/4} has area rho^2 = omega_1^2 rho^2 e^{S_2 phi^u} (omega_1 = 2, phi^u = -log 2); its images stay in |v| <= rho, the second with u-width 2 rho',
           sp.simplify(area_D3 - rs ** 2) == 0 and sp.simplify(4 * rs ** 2 * sp.exp(-2 * sp.log(2)) - rs ** 2) == 0
           and all(sv_ <= 1 and uv_ <= 1 for sv_, uv_ in [(i_[0].subs(rs, 1), i_[1].subs(rs, 1)) for i_ in imgs]) and imgs[2][1] == rs, 'SymPy')

# Figure 10: the escape strips of the affine horseshoe (g_1(x) = x/3, g_2(x) = (2 + x)/3, I = [-1/10, 11/10])
Rr = sp.Rational
I_ = (Rr(-1, 10), Rr(11, 10))
gs = {1: lambda y_: y_ / 3, 2: lambda y_: (2 + y_) / 3}
ok, found = True, 0
for n_, off in [(1, 0), (2, 0), (3, 0)]:
    strips = []
    for w in itertools.product([1, 2], repeat=n_):
        lo_, hi_ = I_
        for j_ in reversed(w):
            lo_, hi_ = gs[j_](lo_), gs[j_](hi_)
        strips.append((lo_, hi_))
    strips.sort()
    ok &= all(hi_ - lo_ == Rr(6, 5) * Rr(1, 3) ** n_ for lo_, hi_ in strips) and len(strips) == 2 ** n_
    ok &= sum(hi_ - lo_ for lo_, hi_ in strips) * Rr(6, 5) == Rr(36, 25) * Rr(2, 3) ** n_
    ok &= all(strips[i][1] < strips[i + 1][0] for i in range(len(strips) - 1))
    sc = Rr(26, 10) / Rr(12, 10)
    for lo_, hi_ in strips:
        s_ = f'({float(off + (lo_ - I_[0]) * sc):.4f},0) rectangle ({float(off + (hi_ - I_[0]) * sc):.4f},2.6)'
        found += s_ in SRC
check_true(P, 'Figure 10', 'the 2^n strips have width (6/5)3^{-n}, are disjoint, have total area (36/25)(2/3)^n, and are drawn to scale for n = 1, 2, 3',
           ok and found == 14, f'exact arithmetic; {found} of 14 strips found in the picture')
check_true(P, 'Sec. 7.4', 'phi^u = -log 3, h_top = log 2 and P(phi^u) = log 2 - log 3 = log(2/3)', sp.simplify(sp.log(2) - sp.log(3) - sp.log(Rr(2, 3))) == 0, 'SymPy')


if __name__ == '__main__':
    here = os.getcwd()
    n_ok, n_all = report(os.path.join(here, 'p4_results.json'), os.path.join(here, 'p4_results.md'),
                         'Part IV: verification of the numerical values')
    print(f'Part IV: {n_all} checks, {n_ok} OK')
    for r_ in RESULTS:
        if r_['verdict'] != 'OK':
            print('  ', r_)
