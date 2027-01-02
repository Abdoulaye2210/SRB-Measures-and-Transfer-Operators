"""Part IV: the points of the curves of six figures.

 1. Section 5.4: orbits of the Anosov diffeomorphism (x_1,x_2) -> (2 x_1 + x_2 + (d/2 pi) sin 2 pi x_1, x_1 + x_2), d = 0.9,
    and of its inverse.
 2. Section 6.2: the conjugacy between f_C and f_C composed with the shear (x_1, x_2 + (d/2 pi) sin 2 pi x_1), d = 0.6.
 3. Section 6.5: the points of period 4 and 5 of f_C.
 4. Section 8.1: the function S_G(eps) of Main Theorem 8.1 for the three examples of Table 4.
 5. Example 8.5(2): the averages of dist(y + t, C)^alpha over the Cantor set.
 6. Section 8.5: the function psi of Proposition 8.9 for A = (1 1; 1 0) and B = A^2.
Run: python p4_graphs.py    (numpy; about ten seconds)
"""
import math
import os
import re
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graphs import PAIR, Figure, finish, ok, tex_source, typed  # noqa: E402

gm = (1 + math.sqrt(5)) / 2
C = np.array([[2, 1], [1, 1]])
ca, cb = gm / math.sqrt(gm ** 2 + 1), 1 / math.sqrt(gm ** 2 + 1)
EU, ES = np.array([ca, cb]), np.array([cb, -ca])            # unit eigenvectors of C for phi^2 and phi^(-2)
lu, ls = gm ** 2, gm ** -2

# ---------------------------------------------------------------- 1. orbits of a dissipative Anosov map
D1 = 0.9
TWO = 2 * math.pi


def dis(p):
    x, y = p
    return (2 * x + y + D1 / TWO * math.sin(TWO * x)) % 1.0, (x + y) % 1.0


def dis_inv(p):
    """x + d/(2 pi) sin 2 pi x = p_1 - p_2 (mod 1), y = p_2 - x."""
    c = p[0] - p[1]
    x = c
    for _ in range(200):
        s = x - (x + D1 / TWO * math.sin(TWO * x) - c) / (1 + D1 * math.cos(TWO * x))
        if abs(s - x) < 1e-15:
            break
        x = s if abs(s - x) < 0.3 else x - 0.3 * math.copysign(1, x + D1 / TWO * math.sin(TWO * x) - c)
    return x % 1.0, (p[1] - x) % 1.0


def orbit(F, p, n, skip=50):
    for _ in range(skip):
        p = F(p)
    out = [p]
    for _ in range(n - 1):
        out.append(F(out[-1]))
    return out


def circ(a, b):
    d = abs(a - b) % 1.0
    return min(d, 1 - d)


NP = 3000
fw, bw = orbit(dis, (0.1, 0.2), NP), orbit(dis_inv, (0.1, 0.2), NP)
ok('dis_inv is the inverse of dis', max(max(circ(a, b) for a, b in zip(dis(dis_inv(p)), p)) for p in fw[:300]) < 1e-12)
if '--write' in sys.argv:
    Figure(4, 'fig:srb_orbits').add('forward', fw, 3, 3).add('backward', bw, 3, 3).done()
else:
    # another computer finds another orbit, because the rounding errors grow; the printed points are checked to be pieces of
    # orbits: the image of a printed point is the next printed point up to the rounding to three decimals
    src = open(tex_source(4), encoding='utf-8').read()
    k = src.index('\\label{fig:srb_orbits}')
    body = src[src.rindex('\\begin{figure}', 0, k):k]
    lists = [[(float(a), float(b)) for a, b in PAIR.findall(m)] for m in re.findall(r'coordinates\s*\{([^}]*)\}', body)]
    lists = [x for x in lists if len(x) > 1000]
    ok('fig:srb_orbits: two lists of 3000 points', [len(x) for x in lists] == [NP, NP])
    lip = 4.0                                               # bound for the norm of the derivative of the map
    e1 = max(max(circ(a, b) for a, b in zip(dis(p), q)) for p, q in zip(lists[0], lists[0][1:]))
    e2 = max(max(circ(a, b) for a, b in zip(dis(q), p)) for p, q in zip(lists[1], lists[1][1:]))
    ok('fig:srb_orbits: forward and backward orbit', e1 < 0.0005 * (lip + 1) + 1e-9 and e2 < 0.0005 * (lip + 1) + 1e-9, f'{e1:.4f}, {e2:.4f}')
long = orbit(dis, (0.1, 0.2), 200000)
long_b = orbit(dis_inv, (0.1, 0.2), 200000)
ep = np.mean([-math.log(1 + D1 * math.cos(TWO * p[0])) for p in long])
epb = np.mean([-math.log(1 + D1 * math.cos(TWO * p[0])) for p in long_b])
ok('mean of -log|det Df| along the two orbits: positive and negative', ep > 0.1 and epb < -0.1, f'{ep:.3f}, {epb:.3f}')
dev = lambda o: np.histogram2d([p[0] for p in o], [p[1] for p in o], bins=20, range=[[0, 1], [0, 1]])[0] / len(o) * 400
ok('largest and smallest density on a grid of 20 x 20 squares', True, f'{dev(long).max():.2f}, {dev(long).min():.2f}; {dev(long_b).max():.2f}, {dev(long_b).min():.2f}')

# ---------------------------------------------------------------- 2. the conjugacy
D2 = 0.6
W = np.array([1.0, 1.0])
Wu, Ws = W @ EU, W @ ES


def conjugacy(X, K=24, steps=400):
    """h(x) = x + u(x), where C u(x) + (d/2 pi) sin(2 pi (x + u(x))_1) (1,1) = u(C x)."""
    X = np.asarray(X, float)
    orb = [None] * (2 * K + 1)
    Ci = np.array([[1, -1], [-1, 2]])
    orb[K] = X % 1.0
    for k in range(K):
        orb[K + k + 1] = (orb[K + k] @ C.T) % 1.0
        orb[K - k - 1] = (orb[K - k] @ Ci.T) % 1.0
    first = np.array([o[:, 0] for o in orb])
    uu, us = np.zeros_like(first), np.zeros_like(first)
    for _ in range(steps):
        s = D2 / TWO * np.sin(TWO * (first + ca * uu + cb * us))
        nu, ns = np.zeros_like(uu), np.zeros_like(us)
        nu[:-1] = (uu[1:] - Wu * s[:-1]) / lu
        ns[1:] = ls * us[:-1] + Ws * s[:-1]
        d = max(np.abs(nu - uu).max(), np.abs(ns - us).max())
        uu, us = nu, ns
        if d < 1e-13:
            break
    return X + uu[K][:, None] * EU + us[K][:, None] * ES


def gd(X):
    X = np.asarray(X, float)
    return X @ C.T + (D2 / TWO * np.sin(TWO * X[:, 0]))[:, None] * W


rng = np.random.default_rng(4)
X = rng.random((200, 2))
E = gd(conjugacy(X)) - conjugacy(X @ C.T)
ok('h(f_C(x)) = g(h(x))', np.abs(E - np.round(E)).max() < 1e-6, f'{np.abs(E - np.round(E)).max():.1e}')
X = rng.random((4000, 2))
DISP = np.linalg.norm(conjugacy(X) - X, axis=1).max()
ok('largest displacement |h(x) - x|', DISP < 0.1, f'{DISP:.3f}')
for c in np.linspace(-1, 1, 21):                            # cones: v >= 0 for Dg, v_1 >= 0 >= v_2 for the inverse
    M = np.array([[2 + D2 * c, 1], [1 + D2 * c, 1]])
    Mi = np.linalg.inv(M)
    assert abs(np.linalg.det(M) - 1) < 1e-12 and M.min() > 0
    assert min(M[:, 0].sum(), M[:, 1].sum()) >= min(3 - 2 * D2, 2) - 1e-12 > 1
    assert Mi[0, 0] > 0 > Mi[1, 0] and Mi[0, 1] < 0 < Mi[1, 1] and min(abs(Mi[:, 0]).sum(), abs(Mi[:, 1]).sum()) >= 2 - D2 - 1e-12 > 1
ok('the cone conditions for g', True)


def simplify(P, tol):
    if len(P) < 3:
        return P
    d = P[-1] - P[0]
    n = np.hypot(*d)
    w = P - P[0]
    e = np.abs(w[:, 0] * d[1] - w[:, 1] * d[0]) / n if n > 1e-12 else np.hypot(w[:, 0], w[:, 1])
    k = int(e.argmax())
    return P[[0, -1]] if e[k] <= tol else np.vstack([simplify(P[:k + 1], tol)[:-1], simplify(P[k:], tol)])


def wrap(P):
    """A polygon in the plane, cut at the lines x_i = integer and moved into the unit square."""
    Q = [P[0]]
    for p, q in zip(P, P[1:]):
        ts = {1.0}
        for i in (0, 1):
            lo, hi = sorted((p[i], q[i]))
            for m in range(math.ceil(lo - 1e-12), math.floor(hi + 1e-12) + 1):
                if q[i] != p[i]:
                    t = (m - p[i]) / (q[i] - p[i])
                    if 1e-9 < t < 1 - 1e-9:
                        ts.add(t)
        Q += [p + t * (q - p) for t in sorted(ts)]
    out, cur, cell = [], [Q[0]], None
    for p, q in zip(Q, Q[1:]):
        c = np.floor((p + q) / 2)
        if cell is not None and (c != cell).any():
            out.append(np.array(cur) - cell)
            cur = [p]
        cell = c
        cur.append(q)
    out.append(np.array(cur) - cell)
    return [np.clip(o, 0, 1) for o in out if len(o) > 1 and np.abs(o[0] - o[-1]).max() > 1e-6]


fig = Figure(4, 'fig:perturbed_partition')
LEN = 4.5
for name, e in (('unstable', EU), ('stable', ES)):
    t = np.linspace(-LEN, LEN, 1801)[:, None]
    straight = [p for c in wrap(np.array([-LEN * e, LEN * e])) for p in (c[0], c[-1])]
    fig.add(f'{name}_line', straight, 3, 3, '--')
    H = conjugacy(t * e)
    for i, c in enumerate(wrap(H)):
        fig.add(f'{name}_image{i}', simplify(c, 0.0015), 3, 3)
# the boundary of the image of the square Q_1 = [a,a+b] x [0,b] in the coordinates (u,s)
t = np.linspace(0, 1, 61)[:, None]
sides = [ca + cb * t, 0 * t], [ca + cb + 0 * t, cb * t], [ca + cb - cb * t, cb + 0 * t], [ca + 0 * t, cb - cb * t]
fig.add('image_Q1', np.vstack([simplify(conjugacy(u * EU + v * ES), 0.0015)[:-1] for u, v in sides]), 3, 3)
fig.done()
# the images are pieces of the invariant manifolds of the fixed point 0 of g: g^(-k) and g^k contract them
P = conjugacy(np.array([0.3 * ES, 0.9 * ES, -0.7 * ES]))
for _ in range(12):
    P = gd(P)
P = P - np.round(P)
ok('points of the image of the stable line converge to 0', np.abs(P).max() < 1e-3, f'{np.abs(P).max():.1e}')

# ---------------------------------------------------------------- 3. periodic points


def lucas(n):
    a, b = 2, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


fig = Figure(4, 'fig:cat_points')
for n in (4, 5):
    M = np.linalg.matrix_power(C, n) - np.eye(2, dtype=int)
    M = [[int(v) for v in r] for r in M]
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    pts = set()
    N = abs(det)
    for i in range(N):
        for j in range(N):
            x = Fraction(M[1][1] * i - M[0][1] * j, det) % 1
            y = Fraction(-M[1][0] * i + M[0][0] * j, det) % 1
            pts.add((x, y))
        if len(pts) == N and i > 2:
            break
    step = lambda p: ((2 * p[0] + p[1]) % 1, (p[0] + p[1]) % 1)
    good = True
    for p in pts:
        q = p
        for _ in range(n):
            q = step(q)
        good &= q == p
    if n % 2:
        L = lucas(n)
        same = pts == {(Fraction(i, L), Fraction(j, L)) for i in range(L) for j in range(L)}
    else:
        F = fib(n)
        same = N == 5 * F * F and all(((2 * F * p[0] - F * p[0] + 2 * F * p[1]).denominator == 1 and (2 * F * p[0] - F * p[1]).denominator == 1) for p in pts)
    ok(f'n = {n}: {N} points, all of period {n}, and the group of the text', len(pts) == N and good and same)
    fig.add(f'n{n}', sorted((float(x), float(y)) for x, y in pts), 4, 4)
    best = None                                             # an orbit of least period n in the interior of the square
    for p in sorted(pts):
        o = [p]
        for _ in range(n - 1):
            o.append(step(o[-1]))
        if len(set(o)) == n and all(0 < c < 1 for q in o for c in q):
            best = o
            break
    fig.add(f'orbit{n}', [(float(x), float(y)) for x, y in best], 4, 4)
    ok(f'n = {n}: the marked orbit', len(set(best)) == n and step(best[-1]) == best[0], ' '.join(f'({x},{y})' for x, y in best))
fig.done()
B = np.array([[1, 1], [1, 0]])
for n in range(1, 12):
    Bn = np.linalg.matrix_power(B, n)
    Cn = np.linalg.matrix_power(C, n)
    if n % 2:
        assert (Cn - np.eye(2, dtype=int) == lucas(n) * Bn).all()
    else:
        assert (Cn - np.eye(2, dtype=int) == fib(n) * Bn @ (2 * B - np.eye(2, dtype=int))).all()
ok('C^n - I = L_n B^n for odd n and F_n B^n (2B - I) for even n', True)

# ---------------------------------------------------------------- 4. the worst case
lam = lambda t: (math.exp(t) + math.sqrt(math.exp(2 * t) + 4 * math.exp(t))) / 2
CASES = {
    'golden': (lambda t: math.log(lam(t)) - math.log(gm), lambda t: (lam(t) + 1) / (lam(t) + 2), gm / math.sqrt(5), 1.0, math.sqrt(1 / (5 * math.sqrt(5)))),
    'bernoulli': (lambda t: math.log(0.7 * math.exp(t) + 0.3), lambda t: 0.7 * math.exp(t) / (0.7 * math.exp(t) + 0.3), 0.7, 1.0, math.sqrt(0.21)),
    'ising': (lambda t: math.log((math.e * math.cosh(t) + math.sqrt((math.e * math.sinh(t)) ** 2 + math.exp(-2))) / (2 * math.cosh(1))),
              lambda t: math.e * math.sinh(t) / math.sqrt((math.e * math.sinh(t)) ** 2 + math.exp(-2)), 0.0, 1.0, math.e),
}
fig = Figure(4, 'fig:worst_case')
EPS = [10 ** (-6 + 6 * k / 36) for k in range(37)]


def S(name, eps):
    p, dp, m, top, sig = CASES[name]
    d = lambda t: t * dp(t) - p(t)
    lo, hi = 0.0, 1e-4
    while d(hi) < 2 * eps:
        lo, hi = hi, 2 * hi
        if hi > 300:
            return top
    for _ in range(100):
        t = (lo + hi) / 2
        lo, hi = (t, hi) if d(t) < 2 * eps else (lo, t)
    return dp(lo)


for name, (p, dp, m, top, sig) in CASES.items():
    fig.add(name, [(e, S(name, e) - m) for e in EPS], 'e3', 'e3')
fig.done()
ok('S_G(eps) - mean is close to 2 sigma eps^(1/2) for small eps', all(abs((S(k, 1e-6) - v[2]) / (2 * v[4] * 1e-3) - 1) < 5e-3 for k, v in CASES.items()))
ok('2 sigma = 0.60, 0.92, 5.44', [round(2 * v[4], 2) for v in CASES.values()] == [0.60, 0.92, 5.44])
ok('the infimum in (8.2) gives the same value', all(abs(min((v[0](t) + 2 * e) / t for t in np.geomspace(1e-3, 60, 40001)) - S(k, e)) < 1e-5
   for k, v in CASES.items() for e in (1e-4, 1e-2, 0.05)))
ok('S_G(eps) is the maximum for eps >= 0.2406, 0.1783 and 0.0635', all(abs(S(k, e + 2e-4) - 1) < 1e-9 and S(k, e - 2e-4) < 1 for k, e in
   (('golden', math.log(gm) / 2), ('bernoulli', -math.log(0.7) / 2), ('ising', (math.log(2 * math.cosh(1)) - 1) / 2))))

# ---------------------------------------------------------------- 5. the Cantor set
Y = np.zeros(1)
for _ in range(15):
    Y = np.concatenate([Y / 3, (Y + 2) / 3])               # left end points of the intervals of level 15
Y = np.sort(Y) + 3.0 ** -15 / 2


def dist(x):
    """Distance from the middle-third Cantor set (level 30)."""
    x = np.asarray(x, float)
    out, scale = np.zeros_like(x), 1.0
    lo = np.zeros_like(x)
    done = np.zeros(x.shape, bool)
    r = x.copy()
    out = np.where(r < 0, -r, np.where(r > 1, r - 1, 0))
    done |= (r < 0) | (r > 1)
    for _ in range(30):
        gap = (~done) & (r > 1 / 3) & (r < 2 / 3)
        out = np.where(gap, scale * np.minimum(r - 1 / 3, 2 / 3 - r), out)
        done |= gap
        r = np.where(r <= 1 / 3, 3 * r, 3 * r - 2)
        scale /= 3
    return out


avg = lambda t, al: float(np.mean(dist(Y + t) ** al))
fig = Figure(4, 'fig:cantor_average')
TT = [0.5 * 3 ** (-4 * k / 240) for k in range(240, -1, -1)]      # 60 points in each period of log t
rows = {}
for al, nm in ((1.0, 'one'), (0.5, 'half')):
    rows[nm] = [(t, avg(t, al) / t ** al) for t in TT]
    fig.add(nm, rows[nm], 'e4', 4)
fig.done()
ok('I(t/3) = 3^(-alpha) I(t) for t <= 1/2', all(abs(avg(t / 3, al) * 3 ** al / avg(t, al) - 1) < 2e-3 for t in (0.5, 0.41, 0.3, 0.17) for al in (1.0, 0.5)))
ok('range of the quotients', True, '; '.join(f'{nm}: {min(v for _, v in r):.4f} to {max(v for _, v in r):.4f}, at t = 1/2: {r[-1][1]:.4f}' for nm, r in rows.items()))
ok('lower bound of the text for t = 3^(-n)/2: (1/4) 9^(-alpha)', all(rows[nm][-1][1] >= 0.25 * 9 ** -al for al, nm in ((1.0, 'one'), (0.5, 'half'))))

# ---------------------------------------------------------------- 6. the conjugacy of Proposition 8.9
a, b, e1 = gm, gm ** 2, ca                                  # eigenvalues of A and B = A^2, first component of e'


def psi(t):
    return -sum(a ** -(k + 1) * np.cos(TWO * b ** k * np.asarray(t) * e1) for k in range(34))


def rise(t):
    """psi(t e') - psi(0) = sum of a^(-k-1) (1 - cos)."""
    return sum(a ** -(k + 1) * 2 * np.sin(math.pi * b ** k * np.asarray(t) * e1) ** 2 for k in range(60 if np.max(t) < 1e-3 else 40))


fig = Figure(4, 'fig:conjugacy_exponent')
T1 = np.linspace(-0.6, 0.6, 721)
fig.add('graph', zip(T1, psi(T1)), 4, 3)
T2 = np.geomspace(1e-5, 1, 181)
fig.add('rise', zip(T2, rise(T2)), 'e3', 'e3')
tn = [b ** -n / (2 * e1) for n in range(0, 12)]
fig.add('points', [(t, float(rise(t))) for t in tn], 'e3', 'e3')
fig.done()
ok('lower bound (2/a)(2 e_1 t)^(1/2) at the points t_n', all(rise(t) >= 2 / a * math.sqrt(2 * e1 * t) - 1e-12 for t in tn))
q = rise(np.geomspace(1e-6, 1e-2, 20001)) / np.sqrt(np.geomspace(1e-6, 1e-2, 20001))
ok('psi(t e\') - psi(0) lies between two multiples of t^(1/2)', True, f'{q.min():.3f}, {q.max():.3f}')
ok('psi(By) = a psi(y) + cos(2 pi y_1) along the line', np.abs(psi(b * T1[::7]) - a * psi(T1[::7]) - np.cos(TWO * T1[::7] * e1)).max() < 1e-5)
typed(4, [('0.598140', 2 * 5 ** -0.75), ('0.916515', 2 * math.sqrt(0.21)), ('5.436564', 2 * math.e), ('1.236068', 2 / gm), ('1.701302', 2 * ca)])
finish()
