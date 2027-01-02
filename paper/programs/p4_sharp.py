"""Part IV, Section 8 and Tables 3 and 4: numerical checks.

1. Table 4: the factor of eps^(1/2) in the stability for the uniform norm (closed formula of Part I,
   oscillation of the solution of the Poisson equation, best constant 2 sigma) in three subshifts.
2. Main Theorem 8.1: the formula for the worst case against random Markov measures, and the expansion.
3. Example 8.5(2): the averages of dist(y + t, C)^alpha with respect to the Cantor measure.
4. Theorem 8.8: the vector field X and the derivative of the pressure, on periodic orbits of a
   perturbed automorphism of the torus.
5. Proposition 8.9: the lower bound for the increments of the conjugacy.
6. Proposition 8.12: the pressure gap for subshifts obtained by excluding a word.
7. Main Theorem 8.10: the Gibbs constants from specification, for a symbolic example.
8. Table 3: bounds and exact values for the automorphism f_C.
9. Proposition 8.13: the constants of the proof, 400 Markov measures, and a perturbed automorphism.
Run: python p4_sharp.py   (numpy and mpmath; a few seconds)
"""
import itertools
import math

import numpy as np
from mpmath import mp, mpf, sqrt, log, exp, tanh, cosh

mp.dps = 40
FAIL = []


def ok(name, cond, info=''):
    print(('ok   ' if cond else 'FAIL ') + name + ('   ' + str(info) if info != '' else ''))
    if not cond:
        FAIL.append(name)


# ------------------------------------------------------------------ transfer matrices on two symbols
def perron(M):
    w, V = np.linalg.eig(M)
    i = int(np.argmax(w.real))
    r = np.abs(V[:, i].real)
    w2, U = np.linalg.eig(M.T)
    j = int(np.argmax(w2.real))
    l = np.abs(U[:, j].real)
    return float(w[i].real), l / (l @ r), r


def markov(A, phi):
    """Gibbs measure of a potential phi(a, b) on the subshift with matrix A: pressure, P, pi."""
    M = A * np.exp(phi)
    lam, l, r = perron(M)
    P = M * r[None, :] / (lam * r[:, None])
    pi = l * r
    return math.log(lam), P, pi / pi.sum()


def pressure(A, phi):
    return math.log(perron(A * np.exp(phi))[0])


def entropy(P, pi):
    with np.errstate(divide='ignore', invalid='ignore'):
        L = np.where(P > 0, P * np.log(P), 0.0)
    return -float(pi @ L.sum(1))


def poisson_osc(P, pi, g):
    """Oscillation of the solution of the Poisson equation for g(x_0), backward operator."""
    # normalized operator on functions of one coordinate: (T u)(x) = sum_a g(a|x) u(a), reversed chain
    Q = (pi[:, None] * P).T / pi[:, None]
    gb = float(pi @ g)
    # u_f(x) = sum_n T^n (f - fbar); f depends on x_0, T^n f depends on x_0
    n = len(g)
    u = np.linalg.solve(np.eye(n) - Q + np.outer(np.ones(n), pi), g - gb)
    return float(u.max() - u.min())


def asym_var(P, pi, g):
    n = len(g)
    gb = g - pi @ g
    u = np.linalg.solve(np.eye(n) - P + np.outer(np.ones(n), pi), gb)
    return float(2 * (pi * gb) @ u - (pi * gb) @ gb)


def closed_formula(N, MA, var0, b, theta, normf):
    a = 2 * (1 + b) / (1 - theta)
    D = N ** (MA - 1) * exp(MA * var0 + theta * a)
    Del = 2 * log(D) + 2 * log((3 + theta) / (1 - theta))
    kap = tanh(Del / 4)
    B = b / (1 - theta)
    C0 = 10 * D * Del * exp(Del)
    Ccor = 2 * C0 * D ** 2 * (2 + B * exp(B))
    return D, kap, 2 * Ccor * MA / (1 - kap) * normf


G = np.array([[1.0, 1.0], [1.0, 0.0]])
F = np.ones((2, 2))
p = 0.7
EX = {
    'golden mean': (G, np.zeros((2, 2)), np.array([1.0, 0.0]), (2, 2, mpf(0), mpf(0), mpf(1) / 2, 2)),
    'Bernoulli p=0.7': (F, np.log(np.array([[1 - p, 1 - p], [p, p]])), np.array([0.0, 1.0]), (2, 1, log(mpf(7) / 3), mpf(0), mpf(1) / 2, 2)),
    'Ising beta=1': (F, np.array([[1.0, -1.0], [-1.0, 1.0]]), np.array([-1.0, 1.0]), (2, 1, mpf(2), mpf(0), mpf(1) / 2, 3)),
}
TAB = {}
print('--- 1. Table 4')
for k, (A, phi, g, par) in EX.items():
    Pr, P, pi = markov(A, phi)
    osc = poisson_osc(P, pi, g)
    s2 = asym_var(P, pi, g)
    D, kap, cf = closed_formula(*par)
    TAB[k] = (cf, osc, 2 * math.sqrt(s2))
    print(f'   {k:18s} D = {mp.nstr(D, 5)}  kappa = {mp.nstr(kap, 8)}  closed formula {mp.nstr(cf, 4)}  var_0(u) {osc:.5f}  2 sigma {2 * math.sqrt(s2):.5f}')
ph = (1 + sqrt(5)) / 2
ok('golden mean: var_0(u) = 1/(1+phi^-2)', abs(TAB['golden mean'][1] - float(1 / (1 + ph ** -2))) < 1e-12)
ok('Bernoulli: var_0(u) = 1, 2 sigma = 2 sqrt(0.21)', abs(TAB['Bernoulli p=0.7'][1] - 1) < 1e-12 and abs(TAB['Bernoulli p=0.7'][2] - 2 * math.sqrt(0.21)) < 1e-12)
ok('Ising: var_0(u) = 2/(1-tanh 1), sigma^2 = e^2', abs(TAB['Ising beta=1'][1] - 2 / (1 - math.tanh(1))) < 1e-10 and abs(TAB['Ising beta=1'][2] - 2 * math.e) < 1e-9)
ok('var_0(u) >= 2 sigma in the three examples', all(v[1] >= v[2] - 1e-12 for v in TAB.values()))

print('--- 2. the worst case')
rng = np.random.default_rng(1)


def worst(A, phi, g, eps):
    """inf over t of (P(phi + tG) - P(phi) + 2 eps)/t by bisection for d(nu_t) = 2 eps."""
    P0 = pressure(A, phi)
    gg = np.outer(g, np.ones(2))

    def d(t):
        Pt, P, pi = markov(A, phi + t * gg)
        return t * float(pi @ g) - (Pt - P0)
    lo, hi = 0.0, 1.0
    while d(hi) < 2 * eps and hi < 200:
        hi *= 2
    if hi >= 200:
        return None
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if d(mid) < 2 * eps else (lo, mid)
    t = (lo + hi) / 2
    return (pressure(A, phi + t * gg) - P0 + 2 * eps) / t


viol, best_ratio = 0, 0
for k, (A, phi, g, par) in EX.items():
    P0, Pm, pim = markov(A, phi)
    gbar = float(pim @ g)
    sig = TAB[k][2] / 2
    for eps in (1e-1, 1e-2, 1e-3):
        S = worst(A, phi, g, eps)
        if S is None:
            continue
        m = 0
        for _ in range(4000):
            P = A * rng.dirichlet((0.7, 0.7), 2)
            P = P / P.sum(1, keepdims=True)
            w = rng.random()
            P = (1 - w ** 3) * Pm + w ** 3 * P
            lam, l, r = perron(P)
            pi = l * r / (l @ r)
            nu = pi[:, None] * P
            d = P0 - entropy(P, pi) - float((nu * phi).sum())
            if d <= 2 * eps:
                m = max(m, float(pi @ g))
        viol += m > S + 1e-9
        best_ratio = max(best_ratio, (m - gbar) / (S - gbar))
        ok(f'{k}, eps = {eps}: S - mean <= var_0(u) eps^(1/2)', S - gbar <= TAB[k][1] * math.sqrt(eps) + 1e-12, f'S - mean = {S - gbar:.6f}, 2 sigma eps^(1/2) = {2 * sig * math.sqrt(eps):.6f}, best random {m - gbar:.6f}')
    e1, e2 = 1e-6, 1e-8
    r1 = (worst(A, phi, g, e1) - gbar) / math.sqrt(e1)
    r2 = (worst(A, phi, g, e2) - gbar) / math.sqrt(e2)
    ok(f'{k}: (S(eps) - mean)/eps^(1/2) -> 2 sigma', abs(r2 - 2 * sig) < 0.02 * sig and abs(r2 - 2 * sig) < abs(r1 - 2 * sig) + 1e-4, f'{r1:.5f}, {r2:.5f} -> {2 * sig:.5f}')
ok('no random Markov measure exceeds the formula', viol == 0, f'largest fraction reached {best_ratio:.4f}')

print('--- 3. the Cantor set')


def cantor_dist(y, n=40):
    """distance from y in [0,1] (float) to the middle-third Cantor set"""
    lo, w = 0.0, 1.0
    if y < 0:
        return -y
    if y > 1:
        return y - 1
    for _ in range(n):
        w /= 3
        if y <= lo + w:
            pass
        elif y >= lo + 2 * w:
            lo += 2 * w
        else:
            return min(y - lo - w, lo + 2 * w - y)
    return 0.0


for alpha in (0.3, 0.6, 1.0):
    for n in (1, 2, 3, 4, 5):
        t = 3.0 ** -n / 2
        J = 11
        pts = np.zeros(1)
        for j in range(1, J + 1):
            pts = np.concatenate([pts, pts + 2 * 3.0 ** -j])
        val = np.mean([cantor_dist(y + t) ** alpha for y in pts])
        if n in (1, 3, 5):
            ok(f'alpha = {alpha}, t = 3^-{n}/2: mean of dist^alpha >= (t/9)^alpha/4', val >= 0.25 * (t / 9) ** alpha, f'{val:.4e} >= {0.25 * (t / 9) ** alpha:.4e}')

print('--- 4. the derivative of the pressure along a family')
C = np.array([[2, 1], [1, 1]])
phi_ = (1 + math.sqrt(5)) / 2
eu = np.array([phi_, 1.0]) / math.hypot(phi_, 1)
es = np.array([-1.0, phi_]) / math.hypot(phi_, 1)
Yf = lambda x: np.stack([0.30 * np.cos(2 * np.pi * x[..., 0]) + 0.10 * np.sin(2 * np.pi * x[..., 1]), 0.20 * np.sin(2 * np.pi * (x[..., 0] + x[..., 1])) + 0.05], -1)
DYf = lambda x: np.stack([np.stack([-0.30 * 2 * np.pi * np.sin(2 * np.pi * x[..., 0]), 0.10 * 2 * np.pi * np.cos(2 * np.pi * x[..., 1])], -1),
                          np.stack([0.20 * 2 * np.pi * np.cos(2 * np.pi * (x[..., 0] + x[..., 1]))] * 2, -1)], -2)
Ph = lambda x: 0.8 * np.cos(2 * np.pi * x[..., 0]) + 0.5 * np.sin(2 * np.pi * (x[..., 0] - x[..., 1]))
dPh = lambda x: np.stack([-0.8 * 2 * np.pi * np.sin(2 * np.pi * x[..., 0]) + 0.5 * 2 * np.pi * np.cos(2 * np.pi * (x[..., 0] - x[..., 1])),
                          -0.5 * 2 * np.pi * np.cos(2 * np.pi * (x[..., 0] - x[..., 1]))], -1)


def periodic(n):
    """all points of period n of f_C, as fractions with denominator d = |det(C^n - 1)|"""
    M = np.linalg.matrix_power(C, n) - np.eye(2, dtype=int)
    d = abs(round(np.linalg.det(M)))
    adj = np.array([[M[1, 1], -M[0, 1]], [-M[1, 0], M[0, 0]]]) * (1 if np.linalg.det(M) > 0 else -1)
    S = {tuple((adj @ np.array([i, j])) % d) for i in range(d) for j in range(1)} | {tuple((adj @ np.array([i, j])) % d) for i in range(min(d, 60)) for j in range(min(d, 60))}
    # close under addition until d points are found
    gens = [tuple((adj @ np.array(v)) % d) for v in ((1, 0), (0, 1))]
    pts = {(0, 0)}
    front = [(0, 0)]
    while front:
        nf = []
        for q in front:
            for g_ in gens:
                r = ((q[0] + g_[0]) % d, (q[1] + g_[1]) % d)
                if r not in pts:
                    pts.add(r)
                    nf.append(r)
        front = nf
    assert len(pts) == d
    return np.array(sorted(pts), dtype=float) / d


def orbit(x, n):
    o = [x]
    for _ in range(n - 1):
        o.append((o[-1] @ C.T) % 1.0)
    return np.stack(o, 1)          # points, time, 2


def X_field(x, K=40):
    """X = sum Df^n Y^s(f^-n) - sum Df^-n Y^u(f^n) at the points x (exact orbits of the linear map)"""
    s = np.zeros(x.shape[:-1])
    u = np.zeros(x.shape[:-1])
    Ci = np.array([[1, -1], [-1, 2]])
    y = x.copy()
    lam = phi_ ** -2
    for n in range(K):
        s += lam ** n * (Yf(y) @ es)
        y = (y @ Ci.T) % 1.0
    y = x.copy()
    for n in range(1, K):
        y = (y @ C.T) % 1.0
        u -= lam ** n * (Yf(y) @ eu)
    return s[..., None] * es + u[..., None] * eu


def logZ(t, orb):
    """(1/n) log Z_n(f_t, Phi) with f_t(x) = f_C(x) + t Y(f_C(x)); the periodic orbits are continued by Newton's method"""
    n = orb.shape[1]
    lift = orb.copy()
    # displacement w_k with x_k + w_k an orbit of f_t:  w_{k+1} = C w_k + t Y(C(x_k + w_k))
    w = np.zeros_like(orb)
    Id = np.eye(2)
    for _ in range(30):
        z = (lift + w) @ C.T
        res = w @ C.T + t * Yf(z) - np.roll(w, -1, 1)       # should vanish
        if np.abs(res).max() < 1e-14:
            break
        # solve the linearized cyclic system for each orbit
        J = (Id + t * DYf(z)) @ C                            # points, time, 2, 2
        N = orb.shape[0]
        big = np.zeros((N, 2 * n, 2 * n))
        for k in range(n):
            big[:, 2 * k:2 * k + 2, 2 * k:2 * k + 2] = J[:, k]
            m = (k + 1) % n
            big[:, 2 * k:2 * k + 2, 2 * m:2 * m + 2] -= Id
        dw = np.linalg.solve(big, -res.reshape(N, 2 * n, 1))
        w = w + dw.reshape(N, n, 2)
    S = Ph(lift + w).sum(1)
    m = S.max()
    return (m + math.log(np.exp(S - m).sum())) / n, S


for n in (4, 6, 8):
    pts = periodic(n)
    orb = orbit(pts, n)
    h = 1e-4
    a, _ = logZ(h, orb)
    b, _ = logZ(-h, orb)
    num = (a - b) / (2 * h)
    z0, S = logZ(0.0, orb)
    w = np.exp(S - S.max())
    w /= w.sum()
    Xv = X_field(orb)
    form = float((w[:, None] * (dPh(orb) * Xv).sum(-1)).sum() / n)
    ok(f'n = {n} ({len(pts)} points): derivative of (1/n) log Z_n(f_t, Phi) = integral of dPhi(X)', abs(num - form) < 1e-6 * max(1, abs(form)), f'{num:.8f} and {form:.8f}')
x = np.random.default_rng(3).random((200, 2))
ok('X(f x) = Df X(x) + Y(f x)', np.abs(X_field((x @ C.T) % 1.0) - (X_field(x) @ C.T + Yf((x @ C.T) % 1.0))).max() < 1e-9)

print('--- 5. the exponent of the conjugacy')
a, b = ph, ph ** 2
e1 = ph / sqrt(ph ** 2 + 1)        # first component of the unit eigenvector (phi, 1)
g_ = log(a) / log(b)
worst_q = mpf(10)
for n in range(1, 41):
    tn = b ** -n / (2 * e1)
    u = sum(a ** (-(k + 1)) * (1 - mp.cos(2 * mp.pi * b ** k * tn * e1)) for k in range(0, 160))
    worst_q = min(worst_q, u / ((2 / a) * (2 * e1 * tn) ** g_))
ok('u(t_n) >= (2/a)(2|e_1|t_n)^(log a/log b) for n = 1..40', worst_q >= 1, f'smallest quotient {mp.nstr(worst_q, 6)}, exponent {mp.nstr(g_, 6)}')

print('--- 6. the pressure gap')


def gap_check(A, phi, w):
    """P(phi) - P(phi on the subshift without w) against the lower bound with the exact mixing coefficient"""
    P0, P, pi = markov(A, phi)
    L = len(w)
    mu = pi[w[0]] * np.prod([P[w[i], w[i + 1]] for i in range(L - 1)])
    if mu == 0:
        return None
    # exact coefficient: |P^{g+1}(i,j)/pi_j - 1| <= 1/2
    g = 0
    Q = P.copy()
    while np.abs(Q / pi[None, :] - 1).max() > 0.5:
        Q = Q @ P
        g += 1
    # subshift without w: automaton on words of length L-1
    if L == 1:
        keep = [i for i in range(2) if i != w[0]]
        M = (A * np.exp(phi))[np.ix_(keep, keep)]
    else:
        st = [u for u in itertools.product(range(2), repeat=L - 1) if all(A[u[i], u[i + 1]] for i in range(L - 2))]
        M = np.zeros((len(st), len(st)))
        for i, u in enumerate(st):
            for c in range(2):
                if A[u[-1], c] and u + (c,) != tuple(w):
                    v = (u + (c,))[1:]
                    M[i, st.index(v)] += math.exp(phi[u[-1], c])
    rad = max(abs(np.linalg.eigvals(M)))
    if rad <= 1e-12:
        return math.inf, 0.0, g, mu
    return P0 - math.log(rad), math.log(1 / (1 - mu / 2)) / (L + g), g, mu


cnt, minq = 0, math.inf
for A, phis in ((G, [np.zeros((2, 2)), np.array([[0.3, -0.5], [0.8, 0.0]])]), (F, [np.array([[0.2, -0.4], [0.7, 0.1]]), np.array([[1.0, -1.0], [-1.0, 1.0]])])):
    for phi in phis:
        for L in range(1, 7):
            for w in itertools.product(range(2), repeat=L):
                if not all(A[w[i], w[i + 1]] for i in range(L - 1)):
                    continue
                r = gap_check(A, phi, w)
                if r is None:
                    continue
                cnt += 1
                if r[0] < math.inf:
                    minq = min(minq, r[0] / r[1])
                if r[0] < r[1] - 1e-12:
                    FAIL.append('gap')
ok(f'pressure gap >= lower bound for {cnt} words', 'gap' not in FAIL, f'smallest quotient gap/bound = {minq:.3f}')

print('--- 7. Gibbs constants from specification (golden mean shift, words in place of Bowen balls)')
# In the symbolic model the orbit of b follows that of a during n steps if the words of length n agree;
# V = sup |S_n phi(a) - S_n phi(b)| = var_1(phi), gap = M_A, Q = |phi| + |P|: c2' = exp(4 V + 2 (M_A - 1) Q).
for phi in (np.zeros((2, 2)), np.array([[0.3, -0.5], [0.8, 0.0]])):
    P0, P, pi = markov(G, phi)
    V_ = max(phi[0].max() - phi[0].min(), 0)
    Q_ = np.abs(phi * G).max() + abs(P0)
    c2 = math.exp(4 * V_ + 2 * Q_)
    c1 = math.exp(-4 * V_ - 3 * Q_)
    lo, hi = math.inf, 0
    for n in range(1, 13):
        for w in itertools.product(range(2), repeat=n):
            if not all(G[w[i], w[i + 1]] for i in range(n - 1)):
                continue
            m = pi[w[0]] * np.prod([P[w[i], w[i + 1]] for i in range(n - 1)])
            s = sum(phi[w[i], w[i + 1]] for i in range(n - 1))
            for c in range(2):
                if G[w[-1], c]:
                    q = m / math.exp(s + phi[w[-1], c] - n * P0)
                    lo, hi = min(lo, q), max(hi, q)
    ok('the Gibbs quotients lie between the two constants', c1 <= lo and hi <= c2, f'[{lo:.4f}, {hi:.4f}] in [{c1:.4f}, {c2:.4f}]')

print('--- 8. Table 3')
ok('32 phi^2 = 83.8 (rounded up)', mpf('83.7') < 32 * ph ** 2 < mpf('83.8'), mp.nstr(32 * ph ** 2, 7))
ok('pi phi^2 in [8.22, 8.23], 4 phi^2 in [10.47, 10.48]', mpf('8.22') < mp.pi * ph ** 2 < mpf('8.23') and mpf('10.47') < 4 * ph ** 2 < mpf('10.48'), (mp.nstr(mp.pi * ph ** 2, 7), mp.nstr(4 * ph ** 2, 7)))
ok('1/(1 - phi^-2) = phi', abs(1 / (1 - ph ** -2) - ph) < mpf(10) ** -35)
Ci = np.linalg.inv(np.eye(2) - C)
ok('|(I - C)^-1 e_s| = phi', abs(np.linalg.norm(Ci @ es) - float(ph)) < 1e-12)
th = 1 / ph
aa = 2 / (1 - th)
D = 3 * exp(th * aa)
Del = 2 * log(D) + 2 * log((3 + th) / (1 - th))
kap = tanh(Del / 4)
ok('kappa^(1/2) > 0.998 for theta^(1/2) = 1/phi, N = 3, M_A = 2', kap ** mpf('0.5') > mpf('0.998'), mp.nstr(kap ** mpf('0.5'), 8))
c_ = log(1 / kap) / (4 * log(3))
rho0 = max(kap ** mpf('0.25'), th ** c_)
ok('log(1/rho_0) < 3.1e-4', log(1 / rho0) < mpf('3.1e-4'), mp.nstr(log(1 / rho0), 6))
print('--- 9. Proposition 8.13: maps near the automorphism f_C')
PH = (1 + math.sqrt(5)) / 2
SA = math.sqrt(PH / math.sqrt(5))          # side a of the square Q_0
SB = SA / PH                               # side b of the square Q_1
DIAM = 1 / math.sqrt(2)                    # diameter of the flat torus
ok('a^2 + b^2 = 1', abs(SA ** 2 + SB ** 2 - 1) < 1e-14)


def mi(i):
    return min(DIAM, SA * PH ** (-i))


def gamma_bound(k):
    """bound for gamma_k in Step 3 of the proof, for |G|_1 = 1"""
    if k <= -1:
        return mi(-k - 1)
    return PH ** (-2 * k) * DIAM + sum(PH ** (-2 * t + 1) * mi(k - t) for t in range(1, k + 1))


G0 = sum(gamma_bound(k) for k in range(-200, 201, 2))
G1 = sum(gamma_bound(k) for k in range(-199, 200, 2))
c0 = math.sqrt((G0 ** 2 + G1 ** 2) / 2)
print('  Gamma_0 = %.6f, Gamma_1 = %.6f, sum %.6f (closed form %.6f), c_0 = %.6f' % (
    G0, G1, G0 + G1, (PH + 2) / math.sqrt(2) + 2 * SA * PH, c0))
ok('sum of the bounds', abs(G0 + G1 - ((PH + 2) / math.sqrt(2) + 2 * SA * PH)) < 1e-12)
ok('c_0 <= 2.7', c0 <= 2.7)

# the coding of f_B in the coordinates (u, s) of the squares Q_0 = [0,a]^2 and Q_1 = [a,a+b] x [0,b]
EU = np.array([PH, 1.0]) / math.sqrt(PH ** 2 + 1)
B2 = np.array([[1.0, 1.0], [1.0, 0.0]])
SHIFT = {(0, 0): SA, (0, 1): SB, (1, 0): SA - SB}      # s' = SHIFT - s / phi


def u_from_future(sym):
    """u-coordinate of the point with the future sym[0], sym[1], ... (arrays)"""
    u = np.where(sym[-1] == 0, SA / 2, SA + SB / 2)
    for x, y in zip(sym[-2::-1], sym[:0:-1]):
        u = (u + np.where(x == 1, SA + SB, np.where(y == 0, SB, -SA))) / PH
    return u


def s_from_past(sym):
    """s-coordinate of the point with the past ..., sym[-2], sym[-1]"""
    s = np.where(sym[0] == 0, SA / 2, SB / 2)
    for x, y in zip(sym[:-1], sym[1:]):
        c = np.where(x == 1, SA - SB, np.where(y == 0, SA, SB))
        s = c - s / PH
    return s


# orientation of e_s: the lattice translation must be integral
rng = np.random.default_rng(5)
good = []
for sg in (1, -1):
    ES = sg * np.array([-1.0, PH]) / math.sqrt(PH ** 2 + 1)
    err = 0
    for i, j in ((0, 0), (0, 1), (1, 0)):
        for _ in range(50):
            if i == 0:
                u = rng.uniform(SB / PH, SA) if j == 0 else rng.uniform(0, SB / PH)
                s = rng.uniform(0, SA)
                u2 = PH * u - SB if j == 0 else PH * u + SA
            else:
                u = rng.uniform(SA, SA + SB)
                s = rng.uniform(0, SB)
                u2 = PH * u - SA - SB
            s2 = SHIFT[(i, j)] - s / PH
            z = B2 @ (u * EU + s * ES) - (u2 * EU + s2 * ES)
            err = max(err, np.abs(z - np.round(z)).max())
    good.append((err, sg))
good.sort()
ok('the coding in the coordinates (u, s) commutes with f_B', good[0][0] < 1e-12, 'orientation %d' % good[0][1])
ES = good[0][1] * np.array([-1.0, PH]) / math.sqrt(PH ** 2 + 1)

# all admissible words x_{-N}, ..., x_N
NW = 10
words = [[0], [1]]
for _ in range(2 * NW):
    words = [w + [c] for w in words for c in (0, 1) if not (w[-1] == 1 and c == 1)]
W_ = np.array(words).T
pts = u_from_future(W_[NW:])[:, None] * EU + s_from_past(W_[:NW + 1])[:, None] * ES
pts = pts - np.floor(pts)


def torus_dist(z, w):
    d_ = np.abs(z - w)
    d_ = np.minimum(d_, 1 - d_)
    return np.hypot(d_[:, 0], d_[:, 1])


tests = [np.cos(2 * np.pi * (pts @ np.array(n))) / (2 * np.pi * math.hypot(*n)) for n in ((1, 0), (0, 1), (1, 1), (1, -1), (2, 1))]
tests += [np.sin(2 * np.pi * pts[:, 0]) / (2 * np.pi), torus_dist(pts, np.array([0.0, 0.0])), torus_dist(pts, np.array([0.5, 0.5])), torus_dist(pts, np.array([0.3, 0.1]))]


def word_weights(p):
    """weights of the words for the backward chain with P(x_k = 0 | x_{k+1} = 0) = p[k mod 2]; defect of f_C"""
    q = [np.array([[p[r], 1.0], [1 - p[r], 0.0]]) for r in (0, 1)]    # q[r][a, b] = P(x_k = a | x_{k+1} = b), k = r mod 2
    M_ = q[0] @ q[1]                                                  # x_{k+2} -> x_k for even k
    v = np.array([1.0, 1 - M_[0, 0]]) if M_[0, 1] == 0 else np.array([M_[0, 1], 1 - M_[0, 0]])
    pe = v / v.sum()                                                  # law of the symbol at even places
    po = q[1] @ pe                                                    # law at odd places
    law = [pe, po]
    w = law[NW % 2][W_[2 * NW]]
    for i in range(2 * NW - 1, -1, -1):
        w = w * q[(i - NW) % 2][W_[i], W_[i + 1]]
    H = lambda t: -(t * math.log(t) + (1 - t) * math.log(1 - t))
    h = law[1][0] * H(p[0]) + law[0][0] * H(p[1])
    return w, 2 * math.log(PH) - h


wL, dL = word_weights((1 / PH, 1 / PH))
ok('the Parry measure has the entropy 2 log phi and the weights sum to 1', abs(dL) < 1e-12 and abs(wL.sum() - 1) < 1e-12)
ok('mean of the characters for the Lebesgue measure', max(abs(wL @ t) for t in tests[:6]) < 2e-3, '%.1e' % max(abs(wL @ t) for t in tests[:6]))
worstq = 0
tol = 2 * SA * PH ** (-NW)                  # error of the points
for _ in range(400):
    p = rng.uniform(0.02, 0.98, 2) if rng.random() < 0.7 else np.repeat(rng.uniform(0.02, 0.98), 2)
    w, dd = word_weights(p)
    for t in tests:
        worstq = max(worstq, (abs(w @ t - wL @ t) - tol) / math.sqrt(dd))
print('  largest quotient |int G dnu - int G dvol| / (|G|_1 (2 log phi - h)^(1/2)) found: %.4f, bound %.4f' % (worstq, c0))
ok('Proposition 8.13(a) for 400 Markov measures and 9 functions', worstq <= c0)

emax = 1 / (480 * math.sqrt(2) * PH ** 2)
tau = math.sqrt(2) * emax / (math.sqrt(5) - math.sqrt(2) * emax)
dbound = 2 * math.log(PH) - math.log(PH ** 2 / math.sqrt(1 + tau ** 2) - emax)
ok('slope of the unstable direction <= 0.64 eps', tau <= 0.64 * emax, tau / emax)
ok('2 log phi - h <= 0.383 eps', dbound <= 0.383 * emax, dbound / emax)
ok('6 eps + 2.7 (0.383 eps)^(1/2) <= 2 eps^(1/2)', 6 * emax + 2.7 * math.sqrt(0.383 * emax) <= 2 * math.sqrt(emax),
   (6 * emax + 2.7 * math.sqrt(0.383 * emax)) / math.sqrt(emax))

# a perturbation: averages of |G|_1 = 1 functions along orbits of g(x) = Cx + delta (sin 2 pi x_1, sin 2 pi x_2) / (2 pi)
CM = np.array([[2.0, 1.0], [1.0, 1.0]])
for delta in (emax, 0.05):
    x = rng.random((400000, 2))
    acc = np.zeros(3)
    cnt = 0
    for it in range(90):
        x = x @ CM.T + delta * np.sin(2 * np.pi * x) / (2 * np.pi)
        x -= np.floor(x)
        if it >= 30:
            acc += [np.mean(np.cos(2 * np.pi * x[:, 0])) / (2 * np.pi), np.mean(np.cos(2 * np.pi * x[:, 1])) / (2 * np.pi),
                    np.mean(np.cos(2 * np.pi * (x[:, 0] - x[:, 1]))) / (2 * np.pi * math.sqrt(2))]
            cnt += 1
    m = np.abs(acc / cnt).max()
    print('  delta = %.2e: largest mean %.1e (statistical error about 3e-5), 2 delta^(1/2) = %.4f' % (delta, m, 2 * math.sqrt(delta)))
    ok('means below the bound', m <= 2 * math.sqrt(delta))
print('FAILURES:', FAIL if FAIL else 'none')
