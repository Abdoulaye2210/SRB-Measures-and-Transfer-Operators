"""SRB measures, volume lemmas and stability of averages: the examples of Sections 5 to 8 of [1].

[1] A. Thiam, Transfer Operators with Spectral Gap, SRB Measures, the Pesin Formula, Volume Lemmas, and Sharp Stability
    Estimates for Axiom A Diffeomorphisms, 2026. Part IV of a series.

Run:  python srb_measures.py
"""

import numpy as np

PHI = (1 + 5**0.5) / 2
LAM = PHI**2                                            # unstable eigenvalue of the matrix C = (2 1; 1 1)
NORM = (PHI**2 + 1) ** 0.5
TWO_PI = 2 * np.pi


# ------------------------------------------------------------- the maps f_d(x1, x2) = (2 x1 + x2 + d sin(2 pi x1) / (2 pi), x1 + x2)
def forward(x, d):
    x1, x2 = x
    return np.array([(2 * x1 + x2 + d / TWO_PI * np.sin(TWO_PI * x1)) % 1.0, (x1 + x2) % 1.0])


def backward(y, d, steps=12):
    """Inverse map: x1 solves x1 + d sin(2 pi x1) / (2 pi) = y1 - y2 (Newton's method, kept inside an enclosing interval)."""
    v = y[0] - y[1]
    k = np.floor(v)
    v = v - k
    lo, hi = np.zeros_like(v), np.ones_like(v)
    x = v.copy()
    for _ in range(steps):
        g = x + d / TWO_PI * np.sin(TWO_PI * x) - v
        lo, hi = np.where(g < 0, x, lo), np.where(g < 0, hi, x)
        new = x - g / (1 + d * np.cos(TWO_PI * x))
        x = np.where((new > lo) & (new < hi), new, (lo + hi) / 2)
    return np.array([x % 1.0, (y[1] - x) % 1.0])


def density(step, d, grid=240, points=40000, steps=2500, seed=1):
    """Density of the distribution of `points` orbits, after 60 steps, on a grid (average 1)."""
    rng = np.random.default_rng(seed)
    x = rng.random((2, points))
    count = np.zeros(grid * grid)
    for k in range(steps + 60):
        x = step(x, d)
        if k >= 60:
            count += np.bincount((x[0] * grid).astype(int) % grid * grid + (x[1] * grid).astype(int) % grid, minlength=grid * grid)
    return count.reshape(grid, grid) * grid**2 / count.sum()


def exponents(d, points=20000, steps=3000, batches=20, seed=2):
    """Lyapunov exponents of the SRB measure of f_d, the mean of cos(2 pi x1), and their standard errors."""
    rng = np.random.default_rng(seed)
    x = rng.random((2, points))
    v = np.array([np.full(points, PHI), np.ones(points)])
    out = np.zeros((batches, 3))
    for k in range(-60, steps):
        c = np.cos(TWO_PI * x[0])
        w = np.array([(2 + d * c) * v[0] + v[1], v[0] + v[1]])
        size = np.hypot(*w)
        if k >= 0:
            out[k * batches // steps] += [np.log(size / np.hypot(*v)).mean(), np.log1p(d * c).mean(), c.mean()]
        v = w / size
        x = forward(x, d)
    out *= batches / steps
    m, e = out.mean(0), out.std(0, ddof=1) / batches**0.5
    return m[0], m[1] - m[0], m[2], e[0], e[1], e[2]


# ------------------------------------------------------------- conjugacy between f_C and g_d(x) = C x + d sin(2 pi x1) / (2 pi) (1, 1)
def conjugacy(x1, x2, d, past=24, future=24, steps=80):
    """h(x) = x + u(x) with h(f_C(x)) = g_d(h(x)); u is found along the orbit of x by iteration."""
    shape = np.shape(x1)
    p = np.array([np.ravel(x1), np.ravel(x2)], float)
    orbit = np.empty((past + future + 1, 2, p.shape[1]))
    orbit[past] = p
    for k in range(past + 1, past + future + 1):
        q = orbit[k - 1]
        orbit[k] = [(2 * q[0] + q[1]) % 1.0, (q[0] + q[1]) % 1.0]
    for k in range(past - 1, -1, -1):
        q = orbit[k + 1]
        orbit[k] = [(q[0] - q[1]) % 1.0, (2 * q[1] - q[0]) % 1.0]
    pu, ps = (PHI + 1) / NORM, (1 - PHI) / NORM         # components of (1, 1) along e_u = (phi, 1) / c and e_s = (1, -phi) / c
    uu, us = np.zeros((2, len(orbit), p.shape[1]))
    for _ in range(steps):
        F = d / TWO_PI * np.sin(TWO_PI * (orbit[:, 0] + (PHI * uu + us) / NORM))
        for k in range(len(orbit) - 2, -1, -1):
            uu[k] = (uu[k + 1] - pu * F[k]) / LAM
        for k in range(1, len(orbit)):
            us[k] = us[k - 1] / LAM + ps * F[k - 1]
    u1, u2 = (PHI * uu[past] + us[past]) / NORM, (uu[past] - PHI * us[past]) / NORM
    return (p[0] + u1).reshape(shape), (p[1] + u2).reshape(shape)


def perturbed(x1, x2, d):
    s = d / TWO_PI * np.sin(TWO_PI * x1)
    return 2 * x1 + x2 + s, x1 + x2 + s


# ------------------------------------------------------------- volume of the Bowen balls of f_C (Proposition 6.3)
def ball(n):
    """vol B_n(x, e) exp(-S_n phi^u) / (phi^2 e^2): area of the disc u^2 + s^2 <= 1 inside an ellipse, times phi^(2 (n - 1))."""
    q = PHI ** (-4.0 * (n - 1))
    s = (1 + q) ** -0.5                                 # where the circle and the ellipse meet
    r = q**0.5
    under_ellipse = (s * np.sqrt(1 - q * s * s) + np.arcsin(r * s) / r) / 2
    under_circle = (np.pi / 2 - np.arcsin(s) - s * np.sqrt(1 - s * s)) / 2
    return 4 * (under_ellipse + under_circle / r)


def periodic_points(n):
    """All x in the torus with C^n x = x."""
    M = np.linalg.matrix_power(np.array([[2, 1], [1, 1]], dtype=object), n) - np.array([[1, 0], [0, 1]], dtype=object)
    N = abs(M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0])
    i, j = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    good = ((int(M[0, 0]) * i + int(M[0, 1]) * j) % N == 0) & ((int(M[1, 0]) * i + int(M[1, 1]) * j) % N == 0)
    return np.stack([i[good], j[good]], 1) / N


# ------------------------------------------------------------- largest change of an average (Main Theorem 8.1)
def line(name, t):
    """P(phi + t G) - P(phi), mean and asymptotic variance of G, largest mean, in the three examples of Part I."""
    t = np.asarray(t, float)
    if name == "golden mean":
        x = (np.exp(t) + np.sqrt(np.exp(2 * t) + 4 * np.exp(t))) / 2
        return np.log(x) - np.log(PHI), PHI / 5**0.5, 1 / (5 * 5**0.5), 1.0
    if name == "Bernoulli":
        return np.log(0.7 * np.exp(t) + 0.3), 0.7, 0.21, 1.0
    e = np.e
    return np.log((e * np.cosh(t) + np.sqrt(e * e * np.sinh(t) ** 2 + 1 / e**2)) / (e + 1 / e)), 0.0, e * e, 1.0


def largest_change(name, eps):
    """S_G(eps) minus the mean: the largest mean of G among the measures with a free energy defect of at most 2 eps."""
    t = np.geomspace(1e-5, 60, 20000)
    p, mean, var, top = line(name, t)
    d = np.gradient(p, t)
    defect = t * d - p
    return np.minimum(np.interp(2 * np.asarray(eps), defect, d), top) - mean


def reached_at(name):
    """The number eps at which the largest possible change is attained."""
    return {"golden mean": np.log(PHI), "Bernoulli": -np.log(0.7), "Ising": np.log(np.e + 1 / np.e) - 1}[name] / 2


# ------------------------------------------------------------- translation of a Cantor set (Example 8.5)
def distance_to_cantor(x, levels=40):
    x = np.array(x, float)
    out, scale, todo = np.zeros_like(x), np.ones_like(x), np.ones(x.shape, bool)
    right = x > 1
    out[right], todo[right] = x[right] - 1, False
    for _ in range(levels):
        gap = todo & (x > 1 / 3) & (x < 2 / 3)
        out[gap] = np.minimum(x[gap] - 1 / 3, 2 / 3 - x[gap]) * scale[gap]
        todo &= ~gap
        x = np.where(x >= 2 / 3, 3 * x - 2, 3 * x)
        scale = scale / 3
    return out


def cantor_points(level):
    """Centres of mass of the 2^level pieces of the Cantor set."""
    y = np.zeros(1)
    for k in range(1, level + 1):
        y = np.concatenate([y, y + 2 * 3.0**-k])
    return np.sort(y)


def cantor_change(t, alpha, level=15):
    y = cantor_points(level)
    return np.array([(distance_to_cantor(y + v) ** alpha).mean() for v in np.atleast_1d(t)])


# ------------------------------------------------------------- the conjugacy of Proposition 8.9
def psi(y1, y2, terms=60):
    """psi(y) = - sum a^-(k+1) cos(2 pi (B^k y)_1) with a = phi and B = (2 1; 1 1), on the torus."""
    y1, y2 = np.asarray(y1, float) % 1.0, np.asarray(y2, float) % 1.0
    out = 0.0
    for k in range(terms):
        out = out - PHI ** -(k + 1.0) * np.cos(TWO_PI * y1)
        y1, y2 = (2 * y1 + y2) % 1.0, (y1 + y2) % 1.0
    return out


def psi_line(t, terms=34):
    """psi on the unstable line R e' through 0 (the terms that are left out are smaller than 3e-7)."""
    t, e1, out = np.asarray(t, float), PHI / NORM, 0.0
    for k in range(terms):
        out = out - PHI ** -(k + 1.0) * np.cos(TWO_PI * ((LAM**k * t * e1) % 1.0))
    return out


def psi_difference(t, terms=90):
    """psi(t e') - psi(0) for small t, as a sum of nonnegative terms."""
    t, e1, out = np.asarray(t, float), PHI / NORM, 0.0
    for k in range(terms):
        x = LAM**k * t * e1
        out = out + PHI ** -(k + 1.0) * 2 * np.sin(np.pi * np.where(x < 1e9, x, 0)) ** 2
    return out


if __name__ == "__main__":
    print("constants of the automorphism f_C (Table 2)")
    for name, v in (("hyperbolicity constant", PHI**-2), ("Lipschitz constant", PHI**2), ("expansiveness constant", 1 / (20 * 2**0.5 * PHI**2)),
                    ("stability threshold", 1 / (480 * 2**0.5 * PHI**2)), ("Hoelder exponent", np.log(2) / (2 * np.log(PHI))), ("entropy", 2 * np.log(PHI)), ("second eigenvalue", PHI**-4)):
        print(f"  {name:25s} {v:.6g}")
    print("volume of Bowen balls, times phi^2:", [round(PHI**2 * ball(n), 4) for n in (1, 2, 3, 6, 10)])
    print("numbers of periodic points:", [len(periodic_points(n)) for n in (1, 2, 3, 4, 5)])
    x = np.random.default_rng(0).random((2, 5))
    h = np.array(conjugacy(*x, 0.6))
    image = np.array(conjugacy((2 * x[0] + x[1]) % 1, (x[0] + x[1]) % 1, 0.6)) - np.array(perturbed(*h, 0.6))
    print("conjugacy equation, largest error:", np.abs(image - np.round(image)).max())
    for name in ("golden mean", "Bernoulli", "Ising"):
        _, mean, var, top = line(name, 0.0)
        print(f"  {name:12s} 2 sigma = {2 * var**0.5:.2f}   largest change {top - mean:.4f}, reached at {reached_at(name):.3f}")
    r = psi_difference(np.geomspace(1e-6, 1e-2, 20001)) / np.geomspace(1e-6, 1e-2, 20001) ** 0.5
    print(f"(psi(t e') - psi(0)) / t^(1/2) is between {r.min():.2f} and {r.max():.2f} for 1e-6 <= t <= 1e-2")
    print("exponents for d = 0.9:", [round(float(v), 5) for v in exponents(0.9, steps=400)])
