"""Part IV: the picture files of Figures 1, 4, 8, 12 and 13.

python p4_figures.py [names]    writes them to ../Part4/figures  (numpy, Pillow, cairocffi, and gcc for Figures 1 and 8)"""
import itertools
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figtools as ft  # noqa: E402
from figtools import cmap, grey  # noqa: E402

F = ft.Part(4)
gm = (1 + math.sqrt(5)) / 2
ca, cb = gm / math.sqrt(gm ** 2 + 1), 1 / math.sqrt(gm ** 2 + 1)
EU, ES = np.array([ca, cb]), np.array([cb, -ca])
TWO = 2 * math.pi


def self_similar(c, w, lo, hi, depth=40):
    """mass of [lo,hi] for the measure with the weights w on the attractor of t -> c t and t -> c t + 1 - c"""
    if hi <= 0 or lo >= 1 or depth == 0:
        return 0. if hi <= 0 or lo >= 1 else .5
    if lo <= 0 and hi >= 1:
        return 1.
    return w[0] * self_similar(c, w, lo / c, hi / c, depth - 1) + w[1] * self_similar(c, w, (lo - 1 + c) / c, (hi - 1 + c) / c, depth - 1)


def gibbs_equiv():
    """Figure 1: the measures of the rectangles of the affine horseshoe, the quotients of the Gibbs property at 70 random points, and
    the solenoid with the images of the solid torus under the first and the fourth iterate"""
    p = (.7, .3)                                                     # phi = log 0.7 on V_1 and log 0.3 on V_2, P(phi) = 0
    w, h = 3.0, 2.45
    # the measures of the rectangles of the second level of the affine horseshoe
    v = ft.Vector(F.out, 'horseshoe_measure.pdf', h, h, -.03, 1.03, -.03, 1.03)
    n = 2
    tot = 0
    for a in itertools.product((0, 1), repeat=n):
        for b in itertools.product((0, 1), repeat=n):
            x = sum((2 / 3) * s * 3. ** -k for k, s in enumerate(a))
            y = sum(.75 * s * 4. ** -k for k, s in enumerate(b))
            m = math.prod(p[s] for s in a + b)
            tot += m
            q = (math.log(m) - 2 * n * math.log(.3)) / (2 * n * math.log(.7 / .3))
            v.rect(x, y, x + 3. ** -n, y + 4. ** -n, cmap('density', .16 + .84 * q), grey(100), .5)
    v.close()
    ft.check('figure 1: total mass 1', abs(tot - 1) < 1e-12)
    # mu(B_n(x,eps))/exp(S_n phi(x)) for random points x of the horseshoe, eps = 1/10, |.| = maximum norm
    rng = np.random.default_rng(3)
    eps, R = .1, []
    for _ in range(70):
        fu = rng.choice(2, 60, p=p)
        pa = rng.choice(2, 40, p=p)
        y0 = sum(.75 * s * 4. ** -k for k, s in enumerate(pa))
        my = self_similar(1 / 4, p, y0 - eps, y0 + eps)
        for nn in range(1, 9):
            x = sum((2 / 3) * s * 3. ** -k for k, s in enumerate(fu[nn - 1:nn + 30]))
            R.append((nn + rng.uniform(-.28, .28), self_similar(1 / 3, p, x - eps, x + eps) * my / p[fu[nn - 1]]))
    R = np.array(R)
    v = ft.Vector(F.out, 'bowen_quotients.pdf', w, h, .5, 8.5, -2, 1)
    for a, q in R:
        v.dot(a, math.log10(q), .85, grey(100))
    v.close()
    ft.check('figure 1: all quotients lie between 0.0177 and 0.3430', .0177 < R[:, 1].min() and R[:, 1].max() < .3431, f'{R[:, 1].min():.4f}, {R[:, 1].max():.4f}')
    # the solenoid
    s = ft.Scene(az=-90, el=36, u=.485, w=w + .3, h=h + .1, c=(0, 0, 0), o=((w + .3) / 2, (h + .1) / 2), dpi=600, ss=3, light=(-.45, .55, .75), ao=0)
    m0 = s.material(amb=.8, dif=.25, spec=.05, shadow=False, cast=False, ao=False)
    m1 = s.material(amb=.62, dif=.45, spec=.10, shadow=False, cast=False, ao=False)
    m2 = s.material(amb=.55, dif=.55, spec=.15, shadow=False, ao=False)
    Rb = 2.25

    def image(k, num_):
        """centre line of f^k(S^1 x {0}) in R^3"""
        th = np.linspace(0, 1, num_)
        z = np.zeros(num_, complex)
        for _ in range(k):
            z = z / 4 + np.exp(1j * TWO * th) / 2
            th = 2 * th
        rr = Rb + z.real
        return np.stack([rr * np.cos(TWO * th), rr * np.sin(TWO * th), z.imag], 1)
    U, V = np.meshgrid(np.linspace(0, 1, 181), np.linspace(0, 1, 61), indexing='ij')
    s.grid((Rb + np.cos(TWO * V)) * np.cos(TWO * U), (Rb + np.cos(TWO * V)) * np.sin(TWO * U), np.sin(TWO * V), grey(50), m0, .20)
    s.tube(image(1, 700), .25 * s.u, grey(66), m1, k=20)
    T1 = s.T.pop()
    s.id.pop()
    T1[..., 9] = .36
    s.T.append(T1)
    s.id.append(np.full(len(T1), m1, np.int32))
    s.tube(image(4, 6000), .017, grey(100), m2, k=8)
    s.save(F.out, 'solenoid.png')


def perturbed_partition():
    """Figure 4: pieces of the stable and of the unstable manifold of the fixed point for f_C, and their images under the conjugacy"""
    k = 5.85
    T = np.linspace(-18, 18, 5401)[:, None]
    for name, g in (('leaves_linear.pdf', lambda X: X), ('leaves_perturbed.pdf', ft.conjugacy)):
        v = ft.Vector(F.out, name, k, k)
        for e in (EU, ES):
            Q = g(T * e)
            cell = np.floor(Q)
            cut = np.flatnonzero((np.diff(cell, axis=0) != 0).any(1)) + 1
            for a in np.split(np.arange(len(Q)), cut):
                if len(a) > 1:
                    q = Q[a[0]:a[-1] + 1] - cell[a[0]]
                    st = 4 if name != 'leaves_linear.pdf' else len(q) - 1
                    v.poly([tuple(t) for t in q[::st]] + [tuple(q[-1])], None, grey(56), .5, 1, close=False)
        v.close()


def normalized_balls():
    """Figure 8: the sets K_n for n = 6, ..., 1 in the coordinates U = phi^(2(n-1)) u and s; black lines: the boundaries of K_1, K_2 and K_3"""
    w, X = 4.6, 1.14
    g = gm ** 4
    s = ft.Sheet(F.out, 'normalized_balls.png', w, w, -X, X, -X, X, dpi=480)

    def outline(n, m=1440):
        """boundary of {(U,s) : phi^(4(k-n+1)) U^2 + phi^(-4k) s^2 <= 1 for 0 <= k < n}, U = phi^(2(n-1)) u"""
        t = np.linspace(0, 2 * np.pi, m + 1)
        c, d = np.cos(t), np.sin(t)
        r = 1 / np.sqrt(np.max([g ** (k - n + 1) * c ** 2 + g ** (-k) * d ** 2 for k in range(n)], 0))
        return np.stack([r * c, r * d], 1)
    area = lambda P: .5 * abs(np.sum(P[:-1, 0] * P[1:, 1] - P[1:, 0] * P[:-1, 1]))
    ar = [area(outline(n, 200000)) for n in range(1, 11)]
    ft.check('figure 8: the areas are pi for n = 1, and they increase between the bounds 4/(1 + phi^(-4(n-1))) and 4', abs(ar[0] - math.pi) < 1e-6 and ar == sorted(ar)
             and all(4 / (1 + g ** (1 - n)) - 1e-9 <= a <= 4 + 1e-9 for n, a in enumerate(ar, 1)), ' '.join('%.4f' % a for a in ar))
    for n in range(6, 0, -1):
        P = outline(n)[:-1]
        s.fill(P, grey(11 * n - 4))
    for n in range(1, 4):
        s.threads([outline(n)], grey(100), .9, 1.)
    s.save()


def cantor_shift():
    """Figure 12: the levels 0 to 6 of the Cantor set C, and the distances from C of the points of C + t for t = 1/18"""
    w = 9.4
    v = ft.Vector(F.out, 'cantor_shift.pdf', w, 2.45, 0, 1.06, 0, 2.45)
    I = [(0., 1.)]
    for n in range(7):
        y1, y0 = 2.45 - .19 * n, 2.45 - .19 * n - .125
        for a, b in I:
            v.rect(a, y0, b, y1, grey(74))
        I = [q for a, b in I for q in ((a, a + (b - a) / 3), (b - (b - a) / 3, b))]

    def dist(x):
        out = np.where(x < 0, -x, np.where(x > 1, x - 1, 0.))
        r, sc, act = x.copy(), 1., (x >= 0) & (x <= 1)
        for _ in range(28):
            g = act & (r > 1 / 3) & (r < 2 / 3)
            out = np.where(g, sc * np.minimum(r - 1 / 3, 2 / 3 - r), out)
            act &= ~g
            r = np.where(r <= 1 / 3, 3 * r, 3 * r - 2)
            sc /= 3
        return out
    t = 1 / 18
    J = [(0., 1.)]
    for n in range(9):
        J = [q for a, b in J for q in ((a, a + (b - a) / 3), (b - (b - a) / 3, b))]
    mid = np.array([(a + b) / 2 + t for a, b in J])
    d = dist(mid)
    for (a, b), e in zip(J, d):
        v.rect(a + t - 2e-4, .05, b + t + 2e-4, .05 + .85 * e / d.max(), grey(100))
    v.rect(0, .03, 1.06, .055, grey(100))
    v.close()
    print(f'     mean of the distances for t = 1/18: {d.mean():.5f}, divided by t: {d.mean() * 18:.4f}')


def conjugacy_exponent():
    """Figure 13: the function psi(x) = - sum_k phi^(-k-1) cos(2 pi (B^k x)_1) on the torus, B = (2 1; 1 1)"""
    n, ss = 700, 2
    g = (np.arange(n * ss) + .5) / (n * ss) - .5
    x, y = np.meshgrid(g, -g)
    Z = np.zeros(x.shape)
    B = np.array([[2, 1], [1, 1]], object)
    M = np.array([[1, 0], [0, 1]], object)
    for k in range(20):
        Z -= gm ** -(k + 1) * np.cos(TWO * ((float(M[0, 0]) * x + float(M[0, 1]) * y) % 1.))
        M = M @ B
    Z = Z.reshape(n, ss, n, ss).mean((1, 3))
    ft.check('figure 13: the values of psi are at least psi(0) = -phi', Z.min() > -gm, f'range of psi: {Z.min():.3f}, {Z.max():.3f}')
    F.out.image('psi_torus.png', cmap('signed', 0.5 + np.clip(Z, -1.7, 1.7) / 3.4))
    F.out.bar('bar_signed_v.png', cmap('signed', np.linspace(0, 1, 256)))


if __name__ == '__main__':
    ft.run({'gibbs_equiv': gibbs_equiv,
            'perturbed_partition': perturbed_partition,
            'normalized_balls': normalized_balls,
            'cantor_shift': cantor_shift,
            'conjugacy_exponent': conjugacy_exponent})
