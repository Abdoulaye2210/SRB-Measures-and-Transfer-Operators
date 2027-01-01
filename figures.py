"""Draws the figures of the folder figures/ from the tables of data/. Run:  python figures.py"""

import pathlib

import numpy as np
import pandas as pd

import srb_measures as M
from plotstyle import *

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "figures"
PHI = M.PHI
SKYMAP = LinearSegmentedColormap.from_list("sky", ["#FFFFFF", "#DDF0FA", "#A9D9F5", "#67BBEA", "#3D9AD6"])
CORALMAP = LinearSegmentedColormap.from_list("coral", ["#FFFFFF", "#FDE7DD", "#F9C2AD", "#F28C6A", "#E2683F"])


def table(name):
    return pd.read_csv(HERE / "data" / f"{name}.csv")


def finish(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)


def measures():
    fig = plt.figure(figsize=(10.6, 4.7))
    for k, (name, cmap, title) in enumerate((("forward", SKYMAP, "(a) forward orbits"), ("backward", CORALMAP, "(b) backward orbits"))):
        d = np.loadtxt(HERE / "data" / f"srb_density_{name}.csv", delimiter=",")
        ax = axes(fig, 0.75 + 5.2 * k, 0.7, 3.5, 3.5)
        top = 3.0
        ax.imshow(d.T, origin="lower", extent=(0, 1, 0, 1), cmap=cmap, vmin=0, vmax=top, interpolation="bicubic")
        ax.set(xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="$x_1$", title=title)
        ax.grid(False)
        if k == 0:
            ax.set_ylabel("$x_2$")
        color_bar(fig, (4.42 + 5.2 * k, 0.7, 0.15, 3.5), cmap, 0, top, "density", ticks=[0, 1, 2, 3])
    finish(fig, "srb_measures")


def exponents():
    d = table("lyapunov_exponents")
    fig = plt.figure(figsize=(10.6, 4.0))
    a, b, c = axes(fig, 0.75, 1.05, 2.7, 2.6), axes(fig, 4.45, 1.05, 2.5, 2.6), axes(fig, 7.9, 1.05, 2.4, 2.6)
    a.axhline(2 * np.log(PHI), color=LIGHT, lw=5)
    a.plot(d.delta, d.chi_1, "-o", color=SKY, ms=4.5, mew=0)
    a.set(xlim=(-0.03, 0.98), ylim=(0.94, 0.968), xlabel=r"$\delta$", title=r"(a) entropy of $\mu^+$")
    b.axhline(0, color=LIGHT, lw=5)
    b.plot(d.delta, d.chi_1 + d.chi_2, "-o", color=CORAL, ms=4.5, mew=0)
    b.set(xlim=(-0.03, 0.98), ylim=(-0.43, 0.03), xlabel=r"$\delta$", title="(b) sum of the exponents")
    c.errorbar(d.delta, d["mean_of_cos(2_pi_x1)"], 2 * d.error_mean, color=LEAF, fmt="-o", ms=4.5, mew=0, elinewidth=1)
    c.set(xlim=(-0.03, 0.98), xlabel=r"$\delta$", title=r"(c) average of $\cos(2\pi x_1)$")
    key(fig, [line(SKY, r"$\chi_1=h_{\mu^+}$ (Pesin formula)", marker="o", ms=4.5, mew=0), line(LIGHT, r"(a) $h_{top}=0.9624$, (b) zero", 5), line(CORAL, r"$\chi_1+\chi_2$", marker="o", ms=4.5, mew=0), line(LEAF, "average, two standard errors", marker="o", ms=4.5, mew=0)], 4, 5.3, 0.38)
    finish(fig, "lyapunov_exponents")


def broken(x, y):
    """A curve modulo 1, with gaps where it jumps."""
    x, y = x % 1.0, y % 1.0
    cut = np.hypot(np.diff(x), np.diff(y)) > 0.3
    x[1:][cut] = np.nan
    return x, y


def conjugacy():
    fig = plt.figure(figsize=(10.6, 5.35))
    c = M.NORM
    m = 301
    g = (np.arange(m) + 0.5) / m
    X1, X2 = np.meshgrid(g, g, indexing="ij")
    A, B = PHI / c, 1 / c
    inside = np.zeros(X1.shape, bool)                                              # the square R_1 on the torus
    for i in range(-2, 3):
        for j in range(-2, 3):
            u, s = (PHI * (X1 - i) + (X2 - j)) / c, ((X1 - i) - PHI * (X2 - j)) / c
            inside |= (u >= A) & (u < A + B) & (s >= 0) & (s < B)
    for k, d in enumerate((0.0, 0.6)):
        ax = axes(fig, 0.75 + 5.2 * k, 1.05, 3.85, 3.85)
        h = lambda x, y: M.conjugacy(x, y, d) if d else (x, y)
        if d:
            n = 140                                                                 # image of the square under h, cell by cell
            u, s = np.meshgrid(np.linspace(A, A + B, n), np.linspace(0, B, n), indexing="ij")
            x, y = (PHI * u + s) / c, (u - PHI * s) / c
            p, q = h(x % 1, y % 1)
            p, q = p + np.floor(x), q + np.floor(y)
            edge = np.r_[np.stack([p[0], q[0]], 1), np.stack([p[:, -1], q[:, -1]], 1), np.stack([p[-1, ::-1], q[-1, ::-1]], 1), np.stack([p[::-1, 0], q[::-1, 0]], 1)]
        else:
            u, s = np.array([A, A, A + B, A + B]), np.array([0, B, B, 0])
            edge = np.stack([(PHI * u + s) / c, (u - PHI * s) / c], 1)
        for i in range(-2, 3):
            for j in range(-2, 3):
                ax.fill(edge[:, 0] + i, edge[:, 1] + j, fc="#FDEBCB", ec="none")
        for L, w, alpha in ((18, 0.8, 0.5), (4.5, 2.2, 1.0)):
            t = np.linspace(-L, L, 24001)
            for e, color in (((1, -PHI), LEAF), ((PHI, 1), SKY)):
                x, y = t * e[0] / c, t * e[1] / c
                p, q = h(x % 1, y % 1)
                ax.plot(*broken(np.array(p), np.array(q)), color=color, lw=w, alpha=alpha)
        ax.plot([0, 1, 0, 1], [0, 0, 1, 1], "o", color=CORAL, ms=8, mec="white", mew=1, zorder=5, clip_on=False)
        ax.set(xlim=(0, 1), ylim=(0, 1), aspect="equal", xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="$x_1$", title=("(a) automorphism $f_C$", r"(b) perturbed map $g_\delta$, $\delta=0.6$")[k])
        ax.grid(False)
        if k == 0:
            ax.set_ylabel("$x_2$")
    key(fig, [line(LEAF, "stable manifold of the fixed point", 2.2), line(SKY, "unstable manifold", 2.2), area("#FDEBCB", "square $R_1$ and its image $h(R_1)$"), dots(CORAL, "fixed point", 8)], 4, 5.3, 0.4)
    finish(fig, "conjugacy")


def balls():
    d = table("bowen_balls")
    fig = plt.figure(figsize=(10.6, 4.0))
    a, b, c = axes(fig, 0.6, 1.0, 2.65, 2.65), axes(fig, 4.0, 1.0, 2.65, 2.65), axes(fig, 7.65, 1.0, 2.65, 2.65)
    shade = LinearSegmentedColormap.from_list("s", ["#DCEFFA", "#A9D9F5", SKY])
    t = np.linspace(0, 2 * np.pi, 1440)
    for n in (1, 2, 3):
        q = PHI ** (2.0 * (n - 1))
        r = 1 / np.sqrt(np.maximum(1, (q * np.cos(t)) ** 2 + (np.sin(t) / q) ** 2))
        a.fill(r * np.cos(t), r * np.sin(t), fc=shade((n - 1) / 2), ec="white", lw=1.2)
    for n in (6, 3, 2, 1):
        q = PHI ** (2.0 * (n - 1))
        s = np.linspace(-1, 1, 801)
        u = np.minimum(q * np.sqrt(1 - s * s), np.sqrt(np.maximum(1 - s * s / q**2, 0)))
        b.fill(np.r_[u, -u[::-1]], np.r_[s, s[::-1]], fc=shade({1: 1.0, 2: 0.66, 3: 0.33, 6: 0.0}[n]), ec="white", lw=1.2)
    for ax, x, title in ((a, r"$u/\varepsilon$", "(a) Bowen balls, $n=1,2,3$"), (b, r"$\varphi^{2(n-1)}u/\varepsilon$", "(b) rescaled, $n=1,2,3,6$")):
        ax.set(xlim=(-1.08, 1.08), ylim=(-1.08, 1.08), aspect="equal", xticks=[-1, 0, 1], yticks=[-1, 0, 1], xlabel=x, title=title)
    a.set_ylabel(r"$s/\varepsilon$", labelpad=0)
    c.fill_between(d.n, d.lower_bound, 4, color="#FDF2DA", lw=0)
    c.plot(d.n, d.lower_bound, color=SAND, ls=DASH)
    c.axhline(4, color=CORAL, ls=DASH)
    c.plot(d.n, d.normalized_volume, "-o", color=SKY, ms=5.5, mew=0)
    c.set(xlim=(0.5, 10.5), ylim=(1.9, 4.2), xticks=[2, 4, 6, 8, 10], xlabel="$n$", title="(c) normalized volume")
    key(fig, [line(SKY, "exact volume", marker="o", ms=5.5, mew=0), line(CORAL, "upper bound 4", style=DASH), line(SAND, r"lower bound $4/(1+\varphi^{-4(n-1)})$", style=DASH)], 3, 5.3, 0.36)
    finish(fig, "bowen_balls")


def periodic():
    d, e = table("periodic_points"), table("periodic_point_counts")
    fig = plt.figure(figsize=(10.6, 4.1))
    for k, (n, color) in enumerate(((4, SKY), (5, LEAF))):
        ax = axes(fig, 0.6 + 3.4 * k, 1.05, 2.7, 2.7)
        x = d[d.n == n][["x1", "x2"]].values
        ax.plot(*x.T, "o", color=color, ms=5.5, mew=0)
        p = x[7 if n == 4 else 20]
        orbit = [p]
        for _ in range(n):
            orbit.append(np.array([(2 * orbit[-1][0] + orbit[-1][1]) % 1, (orbit[-1][0] + orbit[-1][1]) % 1]))
        for a, b in zip(orbit, orbit[1:]):
            ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.18", color=CORAL, lw=1.3, shrinkA=4, shrinkB=4, connectionstyle="arc3,rad=0.12"))
        ax.plot(*np.array(orbit).T, "o", color=CORAL, ms=7, mec="white", mew=0.8, zorder=5)
        ax.set(xlim=(-0.03, 1.03), ylim=(-0.03, 1.03), aspect="equal", xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="$x_1$", title=f"({'ab'[k]}) $n={n}$: {len(x)} points")
    b = axes(fig, 7.75, 1.05, 2.55, 2.7)
    b.semilogy(e.n, e.error_torus_map, "-o", color=LILAC, ms=5, mew=0)
    b.semilogy(e.n, e.error_coding_shift, "-o", color=SAND, ms=5, mew=0)
    b.set(xlim=(0.3, 12.7), ylim=(1e-11, 3), xticks=[2, 4, 6, 8, 10, 12], xlabel="$n$", title="(c) relative errors")
    key(fig, [dots(SKY, "$f_C^4(x)=x$", 6), dots(LEAF, "$f_C^5(x)=x$", 6), line(CORAL, "one orbit", 1.3, marker="o", ms=6, mew=0), line(LILAC, r"$|e^{-nh}N_n-1|$, torus", marker="o", ms=5, mew=0), line(SAND, "the same, coding shift", marker="o", ms=5, mew=0)], 5, 5.3, 0.38, columnspacing=1.4)
    finish(fig, "periodic_points")


def horseshoe():
    d = table("affine_horseshoe_area")
    fig = plt.figure(figsize=(10.6, 3.7))
    branches = (lambda x: x / 3, lambda x: (2 + x) / 3)
    strips = [[(-0.1, 1.1)]]
    for _ in range(3):
        strips.append([(g(p), g(q)) for g in branches for p, q in strips[-1]])
    shades = ("#F4F6F7", "#DCEFFA", "#A9D9F5", SKY)
    for n in (1, 2, 3):
        ax = axes(fig, 0.3 + 2.45 * (n - 1), 0.95, 2.25, 2.25)
        for level in range(n + 1):
            for p, q in strips[level]:
                ax.fill([p, q, q, p], [-0.1, -0.1, 1.1, 1.1], fc=shades[level], lw=0)
        ax.set(xlim=(-0.1, 1.1), ylim=(-0.1, 1.1), aspect="equal", xticks=[], yticks=[], title=f"$n={n}$: area {36 / 25 * (2 / 3) ** n:.3f}")
    b = axes(fig, 8.25, 0.95, 2.05, 2.25)
    b.semilogy(d.n, d.area, "-o", color=CORAL, ms=5.5, mew=0)
    b.set(xlim=(-0.5, 12.5), ylim=(0.008, 2.2), xticks=[0, 4, 8, 12], xlabel="$n$", title="area")
    key(fig, [area(c, t) for c, t in zip(shades[1:], ("$f(x)$ in $Q$", "$f(x), f^2(x)$ in $Q$", "$f(x), f^2(x), f^3(x)$ in $Q$"))] + [line(CORAL, r"$\frac{36}{25}\,(\frac{2}{3})^n$", marker="o", ms=5.5, mew=0)], 4, 5.3, 0.42)
    finish(fig, "affine_horseshoe")


def stability():
    d = table("largest_change")
    fig = plt.figure(figsize=(7.8, 4.5))
    a = axes(fig, 0.9, 1.3, 6.5, 2.8)
    for name, color in (("Ising", SKY), ("Bernoulli", LEAF), ("golden mean", SAND)):
        a.loglog(d.epsilon, d[f"{name}: 2 sigma epsilon^(1/2)"], color=color, lw=6, alpha=0.25)
        a.loglog(d.epsilon, d[f"{name}: largest change"], color=color, lw=2.2)
        _, mean, _, top = M.line(name, 0.0)
        a.plot(M.reached_at(name), top - mean, "o", color=color, ms=8, mec="white", mew=1, zorder=5)
    slope(a, 3e-5, 1.1e-3, 30, 0.5, r"$\frac{1}{2}$", below=False)
    a.set(xlim=(1e-6, 1), ylim=(4e-4, 6), xlabel=r"$\varepsilon$, change of the potential in the uniform norm", ylabel="largest change of the average", title="sharp stability of averages (Main Theorem 8.1)")
    key(fig, [line(SKY, "Ising potential", 2.2), line(LEAF, "Bernoulli potential", 2.2), line(SAND, "golden mean shift", 2.2), line(GRAY, r"$2\sigma\varepsilon^{1/2}$", 6, alpha=0.35), dots(GRAY, "largest possible value", 7)], 3, 4.1, 0.55)
    finish(fig, "sharp_stability")


def cantor():
    d = table("cantor_translation")
    fig = plt.figure(figsize=(10.6, 4.2))
    a, b = axes(fig, 0.65, 1.1, 4.3, 2.7), axes(fig, 6.1, 1.1, 4.15, 2.7)
    shade = LinearSegmentedColormap.from_list("s", ["#DCEFFA", SKY])
    pieces = [(0.0, 1.0)]
    for level in range(7):
        for p, q in pieces:
            a.fill([p, q, q, p], [-level - 0.35, -level - 0.35, -level + 0.35, -level + 0.35], fc=shade(level / 6), lw=0)
        pieces = [(p + s * 2 * (q - p) / 3, p + s * 2 * (q - p) / 3 + (q - p) / 3) for p, q in pieces for s in (0, 1)]
    t = 1 / 18
    y = M.cantor_points(9)
    a.vlines(y + t, 1.0, 1.0 + 60 * M.distance_to_cantor(y + t), color=CORAL, lw=0.9)
    a.axhline(1.0, color=GRAY, lw=0.8)
    a.set(xlim=(-0.03, 1.1), ylim=(-6.7, 4.8), yticks=[0, -2, -4, -6], yticklabels=["level 0", "2", "4", "6"], title="(a) the Cantor set $C$ and the distances of $C+1/18$ from it")
    a.grid(False)
    b.semilogx(d.t, d["I(t)/t"], color=SKY, lw=2.2)
    b.semilogx(d.t, d["I(t)/t^(1/2)"], color=CORAL, lw=2.2)
    for k in range(6):
        if k % 2:
            b.axvspan(0.5 * 3.0 ** -(k + 1), 0.5 * 3.0**-k, color="#F3F5F6", lw=0)
    ticks = [0.5 * 3.0**-k for k in range(6)][::-1]
    b.set(xlim=(1 / 486, 0.5), ylim=(0.3, 0.68), xlabel="translation $t$", title=r"(b) change of the average, divided by $t^\alpha$")
    b.set_xticks(ticks, [f"1/{round(1 / v)}" for v in ticks])
    b.minorticks_off()
    key(fig, [area(SKY, "levels of the construction"), line(CORAL, r"distances, magnified", 1.2), line(SKY, r"$\alpha=1$", 2.2), line(CORAL, r"$\alpha=1/2$", 2.2), area("#F3F5F6", r"every other period $\log 3$")], 5, 5.3, 0.38)
    finish(fig, "cantor_translation")


def weierstrass():
    d, e = table("psi_on_the_unstable_line"), table("psi_near_zero")
    fig = plt.figure(figsize=(10.6, 4.5))
    a = axes(fig, 0.6, 1.1, 2.85, 2.85)
    b, c = axes(fig, 4.95, 1.1, 2.3, 2.85), axes(fig, 8.05, 1.1, 2.25, 2.85)
    g = (np.arange(900) + 0.5) / 900
    Z = M.psi(*np.meshgrid(g, g, indexing="ij"), 16)
    a.imshow(Z.T, origin="lower", extent=(0, 1, 0, 1), cmap=LIGHTMAP, vmin=-1.6, vmax=1.6, interpolation="bilinear")
    for i in (-1, 0, 1):
        t = np.array([-1.0, 1.0])
        a.plot(t * PHI / M.NORM + i, t / M.NORM + i, color=CORAL, lw=2)
    a.plot([0, 1], [0, 1], "o", color=CORAL, ms=8, mec="white", mew=1, zorder=5, clip_on=False)
    a.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="$y_1$", ylabel="$y_2$", title=r"(a) the function $\psi$ on the torus")
    a.grid(False)
    color_bar(fig, (3.6, 1.1, 0.14, 2.85), LIGHTMAP, -1.6, 1.6, "", ticks=[-1, 0, 1])
    b.plot(d.t, d.psi, color=SKY, lw=0.9)
    b.plot(0, M.psi_line(0.0), "o", color=CORAL, ms=7, mec="white", mew=1, zorder=5)
    b.set(xlim=(-1, 1), xlabel="$t$", title=r"(b) $\psi(te')$")
    k = np.arange(1, 15)
    e1 = PHI / M.NORM
    t = M.LAM ** -k.astype(float) / (2 * e1)
    c.loglog(e.t, 2 / PHI * (2 * e1 * e.t) ** 0.5, color=LEAF, ls=DASH)
    c.loglog(e.t, e["psi(t)-psi(0)"], color=SKY, lw=1.6)
    good = t > 1e-6
    c.plot(t[good], M.psi_difference(t[good]), "o", color=CORAL, ms=5, mew=0, zorder=5)
    slope(c, 2e-4, 8e-4, 60, 0.5, r"$\frac{1}{2}$", below=False)
    c.set(xlim=(1e-6, 0.3), ylim=(5e-4, 5), xticks=[1e-5, 1e-3, 1e-1], xlabel="$t$", title=r"(c) $\psi(te')-\psi(0)$")
    key(fig, [line(CORAL, "unstable line of 0, in (a)", 2), line(SKY, r"$\psi$ on this line", 1.6), dots(CORAL, "minimum at $t=0$; values at the points $t_n$", 7), line(LEAF, r"lower bound $\frac{2}{a}(2e'_1t)^{1/2}$", style=DASH)], 4, 5.3, 0.42, columnspacing=1.3)
    finish(fig, "weierstrass_conjugacy")


if __name__ == "__main__":
    for picture in (measures, exponents, conjugacy, balls, periodic, horseshoe, stability, cantor, weierstrass):
        picture()
        print("drawn:", picture.__name__)
