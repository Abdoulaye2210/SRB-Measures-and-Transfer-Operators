"""Computes the tables of the folder data/. Run:  python make_data.py   (about three minutes)"""

import csv
import pathlib

import numpy as np

import srb_measures as M

DATA = pathlib.Path(__file__).resolve().with_name("data")


def save(name, header, rows):
    DATA.mkdir(exist_ok=True)
    with open(DATA / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows([[v if isinstance(v, (str, int, np.integer)) else f"{v:.10g}" for v in r] for r in rows])
    print(f"data/{name}: {len(rows)} rows")


def densities():
    for name, step in (("forward", M.forward), ("backward", M.backward)):
        np.savetxt(DATA / f"srb_density_{name}.csv", M.density(step, 0.9), fmt="%.4g", delimiter=",")
        print(f"data/srb_density_{name}.csv: 240 rows (x1) and 240 columns (x2)")


def exponents():
    rows = [(d, *M.exponents(d)) for d in np.round(np.arange(0, 0.951, 0.05), 2)]
    save("lyapunov_exponents.csv", ["delta", "chi_1", "chi_2", "mean_of_cos(2_pi_x1)", "error_chi_1", "error_chi_2", "error_mean"], rows)


def balls():
    save("bowen_balls.csv", ["n", "normalized_volume", "lower_bound", "upper_bound"], [(n, float(M.ball(n)), 4 / (1 + M.PHI ** (-4.0 * (n - 1))), 4.0) for n in range(1, 11)])
    save("periodic_points.csv", ["n", "x1", "x2"], [(n, *x) for n in (4, 5) for x in M.periodic_points(n)])
    n = np.arange(1, 13)
    save("periodic_point_counts.csv", ["n", "number_for_the_torus_map", "number_for_the_coding_shift", "error_torus_map", "error_coding_shift"],
         [(int(k), round(M.PHI ** (2 * k) + M.PHI ** (-2.0 * k) - 2), round(M.PHI ** (2 * k) + M.PHI ** (-2.0 * k)), 2 * M.PHI ** (-2.0 * k) - M.PHI ** (-4.0 * k), M.PHI ** (-4.0 * k)) for k in n])
    save("affine_horseshoe_area.csv", ["n", "area"], [(k, 36 / 25 * (2 / 3) ** k) for k in range(13)])


def stability():
    e = np.geomspace(1e-6, 1, 181)
    rows = [e]
    for name in ("golden mean", "Bernoulli", "Ising"):
        rows += [M.largest_change(name, e), 2 * (M.line(name, 0.0)[2] * e) ** 0.5]
    save("largest_change.csv", ["epsilon"] + [f"{name}: {what}" for name in ("golden mean", "Bernoulli", "Ising") for what in ("largest change", "2 sigma epsilon^(1/2)")], list(zip(*rows)))


def cantor():
    t = np.geomspace(1 / 486, 0.5, 241)
    save("cantor_translation.csv", ["t", "I(t)/t", "I(t)/t^(1/2)"], list(zip(t, M.cantor_change(t, 1.0) / t, M.cantor_change(t, 0.5) / t**0.5)))


def conjugacy():
    t = np.linspace(-1, 1, 4001)
    save("psi_on_the_unstable_line.csv", ["t", "psi"], list(zip(t, M.psi_line(t))))
    t = np.geomspace(1e-6, 0.3, 801)
    save("psi_near_zero.csv", ["t", "psi(t)-psi(0)"], list(zip(t, M.psi_difference(t))))


if __name__ == "__main__":
    DATA.mkdir(exist_ok=True)
    for job in (balls, stability, cantor, conjugacy, exponents, densities):
        job()
