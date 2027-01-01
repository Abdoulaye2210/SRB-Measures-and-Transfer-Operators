"""Compares the numbers printed in the paper with the values computed here. Run:  python check_tables.py"""

import csv
import pathlib

import numpy as np

import srb_measures as M

ROWS = []


def compare(place, quantity, printed, value, rule="cut"):
    """Rules: cut (decimals cut off), nearest, at most, at least, equal (an integer)."""
    mantissa, _, power = printed.partition("e")
    unit = 10.0 ** (int(power or 0) - len(mantissa.partition(".")[2]))
    v, p = float(value), float(printed)
    good = {"cut": -1e-9 * unit <= v - p <= unit * (1 + 1e-9), "nearest": abs(v - p) <= unit / 2 * (1 + 1e-6), "at most": v <= p, "at least": v >= p, "equal": v == p}[rule]
    ROWS.append((place, quantity, ("" if rule in ("cut", "nearest", "equal") else rule + " ") + printed, f"{v:.8g}", "yes" if good else "NO"))


if __name__ == "__main__":
    phi = M.PHI
    for name, text, value in (("hyperbolicity constant", "0.3819", phi**-2), ("Lipschitz constant", "2.6180", phi**2), ("expansiveness constant", "0.01350", 1 / (20 * 2**0.5 * phi**2)),
                              ("stability threshold", "5.62e-4", 1 / (480 * 2**0.5 * phi**2)), ("Hoelder exponent of h", "0.7202", np.log(2) / (2 * np.log(phi))),
                              ("topological entropy", "0.9624", 2 * np.log(phi)), ("second eigenvalue", "0.1458", phi**-4)):
        compare("Table 2", name, text, value)
    for n, number in ((4, "45"), (5, "121")):
        compare("Figure 7", f"number of the points of period {n}", number, len(M.periodic_points(n)), "equal")
        compare("Table 2", f"the same from phi^(2n) + phi^(-2n) - 2, n = {n}", number, round(phi ** (2 * n) + phi ** (-2 * n) - 2), "equal")
    volumes = [phi**2 * float(M.ball(n)) for n in range(1, 40)]
    compare("Table 3", "smallest normalized volume of a Bowen ball", "8.22", min(volumes), "at least")
    compare("Table 3", "largest normalized volume of a Bowen ball", "10.48", max(volumes), "at most")
    for n, text in ((1, "0.96"), (2, "0.64"), (3, "0.426")):
        compare("Figure 10", f"area of the strips, n = {n}", text, 36 / 25 * (2 / 3) ** n)
    for name, text, at in (("golden mean", "0.60", "0.241"), ("Bernoulli", "0.92", "0.178"), ("Ising", "5.44", "0.063")):
        compare("Table 4", f"2 sigma, {name}", text, 2 * M.line(name, 0.0)[2] ** 0.5, "nearest")
        compare("Section 8.1", f"epsilon for the largest possible change, {name}", at, M.reached_at(name), "nearest")
        e = 1e-7
        compare("Theorem 8.1", f"change / epsilon^(1/2) for epsilon = 1e-7, {name}", text, float(M.largest_change(name, e)) / e**0.5, "nearest")
    t = np.geomspace(1e-6, 1e-2, 20001)
    r = M.psi_difference(t) / t**0.5
    compare("Section 8.5", "smallest (psi(t) - psi(0)) / t^(1/2)", "2.6", r.min(), "at least")
    compare("Section 8.5", "largest (psi(t) - psi(0)) / t^(1/2)", "5.1", r.max(), "at most")
    x = np.random.default_rng(0).random((2, 200))
    h = np.array(M.conjugacy(*x, 0.6))
    image = np.array(M.conjugacy((2 * x[0] + x[1]) % 1, (x[0] + x[1]) % 1, 0.6)) - np.array(M.perturbed(*h, 0.6))
    compare("Section 6.2", "error of h(f_C(x)) = g(h(x)) at 200 points", "1e-9", np.abs(image - np.round(image)).max(), "at most")
    with open(pathlib.Path(__file__).resolve().parent / "data" / "printed_and_computed.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["place in the paper", "quantity", "printed", "computed", "agrees"])
        w.writerows(ROWS)
    for r in ROWS:
        print(f"{r[0]:13s} {r[1]:55s} {r[2]:>15s} {r[3]:>12s}  {r[4]}")
    print(f"{sum(r[4] == 'yes' for r in ROWS)} of {len(ROWS)} statements agree")
