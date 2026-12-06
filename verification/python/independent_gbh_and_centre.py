"""Independent numerical checks of the GBH void, the CFL thresholds and the central limits (mpmath, 45 digits).

Section sec:dust (GBH example), prop:radial, prop:centre. The profile of Garcia-Bellido and Haugbolle is coded
again from its definition and the coefficients are evaluated with numerical derivatives of e = E/R^2, independently of
the Wolfram kernel; the table written by wolfram/example_gbh.wl (data/gbh_table.json) is compared row by row.
Legacy names in the working tree: audit_codex/profili_LTB/verifica.py and the numerical part of
audit_codex/segni_guscio/verifica.py.
"""
import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as S

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, data_dir  # noqa: E402

rec = Recorder("independent_gbh_and_centre")
mp.mp.dps = 45
conv = mp.mpf("100000") / mp.mpf("299792.458")      # (100 km/s/Mpc) in Gpc^-1, c = 1
r0 = mp.mpf("2.3")
width = mp.mpf(".62") * r0


def profile(x):
    t = (1 - mp.tanh((x - r0) / (2 * width))) / (1 + mp.tanh(r0 / (2 * width)))
    return 1 - mp.mpf(".87") * t, conv * (mp.mpf(".49") + mp.mpf(".09") * t)


def e_gbh(x):
    omega, hub = profile(x)
    return hub * hub * (1 - omega) / 2


def mass(x):
    omega, hub = profile(x)
    return hub * hub * omega * x**3 / 2


def curvature(x):
    return -12 * e_gbh(x) - 4 * x * mp.diff(e_gbh, x)


def values(x):
    omega, hub = profile(x)
    hub_p = mp.diff(lambda y: profile(y)[1], x)
    q = mp.sqrt(1 + 2 * x * x * e_gbh(x))
    ep, epp = mp.diff(e_gbh, x), mp.diff(e_gbh, x, 2)
    dk = x * ep
    u = -2 * e_gbh(x)
    t = u - dk
    scalar = curvature(x)
    qp = (2 * x * e_gbh(x) + x * x * ep) / q
    lap = q * q * mp.diff(curvature, x, 2) + (q * qp + 2 * q * q / x) * mp.diff(curvature, x)
    c6 = -scalar / 48
    c7 = q * (8 * ep + x * epp) / 60
    c8 = -(65 * (u * u + 2 * t * t) + 610 * (2 * u * t + t * t)) / 25920 - lap / 1440
    shear = x * hub_p / 3
    theta = 3 * hub + x * hub_p
    rho4pi = mp.diff(mass, x) / x**2
    dens = 3 * mass(x) / x**3 - rho4pi
    residuals = (abs(dk - dens - theta * shear + 3 * shear**2), abs(scalar - (4 * rho4pi - 2 * theta**2 / 3 + 6 * shear**2)))
    return [omega, hub / conv, (hub + x * hub_p) / conv, scalar, dk, dens, theta * shear, -3 * shear**2, c6, c7, c8], residuals


# ---- table of the Wolfram example against this independent evaluation ----
table = json.loads((data_dir() / "gbh_table.json").read_text())
rows = [[mp.mpf(v) for v in row] for row in table["rows"]]
results = [values(row[0]) for row in rows]
max_table = max(abs(v - w) for (vals, _), row in zip(results, rows) for v, w in zip(vals, row[1:]))
max_identity = max(max(res) for _, res in results)
rec.check("gbh_ind.table_agreement", "sec:dust (GBH example)", "diagnostic",
          len(rows) == 25 and max_table < mp.mpf("2e-14") and max_identity < mp.mpf("1e-40"),
          {"max_abs_difference": mp.nstr(max_table, 5), "max_identity_residual": mp.nstr(max_identity, 5)})
shares = {name: [row[col] / row[5] for row in rows] for name, col in (("density", 6), ("theta_sigma", 7), ("shear2", 8))}
kin = [a + b for a, b in zip(shares["theta_sigma"], shares["shear2"])]
rec.check("gbh_ind.share_ranges", "sec:dust (GBH example)", "diagnostic",
          [round(100 * v) for v in (min(shares["density"]), max(shares["density"]), min(kin), max(kin))] == [60, 73, 27, 40],
          [mp.nstr(v, 6) for v in (min(shares["density"]), max(shares["density"]), min(kin), max(kin))])

# ---- zero of C6, sign of C7, relative defect terms ----
crossing = mp.findroot(curvature, (4, 5), solver="anderson")
rec.check("gbh_ind.c6_zero_shell", "sec:dust (GBH example)", "diagnostic", abs(crossing - mp.mpf("4.741241858")) < 1e-8,
          mp.nstr(crossing, 16))
grid = [mp.mpf(".05") + mp.mpf(".005") * i for i in range(1191)]
c7_grid = [mp.sqrt(1 + 2 * x * x * e_gbh(x)) * (8 * mp.diff(e_gbh, x) + x * mp.diff(e_gbh, x, 2)) / 60 for x in grid]
rec.check("gbh_ind.c7_negative_sampled", "sec:dust (GBH example)", "diagnostic", max(c7_grid) < 0, mp.nstr(max(c7_grid), 8))
L = mp.mpf(".1")
v6, v7, v8 = values(mp.mpf(1))[0][-3:]
terms = [mp.mpf(4) / 3 * v6 * L**2, mp.mpf(4) / 3 * v7 * L**3, mp.mpf(4) / 3 * (v8 + mp.mpf(4) / 3 * v6**2) * L**4]
rec.check("gbh_ind.relative_defect_terms", "sec:dust (GBH example)", "diagnostic",
          [int(mp.nint(terms[0] * 10**7)), int(mp.nint(terms[1] * 10**9)), int(mp.nint(terms[2] * 10**10))] == [406, -629, -166],
          [mp.nstr(t, 6) for t in terms])

# ---- analytic bounds behind the uniqueness of the C6 zero and the sign of C7 (exact rationals) ----
h, d = S.Rational(49, 100), S.Rational(9, 100)
width_exact = S.Rational(62, 100) * S.Rational(23, 10)
curv_bound = (1 + (4 * h * d + 6 * d * d) / (2 * h * h)) / width_exact
rec.check("gbh_ind.analytic_bounds", "sec:dust (GBH example)", "exact",
          bool(S.Rational(1, 2) > 2 * d / h) and bool(6 * curv_bound < 8) and bool(4 * d / h < 1), str(6 * curv_bound))

# ---- Delta K = R e' < 0 for every R > 0 (exact): e = (h + d T)^2 (0.87 T)/2 with T(r) decreasing and T > 0 ----
Tsym, rsym = S.symbols("T r", positive=True)
e_of_T = (h + d * Tsym)**2 * S.Rational(87, 100) * Tsym / 2
de_dT = S.factor(e_of_T.diff(Tsym))
w_exact = width_exact
T_of_r = (1 - S.tanh((rsym - S.Rational(23, 10)) / (2 * w_exact))) / (1 + S.tanh(S.Rational(23, 10) / (2 * w_exact)))
dT_dr = T_of_r.diff(rsym)
rec.check("gbh_ind.deltaK_negative_all_R", "sec:dust (GBH example)", "exact",
          S.simplify(de_dT - S.Rational(87, 200) * (h + d * Tsym) * (h + 3 * d * Tsym)) == 0
          and S.simplify((dT_dr + (1 - S.tanh((rsym - S.Rational(23, 10)) / (2 * w_exact))**2)
                          / (2 * w_exact * (1 + S.tanh(S.Rational(23, 10) / (2 * w_exact))))).rewrite(S.exp)) == 0,
          f"de/dT = {de_dT} > 0 for T > 0, and dT/dr = -sech^2/(positive) < 0")

# ---- threshold R_* of the C7 sign criterion, RE at large radius, sign of rho' ----
def radial_terms(x, ef):
    derivative = mp.diff(ef, x)
    return 4 * x * derivative + x * x * mp.diff(ef, x, 2), x * derivative


transition = mp.findroot(lambda x: radial_terms(x, e_gbh)[0], (6, mp.mpf("6.3")), solver="anderson")
a6, b6 = radial_terms(mp.mpf(6), e_gbh)
rec.check("gbh_ind.c7_threshold", "prop:radial (GBH example)", "diagnostic",
          abs(transition - mp.mpf("6.1656478803")) < 1e-9 and a6 < 0 and b6 < 0, mp.nstr(transition, 15))
rec.check("gbh_ind.RE_at_40Gpc", "sec:dust (GBH example)", "diagnostic", abs(40**3 * e_gbh(40)) < mp.mpf("1e-6"),
          mp.nstr(40**3 * e_gbh(40), 6))
rho_prime_10 = mp.diff(lambda y: mp.diff(mass, y) / (4 * mp.pi * y * y), mp.mpf(10))
rec.check("gbh_ind.rho_decreasing_at_10Gpc", "sec:dust (GBH example)", "diagnostic", rho_prime_10 < 0, mp.nstr(rho_prime_10, 6))

# ---- CFL Gaussian (profile (a), k = -1): zero of Scal and of script A ----
def cfl_e(x):
    return mp.exp(-4 * mp.log(2) * x * x) / 2


r_a = mp.findroot(lambda x: 3 * cfl_e(x) + x * mp.diff(cfl_e, x), mp.mpf(".7"))       # Scal = 0
r_b = mp.findroot(lambda x: radial_terms(x, cfl_e)[0], mp.mpf(".9"))                # script A = 0
rec.check("gbh_ind.cfl_thresholds", "prop:radial (CFL example)", "diagnostic",
          abs(r_a - mp.sqrt(3 / (8 * mp.log(2)))) < 1e-30 and abs(r_b - mp.sqrt(5 / (8 * mp.log(2)))) < 1e-30,
          [mp.nstr(r_a, 12), mp.nstr(r_b, 12)])

# ---- central limits: C7 for equal edges tends to 2 e1/15 ----
limits = {}
for label, ef, e1 in (("cfl_gaussian", cfl_e, 0), ("cfl_cubic", lambda x: mp.exp(-x**3) / 2, 0),
                      ("cfl_tanh", lambda x: (1 - mp.tanh(x)) / 2, mp.mpf(-1) / 2), ("gbh", e_gbh, mp.diff(e_gbh, 0))):
    x = mp.mpf(10)**-6
    val = mp.sqrt(1 + 2 * x * x * ef(x)) * (8 * mp.diff(ef, x) + x * mp.diff(ef, x, 2)) / 60
    limits[label] = (val, 2 * e1 / 15)
ok = all(abs(v - lim) < mp.mpf("1e-5") * (abs(lim) if lim != 0 else 1) for v, lim in limits.values())
gbh_e1 = mp.diff(e_gbh, 0)
rec.check("gbh_ind.centre_c7_limits", "prop:centre", "diagnostic",
          ok and abs(gbh_e1 - mp.mpf("-0.002486360859")) < 1e-12,
          {k: (mp.nstr(v, 10), mp.nstr(lim, 10)) for k, (v, lim) in limits.items()})
rec.finish()
