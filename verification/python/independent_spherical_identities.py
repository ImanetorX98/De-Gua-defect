"""Independent symbolic checks of the spherical-slice identities and of the central series (SymPy).

Section sec:spherical (lem:warped, prop:radial, prop:gauss, prop:centre) and prop:dust. The slice is written as the
warped metric ds^2 + R(s)^2 dOmega^2 with dR/ds = sqrt(1 + 2E); the Jacobi curvatures U (radial planes) and T
(tangential plane) are inserted into the general C7 formula of data/formulas.json, so no LTB-specific code is reused.
Legacy names in the working tree: audit_codex/segni_guscio/verifica.py and the series part of
audit_codex/profili_LTB/verifica.py.
"""
import json
import sys
from pathlib import Path

import sympy as S

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, data_dir  # noqa: E402

rec = Recorder("independent_spherical_identities")
a, b, c = S.symbols("a b c", positive=True)
shape = a * a * b * b * c * c

# ---- identities in the areal radius R, for arbitrary E(R), M(R), H(R) ----
R = S.Symbol("R", positive=True)
E, M, H = (S.Function(name)(R) for name in ("E", "M", "H"))
e = E / R**2
U, T = -2 * e, -E.diff(R) / R
D = U - T                                  # Delta K
scalar = 2 * (U + 2 * T)
c6 = -shape * scalar / 48
q = S.sqrt(1 + 2 * E)
rho4pi = M.diff(R) / R**2
mean_rho4pi = 3 * M / R**3
HL = H + R * H.diff(R)
sigma = (HL - H) / 3
c7 = a * b * b * c * c * q * ((3 * a * a + 2 * b * b + 2 * c * c) * D + a * a * R * D.diff(R)) / (60 * R)
energy_dust = R**2 * H**2 / 2 - M / R
identities = {
    "deltaK_is_R_de": ("prop:radial", D - R * e.diff(R)),
    "scal_from_RE": ("prop:radial", scalar + 4 * (R * E).diff(R) / R**2),
    "scal_and_deltaK": ("prop:radial", 6 * U - scalar - 4 * D),
    "scal_total_derivative": ("prop:gauss", scalar * R**2 - (-4 * R * E).diff(R)),
    "c7_script_A_form": ("prop:radial", c7 - a * b * b * c * c * q * (a * a * (R**3 * D).diff(R) / R**2
                                                                       + 2 * (b * b + c * c) * D) / (60 * R)),
    "gauss_law_density": ("prop:gauss", c6 * R**2 - (shape * R * E / 12).diff(R)),
    "c6_mean_plus_fluctuation": ("prop:radial", c6 - shape * e / 4 - shape * D / 12),
    "dust_deltaK_kinematic": ("prop:dust", D.subs(E, energy_dust).doit() - (mean_rho4pi - rho4pi + 3 * H * sigma)),
    "dust_deltaK_gradient": ("prop:dust", D.subs(E, energy_dust).doit()
                             - R * (H**2 / 2 - mean_rho4pi / 3).diff(R)),
    "dust_hamiltonian": ("prop:dust", scalar.subs(E, energy_dust).doit() - (4 * rho4pi - 2 * H * (H + 2 * HL))),
}
for name, (claim, residual) in identities.items():
    rec.check(f"sph_ind.{name}", claim, "exact", S.simplify(residual) == 0)

# ---- central series from the general C7 formula and the warped-metric jets ----
r = S.Symbol("r", positive=True)
P = S.Function("P")
table = json.loads((data_dir() / "formulas.json").read_text())


def coefficients(ef):
    qq = S.sqrt(1 + 2 * r * r * ef)
    UU = -2 * ef
    TT = -2 * ef - r * ef.diff(r)
    k = qq / r
    lookup = {P(m, i, j): 0 for m in range(1, 4) for i in range(1, 4) for j in range(i, 4)}
    lookup.update({P(1, 1, 1): qq * UU.diff(r), P(1, 2, 2): qq * TT.diff(r), P(1, 3, 3): qq * TT.diff(r),
                   P(2, 1, 2): k * (UU - TT), P(3, 1, 3): k * (UU - TT)})
    cc7 = S.factor(S.sympify(table["C7"], locals={"P": P}).xreplace(
        {S.Symbol("a"): a, S.Symbol("b"): b, S.Symbol("c"): c}).xreplace(lookup))
    sc = 2 * (UU + 2 * TT)
    lap = qq * (qq * sc.diff(r)).diff(r) + 2 * k * qq * sc.diff(r)
    cc8 = -(65 * (UU * UU + 2 * TT * TT) + 610 * (2 * UU * TT + TT * TT)) / 25920 - lap / 1440
    return -shape * sc / 48, cc7, cc8


e0, e1, e2, e3 = S.symbols("e0 e1 e2 e3")
s6, s7, s8 = coefficients(e0 + e1 * r + e2 * r * r + e3 * r**3)
rec.check("sph_ind.centre_c6_series", "prop:centre", "exact",
          S.expand(s6.series(r, 0, 3).removeO() - shape * (3 * e0 + 4 * e1 * r + 5 * e2 * r * r) / 12) == 0)
rec.check("sph_ind.centre_c7_limit", "prop:centre", "exact",
          S.simplify(s7.limit(r, 0) - a * b * b * c * c * (2 * a * a + b * b + c * c) * e1 / 30) == 0)
rec.check("sph_ind.centre_c7_regular_slope", "prop:centre", "exact",
          S.simplify((s7.subs(e1, 0) / r).limit(r, 0) - a * b * b * c * c * (5 * a * a + 2 * b * b + 2 * c * c) * e2 / 30) == 0)
rec.check("sph_ind.centre_c8_cusp", "prop:centre", "exact", (r * s8).limit(r, 0) == e1 / 45)
rec.check("sph_ind.centre_c8_regular", "prop:centre", "exact",
          S.simplify(s8.subs(e1, 0).series(r, 0, 2).removeO() + 5 * e0**2 / 16 - e2 / 12 - e3 * r / 5) == 0)
rec.check("sph_ind.centre_c7_equal_edges_e3", "prop:centre", "exact",
          S.simplify((s7.subs({a: 1, b: 1, c: 1, e1: 0, e2: 0}) / r**2).limit(r, 0) - e3 / 2) == 0)
rec.finish()
