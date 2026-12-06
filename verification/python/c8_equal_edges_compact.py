"""Equal-edge compact form of C8 (Theorem thm:main (iii)): C8 = Q(B) - Delta_g Scal / 1440 + Omega_8.

The quadratic sector must equal Q(B) exactly; the second-jet sector must equal -Delta Scal/1440 + Omega_8 up to a
multiple of the double contraction sum K_{mn|mn}, which vanishes exactly (Section 1 of the paper).
Negative control: Q(B) with -64 instead of -65 is rejected.
Legacy name in the working tree: formule_generali/verifica_forma_compatta_uguali.py (Codex).
"""
import json
import sys
from pathlib import Path

import sympy as S

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, data_dir  # noqa: E402

rec = Recorder("c8_equal_edges_compact")
d = json.loads((data_dir() / "formulas.json").read_text())
a, b, c = S.symbols("a b c")
K = S.Function("K")
bs = S.symbols("b11 b22 b33 b12 b13 b23")
diag = bs[:3]
off = (bs[5], bs[4], bs[3])
eq = {a: 1, b: 1, c: 1}


def q_of_b(c_dd):
    return (c_dd * sum(v * v for v in diag) - 610 * sum(diag[i] * diag[j] for i in range(3) for j in range(i + 1, 3))
            + 156 * sum(v * v for v in off) + 1160 * sum(off[i] * off[j] for i in range(3) for j in range(i + 1, 3))
            + 628 * sum(diag) * sum(off) + 1248 * sum(diag[i] * off[i] for i in range(3))) / 25920


kc = lambda m, n, i, j: K(*sorted((m, n)), *sorted((i, j)))
omega = 0
for i in range(1, 4):
    for j in range(i + 1, 4):
        k = 6 - i - j
        omega += (2 * (kc(i, i, i, j) + kc(j, j, i, j) + 7 * kc(k, k, i, j)) - 4 * (kc(i, j, i, i) + kc(i, j, j, j))
                  - kc(i, j, k, k) + 4 * (kc(i, j, i, k) + kc(i, j, j, k))) / 720
lap = 2 * sum(kc(i, i, j, j) for i in range(1, 4) for j in range(1, 4))
div2 = sum(kc(i, i, i, i) for i in range(1, 4)) + 2 * sum(kc(i, j, i, j) for i in range(1, 4) for j in range(i + 1, 4))
quadratic = S.sympify(d["C8quadratic"]).subs(eq)
linear = S.sympify(d["C8linear"], locals={"K": K}).subs(eq)
qc = S.factor(quadratic - q_of_b(-65))
lc = S.factor(linear + lap / 1440 - omega - div2 / 1440)
rec.check("c8.equal_edges_quadratic_Q", "thm:main (iii)", "exact", qc == 0, qc)
rec.check("c8.equal_edges_linear_laplacian_omega", "thm:main (iii)", "exact", lc == 0, lc)
rec.check("c8.wrong_Q_rejected", "negative control", "exact", S.factor(quadratic - q_of_b(-64)) != 0, "")
rec.finish()
