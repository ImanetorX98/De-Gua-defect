"""Structural checks of the universal coefficients (Theorem thm:main).

For C6, C7, C8 from <data>/formulas.json:
  - homogeneity: C_n is homogeneous of degree n in the edge lengths (a, b, c);
  - permutation symmetry: relabelling two edges together with the frame indices of B, P, K leaves C_n invariant
    (transpositions (12) and (23)).
Negative control: a coefficient with a deliberately wrong degree is rejected by the homogeneity test.
Legacy name in the working tree: formule_generali/verifica_struttura.py (Codex).
"""
import json
import sys
from pathlib import Path

import sympy as S

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, data_dir  # noqa: E402

rec = Recorder("structure_checks")
d = json.loads((data_dir() / "formulas.json").read_text())
a, b, c, u = S.symbols("a b c u")
P, K = S.Function("P"), S.Function("K")
bs = S.symbols("b11 b22 b33 b12 b13 b23")
bm = S.Matrix([[bs[0], bs[3], bs[4]], [bs[3], bs[1], bs[5]], [bs[4], bs[5], bs[2]]])
ex = {name: S.sympify(d[name], locals={"P": P, "K": K}) for name in ["C6", "C7", "C8"]}


def homogeneity_defect(e, n):
    return S.cancel(e.xreplace({a: u * a, b: u * b, c: u * c}) - u ** n * e)


def permutation_defect(e, perm):
    sig = lambda i: perm[i - 1]
    rule = dict(zip((a, b, c), [(a, b, c)[i - 1] for i in perm]))
    rule.update({bm[i, j]: bm[perm[i] - 1, perm[j] - 1] for i in range(3) for j in range(i, 3)})
    for z in e.atoms(S.Function):
        ids = list(map(int, z.args))
        if z.func == P:
            ii, jj = sorted(map(sig, ids[1:]))
            rule[z] = P(sig(ids[0]), ii, jj)
        elif z.func == K:
            mm, nn = sorted(map(sig, ids[:2]))
            ii, jj = sorted(map(sig, ids[2:]))
            rule[z] = K(mm, nn, ii, jj)
    return S.cancel(e.xreplace(rule) - e)


hom = {name: homogeneity_defect(e, int(name[1:])) for name, e in ex.items()}
rec.check("tables.homogeneity", "thm:main", "exact", all(v == 0 for v in hom.values()), hom)
perm = {f"{name}_{''.join(map(str, p))}": permutation_defect(e, p) for name, e in ex.items() for p in [(2, 1, 3), (1, 3, 2)]}
rec.check("tables.permutation_symmetry", "thm:main", "exact", all(v == 0 for v in perm.values()), perm)
rec.check("tables.wrong_degree_rejected", "negative control", "exact", homogeneity_defect(ex["C7"], 6) != 0, "")
rec.finish()
