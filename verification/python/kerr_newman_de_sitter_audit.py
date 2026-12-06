"""Independent audit of the Kerr-Newman-de Sitter sample (proof section of the paper).

Recomputes Christoffel symbols, Ricci, B and its first two covariant derivatives with exact truncated power series
in polynomial rings (no symbolic simplification of the metric functions), and checks that the tables give exactly
the coefficients of kerr_newman_de_sitter_sample.json. Also checks that the symmetrised differentiated divergence
has zero trace (double contraction) but a non-zero (1,1) entry, i.e. only the double contraction is exact.
Legacy name in the working tree: audit_codex_formule/verifica_kn_ds.py (Codex).
"""
import itertools
import json
from pathlib import Path
import sympy as S
from sympy.polys.rings import ring
from sympy import QQ
from boundary_flux_c7_c8 import a,b,c,B,jet1,jet2,reference
import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'lib'))
from degua_results import Recorder, data_dir  # noqa: E402
rec = Recorder('kerr_newman_de_sitter_audit')

R,dr,dx = ring('dr,dx', QQ)
zero = R.zero
ids = range(3)
expected = json.loads((data_dir()/"kerr_newman_de_sitter_sample.json").read_text())

def truncate(poly,degree):
    return R.from_dict({exp:coef for exp,coef in R(poly).items() if sum(exp)<=degree})

def divide(numerator,denominator,degree=4):
    constant = denominator.get((0,0))
    tail = -(denominator-constant)/constant
    power = R.one
    inverse = R.one
    for _ in range(degree):
        power = truncate(power*tail,degree)
        inverse += power
    return truncate(numerator*inverse/constant,degree)

def diff(poly,index):
    return poly.diff((dr,dx)[index]) if index<2 else zero

r = 10+dr
x = QQ(3,5)+dx
spin = QQ(1,2)
charge = QQ(1,3)
lam = QQ(1,1000)
sigma = r*r+spin**2*x*x
xi = 1+lam*spin**2/3
radial = (r*r+spin**2)*(1-lam*r*r/3)-2*r+charge**2
polar = 1+lam*spin**2*x*x/3
angular = polar*(r*r+spin**2)**2-spin**2*radial*(1-x*x)
numerators = (sigma,sigma,(1-x*x)*angular)
denominators = (radial,(1-x*x)*polar,sigma*xi**2)
h = [divide(n,d) for n,d in zip(numerators,denominators)]
inv = [divide(d,n) for n,d in zip(numerators,denominators)]
gamma = {}
for i,j,k in itertools.product(ids,repeat=3):
    lower = ((diff(h[i],j) if i==k else zero)
             +(diff(h[i],k) if i==j else zero)
             -(diff(h[j],i) if j==k else zero))
    gamma[i,j,k] = truncate(inv[i]*lower/2,3)
ric = {}
for i,j in itertools.product(ids,repeat=2):
    ric[i,j] = truncate(sum((
        diff(gamma[k,i,j],k)-diff(gamma[k,i,k],j)+sum((
        gamma[k,k,l]*gamma[l,i,j]-gamma[k,j,l]*gamma[l,i,k]
        for l in ids),zero) for k in ids),zero),2)
scal = truncate(sum((inv[i]*ric[i,i] for i in ids),zero),2)
bc = {(i,j):truncate((scal*h[i]/2 if i==j else zero)-ric[i,j],2)
      for i,j in itertools.product(ids,repeat=2)}
first = {(m,i,j):truncate(diff(bc[i,j],m)-sum((
    gamma[l,m,i]*bc[l,j]+gamma[l,m,j]*bc[i,l] for l in ids),zero),1)
         for m,i,j in itertools.product(ids,repeat=3)}
def second(n,m,i,j):
    return diff(first[m,i,j],n)-sum((
        gamma[l,n,m]*first[l,i,j]+gamma[l,n,i]*first[m,l,j]
        +gamma[l,n,j]*first[m,i,l] for l in ids),zero)
def point(poly):
    return S.Rational(poly.get((0,0),QQ.zero))
frame = [sgn/S.sqrt(point(g)) for sgn,g in zip((1,-1,1),h)]
lookup = {a:1,b:2,c:3}
for i,j in itertools.combinations_with_replacement(ids,2):
    lookup[B[i,j]] = point(bc[i,j])*frame[i]*frame[j]
    bmatch = S.simplify(lookup[B[i,j]]-S.sympify(expected["B"][i][j]))==0
    rec.check(f"knds.audit_B_{i+1}{j+1}", "proof section (KNdS sample)", "exact-sample", bmatch, "")
    for m in ids:
        lookup[jet1(m,i,j)] = point(first[m,i,j])*frame[m]*frame[i]*frame[j]
    for n,m in itertools.combinations_with_replacement(ids,2):
        lookup[jet2(n,m,i,j)] = (
            point(second(n,m,i,j)+second(m,n,i,j))/2
            *frame[n]*frame[m]*frame[i]*frame[j])
for name in ("C6","C7","C8"):
    ok = S.simplify(reference[name].xreplace(lookup)-S.sympify(expected["coefficients_exact"][name]))==0
    rec.check(f"knds.audit_{name}", "proof section (KNdS sample)", "exact-sample", ok, "")
contracted = S.Matrix(3,3,lambda n,j:S.simplify(sum(
    lookup[jet2(n,m,m,j)] for m in ids)))
rec.check("knds.audit_only_double_contraction_exact", "Section 1 (commutator term)", "exact-sample",
          contracted.trace()==0 and contracted[0,0]!=0, contracted)
rec.finish()
