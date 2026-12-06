"""Independent LTB cross-check via warped-product geometry and the universal coefficient tables.

The radial-frame jets of a spherically symmetric slice are written in closed form from the warped-product structure
(B = T h + (U - T) n n, with U = Kperp, T = Krad and their radial derivatives), inserted into the tables of
Theorem thm:main, and compared with the closed forms used in the paper and with the coefficients extracted from
Christoffel symbols by wolfram/ltb_coefficients.wl. Also checks the physical identities of Proposition prop:dust
(Hamiltonian constraint, trace-free Gauss equation, anisotropy, divergence of the electric Weyl part, Codazzi).
Legacy name in the working tree: LTB/verifica_audit_codex.py (Codex). The comparison with a historical export of the
linear C8 sector is not ported: compare_pipelines.wl now performs it for arbitrary edges.
"""
import itertools
import json
from pathlib import Path

import sympy as S
from sympy.parsing.mathematica import parse_mathematica

import re
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, data_dir  # noqa: E402
rec = Recorder("ltb_crosscheck")
P, K = S.Function("P"), S.Function("K")
table = {key: S.sympify(value, locals={"P": P, "K": K})
         for key, value in json.loads((data_dir() / "formulas.json").read_text()).items()}
a, b, c = S.symbols("a b c")
U, T, Us, Ts, Uss, Tss, k, ks = S.symbols("U T Us Ts Uss Tss k ks")
legs_equal = {a: 1, b: 1, c: 1}
B = S.diag(U, T, T)
d = U - T
unit = S.Matrix([1, 0, 0])
xyz = S.symbols("x y z")
v = S.Matrix(xyz)
u = xyz[0]
vp = v-u*unit
n1 = k*vp
u1 = k*vp.dot(vp)
n2 = ks*u*vp-k*u1*unit-k*u*n1
projector = unit*unit.T
projector1 = n1*unit.T+unit*n1.T
projector2 = n2*unit.T+2*n1*n1.T+unit*n2.T
B1 = Ts*u*S.eye(3)+(Us-Ts)*u*projector+d*projector1
B2 = ((Tss*u**2+Ts*u1)*S.eye(3)
      +((Uss-Tss)*u**2+(Us-Ts)*u1)*projector
      +2*(Us-Ts)*u*projector1+d*projector2)
indices = range(3)
pairs = list(itertools.combinations_with_replacement(indices, 2))
lookup = {}
jet2 = {}
for i,j in pairs:
    lookup[S.Symbol(f"b{i+1}{j+1}")] = B[i,j]
    for m in indices:
        lookup[P(m+1,i+1,j+1)] = B1[i,j].diff(xyz[m])
    for m,n in pairs:
        value = S.expand(B2[i,j].diff(xyz[m],xyz[n])/2)
        lookup[K(m+1,n+1,i+1,j+1)] = value
        jet2[m,n,i,j] = value

def check(label, residue):
    slug = re.sub(r"[^a-z0-9]+", "_", label.lower()).strip("_")
    rec.check("ltbx." + slug, "prop:radial / prop:dust", "exact", S.simplify(residue) == 0, residue)

bianchi = {Us:-2*k*d, Uss:-2*ks*d+2*k*(2*k*d+Ts)}
for j in indices:
    check(f"div B [{j+1}]", sum(B1[m,j].diff(xyz[m]) for m in indices).subs(bianchi))
omega = 0
def get(m,n,i,j):
    return jet2[tuple(sorted((m,n)))+tuple(sorted((i,j)))]

for i,j in itertools.combinations(indices,2):
    l = 3-i-j
    omega += (2*(get(i,i,i,j)+get(j,j,i,j)+7*get(l,l,i,j))
              -4*(get(i,j,i,i)+get(i,j,j,j))-get(i,j,l,l)
              +4*(get(i,j,i,l)+get(i,j,j,l)))
check("Omega8", omega)
check("double contraction", sum(get(i,j,i,j) for i,j in itertools.product(indices,repeat=2)).subs(bianchi))
scalar = 2*(U+2*T)
lap = 2*(Uss+2*Tss+2*k*(Us+2*Ts))
c6 = -a*a*b*b*c*c*scalar/48
c7 = a*b*b*c*c*((a*a+2*b*b+2*c*c)*k*d-a*a*Ts)/60
c7_aniso = a*b*b*c*c*((3*a*a+2*b*b+2*c*c)*k*d+a*a*(Us-Ts))/60
c8 = -(65*(U*U+2*T*T)+610*(2*U*T+T*T))/25920-lap/1440
check("C6 table", table["C6"].xreplace(lookup)-c6)
check("C7 table arbitrary ratios", (table["C7"].xreplace(lookup)-c7).subs(bianchi))
check("C7 anisotropy form", (c7-c7_aniso).subs(bianchi))
check("C8 table equal edges", (table["C8"].subs(legs_equal).xreplace(lookup)-c8).subs(bianchi))

r, mass, scale, curvature = S.symbols("r mass scale curvature", positive=True)
radius = S.Function("RR")(r)
energy = S.Function("EE")(r)
ds = lambda expr: S.sqrt(1+2*energy)*expr.diff(r)/radius.diff(r)
kp = -2*energy/radius**2
kr = -energy.diff(r)/(radius*radius.diff(r))
sphere_k = S.sqrt(1+2*energy)/radius
geometry = {U:kp,T:kr,Us:ds(kp),Ts:ds(kr),Uss:ds(ds(kp)),
            Tss:ds(ds(kr)),k:sphere_k,ks:ds(sphere_k)}
check("reduced Bianchi in coordinates", (Us+2*k*d).xreplace(geometry))

stored = json.loads((data_dir() / "ltb_coefficients.json").read_text())
def read_wl(value):
    import re
    value = re.sub(r"Derivative\[(\d+)\]\[(EE|RR)\]\[r\]",
                   lambda m:f"D{m[2]}{m[1]}", value)
    expr = parse_mathematica(value)
    substitutions = {S.Symbol("r"):r, S.Symbol("al"):a,S.Symbol("be"):b,S.Symbol("ga"):c}
    for f in (radius,energy):
        substitutions[S.Function(f.func.__name__)(S.Symbol("r"))] = f
        for i in range(1,4):
            substitutions[S.Symbol(f"D{f.func.__name__}{i}")] = f.diff(r,i)
    return expr.xreplace(substitutions)
for name,expr in (("C6",c6),("C7",c7),("C8_equal_edges",c8)):
    check(name+" vs Wolfram extraction",expr.xreplace(geometry)-read_wl(stored[name]))

checks = [
    ("Schwarzschild",r,-mass/r,(0,mass*S.sqrt(1-2*mass/r)*a*b*b*c*c*(b*b+c*c)/(10*r**4),
                                  mass**2/(18*r**6))),
    ("FLRW",scale*r,-curvature*r*r/2,(-curvature*a*a*b*b*c*c/(8*scale**2),0,
                                     -5*curvature**2/(64*scale**4))),
    ("E=0",radius,0,(0,0,0)),
]
for name,rad,en,targets in checks:
    for i,(expr,target) in enumerate(zip((c6,c7,c8),targets),6):
        check(f"{name} C{i}", expr.xreplace(geometry).subs({radius:rad,energy:en}).doit()-target)

# Use V^2 and VV' only, with no choice of the square-root branch.
M = S.Function("M")(r)
rho = M.diff(r)/(4*S.pi*radius**2*radius.diff(r))
V, Vr = S.symbols("V Vr")
speed2 = 2*energy+2*M/radius
products = {V**2:speed2, V*Vr:speed2.diff(r)/2}
H1, H2 = Vr/radius.diff(r), V/radius
theta, shear = H1+2*H2, (H1-H2)/3
weyl = -2*(M/radius**3-4*S.pi*rho/3)
check("Hamiltonian constraint", 2*(kp+2*kr)-(16*S.pi*rho+S.expand(
    -2*theta**2/3+6*shear**2).subs(products)))
check("trace-free radial Gauss equation", 2*(kr-kp)/3-weyl-S.expand(
    -2*theta*shear/3+2*shear**2).subs(products))
check("physical anisotropy", kp-kr+3*weyl/2-S.expand(
    theta*shear-3*shear**2).subs(products))
check("divergence of electric Weyl", ds(weyl)+3*sphere_k*weyl-8*S.pi*ds(rho)/3)
Vfield = S.Function("V")(r)
H1, H2 = Vfield.diff(r)/radius.diff(r), Vfield/radius
theta, shear = H1+2*H2, (H1-H2)/3
check("Codazzi off shell", ds(2*shear)+6*sphere_k*shear-2*ds(theta)/3)

mass0, contrast = S.symbols("m0 eta", positive=True)
profile = mass0*r**3*(1+contrast*r**2)
density = rho.subs({M:profile,radius:r}).doit()
check("parabolic example density gradient", density.diff(r)-5*mass0*contrast*r/(2*S.pi))
rec.finish()
