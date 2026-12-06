"""Independent check of C7 and C8 by the geodesic boundary flux (Theorem thm:main (ii), (iii)).

The area of each face is computed from the metric on the flat triangle plus the flux of the edge deformation, which
solves the fixed-endpoint geodesic equation through third order; no Karcher barycentre is used for the boundary.
C7 is compared with the table modulo the contracted Bianchi identity, and so is the SO(3) closed form (W, Y, w);
C8 is compared exactly in the quadratic sector (formal B) and in the second-jet sector (formal K).
Negative control: the C7 closed form with a wrong spin-1 weight is rejected.
Legacy name in the working tree: audit_codex_formule/verifica.py (Codex).
"""
import itertools
import json
import sys
from pathlib import Path
import sympy as S

a,b,c,x,y,z,s,t,u = S.symbols("a b c x y z s t u")
X = S.Matrix([x,y,z])
E = S.eye(3)
P,K = S.Function("P"),S.Function("K")
B = S.Matrix(3,3,lambda i,j: S.Symbol(f"b{min(i,j)+1}{max(i,j)+1}"))
pairs = list(itertools.combinations_with_replacement(range(3),2))
shapes = [S.zeros(3,1),a*E[:,0],b*E[:,1],c*E[:,2]]
faces = [(1,2,3),(0,2,3),(0,3,1),(0,1,2)]
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, data_dir  # noqa: E402
published = json.loads((data_dir() / "formulas.json").read_text())
reference = {k:S.sympify(v,locals={"P":P,"K":K}) for k,v in published.items()}

def expand(value):
    return value.applyfunc(S.expand) if isinstance(value,S.MatrixBase) else S.expand(value)

def at(value, point):
    return value.xreplace(dict(zip(X,point)))

def integral(value, *variables):
    if isinstance(value,S.MatrixBase):
        return value.applyfunc(lambda entry:integral(entry,*variables))
    terms = S.Poly(value,*variables).terms()
    if len(variables)==1:
        return S.Add(*(coef/S.Integer(i+1) for (i,),coef in terms))
    return S.Add(*(coef*S.factorial(i)*S.factorial(j)/S.factorial(i+j+2)
                   for (i,j),coef in terms))

def curvature(tensor):
    wedge = S.Matrix.hstack(*(E[:,i].cross(X) for i in range(3)))
    return expand(wedge.T*tensor*wedge)

def jet1(m,i,j):
    return P(m+1,min(i,j)+1,max(i,j)+1)

def jet2(m,n,i,j):
    return K(min(m,n)+1,max(m,n)+1,min(i,j)+1,max(i,j)+1)

def geometry(face, vertices):
    vv = [vertices[i] for i in face]
    weights = [1-s-t,s,t]
    point = sum((w*v for w,v in zip(weights,vv)),S.zeros(3,1))
    edges = point.jacobian([s,t])
    gram = edges.T*edges
    return vv,weights,point,edges,gram.adjugate(),S.expand(gram.det())

def c7_face(face):
    vv,weights,point,edges,adj,_ = geometry(face,shapes)
    def energy(v):
        cross = X.cross(v)
        jet = S.Matrix(3,3,lambda i,j:sum((X[m]+v[m])*jet1(m,i,j)
                                            for m in range(3)))
        return expand(-(cross.T*jet*cross)[0]/12)
    disp = expand(-sum((w*at(S.Matrix([energy(v).diff(q) for q in X]),point)
                         for w,v in zip(weights,vv)),S.zeros(3,1))/2)
    jet = S.Matrix(3,3,lambda i,j:sum(X[m]*jet1(m,i,j) for m in range(3)))
    induced = edges.T*at(-curvature(jet)/6,point)*edges+edges.T*disp.jacobian([s,t])
    induced += disp.jacobian([s,t]).T*edges
    return integral(S.trace(adj*induced),s,t)/2

def defect(values):
    return values[0]-sum(values[1:])

def c7_closed():
    """SO(3) decomposition from Claude Code's separate closed formula."""
    ids = range(3)
    def sym(i,j,k):
        return sum(jet1(*v) for v in itertools.permutations((i,j,k)))/6
    trace = [sum(sym(i,i,k) for i in ids) for k in ids]
    leg = [a,b,c]
    n = [b*c,a*c,a*b]
    h = a*a+b*b+c*c
    d = [b*b-c*c,c*c-a*a,a*a-b*b]
    def remaining(i,j):
        return next(k for k in ids if k not in (i,j))
    def spin3_weight(i,j,k):
        if i==j==k:
            return -n[i]*(h-leg[i]**2)/150
        if len({i,j,k})==3:
            return (2*h**2-sum(q*q for q in n))/360
        repeated = i if i in (j,k) else j
        single = next(l for l in (i,j,k) if l!=repeated)
        other = remaining(repeated,single)
        return n[single]*(17*leg[repeated]**2+7*leg[other]**2)/3600
    def curl(i,j):
        return sum(S.LeviCivita(i,k,l)*jet1(k,l,j)
                   for k,l in itertools.product(ids,repeat=2))
    spin3 = sum(spin3_weight(i,j,k)*(sym(i,j,k)-
                    ((int(i==j))*trace[k]+int(i==k)*trace[j]+int(j==k)*trace[i])/5)
                for i,j,k in itertools.product(ids,repeat=3))
    spin2 = 0
    for i,j in itertools.product(ids,repeat=2):
        weight = d[i]*(4*h-leg[i]**2)/360 if i==j else (
            -n[remaining(i,j)]*d[remaining(i,j)]/720)
        spin2 += weight*(curl(i,j)+curl(j,i))/2
    spin1 = -sum(n[i]*(2*h+3*leg[i]**2)*sum(jet1(i,j,j) for j in ids)/600
                 for i in ids)
    return a*b*c*(spin3+spin2+spin1)

def c8(vertices, bmat, second):
    q = curvature(bmat)
    h2 = -q/3
    h4 = expand(2*q*q/45-curvature(second)/20)
    def lower(metric,i,j,k):
        return (metric[i,j].diff(X[k])+metric[i,k].diff(X[j])
                -metric[j,k].diff(X[i]))/2
    g1 = {(i,j,k):lower(h2,i,j,k) for i,j,k in itertools.product(range(3),repeat=3)}
    g3 = {(i,j,k):expand(lower(h4,i,j,k)-sum(h2[i,l]*g1[l,j,k] for l in range(3)))
          for i,j,k in g1}
    def accel(g,d,e):
        return S.Matrix([sum(g[i,j,k]*d[j]*e[k] for j,k in itertools.product(range(3),repeat=2))
                         for i in range(3)])
    def flux(v,w):
        d = w-v
        point = v+u*d
        acc1 = accel(g1,d,d)
        coefficients = [S.Poly(p,u) for p in expand(at(acc1,point))]
        eta = S.Matrix([sum(coef*(u-u**(i+2))/((i+1)*(i+2))
                             for (i,),coef in poly.terms()) for poly in coefficients])
        derivative = expand(acc1.jacobian(X))
        mixed = S.Matrix.hstack(*(accel(g1,d,E[:,j]) for j in range(3)))
        acc3 = expand(at(accel(g3,d,d),point)+at(derivative,point)*eta
                      +2*at(mixed,point)*eta.diff(u))
        return integral(u*(1-u)*acc3/2,u).cross(d)
    # Radial edges are straight in normal coordinates.
    edges_flux = {(i,j):flux(vertices[i],vertices[j])
                  for i,j in itertools.combinations(range(1,4),2)}
    def face_value(face):
        vv,weights,point,edges,adj,det = geometry(face,vertices)
        disp = expand(-sum((w*v.cross(bmat*v.cross(point))/3 for w,v in zip(weights,vv)),
                           S.zeros(3,1)))
        jac = disp.jacobian([s,t])
        g2 = expand(edges.T*at(h2,point)*edges + edges.T*jac + jac.T*edges)
        metric4 = at(h4,point)+sum((disp[i]*at(h2.diff(X[i]),point) for i in range(3)),
                                  S.zeros(3))
        mixed = jac.T*at(h2,point)*edges
        g4 = expand(edges.T*metric4*edges+mixed+mixed.T+jac.T*jac)
        tr2 = expand(S.trace(adj*g2))
        bulk = (integral(S.trace(adj*g4)+g2.det(),s,t)/2
                +(2*integral(tr2,s,t)**2-integral(tr2**2,s,t))/(8*det))
        normal = edges[:,0].cross(edges[:,1])
        boundary = sum(((1 if i<j else -1)*normal.dot(edges_flux[tuple(sorted((i,j)))])
                        for i,j in zip(face,face[1:]+face[:1]) if i and j))
        return bulk+boundary
    return defect([face_value(face) for face in faces])


if __name__ == "__main__":
    rec = Recorder("boundary_flux_c7_c8")
    bianchi = {P(1, 1, j): -P(2, min(2, j), max(2, j)) - P(3, min(3, j), max(3, j)) for j in range(1, 4)}
    found = defect([c7_face(face) for face in faces])
    r = expand(expand(found - reference["C7"]).xreplace(bianchi))
    rec.check("flux.c7_matches_table", "thm:main (ii)", "exact", r == 0, r)
    r = expand(expand(c7_closed() - reference["C7"]).xreplace(bianchi))
    rec.check("flux.c7_closed_form_matches_table", "thm:main (ii)", "exact", r == 0, r)
    wrong = c7_closed() + a * b * c * sum(jet1(i, j, j) for i in range(3) for j in range(3)) / 1200
    rec.check("flux.wrong_closed_form_rejected", "negative control", "exact",
              expand(expand(wrong - reference["C7"]).xreplace(bianchi)) != 0, "")
    computed = c8(shapes, B, S.zeros(3))
    r = S.cancel(computed - reference["C8quadratic"])
    rec.check("flux.c8_quadratic_matches_table", "thm:main (iii)", "exact", r == 0, r)
    second = S.Matrix(3, 3, lambda i, j: sum(X[m] * X[n] * jet2(m, n, i, j) for m, n in itertools.product(range(3), repeat=2)))
    computed = c8(shapes, S.zeros(3), second)
    r = S.cancel(computed - reference["C8linear"])
    rec.check("flux.c8_linear_matches_table", "thm:main (iii)", "exact", r == 0, r)
    rec.finish()
