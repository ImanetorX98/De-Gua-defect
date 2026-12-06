"""Kerr-Newman-de Sitter sample: curvature jets at an off-equator point of the spatial slice and the predicted
C6, C7, C8 (proof section of the paper: "an off-equator Kerr-Newman-de Sitter sample").

Parameters M = 1, j = 1/2, Q = 1/3, Lambda = 1/1000, r = 10, cos(theta) = 3/5; edge ratios 1 : 2 : 3. The jets B, P, K
are extracted from coordinate expressions of the slice metric, rotated to the orthonormal edge frame, and inserted
into the tables. Writes <data>/kerr_newman_de_sitter_sample.json with the jets (also in Wolfram syntax, for
kerr_newman_de_sitter_karcher.wl) and the exact predicted coefficients.
Check: the double contraction sum K_{ik|ik} vanishes exactly, as it must.
Legacy name in the working tree: formule_generali/esempio_kn_ds.py (Codex).
"""
import sys,json
import sympy as S
from sympy.printing.mathematica import mathematica_code
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'lib'))
from degua_results import Recorder, data_dir  # noqa: E402
rec = Recorder('kerr_newman_de_sitter_sample')
out = data_dir()
r,x,z=S.symbols('r x z'); coords=(r,x,z)
M=S.Integer(1);j=S.Rational(1,2);Q=S.Rational(1,3);Lam=S.Rational(1,1000)
Xi=1+Lam*j*j/3;Sig=r*r+j*j*x*x;Dr=(r*r+j*j)*(1-Lam*r*r/3)-2*M*r+Q*Q;Dt=1+Lam*j*j*x*x/3
AA=Dt*(r*r+j*j)**2-j*j*Dr*(1-x*x)
E=Sig/Dr;F=Sig/((1-x*x)*Dt);G=(1-x*x)*AA/(Sig*Xi**2)
metrics=(E,F,G);p0={r:S.Integer(10),x:S.Rational(3,5),z:S.Integer(0)}
ev=lambda e:S.cancel(e.subs(p0))
Er,Ex=S.diff(E,r),S.diff(E,x);Fr,Fx=S.diff(F,r),S.diff(F,x);Gr,Gx=S.diff(G,r),S.diff(G,x)
Kb=-(S.diff(F,r,2)-Fr*(Er/E+Fr/F)/2+S.diff(E,x,2)-Ex*(Ex/E+Fx/F)/2)/(2*E*F)
p=-(S.diff(G,x,2)/(2*G)-Gx**2/(4*G**2)+Fr*Gr/(4*E*G)-Fx*Gx/(4*F*G))/F
q=-(S.diff(G,r,2)/(2*G)-Gr**2/(4*G**2)-Er*Gr/(4*E*G)+Ex*Gx/(4*F*G))/E
mix=S.diff(G,r,x)/(2*G)-Gr*Gx/(4*G**2)-Ex*Gr/(4*E*G)-Fr*Gx/(4*F*G)
B=S.Matrix([[E*p,mix,0],[mix,F*q,0],[0,0,G*Kb]])
B0=[[ev(B[i,k]) for k in range(3)] for i in range(3)]
Bp=[[[ev(S.diff(B[i,k],coords[m])) for k in range(3)] for i in range(3)] for m in range(3)]
Bpp=[[[[ev(S.diff(B[i,k],coords[m],coords[n])) for k in range(3)] for i in range(3)] for m in range(3)] for n in range(3)]
print('coordinate jets evaluated',flush=True)
h0=[ev(v) for v in metrics]
def Gamma(a,b,c):
 return ((S.diff(metrics[a],coords[c]) if a==b else 0)+(S.diff(metrics[a],coords[b]) if a==c else 0)-(S.diff(metrics[b],coords[a]) if b==c else 0))/(2*metrics[a])
ga=[[[ev(Gamma(a,b,c)) for c in range(3)] for b in range(3)] for a in range(3)]
gad=[[[[ev(S.diff(Gamma(a,b,c),coords[n])) for c in range(3)] for b in range(3)] for a in range(3)] for n in range(3)]
T=[[[S.cancel(Bp[m][i][k]-sum(ga[l][m][i]*B0[l][k]+ga[l][m][k]*B0[i][l] for l in range(3))) for k in range(3)] for i in range(3)] for m in range(3)]
U=[[[[S.cancel(Bpp[n][m][i][k]-sum(gad[n][l][m][i]*B0[l][k]+ga[l][m][i]*Bp[n][l][k]+gad[n][l][m][k]*B0[i][l]+ga[l][m][k]*Bp[n][i][l]+ga[l][n][m]*T[l][i][k]+ga[l][n][i]*T[m][l][k]+ga[l][n][k]*T[m][i][l] for l in range(3))) for k in range(3)] for i in range(3)] for m in range(3)] for n in range(3)]
K=[[[[S.simplify((U[n][m][i][k]+U[m][n][i][k])/(2*S.sqrt(h0[n]*h0[m]*h0[i]*h0[k]))) for k in range(3)] for i in range(3)] for m in range(3)] for n in range(3)]
orient=[1,-1,1]  # use increasing theta, since x=cos(theta)
K=[[[[orient[n]*orient[m]*orient[i]*orient[k]*K[n][m][i][k] for k in range(3)] for i in range(3)] for m in range(3)] for n in range(3)]
Tframe=[[[S.simplify(orient[m]*orient[i]*orient[k]*T[m][i][k]/S.sqrt(h0[m]*h0[i]*h0[k])) for k in range(3)] for i in range(3)] for m in range(3)]
bb=S.Matrix(3,3,lambda i,k:S.simplify(orient[i]*orient[k]*B0[i][k]/S.sqrt(h0[i]*h0[k])))
y=S.symbols('x1 x2 x3')
bdd=S.Matrix(3,3,lambda i,k:S.expand(sum(y[n]*y[m]*K[n][m][i][k] for n in range(3) for m in range(3))))
print('generic-latitude jets extracted',flush=True)
exprs=json.loads((out/'formulas.json').read_text())
a,b,c=S.symbols('a b c');bs=S.symbols('b11 b22 b33 b12 b13 b23');PF=S.Function('P');KF=S.Function('K')
lookup=dict(zip(bs,[bb[0,0],bb[1,1],bb[2,2],bb[0,1],bb[0,2],bb[1,2]]));lookup.update({a:1,b:2,c:3})
lookup.update({PF(m+1,i+1,k+1):Tframe[m][i][k] for m in range(3) for i in range(3) for k in range(i,3)})
lookup.update({KF(n+1,m+1,i+1,k+1):K[n][m][i][k] for n in range(3) for m in range(n,3) for i in range(3) for k in range(i,3)})
vals={}
for name in ['C6','C7','C8']:
 ex=S.sympify(exprs[name],locals={'P':PF,'K':KF})
 vals[name]=S.simplify(ex.subs(lookup))
 print(name,S.N(vals[name],20),flush=True)
div2=S.simplify(sum(K[i][k][i][k] for i in range(3) for k in range(3)))
rec.check("knds.double_contraction_vanishes", "Section 1 (double contraction)", "exact-sample", div2 == 0, div2)
(out/'kerr_newman_de_sitter_sample.json').write_text(json.dumps({'parameters':{'M':'1','j':'1/2','Q':'1/3','Lambda':'1/1000','r':'10','cos_theta':'3/5','legs':['1','2','3']},
 'B':[[str(bb[i,k]) for k in range(3)] for i in range(3)],'double_divergence':str(div2),
 'coefficients_exact':{n:str(v) for n,v in vals.items()},'coefficients_numeric':{n:str(S.N(v,25)) for n,v in vals.items()},
 'wolfram':{'bb':mathematica_code(bb.tolist()),'bdd':mathematica_code(bdd.tolist()),'C8':mathematica_code(vals['C8'])}},indent=2))
written = json.loads((out/'kerr_newman_de_sitter_sample.json').read_text())
roundtrip = all(S.simplify(S.sympify(written['coefficients_exact'][n])-vals[n])==0 for n in vals)
rec.check("knds.sample_written", "proof section (KNdS sample)", "exact-sample", roundtrip, "file re-read: exact coefficients round-trip")
rec.finish()
