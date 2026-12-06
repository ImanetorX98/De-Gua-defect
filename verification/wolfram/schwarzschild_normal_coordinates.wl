(* Independent check of the normal-coordinate jet (Lemma lem:jet) on the Schwarzschild static slice.
   No tensor identity is used: the exponential map at p = (r = 1, theta = pi/2, phi = 0) is built as the Taylor
   series of the geodesic, the metric is pulled back to normal coordinates and compared with
   I + h2 + h3 + h4 of Lemma lem:jet (h2 = -Q0/3, h3 = -Q1/6, h4 = 2 Q0^2/45 - Q2/20). Units r(p) = 1, m = M/r.
   This also validates the Schwarzschild first jet nabla B = m sqrt(1-2m) * schw used for C7.
   Legacy name in the working tree: rnc_diretto_schwarzschild_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

y={r,th,ph};f=1-2m/r;g=DiagonalMatrix[{1/f,r^2,r^2 Sin[th]^2}];gi=Inverse[g];
gam=Table[Simplify[Sum[gi[[i,l]](D[g[[l,j]],y[[k]]]+D[g[[l,k]],y[[j]]]-D[g[[j,k]],y[[l]]])/2,{l,3}]],{i,3},{j,3},{k,3}];
y0={1,Pi/2,0};
frame=DiagonalMatrix[{Sqrt[1-2m],1,1}]; (* e1 = sqrt(f) d_r, e2 = d_theta, e3 = d_phi at p *)
xi={x1,x2,x3};
ord=5;
(* geodesic gamma(t) = y0 + sum c_k t^k with c1 = frame.xi, solved order by order *)
cs=Table[0,{ord}];cs[[1]]=frame.xi;
Do[
 Module[{gamT,vel,acc,ser},
  gamT=y0+Sum[cs[[k]]t^k,{k,ord}];vel=D[gamT,t];
  acc=-Table[Sum[(gam[[i,j,k]]/.Thread[y->gamT])vel[[j]]vel[[k]],{j,3},{k,3}],{i,3}];
  ser=Normal[Series[acc,{t,0,n-2}]];
  cs[[n]]=Expand[Coefficient[ser,t,n-2]/(n(n-1))]],
{n,2,ord}];
ymap=y0+Total[cs];
jac=Table[D[ymap[[i]],xi[[j]]],{i,3},{j,3}];
gr=Transpose[jac].(g/.Thread[y->ymap]).jac;
grSer=Normal[Series[gr/.Thread[xi->eps xi],{eps,0,4}]];
hdir[k_]:=Expand[Coefficient[grSer,eps,k]];

(* tensor formulas of Lemma lem:jet as used by the expansion scripts *)
xx=xi;ee=IdentityMatrix[3];nn={1,0,0};ff=1-2m;bb=m DiagonalMatrix[{2,-1,-1}];
u=x1;v2=xx.xx;ww=xx-u nn;
qdd=(15m ff-3m^2)u^2-3m ff v2;
nsecond=(m-2ff)u xx+((3ff-m)u^2-ff v2)nn;
bdd=Expand[qdd(3Outer[Times,nn,nn]-IdentityMatrix[3])-18m ff u(Outer[Times,ww,nn]+Outer[Times,nn,ww])+3m(Outer[Times,nsecond,nn]+Outer[Times,nn,nsecond]+2ff Outer[Times,ww,ww])];
qq=Table[Cross[ee[[i]],xx].bb.Cross[ee[[j]],xx],{i,3},{j,3}];
h2=-qq/3;
h4=Table[Expand[2(qq.qq)[[i,j]]/45-Cross[ee[[i]],xx].bdd.Cross[ee[[j]],xx]/20],{i,3},{j,3}];
db=m Sqrt[1-2m]{{{-6,0,0},{0,3,0},{0,0,3}},{{0,3,0},{3,0,0},{0,0,0}},{{0,0,3},{0,0,0},{3,0,0}}};
h3=Table[Expand[-Sum[xx[[k]]Cross[ee[[i]],xx].db[[k]].Cross[ee[[j]],xx],{k,3}]/6],{i,3},{j,3}];

chk[a_, b_] := Simplify[a - b, Assumptions -> 0 < m < 1/2] === Table[0, {3}, {3}];
DeguaCheck["jet.order0_identity", "lem:jet", "exact", chk[hdir[0], IdentityMatrix[3]], ""];
DeguaCheck["jet.order1_vanishes", "lem:jet", "exact", chk[hdir[1], 0 IdentityMatrix[3]], ""];
DeguaCheck["jet.h2", "lem:jet", "exact", chk[hdir[2], h2], ""];
DeguaCheck["jet.h3", "lem:jet", "exact", chk[hdir[3], h3], ""];
DeguaCheck["jet.h4", "lem:jet", "exact", chk[hdir[4], h4], ""];
DeguaCheck["jet.wrong_h4_coefficient_rejected", "negative control", "exact", ! chk[hdir[4], h4 + Table[Expand[(qq . qq)[[i, j]]/45], {i, 3}, {j, 3}]], ""];
DeguaFinish["schwarzschild_normal_coordinates"];
