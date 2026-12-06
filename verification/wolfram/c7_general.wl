(* General order-seven coefficient C7 (Theorem thm:main (ii)) for a symbolic first jet of curvature.
   P[m,i,j] = (nabla_m B)_{ij}, symmetric in (i,j). Two methods:
   (1) Karcher barycentre with the quartic displacement from E5 = -(1/12)(nabla_{x+v} R)(x,v,x,v);
   (2) geodesic boundaries: metric term from h3 plus the first variation through the cubic deformation
       of each edge (fixed-endpoint geodesic equation).
   Checks: the two methods agree identically; C7 is divisible by a b c; on the Schwarzschild static slice
   C7 = kappa a b^2 c^2 (b^2 + c^2)/10 with kappa = M sqrt(1-2M/r)/r^4 (spatial-slices remark).
   Negative control: dropping the boundary term of method (2) must break the agreement.
   Legacy name in the working tree: ordine7_generale_wolfram.wl, ordine7_schwarzschild_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

sym[m_,i_,j_]:=If[i<=j,P[m,i,j],P[m,j,i]];
db=Table[sym[m,i,j],{m,3},{i,3},{j,3}];
xx={x1,x2,x3};basis=IdentityMatrix[3];

(* Method 1: Karcher barycentre with the quartic displacement *)
energy5[x_,v_]:=-Sum[(x[[m]]+v[[m]])Cross[x,v].db[[m]].Cross[x,v],{m,3}]/12;
grad5[v_]:=Table[D[energy5[xx,v],xx[[i]]],{i,3}];
faceK[vv_]:=Module[{weights={1-s-t,s,t},z,edges,gram,disp,dg,tr,avg},
z=weights.vv;edges={vv[[2]]-vv[[1]],vv[[3]]-vv[[1]]};
gram=Table[edges[[i]].edges[[j]],{i,2},{j,2}];
disp=Expand[-Sum[weights[[j]]grad5[vv[[j]]],{j,3}]/2/.Thread[xx->z]];
dg=Table[edges[[i]].D[disp,{s,t}[[j]]]+edges[[j]].D[disp,{s,t}[[i]]]-
Sum[z[[m]]Cross[edges[[i]],z].db[[m]].Cross[edges[[j]],z],{m,3}]/6,{i,2},{j,2}];
tr=Together[Tr[Inverse[gram].dg]];
avg=2 Integrate[Expand[tr],{s,0,1},{t,0,1-s},GenerateConditions->False];
Expand[Det[gram] avg/4]];

(* Method 2: geodesic boundaries (first variation of the area through the edge deformation) *)
h3=Table[Expand[-Sum[xx[[m]]Cross[basis[[i]],xx].db[[m]].Cross[basis[[j]],xx],{m,3}]/6],{i,3},{j,3}];
gam2=Table[Expand[(D[h3[[i,j]],xx[[k]]]+D[h3[[i,k]],xx[[j]]]-D[h3[[j,k]],xx[[i]]])/2],{i,3},{j,3},{k,3}];
edgeMean[v_,w_]:=Module[{d=w-v,z,acc},z=v+tt d;
acc=Table[Expand[Sum[gam2[[i,j,k]]d[[j]]d[[k]],{j,3},{k,3}]/.Thread[xx->z]],{i,3}];
Integrate[Expand[tt(1-tt)acc/2],{tt,0,1}]];
faceB[vv_]:=Module[{edges,gram,n,z,metric,trace,metricTerm,boundaryTerm},
edges={vv[[2]]-vv[[1]],vv[[3]]-vv[[1]]};
gram=Table[edges[[i]].edges[[j]],{i,2},{j,2}];n=Cross@@edges;
z=(1-s-t)vv[[1]]+s vv[[2]]+t vv[[3]];
metric=Table[edges[[i]].(h3/.Thread[xx->z]).edges[[j]],{i,2},{j,2}];
trace=Together[Tr[Inverse[gram].metric]];
metricTerm=Det[gram]/4*2 Integrate[Expand[trace],{s,0,1},{t,0,1-s},GenerateConditions->False];
boundaryTerm=n.Total[Table[Cross[edgeMean[vv[[i]],vv[[Mod[i,3]+1]]],vv[[Mod[i,3]+1]]-vv[[i]]],{i,3}]];
Expand[metricTerm+boundaryTerm]];

o={0,0,0};v1={a,0,0};v2={0,b,0};v3={0,0,c};
facesK=faceK/@{{v1,v2,v3},{o,v2,v3},{o,v3,v1},{o,v1,v2}};
facesB=faceB/@{{v1,v2,v3},{o,v2,v3},{o,v3,v1},{o,v1,v2}};
d7K=Expand[First[facesK]-Total[Rest[facesK]]];
d7B=Expand[First[facesB]-Total[Rest[facesB]]];

(* contracted Bianchi identity: eliminate P[1,1,j] through sum_m P[m,m,j] = 0 *)
bianchi={P[1,1,1]->-P[2,1,2]-P[3,1,3],P[1,1,2]->-P[2,2,2]-P[3,2,3],P[1,1,3]->-P[2,2,3]-P[3,3,3]};
vars=Union[Cases[d7K,_P,Infinity]];
d7red=Expand[d7K/.bianchi];
coef=Select[{#,Factor[Coefficient[d7red,#]]}&/@Union[Cases[d7red,_P,Infinity]],#[[2]]=!=0&];

(* Schwarzschild static slice, e1 radially outward: nabla B = kappa * schw, kappa = M sqrt(1-2M/r)/r^4 *)
schw={{{-6,0,0},{0,3,0},{0,0,3}},{{0,3,0},{3,0,0},{0,0,0}},{{0,0,3},{0,0,0},{3,0,0}}};
schwRule=Flatten@Table[P[m,i,j]->kappa schw[[m,i,j]],{m,3},{i,3},{j,i,3}];


DeguaCheck["c7.karcher_equals_geodesic_boundary", "thm:main (ii)", "exact", Simplify[d7K - d7B] === 0, Simplify[d7K - d7B]];
DeguaCheck["c7.divisible_by_abc", "thm:main (ii)", "exact", PolynomialQ[Together[d7K/(a b c)], {a, b, c}], ""];
schwC7 = Factor[d7K /. schwRule];
DeguaCheck["c7.schwarzschild_radial_frame", "spatial-slices remark", "exact",
  Simplify[schwC7 - kappa a b^2 c^2 (b^2 + c^2)/10] === 0, schwC7];
(* negative control: method (2) without the boundary (edge-deformation) term *)
faceNoBoundary[vv_] := Module[{edges, gram, z, metric, trace},
  edges = {vv[[2]] - vv[[1]], vv[[3]] - vv[[1]]};
  gram = Table[edges[[i]] . edges[[j]], {i, 2}, {j, 2}];
  z = (1 - s - t) vv[[1]] + s vv[[2]] + t vv[[3]];
  metric = Table[edges[[i]] . (h3 /. Thread[xx -> z]) . edges[[j]], {i, 2}, {j, 2}];
  trace = Together[Tr[Inverse[gram] . metric]];
  Expand[Det[gram]/4*2 Integrate[Expand[trace], {s, 0, 1}, {t, 0, 1 - s}, GenerateConditions -> False]]];
facesNB = faceNoBoundary /@ {{v1, v2, v3}, {o, v2, v3}, {o, v3, v1}, {o, v1, v2}};
d7NB = Expand[First[facesNB] - Total[Rest[facesNB]]];
DeguaCheck["c7.without_boundary_term_rejected", "negative control", "exact", Simplify[d7K - d7NB] =!= 0, ""];

DeguaFinish["c7_general"];
