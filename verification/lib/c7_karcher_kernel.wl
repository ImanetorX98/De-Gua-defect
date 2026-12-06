(* Shared kernel: the order-seven coefficient of the de Gua defect for a symbolic first jet of curvature.
   P[m,i,j] = (nabla_m B)_{ij} at p, with i <= j (B symmetric). Edges a e1, b e2, c e3 in normal coordinates.
   Karcher method: the fifth-degree term of the squared distance, E5(x,v) = -(1/12) (nabla_{x+v} R)(x,v,x,v),
   gives the quartic displacement of the barycentre; together with the cubic metric term h3 it gives the
   order-seven area correction of each face. Defines d7K = Delta_7 (opposite face minus incident faces).
   Used by c7_general.wl, c7_invariant_form.wl and c7_vanishing_kernel.wl.
   Legacy name in the working tree: ordine7_generale_nucleo.wl (code unchanged apart from this header). *)
sym[m_,i_,j_]:=If[i<=j,P[m,i,j],P[m,j,i]];
db=Table[sym[m,i,j],{m,3},{i,3},{j,3}];
xx={x1,x2,x3};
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
Expand[Together[Det[gram] avg/4]]];
Module[{o={0,0,0},v1={a,0,0},v2={0,b,0},v3={0,0,c},fs},
fs=faceK/@{{v1,v2,v3},{o,v2,v3},{o,v3,v1},{o,v1,v2}};
d7K=Expand[First[fs]-Total[Rest[fs]]]];
