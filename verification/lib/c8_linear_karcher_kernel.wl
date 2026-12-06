(* Shared kernel: linear (second-jet) sector of C8 computed by Claude Code's own Karcher pipeline, independent of
   the producer produce_c8_linear.wl. R(p) = 0, nabla R(p) = 0, symmetrised second jet K[m,n,i,j]; at linear order
   h2 = h3 = 0, delta3 = 0, and h4_ij = -(nabla_x nabla_x R)(e_i,x,e_j,x)/20. Defines d8lin.
   Legacy name in the working tree: ordine8_lineare_generale_wolfram.wl (code unchanged; the .mx dump is no longer used). *)
xx={x1,x2,x3};ee=IdentityMatrix[3];
sy[i_,j_]:=Sort[{i,j}];
Kc[m_,n_,i_,j_]:=K[Sequence@@sy[m,n],Sequence@@sy[i,j]];
bdd=Table[Sum[xx[[m]]xx[[n]]Kc[m,n,i,j],{m,3},{n,3}],{i,3},{j,3}];
h4=Table[Expand[-Cross[ee[[i]],xx].bdd.Cross[ee[[j]],xx]/20],{i,3},{j,3}];
energy6[v_]:=Module[{d=v-xx,z},z=xx+tt d;Expand[Integrate[Expand[d.(h4/.Thread[xx->z]).d],{tt,0,1}]]];
grad[p_]:=Table[D[p,xx[[i]]],{i,3}];
face[vv_]:=Module[{weights={1-s-t,s,t},z,ed,gr,gi,det,k2,t2,atwo,delta5,j5,k5,bound,e6},
z=weights.vv;ed={vv[[2]]-vv[[1]],vv[[3]]-vv[[1]]};gr=ed.Transpose[ed];gi=Inverse[gr];det=Det[gr];
k2=Expand[ed.(h4/.Thread[xx->z]).Transpose[ed]];
t2=Together[Tr[gi.k2]];
atwo=2Integrate[Expand[t2/2],{s,0,1},{t,0,1-s}];
e6=energy6/@vv;
delta5=Expand[-Sum[weights[[l]](grad[e6[[l]]]/.Thread[xx->z]),{l,3}]/2];
j5={D[delta5,s],D[delta5,t]};k5=j5.Transpose[ed]+ed.Transpose[j5];
bound=det/4*2Integrate[Expand[Together[Tr[gi.k5]]],{s,0,1},{t,0,1-s}];
Together[det/4*(2atwo)+bound]];
o={0,0,0};v1={a,0,0};v2={0,b,0};v3={0,0,c};
res=face/@{{v1,v2,v3},{o,v2,v3},{o,v3,v1},{o,v1,v2}};
d8lin=Together[First[res]-Total[Rest[res]]];

