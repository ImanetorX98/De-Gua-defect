(* Producer: linear (second-jet) sector of C8 (Theorem thm:main (iii)). Setting R(p) = 0, nabla R(p) = 0 and an
   arbitrary symmetrised second jet K[m,n,i,j] = (nabla_(m nabla_n) B)_{ij}. At linear order in the jet
   h2 = h3 = 0, delta3 = 0, and h4_ij = -(nabla_x nabla_x R)(e_i,x,e_j,x)/20 (Lemma lem:jet). Same Karcher pipeline
   as the quadratic sector, with exact simplex moments. Writes data/raw/c8_linear.json.
   Legacy name in the working tree: formule_generali/C8_lineare_generale_momenti.wl (Codex). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

(* Settore lineare di C8: R(p)=0, nabla R(p)=0, jet nabla nabla B arbitrario (simmetrizzato nelle due derivate).
   K[m,n,i,j] = (nabla_(m nabla_n) B)_{ij}. Al grado lineare nel jet: h2=h3=0, delta3=0, eta3=0,
   h4_ij = -(nabla_x nabla_x R)(e_i,x,e_j,x)/20. Stessa pipeline Karcher di ordine8_karcher_abc_wolfram.wl. *)

tri[p_]:=Total[(Last[#] Factorial[First[#][[1]]] Factorial[First[#][[2]]]/Factorial[Total[First[#]]+2])&/@CoefficientRules[Expand[p],{s,t}]];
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
atwo=2tri[t2/2];
e6=energy6/@vv;
delta5=Expand[-Sum[weights[[l]](grad[e6[[l]]]/.Thread[xx->z]),{l,3}]/2];
j5={D[delta5,s],D[delta5,t]};k5=j5.Transpose[ed]+ed.Transpose[j5];
bound=det/4*2tri[Together[Tr[gi.k5]]];
Together[det/4*(2atwo)+bound]];
o={0,0,0};v1={a,0,0};v2={0,b,0};v3={0,0,c};
res=face/@{{v1,v2,v3},{o,v2,v3},{o,v3,v1},{o,v1,v2}};
d8lin=Together[First[res]-Total[Rest[res]]];

result = <|"C8linear"->ToString[d8lin,InputForm]|>;
DeguaWriteData["raw/c8_linear.json", result];
DeguaCheck["data.c8_linear_written", "thm:main (iii)", "exact", FileExistsQ[FileNameJoin[{DeguaDataDir[], "raw/c8_linear.json"}]] && StringLength[ToString[result]] > 0, "raw/c8_linear.json"];
DeguaFinish["produce_c8_linear"];
