(* Producer: quadratic-curvature sector of C8 (Theorem thm:main (iii)) for arbitrary leg ratios a, b, c and a full
   symmetric B, with nabla nabla B = 0 (the second-jet sector is produce_c8_linear.wl). Karcher pipeline through
   degree six of the energy (Lemmas lem:distance, lem:karcher), fifth-degree face displacement, exact simplex
   moments. Writes data/raw/c8_quadratic.json.
   Legacy name in the working tree: formule_generali/C8_quadratico_generale_momenti.wl (Codex). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];


tri[p_]:=Total[(Last[#] Factorial[First[#][[1]]] Factorial[First[#][[2]]]/Factorial[Total[First[#]]+2])&/@CoefficientRules[Expand[p],{s,t}]];xx={x1,x2,x3};ee=IdentityMatrix[3];bb={{b11,b12,b13},{b12,b22,b23},{b13,b23,b33}};bdd=ConstantArray[0,{3,3}];
qq=Table[Cross[ee[[i]],xx].bb.Cross[ee[[j]],xx],{i,3},{j,3}];
h2=-qq/3;h4=Table[Expand[2(qq.qq)[[i,j]]/45-Cross[ee[[i]],xx].bdd.Cross[ee[[j]],xx]/20],{i,3},{j,3}];
covGamma[hh_]:=Table[Expand[(D[hh[[i,j]],xx[[k]]]+D[hh[[i,k]],xx[[j]]]-D[hh[[j,k]],xx[[i]]])/2],{i,3},{j,3},{k,3}];
g1=covGamma[h2];g3=Expand[covGamma[h4]-Table[Sum[h2[[i,l]]g1[[l,j,k]],{l,3}],{i,3},{j,3},{k,3}]];
acc[ga_,d_]:=Table[Sum[ga[[i,j,k]]d[[j]]d[[k]],{j,3},{k,3}],{i,3}];
solveDir[a_]:=Expand[t Integrate[(1-zeta)(a/.t->zeta),{zeta,0,1}]-Integrate[(t-zeta)(a/.t->zeta),{zeta,0,t}]];
energy4[v_]:=Expand[-Cross[xx,v].bb.Cross[xx,v]/3];
energy6[v_]:=Module[{d=v-xx,z,eta},z=xx+t d;eta=solveDir[Expand[acc[g1/.Thread[xx->z],d]]];Expand[Integrate[Expand[d.(h4/.Thread[xx->z]).d-D[eta,t].D[eta,t]],{t,0,1}]]];
e4=energy4/@{{0,0,0},{a,0,0},{0,b,0},{0,0,c}};
e6=energy6/@{{0,0,0},{a,0,0},{0,b,0},{0,0,c}};
grad[p_]:=Table[D[p,xx[[i]]],{i,3}];
hess[p_]:=Table[D[p,xx[[i]],xx[[j]]],{i,3},{j,3}];
idx[v_]:=First@FirstPosition[{{0,0,0},{a,0,0},{0,b,0},{0,0,c}},v];
disp5[vv_,weights_,z_,disp_]:=Expand[-Sum[weights[[l]]((hess[e4[[idx[vv[[l]]]]]]/.Thread[xx->z]).disp+(grad[e6[[idx[vv[[l]]]]]]/.Thread[xx->z])),{l,3}]/2];
face[vv_]:=Module[{weights={1-s-t,s,t},z,ed,gr,gi,det,n,disp,jac,k1,k2,t1,t2,aone,atwo,bound,delta5,j5,k5},z=weights.vv;ed={vv[[2]]-vv[[1]],vv[[3]]-vv[[1]]};gr=ed.Transpose[ed];gi=Inverse[gr];det=Det[gr];n=Cross@@ed;
disp=Expand[Sum[weights[[l]](-Cross[vv[[l]],bb.Cross[vv[[l]],z]])/3,{l,3}]];
jac={D[disp,s],D[disp,t]};
k1=Expand[jac.Transpose[ed]+ed.Transpose[jac]+ed.(h2/.Thread[xx->z]).Transpose[ed]];
k2=Expand[jac.Transpose[jac]+jac.(h2/.Thread[xx->z]).Transpose[ed]+ed.(h2/.Thread[xx->z]).Transpose[jac]+ed.(h4/.Thread[xx->z]).Transpose[ed]+ed.Sum[(D[h2,xx[[l]]]/.Thread[xx->z])disp[[l]],{l,3}].Transpose[ed]];
t1=Expand[Tr[gi.k1]];t2=Expand[Tr[gi.k2]];
aone=tri[t1];
atwo=2tri[t2/2+t1^2/8-Tr[gi.k1.gi.k1]/4];
delta5=disp5[vv,weights,z,disp];j5={D[delta5,s],D[delta5,t]};k5=j5.Transpose[ed]+ed.Transpose[j5];
bound=det/4*2tri[Tr[gi.k5]];
Factor[det/4*(2atwo+aone^2)+bound]];
o={0,0,0};v1={a,0,0};v2={0,b,0};v3={0,0,c};
res=face/@{{v1,v2,v3},{o,v2,v3},{o,v3,v1},{o,v1,v2}};

result = <|"method"->"General quadratic curvature contribution to C8; arbitrary orthogonal leg ratios and full symmetric B","faceOrder8"->(ToString[#,InputForm]&/@res),"defectOrder8"->ToString[Factor[First[res]-Total[Rest[res]]],InputForm],"units"->"a,b,c are dimensionless fixed leg ratios; C8 has curvature squared units"|>;
DeguaWriteData["raw/c8_quadratic.json", result];
DeguaCheck["data.c8_quadratic_written", "thm:main (iii)", "exact", FileExistsQ[FileNameJoin[{DeguaDataDir[], "raw/c8_quadratic.json"}]] && StringLength[ToString[result]] > 0, "raw/c8_quadratic.json"];
DeguaFinish["produce_c8_quadratic"];
