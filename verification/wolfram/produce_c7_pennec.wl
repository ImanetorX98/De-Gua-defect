(* Producer: general C7 coefficient from Pennec's barycentre expansion (Theorem thm:main (ii), second derivation).
   Normal-coordinate metric coefficients from Gavrilov 2015, Cor. 3.2 (r_j = -Q_j in the positive-sphere convention):
   -1/3, -1/6, -1/20, 2/45 (Lemma lem:jet). Quartic displacement from Pennec, Theorem 5, eq. (12), applied to the
   discrete weighted measure of the three vertices. Writes data/raw/c7_pennec.json.
   Legacy name in the working tree: formule_generali/C7_generale_pennec.wl (Codex). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];


(* Gavrilov 2015, Cor.3.2; r_j=-Q_j in the positive-sphere convention. *)
ecoef={1,-1/6,-1/12,-1/40,1/120};
metricCoefficients={2 ecoef[[2]],2 ecoef[[3]],2 ecoef[[4]],2 ecoef[[5]]+ecoef[[2]]^2};
metricCheck=metricCoefficients=={-1/3,-1/6,-1/20,2/45};
xx={x1,x2,x3};basis=IdentityMatrix[3];
B={{b11,b12,b13},{b12,b22,b23},{b13,b23,b33}};
sym[m_,i_,j_]:=If[i<=j,P[m,i,j],P[m,j,i]];dB=Table[sym[m,i,j],{m,3},{i,3},{j,3}];
Rop[u_,v_,w_]:=-Cross[B.Cross[u,v],w];
DRop[d_,u_,v_,w_]:=-Cross[Sum[d[[k]]dB[[k]],{k,3}].Cross[u,v],w];
(* Pennec Theorem 5, eq.12, applied to a discrete weighted measure. *)
face[vv_,order_]:=Module[{la={1-s-t,s,t},z,ed,G,disp,metric,Jac,H,tr},
z=la.vv;ed={vv[[2]]-vv[[1]],vv[[3]]-vv[[1]]};G=ed.Transpose[ed];
If[order==6,
disp=Expand[-Sum[la[[i]]Rop[vv[[i]],z,vv[[i]]],{i,3}]/3];
metric=Table[-Cross[ed[[i]],z].B.Cross[ed[[j]],z]/3,{i,2},{j,2}],
disp=Expand[Sum[la[[i]](DRop[vv[[i]],vv[[i]],z,z]/24-DRop[z,vv[[i]],z,vv[[i]]]/8-DRop[vv[[i]],vv[[i]],z,vv[[i]]]/12),{i,3}]];
metric=Table[-Cross[ed[[i]],z].Sum[z[[k]]dB[[k]],{k,3}].Cross[ed[[j]],z]/6,{i,2},{j,2}]];
Jac={D[disp,s],D[disp,t]};H=Expand[Jac.Transpose[ed]+ed.Transpose[Jac]+metric];
tr=Expand[Tr[Inverse[G].H]];
Factor[Det[G]/2 Integrate[tr,{s,0,1},{t,0,1-s},GenerateConditions->False]]];
o={0,0,0};v1={a,0,0};v2={0,b,0};v3={0,0,c};
faces={{v1,v2,v3},{o,v2,v3},{o,v3,v1},{o,v1,v2}};
f7=face[#,7]&/@faces;c7=Factor[First[f7]-Total[Rest[f7]]];

result = <|"C7general"->ToString[c7,InputForm]|>;
DeguaWriteData["raw/c7_pennec.json", result];
DeguaCheck["data.c7_pennec_written", "thm:main (ii)", "exact", FileExistsQ[FileNameJoin[{DeguaDataDir[], "raw/c7_pennec.json"}]] && StringLength[ToString[result]] > 0, "raw/c7_pennec.json"];
DeguaCheck["jet.gavrilov_metric_coefficients", "lem:jet", "exact", TrueQ[metricCheck], metricCoefficients];
DeguaFinish["produce_c7_pennec"];
