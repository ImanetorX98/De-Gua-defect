(* Quartic Karcher displacement against Pennec (arXiv:1906.07418, eq. (12), with discrete weighted moments).
   Lemma lem:karcher: delta4 = (1/24) sum_i lambda_i grad_x[(nabla_{x+x_i} R)(x,x_i,x,x_i)] at x = z. Here it is
   evaluated for the opposite face with the Schwarzschild first jet and compared with Pennec's expansion.
   Negative control: a wrong coefficient (1/6 instead of 1/8) in Pennec's second term must be detected.
   Legacy name in the working tree: confronto_Pennec_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

db=kappa{
{{-6,0,0},{0,3,0},{0,0,3}},
{{0,3,0},{3,0,0},{0,0,0}},
{{0,0,3},{0,0,0},{3,0,0}}};
dd[v_]:=Sum[v[[m]]db[[m]],{m,3}];
dr[d_,u_,v_,w_]:=-Cross[dd[d].Cross[u,v],w];
xx={x1,x2,x3};weights={1-s-t,s,t};vv={{a,0,0},{0,b,0},{0,0,c}};z=weights.vv;
efive[x_,v_]:=-Cross[x,v].dd[x+v].Cross[x,v]/12;
ours=Expand[-Sum[weights[[i]]Table[D[efive[xx,vv[[i]]],xx[[j]]],{j,3}],{i,3}]/2/.Thread[xx->z]];
pennec=Sum[weights[[i]](dr[vv[[i]],vv[[i]],z,z]/24-dr[z,vv[[i]],z,vv[[i]]]/8-dr[vv[[i]],vv[[i]],z,vv[[i]]]/12),{i,3}];
diff = FullSimplify[ours - pennec];
DeguaCheck["karcher.quartic_displacement_matches_pennec", "lem:karcher", "exact", diff === {0, 0, 0}, diff];
pennecWrong = Sum[weights[[i]] (dr[vv[[i]], vv[[i]], z, z]/24 - dr[z, vv[[i]], z, vv[[i]]]/6 - dr[vv[[i]], vv[[i]], z, vv[[i]]]/12), {i, 3}];
DeguaCheck["karcher.wrong_pennec_coefficient_rejected", "negative control", "exact", FullSimplify[ours - pennecWrong] =!= {0, 0, 0}, ""];
DeguaFinish["pennec_displacement"];
