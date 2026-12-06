(* Shared kernel: de Gua coefficients on a spherically symmetric slice h = R'^2/(1+2E) dr^2 + R^2 dOmega^2
   (comoving slice of a Lemaitre-Tolman-Bondi model, or any spherically symmetric slice with R monotone).
   Radial frame at theta = pi/2: e1 = sqrt(1+2E)/R' d_r (outward), e2 = d_theta/R, e3 = d_phi/(R sin theta).
   B = (Scal/2) h - Ric; the jets B, nabla B, nabla nabla B are computed directly from the Christoffel symbols.
   Inputs: RR[r], EE[r] (functions). Defines Bo, Po, Ko (frame jets), Kperp, Krad, dS (proper radial derivative),
   C6 and C7 for arbitrary ratios al, be, ga, C8eq for equal edges, C7eqCompact.
   Legacy name in the working tree: LTB/LTB_coefficienti_wolfram.wl (code unchanged apart from comments and paths). *)
$LTBKernelDir = DirectoryName[$InputFileName];
co={r,th,ph};n=3;
Rr=RR[r];Ef=EE[r];
h=DiagonalMatrix[{D[Rr,r]^2/(1+2Ef),Rr^2,Rr^2 Sin[th]^2}];hi=Inverse[h];
G=Table[Simplify[Sum[hi[[i,l]](D[h[[l,j]],co[[k]]]+D[h[[l,k]],co[[j]]]-D[h[[j,k]],co[[l]]])/2,{l,n}]],{i,n},{j,n},{k,n}];
Rud=Table[D[G[[i,j,l]],co[[k]]]-D[G[[i,j,k]],co[[l]]]+Sum[G[[i,k,e]]G[[e,j,l]]-G[[i,l,e]]G[[e,j,k]],{e,n}],{i,n},{j,n},{k,n},{l,n}];
Ric=Simplify[Table[Sum[Rud[[k,i,k,j]],{k,n}],{i,n},{j,n}]];
S=Simplify[Tr[hi.Ric]];
Bc=Simplify[S h/2-Ric];                                   (* B with lower indices, in coordinates *)
cov1[T_]:=Table[D[T[[i,j]],co[[k]]]-Sum[G[[l,k,i]]T[[l,j]]+G[[l,k,j]]T[[i,l]],{l,n}],{k,n},{i,n},{j,n}]; (* (nabla_k T)_ij *)
dB=Simplify[cov1[Bc]];
cov2[T3_]:=Table[D[T3[[k,i,j]],co[[m]]]-Sum[G[[l,m,k]]T3[[l,i,j]]+G[[l,m,i]]T3[[k,l,j]]+G[[l,m,j]]T3[[k,i,l]],{l,n}],{m,n},{k,n},{i,n},{j,n}];
ddB=cov2[dB];                                             (* (nabla_m nabla_k B)_ij *)
fr={Sqrt[1+2Ef]/D[Rr,r],1/Rr,1/(Rr Sin[th])};
pt={th->Pi/2};
Bo=Simplify[Table[fr[[i]]fr[[j]]Bc[[i,j]],{i,n},{j,n}]/.pt];
Po=Simplify[Table[fr[[k]]fr[[i]]fr[[j]]dB[[k,i,j]],{k,n},{i,n},{j,n}]/.pt];
Ko=Simplify[Table[fr[[m]]fr[[k]]fr[[i]]fr[[j]](ddB[[m,k,i,j]]+ddB[[k,m,i,j]])/2,{m,n},{k,n},{i,n},{j,n}]/.pt];
(* expected closed forms *)
Kperp=-2Ef/Rr^2;Krad=-D[Ef,r]/(Rr D[Rr,r]);
chkB=Simplify[Bo-DiagonalMatrix[{Kperp,Krad,Krad}]];
dS=Sqrt[1+2Ef]/D[Rr,r];                                   (* proper radial derivative d/ds = dS d/dr *)
(* ---- C6, arbitrary ratios (B diagonal) ---- *)
C6=Simplify[-al^2 be^2 ga^2 Tr[Bo]/24];
(* ---- C7, arbitrary ratios: Karcher kernel of thm:main (ii) ---- *)
Get[FileNameJoin[{$LTBKernelDir, "c7_karcher_kernel.wl"}]];
ruleP=Flatten@Table[P[m,i,j]->Po[[m,i,j]],{m,3},{i,3},{j,i,3}];
C7=Simplify[(d7K/.{a->al,b->be,c->ga})/.ruleP];
(* ---- C8, equal edges (compact form of thm:main (iii)) ---- *)
d={Bo[[1,1]],Bo[[2,2]],Bo[[3,3]]};o={Bo[[2,3]],Bo[[1,3]],Bo[[1,2]]};
Q=(-65Total[d^2]-610(d[[1]]d[[2]]+d[[1]]d[[3]]+d[[2]]d[[3]])+156Total[o^2]+1160(o[[1]]o[[2]]+o[[1]]o[[3]]+o[[2]]o[[3]])+628Total[d]Total[o]+1248d.o)/25920;
Kj[m_,k_,i_,j_]:=Ko[[m,k,i,j]];
lapS=2Sum[Kj[m,m,k,k],{m,3},{k,3}];
om8=(1/720)Sum[With[{k=First[Complement[{1,2,3},{i,j}]]},
  2(Kj[i,i,i,j]+Kj[j,j,i,j]+7Kj[k,k,i,j])-4(Kj[i,j,i,i]+Kj[i,j,j,j])-Kj[i,j,k,k]+4(Kj[i,j,i,k]+Kj[i,j,j,k])],{i,3},{j,i+1,3}];
C8eq=Simplify[Q-lapS/1440+om8];
(* expected compact form of C7 for equal edges *)
C7eqCompact=-(5 dS D[Kperp,r]+2 dS D[Krad,r])/120;
