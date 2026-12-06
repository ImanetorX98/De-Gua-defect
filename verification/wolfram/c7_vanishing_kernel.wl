(* Corollary cor:C7 (b): in a fixed frame, C7 = 0 for all shape ratios iff
   nabla_1 B = diag(0, mu1, -mu1), nabla_2 B = diag(mu2, 0, -mu2), nabla_3 B = diag(mu3, -mu3, 0).
   After eliminating the contracted Bianchi identity, the coefficient matrix of C7 in the shape monomials
   acts on 15 free components; its rank is 12 and its kernel is spanned by the three tensors above.
   Negative control: a jet outside the kernel (nabla_1 B = diag(0, 1, 1), i.e. without the minus sign) gives C7 != 0.
   Legacy name in the working tree: ordine7_nucleo_annullamento_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "c7_karcher_kernel.wl"}]];

bia = {P[1, 1, 1] -> -P[2, 1, 2] - P[3, 1, 3], P[1, 1, 2] -> -P[2, 2, 2] - P[3, 2, 3], P[1, 1, 3] -> -P[2, 2, 3] - P[3, 3, 3]};
d = Expand[d7K /. bia];
free = Union[Cases[d, _P, Infinity]];
eqs = DeleteCases[Union[Flatten[CoefficientList[d, {a, b, c}]]], 0];
mat = Normal[CoefficientArrays[eqs, free][[2]]];
DeguaCheck["c7.kernel_rank_12", "cor:C7 (b)", "exact", Length[free] == 15 && MatrixRank[mat] == 12 && Length[NullSpace[mat]] == 3,
  {Length[free], MatrixRank[mat], Length[NullSpace[mat]]}];

(* the three tensors of the statement, written as full jets P[m,i,j] (i <= j) *)
statementJet[{mu1_, mu2_, mu3_}] := Module[{z = Flatten@Table[P[m, i, j] -> 0, {m, 3}, {i, 3}, {j, i, 3}]},
   z /. {(P[1, 2, 2] -> 0) -> (P[1, 2, 2] -> mu1), (P[1, 3, 3] -> 0) -> (P[1, 3, 3] -> -mu1),
     (P[2, 1, 1] -> 0) -> (P[2, 1, 1] -> mu2), (P[2, 3, 3] -> 0) -> (P[2, 3, 3] -> -mu2),
     (P[3, 1, 1] -> 0) -> (P[3, 1, 1] -> mu3), (P[3, 2, 2] -> 0) -> (P[3, 2, 2] -> -mu3)}];
bianchiOK[rules_] := And @@ Table[Simplify[Sum[If[m <= j, P[m, m, j], P[m, j, m]], {m, 3}] /. rules] === 0, {j, 3}];
inKernel = Simplify[d7K /. statementJet[{m1, m2, m3}]] === 0 && bianchiOK[statementJet[{m1, m2, m3}]];
DeguaCheck["c7.statement_tensors_in_kernel", "cor:C7 (b)", "exact", inKernel, ""];
(* together with rank 12 on 15 components, three independent kernel tensors span the kernel *)
indep = MatrixRank[Table[Lookup[statementJet[UnitVector[3, k]], free], {k, 3}]] == 3;
DeguaCheck["c7.statement_tensors_span_kernel", "cor:C7 (b)", "exact", indep, ""];
wrongJet = statementJet[{1, 0, 0}] /. (P[1, 3, 3] -> -1) -> (P[1, 3, 3] -> 1);
DeguaCheck["c7.outside_kernel_rejected", "negative control", "exact", Simplify[d7K /. wrongJet] =!= 0, Simplify[d7K /. wrongJet]];

DeguaFinish["c7_vanishing_kernel"];
