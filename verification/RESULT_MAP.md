# Result map

Run: `python verification/run_verification.py --profile quick|full|release`. Expected checks per script: `verification/manifest.json`.

Each labelled result of the manuscript `paper/de_gua_defect.tex` (theorem, proposition, lemma, corollary or remark
with a claim) is mapped to the scripts that check it, the kind of evidence, and the profile that runs it. Section labels
(`sec:*`) and the definition `def:faces` carry no claim and are not listed. Steps that are argued in the paper and not
executed are listed in the second table. The identifiers of the individual checks are in `manifest.json`.

**Evidence kinds**
- `exact`: symbolic or rational identity proved in general (for all values of the free symbols).
- `exact-sample`: exact arithmetic at a single sample point (Kerr–Newman–de Sitter); it certifies that point only.
- `diagnostic`: high-precision numerical evaluation (sampling, root finding, quadrature); a sampled sign is a
  statement about the samples, not a global conclusion.
- `analytic`: proof step reviewed outside the executable suite.

**Independence column**
- `independent`: a separate method that imports no generator code.
- `same-kernel`: reuses the generator's expansion.
- `rerun`: the same computation again.

**Legacy name:** the script's name in the author's working tree before translation into English, kept for provenance.
Every row has been ported and re-run against the legacy values.

| Claim (label) | Statement | Script in `verification/` | Legacy name | Evidence | Independence | Profile | Status |
|---|---|---|---|---|---|---|---|
| `thm:main` (i), `cor:principal`, `cor:C6` (a) | C6 formula; principal frames; vanishing in a fixed frame | `wolfram/c6_karcher_expansion.wl` | `verifica_simbolica_wolfram.wl`, `formule_generali/coefficienti_generali.wl` | exact | — | quick | ported |
| `rem:classicalC6` | C6 from Heron + Hörmander | `wolfram/c6_classical_route.wl` | `C6_classico/C6_classico_wolfram.wl` | exact (algebra) + analytic (Gauss equation) | independent | quick | ported |
| `thm:main` (ii), spatial-slices remark | C7 functional of ∇B; Karcher vs geodesic-boundary method; Schwarzschild C7 | `wolfram/c7_general.wl` (kernel `lib/c7_karcher_kernel.wl`) | `ordine7_generale_wolfram.wl`, `ordine7_generale_nucleo.wl`, `ordine7_schwarzschild_wolfram.wl` | exact | two methods sharing h3 | quick | ported |
| `thm:main` (ii), (iii) | C7 and C8 by geodesic boundary flux; C7 closed form | `python/boundary_flux_c7_c8.py` | `audit_codex_formule/verifica.py` | exact | independent (no Karcher boundary) | quick | ported |
| `thm:main` (ii), remark after it, `cor:C7` (a), (c) | invariant form (W, Y, w); equal edges; every spin detected | `wolfram/c7_invariant_form.wl` | `ordine7_decomposizione_wolfram.wl`, `ordine7_forma_chiusa_wolfram.wl` | exact | same-kernel | quick | ported |
| `thm:main` (ii), (iii) | producers of the C7/C8 tables; table builder; every file of `data/` regenerated and compared with the shipped one (byte-identical, or exact symbolic / 1e-12 numerical agreement for the formula and example tables; non-finite numbers rejected) | `wolfram/produce_c7_pennec.wl`, `wolfram/produce_c8_quadratic.wl`, `wolfram/produce_c8_linear.wl`, `wolfram/produce_c8_quadratic_equal_edges.wl`, `python/build_coefficient_tables.py`, `python/compare_regenerated_data.py` | `formule_generali/*` | exact | — | full | ported |
| `thm:main` | homogeneity and permutation symmetry of C6, C7, C8 | `python/structure_checks.py` | `formule_generali/verifica_struttura.py` | exact | — | quick | ported |
| `thm:main` (iii) | equal-edge compact form Q, Ω8 | `python/c8_equal_edges_compact.py` | `formule_generali/verifica_forma_compatta_uguali.py` | exact | same-kernel | quick | ported |
| `thm:main` (ii), (iii) | Karcher-face pipeline vs coefficient tables (two implementations), arbitrary edges | `wolfram/compare_pipelines.wl` (libs `c7_karcher_kernel`, `c8_linear_karcher_kernel`, `c8_karcher_faces`) | `audit_cc_2026_10_27/confronto_formule_codex.wl` (equal edges only) | exact | independent implementations | quick | ported |
| constant-curvature remark | C6, C7 = 0, C8 on S³; McConnell identity | `wolfram/space_form_check.wl` | `curvatura_costante/caso_costante_wolfram.wl` | exact (series) + diagnostic (identity at one point) | independent | quick | ported |
| constant-curvature and spatial-slices remarks, `cor:C6` (b) | C6 for B = k id, Schwarzschild radial and tilted frames; last step of (b) | `wolfram/c6_vanishing_and_examples.wl` | `classificazione_wolfram.wl` | exact + analytic | — | quick | ported |
| `cor:C7` (b) | kernel of rank 12 | `wolfram/c7_vanishing_kernel.wl` | `ordine7_nucleo_annullamento_wolfram.wl` | exact | same-kernel | quick | ported |
| `lem:jet` (validates the Schwarzschild jet) | h2, h3, h4 from the exponential map of Schwarzschild | `wolfram/schwarzschild_normal_coordinates.wl` | `rnc_diretto_schwarzschild_wolfram.wl` | exact | independent (no tensor identities) | quick | ported |
| `lem:distance` (E4 term) | shortening of the hypotenuse of a face | `wolfram/c6_classical_route.wl` | `C6_classico/C6_classico_wolfram.wl` | exact | independent | quick | ported |
| `lem:karcher` | quartic Karcher displacement vs Pennec | `wolfram/pennec_displacement.wl` | `confronto_Pennec_wolfram.wl` | exact | independent (literature formula) | quick | ported |
| proof section | Kerr–Newman–de Sitter sample: jets, tables, independent series audit, full Karcher faces | `python/kerr_newman_de_sitter_sample.py`, `python/kerr_newman_de_sitter_audit.py`, `wolfram/kerr_newman_de_sitter_karcher.wl` | `formule_generali/esempio_kn_ds.py`, `audit_codex_formule/verifica_kn_ds.py`, `formule_generali/controllo_KNdS_fuori_equatore.wl` | exact-sample | independent (series jets; Karcher faces) | quick | ported |
| proof section, `prop:radial`, `prop:dust` | LTB jets from the Christoffel symbols; C6, C7, C8 (equal edges) on LTB slices; Schwarzschild, FLRW and E = 0 limits | `wolfram/ltb_coefficients.wl` (kernel `lib/ltb_coefficients_kernel.wl`, writes `data/ltb_coefficients.json`), `python/ltb_crosscheck.py` | `LTB/LTB_coefficienti_wolfram.wl`, `LTB/verifica_audit_codex.py` | exact | independent (general formulas vs coordinate jets) | full (producer), quick (cross-check) | ported |
| `prop:localcomparison`, `thm:rigidity`, `rem:principalcomparison` | f = 5/8; principal frames | `wolfram/comparison_and_rigidity.wl` | `confronto/test_congettura_locale.wl` | exact + diagnostic (scan) | — | quick | ported |
| `lem:warped`, `prop:radial`, `prop:gauss`, `cor:zeroshell`, `prop:signC7`, `lem:isotropic`, `prop:centre` | spherical slices: radial formulas, Gauss law, zero shell, C7 sign criterion, regular and cusped centre; CFL radii; GBH threshold R* | `wolfram/spherical_slices.wl`, `wolfram/regular_and_cusped_centre.wl` | `LTB/segni/segni_guscio_wolfram.wl`, `LTB/segni/identita_A_C6_wolfram.wl`, `LTB/segni/CFL_gaussiana_soglie_wolfram.wl`, `LTB/centro/centro_regolare_wolfram.wl` | exact + diagnostic (GBH samples) | — | quick | ported |
| `prop:dust`, `cor:voids` | dust dictionary; electric Weyl part; e1 | `wolfram/dust_slices.wl` | `LTB/segni/segni_guscio_wolfram.wl`, `LTB/segni/weyl_elettrico_wolfram.wl` | exact | — | quick | ported |
| `sec:dust` examples (GBH, MKMR) | numerical values printed in Section `sec:dust`, compared after rounding to the printed precision; MKMR boundary layer (outer zero of C6, jump persisting after exact compensation); tables `data/gbh_table.json`, `data/mkmr_slices.json` | `wolfram/example_gbh.wl`, `wolfram/example_mkmr.wl` (CFL values in `wolfram/spherical_slices.wl`) | `LTB/GBH_vuoto_wolfram.wl`, `LTB/MKM/MKM_swiss_cheese_wolfram.wl` | exact + diagnostic | — | full | ported |
| `prop:radial` – `prop:dust`, `prop:centre`, examples, independent | spherical and dust identities derived separately from the warped metric (SymPy); central series obtained by specialising the shared general C7 formula of `data/formulas.json` to the warped-metric jets; GBH, CFL and central limits recomputed from the profile definitions (mpmath); MKMR recomputed by inversion of the energy integral, no ODE (NumPy/SciPy), then compared with the Wolfram tables | `python/independent_spherical_identities.py`, `python/independent_gbh_and_centre.py`, `python/independent_mkmr.py` | `audit_codex/{segni_guscio,profili_LTB,MKM}/verifica.py` | exact + diagnostic | independent of the generators (they import only the result recorder); the central series share the general C7 formula | quick | ported |
| verification harness | the runner refuses empty or malformed manifests, duplicate jobs, unknown evidence kinds, missing checks and non-empty regeneration directories; the data comparison rejects NaN, ±Infinity, altered, missing and extra files | `python/runner_guards.py`, `python/comparison_guards.py` | — | exact (negative controls) | — | quick | new |

## Analytic steps

These steps are argued in the paper and are not executed by the suite. The executable checks cover the algebra they
rely on, as listed.

| Claim (label) | Analytic step | Where in the paper | Executable support |
|---|---|---|---|
| `thm:main` | local construction: existence and smoothness of the Karcher faces for small L, validity of the term-by-term expansion | Section `sec:proof` (`lem:jet`, `lem:karcher`) | `wolfram/pennec_displacement.wl`, `wolfram/schwarzschild_normal_coordinates.wl` |
| `rem:classicalC6` | second fundamental form of a Karcher face is O(L); Gauss equation for the face curvature | Remark `rem:classicalC6` | `wolfram/c6_classical_route.wl` (the algebra) |
| `cor:C6` (b) | rotation by π/4 in a principal plane | proof of the corollaries | `wolfram/c6_vanishing_and_examples.wl` |
| `cor:C7` (a) | the common kernel over shapes and rotations is an invariant subspace of the multiplicity-free representation V₃ ⊕ V₂ ⊕ V₁ | proof of the corollaries | `wolfram/c7_invariant_form.wl` (each spin is detected) |
| `thm:rigidity` | contracted Bianchi identity gives dc = 0 (Schur); local isometry with the model in the case K = κ | proof of `thm:rigidity` | `wolfram/comparison_and_rigidity.wl` |
| `prop:centre` | smoothness of the areal-chart metric at the centre if and only if e is a smooth even function | proof of `prop:centre` | `wolfram/regular_and_cusped_centre.wl`, `python/independent_spherical_identities.py` (the series) |
| `lem:construction` | the rescaled energy extends smoothly to L = 0; implicit function theorem for the Karcher map | proof of `lem:construction` | — (used by every C7 and C8 producer) |
| `lem:distance` | squared distance as the energy of the connecting geodesic; E6 from the Euclidean Dirichlet problem | proof of `lem:distance` | `wolfram/produce_c8_quadratic.wl` (E6 term), `wolfram/c6_classical_route.wl` (E4 term) |
| `lem:isotropic` | an SO(3)-invariant rank-three tensor symmetric in two indices vanishes | proof of `lem:isotropic` | `wolfram/regular_and_cusped_centre.wl` (linear-algebra check) |
| `sec:dust` (GBH) | ΔK < 0 for every R, since e decreases (exact check `gbh_ind.deltaK_negative_all_R`); uniqueness of the zeros of C6 and of script A from the monotonicity bounds (exact rational check `gbh_ind.analytic_bounds`) | GBH example | `python/independent_gbh_and_centre.py` |
| `cor:zeroshell` | sign change of a continuous Scal from the vanishing weighted integral | proof of `cor:zeroshell` | `wolfram/spherical_slices.wl` (the Gauss law) |
