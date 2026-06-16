#!/usr/bin/env wolframscript
(* ::Package:: *)

(* triangle_oracle.wls -- INDEPENDENT Mathematica oracle for the explicit
   3-qubit triangle rounding of Faisal-Natarajan-Poremba, "Rounding Almost
   Commuting Hamiltonians" (arXiv:2605.26096), paper/src/main.tex:748-910.
   Bead rac-4ak.5. THIRD cross-check rung alongside (i) the C implementation
   librac (src/rac_round_*.c, rac_double_cheese.c) and (ii) the Julia oracle
   (tools/oracle_triangle.jl -> tests/oracle_triangle.inc.h).

   WHY THIS FILE EXISTS (CLAUDE.md Rule 6, Rule 2; mirrors the sibling
   tools/diamond_oracle.wls header lines 4-30). The explicit-triangle ground
   truth was hand-typed into the C tests, then re-derived in Julia. Both the C
   and the Julia rung use the same author's transcription of the paper into a
   procedural eigendecomposition + projector-pinch, so a shared MODELING error
   (wrong kron convention, wrong pinch formula, wrong pivot eigenbasis) would
   pass both. This script supplies a SECOND independent re-derivation in a THIRD
   language (Mathematica), sharing NO code path: it rebuilds the triangle terms
   analytically, computes eigenprojectors with Mathematica's Eigensystem (a
   different eigensolver from LAPACK zheev / Julia's eigen), pinches, and asserts
   it reproduces hat_h_ij (main.tex:905-909). The whole point is language-level
   and solver-level implementation independence: if Mathematica reproduces the
   analytic anchors but DISAGREES with the committed Julia/C hat_h_ij, that is a
   real finding, reported LOUDLY (FLAGGED), not tuned away.

   THE GROUND TRUTH (verbatim).
   Inputs (main.tex:826-830):
     h_{1,2} = X (x) |0><0| + (1/100) Z (x) |1><1|            (main.tex:826)
     h_{2,3} = |0><0| (x) X + (1/100) |1><1| (x) Z            (main.tex:828, on qubits 2,3)
     h_{1,3} = X (x) X                                        (main.tex:830)
   Hand-picked gapped pivots:
     A_2 = |0><0|_2  (main.tex:861),  A_1 = X_1  (main.tex:879),
     A_3 = X_3       (main.tex:894).
   Pinching with these pivots forces the Hamiltonian diagonal in the X-basis on
   qubit 1, standard basis on qubit 2, X-basis on qubit 3 (main.tex:897-900),
   giving the rounded terms (main.tex:905-909):
     hat h_{1,2} = X_1 (x) |0><0|_2                           (main.tex:906)
     hat h_{1,3} = X_1 (x) X_3                                (main.tex:907)
     hat h_{2,3} = |0><0|_2 (x) X_3                           (main.tex:908)
   "These three terms now commute exactly." (main.tex:910)

   CONVENTIONS (load-bearing, MUST match oracle_triangle.jl for the cross-check
   to be valid). KroneckerProduct[A,B] places A on the HIGH (outer) tensor
   factor, matching Julia kron(A,B) and the C kron22. The pinch of a 4x4 h with
   respect to a 2x2 pivot A on a chosen factor is the eigenprojector pinch
   (def:pinching-operator@1207):  P_A(h) = sum_k (E_k (x) I) h (E_k (x) I)
   where {E_k} are the rank-1 eigenprojectors of A. The double-cheese pinch
   (lemma:double-extra-cheese@1803) is P_{A_r}(P_{A_s}(h)) -- first factor s,
   then factor r.

   THE CROSS-CHECK SUBSTRATE. The committed Julia/C values live in
   tests/oracle_triangle.inc.h (rac_tri_hat{12,13,23}_{re,im}, flat ROW-MAJOR
   4x4 [p*4+q]). This script PARSES that header (regex, no Julia, no C) and
   FLAGS any |Mathematica - committed| > 1e-6.

   MUTATION HOOK (Rule 7). RAC_WLS_PIVOT_SIGN_FLIP=1 corrupts the pivots
   (A_1 -> Z_1, a genuinely different basis), which makes the anchor on
   hat_h_{1,3} fail loud (it is no longer X (x) X).

   Run:  wolframscript tools/triangle_oracle.wls
         make triangle-oracle-wls
   Self-contained, rerunnable. Prints each result as it is computed so output
   survives any exit-time kernel crash. No emojis, no marketing (Rule 12).
   NO Julia, NO C: this is an independent Mathematica oracle. *)

(* one-line scientific string, e.g. "3.024e-09" (house style; never the 2-D
   superscript layout ScientificForm wraps across terminal lines). *)
sci[x_] := Module[{v = N[x], m, ex},
  If[v == 0 || Abs[v] < 1*^-300, Return["0.000e+00"]];
  ex = Floor[Log10[Abs[v]]];
  m = v/10^ex;
  StringJoin[ToString[NumberForm[m, {5, 3}]], "e",
    If[ex < 0, "-", "+"], StringPadLeft[ToString[Abs[ex]], 2, "0"]]];

(* ---- 2x2 building blocks (exact entries) ------------------------------- *)
X  = {{0, 1}, {1, 0}};
Z  = {{1, 0}, {0, -1}};
I2 = {{1, 0}, {0, 1}};
P0 = {{1, 0}, {0, 0}};                 (* |0><0| *)
P1 = {{0, 0}, {0, 1}};                 (* |1><1| *)

(* ---- eigenprojector pinch of ONE tensor factor (def:pinching-operator@1207) -
   {E_k} = rank-1 eigenprojectors of the Hermitian 2x2 pivot A. Asserts the
   pivot has a NONZERO spectral gap (thm:pinch@1221 precondition; transitivity
   is a qubit-only miracle that needs a unique eigenbasis) and that the {E_k}
   are idempotent and complete -- fail loud, never silently pinch a degenerate
   pivot. Computed with Mathematica's Eigensystem, NOT LAPACK / Julia eigen. *)
eigProjectors[A_] := Module[{Ah = (A + ConjugateTranspose[A])/2, es, gap, Es},
  es = Eigensystem[N[Ah]];             (* {values, vectors} *)
  gap = Abs[es[[1, 1]] - es[[1, 2]]];
  If[gap <= 1*^-9,
    Print["*** PIVOT GAP ~ 0 (", sci[gap], ") -- cannot pinch (thm:pinch@1221) ***"];
    Abort[]];
  Es = Table[Module[{v = es[[2, k]]/Norm[es[[2, k]]]},
       Outer[Times, v, Conjugate[v]]], {k, 2}];
  Do[If[Norm[E0 . E0 - E0, "Frobenius"] > 1*^-10,
      Print["*** eigenprojector not idempotent ***"]; Abort[]], {E0, Es}];
  If[Norm[Es[[1]] + Es[[2]] - I2, "Frobenius"] > 1*^-10,
    Print["*** eigenprojectors incomplete (sum != I) ***"]; Abort[]];
  Es];

(* lift a 2x2 to act on factor `which` (1 = high/outer, 2 = low/inner) of C^4. *)
liftFactor[M_, which_] := If[which == 1, KroneckerProduct[M, I2], KroneckerProduct[I2, M]];

pinchFactor[h_, A_, which_] := Module[{Es = eigProjectors[A], out},
  out = ConstantArray[0, {4, 4}];
  Do[Module[{L = liftFactor[E0, which]}, out += L . h . ConjugateTranspose[L]], {E0, Es}];
  out];

(* double-cheese pinch (lemma:double-extra-cheese@1803): factor 1 by A_s, then
   factor 2 by A_r -- the oracle_triangle.jl / rac_double_cheese ordering. *)
doublePinch[h_, As_, Ar_] := pinchFactor[pinchFactor[h, As, 1], Ar, 2];

opNormHerm[M_] := Module[{Mh = (M + ConjugateTranspose[M])/2},
  Max[Abs[Eigenvalues[N[Mh]]]]];
commNorm[P_, Q_] := opNormHerm[I (P . Q - Q . P)];

(* ======================================================================= *)
(*  PART 1 -- ANCHOR: reproduce main.tex:905-909 from scratch.             *)
(*  FLAG (do not hide) any residual > 1e-6.                                *)
(* ======================================================================= *)
Print["================================================================"];
Print["PART 1: ANCHOR -- Mathematica pinch reproduces main.tex:905-909"];
Print["================================================================"];

h12 = KroneckerProduct[X, P0] + (1/100) KroneckerProduct[Z, P1];   (* main.tex:826 *)
h13 = KroneckerProduct[X, X];                                      (* main.tex:830 *)
h23 = KroneckerProduct[P0, X] + (1/100) KroneckerProduct[P1, Z];   (* main.tex:828 *)

A1 = X; A2 = P0; A3 = X;                                           (* main.tex:879/861/894 *)
If[Environment["RAC_WLS_PIVOT_SIGN_FLIP"] === "1",
  Print["RAC_WLS_PIVOT_SIGN_FLIP=1: corrupting pivot A_1 = Z (different basis)"];
  A1 = Z];

hat12 = doublePinch[h12, A1, A2];                                  (* expect X (x) |0><0| *)
hat13 = doublePinch[h13, A1, A3];                                  (* expect X (x) X *)
hat23 = doublePinch[h23, A2, A3];                                  (* expect |0><0| (x) X *)

want12 = KroneckerProduct[X, P0];                                  (* main.tex:906 *)
want13 = KroneckerProduct[X, X];                                   (* main.tex:907 *)
want23 = KroneckerProduct[P0, X];                                  (* main.tex:908 *)

anchorFail = 0;
anchorChk[name_, got_, want_] := Module[{d = opNormHerm[got - want]},
  If[d > 1*^-6, anchorFail++];
  Print[Row[{StringPadRight[name, 26], "||hat - paper|| = ", sci[d],
    If[d > 1*^-6, "   *** ANCHOR FAIL ***", ""]}]]];

anchorChk["hat_h_12 = X (x) |0><0|", hat12, want12];
anchorChk["hat_h_13 = X (x) X", hat13, want13];
anchorChk["hat_h_23 = |0><0| (x) X", hat23, want23];

(* the rounded terms must commute pairwise on the full 3-qubit space (main.tex:910).
   lift to C^8: term (1,2) on qubits 1,2; (1,3) on 1,3; (2,3) on 2,3. *)
lift12[h_] := KroneckerProduct[h, I2];
lift23[h_] := KroneckerProduct[I2, h];
lift13[h_] := Module[{out = ConstantArray[0, {8, 8}], v},
  Do[v = h[[2 i1 + i3 + 1, 2 j1 + j3 + 1]];
     Do[out[[4 i1 + 2 i2 + i3 + 1, 4 j1 + 2 i2 + j3 + 1]] += v, {i2, 0, 1}],
     {i1, 0, 1}, {i3, 0, 1}, {j1, 0, 1}, {j3, 0, 1}]; out];
L12 = lift12[hat12]; L13 = lift13[hat13]; L23 = lift23[hat23];
cmax = Max[commNorm[L12, L13], commNorm[L12, L23], commNorm[L13, L23]];
If[cmax > 1*^-9, anchorFail++];
Print[Row[{StringPadRight["max pairwise ||[hat,hat]||", 26], "= ", sci[cmax],
  If[cmax > 1*^-9, "   *** DO NOT COMMUTE ***", "  (commute exactly, main.tex:910)"]}]];

Print[""];
Print[If[anchorFail == 0,
  "ANCHORS OK: Mathematica reproduces main.tex:905-909 to < 1e-6 and the\n" <>
  "rounded terms commute exactly.",
  "*** " <> ToString[anchorFail] <> " ANCHOR(S) FAILED -- see flags above. ***"]];

(* ======================================================================= *)
(*  PART 2 -- CROSS-CHECK against the committed Julia/C values in           *)
(*  tests/oracle_triangle.inc.h.  FLAG any |Mathematica - committed| > 1e-6.*)
(* ======================================================================= *)
Print[""];
Print["================================================================"];
Print["PART 2: cross-check vs committed Julia/C tests/oracle_triangle.inc.h"];
Print["================================================================"];

incPath = FileNameJoin[{DirectoryName[$InputFileName], "..", "tests", "oracle_triangle.inc.h"}];
If[!FileExistsQ[incPath],
  Print["*** tests/oracle_triangle.inc.h NOT FOUND at ", incPath,
        " -- run `make oracles` first ***"]; Exit[2]];
incText = Import[incPath, "Text"];

(* parse one  static const double <name>[] = { ... };  array of 16 doubles *)
parseArr[name_] := Module[{m},
  m = StringCases[incText,
    name ~~ "[] = {" ~~ body : Except["}"].. ~~ "}" :> body];
  If[m === {}, Print["*** array ", name, " not found in inc.h ***"]; Abort[]];
  ToExpression["{" <> StringReplace[First[m], {"e+" -> "*^+", "e-" -> "*^-"}] <> "}"]];

(* flat ROW-MAJOR 16-vector -> 4x4 complex matrix *)
toMat[re_, im_] := Table[(re[[(p - 1) 4 + q]] + I im[[(p - 1) 4 + q]]), {p, 4}, {q, 4}];

committed = <|
  "hat_h_12" -> toMat[parseArr["rac_tri_hat12_re"], parseArr["rac_tri_hat12_im"]],
  "hat_h_13" -> toMat[parseArr["rac_tri_hat13_re"], parseArr["rac_tri_hat13_im"]],
  "hat_h_23" -> toMat[parseArr["rac_tri_hat23_re"], parseArr["rac_tri_hat23_im"]]|>;
mathematica = <|"hat_h_12" -> hat12, "hat_h_13" -> hat13, "hat_h_23" -> hat23|>;

Print[Row[{StringPadRight["term", 12], StringPadRight["||MM - committed||", 20],
  "verdict"}]];
crossFail = 0; crossMax = 0;
Do[Module[{d = opNormHerm[mathematica[k] - committed[k]]},
   If[d > crossMax, crossMax = d];
   If[d > 1*^-6, crossFail++];
   Print[Row[{StringPadRight[k, 12], StringPadRight[sci[d], 20],
     If[d > 1*^-6, "*** DISAGREE -- REAL FINDING ***", "agree"]}]]],
  {k, {"hat_h_12", "hat_h_13", "hat_h_23"}}];

Print[""];
Print[Row[{"MAX |Mathematica - committed Julia/C| = ", sci[crossMax]}]];

(* ======================================================================= *)
(*  VERDICT                                                                 *)
(* ======================================================================= *)
Print[""];
Print["================================================================"];
Print[If[anchorFail == 0 && crossFail == 0,
  "VERDICT: the Mathematica re-derivation reproduces the published rounding\n" <>
  "main.tex:905-909 to < 1e-6 AND agrees with the committed Julia/C values in\n" <>
  "tests/oracle_triangle.inc.h. Three independent implementations (C, Julia,\n" <>
  "Mathematica) agree on the explicit triangle.",
  "VERDICT: DISCREPANCY DETECTED -- see flags above. anchorFail=" <>
  ToString[anchorFail] <> ", crossFail=" <> ToString[crossFail] <> "."]];
Print["================================================================"];

If[anchorFail == 0 && crossFail == 0, Exit[0], Exit[1]];
