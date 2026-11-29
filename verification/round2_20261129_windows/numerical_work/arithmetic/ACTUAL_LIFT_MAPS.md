# Actual finite-level maps in Alpöge, and an exact multiplicity criterion replacing moment-based filling

Date 2026-11-28. The named source files were read using the short ref 72fead1 in lsernau/grh-lean. The full SHA was not independently confirmed; the exact returned URLs are recorded in source_provenance.json. This audit did not rebuild the Lean project. Statements attributed to source are the declarations and proofs read there. The finite-group lemma and integer model below are independently proved; their needed multiplicity hypothesis has not been proved for the actual maps.

## 1. The genuinely noncommuting family is present in the real source

[доказано в источнике] In `grh-compact/src/New/Filling/FillingTheorem.lean`, `Data.ramifiedColumns_fill_rows` is an `IsSpread` statement for

```
D.goodProjTranslate · ∘ₗ D.poincare ∘ₗ (c.1 • D.ramifyingOp .univ)
```

The docstring identifies the maps as

\[
B_g=|\mathcal G|\,e_0\rho(g)\mathcal P\,cE,
\qquad g\in\mathcal G=\texttt{Data.G}, \tag{1.1}
\]

where the finite level group is a product of GL_r of residue fields, P is Poincaré series, and E maps columns to ramified columns. This is a finite noncommutative group action, unlike the commuting off-level Hecke polynomials.

The source proof invokes `Fits.exists_translate_finrank_comap_le`, `petersson_poincare`, a central projection, the bad-share estimate and the row-dimension bound. Therefore the source already proves the needed filling through the known analytic mechanism; reading (1.1) does not supply a new proof of its quantitative conclusion.

Permalink: [FillingTheorem.lean](https://github.com/lsernau/grh-lean/blob/72fead1/grh-compact/src/New/Filling/FillingTheorem.lean).

## 2. Exact finite-group orbit-rank lemma

[выведено; полное доказательство] Let a finite group G act unitarily on a finite-dimensional complex space R. Choose its isotypic decomposition

\[
R=\bigoplus_{\pi}W_\pi\otimes M_\pi,
\quad \rho(g)=\bigoplus_\pi\pi(g)\otimes I_{M_\pi},\quad d_\pi=\dim W_\pi.
\]

Let B:C→R be any column map, and let e be an orthogonal projection lying in the group algebra. On the π component write e=E_π⊗I, with r_π=rank E_π. Define the contraction/flattening map

\[
\kappa_\pi:W_\pi^*\otimes C\longrightarrow M_\pi,
\qquad \ell\otimes c\longmapsto(\ell\otimes I)B_\pi c. \tag{2.1}
\]

Then

\[
\boxed{\dim\sum_{g\in G}\operatorname{im}(e\rho(g)B)
=\sum_\pi r_\pi\,\operatorname{rank}\kappa_\pi.} \tag{2.2}
\]

In particular the orbit fills eR exactly if κ_π is onto M_π for every r_π>0. If e is central, r_π is either zero or d_π.

Proof: the image of C[G] on an irreducible W_π is End(W_π), and its central idempotents isolate the different π. Applying elementary endomorphisms of W_π to B_π(C) gives exactly W_π⊗im κ_π. Left multiplication by E_π gives E_πW_π⊗im κ_π. Taking dimensions and summing proves (2.2). Conversely every vector produced is in the indicated tensor product, so equality, not just a lower bound, follows. This is the usual semisimple finite-group algebra argument, not a claimed new theorem.

The exact partial-filling requirement for target rank R_* is therefore

\[
\sum_\pi r_\pi\operatorname{rank}\kappa_\pi\ge R_*.
\tag{2.3}
\]

It suffices to check explicit nonzero minors of the flattenings until their weighted ranks reach R_*. No second moment is logically needed once these minors are independently available.

### Shortness and the precise counting cost

Suppose C has a prescribed finite spanning list c_j and ||Bc_j||²≤C₀ for every j. Because ρ(g) is unitary and e is an orthogonal contraction, every eρ(g)Bc_j has norm²≤C₀. From the finite orbit list choose a linear basis of its span: it has exactly the rank in (2.2), with no linear combinations and no deterioration of individual norms. Thus a rank-R_* subfamily needs R_* vectors and has total squared-norm cost at most R_*C₀. If the actual map includes a scalar α, replace C₀ by |α|²C₀.

This is a bound for the count of selected individual columns. At most that many group translates are used, but a cost convention charging a whole block per translate needs its own accounting. In particular (2.2) does not prove C₀ is small enough to satisfy the original |t|C≤5D_R log(1+b²). The actual shortness estimates and the |G| normalization must be retained and checked. Nor does mere rank identify a well-conditioned numerical inverse.

What else gives the same result: an explicit nonzero minor of the whole orbit-column matrix, or a direct representation-theoretic theorem proving surjectivity of all κ_π. A Gelfand-pair or local multiplicity-one theorem would help only if it actually makes these global M_π one-dimensional. Even then nonvanishing of B_π remains necessary.

## 3. Application to the exact Lean interface: the unchecked line

For (1.1), take

\[
R=\text{principal forms on }Y_0,\quad
B=\mathcal P\,cE,\quad e=e_0.
\]

At each retained finite-level type π, the exact replacement obligation is to bound the rank of

\[
\boxed{\kappa_\pi:W_\pi^*\otimes\mathrm{Column}
\longrightarrow M_\pi,\quad
\ell\otimes z\longmapsto(\ell\otimes I)(\mathcal P\,cE)_\pi z.} \tag{3.1}
\]

That is the missing source-level hypothesis in a character/minor replacement of U4. It is not simply nonzero Bessel models at each local place. The multiplicity space M_π records all copies of the same finite-level type in the global automorphic space, and the column/Poincaré map must reach those copies with the required weighted rank.

No statement dim M_π≤1, or independent surjectivity of (3.1), was found in the read interface. This is an audit finding, not a theorem that such a statement cannot hold. `Data.finrank_rows_le_mass` gives a global bound by |G|·BesselDegree·mass; it does not assert multiplicity-free rows. The main filling proof calls its analytic `Fits` estimate precisely at the point where a replacement would need (3.1).

One concrete way to compute the multiplicities is a finite class model R=⊕ₐ Ind_{Γₐ}^G Eₐ. Frobenius reciprocity gives M_π≅⊕ₐ Hom_{Γₐ}(W_π,Eₐ). Thus even a free orbit with scalar values, Γₐ={1}, contributes dim W_π copies. The regular representation C[G] already has this multiplicity. A local Gelfand-pair theorem for a different subgroup H, or uniqueness of a local functional, does not remove copies from different global classes or Hecke systems. The actual class-model data Γₐ,Eₐ and the seed contractions would need to be supplied to turn this formula into a rank proof for (3.1).

Permalink: [RowDimension.lean](https://github.com/lsernau/grh-lean/blob/72fead1/grh-compact/src/New/Filling/RowDimension.lean).

## 4. A fully explicit exact model and a discriminating countermodel

Use G≅GL₂(F₂)≅S₃, its two-dimensional irreducible representation

\[
S=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
T=\begin{pmatrix}0&-1\\1&-1\end{pmatrix},\quad
Q=\begin{pmatrix}2&-1\\-1&2\end{pmatrix}.
\]

They satisfy S²=T³=I, STS=T² and preserve Q. Act on Mat₂ by left multiplication, with metric Q⊗I in row-major coordinates. This is W⊗M with dim W=dim M=2.

For the seed I, its flattening is onto M. Four actual orbit vectors are I,S,T,ST. Their coordinate columns are

\[
V=\begin{pmatrix}
1&0&0&1\\0&1&-1&-1\\0&1&1&0\\1&0&-1&-1
\end{pmatrix},\qquad\det V=-3.
\]

Each vector has norm²4, and the Gram matrix is

\[
V^t(Q\otimes I)V=
\begin{pmatrix}4&-2&-2&1\\-2&4&1&-2\\-2&1&4&1\\1&-2&1&4\end{pmatrix},
\qquad\det=81.
\]

Thus four integral vectors fill rank4 at total squared-norm cost16, witnessed by an explicit minor; there is no moment calculation.

Replace the seed by \(\begin{pmatrix}1&1\\0&0\end{pmatrix}\). All six orbit vectors still have norm²4 and are integral, and the same noncommuting unitary group acts. But the flattening has rank1, so their span has dimension2. This is a sharp discriminating test: same group, shortness, integrality, and noncommutativity, different multiplicity rank. Testing only those shared properties would imitate filling without establishing it.

`finite_group_rank_model.py` checks all assertions by exact SymPy integer/rational algebra and records both witnesses in `finite_group_rank_results.json`.

## 5. Comparison forms provide a different, already substantive nondegeneracy input

[доказано в источнике] `ComparisonForms.lean`, `exists_comparison_forms`, constructs maps g_ϑ from tables, a surjection A from tables onto good forms U, and nonzero γ_ϑ with

\[
u_\vartheta^*g_\vartheta=\gamma_\vartheta A,
\quad g_\vartheta A^*y\text{ is tested}.
\tag{5.1}
\]

There are integrality statements away from the twist conductor and a uniform archimedean norm bound for the untwisted comparison map. The surjectivity input ultimately uses `Data.eq_zero_of_integral_fNatural_tableTheta` in `Separation.lean`; it is a real analytic separation argument, not formal composition of a lift with its adjoint.

If Z=im u and u is injective, (5.1) implies

\[
J=P_ZgA^*:U\longrightarrow Z
\quad\text{is an isomorphism},\qquad
u^*J=\gamma AA^*.
\tag{5.2}
\]

This follows because AA* is invertible and u* restricts to an isomorphism Z→U. It isolates the kind of independently constructed seed/nondegeneracy that a transferable new-lift mechanism would need. It does not prove the multiplicity claim (3.1), since these are different spaces and maps.

Permalinks: [ComparisonForms.lean](https://github.com/lsernau/grh-lean/blob/72fead1/grh-compact/src/New/Rows/ComparisonForms.lean), [Separation.lean](https://github.com/lsernau/grh-lean/blob/72fead1/grh-compact/src/New/Rows/Separation.lean).

## 6. A common projected lattice can be formulated without identifying local clearers

[выведено при явно указанных условиях] `RowVolume.lean` proves `groupAlgAction_auxLift`, hence the lift image Z is stable under the finite-level action. `FitTwists.lean` proves invariance of the conjugate metrics and commutation of the off-level Hecke algebra with the principal-level action. With tested forms c_a, suppose a common number-field model has been chosen, their finite G-orbit is integral in the relevant ambient lattice, and the tested subspace is G-stable. Then

\[
L_0=\sum_{g,a}\mathcal O_K\rho(g)c_a,
\qquad M_Z=P_ZL_0
\tag{6.1}
\]

is one common finite projected module. Since ρ is unitary and Z stable, P_Z commutes with ρ. If a local `ClearsProjection` operator applies to all tested integral vectors of L₀, it clears the same M_Z at that place. Thus the earlier local-to-global lattice gluing applies to this fixed module; equality of local clearing matrices is not needed.

The common number-field/integral model and its numerical cost have not been constructed in this audit, so (6.1) is a precise conditional interface, not a completed transfer. Group translates alone act trivially on the multiplicity factors and cannot repair a deficient κ_π. Applying capacity to the already invertible operators ρ(g)|Z by themselves would miss the seed-rank question.

Permalinks: [RowVolume.lean](https://github.com/lsernau/grh-lean/blob/72fead1/grh-compact/src/New/Rows/RowVolume.lean), [FitTwists.lean](https://github.com/lsernau/grh-lean/blob/72fead1/grh-compact/src/New/Selmer/FitTwists.lean).

## Known status and next falsifiable check

The representation-theoretic formula (2.2) is a standard consequence of semisimplicity. The cited Lean source contains the stronger `IsSpread` filling result proved analytically. An independent favorable bound for the actual flattenings (3.1), with the original shortness price, has not been established here. A concrete next check is to compute those flattenings in a small genuine local/global data instance and determine whether rank comes from local multiplicity-one, from the global comparison seed, or only from the analytic estimate. The S₃ example shows exactly which missing condition such a check must distinguish.
