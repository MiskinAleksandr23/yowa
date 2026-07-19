# Independent audit — R-591 residual spectrum boundary

**Completion note.**  The main R-591 report now incorporates all eight
scope corrections below, including the legal `L_j,d_j,m_j` choice order,
the R-098 attribution, the exterior-space disclaimer, and the supplemental
Walsh/Hadamard proof excluding alternative complete-process rank-one
representatives for every `M=2^k>1`.

## Verdict

The proofs of Theorems 1.1, 2.1, Lemma 3.1/Theorem 3.2 (conditional on
R-105 having the stated arbitrary typed-unit-phase scope), and Theorem 5.1
are correct.  The report needs the following scope corrections before its
finite-rank boundary is registered.

1. Theorem 1.1 is a direct reproof/application of R-098's completed
   compact-secret theorem: a component Kronecker factor is independent of
   every proper role block.  It should be attributed to R-098 rather than
   listed without qualification as a new R-591 theorem.

2. Proposition 4.1 proves that the **displayed product-law representative**
   has Schmidt rank `M=2^k`.  Schmidt rank is not intrinsic to an
   `L2(lambda)` equivalence class when `lambda` is singular to the product
   law.  The calculation therefore does not by itself exclude a different
   `lambda`-a.s. rank-one representative built from complete role
   processes.

3. Consequently, weaken claims that Proposition 4.1 disproves Target A or
   realizes every finite rank greater than one.  As written it proves
   failure of termwise Schmidt collapse for displayed representatives of
   ranks `2^k`.  Refuting Target A additionally requires a proof that its
   period-two eigencharacter has no complete-process rolewise
   factorization.

4. Exterior powers need an explicit boundary statement.  The top exterior
   power of an `M`-Schmidt tensor is formally rank one after normalization,
   but it lies in antisymmetrized replica spaces
   `wedge^M H_A tensor wedge^M H_B`, not the original R-105 role types.
   Moreover, `q o S=zeta q` holds only `lambda`-a.s.; it does not make the
   ambient Schmidt ranges Koopman-invariant and does not license the
   eigenrelation on the cross-paired entries of a determinant.  Thus the
   formal exterior rank-one tensor does not currently produce a physical
   typed norm-one relation.

5. Corollary 5.2 should impose `L_j/j -> infinity` and state the choice
   order explicitly: choose `L_j`; remove the finitely many lags below
   `j` and select a fixed `d_j in [j,L_j)` from the limiting modulated
   Fejer average; only then choose `m_j` so the fixed tests converge and
   `delta_(m_j) >> L_j`.  This supplies the claimed escaping lag and keeps
   all `2r` primitive times separated.

6. In Corollary 2.2, replace "every coefficient represents zero" by "the
   density (the displayed sum) vanishes `mu^r`-a.e."  Individual summands
   need not vanish unless independent tensor bases have first been chosen.

7. In Section 7.1, the coordinate joining is a factor of the
   Bernoulli-times-cycle construction, not automatically an extension of
   the cycle.  The cycle is visibly recovered by (7.5) when `rho != 0`.

8. Describe Theorem 5.1 as the modulated analogue of R-123.  Calling it an
   exact extension should be deferred until the lag-extraction quantifiers
   in item 5 are made explicit.

No claim here supplies or refutes a genuine separated-powers cluster with
a high-rank eigenphase.  Excluding that sector still requires an argument
that uses literal one-generator provenance.

## Supplemental audit: proposed complete-process rank-one exclusion

The proposed global-odd/Walsh argument is correct and closes items 2--3
for the Hadamard construction once it is added to Proposition 4.1.

Assume, after the modulus normalization of Lemma 3.1, that
`Z_0=product_i g_i(X_i)` with unit-modulus complete-role functions.  Flip
`Theta` while keeping every Bernoulli pad fixed.  This replaces the whole
anchor sign process `u_0` by `-u_0`, leaves every other role unchanged, and
replaces `Z_0` by `-Z_0`.  Hence

```text
g_0(-u_0,v_0)=-g_0(u_0,v_0)             mu-a.s.
```

Expand `g_0` in the Bernoulli Walsh basis of the complete anchor sign
track, with Hilbert-valued coefficients in the independent `v_0` track:

```text
g_0(u_0,v_0)=sum_(F finite) c_F(v_0) product_(t in F)u_(0,t).
```

Global oddness kills every even-cardinality `F`.  This is a countable
orthogonal `L2` sum.  Substitution into the joining is legitimate despite
its singular full-role law: the anchor marginal itself is exactly the
Bernoulli product law, so substitution preserves the `L2` error of every
Walsh partial sum.

For every surviving odd `F`, substituting

```text
u_(0,t)=Z_t product_(i=1)^s u_(i,t)
          (-1)^(<v_(1,t),v_(2,t)>),
Z_t=(-1)^t Z_0
```

extracts one common factor `Z_0`.  Cancelling it against the assumed
rolewise factorization leaves, on the product law of the remote roles and
`v_0`, a function which must have Schmidt rank one across
`role 1 | (v_0, roles 2,...,s)`.

The Walsh sectors for distinct `F` are mutually orthogonal on both sides
of this cut: a time in `F triangle F'` leaves an unmatched fair `u_1`
factor on the left and an unmatched fair `u_2` factor on the right.  Inside
one nonzero sector, the coordinatewise Hadamard expansion is the tensor
product of `|F|` copies of (4.6), so its exact Schmidt rank is
`M^|F|`.  Multiplication on the right by the nonzero coefficient
`c_F(v_0)` and by the remaining unit signs does not change that rank.
Because some odd `F` is nonzero and `M>1`, the orthogonal sum has Schmidt
rank at least `M`, contradicting rank one.

Thus, after inserting this argument, Proposition 4.1 genuinely excludes
every complete-process rolewise rank-one representative of its
period-two eigencharacter for each `M=2^k>1`.  It then does refute Target A
for abstract ergodic proper-product joinings at those ranks.  The wording
must still say `M=2^k` (or "arbitrarily large finite rank"), not every
integer rank greater than one.
