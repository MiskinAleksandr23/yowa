# Hostile audit of R-696: soft face-square program

## 0. Frozen verdict and repair history

The originally frozen primary report had SHA-256

```text
041591a5a86398fde77fca928d7e4fb755fadb469dadc8f4fd52706f3efffd7e
```

and is **REJECTED as written**, for three local scope overstatements:

1. its line 26 called the literal sign-coordinate realization the
   "smallest" program, although no minimality statement was proved (and a
   smaller Walsh-bit realization can carry a prescribed finite orthogonal
   family if literal independent sign coordinates are not required);
2. its lines 64 and 326--327 asserted the affine-code estimate for convex
   mixtures without saying that every component must separately satisfy
   Proposition 3.1's fair proper-role hypothesis;
3. its lines 93--100 and 434--489 used "full support" and "proper role
   marginals" without restricting those phrases to the collapsed
   three-bit `R`-role algebra.  The construction does not have full support
   on `Sigma_2` and does not supply the honest simultaneous `P/Q` address
   Gram laws.

These defects did not affect the finite arithmetic, but the unrestricted
mixture sentence was literally false: every probability law is a convex
mixture of affine point masses, whose defects can cancel only after
averaging.

The repaired primary report has SHA-256

```text
15370dd1f10b64217febe0271660430958cde7059d3ea9ac7618b46a550a7da7
```

It replaces "smallest" by "canonical literal sign-coordinate", restricts
the mixture assertion componentwise, and explicitly confines the relaxed
OA/full-support statement to the collapsed `R`-bit algebra while denying
an honest simultaneous `P/Q` claim.  On that repaired hash the verdict is
**ACCEPT**.

The primary checker retained SHA-256

```text
5a029a3ea14320f1660ce5997a7ca4183e2880ebd9138f0861cd720b43c2a8d9
```

and passes.  The independent checker for this audit is
`verify_audit_r696_soft_face_square.py`; it imports no primary code.

---

## 1. Atom-level typing and linearity

The repaired finite program is correctly typed.  For a matching `M` and
one oriented target edge, fair proper-role marginals put the target block
and the tensor product of the other `r-1` blocks in fixed finite `L2`
spaces.  In fixed bases its cochannel matrix is determined weakly by

```text
<C_(M,2) f,G>
 =sum_(z in Sigma_2) lambda_2(z) f(X_target(z))G(X_remote(z)).   (1.1)
```

Thus every entry of `C_(M,2)` is linear in the atomic weights.  A face
cochannel has the same formula after the coordinate pushforward of
`lambda_2`, hence is linear in the same weights.  The face pullbacks `J_a`
are fixed coordinate maps because all relevant one-role and proper remote
marginals are prescribed fair products.  Consequently both distinct
naturality equations

```text
C_2 J_a=J_a^(tensor(r-1)) C_1,
C_2^*J_a^(tensor(r-1))=J_aC_1^*                         (1.2)
```

are finite linear equations.  The second is not being inferred merely by
taking the adjoint of the first; it is the separate reverse/adjoint face
identity and is explicitly imposed.  Nonnegative atomic weights supply
order positivity.  Once a common positive law and the prescribed
marginals exist, conditional-expectation contractivity is automatic; a
moment-only compression would instead need the corresponding Gram/PSD
condition, exactly as the primary report warns.

The row and column restrictions commute on every atom, so the literal
square equation is licensed.  None of these statements says that an
arbitrary Hilbert tensor realignment is another role grouping.  To use a
third matching `R`, its proper-product law and both equations (1.2) must be
added.  The primary report preserves this distinction.

The variables `z_(x,a,b)` are a canonical literal coordinate realization
of the required orthogonal pair characters.  The repaired report makes no
minimal-atom claim.

---

## 2. Affine codes and address parity

Proposition 3.1 is correct.  Let `D` be the annihilator of an affine Haar
law and fix one `P`-role `e`.  If two words of `D` have the same
restriction to `e`, their nonzero difference is supported on the other
`r-1` roles.  Its character has Haar expectation of modulus one, while
the fair proper marginal on those roles forces every nontrivial character
to have expectation zero.  Hence restriction `D -> V|e` is injective.

A two-axis history has exactly one selected address at each endpoint of
`e`; there are `(r^2)^2=r^4` possible restrictions.  Therefore at most
`r^4` history words lie in `D`, and affine Fourier coefficients have
modulus at most one, giving

```text
|L| <= r^4/r^(2r)=r^(4-2r).                           (2.1)
```

The repaired convex-mixture statement has the necessary hypothesis:
every component is itself an admissible affine-code law.  Linearity and
the triangle inequality then preserve (2.1).  No assertion is made for a
mixture of individually inadmissible components.

For independent even parity at every address, the annihilator consists of
unions of complete `2r`-occurrence address columns.  A history word also
has weight `2r`, one coordinate in each occurrence row, so membership
would force it to be exactly one complete column.  Both address letters
would then be constant, contradicting transversality to `P` and `Q`.
Thus every summand has expectation zero and `L=0`.

---

## 3. Third-grouping nuclear ledgers

If a matching `R` is separately licensed with the full face package,
R-494's monochromatic-pair deletion can be rerooted at any `R`-role.
Since an `H_M` letter is nonconstant, a surviving letter must split every
`R`-edge.  The mask in the primary report therefore has rows indexed by
the `r(r-1)` ordered different-color assignments on the target edge and
columns indexed by such assignments on the other `R`-edges.  Its nuclear
norm is the sum of square roots of the integer Gram eigenvalues.  The
two-axis mask is a Kronecker product, so its nuclear norm is
`tau(P,R)tau(Q,R)` and the normalization is `r^(2r)`.

The audit checker independently rebuilt every mask.  It certified each
claimed spectrum without a floating eigensolver: for an integer Gram
matrix `G`, the product of the distinct claimed factors `(G-lambda I)` was
checked to vanish exactly, and exact trace moments fixed all
multiplicities by the Vandermonde argument.  Rational square-root
intervals of denominator `10^10` gave

```text
r=3: max_R tau(P,R)tau(Q,R)/3^6
       < 0.395371997205;
r=4: max_R tau(P,R)tau(Q,R)/4^8
       < 0.997975595276;
r=5: min_R tau(P,R)tau(Q,R)/5^10
       > 1.010982736592.                               (3.1)
```

There are respectively `3`, `15`, and `105` matchings containing the
fixed target edge.  For `r=5`, the seven advertised overlay types were all
present.  The colored graph `M union R` is a disjoint union of alternating
even cycles (allowing doubled edges); its sorted half-lengths together
with the half-length of the target component determine the marked colored
graph up to relabeling.  Hence one exact Gram certificate per type applies
to every matching of that type.  The minimizing product pairs
`(2;(2,3))` with `(5;(5))`, as claimed.

The quantifiers in (3.1) have the correct directions.  To obtain a strict
small-arity bound from every possible licensed grouping one needs the
worst case `max_R<1`.  To show that even the best single strengthened
third-grouping nuclear test cannot be strict at `r=5`, the stronger
negative statement is `min_R>1`.  The latter does not construct a tensor
in the intersection of all contraction balls; it only says these
individual nuclear-duality bounds leave room above one.  The primary
report states exactly that limited conclusion.

---

## 4. Collapsed OA stress

For `r=3`, direct enumeration gives `|H_P|=|H_Q|=168`.  Reconstructing the
six actual occurrence arrays as the target signs `a,b` at occurrences
`0,2` and the four remote arrays recorded in the checker gives exactly

```text
sum_(theta in H_P,eta in H_Q)
 product_x z_(x,theta(x),eta(x)) = 1552.              (4.1)
```

The two unused `z[0]` and `z[2]` rows in the primary checker are harmless
dead data: the explicit target arrays `a,b` are the rows used in (4.1).

Under the hard three-bit law, `g_0g_1g_2=1`, every pair of bits is uniform
and independent, and each history receives the factor `g_0g_1g_2=1`.
Mixing this law with uniform product measure by

```text
t=729/1552                                             (4.2)
```

therefore changes the normalized value `1552/729` to exactly one.  The
eight collapsed atoms have masses `(1+t)/8` on parity-one atoms and
`(1-t)/8` on parity-minus-one atoms, so this collapsed algebra has full
support.  Its pair marginals remain uniform.  For any target bit,

```text
E(g_0 | g_1,g_2)=t g_1g_2,                            (4.3)
```

so the unique centered singular value is `t<1`; there is no nonconstant
norm-preserved phase in this one-bit role algebra.

Every nominal target-address pair function is nevertheless only `+g_i`
or `-g_i`.  The `81 by 81` Gram matrix is an outer product of its sign
vector with itself and has rank one, whereas the honest R-502/R-664 role
block requires 81 distinct orthonormal pair characters.  The repaired
report also explicitly says that only the displayed collapsed `R`-bit
proper marginals are retained.  It makes no simultaneous honest `P/Q`
proper-marginal claim.  Thus this is a valid relaxed stress and not a
licensed positive completion.

---

## 5. Frontier and final classification

The repaired R-696 makes no endpoint or uniform-bound claim.  In
particular:

* `L=1` remains a proposed feasibility constraint, not an extraction from
  a bad row;
* the scaled polar tensor remains excluded by another cut;
* the `r=5` value above one in (3.1) is only failure of a particular
  nuclear estimate;
* the collapsed OA law fails the honest orthogonal address system;
* the supremum of the full positive simultaneous finite program is still
  unknown; and
* even a finite strict bound would leave the same-sequence dynamical
  extraction problem unresolved.

Accordingly, the exact finite formulation and the four obstruction
families are accepted on repaired hash
`15370dd1f10b64217febe0271660430958cde7059d3ea9ac7618b46a550a7da7`,
with no inference toward a completed universal multiple-mixing proof.
