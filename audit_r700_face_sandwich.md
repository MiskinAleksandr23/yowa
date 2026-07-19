# Independent hostile audit of R-700 — the same-source face sandwich

## 0. Verdict

**ACCEPT the conditional face-sandwich theorem, with mandatory scope
wording.**  The central construction is correct: a hard Walsh pair relation
which already lives in the actual oldest-role cut of `eta_(d+1)` has two
families of pullbacks inside the single literal law `eta_(2d+1)`.  Arbitrary
internal face projectivity, not an exchange of ordered limits, puts the two
tensor orientations there simultaneously.  Their target blocks cancel, the
remote oldest slabs have their certified product law, and R-697 excludes the
nonzero width-four residual for `r>=5`.

The frozen report must not be read without the following hypotheses, which
are present in its Section 1/provenance firewall but are too compressed in
the opening paragraph and in the standalone wording of Theorems 3.1 and 5.1:

```text
(A) eta_1 is a proper-product r-joining (equivalently, in the intended
    argument T is already mixing through order r-1 and r is the least
    failed order), and this properness is inherited in the oldest axis;

(B) the hard line is a bounded Walsh pair line in the actual oldest-role
    physical cochannel, not merely a norm-one vector after an occurrence
    rematricization or in an independently resampled Markov completion;

(C) the moving-depth estimate uses one fixed payload family with a fixed
    positive remote bias gap.  For role-specific signs the exact gap is
    1-product_(i>0)|m_i|^8; a nondegenerate target sign alone is irrelevant
    because the target cancels.
```

Without (A), the unqualified sentence “no literal ordered one-`T` hierarchy”
is false.  For example, for the identity transformation every complete cell
is the same point, every two-cell Walsh character is one, and disjoint
formal pair addresses can be chosen at large enough depth.  The intended
least-failed-order hierarchy excludes this example and supplies (A), but the
registry entry should state that premise explicitly.

Subject to (A)--(C), I found no mathematical defect.  In particular, R-435
and R-500 do not block this argument: they prohibit productness of complete
newest faces and independent resampling of a synchronized kernel.  R-700
uses neither.  It uses equality of one face marginal at a time, intersects
four full-measure pullbacks, and invokes productness only after deleting the
target oldest slab.

This is therefore a genuine conditional hard-branch advance, not a proof of
multiple mixing.  The first-response extraction, physical typing of an
arbitrary R-502/rematricized equality vector, soft-to-hard exposure, and the
`r=3,4` cases remain open.

The audited frozen inputs are

```text
643dc84f69cf794cdbcb2dde25cfbdbb7514caf63688ab67807c541f2f4e82a4
    same_source_face_sandwich_r700.md
5346e6b742cbe86e064a9beb5eb2d6c81b7a768e7580dfdd6130f8b205f7668a
    verify_r700_same_source_face_sandwich.py
```

The primary checker passes.  The independent checker additionally verifies
174 arbitrary internal/block face laws on a literal signed finite sum grid,
all 91 thin characters in an exact biased nonproduct recursively proper
depth-two law, the `r=3,4,5` kernel boundary, and the four-face error
inequality.

---

## 1. Arbitrary internal face projectivity

Write the axes newest-to-oldest and let

```text
eta_D=lim_m (Gamma_(D-1,m))_*eta_(D-1),
Gamma_(D-1,m)z=(S_(D-1)^(p_i(m))z)_(i<r).           (1.1)
```

For the newest axis, fixing label `a` gives

```text
pi_(1,a) Gamma_(D-1,m)z=S_(D-1)^(p_a(m))z.          (1.2)
```

Diagonal invariance of `eta_(D-1)` makes its law exactly `eta_(D-1)` for
every finite `m`; no asymptotic mixing is used.  For an older axis `q>1`,
the pointwise identity is

```text
pi_(q,a) Gamma_(D-1,m)
   =Gamma_(D-2,m) pi_(q-1,a).                        (1.3)
```

If the older face of `eta_(D-1)` is `eta_(D-2)` by induction, pushing
(1.3) forward and taking the one licensed outer limit gives `eta_(D-1)`.
This proves every single-face statement.  Repeating it proves every block
face, and the restriction maps commute because they fix different tuple
coordinates.

The finite-time check is even more direct.  A complete word has time

```text
tau_w=sum_q p_(w_q)(m_q).                            (1.4)
```

Fixing an internal letter `w_q=a` adds the same signed integer
`p_a(m_q)` to every retained cell.  Invariance deletes that common
translation.  This reasoning is insensitive to negative, positive, or
interlaced marked times.  My checker verifies the resulting equality of
whole finite-grid laws for every nonempty proper block of four axes and all
its label assignments, using four unrelated signed rows.

This lemma is only marginal projectivity.  It does not permute the
chronological axes, assert that two complete faces are independent, or
identify two conditional completion kernels.  It is therefore fully
compatible with the R-151/R-435 orientation ledger.

---

## 2. Reconstruction of the sandwich

Let the original physical relation be

```text
F=product_(i<r) chi_(a_i)(X_i)=sigma
                                      eta_(d+1)-a.s., (2.1)
```

where the role index is the actual oldest axis, every `a_i` is a two-word
incidence in the remaining `d` axes, and `A_i=supp(a_i)`.  In
`eta_(2d+1)` write a cell as `(u,v,i)`.

For each `u in A_0`, the `(v,i)` face has law `eta_(d+1)`.  Pulling (2.1)
to the two such faces and multiplying produces, in role `i`,

```text
A_0 times A_i.                                       (2.2)
```

The scalar is `sigma^2=1`.  Likewise, for each `v in A_0`, the `(u,i)`
face has the same inherited law; the second product produces

```text
A_i times A_0.                                       (2.3)
```

There are four pullbacks in total.  Each is an ordinary measurable
function on the one source `eta_(2d+1)`, so their four full-measure sets
may be intersected.  Correlation, or even equality, between the chosen
faces would not invalidate this step; no independence among them is used.

Multiplying (2.2) and (2.3) cancels role zero because both target supports
are `A_0 times A_0`.  For every remote role the exponent is exactly

```text
b_i=a_0 tensor a_i+a_i tensor a_0.                   (2.4)
```

If the complete occurrence addresses are globally injective, `A_0` and
`A_i` are disjoint.  The two rectangles in (2.4) are then disjoint,
`b_i` is nonzero of weight eight, and every one of its `2d` chronological
widths is at most four.

This also audits the constant sign.  An original `sigma=-1` causes no
problem: each directional product squares it, and the final residual has
constant `+1`.

---

## 3. Oldest-role productness and the R-435 boundary

The remote variables in the residual are the actual oldest slabs
`Y_i` of `eta_(2d+1)`.  Assumption (A) gives the base proper-role law.
At a finite new outer graph stage, `Gamma` acts separately on each oldest
slab.  A proper product of source slabs is therefore sent to the product of
their graph-image laws; weak convergence of a finite product gives the
product of the limiting one-slab law.  Induction yields

```text
Law((Y_i)_(i in J))=eta_(2d)^(tensor |J|)
                              for every proper J subset [r]. (3.1)
```

After target cancellation, `J={1,...,r-1}` is proper.  Hence

```text
1=product_(i>0) |E_(eta_(2d)) chi_(b_i)|.            (3.2)
```

Every factor has modulus at most one, so every remote character is
deterministic.  R-697 applies to its literal marginal `eta_(2d)`.

Nothing in this step assigns a product law to the two newest/middle face
families used in Section 2.  They only supplied almost-sure identities.
Thus the argument does not cross the R-435 prohibition.  It also never
forms an independently resampled Markov square, so the R-500 synchronized
source warning is not triggered.

---

## 4. Exact thin moments, including biased payloads

The quantitative strengthening of R-697 is correct.  Let `beta_j` be the
oldest-axis slices of a character `beta`.  Strict thinness makes the set of
nonempty slices a proper label set.  Equation (3.1) therefore gives

```text
E chi_beta=product_j E chi_(beta_j).                 (4.1)
```

Every slice remains strict-thin in each inherited axis.  Induction reaches
the one-cell base and gives, without centering,

```text
E_(eta_D) chi_beta=(E_mu z)^wt(beta).                (4.2)
```

The proof works for every biased nondegenerate sign: no symmetry of the
base law is used.  My independent exact model starts from
`P(z=1)=2/3`, then adds a nonzero pure three-slab interaction at each of
two levels.  Every proper oldest-slab marginal is exactly product, both
higher laws are genuinely nonproduct, and rational enumeration gives
`E chi_beta=(1/3)^wt(beta)` for all 91 characters which are thin in both
axes.

For a fixed role-specific sign `z_i`, the same induction gives

```text
E chi_(b_i)=m_i^8,             m_i=E z_i.            (4.3)
```

This does not cover an arbitrary quadratic Hoeffding vector, an arbitrary
unit pair function, or payload readers that vary by complete address.  It
covers precisely the fixed cell-Walsh class stated in R-700.  The sentence
that the one-sign notation “loses no generality” should be read only inside
that rolewise fixed Walsh class.

---

## 5. Approximate hardening and quantifiers

Normalize each of the four pulled face phases by `sigma`.  If they are
`v_1,...,v_4`, then each has target one and

```text
|v_1 v_2 v_3 v_4-1| <= sum_(j=1)^4 |v_j-1|.         (5.1)
```

Each pullback has the same `L2` defect as the original relation because
its face marginal is exactly `eta_(d+1)`.  Minkowski therefore gives

```text
||R-1||_2 <= 4 epsilon.                              (5.2)
```

This constant is valid (and conservative for real signs).  No independence
among the four face phases is required.  Oldest-role productness and (4.3)
give

```text
E R=product_(i>0)m_i^8.                              (5.3)
```

Since the right side is nonnegative, (5.2) implies the advertised bound

```text
1-product_(i>0)|m_i|^8 <= 4 epsilon.                 (5.4)
```

Depth and pair addresses may move because neither the weight eight nor the
width-four estimate depends on depth.  The payload family may not move
toward determinism.  For one common fixed nondegenerate sign, the left side
is `1-|m_z|^(8(r-1))>0`.  For role-specific payloads, the exact necessary
condition is the uniform positive gap in (5.4); in particular, it is enough
that at least one fixed **remote** sign is nondegenerate.

The original row quantifier is unchanged.  Face projectivity uses only
invariance, and the optional finite-cell diagonal lemma uses absolute time
differences.  Its triangular choice of indices follows the nesting order
and only identifies one already-defined scalar iterated limit; it does not
claim convergence of a whole reversed grid law.  Arbitrary signed rows are
therefore handled at the stated conditional scope.

---

## 6. Small arities and exact frontier

For `r>=5`, every residual width is at most four and hence strictly smaller
than `r`.  R-697's recursive theorem excludes deterministic nonzero
residuals.

The strict threshold cannot be lowered by this argument.

* At `r=3`, the R-697/R-394 pairs give nonzero weight-eight residuals in
  `V_4^perp`; at least one chronological axis uses all three labels.  My
  checker reconstructs both residual annihilators exactly.
* At `r=4`, complementary pairs in one four-cell line are disjoint aliases.
  Their square residual is deterministic in the tensor-code law and reaches
  width four exactly.
* At `r=5`, the R-693 address pairs give weight eight, width at most four,
  and a residual which does not annihilate `W_5^(tensor 4)`.

Thus R-700 supplies no `r=3` or `r=4` physical closure.  Nor does it turn
the R-502 norm-one equality case into the hypothesis of Theorem 2.1: an
occurrence rematricization can group tensor legs differently from the
physical oldest-role cochannel.  That typing step remains a separate
theorem-strength gap, exactly as the frozen note says.

---

## 7. Registration recommendation

Register R-700 as **completed conditional hard-branch provenance**, with
the registry wording explicitly including:

```text
least-failed/proper-base ordered hierarchy;
literal physical oldest-role Walsh pair line;
globally disjoint complete pair addresses;
r>=5;
fixed payload with a uniform remote nondegeneracy gap.                  (7.1)
```

Do not register it as a common-square theorem for arbitrary Markov equality
vectors, arbitrary pair functions, or an arbitrary ordered hierarchy with
no proper-base assumption.  Under (7.1), the core proof is accepted and no
repair to its face-sandwich algebra is needed.
