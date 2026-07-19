# Independent hostile audit of R-713 (`cyclic_group_square_r713`)

## 0. Audit verdict

The exact theorem and the robust total-variation ledger in R-713 are
correct under their displayed hypotheses.  The `D_8` disagreement
probability at `r=3` is exactly `3/8`; the same value holds for
`D_8 x C_2`.  No mandatory mathematical correction to the frozen primary
or checker was found.

The novelty and scope must remain narrow.

1. The exact square is the ordered-group specialization of the registered
   R-099 sum-grid medial theorem.  It is not a new general hard-endpoint
   mechanism.  Its new use here is to test the proposed `D_8 x C_2` MPS
   stress and to attach the quantitative `3/8`/TV ledger.
2. The theorem requires the same canonically ordered graph operation on
   both literal axes and an iid open corner (or the stronger proper-slab
   hypothesis used in R-713).  Local role properness alone does not supply
   these facts.
3. It excludes a hard nonabelian ordered-group graph at depth two.  It does
   not prove a soft quadratic exposure theorem, does not control the TV or
   line-error terms from a large crossed response, and does not exclude
   arbitrary axis-dependent parastrophes or stochastic channels.

With those qualifications, R-713 is safe to register as the exact cyclic
firewall for the new finite-group stress.

---

## 1. Frozen-source integrity

The audited manifest is

```text
cyclic_group_square_r713.sha256
```

and records

```text
bb94187aaf18437fbd12998d0cd1a4a1518fd38987aeca704fc914fbe7e964c8
    cyclic_group_square_r713.md
9d6e58c5ad6cbe418fc859b62576692f51062c7272c9b41dd9754e332cedca12
    verify_r713_cyclic_group_square.py.               (1.1)
```

The hostile checker verifies these hashes before running its independent
calculations.  This audit does not edit either frozen source.

---

## 2. Exact hypothesis ledger

Write `s=r-1` and let

```text
lambda_G=Law(g_0,g_1,...,g_s),
g_1,...,g_s iid Haar(G),       g_0=g_1...g_s.         (2.1)
```

R-713 assumes for an array `X_(a,i)`, `0<=a,i<=s`:

```text
H_row: every row has law lambda_G, target column 0;
H_col: every column has law lambda_G, target row 0;
H_slab: columns 1,...,s are independent copies of lambda_G.  (2.2)
```

The target and order in (2.2) are substantive.  They give pointwise

```text
X_(a,0)=X_(a,1)...X_(a,s),
X_(0,i)=X_(1,i)...X_(s,i),                           (2.3)
```

with increasing indices in both products.  R-713 is not claiming that an
arbitrary choice of inversions, reversal, or axis-dependent quasigroup
operation can be replaced by (2.3).

The iid interior deduction is exact.  In a fixed remote column `i>=1`,
the roles `a=1,...,s` are the remote marginal of (2.1), hence iid Haar.
Hypothesis `H_slab` makes those `s`-tuples independent for distinct `i`.
Therefore

```text
Y=(X_(a,i))_(1<=a,i<=s) ~ Haar(G)^(s^2).             (2.4)
```

For the intended cyclic hierarchy, `H_slab` is not inferred from one-face
projectivity.  It is supplied by properness of the `s` remote oldest-role
slabs.  If that proper-slab assertion is absent, the theorem cannot be
invoked.

The theorem can equivalently replace `H_slab` by the weaker direct
assumption (2.4).  No other independence is used.

---

## 3. Independent corner reconstruction and order check

For an interior matrix `y=(y_ai)`, the non-target rows and columns in
(2.3) force

```text
A_a=y_(a,1)...y_(a,s),
B_i=y_(1,i)...y_(s,i).                               (3.1)
```

The target column computes

```text
X_(0,0)=A_1...A_s
       =product_(a=1)^s product_(i=1)^s y_ai=:R(y),  (3.2)
```

whereas the target row computes

```text
X_(0,0)=B_1...B_s
       =product_(i=1)^s product_(a=1)^s y_ai=:C(y).  (3.3)
```

The row-major/column-major labels and their order in the frozen primary are
therefore correct.

Because (2.4) has full support on the finite set `G^(s^2)`, equality almost
surely implies `R(y)=C(y)` for every deterministic interior `y`.  For
`s>=2`, set

```text
y_(1,2)=u,       y_(2,1)=v,
all other y_ai=e.                                    (3.4)
```

Then

```text
R(y)=uv,              C(y)=vu.                       (3.5)
```

Thus every `u,v` commute.  This proves the stated conclusion `G` abelian.

The result uses no compactness, limit exchange, representation theory, or
classification theorem after (2.2) has been granted.  Conversely, it
cannot be run from the local graph law alone: the common depth-two array
and its iid interior are the entire extra input.

---

## 4. Cross-check with registered R-099

The registered source

```text
quasigroup_associativity_notes.md                    (R-099)
```

constructs, from one separated off-diagonal row and two iterated scales,
an `r by r` sum grid.  Its Theorem 2.1 gives:

```text
every row and column has the same graph law lambda;
the non-target s by s corner is iid product.          (4.1)
```

Its Corollary 3.1 then forces the medial identity

```text
F(F(each row))=F(F(each column)).                    (4.2)
```

Relabel R-099's target role `s` as role `0`, preserving the order of the
`s` remote roles.  Take

```text
F(g_1,...,g_s)=g_1...g_s.                            (4.3)
```

Equations (4.1)--(4.3) become exactly (2.2)--(3.3).  For `s=2`, R-099's

```text
(a*b)*(c*d)=(a*c)*(b*d)                              (4.4)
```

with `*=group multiplication` reduces, after left and right cancellation,
to `bc=cb`.  For general `s`, the sparse substitution (3.4) gives the same
conclusion.

Hence the exact part of R-713 is not independent of the established
medial mechanism in the sense of mathematical novelty.  It is a clean
finite-group application of it.  What R-713 newly contributes to the live
branch is:

```text
* the direct hypothesis crosswalk for the proposed cyclic D8 lift;
* the explicit oldest-face/local-face firewall; and
* the robust TV plus exact 3/8 quantitative ledger.                  (4.5)
```

R-099 derives its grid from common-source off-diagonal provenance.  R-713
instead assumes the depth-two row/column/proper-slab package.  It must not
be read as deriving that package from abstract local properness.

---

## 5. Robust TV ledger

Let `nu` be the interior law, let `U` be iid Haar on `G^(s^2)`, and use the
standard convention

```text
d_TV(nu,U)=sup_A |nu(A)-U(A)|.                       (5.1)
```

Let `E_1,...,E_(2r)` be the individual row/column equation-failure events,
and let

```text
A={y:R(y)!=C(y)}.                                    (5.2)
```

All `2r` line equations holding implies `A^c`, by the substitutions in
Section 3.  Therefore

```text
nu(A)<=P(union_l E_l)<=sum_l epsilon_l.              (5.3)
```

Since `A` is an interior event, (5.1) gives

```text
q_(G,r)=U(A)<=nu(A)+delta
        <=delta+sum_l epsilon_l.                     (5.4)
```

There is no independence assumption on the failures.  The coefficient of
`delta` is one under convention (5.1), and the union-bound coefficients are
also one.  Thus the frozen robust inequality has the correct constants.

For uniform bounds `epsilon_l<=epsilon`, (5.4) implies

```text
epsilon >=(q_(G,r)-delta)/(2r)                       (5.5)
```

whenever the numerator is positive.  At `G=D_8,r=3,delta=0`, at least one
of the six line equations has failure probability at least `1/16`.

What remains missing in the exposure program is any theorem which bounds
`delta` and the `epsilon_l` from the raw near-unit quadratic response.
R-713 does not assert such a theorem.

---

## 6. Exact `D_8` and `D_8 x C_2` count

At `r=3`, write the four interior entries in row order as
`a,b,c,d`.  Then

```text
R=abcd,       C=acbd,
R=C iff bc=cb.                                       (6.1)
```

For a finite group, the commuting probability is

```text
P(bc=cb)=k(G)/|G|,                                   (6.2)
```

because the number of commuting ordered pairs is
`sum_b |C_G(b)|=|G| k(G)`.  The order-eight dihedral group has five
conjugacy classes, of sizes

```text
1,1,2,2,2.                                           (6.3)
```

Therefore

```text
P(commute)=5/8,       q_(D8,3)=3/8.                  (6.4)
```

The extra `C_2` factor is central.  Two elements of `D_8 x C_2` commute
exactly when their `D_8` components commute, so

```text
q_(D8 x C2,3)=3/8                                    (6.5)
```

as well.  The hostile checker obtains (6.4)--(6.5) by direct enumeration,
not by importing the primary's conjugacy-class routine.

---

## 7. Scope and nonconclusions

The accepted implication is

```text
same ordered hard group graph on both axes
+ iid full-support open corner
=> group abelian.                                    (7.1)
```

It does not say:

```text
local proper group graph alone => a common square;
selected internal faces => proper oldest-role slabs;
large soft MPS response => small TV/line defects;
different axis parastrophes => the exact word identity (3.5);
arbitrary hard quasigroup => group commutativity;
nonabelian local graph stress => off-diagonal counterexample.         (7.2)
```

For a deterministic full-Latin quasigroup with the genuine R-099 grid,
the correct general conclusion is mediality, followed only under the
registered strictness hypotheses by affine classification.  R-713 needs
none of that classification because ordinary group multiplication plus
mediality already forces commutativity.

The coordinatewise `D_8 x C_2` construction remains a valid local typed
stress: its external roles stay external and its internal address faces
commute with the graph channel.  Flattening an external role as the oldest
address coordinate changes its face law to fair product.  R-713 detects
precisely the impossible claim that this face were again the same hard
nonabelian graph law.

---

## 8. Independent reproducibility

The companion checker

```text
verify_audit_r713_cyclic_group_square.py
```

independently:

* verifies the frozen R-713 hashes;
* constructs `D_8` from a rotation/reflection presentation rather than the
  primary's signed-permutation generator;
* counts all commuting pairs and all `8^4` row/column interiors;
* repeats the count for `D_8 x C_2`;
* checks the exact product orientation and a sparse noncommuting corner;
* verifies the TV/union-bound arithmetic and the `1/16` corollary; and
* checks the R-099 target relabeling and mandatory scope statements.

All finite calculations use exact integer or rational arithmetic.
