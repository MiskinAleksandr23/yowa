# R-707 — the biased hard-parity dichotomy closes the C4 endpoint

## 0. Verdict

R-706's remote-support separation and `r>=7` threshold are unnecessary.
The target C4 commutator already has a forbidden marginal bias.

Let the ordered hierarchy start from the proper-product joining at a least
failed order, let the base Walsh sign be fair, and suppose a hard relation

```text
product_(i<r) Q_i(X_i)=sigma                         (0.1)
```

lives in the actual physical oldest-role cut of `eta_(d+1)`.  Assume only
that the target `Q_0` is a signed four-cycle Boolean quadratic on four
distinct complete words.  The remote `Q_i` may be arbitrary role-local
sign functions; their supports may overlap the target and one another.

Pulling (0.1) over one target C4 edge in each of two address blocks gives
signs `K_i` in the oldest slabs of the single law `eta_(2d+1)` with

```text
product_(i<r)K_i=1.                                  (0.2)
```

Every proper family of the `K_i` is independent.  A general elementary
dichotomy says that a hard product of signs with every proper family
independent has either all means zero or all means of modulus one.  But the
target commutator has exact mean

```text
E K_0=1/16.                                          (0.3)
```

Its nonconstant Walsh terms use at most four labels in every chronological
axis, so R-700 transfers the iid `1/16` calculation for every `r>=5`.
This contradicts the dichotomy.

Therefore a literal physical signed-C4 hard line is impossible for every
`r>=5`, with no target/remote support-separation premise.  Quantitatively,
if the original hard relation has `L2` defect `epsilon`, then

```text
epsilon>=1/256.                                      (0.4)
```

The constants are depth- and address-independent for a fixed exact C4
payload.  This still does not expose a physical quadratic from the R-701
soft value and does not address the separate physical reductions at
`r=3,4`.

---

## 1. A proper-product hard-sign dichotomy

### Lemma 1.1 (exact dichotomy)

Let `r>=3` and let `Z_0,...,Z_(r-1)` be signs.  Assume every proper family
has the product of its one-variable marginal laws.  If

```text
product_(i<r)Z_i=1             almost surely,        (1.1)
```

then exactly one of the following holds:

```text
E Z_i=0 for every i;

|E Z_i|=1 for every i.                               (1.2)
```

#### Proof

Write `m_i=E Z_i`.  From (1.1),

```text
Z_i=product_(j!=i)Z_j.
```

The variables on the right form a proper family and are independent, so

```text
m_i=product_(j!=i)m_j                 for every i.   (1.3)
```

If one mean is zero and another is nonzero, apply (1.3) to the nonzero
one: its right side contains the zero mean, a contradiction.  Hence either
all means vanish or none does.

In the nonzero case put `P=product_i m_i`.  Multiplying (1.3) by `m_i`
gives

```text
m_i^2=P                              for every i.    (1.4)
```

Thus all `|m_i|` equal some `t>0`.  Taking moduli in the definition of
`P` and in (1.4) gives `t^r=t^2`.  Since `r>=3`, `t=1`.  QED.

The conclusion is special to proper-product marginals.  Pairwise
independence alone would not license the expectation of the `(r-1)`-fold
product in (1.3).

### Lemma 1.2 (a quantitative biased obstruction)

Keep the proper-product hypothesis and put

```text
delta=||product_i Z_i-1||_2.
```

If `r>=5` and `E Z_0=1/16`, then

```text
delta>=1/64.                                         (1.5)
```

#### Proof

Multiplying the defect by `Z_i` and taking expectations gives

```text
|m_i-product_(j!=i)m_j|<=delta.                      (1.6)
```

Put `c=m_0=1/16` and `R=product_(i>0)m_i`.  Suppose
`delta<c/4`.  The `i=0` instance of (1.6) gives

```text
|R|>3c/4,                                           (1.7)
```

so every remote mean is nonzero.  For `i>0`, multiply (1.6) by
`|m_i|` and use `product_(j!=i)m_j=cR/m_i` to obtain

```text
|m_i^2-cR|<=delta|m_i|<=delta,
|m_i|^2<c+delta<5c/4.                               (1.8)
```

Consequently, since `r-1>=4`,

```text
|R|<(5c/4)^((r-1)/2)<=(5c/4)^2<3c/4,               (1.9)
```

contradicting (1.7).  The last strict inequality is
`25c^2/16<3c/4`, valid at `c=1/16`.  Therefore
`delta>=c/4=1/64`.  QED.

---

## 2. The target C4 commutator bias

Let `S={s_0,s_1,s_2,s_3}` and

```text
Q_0(x)=1/2 sum_(j=0)^3 epsilon_j
                 x_(s_j)x_(s_(j+1)),
product_j epsilon_j=-1.                             (2.1)
```

Fix any cycle edge `A={s_j,s_(j+1)}`.  On an `S by S` fair sign matrix
`Z`, define

```text
K_0(Z)
 =product_(a in A)Q_0((Z_(a,s))_(s in S))
  product_(a in A)Q_0((Z_(s,a))_(s in S)).           (2.2)
```

Expand the four copies.  A constant Walsh term must make every matrix cell
occur an even number of times.  The two selected horizontal edges and two
selected vertical edges must therefore form a rectangle.  Its row and
column sets are both already `A`, so all four copies must select the same
edge `A`.  This is the unique constant term, of coefficient

```text
(epsilon_A/2)^4=1/16.                               (2.3)
```

Every other term is nonconstant.  All cells in (2.2) have both word
coordinates in `S`; hence every term uses at most four labels in every one
of the `2d` chronological axes.  In the literal one-role marginal
`eta_(2d)`, R-700's thin moment formula with centered base sign kills every
nonconstant term whenever `r>=5`.  Thus

```text
E_(eta_(2d))K_0=1/16.                               (2.4)
```

No remote support enters this calculation.

---

## 3. The same-source four-face relation

Write a cell of `eta_(2d+1)` as `(u,v,i)`, with `i` the actual oldest role.
For each of the two words `a in A`, fix the newest block `u=a` and pull
(0.1) to the remaining `(v,i)` face.  Multiply the two identities.  Repeat
after fixing the middle block `v=a`.  All four pullbacks coexist in the
single literal law by internal face projectivity.  Their constants give
`sigma^4=1`.

For every role put

```text
R_i=product_(a in A)Q_i((Y_i(a,v))_v),
C_i=product_(a in A)Q_i((Y_i(u,a))_u),
K_i=R_iC_i.                                          (3.1)
```

Every `K_i` is a sign, regardless of its support or Fourier degree, and the
four pulled relations give exactly

```text
product_(i<r)K_i=1.                                  (3.2)
```

The `K_i` are functions of the physical oldest slabs.  Since the hierarchy
starts from the least-order proper-product joining, every proper family of
those slabs has law `eta_(2d)` to the corresponding tensor power.  Hence
every proper family of the signs `K_i` is independent.  Lemma 1.1 applies,
but (2.4) is neither zero nor of modulus one.  This proves the exact
contradiction.

For an approximate original relation of defect `epsilon`, the unit-phase
telescoping inequality over the four face copies gives

```text
||product_i K_i-1||_2<=4 epsilon.                    (3.3)
```

Lemma 1.2 and (2.4) imply `4 epsilon>=1/64`, which is (0.4).

### Theorem 3.1 (unrestricted physical C4 endpoint)

Under the least-order proper-product, centered base-Walsh, literal physical
oldest-role, and fixed exact signed-C4 target hypotheses, no hard relation
exists for any `r>=5`.  Approximate defects have the uniform lower bound
`1/256`.  Remote payloads and their address overlaps are unrestricted.

### Corollary 3.2 (general biased commutator criterion)

The C4 algebra is needed only to compute (2.4).  More generally, take any
role-local target sign `F_0` and any finite face multiset `A`.  Pull a hard
role product over `A` in each of two address blocks and let `K_i` be the
resulting row/column commutator signs.  If the literal target marginal has

```text
0<|E K_0|<1,                                         (3.4)
```

then the hard relation is impossible: the pullbacks give
`product_i K_i=1`, every proper `K`-family is independent, and Lemma 1.1
forbids (3.4).  No property of the remote payloads is required.  This is a
criterion, not an assertion that an arbitrary target has a computable
nontrivial commutator bias.

---

## 4. Consequence for exact Boolean quadratic exposure

R-703 classifies every normalized homogeneous quadratic which is exactly
Boolean as either a pair monomial or a signed C4.

* If at least one role is a signed C4 and the hard relation can be rerooted
  to that actual physical oldest-role cut, Theorem 3.1 excludes it.
* If every role is a pair monomial and the complete pair addresses are
  globally injective, R-700 excludes the relation for `r>=5`.

Thus the exact Boolean-quadratic hard endpoint is closed at every physical
arity `r>=5`, subject only to the already explicit exposure, rerooting, and
monomial-address typing premises.  The former C4 overlap and `r=5,6`
firewalls are removed.

This does not prove that the honest R-701 scalar value exposes an exact or
near-Boolean physical quadratic, and it does not fix payloads across moving
depths.  Those remain earlier gaps.

---

## 5. Quantifier ledger

1. The marked row may be arbitrary signed and interlaced; no sorting,
   Cesaro limit, density-one set, or axis exchange is used.
2. Only four literal internal faces of one `eta_(2d+1)` are used.
3. Properness is invoked for every proper family of the physical oldest
   role slabs, not for newest complete faces.
4. The C4 target uses one fixed centered Walsh payload and four distinct
   complete words.  Its remote roles may overlap it arbitrarily.
5. The proof starts at `r=5` solely because `4<r` is needed for the target
   thin moment.  It makes no claim for `r=3,4`.
6. The exact dichotomy is abstract and sharp: the all-centered parity law
   and deterministic signs realize its two alternatives.

**Status.**  Exact and quantitative signed-C4 endpoint completed for
`r>=5`; independent audit pending.  The result supersedes R-706's
support-separation and `r>=7` restrictions.
