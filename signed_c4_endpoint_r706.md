# R-706 — a same-source commutator endpoint for signed C4 hard lines

## 0. Verdict

There is a second exact hard endpoint beyond the monomial pair line of
R-700.  It covers the nonmonomial Boolean quadratic which survives the
near-Boolean classification, but presently only from arity `r>=7` and under
an explicit physical support-separation premise.

Let the ordered hierarchy start from the proper-product joining at a least
failed order and let the base Walsh sign be fair.  Suppose that in the
actual physical oldest-role cut of `eta_(d+1)` there is an almost-sure
relation

```text
product_(i<r) Q_i(X_i)=sigma,                       (0.1)
```

where every `Q_i` is a signed four-cycle Boolean quadratic on four distinct
complete words.  Choose one Fourier edge `A_0` of the target `Q_0` and
assume

```text
A_0 intersect supp(Q_i)=empty       for every i>0. (0.2)
```

Then (0.1) is impossible for every `r>=7`.

The proof pulls (0.1) over the two words of `A_0` in each of two address
blocks inside the single law `eta_(2d+1)`.  Instead of cancelling the target
as in the monomial case, it forms a row/column commutator sign `K_i`.  Under
iid fair cells its target mean is exactly `1/16`, while every remote mean is
zero.  All Fourier words involved use at most six labels per chronological
axis, so R-700's exact thin-moment formula transfers those iid means to the
literal ordered marginal when `r>=7`.  The hard relation says
`K_0=product_(i>0)K_i`; properness makes the remote roles independent and
therefore forces `E K_0=0`, a contradiction.

This is a conditional hard-branch extension.  It neither exposes a C4 line
from a soft response nor proves (0.2), and it leaves `r=5,6` open.

---

## 1. The signed C4 normal form

Let `S={s_0,s_1,s_2,s_3}` and read indices cyclically.  A signed C4
quadratic is

```text
Q(x)=1/2 sum_(j=0)^3 epsilon_j x_(s_j)x_(s_(j+1)),
epsilon_j in {+-1},       product_j epsilon_j=-1.   (1.1)
```

For every sign assignment `x`, `Q(x)` is again a sign.  Switching vertex
signs reduces (1.1), up to an overall sign, to

```text
Q_*(x)=1/2(x_0x_1+x_1x_2+x_2x_3-x_3x_0).           (1.2)
```

Indeed, if `x_0=x_2`, (1.2) equals `x_0x_1`; if `x_0=-x_2`, it equals
`-x_0x_3`.  The product condition in (1.1) is invariant under switching
and is exactly the frustrated-cycle condition.  Every such `Q` is centered
under iid fair cells because it is homogeneous of positive Walsh degree.

Fix a cycle edge `A={s_j,s_(j+1)}`.  On an `S by S` sign matrix `Z`, put

```text
K_(A,Q)(Z)
 =product_(a in A) Q((Z_(a,s))_(s in S))
  product_(a in A) Q((Z_(s,a))_(s in S)).           (1.3)
```

### Lemma 1.1 (the unique rectangle)

For iid fair entries of `Z`,

```text
E K_(A,Q)=1/16.                                     (1.4)
```

#### Proof

Expand the four copies of `Q`.  A surviving iid moment must give even
degree to every matrix cell.  The expansion chooses two horizontal C4
edges, one in each row indexed by `A`, and two vertical C4 edges, one in
each column indexed by `A`.  An even four-edge grid subgraph must be a
rectangle.  Its row set and column set are already both `A`, so all four
copies must choose the edge `A`.  This is the unique survivor.  Its
coefficient is `(epsilon_A/2)^4=1/16`.  QED.

There is also a disjoint rectangular version.  Let `A` be a two-word set,
let `S'` be a disjoint four-word set, and put

```text
K' =product_(a in A) Q'((Z_(a,s))_(s in S'))
     product_(a in A) Q'((Z_(s,a))_(s in S')).      (1.5)
```

The two displayed rectangles `A times S'` and `S' times A` are disjoint.
The first product is made from two independent centered copies of `Q'`,
so it has mean zero; it is independent of the second rectangle.  Hence

```text
E K'=0.                                             (1.6)
```

---

## 2. Literal two-block pullback

Write a cell of `eta_(2d+1)` as `(u,v,i)`, where `i` is the actual oldest
role.  Let `S_i subset [r]^d` be the four-word support of `Q_i` and let
`A_0 subset S_0` be the chosen target edge.

For each `a in A_0`, fix the newest `u` block at `a`.  Internal face
projectivity gives one copy of (0.1) on the remaining `(v,i)` face.  The
product of the two copies is

```text
product_(i<r) R_i=1,
R_i=product_(a in A_0) Q_i((Y_i(a,v))_(v in S_i)).  (2.1)
```

The constant is `sigma^2=1`.  Repeating the construction after fixing the
middle `v` block at the same two words gives, in the same ambient law,

```text
product_(i<r) C_i=1,
C_i=product_(a in A_0) Q_i((Y_i(u,a))_(u in S_i)).  (2.2)
```

All four face pullbacks coexist on one full-measure set.  Multiplying
(2.1) and (2.2) gives

```text
product_(i<r) K_i=1,          K_i=R_i C_i.          (2.3)
```

No axis has been permuted and no independent Markov completion has been
introduced.  Unlike R-700's monomial sandwich, the target does not cancel;
its nonzero commutator bias is the obstruction.

---

## 3. Thin transfer of the two different biases

Every Walsh monomial in `K_0` uses coordinate labels from `S_0` in both
address blocks, hence has width at most four in every chronological axis.
By (0.2), every monomial in a remote `K_i` uses labels from
`A_0 union S_i`, hence has width at most six in every axis.  For `r>=7`
all nonconstant monomials are strictly thin.

R-700 Lemma 3.2, applied term by term with the centered base sign, says that
the expectation of each `K_i` in its literal one-role marginal
`eta_(2d)` equals its constant Walsh coefficient, equivalently its iid fair
expectation.  Lemma 1.1 and (1.6) therefore give

```text
E_(eta_(2d)) K_0=1/16,
E_(eta_(2d)) K_i=0                    (i>0).         (3.1)
```

The remote oldest roles `1,...,r-1` form a proper family, so their joint
law is `eta_(2d)^(tensor(r-1))`.  Since every `K_i` is a sign, (2.3) implies

```text
K_0=product_(i>0)K_i                 almost surely.
```

Taking expectations and using remote independence gives

```text
1/16=E K_0=product_(i>0)E K_i=0,                   (3.2)
```

the desired contradiction.

### Theorem 3.1 (conditional signed-C4 exclusion)

Under the proper-product base, centered Walsh, physical oldest-role,
four-word C4, and edge-versus-remote-support separation hypotheses above,
no exact hard relation (0.1) exists for `r>=7`.

---

## 4. Quantifiers and remaining frontier

1. The signed marked row may have arbitrary positive, negative, or
   interlaced times.  Only literal face projectivity and inherited oldest-
   role properness are used.
2. The theorem is finite-depth and therefore also rules out a fixed exact
   relation at any moving sequence of depths.  No quantitative stability
   statement is claimed here.
3. The support premise (0.2) is stronger than global injectivity of one
   selected pair tuple.  A soft or rematricized exposure theorem must prove
   it, or replace this argument by one which tolerates overlaps.
4. At `r=6`, some remote Fourier monomials can use all six labels in an
   address axis; at `r=5` they can use the whole five-label axis.  Recursive
   properness does not determine those top moments.  The proof therefore
   stops sharply at `r>=7`.
5. Static positivity is insufficient.  Under iid role arrays, the density
   `1+product_i Q_i` has every proper role marginal product and imposes the
   hard relation `product_i Q_i=1`.  It lacks the persistent literal
   two-block face hierarchy used above and is not a dynamical
   counterexample.
6. The pair-character endpoint of R-700 remains stronger at `r>=5`.  R-706
   is relevant only if a near-Boolean quadratic exposure produces the
   signed-C4 exception instead of a monomial pair.

**Status.**  Conditional exact C4 hard endpoint proved for `r>=7` under
edge-versus-remote-support separation.  Physical exposure, overlaps,
approximate stability, and arities `r=5,6` remain open.
