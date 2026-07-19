# R-492: recursive bounded-core stress and the first cochannel failure

## 0. Scope and outcome

Fix `r>=5` and put `s=r-1`.  R-478 leaves only the all-disjoint
`v=2r` part of the quadratic top coefficient.  R-493 proves that this
coefficient is product-uniformly integrable and that centered clipping at
level `B` has error `O(B^(-gamma))`, where

```text
gamma=r-2-1/(r-1)>0.                                (0.1)
```

The present note audits a natural attempt to put a persistent defect into
that bounded core.  The attempt is useful because it satisfies much more
than a generic pairwise-independent coupling:

1. every proper newest-slab marginal is exactly product;
2. all complete-sum moments of degree `<2r` follow the independent
   normalized-sum recursion;
3. the quadratic complete-sum observable has the exact newest-face
   regression `E(q_(d+1)|F_d^0)=r^(-1)q_d`;
4. its full `r`-role quadratic coefficient is bounded away from zero, and
   sufficiently large fixed centered clips retain that defect;
5. after adding an iid time coordinate, every one-role system is
   Bernoulli and its fixed stationary windows obey the corresponding
   independent local laws.

The construction is nevertheless not a coherent ordered one-row
hierarchy.  Its conditional-expectation cochannel is rank one with a new
depth-dependent detector.  The R-151 forward identity would force that
detector to lie in the old zero face, whereas it has strictly positive
conditional variance over that face.  The adjoint reducing identity fails
for the same reason.  This is the first exact physical axiom which rejects
the stress.  In particular, clipping and ordinary weak compactness do not
turn the endpoint into a product theorem; they leave a bounded core on
which chronological cochannel coherence is still essential.

---

## 1. Recursive probability hierarchy

Let `Omega_0={-1,1}` with fair measure and let `h(x)=x`.  Recursively write

```text
Omega_(d+1)=Omega_d^r,
S_(d+1)(x_0,...,x_(r-1))
  =r^(-1/2)sum_(a<r)S_d(x_a),
S_0=h,
q_d=S_d^2-1.                                        (1.1)
```

The first extension is product:

```text
eta_1=eta_0^(tensor r).                             (1.2)
```

For `d>=1`, let

```text
theta(t)=t/(1+|t|),
psi_d=theta(q_d)-int theta(q_d)deta_d.               (1.3)
```

Thus `psi_d` is centered, `||psi_d||_infinity<=2`, and it is invariant
under simultaneous sign reversal of every depth-`d` leaf.  Fix

```text
0<delta<2^(-r),                                     (1.4)
```

and define

```text
deta_(d+1)/d(eta_d^(tensor r))
 =1+delta product_(a<r)psi_d(x_a).                  (1.5)
```

The density lies strictly between `1-delta 2^r` and
`1+delta 2^r`.  Its integral is one because `int psi_d=0`.

### Proposition 1.1 (proper slabs and symmetry)

For every `d>=1`, every proper family of the `r` newest slabs under
`eta_(d+1)` has product law.  Every slab has marginal `eta_d`, and
`eta_d` is invariant under global leaf-sign reversal.

#### Proof

When at least one slab is omitted, integration of the perturbation in
(1.5) over that slab supplies the factor `int psi_d=0`.  What remains is
the corresponding marginal of `eta_d^(tensor r)`.  Global reversal fixes
`q_d` and `psi_d`, so induction from the fair sign law proves the symmetry.
QED.

The same argument gives a useful one-cell fact.  If `H_u` is any one leaf
sign, global reversal interchanges `H_u=1` and `H_u=-1` while fixing
`psi_d`.  Hence

```text
E(psi_d|H_u)=0.                                     (1.6)
```

Consequently an `r`-tuple containing one leaf from each newest slab has
product law even after the perturbation.  More generally, induction using
proper newest slabs and (1.6) gives product law for every set of at most
`r` distinct leaves.  Thus the stress does not fail at the elementary
R-172 off-axis leaf test; it fails at the cochannel consistency audited in
Section 4.

---

## 2. Exact low moments and a persistent quadratic endpoint

### Proposition 2.1 (the perturbation starts at slab degree `2r`)

For every polynomial `P` of one variable with `deg P<2r`,

```text
int P(S_(d+1))deta_(d+1)
 =int P(r^(-1/2)sum_(a<r)S_d(x_a))
          deta_d^(tensor r).                        (2.1)
```

#### Proof

Expand `P(r^(-1/2)sum_aS_d(x_a))` into slab monomials.  In a perturbative
term, exponent zero in one slab gives `int psi_d=0`.  An odd exponent in
one slab gives zero by global sign reversal, since `psi_d` is even.  Thus
every slab must have even exponent at least two.  Such a monomial has
total degree at least `2r`, outside the stated range.  QED.

It follows that the moments of `S_d` through degree `2r-1` are exactly the
moments obtained by repeated normalized summation of independent fair
signs.  In particular,

```text
int S_d^2deta_d=1,
int S_d^4deta_d=3-2r^(-d),
int q_d^2deta_d=2(1-r^(-d)),                         (2.2)
```

and, with `p=r-1`,

```text
sup_d||q_d||_p<infinity.                            (2.3)
```

For (2.3), use `|q_d|^p<=C_p(1+|S_d|^(2p))` and
`2p=2r-2<2r`.

### Proposition 2.2 (nonzero full quadratic coefficient)

For `d>=1`, set

```text
K_d=int_(eta_(d+1))product_(a<r)q_d(x_a).           (2.4)
```

Then

```text
K_d=delta [int q_d psi_d deta_d]^r
   =delta [int q_d^2/(1+|q_d|)deta_d]^r.            (2.5)
```

Moreover `inf_(d>=1)K_d>0`.

#### Proof

The product part of (1.5) gives zero because `int q_d=0`.  The
perturbation factors over the slabs, proving the first equality.  Since
subtracting the mean of `theta(q_d)` does not change its pairing with the
centered `q_d`, the second equality follows from
`q theta(q)=q^2/(1+|q|)`.

To make positivity uniform, put

```text
v=2(1-r^(-1))<=inf_(d>=1)int q_d^2,
Q=sup_d||q_d||_p.
```

Choose `M` so that `Q^pM^(-(p-2))<=v/2`.  Then

```text
int q_d^2/(1+|q_d|)
 >=(1+M)^(-1)int_(|q_d|<=M)q_d^2
 >=v/[2(1+M)].                                      (2.6)
```

Substitution in (2.5) proves the claim.  QED.

Because `h^2=1`, the one-cell part cancels and

```text
q_d=2r^(-d)sum_(u<v)H_uH_v.                         (2.7)
```

Thus the defect lives in a genuine quadratic complete-sum observable.
R-493's proper-face clipping lemma applies with `p=r-1`.  Equations
(2.3)--(2.6) therefore imply that one fixed sufficiently large clipping
level `B` satisfies

```text
inf_(d in an infinite set)
 |int product_a(c_B(q_d)-int c_B(q_d))|>0.          (2.8)
```

There is no rare-spike or loss-of-uniform-integrability explanation for
the defect.

---

## 3. Exact scalar newest-face regression

Let `F_d^0` be the sigma-algebra of the zero newest slab in
`Omega_(d+1)`.  Expanding (1.1) gives

```text
q_(d+1)
 =r^(-1)sum_(a<r)q_d(x_a)
   +(2/r)sum_(a<b)S_d(x_a)S_d(x_b).                 (3.1)
```

### Proposition 3.1 (quadratic regression)

For every `d>=1`,

```text
E_(eta_(d+1))(q_(d+1)|F_d^0)=r^(-1)q_d(x_0).       (3.2)
```

#### Proof

Under the product part of (1.5), centering and sign symmetry kill every
term in (3.1) except `r^(-1)q_d(x_0)`.  In a perturbative integral against
an arbitrary bounded `F_d^0`-measurable test, a monomial in (3.1) touches
at most two slabs.  Since `r>=5`, at least one untouched slab contributes
`int psi_d=0`.  Hence the perturbation contributes zero.  QED.

This is the exact scalar identity used in the quadratic shell ledger.  It
shows why a compactness argument retaining only the joint laws of the
`q_d` and their old-face regressions cannot reject this stress.

Adding an independent time index `n in Z` and taking iid copies of the
whole depth hierarchy makes every `(Omega_d,eta_d,S_d^time)` a Bernoulli
shift.  The variables `S_d(n)` have iid stationary time windows, and all
the fixed low-degree Gaussian moment constraints in Proposition 2.1 hold
jointly in time.  Every proper family of newest role processes is product.

---

## 4. The first exact failure: R-151 cochannel reduction

Let

```text
C_d:L2_0(eta_d)->L2_0(eta_d)^(tensor s)             (4.1)
```

be the conditional-expectation cochannel of the first slab against the
other `s` slabs in `eta_(d+1)`, and let `B_d=C_d^*`.  Formula (1.5) gives,
for centered `f`,

```text
C_df=delta <f,psi_d> psi_d^(tensor s).              (4.2)
```

Let

```text
J_d:L2(eta_(d-1))->L2(eta_d)                        (4.3)
```

be pullback from the zero newest slab.  A literal ordered one-row
hierarchy obeys both R-151 identities

```text
C_dJ_d=J_d^(tensor s)C_(d-1),
B_dJ_d^(tensor s)=J_dB_(d-1).                       (4.4)
```

The recursive stress obeys neither identity.

### Lemma 4.1 (the new detector is not an old-face function)

For every `d>=2`,

```text
psi_d notin J_dL2(eta_(d-1));                       (4.5)
```

indeed `psi_d` has positive conditional variance over the zero newest
slab.

#### Proof

The density of `eta_d` relative to `eta_(d-1)^r` is bounded above and
below by positive constants.  Conditional on a fixed zero-slab point,
the remaining `r-1` slab aggregates therefore have a law equivalent to
their product law.  Their sum takes at least three distinct values with
positive probability.  For fixed zero-slab aggregate `x`, the map

```text
y |-> r^(-1)(x+y)^2-1                               (4.6)
```

can take one value on at most two distinct values of `y`.  Hence `q_d`
is not conditionally constant.  Since `theta` in (1.3) is strictly
increasing, neither is `psi_d`.  This proves positive conditional variance
and (4.5).  QED.

### Proposition 4.2 (forward and adjoint failure)

For every `d>=2`, both equalities in (4.4) fail.

#### Proof

Apply the forward equality to `f=psi_(d-1)`.  By (4.2), its two sides
would be

```text
delta <J_dpsi_(d-1),psi_d> psi_d^(tensor s),
delta ||psi_(d-1)||_2^2
      (J_dpsi_(d-1))^(tensor s).                    (4.7)
```

The right side is nonzero.  If the scalar on the left is zero there is
an immediate contradiction.  Otherwise equality of the two nonzero
rank-one `s`-tensors forces `psi_d` to be proportional to
`J_dpsi_(d-1)`, contradicting Lemma 4.1.

For the adjoint equality, apply both sides to
`psi_(d-1)^(tensor s)`.  The resulting vectors are proportional to

```text
<J_dpsi_(d-1),psi_d>^s psi_d,
||psi_(d-1)||_2^(2s)J_dpsi_(d-1),                   (4.8)
```

respectively.  The same zero-scalar/rank-one dichotomy and Lemma 4.1 give
a contradiction.  QED.

This is more precise than saying that (1.5) lacks a known realization.
The stress violates a certified equality of every genuine ordered
hierarchy before any appeal to an unproved rigidity principle.

---

## 5. Compactness and chronology verdict

R-493 shows that a physical persistent endpoint has a subsequential weak
limit with product proper faces and with its full product passing to the
limit.  The same clipping estimate turns it into a fixed bounded moving
core.  Propositions 1.1--3.1 show that those closed scalar laws do not
force product: the present recursive hierarchy satisfies them and retains
a nonzero core.

What weak convergence of the scalar role variables does not retain is the
operator identity (4.4) together with its quantifier order.  In the
physical construction, `q_d` is fixed first and only then is the newest
separated row sent to infinity.  A diagonal ultraproduct records internal
commuting powers, but by itself does not record that iterated provenance.
Here the iid time realization makes the distinction especially clear:
each marginal shift is mixing of all orders, so its separated graph
joinings are product, whereas (1.5) is nonproduct.  Thus (1.5) cannot be
the chronological off-diagonal joining of that shift.

The certified reduction is therefore

```text
persistent v=2r coefficient
 -> fixed bounded nonproduct core with product proper faces
 -> must still satisfy both R-151 reductions and one-row chronology. (5.1)
```

No decay of that final bounded core is proved here.  Conversely, the
stress is not a counterexample to one-generator multiple mixing.  A
successful compactness proof must show that chronological graph origin
makes the bounded fresh-shell response compact or product; ordinary weak
compactness, scalar regression, and stationary local moment constraints
do not do so.

## 6. Status

Completed stress construction and exact audit.  The positive conclusions
are proper-face productness, low-moment invisibility through degree
`2r-1`, persistent product-uniformly-integrable quadratic response, exact
scalar newest-face regression, and stationary Bernoulli realization.  The
first failed physical identities are exactly the R-151 forward and
adjoint reductions (4.4), witnessed by positive conditional variance in
Lemma 4.1.  The true chronological bounded-core endpoint remains open.
