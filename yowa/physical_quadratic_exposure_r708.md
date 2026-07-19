# R-708 — calibrated physical quadratic exposure and the remaining tensor wall

## 0. Verdict

This round separates the proposed physical quadratic-exposure bridge into
two logically different assertions.

The **coercive half is true, dimension-independently**.  Let `r>=3`, let
`lambda` be one honest `r`-role law whose every proper role marginal is the
corresponding product marginal, and let each role marginal be a fair product
cube.  If normalized role-local homogeneous quadratics satisfy

```text
sigma E_lambda product_(i<r) Q_i = 1-gamma,          sigma in {+-1},
                                                               (0.1)
```

then every role can be used as the physical target and

```text
||Q_i-sigma product_(j!=i)Q_j||_2^2=2 gamma.         (0.2)
```

Moreover their Boolean defects obey an explicit bound tending to zero:

```text
eta_i=|||Q_i|-1||_2^2
 <=2(9^(r+1)r+9) delta,
delta=sqrt(2 gamma),                                 (0.3)
```

The constant depends on `r`, but not on the number of address signs.  Thus
a genuinely normalized rank-one correlation tending
to one automatically supplies both the physical hard relation and the
near-Boolean calibration missing in R-703.  After R-703 rounding, the sign
relation at **every** rerooted target has defect at most

```text
sqrt(2 gamma)+r sqrt(2 eta),
eta=max_i eta_i.                                    (0.4)
```

Consequently C4 rerootability is automatic once (0.1) is genuinely typed in
one common physical role law.  If the exposed rank-one coefficient support
is contained in the complete injective selector, the all-monomial rounding
also inherits global injectivity.

The **exposure half is not supplied by the present ledger**.  The raw R-701
number

```text
L=r^(-2r) sum_(theta in H_P,eta in H_Q)
      E_lambda chi_(theta,eta)                       (0.5)
```

is not one correlation of the form (0.1).  Its literal character
decomposition has total positive coefficient mass

```text
A_char=h_r^2/r^(2r),                                 (0.6)
```

which is respectively

```text
r=3: 3136/81,       r=4: 363609/64,
r=5: 393058779136/390625.                            (0.7)
```

These are about `38.72`, `5681.39`, and `1006230.47`.  Even the optimized
one-cut projective decomposition has mass strictly larger than one: R-693
computes `(tau_x/3125)^2>1` at `r=5`.  Therefore `L->1` is not Cauchy
equality for any registered rank-one correlation, and (0.2)--(0.4) cannot
be invoked directly from that scalar number.

The exact remaining R-708 assertion is now narrower:

> Prove an order/multi-cut/face certificate which converts the raw crossed
> response into a probability-mass barycenter of physically typed,
> support-preserving rank-one quadratic correlations with total mass
> `1+o(1)`; or prove a nonlinear coercive inequality having the same effect.

The selected rank-one tuple may vary with depth.  What must remain fixed is
its physical provenance: the base one-cell Walsh observable and the actual
oldest-role cut come from the original response, while every depthwise
coefficient rectangle lies in that depth's complete injective selector.
R-700/R-707 have uniform terminal floors, so they do not require one fixed
finite address algebra **once their literal recursively proper ordered-face
hypotheses are present**.  No full honest face-compatible value-one
counterstress is constructed here, and no dynamical one-`T` counterexample
is claimed.

---

## 1. Exact input and four distinct notions

For each role `i<r`, let

```text
Omega_i={+-1}^(A_i),          beta_i=uniform product measure, (1.1)
```

where `A_i` is the physically typed finite address-sign set in that role.
Let `lambda` be a law on `product_i Omega_i` satisfying

```text
(pr_J)_*lambda=tensor_(j in J) beta_j
for every proper J subsetneq [r].                    (1.2)
```

In particular, every one-role cube is honest and every remote family seen
from any chosen target is literally product.  Let

```text
Q_i=sum_(e in E_i)c_(i,e) chi_e,
E_(beta_i)Q_i^2=1,                                  (1.3)
```

be a real homogeneous degree-two Walsh polynomial.  Four statements which
must not be conflated are:

1. **crossed scalar saturation:** the number `L` in (0.5) tends to one;
2. **rank-one saturation:** one physically typed tuple `(Q_i)` at the
   current depth satisfies (0.1);
3. **physical relation:** (0.2) holds in the actual target-versus-remotes
   role grouping of one common law;
4. **fixed physical provenance:** the base one-cell Walsh observable and
   oldest-role target cut are those of the original one-`T` response, while
   the finite address support is allowed to move with depth.

The implication `2 => 3` is exact and `2 => near-Boolean` is proved below.
The implication `1 => 2` is the remaining finite exposure wall.  Item `4`
is a typing requirement, not compactness of the moving address supports.
R-699/R-704 reject a generic argument which tries to obtain a fixed finite
address compression first; they do not show that such a compression is
needed after a depthwise support-preserving exposure.

There are also two different uses of “fixed” before (0.5).  The complete
injective one-`T` aggregate is already one canonically defined scalar mask
at each depth.  If its finite rematching/cut decomposition has nonzero total
response, an ordinary finite pigeonhole may select one fixed `P/Q` state and
oldest-role cut on a subsequence.  The address coefficients inside that
state still move with depth.  This report assumes that discrete state/cut
slice when discussing (0.5); it neither asks for one recurring address word
nor treats state selection as the rank-one exposure `(X)`.

Occurrence rematricization belongs to the first wall.  A unit vector in a
crossed Hilbert cut becomes a physical oldest-role quadratic only after its
two occurrence legs, marginal cube, and target/remote grouping have been
identified in the actual law (1.2).  Tensor-axis notation alone does not
make that identification.

---

## 2. Dimension-free calibrated coercivity

### Theorem 2.1 (rank-one scalar saturation is enough)

Assume (1.1)--(1.3).  Choose `sigma in {+-1}` and put

```text
rho=sigma E_lambda product_i Q_i,       gamma=1-rho. (2.1)
```

Then `rho<=1`.  For every `i<r`,

```text
||Q_i-sigma product_(j!=i)Q_j||_(L2(lambda))^2
 =2 gamma.                                           (2.2)
```

If the `Q_i` have degree at most two on fair cubes, then
with

```text
eta_i=E_(beta_i)(|Q_i|-1)^2,
delta=sqrt(2 gamma),                                 (2.3)
```

one has (0.3) for every `i`.

#### Proof of the physical relation

Fix a target `i` and put

```text
R_i=product_(j!=i)Q_j.                               (2.4)
```

The remote marginal is product by (1.2), so

```text
||R_i||_2^2=product_(j!=i)E_(beta_j)Q_j^2=1.         (2.5)
```

Also `||Q_i||_2=1`.  Cauchy--Schwarz gives `rho<=1`, and direct expansion
gives

```text
||Q_i-sigma R_i||_2^2
 =1+1-2 sigma E_lambda product_j Q_j
 =2 gamma.                                           (2.6)
```

This works for every target in the same law; no new joining, independent
resampling, or axis permutation is introduced.

#### Proof of near-Booleanity

Set

```text
a_i=E_(beta_i)|Q_i|,             P=product_i a_i.    (2.7)
```

Since `||Q_i||_2=1`,

```text
eta_i=2(1-a_i).                                      (2.8)
```

Bonami's fair-cube estimate for a degree-at-most-two polynomial is

```text
||Q_i||_4<=3||Q_i||_2=3.                             (2.9)
```

Interpolation between `L1`, `L2`, and `L4` gives

```text
1=||Q_i||_2
 <=||Q_i||_1^(1/3)||Q_i||_4^(2/3),
```

and hence

```text
1/9<=a_i<=1.                                        (2.10)
```

Taking absolute values in (2.2), then expectations, and using the product
remote marginal gives

```text
|a_i-product_(j!=i)a_j|
 <=E_lambda ||Q_i|-product_(j!=i)|Q_j||
 <=delta.                                           (2.11)
```

Multiplying by `a_i<=1` yields

```text
|a_i^2-P|<=delta.                                   (2.12)
```

Put `t=sqrt(P)`.  Since every `a_i` lies in `[1/9,1]`,

```text
|a_i-t|=|a_i^2-P|/(a_i+t)<=9 delta,                 (2.13)
```

and `t^2=P>=9^(-r)`.  The elementary product telescope, with all factors
in `[0,1]`, now gives

```text
|t^2-t^r|=|product_i a_i-product_i t|
 <=sum_i |a_i-t|
 <=9r delta.                                        (2.14)
```

For `r>=3` and `t in [0,1]`,

```text
t^2-t^r=t^2(1-t^(r-2))>=t^2(1-t).                  (2.15)
```

Therefore

```text
1-t<=9^(r+1)r delta,
1-a_i<=1-t+|a_i-t|<=(9^(r+1)r+9)delta.              (2.16)
```

Equations (2.8) and (2.16) prove (0.3).  QED.

### Corollary 2.2 (exact equality)

If `rho=1`, then every `Q_i` is a sign almost surely and, for every target,

```text
Q_i=sigma product_(j!=i)Q_j                         (2.17)
```

almost surely.  This conclusion uses neither compactness nor a bound on the
number of address variables.

The lower `L1` bound in (2.10) is essential in the quantitative proof.  It
rules out the spurious approximate branch in which all scalar means tend to
zero through increasingly spiky unit vectors.  The fair-cube degree-two
typing supplies that uniform integrability automatically.

---

## 3. Rounding, rerooting, and injective support

Assume now that `eta=max_i eta_i` lies below the R-703 threshold.  For each
role, R-703 supplies an exact Boolean homogeneous quadratic `H_i`, either a
signed pair monomial or a frustrated signed `C4`, with

```text
||Q_i-H_i||_2<=sqrt(2 eta).                           (3.1)
```

### Proposition 3.1 (the rounded relation is physical at every target)

For every target `i`,

```text
||H_i-sigma product_(j!=i)H_j||_(L2(lambda))
 <=sqrt(2 gamma)+r sqrt(2 eta).                      (3.2)
```

#### Proof

Use (2.2), change the target factor, and telescope the remote product.  The
remote roles form a proper family and therefore have product marginal.
Every telescope term consequently has exact `L2` norm

```text
||Q_k-H_k||_2 product_(j before k)||Q_j||_2
                    product_(j after k)||H_j||_2
 <=sqrt(2 eta).                                     (3.3)
```

There are `r-1` remote terms and one target term.  Adding (2.2) proves
(3.2).  QED.

Since `H_i` is a sign, multiplication by `H_i` shows that the left side in
(3.2) is exactly

```text
||1-sigma product_j H_j||_2
 =||product_j H_j-sigma||_2.                         (3.4)
```

Thus the rounded output has precisely the sign-product defect used by the
R-700/R-707/R-709 terminal alternatives; no estimate on
`||product_i Q_i-sigma||_2` is needed before rounding.

If some `H_i` is a C4, Proposition 3.1 permits that same physical role to
be chosen as target.  Thus the rerooting premise in R-707/R-709 is not an
additional difficulty after a common-law rank-one exposure; it follows
from proper-role productness, provided the common law is already a slab of
the literal ordered face hierarchy required by those terminal theorems.

### Proposition 3.2 (support-preserving exposure retains injectivity)

Take the R-703 approximation on the union of variables actually appearing
in `Q_i`; the Boolean approximant need not acquire irrelevant outside
variables.  Let `S_i` be the coefficient edge support of `Q_i`.  Suppose
the rank-one
coefficient rectangle

```text
S_0 times ... times S_(r-1)                         (3.5)
```

is contained in the physical complete-injective selector.  Because a pure
tensor coefficient is nonzero on every Cartesian choice of nonzero factor
coefficients, this is equivalent to saying that every choice of one pair
edge from each `S_i` has distinct complete occurrence addresses; in
particular the vertex-unions of two different role supports are disjoint.
If `2 eta<1/4`, then every edge in the support of every rounded `H_i` already
lies in `S_i`.  Hence, if all `H_i` are monomials, their chosen complete pair
addresses are globally injective.

#### Proof

An `H_i` monomial has a coefficient of modulus one; every C4 edge has a
coefficient of modulus `1/2`.  If an edge of `H_i` were outside `S_i`, its
single squared contribution to `||Q_i-H_i||_2^2` would be respectively `1`
or `1/4`, contradicting (3.1) and `2 eta<1/4`.  The support inclusion and
(3.5) then give the claim.  QED.

In the R-664 `P,Q` slice the fixed older suffix already separates every
occurrence.  There the complete-address injectivity conclusion is inherited
without needing the new two-axis local labels themselves to be distinct.

The qualification “support-preserving” is substantial.  A generic signed
projective decomposition of a tensor supported on the injective selector
may cancel outside the selector term by term.  Its individual rank-one
summands need not satisfy (3.5).

### 3.3 Static hard-law stress and the ordered-hierarchy firewall

Theorems 2.1 and 3.1 are statements about one role law.  They do not create
the recursive same-source hierarchy used by R-700/R-707.

Indeed, choose centered pair monomials `H_i` on disjoint, globally injective
address pairs in honest fair role cubes and define

```text
d lambda/d(tensor_i beta_i)=1+sigma product_i H_i.   (3.6)
```

The density is zero or two.  Integrating any omitted role kills the top
interaction, so every proper role marginal is product.  On the support,

```text
product_i H_i=sigma.                                (3.7)
```

Thus this static law has

```text
gamma=0,       eta_i=0,
H_i=sigma product_(j!=i)H_j for every i,             (3.8)
```

and its monomial addresses are globally injective.  There is no
contradiction.  One may replace any chosen `H_i` by a frustrated signed C4
on a disjoint fair cube; it is still a centered sign, so the same static
construction also stresses the C4 branch.  The law lacks the normative
hypotheses which make the terminal face pullbacks legal:

1. one `lambda` must be the actual oldest-slab law inside a literal ordered
   `eta_D` hierarchy;
2. every internal coordinate face must be the inherited lower `eta_(D-1)`
   law in the same source;
3. proper oldest-slab productness must persist at every inherited depth;
4. the cell Walsh sign at the base must be the fixed centered observable
   whose thin moments are used by R-700;
5. the four row/column pulls in the C4 branch must coexist in the one
   same-source face law required by R-707.

Neither fair one-role cubes nor proper marginals at one depth imply these
facts.  Consequently “physical” in Propositions 3.1--3.2 means correctly
typed **conditional on this ordered provenance**; it must not be read as a
theorem that manufactures the provenance from an abstract `lambda`.

---

## 4. Exact barycentric exposure criterion

The preceding theorem can be applied to a crossed response if one has the
following certificate.  Let `(T,nu)` be a probability space and, for each
`t`, let `(Q_(i,t))_(i<r)` be normalized physically typed quadratics in one
honest law.  Orient each summand by `sigma_t in {+-1}` and put

```text
rho_t=sigma_t E_lambda product_i Q_(i,t)<=1.         (4.1)
```

If

```text
R=int_T rho_t dnu(t) ->1,                            (4.2)
```

then

```text
int_T (1-rho_t)dnu(t)=1-R->0.                        (4.3)
```

Along a sequence of depths, Markov selection gives one `t_d` at each depth
with `gamma_(t_d)->0`.  Theorems 2.1 and 3.1
then give near-Boolean payloads and a rounded hard relation.  If the
summands obey (3.5), Proposition 3.2 gives the terminal injective typing.
No recurrence or compactness of the labels `t_d` is used.

More generally, for a finite positive projective decomposition with total
mass `A`,

```text
R=sum_t alpha_t rho_t,       alpha_t>=0,
A=sum_t alpha_t,                                      (4.4)
```

the exact averaged relation-defect ledger is

```text
sum_t alpha_t
 ||Q_(i,t)-sigma_t product_(j!=i)Q_(j,t)||_2^2
 =2(A-R).                                            (4.5)
```

Thus scalar value `R->1` yields a hard component by this route only if
`A-R->0`; in particular one needs `A->1`.  A fixed excess projective mass
`A>1` leaves a fixed defect budget `2(A-1)` even when `R=1`.

This is the exact calibration missing from an appeal to “equality”.  It is
not enough that every summand correlation is individually at most one; the
coefficient mass multiplying those correlations must itself be one.

---

## 5. Why the raw R-701 scalar does not meet the criterion

Every character in (0.5), grouped by any chosen role matching, is a product
of normalized role-local pair monomials.  The literal positive character
decomposition therefore has coefficient mass (0.6), not one.  Using the
exact R-701 counts

```text
h_3=168,       h_4=19296,       h_5=3134720,         (5.1)
```

gives (0.7).  If `L=1`, the coefficient-weighted average after normalizing
that decomposition to probability mass is only `1/A_char`; at `r=5` it is
about `9.94e-7`.  No single character correlation is forced near one.

One can reduce the mass by a singular/projective decomposition of the mask,
but the obstruction remains before positivity is used.  In the physical
`r=5` crossed target cut, R-693/R-664 compute the functional norm

```text
A_cut=(tau_x/3125)^2>1.                              (5.2)
```

The scaled polar tensor attains crossed value one with strict norm below
one in that cut.  R-693 then rejects that particular tensor in another
mandatory cut.  This proves both sides of the firewall:

* one-cut scalar normalization does not create a Cauchy equality;
* simultaneous physical cuts contain extra information which may still
  force a gap or an exposed line, but that theorem has not been proved.

The R-701 positive orbit quotient says the same thing in order language.
Writing `p=a+gb`, positivity gives `a>=|b|` and the objective is `E[bV]`,
while deleted-edge product marginals constrain only `a`.  A proof that
`E[bV]->r^(2r)` forces a probability barycenter as in Section 4 would be a
new nonlinear dual/equality theorem for that order cone.  Parseval and the
one-cut nuclear norm do not provide it.

### 5.1 Occurrence and payload firewalls

Even an abstract rank-one summand is insufficient unless:

1. its two legs belong to one actual oldest-role block rather than only to
   a crossed rematricization;
2. its one-role law is the honest fair cube used in Theorem 2.1;
3. its support is physical/injective as in Proposition 3.2;
4. the base Walsh observable and oldest-role target cut retain their
   original one-`T` provenance; the addressed supports themselves may move
   with depth.

R-704's fixed-source majority tower shows that generic compactness cannot
replace this typing.  It does **not** obstruct the present depthwise route:
once a support-preserving tuple with `gamma_d->0` is exposed, the uniform
R-700/R-707 terminal floors can be applied at that same depth even when the
finite address set moves, provided the tuple lives in the literal ordered
hierarchy listed in Section 3.3.  The R-704 projective maps are not literal address
faces and its joining is not one off-diagonal graph cluster, so it is not a
counterexample to a possible origin-specific exposure theorem.

There is a second, distinct qualification.  A moving physical target pair
`q_d` and a remote unit vector `g_d` with

```text
|<B_d q_d,g_d>|>=c_r>0                              (5.3)
```

still do not meet (0.1): `g_d` may be entangled across the remote roles and
the coefficient is not tending to one.  In growing tensor dimensions an
entangled unit vector need not have a dimension-free overlap with any
product unit tensor.  Turning (5.3) into

```text
g_d approximately tensor_(j!=i)Q_(d,j),
|<B_d Q_(d,i),g_d>|->1                              (5.4)
```

is precisely the rank-one/order exposure wall `(X)`, not a demand that the
address label `q_d` recur.

---

## 6. Exact remaining alternatives

After this round the physical quadratic branch has the following form.

```text
one physically typed P/Q crossed response slice from the one-T ledger
  |
  | (X) order/multi-cut rank-one exposure with total mass 1+o(1),
  |     or an equivalent nonlinear coercive dual, still missing
  v
rho=1-o(1) for honest normalized role quadratics
  |
  | Theorem 2.1 + R-703 + Propositions 3.1--3.2, now proved
  v
physical rounded monomial/C4 hard relation at every target
  |
  | plus literal recursively proper ordered same-source face provenance,
  | fixed centered base cell-Walsh origin, and inherited injective typing
  v
R-700/R-707 terminal face contradiction for r>=5
  v
contradiction.
```

Thus the calibration part of R-708 is closed.  The remaining question in
this round is `(X)`, which is the same high-density nonlinear order geometry
isolated by R-701/R-705, now with its required equality output stated
precisely.  Selecting the physical P/Q response slice from the full original
history ledger is an earlier extraction task, outside Theorem 2.1.  It
should not be reformulated as a demand for one fixed finite address algebra.
Nor may the ordered hierarchy in Section 3.3 be inferred from one static
fair-cube role law; the exact stress (3.6) forbids that shortcut.

A full honest face-compatible law with raw `L=1` but no exposed quadratic
would refute `(X)`.  No such law is known.  Conversely, a dual strict gap
`L<=1-c_r` would make `(X)` vacuous and close the soft branch directly.

No step above changes the arbitrary signed pairwise-separated row
quantifier, uses a positive-time chamber, or asserts a one-`T` realization
for an abstract stress.

---

## 7. Checker and status

The exact checker is

```text
verify_r708_physical_quadratic_exposure.py.           (7.1)
```

It verifies the rational history masses in (0.7), the scalar algebra behind
(2.12)--(2.16) on exhaustive rational grids, the exact correlation/relation
identity on finite proper-product parity laws, the static hard-law stress,
the rounding telescope, and the support-rectangle injectivity lemma.

**R-708 status.**  Calibrated rank-one coercivity, all-target rerooting, and
support-preserving injective inheritance are proved.  Raw crossed scalar to
rank-one exposure remains open.  The exposed address supports may move with
depth; only their base one-`T` observable/cut provenance must be retained.
No full honest counterstress and no complete multiple-mixing proof is
claimed.
