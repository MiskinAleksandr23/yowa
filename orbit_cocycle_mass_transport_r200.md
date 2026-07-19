# R-200: orbit-cocycle mass transport, two-root cycle covariance, and the finite-phase stress

## 0. Scope and outcome

Let `(Omega,beta,S)` be the fair binary Bernoulli shift, and represent a
free ergodic automorphism by Dye orbit equivalence as

```text
R omega=S^(c(omega))omega,                             (0.1)
```

where `R` is a probability-preserving full-group automorphism whose orbits
are exactly the `S`-orbits.  Write

```text
R^n omega=S^(c_n(omega))omega,
p_omega(n)=c_n(omega).                                (0.2)
```

R-021 proved that `p_omega` is almost surely a bijection of `Z`, that it
satisfies the full cocycle covariance

```text
p_(R^j omega)(n)=p_omega(n+j)-p_omega(j),              (0.3)
```

and that deterministic pairwise-separated `R`-times become pairwise-
separated random Bernoulli positions in probability.  Its stopping-time
and XOR audits deliberately did not satisfy (0.3).  This note asks whether
the missing covariance, invertibility, and probability preservation give a
mass-transport identity strong enough to prohibit adaptive `r`-wise content
selection.

There are three exact positive statements.

1. The orbit cocycle is equivalently a shift-equivariant random permutation
   `sigma_omega` of `Z` consisting of one bi-infinite cycle.  Besides the
   deterministic-domain rerooting (0.3), it has a deterministic-range
   rerooting forced by `S`-invariance.  Thus its decorated law is
   point-stationary from both the `R`-time and Bernoulli-position sides.
2. For ordered distinct tuples `n,k`, the cocycle cells

   ```text
   C_(n,k)={p_omega(n_i)=k_i for every i}
   ```

   form a permutation matrix between domain tuples and range tuples.  After
   weighting by the Bernoulli Walsh sign `product_i G_(k_i)`, one obtains an
   exact signed doubly-substochastic tensor.  Every fixed range column sums
   to zero, while a fixed domain row sums to the desired `R`-correlation.
3. Bijectivity also gives a fully quantified range-box cancellation.  For
   every finite `K subset Z`, every `H in L2(beta)`, and the coordinate sign
   `G`,

   ```text
   |sum_n E[H G o R^n 1_(c_n in K)]|
       <=||H||_2 sqrt(|K|).                            (0.4)
   ```

   The bound is uniform when `H` is a product at arbitrary signed moving
   `R`-times.  After division by `|K|` it is `O(|K|^(-1/2))`.

These identities do not control one prescribed sparse domain row.  The
range truncation in (0.4) selects the random inverse set `p_omega^(-1)(K)`,
and its indicator is coupled to the sampled content.  The zero column sum
of the signed tensor can be balanced across infinitely many domain shapes.
Neither fact licenses an exchange with one deterministic tuple sequence.

More decisively, full covariance alone still permits exact content
selection.

* There is an explicit Bernoulli-factor construction of a shift-equivariant
  one-cycle permutation for which the sampled coordinate signs alternate:

  ```text
  G(R omega)=-G(omega).                                (0.5)
  ```

  It satisfies (0.1)--(0.3), invertibility, preservation of `beta`, and
  equality of the two orbit relations.  It fails mixing by the eigenvalue
  `-1`.
* There is a stronger exact Dye stress.  A balanced sign word of period
  `12` has zero pair correlations at offsets `0,2,4` but triple correlation
  `-1/3`.  Transfer the product of the 12-cycle with a Bernoulli shift into
  the Bernoulli orbit relation and align this sign with the coordinate
  partition.  The resulting full-group `R` has a genuine point-stationary
  one-cycle cocycle and, along the signed separated tuples

  ```text
  (-12m, 2, 12m+4),                                   (0.6)
  ```

  all proper sign moments are zero while the triple moment is exactly
  `-1/3`.  Its precise failure is

  ```text
  G o R^12=G,                                         (0.7)
  ```

  so it is not mixing.

Consequently cocycle covariance rules out the one-point first-hit bias of
R-021, but does not by itself rule out even top-only triple selection.  To
use the hypothesis that `R` is mixing, a new theorem would have to show
that twofold row decay plus the two-root covariance annihilates every
sparse top row of the signed transport tensor.  Such a theorem is exactly
the still-missing multiple-mixing implication in orbit coordinates; the
mass-transport identities below do not prove it.

---

## 1. The one-cycle permutation and both rerooting laws

Let

```text
G(omega)=(-1)^(omega_0).                               (1.1)
```

For an `R` satisfying (0.1), define the successor of the Bernoulli site
`k` by

```text
sigma_omega(k)=k+c(S^k omega).                         (1.2)
```

Indeed,

```text
R(S^k omega)=S^(sigma_omega(k))omega.                  (1.3)
```

Because `R` is invertible and its orbit relation equals that of `S`,
`sigma_omega` is a bijection of `Z` consisting of one bi-infinite cycle.
Its orbit from zero is exactly

```text
sigma_omega^n(0)=p_omega(n)=c_n(omega)                 (1.4)
```

for every signed `n`.

The definition is shift-equivariant:

```text
sigma_(S^a omega)(k)=sigma_omega(k+a)-a                (1.5)
```

for all `a,k in Z`.  This identity is pointwise and contains no limiting
or independence assertion.

Put

```text
h_omega(a)=p_omega^(-1)(a).                            (1.6)
```

There are two exact ways to reroot the same decorated cycle.

### Proposition 1.1 (two-root covariance)

For every `j,a,n in Z`, almost surely,

```text
p_(R^j omega)(n)=p_omega(j+n)-p_omega(j),              (1.7)

p_(S^a omega)(n)=p_omega(h_omega(a)+n)-a.              (1.8)
```

The corresponding inverse-index formulas are

```text
h_(R^j omega)(k)
 =h_omega(k+p_omega(j))-j,                             (1.9)

h_(S^a omega)(k)
 =h_omega(k+a)-h_omega(a).                            (1.10)
```

#### Proof

Equation (1.7) is the cocycle identity.  Since

```text
R^(h_omega(a))omega=S^a omega,
```

one has

```text
R^n(S^a omega)
 =R^(h_omega(a)+n)omega
 =S^(p_omega(h_omega(a)+n)-a)(S^a omega),
```

which is (1.8).  Solving (1.7)--(1.8) for the unique inverse indices gives
(1.9)--(1.10).  QED.

Both rerootings preserve the law: `R^j` and `S^a` preserve `beta`.  Thus
the rooted decorated cycle is stationary when the new root is selected
either by a deterministic domain time `j` or by a deterministic range site
`a`.  Notice that the opposite coordinate in each formula is random:
domain rerooting subtracts the random range point `p(j)`, while range
rerooting starts at the random domain index `h(a)`.  Replacing either by a
deterministic quantity would discard the adaptive-selection problem.

### 1.1 Exact one-point non-selection

Probability preservation already forbids the simplest stopping-time bias.
For every integrable `F` and every deterministic `n`,

```text
E F(S^(p_omega(n))omega)
 =E F(R^n omega)=E F.                                 (1.11)
```

In particular

```text
E G_(p_omega(n))=0.                                   (1.12)
```

The first-hit construction in R-021 had its selected bit equal to one
almost surely and therefore cannot be the cocycle of a p.m.p. full-group
automorphism.  Higher joint selection is not excluded by (1.11), as the
stress models in Sections 4--5 show.

---

## 2. Exact tuple mass transport

Let

```text
Z_ne^r={(n_0,...,n_(r-1)) in Z^r:n_i are distinct}.   (2.1)
```

For `n,k in Z_ne^r`, define

```text
C_(n,k)={omega:p_omega(n_i)=k_i for every i}.          (2.2)
```

Since `p_omega` is a bijection, for every sample the matrix

```text
(1_(C_(n,k)))_(n,k in Z_ne^r)                         (2.3)
```

is the permutation matrix induced by `p_omega` on ordered distinct
`r`-tuples.  Therefore, pointwise,

```text
sum_(k in Z_ne^r)1_(C_(n,k))=1,                       (2.4)

sum_(n in Z_ne^r)1_(C_(n,k))=1.                       (2.5)
```

These are countable sums of nonnegative terms, so all integrations and
reorderings in the next statement are licensed by Tonelli.

Put

```text
chi_k(omega)=product_(i=0)^(r-1)G_(k_i)(omega),

W_r(n,k)=E[1_(C_(n,k))chi_k].                          (2.6)
```

### Theorem 2.1 (signed doubly-substochastic transport tensor)

For every `n,k in Z_ne^r`,

```text
sum_k |W_r(n,k)|<=1,          sum_n |W_r(n,k)|<=1,     (2.7)

sum_k W_r(n,k)
 =E product_i G(R^(n_i)omega),                         (2.8)

sum_n W_r(n,k)
 =E chi_k=0.                                          (2.9)
```

#### Proof

The absolute bounds follow from

```text
|E[1_C chi_k]|<=P(C)
```

and (2.4)--(2.5).  For (2.8), exactly one range tuple occurs at each
sample, and on its cell

```text
chi_k=product_i G_(p_omega(n_i))
     =product_i G(R^(n_i)omega).
```

For (2.9), exactly one domain tuple occurs, so the sum is `E chi_k`.
The `k_i` are distinct deterministic Bernoulli sites, and their centered
sign product has expectation zero.  QED.

The desired order-`r` correlation is thus a **row sum** of `W_r`, while
every range column has sum zero.  This is stronger than the scalar identity
`sum_n P(c_n=k)=1` from R-021 and is the exact tuple-valued mass-transport
ledger.

It is not a pointwise vanishing theorem.  A signed doubly-substochastic
matrix can have nonzero row sums and zero column sums; cancellation may take
place among infinitely many rows.  Lower-order mixing says that analogous
row sums at arities below `r` vanish along separated deterministic tuples.
It gives no contraction relating the top tensor `W_r` to those lower
tensors.

### 2.1 Covariance of the marked cells

The tensor entries do not have ordinary deterministic translation
invariance in both indices.  Equation (1.7) gives the samplewise identity

```text
1_(C_(n,k))(R^j omega) chi_k(R^j omega)
 =1_{p_omega(n_i+j)=k_i+p_omega(j) for all i}
    product_i G_(k_i+p_omega(j))(omega).               (2.10)
```

The range translation in (2.10) is the random value `p_omega(j)`.  The
range-rerooted version from (1.8) similarly translates the domain tuple by
the random inverse index `h_omega(a)`.  These are the full cycle-covariance
identities.  Dropping the random recentering would turn them into a false
convolution law for the cell probabilities.

---

## 3. Range-box cancellation and its exact limit

Let `K subset Z` be finite.  Bijectivity gives the pointwise identity

```text
sum_(n in Z)1_(p_omega(n) in K)
       F(S^(p_omega(n))omega)
 =sum_(k in K)F(S^k omega)                             (3.1)
```

for every measurable `F`.  There are exactly `|K|` nonzero summands on the
left.  Thus multiplication by any `H in L1` and exchange of expectation
with the series are legitimate.

### Theorem 3.1 (uniform range-box cancellation)

For the fair coordinate sign `G` and every `H in L2(beta)`,

```text
sum_n E[H G(R^n omega)1_(c_n in K)]
 =E[H sum_(k in K)G_k],                                (3.2)

|sum_n E[H G(R^n omega)1_(c_n in K)]|
 <=||H||_2 sqrt(|K|).                                 (3.3)
```

Consequently

```text
(1/|K|)|sum_n E[H G(R^n)1_(c_n in K)]|
 <=||H||_2/sqrt(|K|).                                 (3.4)
```

#### Proof

Equation (3.2) is (3.1).  The Bernoulli coordinate signs `(G_k)_(k in K)`
are orthonormal, so

```text
||sum_(k in K)G_k||_2=sqrt(|K|).
```

Cauchy--Schwarz proves (3.3)--(3.4).  QED.

The theorem is uniform over moving products.  For arbitrary signed
integers `a_1(m),...,a_s(m)`, take

```text
H_m=product_(i=1)^s G(R^(a_i(m))omega),
||H_m||_2=1.                                          (3.5)
```

Then (3.4) holds with the same right side, independently of all ordering,
separation, and signs of the `a_i(m)`.

More generally, if `F` is a centered Bernoulli cylinder whose support has
diameter `D`, put

```text
A_F=sum_(|d|<=D)|<F,F o S^d>|.                         (3.6)
```

Disjoint cylinder windows are independent, hence all other correlations
vanish, and

```text
||sum_(k in K)F o S^k||_2^2<=A_F |K|.                 (3.7)
```

The right side of (3.3) is then
`||H||_2 sqrt(A_F|K|)`.

### 3.1 Why the averaging does not hit a prescribed tuple

The summand in (3.2) is

```text
E[H G(R^n)1_(c_n in K)],                              (3.8)
```

not

```text
P(c_n in K) E[H G(R^n)].                              (3.9)
```

The difference between (3.8) and (3.9) is exactly adaptive content
selection.  The domain indices contributing at a sample are the random set

```text
p_omega^(-1)(K)={h_omega(k):k in K}.                  (3.10)
```

R-021's identity

```text
sum_n P(c_n in K)=|K|                                 (3.11)
```

controls its mean cardinality, already fixed pointwise, but not which
content-dependent indices it contains.  A deterministic separated sequence
`n(m)` has `P(c_(n(m)) in K)->0` for fixed `K`; it is precisely outside the
range box rather than averaged by (3.4).

If `R` is ergodic, the ordinary mean ergodic theorem gives

```text
(1/N)sum_(n=0)^(N-1)G(R^n omega)->0 in L2.             (3.12)
```

Thus a positive-density one-sided selection bias is also impossible.  A
least-order obstruction lives on a prescribed sparse tuple sequence, so
neither (3.4) nor (3.12) reaches it.

---

## 4. An explicit fully covariant one-cycle selector

This section constructs the successor permutation directly from the fair
Bernoulli environment.  It verifies that full covariance rules out biased
one-point marginals but still permits maximal deterministic dependence
between different selected times.

Write

```text
xi_k={+1, omega_k=0;
      -1, omega_k=1.}                                  (4.1)
```

For every zero site `i` (`xi_i=+1`), let

```text
m_omega(i)=min{j>i:sum_(k=i)^j xi_k=0}.                (4.2)
```

The two-sided simple random walk is recurrent, so (4.2) is finite almost
surely for every zero site.  These are the standard noncrossing
parenthesis pairs.

### Lemma 4.1 (equivariant perfect matching)

Almost surely, `m_omega` is a bijection from the zero sites to the one
sites, and

```text
m_(S^a omega)(i)=m_omega(i+a)-a.                       (4.3)
```

#### Proof

Shift covariance is immediate from (4.2).  If two zero sites `i<i'` had
the same closing site `j`, subtracting the two zero-sum intervals would
give a return of the walk started at `i` strictly before `j`, contradicting
minimality.  Thus the matching is injective.

For a one site `j`, consider the walk height just after its downward step.
By backward recurrence there is a last earlier visit to that height.  The
next step is upward and starts at a zero site `i`; until the downward step
at `j` the walk stays strictly above that height.  Hence `j` is the first
return in (4.2) for this `i`.  This proves surjectivity.  QED.

For a zero site `i`, let

```text
i^+=min{j>i:omega_j=0}.                                (4.4)
```

Define, without choosing an origin in the ordered set of zero sites,

```text
sigma_omega(i)=m_omega(i),
sigma_omega(m_omega(i))=i^+.                           (4.5)
```

This is a measurable bijection of all integer sites.  If the zero sites
are denoted in increasing order by `(...,z_(-1),z_0,z_1,...)` merely for
display, and `o_l=m_omega(z_l)`, it has the single cycle

```text
... ->z_l->o_l->z_(l+1)->o_(l+1)->... .               (4.6)
```

Equations (4.3)--(4.5) give the shift covariance (1.5).  Now define

```text
R_alt omega=S^(sigma_omega(0))omega.                   (4.7)
```

### Proposition 4.2 (full-group and selection audit)

`R_alt` is an invertible probability-preserving automorphism, its orbits
equal the `S`-orbits, and its cocycle enumeration is the one cycle (4.6).
Moreover

```text
G(R_alt omega)=-G(omega).                              (4.8)
```

#### Proof

Let `k=sigma_omega^(-1)(0)`.  Shift covariance gives

```text
sigma_(S^k omega)(0)=sigma_omega(k)-k=-k,
```

so `R_alt(S^k omega)=omega`; uniqueness of the predecessor proves
invertibility.  A measurable bijection which is a countable pasting of the
measure-preserving maps `S^j` preserves `beta`: the domain cocycle cells
partition `Omega`, and invertibility makes their translated images a
partition as well.  The single-cycle property proves equality of the orbit
relations.

Every arrow in (4.5) goes from a zero site to a one site or conversely.
This proves (4.8).  QED.

Thus this stress satisfies all of (0.1)--(0.3) and both rerooting laws of
Section 1.  Every sampled sign is still fair, in agreement with (1.12), but

```text
G o R_alt^n=(-1)^nG,                                  (4.9)
```

so all joint contents are selected.  Its exact failure is already
twofold:

```text
E G(G o R_alt^n)=(-1)^n.                              (4.10)
```

The function `G` is an eigenfunction with eigenvalue `-1`; `R_alt` is
ergodic because it has the same orbits as the ergodic shift, but it is not
weakly mixing.

---

## 5. A fully covariant top-only triple stress

The preceding selector has visible pair dependence.  The next construction
matches the top-only feature of the R-021 XOR audit on one separated triple
while retaining exact cocycle covariance.

### 5.1 A balanced 12-cycle word

On `Z/12Z`, put

```text
f=(+,+,+,+,+,-,-,-,+,-,-,-).                         (5.1)
```

Direct summation gives

```text
(1/12)sum_t f(t)=0,                                    (5.2)

(1/12)sum_t f(t)f(t+2)=0,                              (5.3)

(1/12)sum_t f(t)f(t+4)=0,                              (5.4)

(1/12)sum_t f(t)f(t+2)f(t+4)=-1/3.                   (5.5)
```

The third pair among the offsets `0,2,4` again has displacement two and is
covered by (5.3).

Let `(Y,nu,B)` be any free Bernoulli shift and define

```text
Q(t,y)=(t+1 mod 12,By)                                 (5.6)
```

on `(Z/12Z) times Y` with uniform phase.  This automorphism is free and
ergodic: `Q^12` is `B^12` on every phase fiber, and `Q` cycles the fibers.
It is not mixing.  Put

```text
F(t,y)=f(t).                                           (5.7)
```

Then `E F=0`, (5.3)--(5.5) are the corresponding
`Q`-correlations, and

```text
F o Q^12=F.                                           (5.8)
```

### 5.2 Exact transfer into the Bernoulli orbit relation

Dye orbit equivalence gives a probability-space isomorphism

```text
phi_0:(Z/12Z times Y,Q)->(Omega,S-orbit relation)      (5.9)
```

which sends `Q`-orbits onto `S`-orbits.  The set

```text
A=phi_0({F=+1})                                       (5.10)
```

and the coordinate half-set

```text
B_0={omega:G(omega)=+1}                               (5.11)
```

both have measure `1/2`.  The full group of the ergodic Bernoulli relation
acts transitively on equal-measure sets: orbit matching gives a
`P in [S]` with

```text
P(A)=B_0.                                             (5.12)
```

Set

```text
phi=P phi_0,
R_12=phi Q phi^(-1).                                  (5.13)
```

Then `R_12` is an invertible p.m.p. full-group element, its orbits equal
the `S`-orbits, and

```text
G o phi=F.                                            (5.14)
```

Consequently its unique integer cocycle gives a measurable point-stationary
one-cycle permutation satisfying every identity in Sections 1--3.  No
tuple-dependent orbit equivalence or stopping time has been used.

### Theorem 5.1 (signed separated top-only triple)

For

```text
n_0(m)=-12m,       n_1(m)=2,       n_2(m)=12m+4,       (5.15)
```

all pairwise differences escape in absolute value, and

```text
E G o R_12^(n_i(m))=0,                                (5.16)

E (G o R_12^(n_i(m)))(G o R_12^(n_j(m)))=0
                                      (i!=j),          (5.17)

E product_(i=0)^2 G o R_12^(n_i(m))=-1/3.             (5.18)
```

At the same time,

```text
G o R_12^12=G,                                        (5.19)

E G(G o R_12^(12m))=1.                                (5.20)
```

#### Proof

Modulo `12`, the tuple (5.15) is `(0,2,4)`.  Transfer by (5.13)--(5.14)
reduces (5.16)--(5.18) to (5.2)--(5.5).  Its three gaps are
`12m+2,12m+2,24m+4`, proving separation.  Equations (5.19)--(5.20) are
the transfer of (5.8).  QED.

This is an exact equivariant replacement for the noncovariant XOR
stopping-time audit: it has the correct one- and two-coordinate moments and
a persistent top coefficient on an arbitrary-signed separated tuple.  It
does not challenge multiple mixing because `R_12` fails even ordinary
mixing, precisely through the finite cyclic factor exhibited in
(5.19)--(5.20).

The example at order three already disproves any claimed non-selection
theorem based only on bijectivity, probability preservation, full cocycle
covariance, and Bernoulli range content.  A stress with the same properties
and a **mixing** `R` would be an actual counterexample to threefold mixing,
not an intermediate audit.

---

## 6. What mixing adds, and what mass transport still lacks

Suppose now that `R` is mixing.  Then the two explicit stresses are
excluded immediately: `R_alt` has the eigenvalue `-1`, and `R_12` has the
nonconstant `R^12`-invariant sign in (5.19).  More generally, any content
selector carried by a fixed finite cyclic phase gives a nontrivial finite
factor and cannot occur in a mixing system.

This observation does not prove a general non-selection theorem.  A soft
selector can move its compensating phase and its relevant cocycle cells to
larger scales, leaving no fixed finite factor.  In the transport tensor,
twofold mixing says only

```text
sum_k W_2((0,n),k)->0                  as |n|->infinity. (6.1)
```

The target at a least failed order is

```text
sum_k W_r(n(m),k)->rho!=0,                            (6.2)
```

while every fixed column still has zero sum by (2.9).  Neither (6.1), the
absolute row/column bounds (2.7), nor the random rerootings (2.10) imply
that (6.2) vanishes.  Doing so would require a compactness or contraction
which couples the tensors at different arities or different tuple stages.

R-145 explains the same boundary in full-group language.  On every fixed
finite table, long-return full-group maps can implement arbitrary fiber
matching; tight cocycles would collapse to the identity, so any nontrivial
selector necessarily escapes.  The range-box identity (3.4) averages those
escaping cells only after selecting the random inverse fiber
`p_omega^(-1)(K)`.  It does not make the R-145 joint anchor--remote cost
vanish.

R-165's stronger mass transport excludes positive probability of hitting a
fixed finite `Z^s` shape and, together with deep dyadic rigidity, excludes
uniform Frobenius-simplex alignment.  Content classes such as `{G=+1}` and
`{G=-1}` have infinite positive density and move with the environment; the
finite-target argument does not apply.  The constructions in Sections
4--5 exploit exactly this distinction.

Thus a successful continuation must derive from mixing a new assertion of
one of the following forms:

```text
(A) a uniform-integrability theorem allowing the zero column sums in
    (2.9) to be passed to one prescribed separated row;

(B) a cross-stage identity forcing every persistent signed row mass to
    generate a fixed finite/compact factor;

(C) an arity contraction relating W_r to the lower tensors W_j, j<r.   (6.3)
```

None follows from the mass-transport and covariance identities proved
here.  Alternative (B) holds for the two exact stresses because their
selectors are finite-phase; proving it for every soft moving selector would
be a new theorem of multiple-mixing strength.

---

## 7. Quantifier, signed-time, and validity audit

1. All cocycle identities hold simultaneously for every `n,j,a in Z` on
   one conull set.  Negative powers use the inverse cycle and require no
   one-sided stopping-time convention.
2. The tensor sums in Section 2 are absolutely controlled rowwise and
   columnwise by one.  The range-box sum in Section 3 has exactly `|K|`
   nonzero terms at every sample, so no conditional or optional-stopping
   exchange is hidden.
3. The test function `H_m` in (3.5) may use arbitrary moving signed times;
   only its exact `L2` norm is used.  No mixing rate or independence between
   `H_m` and the cocycle cells is asserted.
4. The tuple (5.15) is genuinely pairwise separated although it is signed
   and interlaced.  Common translation gives equivalent all-positive or
   differently anchored versions if desired.
5. Both stress transformations are invertible and p.m.p., and their orbit
   relations equal the Bernoulli shift relation.  Hence their cocycle maps
   are literal point-stationary one-cycle random bijections satisfying both
   rerooting covariances.  They are not arbitrary random permutations
   completed after the fact.
6. The triple stress has product **moments** on every proper selected role
   set.  No limiting joining is declared product, and the stress is not
   represented as a cluster of a mixing automorphism.
7. Failure of mixing is explicit, not inferred from an optional-stopping
   heuristic: equations (4.10) and (5.20) exhibit fixed two-point
   correlations.

---

## 8. Exact frontier

Full cocycle covariance has real force.  It supplies deterministic-domain
and deterministic-range point stationarity, exact one-point non-selection,
the signed tuple transport tensor, and the uniform range-box cancellation
(3.4).  These facts were absent from the R-021 stopping-time models.

They still permit exact higher content selection.  The explicit alternating
cycle and the 12-phase top-only triple both satisfy every covariance,
invertibility, and mass-transport identity.  In each case the selector is
carried by a fixed compact phase, which exposes the exact failure of mixing.

For a mixing `R`, the surviving obstruction would have to be a soft
escaping selector with no fixed phase.  Excluding it from (2.7)--(2.10),
(3.4), and twofold row decay is equivalent to proving that every separated
higher row decorrelates.  No such promotion is established here.  The
strongest new lemma is therefore the signed doubly-substochastic transport
and range-box cancellation package; the exact boundary is the missing
uniform passage from its zero range columns to one deterministic sparse
domain row.
