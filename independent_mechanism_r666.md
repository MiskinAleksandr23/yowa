# R-666: cumulant spectral polymeasures and positive-cone synthesis

## 0. Scope, pivot, and verdict

Fix a finite integer `r>=3`.  This note tests one operation: encode an
arbitrary chronological correlation as the Fourier coefficient of the
ordered spectral polymeasure made from the spectral resolution of the one
fixed Koopman operator and the fixed multiplication operators.  The
partition cumulant, rather than the raw moment, is used at the boundary of a
gap.  This prevents a nonzero product of the two internally correlated
blocks from being mistaken for a surviving top interaction.

An initial Boolean finite-difference proposal was discarded.  For a cluster
profile `c(h)` it gave only

```text
product_i (I+Delta_(i,q))c=c,
sum_(empty!=A subset [r]) product_(i in A)Delta_(i,q)c=0.       (0.1)
```

That is a multi-coboundary identity of the R-657 type.  Its Bernoulli lane
bound

```text
sum_a |product_i alpha_(i,a)|^(2/r)
 <=product_i (sum_a |alpha_(i,a)|^2)^(1/r)                     (0.2)
```

does not constrain a persistent row of one fixed transformation.  Neither
(0.1) nor (0.2) is counted as a new invariant.

The spectral pivot has one exact positive result.  The ordered object is a
bounded polymeasure in the precise semivariation norm below, and the joint
cumulant is separately Rajchman in every chronological gap, with an explicit
constant depending only on `r`.  Separate decay is not joint positive-cone
decay: Haar measure on the anti-diagonal already has unit coefficients on
`(N,N)`.  That abstract stress violates the extra commuting-orbit identity
forced by multiplication operators.  However, the assertion that this
identity forces positive-cone decay is exactly the missing multiple-mixing
statement already for `r=3`.  Thus the branch identifies a sharper
one-`T` synthesis condition but does not prove the induction step.

This scope is narrower than a generic higher-spectral reformulation and its
increment over the earlier spectral audits is explicit.  R-012 already
records that the order-three array is a bimeasure which need not extend to a
finite measure; no extension is assumed here.  R-014 already records the
alternating crossed-product word and the failure of separate compactness to
be joint compactness.  The additional calculations below are the quantified
partition-cumulant boundary estimate (3.4), the exact semivariation class
(2.2)--(2.3), and the test showing that the standard anti-diagonal spike is
excluded by commuting multiplication orbits.  The remaining implication is
then audited, rather than renamed, as equivalent to the target.

## 1. Least-failed-order and arbitrary-signed ledger

Assume `T` is mixing of every order smaller than `r` and suppose order `r`
fails.  The definition itself supplies measurable event witnesses.  Put

```text
g_i=1_(A_i),        f_i=g_i-mu(A_i),       ||f_i||_infinity<=1,  (1.0)
```

and pass to a subsequence of the pairwise-separated integer rows

```text
n^(m)=(n_0^(m),...,n_(r-1)^(m))                              (1.1)
```

for which the correlation defect has a nonzero limit.  Expanding
`g_i=int g_i+f_i` shows

```text
int product_i U^(n_i^(m))g_i dmu-product_i int g_i dmu
 =int product_i U^(n_i^(m))f_i dmu+o(1).                     (1.2)
```

Indeed every other nonconstant term uses a proper set of roles and tends to
zero by the corresponding lower mixing order.  Hence, after another
subsequence,

```text
int f_i dmu=0,
int product_i U^(n_i^(m))f_i dmu -> rho!=0.                  (1.3)
```

There are finitely many chronological orders.  Pass to one on which a fixed
permutation `pi` satisfies

```text
t_0^(m)=n_(pi(0))^(m)<...<t_(r-1)^(m)=n_(pi(r-1))^(m).       (1.4)
```

Set the positive adjacent gaps

```text
q_j^(m)=t_j^(m)-t_(j-1)^(m),       1<=j<=r-1.                (1.5)
```

Pairwise separation gives `q_j^(m)->infinity` for every `j`.  A common
translation by `-t_0^(m)` is legitimate by invariance.  Thus negative and
interlaced original times have not been discarded; they have only been
sorted and rerooted.  Relabeling the fixed readers by `pi`, (1.3) becomes

```text
<1,M_(f_0)U^(q_1^(m))M_(f_1)...U^(q_(r-1)^(m))f_(r-1)>
 ->rho.                                                       (1.6)
```

Unrolling the word places the readers at the cumulative times
`0,q_1,q_1+q_2,...,q_1+...+q_(r-1)`, exactly the normalized row.

## 2. The exact ordered polymeasure class

Let `E` be the projection-valued spectral resolution of `U` on `L2(mu)`.
For Borel sets `A_j` of the circle define

```text
Gamma_f(A_1,...,A_(r-1))
 =<1,M_(f_0)E(A_1)M_(f_1)E(A_2)...
          M_(f_(r-2))E(A_(r-1))f_(r-1)>.                    (2.1)
```

This is a scalar `(r-1)`-polymeasure: it is countably additive in each
coordinate separately when the other coordinates are fixed.  No assertion
is made that it extends to a countably additive finite-variation measure on
the product torus.

For a scalar `d`-polymeasure `Gamma`, use the semivariation

```text
||Gamma||_sv
 =sup |sum_(k_1,...,k_d)
          a_(1,k_1)...a_(d,k_d)
          Gamma(A_(1,k_1),...,A_(d,k_d))|,                   (2.2)
```

where, in each coordinate, the `A_(j,k)` form a finite Borel partition and
`|a_(j,k)|<=1`.

### Proposition 2.1 (semivariation and Fourier word)

The polymeasure (2.1) obeys

```text
||Gamma_f||_sv
 <=||f_0||_2 ||f_(r-1)||_2
      product_(i=1)^(r-2)||f_i||_infinity.                   (2.3)
```

For every integer vector `q in Z^(r-1)`, its Fourier coefficient is

```text
Gamma_f_hat(q)
 =<1,M_(f_0)U^(q_1)M_(f_1)...U^(q_(r-1))f_(r-1)>.           (2.4)
```

**Proof.**  Separate countable additivity follows from strong countable
additivity of `E` and boundedness of all intervening operators.  In (2.2),
the sum replaces each projection `E(A_(j,k))` by

```text
E(phi_j)=sum_k a_(j,k)E(A_(j,k)),       ||E(phi_j)||<=1.
```

Cauchy--Schwarz at the two ends and the multiplication-operator bounds give
(2.3).  Finally `int z^q dE(z)=U^q`; substituting this in every coordinate
gives (2.4).  QED.

For `r=3`, (2.1) is the bounded bimeasure

```text
Gamma(A,B)=<1,M_(f_0)E(A)M_(f_1)E(B)f_2>.                    (2.5)
```

It also satisfies the rectangle contraction bound

```text
|Gamma(A,B)|
 <=||f_1||_infinity
    [sigma_(bar f_0)(A) sigma_(f_2)(B)]^(1/2),               (2.6)
```

where `sigma_v(A)=||E(A)v||_2^2`.  This follows from one more
Cauchy--Schwarz inequality.  Neither (2.3) nor (2.6) is a total-variation
bound on the product torus.

## 3. Why the cumulant, not the raw word, has the boundary limit

For bounded random variables `X_i`, write

```text
kappa(X_0,...,X_(r-1))
 =sum_(P partition [r])
    (|P|-1)!(-1)^(|P|-1) product_(C in P) E product_(i in C)X_i. (3.1)
```

Suppose `[r]=L disjoint_union R` with both parts nonempty and `|X_i|<=1`.
Put

```text
delta_(L,R)
 =max_(empty!=A subset L, empty!=B subset R)
   |E(X_A X_B)-E X_A E X_B|,                                (3.2)
```

where `X_A=product_(i in A)X_i`.  Let `S(r,k)` be a Stirling number of the
second kind and put

```text
F_r=sum_(k=1)^r S(r,k) k!.                                  (3.3)
```

### Proposition 3.1 (quantified split cancellation)

For every such split,

```text
|kappa(X_0,...,X_(r-1))|<=F_r delta_(L,R).                   (3.4)
```

**Proof.**  Replace every mixed moment `m_C=E X_C` by
`m_C^0=m_(C intersect L)m_(C intersect R)`.  These are the moments of the
product coupling of the two block marginals, whose joint cumulant is zero.
For a partition with `k` blocks, telescoping the product of its block moments
costs at most `k delta_(L,R)`.  Summing the absolute coefficients
`(k-1)!` over the `S(r,k)` partitions gives (3.3)--(3.4).  QED.

Apply this to the cumulative-time variables in (1.6), hold every gap except
`q_j` fixed, and split the roles before and after that gap.  Every mixed
moment in (3.2) is a twofold correlation of two fixed bounded block readers
separated by `q_j`.  Twofold mixing therefore gives

```text
kappa(q_1,...,q_(r-1))->0 as q_j->infinity                  (3.5)
```

with all other gaps fixed.  Thus the cumulant profile is separately
Rajchman in every chronological variable.

The subtraction is essential.  For example, with four centered variables
and a `2+2` split, the raw fourth moment may tend
`E(X_0X_1)E(X_2X_3)!=0`; (3.1) subtracts exactly that product.

On the fully separated least-order row, every moment belonging to a proper
block of a nontrivial partition tends to zero by `Mix(<r)`.  Consequently

```text
kappa(U^(t_0^(m))f_0,...,U^(t_(r-1)^(m))f_(r-1))
 -int product_i U^(t_i^(m))f_i dmu ->0.                     (3.6)
```

Equations (1.3) and (3.6) show that the fixed cumulant profile has the same
nonzero positive-cone row `rho`.

For `r>3`, the cumulant is a finite partition sum of products and pullbacks
of lower ordered polymeasures.  We do not silently call that finite sum a
finite measure on `T^(r-1)`.  For `r=3` and centered readers the cumulant is
exactly the raw bimeasure coefficient (2.5).

## 4. Separate Rajchman decay does not synthesize the cone

There is one exact sufficient regularity statement.  Let
`sigma_1,...,sigma_d` be finite Rajchman measures on the circle.  If a finite
measure `nu` on `T^d` has

```text
dnu=k d(sigma_1 tensor ... tensor sigma_d),       k in L1,    (4.1)
```

then

```text
nu_hat(q_1,...,q_d)->0 whenever min_j |q_j|->infinity.        (4.2)
```

Indeed approximate `k` in `L1` by a finite sum of rectangular tensors
`sum_l product_j k_(j,l)`.  Multiplying a Rajchman measure by an `L1`
density leaves it Rajchman, so every rectangular Fourier coefficient is a
product of `d` scalar coefficients tending to zero.  The `L1` approximation
error is uniform in `q`.  Consequently an integral/nuclear extension of the
cumulant spectral functional relative to a product of Rajchman spectral
measures would close the selected row.  Proposition 2.1 supplies only
semivariation and does not supply (4.1).

Let `m` be Haar probability on the circle and let `nu` be its pushforward by

```text
z ->(z,z^(-1)).                                               (4.3)
```

Then

```text
nu_hat(a,b)=1_(a=b).                                         (4.4)
```

For each fixed `b`, this tends to zero as `|a|->infinity`, and similarly in
the other coordinate.  Both coordinate marginals are Haar.  Nevertheless

```text
nu_hat(N,N)=1       for every N>=1.                           (4.5)
```

This is already a positive finite measure of total variation one, hence a
stronger object than the bounded bimeasure in Proposition 2.1.  It also
obeys the rectangle form of (2.6), since

```text
nu(A times B)=m(A intersect B^(-1))<=[m(A)m(B)]^(1/2).        (4.6)
```

Thus finite variation, positive definiteness, Haar marginals, rectangle
domination, and separate Rajchman decay do not imply positive-cone decay.
The anti-diagonal model is abstract here.  Realizing (4.4) as (2.5) for one
mixing probability automorphism and bounded centered readers would itself
give a failure of threefold mixing; no such realization is asserted.

There is a second necessary caution.  The registered R-230 Bernoulli stress
constructs one fixed bounded triple-correlation profile in
`c_0(Z^2)\B(Z^2)`.  Hence even for an all-orders-mixing Bernoulli
automorphism a genuine multiplication-origin bimeasure need not extend to a
finite Fourier--Stieltjes measure.  The polymeasure/semivariation class in
Section 2 cannot be upgraded to finite variation from mixing or boundedness.
Centered Gaussian first-chaos triple cumulants, by contrast, vanish
identically, and all linear Gaussian cumulants of order greater than two
vanish.  They test the subtraction in Section 3 but not the synthesis gap
for nonlinear bounded readers.

## 5. The extra one-`T` identity and its exact strength

The anti-diagonal kernel has a revealing defect.  On `L2(T,m)`, put

```text
(Uh)(z)=z h(z),             (Rh)(z)=h(bar z).                 (5.1)
```

The spectral kernel of `R` is supported on the anti-diagonal and produces
(4.4).  But

```text
U^n R U^(-n)=M_(z^(2n))R,
R(U^n R U^(-n))=M_(z^(-2n)),
(U^n R U^(-n))R=M_(z^(2n)).                                 (5.2)
```

Thus the orbit conjugates of `R` do not commute.

For a genuine Koopman multiplication operator the opposite identity is
exact:

```text
U^a M_f U^(-a)=M_(U^a f),
[U^a M_f U^(-a),U^b M_g U^(-b)]=0                            (5.3)
```

for all integers `a,b` and bounded `f,g`.  Equivalently, for every finite
spectral partition `(B_k)`, insertion of `sum_k E(B_k)=I` gives the ordered
commutation ledger

```text
sum_k <xi,E(A)M_f E(B_k)M_g E(C)eta>
 =sum_k <xi,E(A)M_g E(B_k)M_f E(C)eta>.                      (5.4)
```

This is a genuine one-operator constraint not possessed by the isolated
anti-diagonal bimeasure.

The tempting closing lemma would be:

> **Commuting-orbit positive-cone synthesis.**  If `U` is the Koopman
> unitary of a mixing probability automorphism and `A=L^infinity(X)` is its
> normalized probability masa, then every centered alternating word with
> letters in `A` tends to zero whenever all cumulative time differences
> escape.

For three letters this says exactly

```text
<1,M_f U^a M_g U^b h>->0
 whenever |a|,|b|,|a+b|->infinity.                           (5.5)
```

After unrolling, (5.5) is precisely threefold mixing for bounded centered
readers.  Conversely, threefold mixing proves (5.5).  Hence the stated
synthesis lemma is equivalent, not weaker, at the first unknown order.
Equations (5.3)--(5.4) are additional exact identities, but no argument here
turns them into a fixed proper-role correlation.

One might weaken the desired lemma to uniform tail semivariation of spectral
partitions.  The genuine Bernoulli `c_0\B` stress above rules out the
corresponding universal finite-measure or Herz--Schur bound.  Keeping only
separate semivariation returns to (3.5), which the anti-diagonal defeats.
This completes the additional attack on the first gap.

## 6. Finite realizability and checker scope

For a finite catalogue `H subset Z^r/Z(1,...,1)`, a Bernoulli shift with
independent lanes has fixed Walsh readers whose full correlation profile is

```text
C(h)=sum_(a in H:[h]=[a]) product_i alpha_(i,a),              (6.1)
```

while every proper-role moment is exactly zero.  The checker verifies (6.1)
symbolically, including signed and pairwise-separated representatives.  It
also verifies:

1. the partition-cumulant formula and exact cancellation of an independent
   `2+2` split whose raw fourth moment is nonzero;
2. the pure-top parity cumulant;
3. the constants `F_r` in (3.3);
4. the finite cyclic anti-diagonal Fourier table;
5. the failure of commuting orbit conjugates for the reflection kernel;
6. the cumulative-gap word identity.

The finite lane compiler is not a persistent bad row: a finite Bernoulli
catalogue is eventually zero outside its listed quotient configurations.
It is used only to show that no finite collection of cumulant, semivariation,
or commutation tests can replace the infinite positive-cone statement.

## 7. Exact first gap

The strongest new fully quantified statement in this branch is
Proposition 3.1 together with the ordered polymeasure bound (2.3): the raw
ordered word is one fixed bounded-semivariation polymeasure coefficient, and
its fixed finite partition-cumulant combination is separately Rajchman in
every positive gap and satisfies the full commuting multiplication-orbit
identities.  For `r>3` this sentence does not assert that the cumulant
combination itself extends to one product-torus measure or polymeasure.

The first unresolved assertion is positive-cone synthesis for that special
one-`T` functional.  It is equivalent to order-three mixing when `r=3` and
would give the general least-order induction when imposed at every finite
`r`.  Abstract finite measures fail it; genuine Bernoulli profiles show that
finite-measure strengthening is unavailable; and (5.3) has not been turned
into an order-lowering reader.  No limit, spectral projection, partition
sum, or observable in the proved statements depends on the moving row after
the fixed witnesses and chronological order have been selected.
