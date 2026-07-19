# R-597 — All-cut remote-tail square functions and exact defect reuse

## 0. Verdict

Let `r>=3` be the least order at which a mixing automorphism fails to mix.
After the exact relative-Pinsker reduction, one may work in a mixing
zero-entropy factor with one fixed finite generating partition, fixed bounded
centered cylinder observables, and an arbitrary signed separated row.  After
one finite-ordering subsequence and a common translation, write

```text
0=t_0(m)<t_1(m)<...<t_(r-1)(m),
d_a(m)=t_(a+1)(m)-t_a(m)->infinity.                    (0.1)
```

For every adjacent cut `a`, the prefix and suffix products have nonzero
mutual pairing.  Each pairing has an exact conditional-expectation
representation through the future and past half-line algebras at that gap.
There are two natural common filtrations: the past half-lines form an
increasing chain and the future half-lines form a decreasing chain.

The proposed square-function gain nevertheless fails in the strongest
possible way.

1. In a zero-entropy finite generating process, every one-sided half-line at
   every finite cutoff is the whole coded factor.  All projections in both
   common filtrations are therefore the identity and all their Doob
   differences are exactly zero.  Every cut predictor lies in the common
   terminal algebra; none is charged to an orthogonal increment.

2. The exterior algebra at a cut simultaneously grows on the left and
   shrinks on the right.  Consecutive exterior algebras are generally
   incomparable, so they are not levels of one filtration.  In the
   zero-entropy factor they again collapse to the whole algebra, giving only
   the trivial constant filtration.

3. All cuts reuse one pointwise quantity:

   ```text
   A_(a,m) B_(a,m)=N_m:=product_i U^(t_i(m))f_i.       (0.2)
   ```

   Centering changes its expectation by a product of two proper-block means,
   which tends to zero.  Thus the `r-1` limiting copies of the defect are not
   `r-1` separate energy charges.

4. The associated past--future Hankel operator is unitary in the
   zero-entropy generating factor.  It converges weakly on fixed centered
   vectors by mixing, but its norm is one at every gap.  Summing its norms at
   all cuts counts the same movable energy `r-1` times; there is no Bessel
   inequality because the ranges are not orthogonal.

5. R-593 combines type-correctly but gives no contradiction.  At a strict
   interior cut both complementary products are individually
   `U`-vanishing, yet their pairing remains nonzero.  Tail measurability does
   not turn `U`-vanishing into small norm, a fixed template, or a Doob
   difference.  The tail calculation is precisely another realization of
   R-593's matched diffuse residual.

Exact noisy parity saturates the relevant finite inequalities below.  A primitive
finite-state mixing recurrence realizes the complete all-cut conditional
table for any one finite shape.  A genuine mixing zero-entropy system shows
that one nontrivial variable can be reused in every remote past and future.
Finite tower paintings reproduce every fixed ledger while changing the
partition and scale.  None is asserted to be a least-order counterexample.

The strongest remaining assertion is a defect-specific **moving-window
tightness theorem**: at one actual bad gap, a predictor must be captured
inside the gap and, after translation to a boundary role, belong to a fixed
`L2`-precompact family.  That would lower the order.  Zero entropy,
summability of martingale differences, all-cut repetition, and R-593's
matched vanishing do not supply it.

---

## 1. Exact reduction to one zero-entropy finite coding

### 1.1 Relative Pinsker localization

Let `Pi=Pi(T)` be the completed Pinsker algebra.  The standard relative-K
input used here is the following exact fixed-arity statement, already used
in R-075, Section 2.

> **Imported theorem A (relative Pinsker/K multiple mixing).**  Let
> `(X,B,mu,T)` be an invertible standard probability-preserving system and
> let `Pi(T)` be its completed Pinsker algebra.  The relative Pinsker algebra
> of the extension `B` over `Pi(T)` is `Pi(T)` itself; equivalently, the
> extension over `Pi(T)` is relatively K.  Consequently, for every fixed
> integer `k>=2`, every `f_1,...,f_k in L^infinity(mu)`, and every integer
> array `n_1(m),...,n_k(m)` satisfying
>
> ```text
> min_(i!=j)|n_i(m)-n_j(m)|->infinity,
> ```
>
> one has, for `U f=f o T`,
>
> ```text
> || E(product_(i=1)^k U^(n_i(m))f_i | Pi(T))
>       -product_(i=1)^k U^(n_i(m))E(f_i|Pi(T)) ||_2 ->0. (1.1)
> ```
>
> The tuple may be arbitrarily ordered and signed.  The theorem requires no
> finiteness assumption on `h(T)`; it is a theorem about the completed
> Pinsker factor of an arbitrary invertible standard p.m.p. system.

At the fixed arity `k=r`, integrate (1.1).  Consequently a least-order
defect is retained by the fixed functions

```text
g_i=E(f_i|Pi).                                         (1.2)
```

The Pinsker factor is a factor of a mixing system, hence is mixing.  It has
entropy zero, mixes through every order below `r`, and fails at order `r`.
This is the exact relative-Pinsker reduction; no tail of an arbitrarily
chosen partition is substituted for the Pinsker algebra.

The second imported input is also used with its strict hypotheses.

> **Imported theorem B (Krieger generator with prescribed distribution).**
> Let `(Y,C,nu,S)` be an ergodic aperiodic invertible standard
> probability-preserving system.  Let
> `p=(p_1,...,p_q)` be a finite probability vector with every `p_j>0`.  If
>
> ```text
> h_nu(S)<H(p):=-sum_j p_j log p_j,
> ```
>
> then there is a generating partition `P={P_1,...,P_q}` with
> `nu(P_j)=p_j` for every `j`.

The reduced Pinsker factor is nontrivial (otherwise (1.1) would erase the
retained defect), mixing and hence ergodic and aperiodic, and its entropy is
zero.  Taking `p=(1/2,1/2)` gives `0<log 2`, so Imported theorem B supplies
a fair binary generator `P`.  The ambient system may have infinite entropy:
Imported theorem A has no finite-entropy hypothesis, and Imported theorem B
is applied only to the zero-entropy Pinsker **factor**, never to the ambient
system.

Approximate the finitely many `g_i` once by bounded functions measurable in
one cylinder

```text
alpha=join_(|j|<=L)T^(-j)P.                            (1.3)
```

The partition `alpha` is finite, still generates the factor, and
`h(T,alpha)=0`.  Center the approximants.  For uniformly bounded factors,

```text
|E product_i U^(n_i)g_i-E product_i U^(n_i)g_i'|
 <=sum_i ||g_i-g_i'||_1 product_(j!=i)M_j,             (1.4)
```

uniformly over all signed time tuples.  The approximation can therefore be
fixed before the row and retain, say, half of the original defect.

From now on write the fixed centered real cylinder functions as
`f_0,...,f_(r-1)`, with `||f_i||_infinity<=M_i`, and suppose

```text
c_m=E product_i U^(n_i(m))f_i ->rho!=0.                (1.5)
```

The real formulation is sufficient for sets.  Complex functions require
only the consistent placement of conjugates in the Hilbert pairings.

### 1.2 Ordering arbitrary signed rows

There are only `r!` order types.  Pass to one ordinary subsequence, carry the
role labels with its fixed permutation, and subtract the least time.  This
gives (0.1).  Pairwise separation implies every adjacent gap tends to
infinity.  Original negative times have only been removed by a common
translation; no positivity or arithmetic-progression hypothesis has been
introduced.

Every nonempty proper block is a lower-order separated product.  Hence its
mean tends to the product of the role means, which is zero.  Applying the
same lower-order conclusion to the fixed functions `f_i^2` gives all block
energy limits used below.

### 1.3 Sets and ordinary convergence

One may begin directly with failed rectangle mixing.  Expanding centered
indicators removes all proper terms by lower-order mixing and retains a
nonzero top centered moment.  Alternatively, the uniform estimate

```text
|mu(intersection_i T^(-n_i)A_i)
  -mu(intersection_i T^(-n_i)B_i)|
 <=sum_i mu(A_i triangle B_i)                          (1.6)
```

passes between a fixed generating algebra and arbitrary measurable sets.
The corresponding product-of-marginals difference obeys the same bound, so
the full mixing discrepancy changes by at most twice the right side of
(1.6).
Every subsequence in this report is an ordinary subsequence of the original
bad sequence.  No Cesaro, density-one, or Banach-limit replacement occurs.

---

## 2. Every adjacent cut has an exact tail-predictor representation

For `0<=a<=r-2`, put

```text
A_(a,m)=product_(i=0)^a U^(t_i(m))f_i,
B_(a,m)=product_(i=a+1)^(r-1)U^(t_i(m))f_i,            (2.1)
A_(a,m)^o=A_(a,m)-EA_(a,m),
B_(a,m)^o=B_(a,m)-EB_(a,m).                            (2.2)
```

Then

```text
<A_(a,m)^o,B_(a,m)^o>
 =c_m-EA_(a,m) EB_(a,m) ->rho.                         (2.3)
```

Let `alpha_n=T^(-n)alpha` and define the two half-line algebras at the cut:

```text
L_(a,m)=join_(n<=t_a(m)) alpha_n,
R_(a,m)=join_(n>=t_(a+1)(m)) alpha_n.                  (2.4)
```

The prefix is `L_(a,m)`-measurable and the suffix is
`R_(a,m)`-measurable.  Conditional expectation therefore gives, exactly at
every finite row,

```text
<A_a^o,B_a^o>
 =<E(A_a^o|R_(a,m)),B_a^o>
 =<A_a^o,E(B_a^o|L_(a,m))>.                            (2.5)
```

These are the complementary remote-future and remote-past predictors.  If

```text
E_a=product_(i<=a)||f_i||_2^2,
F_a=product_(i>a)||f_i||_2^2,                          (2.6)
```

then lower-order mixing of the squares and Cauchy--Schwarz yield

```text
liminf_m ||E(A_a^o|R_(a,m))||_2 >=|rho|/sqrt(F_a),
liminf_m ||E(B_a^o|L_(a,m))||_2 >=|rho|/sqrt(E_a).     (2.7)
```

Thus every cut really has positive predictor energy.  Equation (2.7),
however, is a separate Cauchy--Schwarz inequality for each of `r-1`
different target functions.  It does not yet put those energies into
orthogonal subspaces.

There is also an exact pointwise reuse identity:

```text
A_(a,m)B_(a,m)=N_m:=product_iU^(t_i(m))f_i             (2.8)
```

for every `a`.  Formula (2.3) says that the centering correction to this
same random variable tends to zero at every cut.  Repeating the scalar
limit `rho` at all cuts therefore does not manufacture `r-1` copies of a
source-space quantity.

---

## 3. The two common filtrations and their Doob ledgers

For each fixed row `m`, the natural past algebras are nested increasingly,
and the future algebras are nested decreasingly:

```text
L_(0,m) subset ... subset L_(r-2,m),
R_(0,m) supset ... supset R_(r-2,m).                   (3.1)
```

Write `P_a^-h=E(h|L_(a,m))` and `P_a^+h=E(h|R_(a,m))`.
For one fixed `h in L2`, ordinary martingale orthogonality gives

```text
||P_(r-2)^-h||_2^2
 =||P_0^-h||_2^2
   +sum_(a=1)^(r-2)||(P_a^--P_(a-1)^-)h||_2^2,         (3.2)

||P_0^+h||_2^2
 =||P_(r-2)^+h||_2^2
   +sum_(a=1)^(r-2)||(P_(a-1)^+-P_a^+)h||_2^2.         (3.3)
```

These are the exact all-cut Doob square-function ledgers.  Two cautions are
already visible before using entropy.

First, (3.2)--(3.3) concern differences of conditional expectations of one
fixed `h`.  The cut identities (2.5) use the different functions `A_a^o`
and `B_a^o`.  Conditional expectations of different functions at different
levels are not martingale differences.  Putting them in a Hilbert direct sum
makes them orthogonal by definition, but enlarges the input norm budget by
the same sum and gives only the separate bounds (2.7).

Second, the reusable terminal terms in (3.2)--(3.3) cannot be discarded.
Even if some nonzero predictor were a projection of one common `h`, it could
lie in every level and contribute zero to every displayed difference.

### 3.1 No common exterior filtration

One may try instead to use the exterior algebra

```text
E_(a,m)=L_(a,m) join R_(a,m).                          (3.4)
```

As `a` increases, its left half grows and its right half shrinks.  These
algebras are generally incomparable.  In a Bernoulli coordinate process,
when the adjacent gaps exceed one, a coordinate strictly between
`t_(a-1)` and `t_a` belongs to `E_a` but not `E_(a-1)`, while a coordinate
strictly between `t_a` and `t_(a+1)` belongs to `E_(a-1)` but not `E_a`.
Thus no filtration can have all the natural exterior algebras as its exact
levels.  Replacing them by successive joins or intersections changes the
conditional expectations in (2.5).

There is a two-parameter lattice `L_a join R_b`, but orthogonality of
two-parameter increments would require commuting-square or conditional
independence hypotheses not supplied by ordinary mixing.  No such
hypothesis is assumed here.

---

## 4. Zero entropy collapses the square function exactly

For a finite generating partition of a zero-entropy invertible process, the
Rokhlin--Sinai entropy identity gives

```text
join_(n>=N)alpha_n=B_alpha,
join_(n<=N)alpha_n=B_alpha                 (every N).  (4.1)
```

Indeed `H(alpha_0|join_(n>=1)alpha_n)=h(T,alpha)=0`, so
`alpha_0` is measurable in its strict future.  Shifting and finite backward
induction put every coordinate in every future half-line.  Reflection gives
the past assertion.

Applying (4.1) to (2.4) gives

```text
L_(a,m)=R_(a,m)=E_(a,m)=B_alpha            (all a,m). (4.2)
```

Consequently

```text
E(A_a^o|R_(a,m))=A_a^o,
E(B_a^o|L_(a,m))=B_a^o,                               (4.3)
```

and every Doob difference in (3.2)--(3.3) is exactly zero.  The ledgers read

```text
||h||_2^2=||h||_2^2+0.                                (4.4)
```

This is not merely failure to find the correct common filtration.  It proves
that the exact relative-Pinsker reduction places all tail predictor energy
in the common intersection of every proposed level.

Because a standard probability algebra is countably generated, choose one
real random variable `Z` with `sigma(Z)=B_alpha`.  Equation (4.1) puts this
same `Z` in every remote past and future.  All the functions in (2.1) are
measurable functions of `Z`.  Thus one bilateral deterministic tail variable
can literally carry every cut table.  No independence or compactness of its
different decoder functions follows.

### 4.1 The Hankel ledger

Put

```text
P=join_(n<=0)alpha_n,
F=join_(n>=0)alpha_n,
H_d h=E(U^d h|P),          h in L2(F).                 (4.5)
```

In the zero-entropy factor, `P=F=B_alpha`; hence

```text
H_d=U^d,
||H_d h||_2=||h||_2.                                  (4.6)
```

For a fixed centered pair `g,h`, mixing gives

```text
<g,H_dh>=<g,U^dh>->0                                  (4.7)
```

as `|d|->infinity`.  Thus `H_d` converges weakly to zero on the centered
space while retaining operator norm one.  At the `r-1` adjacent gaps,

```text
sum_(a=0)^(r-2)||H_(d_a(m))h||_2^2
 =(r-1)||h||_2^2.                                     (4.8)
```

The terms in (4.8) are not orthogonal images.  The equation is an exact
reuse ledger, not a square-function estimate.  Any Bessel bound would be a
uniform half-line mixing statement, far stronger than ordinary mixing and
false in this zero-entropy factor.

---

## 5. Finite pure-top law: all cuts versus one martingale

Let `Z_0,...,Z_(r-1)` be fair signs with the noisy-parity law

```text
lambda_rho(z)=2^(-r)[1+rho product_i z_i],
-1<=rho<=1.                                             (5.1)
```

Every proper marginal is product.  Put

```text
A_a=product_(i<=a)Z_i,
B_a=product_(i>a)Z_i,
N=product_iZ_i.                                        (5.2)
```

Then, exactly,

```text
A_aB_a=N,                     EN=rho,
E(A_a|Z_(a+1),...,Z_(r-1))=rho B_a,
E(B_a|Z_0,...,Z_a)=rho A_a.                           (5.3)
```

Moreover the two flags are orthonormal and their cross Gram matrix is

```text
E(A_aB_b)=rho 1_(a=b).                                (5.4)
```

Thus the sum of the squared norms of all future predictors is

```text
sum_a||E(A_a|suffix_a)||_2^2=(r-1)rho^2.              (5.5)
```

There is no contradiction when `rho=1`: (5.5) is the norm of an
`(r-1)`-component vector, whose input budget is also `r-1`.  This is the
balanced saturation `C=rho I` from R-593.

Now hold one target fixed, say `Z_0`, and reveal the other roles in order.
Proper-product marginals give

```text
E(Z_0|Z_1,...,Z_k)=0                   (k<r-1),
E(Z_0|Z_1,...,Z_(r-1))=rho product_(i=1)^(r-1)Z_i.    (5.6)
```

The genuine Doob square function has one final jump of energy `rho^2`, not
`r-1` jumps.  Choosing a different target or reveal order moves that final
jump, but changes the martingale.  Summing the last jumps from those
different martingales is the precise invalid charge-counting step.

This finite law also displays the strongest reuse identity: the single
biased parity `N` is independent of every proper role block and satisfies
`A_a=N B_a` for every cut.  Every all-cut covariance is the same expectation
`EN`.

---

## 6. Type-correct combination with R-593

R-593 proves that for every strict interior cut

```text
1<=a<=r-3,                                             (6.1)
```

both centered block sequences `A_(a,m)^o` and `B_(a,m)^o` are
`U`-vanishing, while

```text
<A_(a,m)^o,B_(a,m)^o>->rho.                           (6.2)
```

There is no conflict with (4.3).  `U`-vanishing means that pairing with
every fixed translated test tends to zero after arbitrary dislocation.  It
does not mean norm convergence to zero, small conditional expectation onto
the full zero-entropy factor, or orthogonality to another moving
`U`-vanishing sequence.  In fact (4.3) says the tail projection leaves each
sequence unchanged.

The simultaneous R-593 profile decomposition puts (6.2) in the residual
Gram matrix.  The present common-tail calculation gives the same conclusion
in filtration language: the defect lies in the common terminal component,
not in orthogonal Doob increments.  Endpoint profiles from R-593 remain
different `(r-1)`-block sequences at different role frames and cannot be
identified as increments of one target martingale.

For centered indicators, R-593's exact lower-triangular contraction remains
the strongest finite all-cut estimate.  Tail square functions add no new
factor to its bound.  Balanced parity (5.1) saturates both ledgers.

---

## 7. Finite-window predictors and the moving-gap quantifier

Equation (4.1) is an infinite-half-line statement.  For fixed `N`, put

```text
G_(N,L)^+=join_(n=N)^(N+L)alpha_n,
G_(N,L)^-=join_(n=N-L)^N alpha_n.                     (7.1)
```

Then, for every fixed `N`,

```text
E(h|G_(N,L)^+) ->h,
E(h|G_(N,L)^-) ->h                     as L->infinity (7.2)
```

for every `h in L2(B_alpha)`.  The valid quantifier is

```text
for every N and epsilon there exists L(N,epsilon).     (7.3)
```

It gives no comparison between `L(N,epsilon)` and a moving adjacent gap.

For a centered fixed `h` and fixed `L`, mixing plus finite dimensionality
gives

```text
||E(h|G_(N,L)^+)||_2->0                   as N->infinity. (7.4)
```

Thus the limits in (7.2) and (7.4) do not commute.  A window length selected
after the row may recover positive energy, but its translated decoder is a
moving weakly-null template.  R-362 proves more: for any adjacent gap
`q_m->infinity`, one can choose `L_m->infinity`, `L_m<q_m`, such that the
captured prefix energy still tends to zero.  Merely fitting a growing window
inside a gap therefore gives no positive predictor.

Conversely, a window which does recover a fixed nonzero anchor may have to
cross one or all later tuple sites.  It cannot then be grouped as one fixed
boundary observable for lower-order mixing.  No uniform `alpha`-mixing or
uniform finite-window approximation is assumed in this report.

---

## 8. Stress models and their exact scopes

### 8.1 Primitive noisy-parity recurrence

Fix one finite shape

```text
S={0=s_0<s_1<...<s_(r-1)=D}                           (8.1)
```

and `|rho|<1`.  Let `epsilon_n` be iid signs with mean `rho` and define

```text
X_(n+D)=epsilon_n product_(j=0)^(r-2)X_(n+s_j).       (8.2)
```

The uniform law on the `D`-sign register is stationary.  Every appended
sign can take either value with positive probability, so after `D` steps
every register reaches every other register with positive probability.  The
finite state chain is primitive and its two-sided shift is mixing of all
orders.

At every translate of `S`,

```text
product_(s in S)X_(n+s)=epsilon_n.                    (8.3)
```

The `S`-marginal is exactly (5.1), including every all-cut conditional
expectation (5.3).  Hence a single actual mixing process realizes the full
finite square-function stress.  To make the gaps of `S` tend to infinity
while retaining fixed `rho`, the recurrence and therefore the process
change.  This is not a multiple-mixing counterexample; it proves that no
finite-shape or finite conditional-expectation inequality can be the
missing origin-sensitive theorem.

### 8.2 Genuine mixing zero-entropy reuse

Take any nontrivial mixing zero-entropy automorphism with a finite generator,
for example a restricted-growth mixing rank-one staircase with a Krieger
generator.  Equation (4.1) holds in this one fixed system.  A fixed
nonconstant centered variable belongs simultaneously to every remote past
and future, and can be approximated from finite windows receding in either
direction.  Its orbit is weakly null by mixing while its norm is constant.

This is a genuine one-transformation realization of tail reuse and of the
unit-norm Hankel ledger (4.6).  It is not asserted to carry a least-order
defect.  Its role is to refute any implication from mixing, zero entropy,
bilateral determinism, or summable innovations to orthogonal all-cut energy.

Positive-entropy bilaterally deterministic generators give a related
warning: an exterior tail can be the whole factor even when both standard
one-sided tails are trivial.  Thus replacing the two one-sided chains by the
incomparable exterior algebras would not repair the argument.

### 8.3 Finite tower painting

Let `F subset [0,D]` be a fixed finite shape and let `nu` be any prescribed
finite `F`-name law, such as (5.1).  On a Rokhlin tower of height `H>D`, split
the base according to the `H`-block law of a stationary finite process whose
`F`-marginal is `nu`, and paint the levels by the sampled word.  Every level
whose translated `F`-window stays inside the tower has exactly the law
`nu`.  The unsafe fraction is at most

```text
tower complement +D/H.                                (8.4)
```

One may augment the word label by a common finite seed and copy that seed
into finite decoder blocks placed beyond all selected cuts.  All those block
algebras then project that seed identically; the successive differences of
those conditional projections have zero energy.  Taking `H` large makes
every fixed finite conditional table arbitrarily accurate.

What changes with the stage is the tower, painting, decoder radius, and
usually the partition.  Passing to one fixed limiting finite partition
requires block-stability estimates multiplied by the moving decoder length.
The tower construction supplies none.  It is a finite-stage stress, not an
escaping bad row of one fixed observable.

---

## 9. The order-three audit

For `r=3` there are only the cuts

```text
f_0 | U^(t_1)f_1 U^(t_2)f_2,
f_0 U^(t_1)f_1 | U^(t_2)f_2.                         (9.1)
```

There is no strict interior cut, so the interior `U`-vanishing theorem of
R-593 is vacuous.  The past chain has two equal levels and the future chain
has two equal levels after the zero-entropy reduction.  Their unique
possible Doob differences are zero.

For sign witnesses the tuple-origin cancellation from R-075 reads, after
aligning the two complementary endpoint products,

```text
R_m . U^(t_2(m))L_m
 =f_0 . U^(t_2(m))f_2.                                 (9.2)
```

Ordinary twofold mixing determines the expectation of the right side, but
does not preserve a positive square of the top defect.  Keeping both
predictors at one origin instead produces a moving four-site expression.
Thus `r=3` contains the same reuse wall in its smallest form and supplies no
special base-case escape.

---

## 10. What a successful square-function theorem would have to add

The unconditional quantitative conclusions are the per-cut estimates
(2.7), the Doob identities (3.2)--(3.3), the exact reuse (2.8), and the
R-593 all-cut contraction.  They yield no lower-order coefficient.

An inequality of the schematic form

```text
sum_a |rho|^2/(E_aF_a) <=1                             (10.1)
```

would create a finite-energy gain, but it is false for the pure parity law:
`E_aF_a=1` and `rho=1` are possible for every `a`.  Restricting (10.1) to
literal bad graph rows would therefore be a new one-transformation theorem,
not a martingale identity.

A sufficient origin-sensitive replacement is the following.  At some cut,
let `p_m` be a finite-window predictor captured strictly inside the adjacent
gap.  If, after translation to one boundary role and multiplication by that
fixed boundary observable, the resulting functions lie in one norm-compact
family and retain nonzero correlation, pass to a strong limit.  Grouping the
boundary role with that fixed limit leaves at most `r-1` separated fixed
clusters, contradicting least-order minimality.

The two requirements are both essential:

```text
fitted capture before the next tuple site,
fixed-template L2 precompactness after boundary translation. (10.2)
```

Zero entropy gives only pointwise-in-cutoff reconstruction.  After translation
to the boundary frame, mixing forces every positively normed moving predictor
template to be weakly null and hence nonprecompact.  R-593 shows that at an
interior cut both sides can be exactly of this diffuse type while retaining
their mutual pairing.  Proving (10.2) from the literal powers of one source is
therefore the theorem-strength gap.

---

## 11. Audit checklist

1. **Relative Pinsker.**  The reduction uses the relative-K characteristic
   factor theorem before choosing a symbolic generator.  No arbitrary
   partition tail is called the global Pinsker algebra.
2. **Fixed finite coding.**  The generator and cylinder partition are fixed
   before the row and every conditional expectation uses that same
   partition.
3. **Signed times.**  A finite order-type subsequence and common translation
   handle all negative and interlaced original tuples.
4. **Ordinary limits.**  Every bad correlation and lower-order limit is an
   ordinary subsequential limit; no averaging changes the target.
5. **Correct Doob type.**  Orthogonality is used only for differences of one
   fixed function along one nested filtration.  Different cut products are
   never declared orthogonal increments.
6. **Terminal component retained.**  Equations (3.2)--(3.3) retain their
   common terminal projections; at zero entropy these carry all the energy.
7. **Exterior scope.**  The natural exterior algebras are explicitly
   incomparable before their zero-entropy collapse.
8. **No moving-window mixing.**  A growing decoder is never treated as a
   fixed observable in an invocation of ordinary mixing.
9. **R-593 scope.**  `U`-vanishing is not strengthened to norm vanishing or
   tail orthogonality.
10. **Stress scope.**  Noisy parity is a finite law; the primitive recurrence
    uses one fixed shape; the zero-entropy model need not have a top defect;
    tower paintings change with the stage.  None is called a counterexample
    to multiple mixing.
11. **Sets.**  Uniform symmetric-difference and bounded telescoping estimates
    extend every fixed-algebra statement to arbitrary measurable witnesses.

The companion checker `verify_r597_all_cut_tail_square_function.py` verifies
the pure-top conditional expectations, the diagonal all-cut Gram matrix, the
single-jump deletion martingale, the collapsed common-tail Doob ledger, and
the primitive recurrence transition and line laws.
