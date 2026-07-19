# R-064: cellular parity factors, pressure, and the moving-filter barrier

This branch starts after the homogeneous sign reduction.  It deliberately
does not replace a noisy parity bias by an exact parity constraint.  Its aim
is to determine whether the algebra of one-dimensional linear cellular
maps, together with entropy or pressure, supplies a compatibility law which
is stronger than the individual biased correlations.

The main conclusions are exact.  A nonzero Laurent filter is a finite-to-one
factor which preserves entropy.  The pressure of one translated parity
interaction is independent of the span and support of the filter.  More
strongly, for every one filter and every nonextreme bias there is an explicit
mixing finite-state Markov/Gibbs process in which all translated checks are
iid with that bias and every proper subcheck of the chosen filter has zero
moment.  Thus all one-row translation consistency and all one-filter
entropy inequalities are sharp.  A fixed filter nevertheless cannot support
a nonvanishing sequence of increasingly separated characters in that model.
The unresolved information is precisely the compatibility of *different
moving filters under one fixed measure*.

All logarithms below are natural.  The binary entropy is

```text
H_2(q)=-q log q-(1-q)log(1-q).                         (0.1)
```

## 1. Sign and Laurent conventions

Write a sign process as `X_n=(-1)^(xi_n)`, where
`xi in F_2^Z`.  For a finite Laurent polynomial

```text
p(u)=sum_(a in A) u^a in F_2[u,u^(-1)]                (1.1)
```

define the cellular map

```text
(Phi_p xi)_t=sum_(a in A) xi_(t+a)  (mod 2),
Y^p_t=(-1)^((Phi_p xi)_t)=product_(a in A)X_(t+a).     (1.2)
```

For another Laurent polynomial `q`, put

```text
chi_q(x)=product_(a in supp(q)) X_a,
muhat(q)=int chi_q dmu.                                (1.3)
```

With these conventions

```text
Phi_p Phi_q=Phi_(pq)=Phi_q Phi_p,
chi_q o Phi_p=chi_(pq),                                (1.4)
```

and every `Phi_p` commutes with the shift.  Multiplication of `p` by a
monomial only translates `Y^p`; it changes neither its bias nor any entropy
statement.  Hence negative exponents cause no problem: normalize every
nonzero nonmonomial `p` so that

```text
p(u)=c_0+c_1u+...+c_d u^d,  c_0=c_d=1, d>=1.          (1.5)
```

The sign of a correlation is retained throughout: every formula below is
valid for `b in (-1,1)`, not only for `b>0`.

Suppose a least failed order is `r` and the homogeneous sign form gives
`r`-point shapes

```text
p_m=sum_(i<r)u^(n_i(m)),
min_(i!=j)|n_i(m)-n_j(m)| -> infinity,
muhat(p_m)->rho!=0.                                   (1.6)
```

Lower-order mixing says that every nonempty proper subpolynomial obtained
by deleting terms of `p_m` has Fourier coefficient tending to zero.  Hence
the law of the displayed `r` signs tends to the canonical noisy-parity law

```text
P(e_0,...,e_(r-1))
 ->2^(-r)(1+rho product_i e_i).                        (1.7)
```

Equation (1.7) is a local limit only.  It supplies no exact parity relation
when `|rho|<1`.

## 2. Every nonzero filter is a zero-relative-entropy factor

**Lemma 2.1 (exact fiber cardinality).**  For normalized `p` of span `d`,
`Phi_p:F_2^Z -> F_2^Z` is onto and every fiber has exactly `2^d` points.

**Proof.**  Given an arbitrary output `y` and arbitrary initial bits
`xi_0,...,xi_(d-1)`, the equation

```text
y_t=sum_(a=0)^d c_a xi_(t+a)                           (2.1)
```

determines `xi_(t+d)` forward because `c_d=1`, and determines `xi_t`
backward because `c_0=1`.  It therefore gives one and only one bi-infinite
preimage for each of the `2^d` initial states.  QED.

**Lemma 2.2 (entropy and mixing are preserved in the required direction).**
If `mu` is shift invariant and `nu=(Phi_p)_*mu`, then

```text
h(nu)=h(mu).                                           (2.2)
```

If `mu` is mixing, or mixing of order `k`, then `nu` has the same property.

**Proof.**  The mixing assertion is the ordinary factor assertion, applied
to the fixed pullbacks of the test sets.  For entropy, the output block
`Y_[0,N-1]` is determined by `X_[0,N+d-1]`, while a fixed output block has
at most `2^d` compatible input blocks.  Thus

```text
H(Y_[0,N-1]) <= H(X_[0,N+d-1])
              <= H(Y_[0,N-1])+d log 2.                (2.3)
```

Divide by `N` and let `N->infinity`.  QED.

The equality is for each fixed filter.  It is not uniform in a sequence for
which `d=d_m->infinity`; the boundary term in (2.3) is exactly `d_m log 2`.

## 3. Exact pressure and relative-entropy cost of a biased check

Let

```text
f_p(x)=chi_p(x)=(-1)^((Phi_p x)_0).                    (3.1)
```

**Lemma 3.1 (filter-independent pressure).**  On the full two-shift,

```text
P(lambda f_p)=log(2 cosh lambda)                       (3.2)
```

for every real `lambda` and every nonzero `p`.

**Proof.**  The potential is the pullback under `Phi_p` of the one-site
potential `lambda(-1)^(y_0)`.  Every invariant measure on the output full
shift has an invariant lift: lift it first as a probability measure and
average its shifts.  Lemma 2.2 says every invariant lift has the same metric
entropy as its image.  The variational principles on the two full shifts
therefore identify the two pressures.  The one-site partition sum is
`e^lambda+e^(-lambda)`.  QED.

**Corollary 3.2 (sharp entropy inequality).**  If `mu` is invariant and

```text
b=int f_p dmu,                                         (3.3)
```

then

```text
h(mu)<=H_2((1+b)/2).                                  (3.4)
```

Indeed, `h(mu)+lambda b<=log(2 cosh lambda)` and minimizing in `lambda`
gives (3.4).  The same statement follows in finite volume from data
processing relative to fair Haar measure:

```text
(N+d)log2-H(X_[0,N+d-1])
 >=N log2-H(Y_[0,N-1])
 >=N[log2-H_2((1+b)/2)].                              (3.5)
```

This already uses every translate of the check, at positive density.  It is
not merely a bound from one isolated correlation.  Separation of the terms
inside `p` does not strengthen it: both (3.2) and (3.4) are independent of
the span and the number of terms of `p`.

## 4. The sharp noisy-LFSR/Gibbs model for one filter

The preceding pressure bound is attained by a completely explicit mixing
process.  This is the principal adversarial test for any proposed
one-filter lemma.

Fix normalized nonmonomial `p` of span `d` and `b` with `|b|<1`.  Let
`Y_n` be iid bits satisfying

```text
P(Y_n=0)=(1+b)/2,  P(Y_n=1)=(1-b)/2.                  (4.1)
```

On the state space `F_2^d`, write
`S_n=(xi_n,...,xi_(n+d-1))` and use the recurrence

```text
xi_(n+d)=Y_n+sum_(a=0)^(d-1)c_a xi_(n+a).             (4.2)
```

For each prescribed innovation `Y_n`, (4.2) is a bijection from `S_n` to
`S_(n+1)`.  The uniform distribution on `F_2^d` is stationary: for a fixed
target state its two possible predecessor states have innovation labels
`0` and `1`, so their incoming probabilities add to one.  Because both
innovation probabilities are positive, the transition graph is the full
de Bruijn graph; it is irreducible and has the all-zero self-loop.  The
stationary state chain, and therefore the sign process `X`, is mixing.

Denote its law by `mu_(p,b)`.

**Theorem 4.1 (exact one-filter adversary).**  The process `mu_(p,b)` has all
of the following properties.

1. `X_0` is fair, so `int X_0 dmu_(p,b)=0`.
2. `Phi_p X=Y` is iid and `E Y^sign_0=b`; in particular every translated
   `p`-check has bias `b`.
3. Its entropy is exactly

   ```text
   h(mu_(p,b))=H_2((1+b)/2).                           (4.3)
   ```

4. For every nonzero finite Laurent polynomial `q`,

   ```text
   muhat_(p,b)(q)=
      b^(wt(s)),  if q=p s for a Laurent polynomial s,
      0,          if p does not divide q.              (4.4)
   ```

5. Every nonempty proper subpolynomial of `p` has zero moment, while
   `muhat_(p,b)(p)=b`.  Thus the signs on `supp(p)` have exactly the
   canonical noisy-parity law

   ```text
   2^(-wt(p))(1+b chi_p).                              (4.5)
   ```

**Proof.**  The state is uniform, which proves (1).  The construction makes
the conditional law of every innovation, given the entire past, equal to
(4.1), proving that the innovations are iid and giving (2).  Formula (4.3)
follows either from the transition entropy or Lemma 2.2.

For (4), condition on the whole innovation sequence.  Since every fixed
innovation update is a bijection, the initial state remains uniform after
conditioning on any finite past and future innovation block.  Passing to
the limit, the conditional law on each affine fiber of `Phi_p` is uniform.
A character `chi_q` is constant on these fibers exactly when it annihilates
`ker Phi_p`.  By Pontryagin duality and (1.4), that annihilator is the image
of multiplication by `p`, namely the ideal `(p)`.  If `q=ps`, then
`chi_q(X)=chi_s(Y)`, whose expectation is `b^(wt(s))`; otherwise the uniform
fiber average is zero.  A proper subpolynomial of normalized `p` cannot be
a multiple of `p`, proving (5).  QED.

There is also a finite-volume Gibbs/Riesz-product formula.  For every input
block of length `N+d`,

```text
P(x_[0,N+d-1])
 =2^(-(N+d)) product_(t=0)^(N-1)(1+b chi_(u^t p)(x)). (4.6)
```

If `b=tanh lambda`, this is the one-dimensional Gibbs equilibrium for
`lambda f_p`.  Formula (4.6) shows directly that *all* overlapping translated
biased checks are simultaneously consistent.  The overlap does not force a
hidden phase or a lower-order moment.

The mixing constants are not uniform in `p`.  For example, with
`p=1+u^d`, (4.4) gives

```text
E(X_0 X_d)=b                                           (4.7)
```

even though each fixed process is mixing.  Letting `d` vary rules out any
span-independent mixing threshold derived from the finite-state
description.

## 5. Why the sharp model is not a global counterexample

The same Fourier formula proves that a *fixed* noisy filter cannot carry a
persistent increasingly separated character.

**Lemma 5.1 (bounded quotient weight leaves a bounded gap).**  Let `p` be a
fixed nonmonomial Laurent polynomial of span `d`.  If `s!=0` and
`wt(s)<=K`, then `q=ps` has two support points at distance at most `Kd`.

**Proof.**  Partition `supp(s)` into components by joining two consecutive
points when their gap is at most `d`.  Distinct component products have
disjoint supporting intervals, so cannot cancel each other.  A component
of `k<=K` points has diameter at most `(k-1)d`, and its product with `p` is
supported in an interval of length at most `kd<=Kd`.  That product is not a
monomial: otherwise the nonunit `p` would divide a unit in the Laurent
polynomial ring.  It therefore contributes two surviving support points in
that interval.  QED.

**Corollary 5.2 (separated coefficients vanish in the sharp model).**  If
`q_m` are nonzero Laurent polynomials with

```text
min{|a-a'|:a,a' in supp(q_m), a!=a'} -> infinity,      (5.1)
```

then, for every fixed `p` and `|b|<1`,

```text
muhat_(p,b)(q_m)->0.                                   (5.2)
```

If `p` does not divide `q_m`, the coefficient is zero.  Otherwise write
`q_m=p s_m`.  A nonvanishing subsequence of `|b|^(wt(s_m))` would bound
`wt(s_m)`, contradicting Lemma 5.1.

Thus Theorem 4.1 defeats every assertion based on one row at one stage, but
it does not defeat the desired theorem.  In the original problem the same
fixed measure would have to satisfy the biases for infinitely many moving
filters `p_m`; the adversarial measure in Theorem 4.1 changes with `p`.

## 6. Polynomial cancellation and exact attenuation

Every fixed filter admits a collision certificate, but its size is
uncontrolled.

**Lemma 6.1 (binomial multiple).**  For every normalized `p` there is
`L_0>=1` such that, for every positive multiple `L` of `L_0`,

```text
p(u) q_L(u)=1+u^L                                     (6.1)
```

for a polynomial `q_L`.

**Proof.**  In the finite ring `F_2[u]/(p)`, the residue of `u` is a unit
because `p(0)=1`.  It has finite multiplicative order `L_0`.  Hence
`u^L=1 (mod p)` for every multiple `L` of `L_0`.  QED.

For an arbitrary input process, (6.1) gives the pointwise identity

```text
product_(t in supp(q_L)) Y^p_t=X_0X_L.                (6.2)
```

If the input is mixing, the expectation of the right side tends to zero as
`L->infinity`.  No lower bound depending only on the one-check bias is
possible.  In the sharp model,

```text
E product_(t in supp(q_L))Y^p_t
 =b^(wt(q_L)),                                         (6.3)
```

and Lemma 5.1 applied to the two-point product `1+u^L` gives

```text
wt(q_L)>=ceil(L/d).                                    (6.4)
```

Thus attenuation can be exponential in the collision span.  Nonlinear
majority can amplify iid biased checks, but it is no longer a character and
does not equal the endpoint product in (6.2).  Exact polynomial cancellation
and nonlinear amplification cannot be interchanged without a new identity.

## 7. Several filters: rank, gcd, and Bezout

For every finite family `p_1,...,p_k`, put
`Y^j=Phi_(p_j)X`.  The rows obey exact compatibility equations

```text
Phi_(p_i)Y^j=Phi_(p_j)Y^i.                             (7.1)
```

They do not contain `k` independent bits of algebraic information per site.

**Lemma 7.1 (rank density is one, not the number of rows).**  Normalize a
fixed finite family so all spans are at most `D`.  From an input block of
`N+D` bits form all `kN` checks `Y^j_t`, `0<=t<N`.  The rank of this linear
map over `F_2` lies between `N` and `N+D`.  Consequently its rank divided by
`N` tends to one.

**Proof.**  The upper bound is the input dimension.  For any one nonzero
`p_j`, the `N` row polynomials
`p_j,u p_j,...,u^(N-1)p_j` are linearly independent because the Laurent
polynomial ring is an integral domain.  QED.

This is why relative-entropy costs from different output rows cannot simply
be added.  Fair Haar input pushes to Haar measure on the algebraic image
code in (7.1), not to product fair measure on `k` full shifts.  The code
already has only `N+O(D)` degrees of freedom.

The Laurent ring is a PID.  For any countable family `{p_m}`, the ideal it
generates has a gcd `d`, attained by a finite subfamily, and finite Bezout
coefficients satisfy

```text
d=sum_(j=1)^J a_j p_(m_j).                             (7.2)
```

Writing `p_m=d s_m` and `Z=Phi_d X` transfers the correlations exactly:

```text
chi_(p_m)(X)=chi_(s_m)(Z).                             (7.3)
```

The process `Z` is mixing and has the same entropy as `X`.  This reduction
does not preserve the crucial geometry: `s_m` can have growing weight and
dense support even when `p_m` has exactly `r` increasingly separated terms.
Nor does (7.2) help by itself: it expresses one fixed character as a product
of finitely many generally nearby checks, and biased variables may have that
product centered.

For tails, let `d_M` generate the ideal of `{p_m:m>=M}`.  After monomial
normalization,

```text
d_M divides d_(M+1).                                  (7.4)
```

If the spans of `d_M` are bounded, the gcds eventually stabilize.  If they
are unbounded, set `d_(M+1)=d_M e_M` and

```text
Z^M=Phi_(d_M)X,
Z^(M+1)=Phi_(e_M)Z^M.                                 (7.5)
```

This is a descending tower of mixing, entropy-preserving cellular factors.
It does not automatically produce a compact factor of `X`.  The biased
coordinate or quotient character changes with `M`, so reverse-martingale
convergence for a *fixed* random variable does not apply.

The unbounded alternative is real, not a technical pathology.  In
characteristic two, for any `r`-term `p_0`,

```text
p_m(u)=p_0(u)^(2^m)=p_0(u^(2^m))                      (7.6)
```

still has exactly `r` terms and its pairwise gaps diverge.  Moreover the
tail gcd is `d_M=p_M`, so its span diverges.  This Frobenius family prevents
an argument from silently replacing the moving filters by one stabilized
finite cellular factor.

There is one legitimate controlled-quotient consequence.

**Lemma 7.2 (fixed quotient arity).**  Let `X` be mixing of order `K`, let
`p` be fixed, and let

```text
s_m=sum_(j=1)^K u^(t_j(m)),
min_(i!=j)|t_i(m)-t_j(m)|->infinity.                   (7.7)
```

Then

```text
muhat(p s_m)->muhat(p)^K.                              (7.8)
```

**Proof.**  The left side is
`E product_j Y^p_(t_j(m))`.  Apply order-`K` mixing to the fixed factor
process `Y^p`.  QED.

For `K=2`, only ordinary mixing is used.  Arbitrary sparse filters `p_m` do
not admit a representation (7.7) with one fixed `p` and controlled `K`.
Allowing `p` or `K` to move returns exactly to the forbidden moving-test or
attenuation problem.

## 8. Hidden phase, exact LFSR, Gibbs, and zero entropy

The extreme and noisy cases behave differently.

**Lemma 8.1 (an exact fixed check is a finite phase).**  If a stationary
process satisfies `|muhat(p)|=1` for one fixed nonmonomial `p`, then it is
supported on at most `2^d` solutions of one affine LFSR recurrence.  A
mixing invariant measure on this finite set is a point mass.  In particular
it cannot have a centered sign coordinate.

**Proof.**  A sign of expectation `+/-1` is constant almost surely.  By
stationarity, all translated `p`-checks have that same deterministic value
on a common conull set.  The recurrence is then forced by its first `d`
bits, so there are at most `2^d` solutions.  A finite ergodic permutation is
a cycle, and a cycle of length greater than one is not mixing.  A point mass
has a noncentered sign coordinate.  QED.

The conclusion fails as soon as `|b|<1`: Theorem 4.1 is mixing and has no
nontrivial finite phase factor.  Likewise, a sequence
`muhat(p_m)->+/-1` with `p_m` moving does not give one exact recurrence;
passing to an ultralimit would only create an exact relation in the
ultralimit, not a measurable compact factor of the original process.

Theorem 4.1 is simultaneously the LFSR, finite-state Markov, Gibbs, and
Riesz-product audit.  It realizes every nonextreme one-row law and saturates
pressure.  A proposed Riesz-product argument must therefore use cross-row
Fourier coefficients involving at least two different filters; positivity
inside one principal ideal `(p)` is already compatible with mixing.

Entropy does not become stronger after the standard Pinsker localization.
At `h(mu)=0`, (3.4) is only the upper bound `0<=H_2((1+b)/2)`.  Even a
translation-wide biased fixed check is compatible with zero entropy.  To
see this concretely, let `T` be any nontrivial mixing zero-entropy
automorphism.  By a tall Rokhlin tower choose a half-measure set `A` with
`mu(A triangle T^(-1)A)` as small as desired.  Then

```text
X_n=2 1_A(T^n x)-1                                    (8.1)
```

is a centered mixing zero-entropy sign process and

```text
E(X_0X_1)=1-2mu(A triangle T^(-1)A)                   (8.2)
```

is nonzero, even arbitrarily close to one.  This is only a fixed local
two-term filter, not a counterexample to multiple mixing.  It proves that
zero entropy plus mixing supplies no contradiction to a biased cellular
factor without the moving sparse geometry.

Finally, lower-order independence on the sparse sites does not give a lower
bound on consecutive entropy.  It concerns zero-density samples, and the
conditional entropy given the entire past can be much smaller than the
conditional entropy visible on one sparse hyperedge.  Thus pressure, which
gives the upper bound (3.4), cannot be reversed from (1.7).

## 9. Exact frontier of the cellular/pressure route

For the original fixed process define, for every stage,

```text
Y^(m)=Phi_(p_m)X.                                     (9.1)
```

Each `Y^(m)` is mixing, has entropy `h(X)`, and has one-site mean tending to
`rho`.  For any finite translation polynomial `q`, the complete consistency
identity is

```text
E chi_q(Y^(m))=muhat(p_m q).                           (9.2)
```

Ordinary mixing controls (9.2) when `m` is fixed and the support of `q`
is sent apart afterward.  Polynomial cancellation controls (9.2) for a
moving, generally high-weight `q_m`.  Neither permits exchanging those two
limits.  Theorem 4.1 proves that no one-filter pressure, positivity, or
translation-consistency inequality can supply a quotient-size-independent
lower bound.

The strongest surviving target specific to this route would be a theorem of
the following form:

> If one fixed mixing measure has `muhat(p_m)->rho!=0` for fixed-weight
> filters whose internal gaps diverge and all proper sparse coefficients
> vanish, then the cross-filter identities
> `muhat(p_m q+p_l s)` force either a nontrivial fixed compact factor or a
> nonzero proper separated coefficient.

No such implication has been proved here.  It is not a consequence of gcd,
Bezout, finite-to-one entropy preservation, one-filter pressure, or the
translated collision identity.  Without an additional quantitative
cross-filter statement it has the full strength of the least-failed-order
problem: the hypotheses are exactly the canonical homogeneous obstruction,
and either proposed conclusion would contradict mixing or minimality.

Concrete adversarial tests which every reopening must survive are:

1. the exact mixing Gibbs law `mu_(p,b)` for every individual moving shape;
2. the exponential quotient attenuation (6.3)--(6.4);
3. the rank-one-per-site algebraic image of arbitrarily many fixed rows;
4. the Frobenius chain (7.6), whose tail gcd never stabilizes;
5. exact LFSR phases at `|b|=1` versus noisy mixing at every `|b|<1`;
6. zero-entropy mixing processes with a strongly biased fixed cellular
   check.

Accordingly this family is blocked at a genuinely simultaneous, multirow
compatibility law.  It should be reopened only with a new invariant which
uses one fixed input measure across several `p_m` and yields a bound uniform
in their spans, quotient weights, and Bezout complexity.  Replacing that
law by “persistent bias creates a phase” would be false for one filter;
replacing it by unrestricted uniformity over moving filters would simply
assume the desired theorem.
