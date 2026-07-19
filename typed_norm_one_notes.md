# R-105: typed norm-one phases, marginal Haar rigidity, and automatic Pinsker exclusion

## 0. Verdict

There is a sharp extension of the homogeneous norm-one calculation in
R-099, but its conclusion has to be stated carefully.

Let `r=s+1>=3`, let `lambda` be a diagonally invariant joining on `X^r`
whose every proper marginal is product, and let

```text
Pi_i:X -> K,                 0<=i<=s,                  (0.1)
```

be equivariant maps into one compact metrizable **abelian** group system
`(K,alpha)`.  If

```text
product_(i=0)^s Pi_i(x_i)=c                 lambda-a.s., (0.2)
```

then all role laws are Haar measures on translates of one and the same
closed subgroup:

```text
(Pi_i)_*mu = m_(b_i H),
alpha(H)=H,
product_i b_i H=cH.                                   (0.3)
```

This does not require the role laws to have been equal.  The proof uses
all output anchors.  For every character, the moduli of all role Fourier
coefficients are simultaneously zero or simultaneously one.  Equivalently,
all symmetrized laws are the same idempotent Haar measure `m_H`.

What (0.3) gives is a common **marginal Haar model**, not a common
realization inside `X`.  The maps `Pi_i` can be different factor maps onto
isomorphic copies of `(H,alpha)`.  Even if every marginal process is the
full Bernoulli group shift, mixed correlations of the different codings are
not controlled by the Bernoulli property of any one marginal.

For an actual separated off-diagonal norm-one coefficient in the
least-failed-order/proper-product setting, the typed exact sector is
completely excluded.  Let `P` be the Pinsker algebra and put
`h_i=E(g_i|P)`.  Relative mixing over `P` and the `L^2` equality case force
every original unit phase `g_i` to be `P`-measurable.  The common marginal
Haar systems in (0.3) would then be nontrivial compact abelian factors of a
zero-entropy system.  They are mixing, hence have positive entropy by
Rokhlin's compact-group entropy theorem, a contradiction.  This argument
uses no common-coding assumption.

There is also a direct algebraic exclusion under a different extra
hypothesis.  If the joint same-point coding `(Pi_0,...,Pi_s)_*mu` is itself
Haar on a coset of an invariant subgroup (in particular, if all maps are
affine maps of one common compact algebraic factor, or if the role factors
are independent Haar factors), then their join is a mixing algebraic
`Z`-factor and is mixing of all orders.  It contradicts (0.2) directly.

The Haar marginal theorem alone still does not give a common-factor map.
Independent role tracks give an invariant proper-product typed XOR joining;
even a pairwise-independent noisy-parity law for the role tracks has all
individual marginals Haar while its joint same-point law is not Haar on a
coset.  Moreover, independent tracks admit an exact row--column sum-grid
completion with an iid upper-left corner.  The same construction works for
any finite quasigroup, including nonmedial ones.  Thus the mixed sum-grid
identity does not align typed codings.  These static models show why the
relative-Pinsker equality argument, rather than a silent coding
identification, is essential to the off-diagonal exclusion.

Finally, cyclic-root homogenization does not preserve the norm-one relation.
The additive polarization of R-056 produces one bounded observable, and its
Bernoulli sign lift produces one sign with a soft coefficient, but neither
gives a deterministic phase product.  A phase-valued monomial on the cyclic
root necessarily produces unwanted role factors in other product
coordinates.  Hence the complete exact theorem does not automatically
extend to the general soft coefficient.  Exact no-noise homogenization is
available when the role maps are already fixed shifts/affine images of one
common algebraic coding; that case is covered by the joint-Haar exclusion.

## 1. From a unit-modulus coefficient to a process relation

The relevant norm-one hypothesis can be obtained directly from a cluster
coefficient.  Let `g_i:X->T` be unit-modulus observables and let
`p_i(m)` be pairwise separated.  Suppose

```text
int product_i g_i(T^(p_i(m))x) dmu -> zeta,
|zeta|=1.                                               (1.1)
```

After passage to an off-diagonal cluster joining `lambda`,

```text
product_i g_i(x_i)=zeta                  lambda-a.s.   (1.2)
```

Indeed a unit-modulus random variable whose expectation has modulus one is
constant.  At the finite stages one has the stronger quantitative form

```text
||product_i g_i o T^(p_i(m))-zeta||_2^2
 =2-2 Re(overline(zeta) int product_i g_i o T^(p_i(m)))
 ->0.                                                   (1.3)
```

Diagonal invariance makes (1.2) hold at every orbit time simultaneously.
Define

```text
Pi_i(x)=(g_i(T^n x))_(n in Z) in K=T^Z.                (1.4)
```

On one conull set,

```text
product_i Pi_i(x_i)=c,
c=(zeta)_(n in Z).                                     (1.5)
```

More generally the arguments below use a compact metrizable abelian group
`K`, an automorphism `alpha`, equivariant `Pi_i`, and an `alpha`-fixed
`c`.  Invariance of `lambda` itself forces `alpha(c)=c`.  Multiplying the
`Pi_i` by fixed constants whose product is `c^(-1)` normalizes `c` to the
identity and does not affect centering of scalar phases.

The proper-product hypothesis is essential.  It implies not merely that
one chosen input family is independent, but that the family obtained after
omitting **any** role is independent.  Section 2 uses every such anchor.

## 2. The all-anchor typed convolution equations

Write

```text
nu_i=(Pi_i)_*mu,
check(nu_i)(A)=nu_i(A^(-1)).                           (2.1)
```

Fix an output anchor `k`.  Since the other `r-1` system states have law
`mu^(r-1)`, their process values are independent with laws `nu_i`.  Solving
(0.2) for the omitted role gives

```text
nu_k=delta_c * convolution_(i!=k) check(nu_i),
                     0<=k<=s.                          (2.2)
```

Commutativity of `K` is being used.  Equation (2.2) for only one `k` is
just an output-convolution formula and has little rigidity.  The complete
family of `r` equations is different.

For `chi in Khat`, put

```text
a_i(chi)=int_K chi(y) dnu_i(y),
q_i(chi)=|a_i(chi)|.                                   (2.3)
```

Fourier transformation of (2.2) gives, for every `k`,

```text
a_k=chi(c) product_(i!=k) overline(a_i),
q_k=product_(i!=k)q_i.                                 (2.4)
```

### Lemma 2.1 (typed zero--one modulus law)

For every character `chi`, exactly one of the following holds:

```text
q_0=...=q_s=0,
q_0=...=q_s=1.                                         (2.5)
```

#### Proof

If one `q_j` is zero, (2.4) makes every `q_k`, `k!=j`, zero.  Since
`r-1>=2`, the equation for `j` then also has zero right side.

If all `q_i` are positive, put `P=product_i q_i`.  Equation (2.4) says

```text
q_k^2=P                                                (2.6)
```

for every `k`; hence all `q_k` equal one number `q>0`.  Then
`q=q^(r-1)`.  Since `r>=3` and `0<q<=1`, `q=1`.  QED.

The assertion is false at `r=2`: the equations then only equate two
Fourier moduli, which may take arbitrary values in `[0,1]`.

## 3. The typed Haar-coset theorem

Let

```text
L={chi in Khat: |a_i(chi)|=1},                         (3.1)
```

where Lemma 2.1 makes the definition independent of `i`.

### Theorem 3.1 (common marginal Haar structure)

There are a closed subgroup `H<=K` and points `b_i in K` such that

```text
H=L^perp,
nu_i=m_(b_iH)                    for every i,
product_i b_iH=cH.                                    (3.2)
```

If every `nu_i` is `alpha`-invariant, then

```text
alpha(H)=H,
alpha(b_i)H=b_iH.                                      (3.3)
```

After identifying `b_iH` with `H`, the role dynamics are the affine maps

```text
h |-> d_i alpha(h),
d_i=b_i^(-1)alpha(b_i) in H,                           (3.4)
```

with one common linear part `alpha|H` but possibly different translations.

#### Proof

For a fixed probability `nu`, the set of characters with unimodular
expectation is a subgroup: equality in the triangle inequality says that
each such character is constant `nu`-almost surely, and products and
inverses remain constant.  Thus `L` is a subgroup.  For each `i`, the
constants `chi |-> a_i(chi)`, `chi in L`, form a character of `L`.
Pontryagin duality supplies a coset `b_iH` on which these are precisely the
character values.

For `chi notin L`, Lemma 2.1 gives `a_i(chi)=0`.  The Fourier transform of
Haar measure on `b_iH` is

```text
hat(m_(b_iH))(chi)=chi(b_i)  if chi in L,
                    0        otherwise.               (3.5)
```

Fourier uniqueness proves `nu_i=m_(b_iH)`.  The support relation (0.2), or
equivalently the phases in (2.4), gives the quotient identity in (3.2).

Invariance sends the stabilizer of `nu_i` to itself, proving
`alpha(H)=H`, and sends the support coset to itself, proving (3.3).
Formula (3.4) is then immediate.  QED.

There is also an idempotent-measure formulation.  Put

```text
sigma_i=nu_i*check(nu_i).                              (3.6)
```

All `sigma_i` have the same Fourier transform, equal to `1_L`; hence

```text
sigma_0=...=sigma_s=m_H,
m_H*m_H=m_H.                                           (3.7)
```

Thus the typed equations manufacture one common idempotent measure even
though the original measures differ.  Kawada--Ito identifies an idempotent
probability on a compact group as Haar measure on a compact subgroup.  In
the abelian setting the Fourier proof above also identifies every translate
and is self-contained.

If a scalar time-zero character is centered, it does not belong to `L` and
is nontrivial on `H`.  Consequently `H` is not the trivial group.

## 4. What the theorem does and does not identify

Translation by `b_i^(-1)` makes all marginal laws exactly `m_H`.  Therefore
the abstract factor systems are isomorphic affine copies of one compact
algebraic `Z`-system.  It does **not** follow that

```text
b_i^(-1)Pi_i=b_j^(-1)Pi_j               mu-a.s.,       (4.1)
```

or that the sigma-algebras generated by the maps agree.  Define the
same-point join coding

```text
Gamma(x)=(b_0^(-1)Pi_0(x),...,b_s^(-1)Pi_s(x)) in H^r,
rho=Gamma_*mu.                                         (4.2)
```

Theorem 3.1 determines every coordinate marginal of `rho` and nothing more.
In particular it neither makes `rho` Haar nor makes it a group joining.

This distinction is exactly where the direct extension of R-099 stops.  In
the homogeneous theorem all roles use one map `Pi`; the stage coefficient
is a correlation inside one algebraic factor.  In the typed theorem it is
a mixed correlation of several factor maps.  Multiple mixing of each
coordinate factor separately does not control that mixed correlation.

### Theorem 4.1 (joint-Haar exclusion)

Assume in addition that `rho` in (4.2) is Haar measure on a coset of a
closed subgroup `J<=H^r` invariant under the diagonal action of `alpha`
(with the affine translations in (3.4) included in the coset action).
Then (0.2) cannot be the support relation of a separated off-diagonal
cluster joining of a mixing `T`.

#### Proof

The join coding `Gamma` is now a compact metrizable abelian algebraic
factor of `T`.  Its affine automorphism is mixing because factors of a
mixing transformation are mixing.  A mixing affine automorphism of a
compact metrizable abelian group with Haar measure is mixing of every finite
order.  This is the same one-generator algebraic theorem used in R-099; no
`Z^d` assertion is being imported.

Choose a character `chi` which is nontrivial on `H`; for the phase process
one can take the centered time-zero character.  Under the cluster relation,

```text
int product_i chi(Pi_i(x_i)) dlambda=chi(c),            (4.3)
```

which has modulus one.  At stage `m` the left side is the separated
correlation of the fixed coordinate functions
`chi o Pi_i` on the single factor `(J,m_J)`.  All-order mixing of that
factor makes it tend to the product of their means, which is zero.  This
contradicts (4.3).  QED.

The hypothesis holds in each of the following concrete cases.

* All `Pi_i` are affine homomorphic images of one common compact algebraic
  factor map.
* The maps differ only by fixed phases, fixed orbit shifts, or commuting
  compact-group automorphisms of one common Haar coding.
* The normalized role factors are independent under `mu`; then
  `rho=m_(H^r)`.
* More generally their same-point joint law is any algebraic Haar joining,
  not necessarily a graph and not necessarily the product joining.

### Theorem 4.2 (automatic Pinsker localization at norm one)

Let `P=Pi(T)` be the completed Pinsker algebra.  Suppose unit-modulus
observables `g_i` and a pairwise-separated tuple satisfy (1.1).  Then every
`g_i` is `P`-measurable.

#### Proof

Put

```text
R_m=product_i U^(p_i(m))g_i,
h_i=E(g_i|P).                                          (4.4)
```

Equation (1.3) gives `R_m->zeta` in `L^2`; therefore

```text
E(R_m|P)->zeta                      in L^2.             (4.5)
```

The standard relative Pinsker--K theorem says that the extension over `P`
is relatively mixing of every finite order.  For the same arbitrary
pairwise-separated tuple it gives

```text
||E(R_m|P)-product_i U^(p_i(m))h_i||_2 ->0.            (4.6)
```

Its hypotheses are exactly an invertible probability automorphism of a
standard Lebesgue space; no finite-entropy, K, rank, or rate assumption is
placed on `T`.

Combining (4.5)--(4.6),

```text
product_i U^(p_i(m))h_i -> zeta             in L^2.    (4.7)
```

Conditional expectation is an `L^infinity` contraction, so `|h_i|<=1`.
Taking squared norms in (4.7), for every fixed `k`,

```text
1 =lim_m int product_i |U^(p_i(m))h_i|^2 dmu
  <=||h_k||_2^2
  <=||g_k||_2^2=1.                                    (4.8)
```

Hence `||E(g_k|P)||_2=||g_k||_2`.  Equality for the orthogonal projection
onto `L^2(P)` means `g_k=E(g_k|P)` almost surely.  This holds for every
role.  QED.

No lower-order mixing induction was used in (4.8), and no independence was
inserted into the moving product.  The pointwise inequality is what turns
the norm-one limit into role-by-role Pinsker measurability.

The same calculation has a sharp soft remnant.  If along a subsequence

```text
int product_i U^(p_i(m))g_i dmu -> zeta,
rho=|zeta|,                                             (4.8a)
```

then relative Pinsker mixing and Cauchy--Schwarz give, for every `k`,

```text
rho <= liminf_m ||product_i U^(p_i(m))h_i||_2
     <=||h_k||_2.                                      (4.8b)
```

Thus every role has a Pinsker projection of norm at least `rho`.  When
`rho<1` this does not make `h_k` unit modulus or make `g_k`
Pinsker-measurable; the equality case `rho=1` is qualitatively special.

### Theorem 4.3 (zero-entropy exclusion)

Suppose all the `Pi_i` in (0.2) are measurable with respect to one
`T`-invariant zero-entropy factor `P`.  If `T|P` is mixing, then the common
subgroup `H` in Theorem 3.1 is trivial.  In particular no nonconstant, and
hence no centered nontrivial, typed relation (0.2) exists.

#### Proof

Each `(b_iH,m_(b_iH),alpha)` is a factor of `P`, hence is mixing and has
entropy zero.  Mixing of the affine map forces its linear part
`alpha|H` to be ergodic (indeed mixing), and an affine map has the same
entropy as its linear part.  Rokhlin's compact-group entropy theorem says
that every ergodic automorphism of a nontrivial compact abelian group has
strictly positive entropy (V. A. Rokhlin, *On the Entropy of an Automorphism
of a Compact Commutative Group*, 1961).  Therefore `H` must be trivial,
as asserted.  QED.

### Corollary 4.4 (complete typed phase norm-one exclusion)

Let `T` be mixing of every order below a fixed `r>=3` (equivalently for this
argument, assume the relevant cluster joining has every proper marginal
product).  For every fixed centered unit-modulus
`g_0,...,g_(r-1)` and every pairwise-separated integer tuple,

```text
limsup_m |int product_i U^(p_i(m))g_i dmu| < 1.        (4.9)
```

In particular no off-diagonal cluster joining can satisfy the typed process
relation (0.2) for centered phase maps.

#### Proof

If a subsequence had modulus tending to one, pass further so that its phase
converges to `zeta in T`.  Theorem 4.2 puts every `g_i` in the Pinsker
factor.  Their orbit maps `Pi_i` are therefore maps on that zero-entropy
factor.  Theorem 3.1 gives one nontrivial marginal Haar group `H`, and
Theorem 4.3 gives a contradiction.  QED.

### Corollary 4.5 (compact abelian and finite-phase codings)

In the proper-product cluster setting of Theorem 3.1, a nontrivial exact
relation (0.2) cannot arise from a separated off-diagonal sequence of a
mixing transformation which is mixing at every lower order.  This includes
role-specific observables in every finite abelian group.

#### Proof

For every `chi in Khat`, applying `chi` to (0.2) gives a unit-modulus typed
relation.  At the finite off-diagonal stages its expectation tends to
`chi(c)`, so Theorem 4.2 makes every `chi o Pi_i` Pinsker-measurable.
Because `K` is metrizable, its dual is countable and separates points; hence
each complete map `Pi_i` is Pinsker-measurable on one common conull set.
Theorem 4.3 now excludes every nontrivial common subgroup `H`.  If `H` is
trivial, every role coding is constant and cannot supply a centered
nontrivial norm-one obstruction.  QED.

### Proposition 4.6 (matrix Pinsker localization for nonabelian codings)

The automatic localization part does not require commutativity.  Let `G` be
a compact metrizable group, let `y_i:X->G`, and suppose an off-diagonal
cluster satisfies the ordered relation

```text
y_0(x_0)y_1(x_1)...y_s(x_s)=c.                         (4.10)
```

Then every `y_i` is measurable with respect to the Pinsker algebra.

#### Proof

Fix a finite-dimensional unitary representation `pi:G->U(d)` and put
`F_i=pi o y_i`.  At the finite stages define the ordered unitary product

```text
W_m=product_(i=0)^s U^(p_i(m))F_i.                     (4.11)
```

Joining convergence and (4.10) give `E W_m->pi(c)`.  Since every `W_m` is
unitary,

```text
E ||W_m-pi(c)||_(HS)^2
 =2d-2 Re tr(pi(c)^* E W_m) ->0.                       (4.12)
```

Let `H_i=E(F_i|P)` entrywise.  Each `H_i(x)` is a contraction in operator
norm.  Applying relative Pinsker mixing to the finitely many scalar matrix
entries in the expansion of (4.11) gives

```text
product_i U^(p_i(m))H_i -> pi(c)
                 in L^2(HS).                           (4.13)
```

For contractions `A,B`, `||AH_iB||_(HS)<=||H_i||_(HS)`.
Consequently, for every role `k`,

```text
d <= E||H_k||_(HS)^2 <= E||F_k||_(HS)^2=d.             (4.14)
```

Equality in the matrix-valued conditional expectation makes every entry of
`F_k` Pinsker-measurable.  Compact metrizability supplies a countable family
of finite-dimensional unitary representations separating points, so every
`y_k` is Pinsker-measurable.  For a finite group, one faithful regular
representation already suffices.  QED.

Proposition 4.6 reduces a nonabelian exact sector to a zero-entropy group
process problem, but it does not provide the common Haar-coset theorem of
Section 3.  That latter classification is where commutativity was used.

For finite abelian alphabet processes Theorem 4.3 also follows from the
elementary one-dimensional group-shift dichotomy: a mixing group subshift
which is not finite has positive entropy, while a mixing invertible map on
a finite probability space is a point.  The direct prime-field calculation
appears in Section 5.

The unit-modulus and norm-one hypotheses in Theorem 4.2 are essential.  The
conditional Bernoulli sign lift of R-056/R-090 adds an iid coordinate, but
its retained top coefficient is generally soft.  Hence (4.7)--(4.8) does
not apply.  Likewise, conditioning a general phase onto the Pinsker factor
can destroy unit modulus and turn a soft relation into a strict contraction.

## 5. Direct `F_p[u,u^(-1)]` module audit

Take `K=(F_p)^Z` and write

```text
R=F_p[u,u^(-1)].                                       (5.1)
```

For the common subgroup `H` in Theorem 3.1, its annihilator is an ideal

```text
I=H^perp <= R.                                         (5.2)
```

Since `R` is a PID, either `I=0` or `I=(q)` for a nonzero Laurent
polynomial.  In the second case

```text
Hhat=R/(q)                                             (5.3)
```

is finite-dimensional over `F_p`; hence `H` is finite.  A nontrivial
finite affine factor cannot be mixing.  Thus, for centered typed phases in
a mixing system,

```text
I=0,
H=(F_p)^Z,
nu_i = Haar on a full-shift coset                    (all i). (5.4)
```

This is a complete classification of every **marginal** process law.  It
still does not identify the maps `Pi_i`.

There is a similarly elementary proof of Theorem 4.1 in the finite-track
linear case.  Suppose the joint normalized law is Haar on a coset of a
closed subgroup

```text
J <= ((F_p)^d)^Z.                                      (5.5)
```

Its dual is a finitely generated `R`-module

```text
Jhat=R^d/N.                                            (5.6)
```

By the PID structure theorem it is a direct sum of a free module and
modules `R/(q_j)`.  Every nonzero torsion summand is finite and yields a
nontrivial finite factor, forbidden by mixing.  Hence `Jhat` is free.

For fixed characters represented by Laurent vectors `v_i`, a separated
correlation on Haar `J` is nonzero exactly when

```text
sum_i u^(n_i)v_i=0 in Jhat.                            (5.7)
```

In a free Laurent module, the finite supports of the fixed vectors become
disjoint when all `|n_i-n_j|` exceed their support diameters.  Equation
(5.7) then forces every `v_i=0`.  This proves mixing of all orders directly,
including arbitrary signed separated times.  No entropy theorem, spectral
simplicity, or `Z^d` result is used.

The same calculation explains the zero-entropy corollary in this setting.
The only infinite mixing marginal allowed by (5.4) is a full Bernoulli
track, of entropy `log p`; a factor already contained in the Pinsker factor
cannot carry it.

## 6. One output convolution is not enough

It is tempting to start with independent processes `Y_0,Y_1` and define

```text
Y_2=-(Y_0+Y_1),
nu_2=check(nu_0*nu_1).                                 (6.1)
```

This proves only the anchor-`2` equation.  Unless the input measures have
the required translation invariance, `(Y_0,Y_2)` and `(Y_1,Y_2)` are not
independent, so the graph law does not have all proper product marginals.

For a one-site binary example, let `Y_0,Y_1` be independent biased bits and
`Y_2=Y_0+Y_1 mod 2`.  Then

```text
P(Y_2=1|Y_0=0)=P(Y_1=1),
P(Y_2=1|Y_0=1)=P(Y_1=0).                               (6.2)
```

Except in the Haar or degenerate cases, `Y_0` and `Y_2` are dependent.  The
same holds for iid biased processes.  Thus a formula such as
`nu_2=nu_0*nu_1` may not be substituted for the full proper-product
hypothesis.  It is precisely the equations for all omitted anchors that
give Lemma 2.1.

## 7. Exact typed Bernoulli models and a sum-grid completion

The common marginal conclusion does not align factor maps.  Here is an
exact process model which also survives the first mixed-grid test.

Let `A=F_p`, let

```text
X=(A^r)^Z,
mu=Haar,
T=the shift,
Pi_i(x)=the complete orbit process of track i.         (7.1)
```

The `Pi_i` are independent full Bernoulli factors under `mu`.  Define
`lambda` on `X^r` by Haar measure subject to the single process equation

```text
sum_(i=0)^s Pi_i(x_i)=0.                               (7.2)
```

Equivalently, sample the first `s` states independently, set the selected
track of the last state to minus the sum, and sample all its other tracks
independently.  Every proper family of states has law `mu` to the relevant
power: if an input role is omitted, its independent Haar track masks the
output track.  Thus `lambda` is invariant, proper-product, and has the exact
typed relation.  It is not an off-diagonal cluster joining of this
Bernoulli `T`, which is mixing of all orders.

### Proposition 7.1 (typed row--column grid adversary)

There is a law on an `r by r` array `(Z_ij)` such that

```text
* every row has law lambda;
* every column has law lambda;
* the upper-left s by s array consists of iid mu states. (7.3)
```

#### Construction and proof

Sample the upper-left states `U_ij`, `i,j<s`, iid with law `mu`.  The
selected output tracks required for a nonbottom row and a nonright column
are

```text
q_i=-sum_(j<s)Pi_j(U_ij),
t_j=-sum_(i<s)Pi_i(U_ij).                              (7.4)
```

Independently of the corner, sample `W` with Haar law on `A^Z`.  Sample
`A_0,...,A_(s-1)` uniformly on the affine fiber

```text
sum_j A_j=W,                                           (7.5)
```

and, conditionally independently given `W`, sample
`B_0,...,B_(s-1)` uniformly on the same fiber.  Unconditionally both
vectors `A` and `B` have product Haar law.

For `j<s`, construct the bottom state `Z_sj` with

```text
Pi_s(Z_sj)=t_j,
Pi_j(Z_sj)=A_j,                                        (7.6)
```

and fill its remaining tracks independently.  For `i<s`, construct the
right state `Z_i,s` with

```text
Pi_s(Z_i,s)=q_i,
Pi_i(Z_i,s)=B_i,                                       (7.7)
```

and fill the other tracks independently.  Finally set

```text
Pi_s(Z_ss)=-W                                          (7.8)
```

and fill all other tracks independently.

Equations (7.4) give (7.2) on every nonbottom row and nonright column.
Equations (7.5)--(7.8) give it on the bottom row and right column, with the
same bottom-right track.  The unconditional laws of `A` and `B` are
product Haar, and the `q_i` are independent Haar across rows while the
`t_j` are independent Haar across columns.  Therefore each complete row
and column has exactly the relatively independent graph law `lambda`.
The corner was iid by construction.  QED.

Constants and coset labels are inserted by translating the fibers.  Role
permutations and all output-anchor divisions are already valid because
(7.2) is a group quasigroup law.  Hence neither the all-anchor equations nor
the first mixed sum-grid operation forces the selected tracks to coincide.

The example is stronger than a mismatch of notation: in one cell a row
tests `Pi_j(Z_ij)` while a column tests `Pi_i(Z_ij)`.  For `i!=j` these are
different independent tracks.  Consequently the two bottom-cell formulas
do not collapse to the pointwise medial identity of R-099.  That collapse
was legitimate there only because every role used the same coding.

## 8. Pairwise-independent same-point codings still need not be Haar

Even substantial same-point independence does not imply the hypothesis of
Theorem 4.1.  For `r>=3`, let the one-site law on `F_2^r` be

```text
P(a_0,...,a_s)=2^(-r)(1+rho (-1)^(sum_i a_i)),
0<|rho|<1,                                             (8.1)
```

and take its iid shift.  Every proper family of tracks is independent and
fair, so every `Pi_i` is a full Haar Bernoulli process and the maps are even
proper-wise independent under `mu`.  But the full same-point law has full
support with nonconstant density and is not Haar measure on any coset.

One may nevertheless build an invariant proper-product joining with the
exact typed XOR relation: first sample Haar processes `y_i` subject to
`sum_i y_i=0`; then, independently over roles, sample `x_i` from the
conditional law of `mu` given `Pi_i(x_i)=y_i`.  Every proper state marginal
is product and the joining is diagonally invariant.  This is an abstract
joining, not an off-diagonal counterexample for the Bernoulli shift.  It
proves that Theorem 3.1, even augmented by proper-wise independence of the
role maps at one point, does not make their full join algebraic.

## 9. Nonabelian groups and quasigroups

Proposition 4.6 still puts an exact nonabelian group coding in the Pinsker
factor, but the scalar proof of Lemma 2.1 is genuinely abelian.  For a nonabelian
compact group, solving an ordered relation

```text
Y_0Y_1...Y_s=c                                         (9.1)
```

reverses the order on both sides of the omitted variable.  Peter--Weyl
transforms are matrices, and the scalar modulus division in (2.4) is not
available.  Kawada--Ito applies once an idempotent convolution measure has
actually been proved; it does not manufacture commutativity of the typed
equations.  Under extra centrality hypotheses (central role measures and a
central `c`), irreducible transforms are scalar and the zero--one modulus
calculation can be recovered representation by representation.  Turning
that calculation into one common normal-subgroup coset requires a separate
support/Tannaka classification, which is not imported here.  In any case no
such centrality follows from the present joining hypotheses.

Haar measure on any finite nonabelian group gives the basic stress test:
take `s` independent Haar variables and make the last variable the inverse
ordered product.  Every proper family is independent Haar.  With independent
Bernoulli role tracks this gives a typed process joining exactly analogous
to Section 7.  It does not identify the tracks and it supplies no abelian
factor.

The phenomenon is not even specifically group-theoretic.  Let `Q` be a
finite set with an `s`-ary quasigroup operation `F`, and let `X=(Q^r)^Z`
be the independent-track Bernoulli shift.  Impose, coordinatewise,

```text
Pi_s(x_s)=F(Pi_0(x_0),...,Pi_(s-1)(x_(s-1))).          (9.2)
```

Uniform inputs and the Latin division laws make every proper state marginal
product.  The grid construction in Section 7 still works: sample a uniform
output `W`, then sample the bottom and right input vectors independently and
uniformly in the fibers `F^(-1)(W)`.  Their unconditional laws are product
uniform.  Thus every row and column has the same typed quasigroup graph law
and the upper-left corner is iid.

Choose `F` nonmedial (for example, multiplication in a finite nonabelian
group).  The array still exists.  Therefore the mixed sum grid forces the
medial identity only for an **untyped common operation on one cell value**;
it does not force mediality after different coordinate maps are assigned to
the row and column roles.

## 10. Cyclic roots and finite role labels

R-056 turns typed bounded witnesses into one homogeneous bounded witness on
a mixing cyclic root by additive polarization.  Applied to phases, its
observable has the form

```text
F=sum_j z_j g_j(x_(a_j)),                              (10.1)
```

which is not unit modulus.  The conditional Bernoulli sign lift replaces it
by one sign `G`, but the resulting top coefficient is scaled and generally
has modulus strictly below one.  Hence the deterministic support relation
needed in Sections 2--3 is lost.

A direct phase-valued anchored monomial does not repair this.  On the cyclic
root `Y=X^q`, consider the natural multiplicative analogue of the anchored
sum in R-056,

```text
G(x)=product_j g_j(x_(a_j))^(e_j),                     (10.2)
```

with nonzero integer exponents, and translate `G` at the anchored times
`qn_i(m)-a_i`.  The translate indexed by `i` puts the desired
`g_i(T^(n_i(m))x_0)^(e_i)` in source coordinate zero.  But for every other
anchor `k!=i`, the same factor of `G` occurs in the translate indexed by
`k`, now at source coordinate `a_i-a_k` and time near `n_k(m)`.  With the
directed-Sidon anchors used for exact polarization, that source coordinate
contains no second anchored occurrence with which this arbitrary typed
phase can cancel.  It is an unwanted remote phase.  Thus the natural single
phase-valued monomial cannot perform the diagonal coefficient extraction
which the sum (10.1) performs.  This is an audit of the cyclic-root
monomial construction, not a classification of every conceivable nonlinear
phase homogenization.

Putting the role index in an explicit finite cyclic label and defining
`G(x,j)=g_j(x)` would retain phase values, but the cyclic rotation is a
nontrivial finite factor and the extension is not mixing.  The coordinate
root of R-056 remains mixing precisely because it has no such observable
finite label; the price is the additive expansion.

There is an exact no-noise case.  If

```text
Pi_i=b_i phi_i alpha^(a_i) Pi                          (10.3)
```

for one Haar algebraic factor map `Pi`, fixed shifts `a_i`, constants
`b_i`, and commuting affine group maps `phi_i`, then constants and offsets
can be absorbed into the character tests, and all roles already live in
the joint Haar factor generated by `Pi`.  Theorem 4.1 excludes the cluster
relation.  This is alignment discovered from an additional hypothesis, not
an output of cyclic-root homogenization.

Finite cyclic roots used merely to make the times divisible do not alter
this conclusion.  Their residue labels may normalize the time ledger, but
they do not identify independent role factor maps.

## 11. Quantifier and circularity audit

1. The argument starts with an arbitrary pairwise-separated integer tuple;
   no ordering, positivity, or arithmetic-progression form is used.
2. A common time translation is harmless, including for negative times.
   Every process relation is imposed for all `n in Z` on one conull set.
3. The common Haar subgroup follows only because every proper marginal is
   product and hence every output anchor equation (2.2) is valid.  One
   convolution formula is explicitly insufficient.
4. Theorem 3.1 identifies marginal laws, not factor maps, sigma-algebras, or
   their same-point joining.  No pairwise-independent joining is declared
   product.
5. The joint-Haar exclusion invokes algebraic all-order mixing only after a
   genuine compact algebraic factor of the original system has been proved.
   It is not applied separately to marginal factors to control a mixed
   correlation.
6. The zero-entropy exclusion uses marginal factors separately and is valid
   because entropy passes to factors.  For an actual norm-one coefficient,
   Theorem 4.2 proves Pinsker measurability by the equality case of
   conditional expectation; it is not assumed.  An entropy-adding
   homogenization with a soft coefficient does not satisfy that equality.
7. Proposition 7.1 and the quasigroup model are static array adversaries,
   not claimed off-diagonal limits.  They show exactly that the currently
   proved all-anchor and one-step mixed-grid consequences do not align role
   codings.
8. The direct Laurent proof uses the one-variable ring
   `F_p[u,u^(-1)]`.  It does not apply a `Z^d` module theorem or silently
   replace a moving character by a fixed one.

## 12. Strongest lemma and exact remaining boundary

The strongest unconditional typed statement is Theorem 3.1:

```text
exact role-specific phase relation
+ every proper state marginal product
=> one common invariant Haar subgroup for all marginal process laws. (12.1)
```

Theorem 4.2 supplies the additional origin-sensitive statement

```text
off-diagonal norm-one coefficient
=> every role phase is measurable in the Pinsker factor. (12.2)
```

Together with Theorem 3.1 and Rokhlin's positive-entropy theorem, (12.2)
completely eliminates role-specific unit-modulus norm-one clusters at a
least failed order.  No same-point coding alignment is needed.

The static typed grids still prove that the different structural assertion
"the same-point join coding is Haar/algebraic" does not follow from the
all-anchor equations or the mixed row--column grid alone.  That alignment
question is therefore blocked as a proposed route, but it is no longer a
gap in the exact phase theorem.

The remaining boundary is the soft sector `0<|rho|<1`.  There (1.3), (4.7),
and the equality step (4.8) all fail; conditional expectations may be strict
contractions, and cyclic-root/Bernoulli homogenization normally lands
precisely in this regime.  R-105 is a complete exact-sector theorem, not an
order reduction for the general least-order defect.
