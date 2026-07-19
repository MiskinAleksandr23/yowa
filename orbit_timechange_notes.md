# Orbit equivalence and state-dependent Bernoulli time changes

This round tests whether Dye orbit equivalence can turn the multiple-mixing
problem into an optional-stopping theorem for a Bernoulli shift.  The main
distinction is between deterministic Bernoulli times and orbit positions that
are measurable functions of the same Bernoulli sample being observed.

## 1. Exact orbit-equivalence realization and measurability

Let `T` be a nontrivial mixing automorphism of a standard probability space.
It is ergodic.  It is also nonatomic and free modulo null sets.  Indeed, an
ergodic atomic probability-preserving automorphism is a finite cycle, and a
finite cycle of length greater than one is not mixing.  Moreover each
`Fix(T^k)` is invariant; positive measure would make `T^k=Id` almost
everywhere, again contradicting nontrivial mixing.

Let

```
(Omega,beta,S)=({0,1}^Z,(1/2,1/2)^Z,left shift).
```

Dye's theorem gives a measure-space isomorphism `phi` carrying `T`-orbits to
`S`-orbits.  After conjugating and discarding the countable saturations of
the exceptional null sets, there is a Borel probability-preserving
automorphism

```
R=phi T phi^(-1)
```

on an invariant conull subset of `Omega`, and the `R`-orbit and `S`-orbit of
every remaining point coincide.  Both actions are free there.  References
with the exact orbit-equivalence and cocycle statements are Gaboriau's
survey, pp. 2--3,
<https://perso.ens-lyon.fr/gaboriau/Travaux-Publi/Renc-Betti-L2/prepub-293.pdf>,
and del Junco--Sahin, <https://arxiv.org/abs/0705.2220>.

There is consequently a unique integer-valued function `c` such that

```
R omega = S^{c(omega)} omega.                            (1)
```

It is measurable: for each `k in Z`,

```
{c=k}={omega:R omega=S^k omega},                         (2)
```

and the right side is Borel after choosing Borel representatives.  These
sets are disjoint and cover the conull domain.

For every `n in Z`, define `c_n` by

```
R^n omega=S^{c_n(omega)}omega.                           (3)
```

Explicitly,

```
c_0=0,
c_n=sum_(j=0)^(n-1)c o R^j                  (n>0),
c_n=-sum_(j=n)^(-1)c o R^j                  (n<0).       (4)
```

Thus all `c_n` are measurable and satisfy the exact cocycle identity

```
c_(n+m)(omega)=c_n(omega)+c_m(R^n omega).                (5)
```

For almost every `omega`, the map

```
p_omega:Z -> Z,       p_omega(n)=c_n(omega),             (6)
```

is a bijection fixing zero.  Injectivity follows from freeness of `R`;
surjectivity follows from equality of the `R`- and `S`-orbits.  Conversely,
the cocycle identity contains more than the assertion that each `p_omega`
is an arbitrary random bijection: it is the covariance rule

```
p_(R^j omega)(m)=p_omega(j+m)-p_omega(j).                (7)
```

Any probabilistic model that does not verify (7), preservation of `beta`,
and equality of the two orbit relations is only a test of a proposed
intermediate lemma, not a model of the original problem.

## 2. Exact correlation formula

For bounded measurable `f_i` on the original space put
`g_i=f_i o phi^(-1)`.  Then, with either positive or negative integer times,

```
int product_i f_i(T^{n_i}x) dmu(x)
 =int product_i g_i(R^{n_i}omega) dbeta(omega)
 =int product_i g_i(S^{c_(n_i)(omega)}omega) dbeta(omega).       (8)
```

In particular, `T` is twofold mixing if and only if for all bounded `g,h`,

```
int g(omega) h(S^{c_n(omega)}omega) dbeta
   -> (int g dbeta)(int h dbeta)             as |n|->infinity.  (9)
```

The desired order-`r` assertion is exactly the corresponding `r`-factor
version of (9).  Thus conjugacy and orbit equivalence lose neither the
ordinary-limit quantifier nor configurations containing negative times.

For clarity, let `C_(n,k)={c_n=k}`.  Formula (8) can also be written

```
sum_(k_0,...,k_(r-1))
 int_(intersection_i C_(n_i,k_i))
       product_i g_i(S^{k_i}omega) dbeta.                (10)
```

Bernoulli independence at fixed deterministic positions concerns the same
integrand over all of `Omega`.  It gives no estimate after restriction to
the cell in (10), because that cell is itself determined by `omega` and can
inspect the coordinate windows being sampled.  Twofold mixing of `R` gives
the aggregate two-factor limit after summing all such cells; it does not
give cellwise conditional independence.

## 3. What pairwise separation becomes under the cocycle

The bijection property gives a genuine escape lemma.

### Lemma 3.1 (summable bounded-displacement probabilities)

For every integer `M>=0`,

```
sum_(n in Z) beta(|c_n|<=M)=2M+1.                        (11)
```

Consequently `beta(|c_n|<=M)->0` as `|n|->infinity`.

**Proof.**  For each `omega`, exactly `2M+1` integers `n` are mapped by the
bijection `p_omega` into `[-M,M]`.  Integrate this identity and apply Tonelli.
QED.

For two times, (5) gives

```
c_b(omega)-c_a(omega)=c_(b-a)(R^a omega).                (12)
```

Since `R` preserves `beta`, if a finite tuple sequence satisfies
`min_(i<j)|n_i^(m)-n_j^(m)|->infinity`, then for every fixed `M`,

```
beta(min_(i<j)|c_(n_i^(m))-c_(n_j^(m))|<=M) -> 0.        (13)
```

This follows from (11), (12), and a union bound over the finitely many
pairs.  Thus deterministic `T`-separation becomes separation of the random
Bernoulli positions **in probability**.

Pointwise pair separation is not justified.  A bijection of `Z` may send
infinitely many pairs of very distant input integers to adjacent output
integers.  The change of base point `R^{n_i^(m)}omega` in (12) is precisely
why (13), rather than an almost-everywhere statement along an arbitrary
tuple sequence, is the automatic conclusion.

The matrix of events has additional exact consistency:

```
{c_(n+m)=k}
 = disjoint_union_(a in Z)
   ({c_n=a} intersection R^{-n}{c_m=k-a}).               (14)
```

No convolution formula for their probabilities follows without an
independence assertion that is absent here.

## 4. Cylinder reduction leaves an adaptive-selection problem

Let `F_L=sigma(omega_j:|j|<=L)`.  Every bounded `g` can be approximated in
`L^1` by the cylinder function `g^(L)=E(g|F_L)`.  Because every `R^n` is
measure preserving, for functions bounded by one the error in an
`r`-correlation is at most

```
sum_i ||g_i-g_i^(L)||_1,                                 (15)
```

uniformly in all time tuples.  Hence (8) may legitimately be reduced to
fixed finite Bernoulli windows.

On the event in (13) with separation greater than `2L`, the random windows

```
c_(n_i)(omega)+[-L,L]                                   (16)
```

are disjoint.  Disjoint **deterministic** Bernoulli windows are independent.
Disjoint random windows chosen from the same sample need not be: their
locations can select prescribed contents.  Conditioning on the locations
does not repair this, because the locations are not external randomness.

The remaining assertion needed after (13)--(16) is an asymptotic
non-selection property such as

```
Law((omega on the windows (16)) | all c_(n_i))
 approximately product Bernoulli.                       (17)
```

Neither Dye's theorem, the cocycle identity, nor twofold mixing states (17).
For `r=2`, (9) supplies only the relevant averaged conclusion for every two
fixed observables.  Promoting these averaged pair conclusions to (17) for
arbitrarily many windows is the multiple-mixing problem in new notation.

## 5. Explicit optional-stopping countermodels

These models do not purport to be cocycles of a mixing full-group element.
They identify exactly which tempting probabilistic implications are false
before the full covariance and measure-preservation structure is used.

### 5.1 A stopping time selects its own symbol

Let `(xi_k)_(k in Z)` be iid fair bits and let
`F_k=sigma(xi_j:j<=k)`.  Define

```
tau_m=inf{k>=m:xi_k=1}.                                  (18)
```

Then `tau_m` is an almost surely finite stopping time, `tau_m>=m`, but

```
xi_(tau_m)=1 almost surely.                              (19)
```

Thus escape of a random time to infinity does not even preserve the
one-symbol marginal.  The strong Markov property for iid sequences concerns
fresh coordinates strictly after a stopping time; it does not say that the
symbol used to define the stopping time is unbiased.

### 5.2 A one-time-pad triple with exact pair independence

Let

```
A=xi_0,       B=xi_1
```

and, for `M->infinity`, define three almost surely finite stopping times

```
tau_(1,M)=inf{k>=M:  xi_k=A},
tau_(2,M)=inf{k>=3M: xi_k=B},
tau_(3,M)=inf{k>=5M: xi_k=A xor B}.                      (20)
```

The targets are known by time one, so all three variables in (20) are
stopping times for the same filtration.  If `G_(i,M)` denotes the delay
after its deterministic starting point, then

```
P(G_(i,M)>=L)=2^{-L}.
```

Consequently, with probability at least `1-3*2^{-M/2}`, all three delays are
less than `M/2`; on that event their pairwise distances are at least
`3M/2`.  Hence

```
min_(i<j)|tau_(i,M)-tau_(j,M)| -> infinity in probability.       (21)
```

Nevertheless the sampled bits are exactly

```
(xi_(tau_(1,M)),xi_(tau_(2,M)),xi_(tau_(3,M)))
      =(A,B,A xor B).                                    (22)
```

Every pair in (22) consists of independent fair bits.  For the centered
signs `Z_i=(-1)^{xi_(tau_(i,M))}` one has, for every `M`,

```
E Z_i=0,       E Z_i Z_j=0 (i!=j),       E Z_1 Z_2 Z_3=1.        (23)
```

Thus random separation, correct one-coordinate marginals, and even exact
pairwise independence do not imply triple decorrelation.  This is the
optional-stopping version of a one-time-pad/XOR joining.

A finite-window version uses three disjoint search blocks of length `L_M`
and falls back to the last site if the target is absent.  Its pair moments
are `O(2^{-L_M})` and its triple moment is `1-O(2^{-L_M})`, while the blocks
can be deterministically separated.  Hence bounded stopping times do not
repair the implication.

The same construction works for whole cylinder windows, not only one bit.
Fix a word length `ell`, read two independent uniform key words `U,V` from
the past, and scan disjoint future `ell`-blocks until finding respectively
`U`, `V`, and the coordinatewise word `U xor V`.  The corresponding block
end-times are stopping times.  The three sampled words have product law in
every pair and satisfy an exact wordwise XOR relation.  Their geometric
waiting times have parameter `2^{-ell}`; choosing the three deterministic
scan starts much farther apart than `2^ell` makes their distances diverge in
probability.  Thus replacing single symbols by any fixed cylinder algebra
does not create a valid optional-stopping theorem.

### 5.3 Even a random-bijection constraint is insufficient by itself

Choose disjoint key sites and, for each `M`, three disjoint finite search
blocks as in the preceding construction.  Choose also three deterministic
domain integers `q_(1,M),q_(2,M),q_(3,M)` whose pairwise gaps tend to
infinity.  On successful searches map `q_(i,M)` to the selected site in the
`i`-th block; on failure use a fixed site in that block.  The blocks can be
chosen disjoint over all `M`, so this is an injective partial map.  Fix zero
and extend it measurably to a bijection of `Z` by matching the unused domain
and range points in a fixed enumeration.

The resulting sample-dependent bijection `p_omega:Z->Z` has separated input
triples and produces asymptotically the moments (23).  This proves that the
pointwise permutation property (6), even together with random output
separation, cannot be the missing ingredient.  This construction does not
verify the covariance (7) or define a probability-preserving full-group
automorphism; those are exactly the additional properties a valid argument
would still have to exploit.

## 6. Why standard stopping-time arguments do not apply to orbit cocycles

The family `c_n` is generally not ordered in the `S`-time coordinate and is
not adapted to the usual one-sided Bernoulli filtration.  In particular,
events such as `{c_n<=k}` may inspect both the past and future of `omega`.
The cocycle identity (5) is an algebraic identity, not a stopping-time or
predictability condition.

There is also a rigidity obstruction to imposing an ordered enumeration.

### Lemma 6.1 (ordered orbit enumerations are trivial)

If `p_omega` is increasing for almost every `omega`, then `p_omega(n)=n`
and `R=S`.  If it is decreasing, then `p_omega(n)=-n` and `R=S^{-1}`.  If
the orientation is allowed initially to depend on `omega`, (7) shows that
the orientation is `R`-invariant, so ergodicity makes it constant.

**Proof.**  An increasing bijection of `Z` fixing zero is the identity, and a
decreasing one is `n |-> -n`.  Formula (7) preserves its orientation at all
points on the `R`-orbit.  QED.

In particular, requiring all forward cocycle increments to be positive
collapses the time change to `R=S`; negative increments give `S^{-1}`.  The
wild reordering of positive and negative `S`-positions is not a removable
technical feature of a general orbit equivalence.

Wald identities require integrability and martingale increments and concern
sums, while the desired statement concerns values selected from the same
environment.  Strong Markov arguments require a genuine filtration and
fresh post-stopping coordinates.  Neither hypothesis follows from (1)--(7),
and (18)--(23) show the failure when sampled coordinates help choose the
times.

## 7. Can the orbit equivalence be chosen with useful independence?

### 7.1 Independence from the Bernoulli environment forces constancy

Suppose `c` were independent of every finite-coordinate sigma-algebra
`F_L`.  For `A in sigma(c)`, independence gives

```
E(1_A | F_L)=beta(A).
```

Since `F_L` increases to the full Bernoulli sigma-algebra and `A` belongs to
that sigma-algebra, martingale convergence gives `1_A=beta(A)` almost
surely.  Thus `sigma(c)` is trivial and `c` is constant.  If `c=q`, then
`R=S^q`; equality of the free `R`- and `S`-orbits forces `q=1` or `q=-1`.

Therefore no nontrivial orbit equivalence can make its displacement
independent of all Bernoulli coordinates.  Independence from one selected
subalgebra is not enough for the theorem, whose observables range over the
whole sigma-algebra; moreover independence of `c` from `g(omega)` alone does
not imply independence from the shifted value
`g(S^{c_n(omega)}omega)`.

### 7.2 Quantitative orbit equivalence is unavailable in general

Dye orbit equivalence has no displacement integrability conclusion.  In the
standard symmetric `L^1` form, Belinskaya's theorem says that an integrable
orbit equivalence between ergodic `Z`-automorphisms forces flip conjugacy;
see Carderi--Joseph--Le Maitre--Tessera,
<https://arxiv.org/abs/2201.06662>, Theorem 1.1.  Thus a universal argument
cannot impose boundedness or integrability simultaneously on the two
orbit-equivalence cocycles.

There is an entropy obstruction even to finite-information cocycles in both
directions.  Kerr--Li prove that Shannon orbit equivalent free p.m.p.
`Z`-actions have equal Kolmogorov--Sinai entropy:
<https://arxiv.org/abs/2202.10795>.  Mixing rank-one transformations of zero
entropy exist, whereas the fair binary Bernoulli shift has entropy `log 2`.
Hence an orbit equivalence between these two systems cannot have both
cocycle partitions of finite Shannon entropy.  This does not rule out every
one-sided weak regularity condition, but it rules out silently choosing a
two-sided bounded, two-sided integrable, or two-sided finite-entropy Dye
cocycle.

### 7.3 Adding an independent Bernoulli coordinate does not prove the limit

One may replace `T` by the mixing extension `T x B`; the original system is
a factor, so an all-orders theorem for the extension would indeed descend.
An orbit equivalence of this extension to a Bernoulli relation may use the
extra randomness in its orbit enumeration.  Nevertheless the exact inverse
identity

```
S^{c_n(omega)}omega=R^n omega                              (24)
```

selects precisely the original `n`-th state.  Even if part of the cocycle is
generated by the added coordinate, arbitrary lifted observables and their
`S`-translates need not be independent of the selected locations.  Proving
the required non-selection statement for them is again the higher-order
correlation problem.  External randomization is not a substitute for a
fixed deterministic measure-space isomorphism, and conditioning or taking
a factor does not change (24).

## 8. Universality and exact strength of the formulation

Dye's theorem applies to every free ergodic automorphism.  Consequently the
class of full-group elements `R` of a fixed Bernoulli orbit relation that
have the same orbits as `S` is, up to conjugacy, universal for ergodic
`Z`-systems.  Restricting to those `R` that are twofold mixing is exactly the
class in Rokhlin's problem, expressed on the Bernoulli probability space.

Therefore the statement

```
Every twofold-mixing full-group element R with the same orbits as S
has joint decorrelation in (8) for all separated tuples                 (25)
```

is equivalent to the original conjecture.  It is not a consequence of
Bernoullicity of `S`, because the sampled locations and sampled environment
are coupled.  The cocycle supplies the genuine extra facts (5), (7), (11),
(13), and (14), but no verified optional-stopping theorem converts them and
the averaged pair limit (9) into (25).

## 9. Exact status of this route

The strongest surviving lemma is the exact Bernoulli time-change formula
(8) together with the summable escape identity (11) and random pairwise
separation (13).  Uniform cylinder approximation reduces the target to
adaptively selected, asymptotically disjoint finite Bernoulli windows.

The first unresolved assertion is an off-diagonal non-selection theorem for
the cocycle cells in (10), strong enough to give joint independence of all
the windows while derived only from twofold mixing of `R`.  Stopping-time
separation, correct marginals, pairwise independence, and the pointwise
random-bijection constraint are insufficient by (18)--(23) and Section 5.3.
Full independence, monotone enumeration, symmetric integrability, and
two-sided finite cocycle entropy would impose extra structure unavailable
for arbitrary mixing transformations.

This route can be reopened by proving a new consequence of the covariance
(7) plus measure preservation and twofold mixing that rules out the
one-time-pad selection mechanism without assuming conditional independence.
Merely invoking Bernoulli mixing at the random positions, optional stopping,
or Dye orbit equivalence restates rather than proves that missing assertion.
