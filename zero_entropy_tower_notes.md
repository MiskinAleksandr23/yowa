# Zero-entropy, tower, and name-complexity round

This round starts from the already established Pinsker localization and asks
whether zero entropy plus ordinary twofold mixing creates a quantitative
conflict with a persistent separated higher-order correlation.  The answer
below is a collection of exact positive lemmas and sharp finite obstructions;
no finite-rank, rate-of-mixing, or uniform block-mixing hypothesis is added.

## 1. Exact input and the remaining quantifiers

The Pinsker localization used here is the following precise reduction.

> If a mixing automorphism has a least failed order `r>=3`, then its Pinsker
> factor contains bounded observables `f_0,...,f_(r-1)`, a constant
> `epsilon_0>0`, and separated time tuples `n_i^(m)` such that, after
> centering and passing to a subsequence,
> ```
> |int product_i T^{n_i^(m)} f_i dmu| >= epsilon_0.       (1)
> ```
> The factor transformation is itself mixing and has Kolmogorov--Sinai
> entropy zero.

Thus it suffices in this route to consider a mixing zero-entropy system.  A
finite partition `P` may be chosen to contain all level sets used to
approximate the fixed `f_i`; the approximation error in (1) is uniform in
all time tuples.

For every finite partition `Q={Q_1,...,Q_k}`, mixing gives the fully uniform
two-block statement

```
for every epsilon>0 there is R(Q,epsilon) such that
sup_|n|>=R  (1/2) sum_(i,j)
 |mu(Q_i intersect T^{-n}Q_j)-mu(Q_i)mu(Q_j)| < epsilon. (2)
```

For the length-`L` name partition

```
P^[0,L) = join_(j=0)^(L-1) T^{-j}P,                     (3)
```

the threshold `R(P^[0,L),epsilon)` is finite for each fixed `L`.  Neither
mixing nor zero entropy supplies any estimate uniform in `L`.

Zero entropy says exactly

```
H(P^[0,L))=o(L).                                         (4)
```

It does not say that the number of names is bounded, that a tower base sees
typical names uniformly, or that the threshold in (2) is controlled by the
entropy in (4).

## 2. The valid covering consequence of zero entropy

### Lemma 2.1 (typical-name cover)

If a finite partition `Q` has `H(Q)<=delta^2 L`, then there is a union of at
most `exp(delta L)` atoms of `Q` having measure at least `1-delta`.

**Proof.** Let `p_C` be the atom masses.  The total mass of atoms with
`p_C<exp(-delta L)` is at most

```
(sum_C p_C log(1/p_C))/(delta L) <= delta.
```

Every remaining atom has mass at least `exp(-delta L)`, so there are at most
`exp(delta L)` of them.  QED.

Applied to (4), this gives a cover of almost all length-`L` names by
`exp(o(L))` words.  The exponent need not be bounded: `L+1`,
`exp(sqrt(L))`, and much larger subexponential families are all allowed.

There is also a tower-conditioning trap.  A Rokhlin tower of height `H`
has base measure about `1/H`.  A global exceptional set of measure `delta`
may contain the entire base whenever `delta >> 1/H`.  Conditioning Lemma 2.1
on the tower base would require an exceptional mass `o(1/H)`, which (4) does
not provide.  Averaging over interior tower levels avoids this particular
conditioning error, but gives only the global finite-name distributions
tested below.

## 3. The strongest Shannon lower bound from pairwise independence is only
##    logarithmic

### Lemma 3.1

Let `X_1,...,X_N` be unbiased pairwise-independent signs.  Then

```
H(X_1,...,X_N) >= log_2(N+1).                            (5)
```

In fact every atom of their joint law has mass at most `1/(N+1)`.

**Proof.** The `N+1` functions `1,X_1,...,X_N` are orthonormal in the
`L^2` space of the joint law.  For an atom `omega` of mass `p`, Bessel's
inequality applied to `1_{omega}/sqrt(p)` gives `(N+1)p<=1`.  The min-entropy,
and hence Shannon entropy, is at least `log_2(N+1)`.  QED.

An approximate version makes the quantifiers explicit.  If the Gram matrix
of `1,X_1,...,X_N` has diagonal one and every off-diagonal entry has modulus
at most `eta<1/N`, then it is invertible and its largest eigenvalue is at most
`1+N eta`.  The same leverage-score argument gives

```
max_atom p <= (1+N eta)/(N+1),
H >= log_2((N+1)/(1+N eta)).                             (6)
```

Using (2) with `eta=o(1/N)` therefore yields only a `log N` entropy lower
bound for `N` sparse samples.  This is compatible with (4), and the next
model attains (5) exactly.

## 4. Optimal cyclic linear model: exact pair mixing statistics, zero name
##    rate, and a separated parity obstruction

Let `F=GF(2^d)`, let `gamma` generate `F^*`, and put `N=2^d-1`.  On the
uniform probability space `Omega=F` define

```
S(V)=gamma V,
X_j(V)=(-1)^{Tr_F/F2(gamma^j V)},      j in Z/NZ.         (7)
```

### Proposition 4.1

1. Every `X_j` is unbiased and every two distinct `X_i,X_j` are exactly
   independent.
2. If `gamma^b=1+gamma^a`, then
   ```
   X_k X_(k+a) X_(k+b)=1 for every k.                    (8)
   ```
3. Given any prescribed separation `D`, for all sufficiently large `d` one
   can choose `a,b` so that the cyclic distances among `0,a,b` are all at
   least `D`.
4. The entire `N`-name is determined by `V`, and conversely determines `V`.
   Hence its entropy is exactly `d=log_2(N+1)`, attaining Lemma 3.1.

**Proof.** A nonzero trace functional is balanced.  Distinct nonzero vectors
`gamma^i,gamma^j` are linearly independent over `F_2`, so the corresponding
two trace functionals are independent.  Equation (8) follows by linearity of
the trace and `1+gamma^a+gamma^b=0`.  The maps

```
a |-> b=log_gamma(1+gamma^a),
a |-> b-a=log_gamma(1+gamma^{-a})
```

are bijections of the nonzero exponents (with the one excluded endpoint).
The choices for which `a`, `b`, or `b-a` lies within cyclic distance `D` of
zero form `O(D)` exceptions, so a choice exists when `N>>D`.  Finally the
nondegenerate trace pairing and the fact that the powers of `gamma` span `F`
show injectivity of the name map.  QED.

The system in Proposition 4.1 is finite and not mixing; it is an exact test
of proposed finite-name or tower inequalities, not a counterexample to the
target.  Removing `V=0` gives one cyclic orbit of length `N`; all pair laws
are then within `O(1/N)` of product while (8) remains exact.

This refutes the following tempting finite lemma in its strongest form:

```
subexponentially many names + uniform pair decorrelation at every
nonzero lag  =>  decorrelation of a separated triple.                    (9)
```

It also shows that translating the bad shape many times does not make its
entropy deficit additive: every translate in (8) is the same linear
constraint on the same `d` seed bits.

## 5. High-temperature/noisy parity with the same low complexity

For `-1<=theta<=1`, let `E` be an independent sign with `E E=theta` and set

```
Y_j=E X_j.                                               (10)
```

Every pair `Y_i,Y_j` remains exactly independent.  At the shape in (8),

```
E[Y_k Y_(k+a) Y_(k+b)]=theta.                            (11)
```

The three-site law is precisely

```
P(Y_0=x,Y_a=y,Y_b=z)=2^{-3}(1+theta xyz).                (12)
```

Its entropy in bits is

```
2+h_2((1+theta)/2),                                     (13)
```

so the deficit from three independent bits is
`1-h_2((1+theta)/2)`, asymptotic to `theta^2/(2 ln 2)` for small `theta`.
Nevertheless the entropy of the entire `N`-name is at most `d+1=O(log N)`:
all translated noisy constraints share the one latent sign `E` and are
maximally redundant.

If an ergodic finite cyclic test is desired, replace the invariant `E` by a
long deterministic sign word with a uniform random phase, choose its period
coprime to `N`, and use the product cycle.  A typical biased word makes (11)
arbitrarily close to the prescribed value while the selected pair laws stay
`O(1/N)`-close to product.  Thus neither exact parity nor a weak
high-temperature three-spin bias yields an additive entropy contradiction.

## 6. Every fixed order has low-seed proper independence

For a general order, let `q` be prime and let `Omega` be the space of
polynomials `P in F_q[t]` of degree at most `r-2`, with uniform measure.  Put

```
S P(t)=P(t+1),        Z_j(P)=P(j),       j in F_q.        (14)
```

Then `S^q=1`.  Every `r-1` distinct evaluations are independent uniform
`F_q` variables by the Vandermonde determinant, while any `r` evaluations
satisfy one nontrivial linear relation and are not jointly independent.  The
whole `q`-name has entropy only

```
(r-1)log_2 q = O_r(log q).                              (15)
```

The failure can be witnessed by bounded characters.  If
`sum_i lambda_i P(t_i)=0` is the interpolation relation, take the fixed
observable in coordinate `i` to be

```
chi(lambda_i P(0)),
```

where `chi` is a nontrivial additive character of `F_q`, and evaluate it at
time `t_i`.  Every proper collection is independent and the product of all
`r` characters is one.  Level sets of the finite `F_q`-valued observables
give an equivalent set formulation.  Thus an induction based only on low
name complexity and product proper marginals also has no linear entropy
gain.

## 7. Finite cyclic Ledrappier approximations

The preceding phenomenon is not restricted to a one-dimensional linear
feedback model.  Let `rho` be Haar measure on the three-dot field

```
x_(p,q)+x_(p+1,q)+x_(p,q+1)=0                           (16)
```

on `F_2^{Z^2}`.  Its distinct sites are pairwise independent, while every
elementary triangle has even parity.

### Proposition 7.1

For every finite `F subset Z^2` and `epsilon>0`, there are a finite cyclic
system, a binary partition, and two powers `A,B` of its cycle whose `F`-name
law is within `epsilon` of the `rho`-law.  Integer representatives of
`A,B,A-B` may be made arbitrarily large.  The cyclic system has at most `M`
different length-`M` names and hence name entropy at most `log M=o(M)`.

**Proof.** Take a `rho`-generic configuration on a large `P x Q` rectangle,
with `P,Q` coprime, and periodize the rectangle.  Boundary-crossing windows
have proportion `O_F(1/P+1/Q)` and the interior empirical `F`-law is close to
`rho_F`.  By the Chinese remainder theorem identify the `PQ` sites with one
cycle `Z/(PQ)Z`.  Choose powers `A,B` corresponding respectively to the
torus shifts `(1,0)` and `(0,1)`.  Uniform phase on the cycle gives the
claimed law.  Adding different multiples of `PQ` to the representatives does
not change the powers and makes their integer differences arbitrarily large.
The orbit has at most `M=PQ` cyclic shifts of its word.  QED.

Consequently every fixed finite collection of tower/cube statistics used in
this route is compatible with pairwise product marginals, a persistent
parity obstruction, and vanishing name-complexity rate.

## 8. What Rokhlin towers do and do not add

For a tower of height `H` covering all but `eta`, any collection of times in
`[-M,M]` can be evaluated on the interior levels with total error

```
O(eta+M/H).                                              (17)
```

Thus choosing `H>>M/eta` converts (1)--(2) into finite distributions of
tower names.  Proposition 4.1 and Proposition 7.1 show that no contradiction
can be obtained from only:

- the number/Shannon entropy of these names;
- pair frequencies at all tested large lags;
- translation of the same higher constraint through many tower levels; or
- cyclic consistency away from the top and bottom of the tower.

A Rokhlin tower exists for every aperiodic automorphism.  Finite rank would
require a uniformly bounded number of towers whose levels approximate every
measurable set along a generating sequence.  The cover `exp(o(H))` from
zero entropy can grow without bound and gives no such rank or local-rank
property.  Treating (4) as a bounded-column tower approximation silently
adds a forbidden rank assumption.

There is also no entropy-only bound for the mixing threshold.  Even in a
Bernoulli shift, for each prescribed `N` the two-atom partition generated by

```
A_N={omega_0=1 and omega_N=1}
```

has bounded entropy but a fixed nonzero self-correlation at lag `N`, since
`mu(A_N intersect T^{-N}A_N)=1/8` while `mu(A_N)^2=1/16`.  Hence cardinality
and Shannon entropy of a moving partition do not control `R(Q,epsilon)`.
For the fixed partitions in the problem, mixing gives each threshold only
after the block length is fixed; exchanging these two limits is unjustified.

## 9. Surviving conclusion and reopening condition

The strongest universal quantitative combination found here is:

1. length-`L` names admit `exp(o(L))` typical covers;
2. any `N` sufficiently accurately pairwise-independent balanced samples
   require only `log N+O(1)` bits of joint entropy, and this is sharp;
3. fixed block partitions mix beyond thresholds `R(L,epsilon)` with no
   entropy-derived control on those thresholds.

These statements are mutually compatible, including with a fixed separated
`r`-wise dependence and product proper marginals, as the finite models show.
The route can be reopened only with a new estimate forcing either

- a **linear** entropy/covering lower bound from the actual off-diagonal
  dependence, after proving that translated constraints are quantitatively
  nonredundant; or
- a quantitative bound on `R(P^[0,L),epsilon)` derived from the hypotheses
  alone.

Neither estimate follows from zero entropy, ordinary mixing, or the Rokhlin
tower lemma.  Stating uniform block mixing or bounded tower rank would add an
assumption not present in the problem.
