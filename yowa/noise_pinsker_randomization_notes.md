# R-082: Memoryless noise, Pinsker intersections, and recoverable zero-entropy signals

This round tests an origin-preserving randomization of a finite-alphabet
stationary process.  The useful conclusion is exact: a conditionally iid
coordinate channel does not manufacture a new Pinsker factor.  Its output
Pinsker algebra is precisely the part of the source Pinsker algebra which is
measurable from the noisy observation.  If the one-letter channel has full
column rank, then it preserves and reflects mixing of every fixed finite
order.  Thus biased bit flips, hidden replacement noise, and erasures retain
every possible multiple-mixing defect, but none of them can improve the
order of mixing.

There is also a sharp finite-alphabet adversary to universal
``noise makes K'' claims.  A mixing, zero-entropy, singular-spectrum binary
process is exactly recoverable from every nondegenerate biased bit-flip,
replacement, or erasure observation by separating its singular spectral
component from the white innovation.  The noisy output is ordinarily
mixing and has positive entropy, but its Pinsker algebra contains the whole
source and its strong alpha-mixing coefficient is maximal at every gap.

Throughout, all sigma algebras are completed, equalities are modulo null
sets, and shifts are two-sided and hence invertible.

## 1. The canonical memoryless-channel extension

Let `A,B` be finite alphabets and let

```text
X=(X_n)_(n in Z),       law mu on A^Z,                 (1.1)
```

be stationary.  Let `K(b|a)` be a stochastic matrix from `A` to `B`.  On
`A^Z x B^Z` put the stationary measure

```text
d mu_bar(x,y)=d mu(x) product_(n in Z) K(dy_n|x_n).    (1.2)
```

The coordinate processes will again be denoted `X,Y`.  Write

```text
F_X=sigma(X_n:n in Z),       F_Y=sigma(Y_n:n in Z),
H_N=sigma(X_n:n>=N),         J_N=sigma(Y_n:n>=N),
G_N=H_N join J_N.                                      (1.3)
```

Every finite channel has a realization

```text
Y_n=Phi(X_n,U_n)                                       (1.4)
```

with `U_n` iid uniform and independent of `X`.  Consequently, if `X` is
mixing, then `(X,Y)` and `Y` are mixing: they are factors of the product of
`X` and a Bernoulli shift.  This is ordinary pointwise measure-theoretic
mixing, with no uniform alpha-mixing rate asserted.

### Lemma 1.1 (exact relative tail)

For the extension (1.2),

```text
intersection_N G_N = intersection_N H_N.              (1.5)
```

The analogous equality holds for the remote past tails.

**Proof.**  The reverse inclusion is immediate.  Let an event `D` belong
to every `G_N`.  There are only countably many `N`, so regular conditional
probabilities and representatives may be chosen on one common conull set.
For a fixed source path `x`, the section `D_x` belongs, for every `N`, to
`sigma(Y_n:n>=N)` under the product measure
`product_n K(.|x_n)`.  Kolmogorov's zero-one law for independent, not
necessarily identically distributed, coordinates says that this section
has conditional probability zero or one.  Hence `1_D` equals its
conditional expectation given `F_X`, and `D` is `F_X`-measurable.

For a fixed `N`, conditional on `H_N`, the variables `(Y_n)_(n>=N)` are
independent of the rest of the source path: their conditional law depends
only on `(X_n)_(n>=N)`.  Therefore, for every `F_X`-measurable bounded `Z`,

```text
E(Z | H_N join J_N)=E(Z|H_N).                          (1.6)
```

Apply this with `Z=1_D`.  Since `D` is both `F_X`-measurable and
`G_N`-measurable, (1.6) says `1_D=E(1_D|H_N)`.  Thus `D` belongs to every
`H_N`, proving (1.5).  Reversing time proves the past assertion.  QED.

Let `Pi_X,Pi_(X,Y),Pi_Y` denote the respective Pinsker algebras.  The
Rokhlin--Sinai tail theorem applies because the coordinate partitions are
finite generating partitions of their canonical process systems.

### Theorem 1.2 (exact Pinsker-intersection formula)

For every finite-alphabet stationary source and every memoryless channel,

```text
Pi_(X,Y)=Pi_X,             Pi_Y=F_Y intersect Pi_X.    (1.7)
```

Here all three algebras are viewed inside the joint system (1.2).

**Proof.**  By Lemma 1.1 and the Rokhlin--Sinai theorem, the future tail of
the joint coordinate generator equals the future tail of the source
coordinate generator.  These are `Pi_(X,Y)` and `Pi_X`, respectively.

The lift of `Pi_Y` is a zero-entropy invariant factor of the joint system,
so it is contained in `Pi_(X,Y)=Pi_X`.  It is visibly contained in `F_Y`.
Conversely, `F_Y intersect Pi_X` is invariant and, as a factor of `Pi_X`,
has zero entropy.  It is therefore contained in `Pi_Y`.  QED.

In particular, when `h(X)=0`,

```text
Pi_Y=F_Y intersect F_X.                               (1.8)
```

Thus the noisy output is K exactly when the source and output have no
nontrivial common measurable factor in their canonical coupling.  This is
an exact decoder criterion, not an estimate involving the one-letter noise
level.

## 2. The correlation identity and full-rank reflection

Let the channel operator, also denoted `K`, act from functions on `B` to
functions on `A` by

```text
(K g)(a)=sum_b K(b|a)g(b).                             (2.1)
```

If `n_1,...,n_s` are distinct, conditional independence gives the exact
identity

```text
E product_(i=1)^s g_i(Y_(n_i))
 =E product_(i=1)^s (K g_i)(X_(n_i)).                  (2.2)
```

No mixing hypothesis is used in (2.2).

Call the channel **full column rank** when the map (2.1) is onto
`C^A`, equivalently its stochastic matrix has rank `|A|`.  Tensor powers of
an onto finite-dimensional map are onto.

### Theorem 2.1 (a full-rank channel preserves every mixing order)

Fix any finite `s>=2`.  For a full-column-rank memoryless channel,

```text
X is mixing of order s   iff   Y is mixing of order s. (2.3)
```

The time tuples in (2.3) are arbitrary integer tuples whose pairwise
differences tend to infinity.  Consequently `X` is mixing of all orders if
and only if `Y` is mixing of all orders.

**Proof.**  If `X` is `s`-mixing, then its product with the iid realization
`U` in (1.4) is `s`-mixing.  Both `(X,Y)` and `Y` are factors, so `Y` is
`s`-mixing.

Conversely, first take bounded cylinder functions `f_i` of `X`, where
`f_i` depends on a fixed finite coordinate set `I_i`.  Since
`K^(tensor I_i)` is onto, choose a bounded function `g_i` of the
corresponding `Y` coordinates such that

```text
E(g_i(Y_(I_i))|X)=f_i(X_(I_i)).                        (2.4)
```

For a pairwise-separated tuple `(n_1^(m),...,n_s^(m))`, the translated
finite sets `n_i^(m)+I_i` are pairwise disjoint for all large `m`.
Conditional independence and (2.4) then give

```text
E product_i g_i(S^(n_i^(m))Y)
 =E product_i f_i(S^(n_i^(m))X).                       (2.5)
```

The means on the two sides also agree coordinatewise.  Mixing of order `s`
for `Y`, extended from indicators to bounded functions, proves the desired
limit for the `f_i`.  Cylinder events are dense in measure in the canonical
source sigma algebra.  The standard telescoping symmetric-difference bound

```text
|E product_i 1_(A_i)-E product_i 1_(C_i)|
 <=sum_i mu(A_i triangle C_i)                          (2.6)
```

is uniform in every translate, so the conclusion extends to all measurable
source sets.  Negative times cause no change, and pairwise separation was
used rather than convergence of the individual times.  QED.

Equivalently, at `s` distinct sites the map on joint laws is
`K_*^(tensor s)`.  Full column rank makes this map injective on signed
measures.  Hence a nonproduct cluster law cannot be turned into the product
law by such a channel.

This theorem is stronger than a formula for one chosen correlation: biased
memoryless noise cannot improve even one finite order of mixing.  A claim
that it nevertheless makes every mixing source K would already imply the
full multiple-mixing assertion for finite-alphabet sources.

## 3. Three exact origin-preserving randomizations

Let `pi` be the one-site law of `X` and let all displayed functions be
`pi`-centered.

### 3.1 Hidden replacement noise

Independently at every site, keep the source symbol with probability
`q in (0,1]`; otherwise replace it by a fresh `pi`-distributed symbol.  The
keep/replacement marker is not shown.  The channel is

```text
K_q(b|a)=q 1_(b=a)+(1-q)pi(b),                         (3.1)
K_q g=qg  for pi(g)=0.                                 (3.2)
```

Its eigenvalues are `1` on constants and `q` on the centered subspace, so
it has full rank for every `q>0`.  For every finite `s` and all distinct
sites,

```text
E product_i g_i(Y_(n_i))
 =q^s E product_i g_i(X_(n_i)).                        (3.3)
```

This is the cleanest exact scaled copy of an arbitrary one-site
higher-order defect.  If a witness uses several measurable sets, encode
their indicator vector as one finite source symbol and take the relevant
centered coordinate functions.

### 3.2 Biased bit flips

For a sign process `X_n in {-1,1}`, let

```text
Y_n=X_n E_n,      E E_n=rho,       0<|rho|<=1,         (3.4)
```

where `E_n` are iid.  Put `a=E X_0`, `f_n=X_n-a`, and
`g_n=Y_n-rho a`.  Then

```text
E(g_n|X)=rho f_n,
E product_i g_(n_i)=rho^s E product_i f_(n_i)          (3.5)
```

at distinct sites.  The binary channel has full rank exactly when
`rho!=0`.  At `rho=0` the output is fair iid and every nonconstant source
direction is erased; that endpoint cannot retain a bad correlation.

### 3.3 Visible erasure and ordinary thinning

Let `Y_n=X_n` with probability `q>0` and let `Y_n=*` otherwise, independently
over sites.  Extend a centered source function by `g(*)=0`.  Then

```text
E(g(Y_n)|X)=q g(X_n),
E product_i g_i(Y_(n_i))=q^s E product_i g_i(X_(n_i)). (3.6)
```

The rectangular channel from `A` to `A union {*} ` has column rank `|A|`.
Thus revealed erasure, hidden replacement, and biased bit flip all fall
under Theorem 2.1.  Random thinning with a visible mask is the same
construction in different notation.

For a zero-entropy source, the output entropy rates are also exact.  The
joint entropy formula gives

```text
h(Y)=H(Y_0|X_0),                                       (3.7)
```

because conditioning gives the lower bound and
`h(X,Y)=h(X)+H(Y_0|X_0)=H(Y_0|X_0)` gives the upper bound.  Thus adding
positive entropy at every site is compatible with retaining a nontrivial
zero-entropy Pinsker factor.

## 4. A mixing finite-alphabet source which survives arbitrary noise

The next example disproves every universal assertion that a nonzero amount
of memoryless noise makes the output K.

There exist mixing rank-one automorphisms with zero entropy and singular
maximal spectral type.  One standard choice is an Ornstein random-spacer
rank-one transformation chosen in the full-measure class which is mixing
and whose spectrum is singular (the latter is Bourgain's singularity
theorem for that class).  By Krieger's finite-generator theorem, because
the entropy is zero, choose a binary generating partition.  Its canonical
sign process `X_n` is mixing and has zero entropy.  For

```text
f_n=X_n-a,       a=E X_0,                              (4.1)
```

the spectral measure `sigma_f` is singular with respect to Haar measure
`m` on the circle.  Mixing makes `sigma_f` continuous (indeed Rajchman).

Pass this source through (3.4).  There is an orthogonal decomposition in
the joint system

```text
g_n=rho f_n+w_n,       w_n=X_n(E_n-rho).               (4.2)
```

For every source-measurable `Z`,

```text
E(w_n Z)=0,
E(w_n conjugate(w_m))=0  (n!=m),
||w_0||_2^2=1-rho^2.                                   (4.3)
```

Therefore

```text
sigma_(g_0)=rho^2 sigma_f+(1-rho^2)m.                  (4.4)
```

Choose a Borel set `C` supporting `sigma_f` with `m(C)=0`.  Spectral
calculus in the cyclic output subspace gives

```text
1_C(U)g_0=rho f_0.                                     (4.5)
```

The left side is an `L^2` limit of linear combinations of the output
coordinates and is therefore `F_Y`-measurable.  Since `rho!=0`, `X_0` is
measurable from the entire noisy path.  Shifting and using the binary
generator gives

```text
F_X subset F_Y,             Pi_Y=F_X.                  (4.6)
```

The same calculation applies to hidden replacement noise:

```text
g(Y_n)=q f_n+w_n,
sigma_(g(Y_0))=q^2 sigma_f+(1-q^2)||f_0||_2^2 m,       (4.7)
```

and to visible erasure:

```text
g(Y_n)=q f_n+w_n,
sigma_(g(Y_0))=q^2 sigma_f+q(1-q)||f_0||_2^2 m.        (4.8)
```

Thus the entire mixing zero-entropy source is decoded for every positive
retention parameter, however small.

For bit flips, `(X,Y)` is isomorphic to `(X,E)` by `E_n=X_nY_n`, and

```text
h(Y)=H(E_0)>0                                           (4.9)
```

when `0<|rho|<1`.  The output is nevertheless not K and hence not
Bernoulli, because (4.6) is a nontrivial zero-entropy factor.

This example sharply separates ordinary mixing from uniform alpha mixing.
The nontrivial mixing Pinsker factor in (4.6) is nonatomic.  Its past and
future tails are both contained in the corresponding output half-line
algebras.  Choose a Pinsker event `D` of probability `1/2`.  For the usual
strong-mixing coefficient,

```text
alpha_Y(n)
 =sup_(A in sigma(Y_k:k<=0), B in sigma(Y_k:k>=n))
   |P(A intersect B)-P(A)P(B)|
 =1/4                                                    (4.10)
```

for every `n`, by taking `A=B=D`; `1/4` is the universal upper bound.
Yet `Y` is ordinarily mixing as a factor of the product of two mixing
systems.  Hence no alpha-mixing or uniform block estimate may be inserted
after this randomization.

## 5. Hidden bounded time jitter

An iid bounded jitter does not have the exact scalar identity (3.3), but it
also fails to make every mixing source K.  Let `J_n` be iid with finite
support `D subset Z`, law `p`, independent of `X`, and put

```text
Y_n=X_(n+J_n).                                         (5.1)
```

This is an origin-preserving stationary factor of the ordinary product
shift.  For any centered one-site `f`, set

```text
h_n=sum_(j in D) p_j f(X_(n+j))=P(U)f_n,
P(z)=sum_(j in D)p_j z^j,
w_n=f(Y_n)-h_n.                                        (5.2)
```

Conditional independence of the `J_n` gives

```text
E(w_n|X)=0,       E(w_n conjugate(w_m))=0 (n!=m),      (5.3)
```

and `w_n` is orthogonal to the source space.  Thus

```text
sigma_(f(Y_0))=|P|^2 sigma_f+||w_0||_2^2 m.            (5.4)
```

For the singular mixing source of Section 4, `sigma_f` is continuous and
the nonzero Laurent polynomial `P` has only finitely many zeros on the
circle.  Singular spectral projection recovers `P(U)f_0`; truncations of
the Borel multiplier `1/P` then recover `f_0` in `L^2`.  Hence the source is
again a factor of the jittered output, and the latter is not K.

The higher-correlation formula is instead

```text
E product_i f_i(Y_(n_i))
 =sum_((j_1,...,j_s) in D^s)
    product_i p_(j_i)
    E product_i f_i(X_(n_i+j_i)),                     (5.5)
```

once the sites are far enough apart.  A defect at the unperturbed tuple is
only one summand.  The other bounded translates are uncontrolled by
ordinary mixing at the same order and can cancel it.  Thus hidden jitter
does not supply a universal nonzero scaled copy of an arbitrary prescribed
defect.  Revealing the jitter and selecting `J_i=0` reduces to visible
thinning and restores (3.6), along with its Pinsker obstruction.

## 6. Random deletion and random time changes

True deletion/reindexing no longer preserves the deterministic origin.  If
`L_k` are iid positive increments and

```text
S_0=0,       S_k=L_0+...+L_(k-1),       Y_k=X_(S_k),   (6.1)
```

the stationary implementation is the invertible skew product

```text
R(x,L)=(T^(L_0)x, shift(L)).                           (6.2)
```

For output times `k_1,...,k_s`, its exact correlation is

```text
E product_i f_i(Y_(k_i))
 =E_L [ int product_i f_i(T^(S_(k_i)(L))x)dmu(x) ].    (6.3)
```

Thus it averages the original correlations over random configurations.
The probability of hitting a prescribed growing deterministic tuple
typically tends to zero; conditioning on the exact timestamps has the same
vanishing weight.  Without a quantitative rate or a thick family of bad
configurations, (6.3) retains no fixed nonzero fraction of a defect along an
arbitrary prescribed sequence.  If all timestamps are revealed and the
original path can be reconstructed, the source remains a factor and no K
regularization has occurred.  Random deletion is therefore outside the
required origin-preserving/scaled-copy mechanism in one branch and reduces
to the factor obstruction in the other.

## 7. Relatively Bernoulli extensions and removing Pinsker

Taking the direct product with an iid Bernoulli shift preserves a defect
exactly, because projection recovers `X`.  It also preserves the source
Pinsker algebra:

```text
Pi_(X x Bernoulli)=Pi_X,                               (7.1)
```

which is Lemma 1.1 for an independent channel.  Hence a relatively
Bernoulli extension is K only when the relevant base Pinsker factor is
trivial.

There is no general factor operation which ``quotients out'' a sigma
algebra while retaining its observables.  The factor map *to* the Pinsker
algebra retains only the zero-entropy part.  A relatively independent
complement need not exist.  For a memoryless quotient, Theorem 1.2 gives the
precise alternative: making `F_Y intersect Pi_X` trivial makes the output K,
while every part of a defect retained in that common factor prevents K.

Combining Theorems 1.2 and 2.1 gives a useful conditional shadow statement.

### Corollary 7.1 (noise-Pinsker shadow of a failed order)

Let `X` be a mixing zero-entropy finite-alphabet process, let `K` have full
column rank, and let `Y` be its memoryless observation.  If `X` fails to mix
at some finite order, then

```text
Y fails at the same order,
Pi_Y=F_Y intersect F_X is nontrivial.                  (7.2)
```

**Proof.**  The first assertion is Theorem 2.1.  If the intersection were
trivial, Theorem 1.2 and the finite generator would make `Y` a K
automorphism.  The standard K multiple-mixing theorem would make `Y`
mixing of every finite order, a contradiction.  QED.

Varying the noise level therefore creates nontrivial common factors, not a
K contradiction.  The singular-spectrum example shows that these factors
can equal the entire source for every positive noise level; one-letter
contraction coefficients tending to zero do not force their intersection,
or their normalized decoders, to shrink.

## 8. Audit and exact frontier

1. **All finite orders and arbitrary configurations.**  Theorem 2.1 is
   stated separately for every finite `s`; translated cylinder supports are
   disjoint under the full pairwise-separation hypothesis.  No arithmetic
   progression, positive-time, Cesaro, density-one, or subsequence-only
   conclusion is used.
2. **Fixed observables.**  Tensor-channel inverses are chosen once for each
   fixed cylinder.  Their norms may grow with cylinder size, but the
   cylinder is fixed before the time tuple tends to infinity.  The final
   approximation error (2.6) is uniform in all moving times.
3. **Invertibility and standardness.**  All systems are two-sided shifts on
   finite alphabets or factors of a two-sided iid extension.  They are
   standard probability systems and the shifts are invertible modulo null
   sets.
4. **No rate smuggling.**  Ordinary mixing passes to the product and factor.
   Equation (4.10) explicitly shows that no uniform alpha-mixing follows.
5. **Exact surviving lemma.**  The strongest general result of this route is
   the pair `(1.7),(2.3)`: the output Pinsker algebra is an exact common
   factor, and every full-rank coordinate channel preserves and reflects
   every finite mixing order.
6. **First unresolved assertion.**  To turn this into a proof by noise, one
   would need to show that for a hypothetical bad zero-entropy mixing source
   some defect-preserving observation has trivial common factor
   `F_Y intersect F_X`.  For full-rank memoryless channels this would imply
   the desired multiple mixing by Corollary 7.1, while the
   singular-spectrum mixing example disproves the corresponding universal
   assertion for arbitrary mixing sources.  No decoder compactness uniform
   in the noise level follows from the hypotheses.

Accordingly, memoryless noise is not a regularization mechanism: when it
retains all information directions it exactly reflects the original mixing
orders, and when it destroys enough directions to become iid it can erase
the proposed witness itself.  Random time changes either average away the
prescribed deterministic configuration or reveal enough data to leave the
source as a factor.
