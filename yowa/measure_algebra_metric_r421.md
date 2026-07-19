# R-421 — Measure-algebra metric geometry and finite orbit parity stresses

**Status:** completed/registered obstruction audit (2026-07-15 UTC).

## 0. Outcome

The genuinely metric route does not prove unrestricted multiple mixing.
The exact conclusion is sharper than the generic observation that pairwise
independence does not imply joint independence.

1. The measure-algebra metric

   ```text
   d(A,B)=mu(A Delta B)
   ```

   is simultaneously a cut-cone `L1` metric and a squared Hilbert metric.
   Consequently it satisfies all cut, negative-type, hypermetric, Enflo,
   Markov-type, and graph Poincare inequalities recorded below, with their
   optimal dimension-free Hilbert constants where applicable.
2. A top intersection, a centered top moment, and a joint cumulant can all be
   written exactly in terms of distances from Boolean products or parity
   events.  At a least failed order, the whole defect is one distance between
   two proper Boolean blocks.
3. Those formulas do not turn twofold mixing into a uniform estimate for
   moving Boolean blocks.  The required block-distance estimate is equivalent
   to the next mixing order once the proper orders are known.
4. For every `r>=3`, every separation scale `M`, and every
   `theta in [-1,1]`, there is an **actual finite probability-preserving
   automorphism `T` and one event `A`** for which all distinct reads
   `A,T^(-1)A,...,T^(-(r-1)M)A` are pairwise independent, while the reads at
   `0,M,...,(r-1)M` have the noisy-parity law

   ```text
   2^(-r)(1+theta (-1)^(x_0+...+x_(r-1))).
   ```

   In fact every coordinate family in the whole tested interval which does
   not contain all `r` marked times is iid.  Thus every finite metric
   inequality using only licensed proper-support distances has exactly the
   same inputs for every `theta`, even after imposing literal one-`T` orbit
   provenance.

The remaining possible input is necessarily infinite-scale and
origin-specific: it must use that all rows belong to one fixed mixing
transformation with fixed observables.  A finite metric inequality, or a
Poincare inequality applied after freezing one row at a time, supplies no
uniform mixing modulus and cannot exchange the resulting ordered limits.
No counterexample to Rokhlin's problem is asserted.

The registry cross-check found R-398's tower/finite-diagram warning and
R-401's compactness warning.  The new point here is the exact measure-metric
classification and an exact polynomial-quotient one-`T` realization whose
entire interval has only the prescribed top Fourier interaction.

---

## 1. The finite measure-algebra metric

Let `(X,B,mu)` be a probability space and let `M` be its measure algebra.
Null-equivalent sets are identified.  Put

```text
d(A,B)=mu(A Delta B).
```

All statements in this section hold for every probability space, every
integer `N>=1`, and every choice `A_1,...,A_N in M`.

### 1.1 Exact cut-cone representation

For `S subset [N]`, let

```text
w_S=mu({x:{i:x in A_i}=S}).
```

Then `w_S>=0`, `sum_S w_S=1`, and

```text
d(A_i,A_j)
 =sum_(S subset [N]) w_S |1_S(i)-1_S(j)|.             (1.1)
```

Thus every finite measure-algebra metric is a convex combination of cut
semimetrics.  Conversely, any nonnegative weights summing to one in (1.1)
are realized on the finite probability space `2^[N]`.  This is the exact
`L1` cut-cone description, not merely an embedding theorem.

### 1.2 Squared-Hilbert and negative type

The indicator embedding `j(A)=1_A in L2(mu)` satisfies

```text
d(A,B)=||j(A)-j(B)||_2^2.                              (1.2)
```

Hence `sqrt(d)` is Hilbertian.  If real numbers `a_1,...,a_N` obey
`sum_i a_i=0`, then

```text
sum_(i,j) a_i a_j d(A_i,A_j)
 =-2 ||sum_i a_i 1_(A_i)||_2^2 <=0.                  (1.3)
```

This proves negative type with all quantifiers and gives the equality case.

### 1.3 Hypermetrics

If integers `b_1,...,b_N` obey `sum_i b_i=1`, then

```text
sum_(i,j) b_i b_j d(A_i,A_j)<=0.                      (1.4)
```

Indeed, on the cut indexed by `S`, put `q=sum_(i in S)b_i`.  Its contribution
to the ordered double sum is

```text
2q(1-q)<=0,
```

because `q` is an integer.  Integrating with the weights in (1.1) proves
(1.4).  In the conventional unordered notation this is
`sum_(i<j)b_i b_jd(A_i,A_j)<=0`.

These inequalities can constrain a proposed distance table only to be a
valid probability cut metric.  They cannot eliminate a law which is already
realized by events, as the orbit model in Section 6 will be.

### 1.4 Boolean Lipschitz bounds

For every `k>=1` and events `A_i,B_i`,

```text
d(intersection_i A_i,intersection_i B_i)
 <=sum_i d(A_i,B_i),                                  (1.5)

d(Delta_i A_i,Delta_i B_i)
 <=sum_i d(A_i,B_i).                                  (1.6)
```

Both follow from the corresponding pointwise containment of symmetric
differences.  Complementation and every probability-algebra automorphism are
isometries.  These estimates also justify passage from a countable dense
Boolean algebra to the completed measure algebra; no choice of point
representatives is used below.

---

## 2. Exact distance formulas for higher correlations

Fix events `A_1,...,A_r`, write `X_i=1_(A_i)`, and for
`S subset [r]` put

```text
B_S=intersection_(i in S) A_i,
p_S=mu(B_S)=d(B_S,emptyset),
p_emptyset=1.                                         (2.1)
```

### 2.1 The top intersection is one block distance

For every nontrivial partition `[r]=I disjoint_union J`,

```text
p_[r]=(p_I+p_J-d(B_I,B_J))/2.                         (2.2)
```

This is just
`d(B_I,B_J)=mu(B_I)+mu(B_J)-2mu(B_I intersection B_J)`.

Suppose every proper subfamily is independent.  Set

```text
alpha=product_(i in I)p_{i},
beta =product_(j in J)p_{j},
d_prod=alpha+beta-2alpha beta.
```

Then the least-order defect `Delta_r=p_[r]-product_i p_i` is exactly

```text
Delta_r=(d_prod-d(B_I,B_J))/2.                         (2.3)
```

Thus the desired factorization is not hidden from the metric: it is precisely
the assertion that one distance between two moving proper blocks has its
product value.

### 2.2 Centered moments and cumulants

Direct expansion gives

```text
E product_(i=1)^r (X_i-p_{i})
 =sum_(S subset [r])
   (-1)^(r-|S|) p_S product_(j notin S)p_{j}.          (2.4)
```

Every term on the right is a distance to `emptyset` by (2.1).

Let `Part([r])` be the set of set partitions.  The joint cumulant is

```text
kappa(X_1,...,X_r)
 =sum_(pi in Part([r]))
   (|pi|-1)!(-1)^(|pi|-1) product_(C in pi)p_C.        (2.5)
```

If every proper subfamily is independent and `r>=2`, both (2.4) and (2.5)
reduce to

```text
p_[r]-product_i p_{i}.                                (2.6)
```

For (2.5), every partition with at least two blocks contributes a multiple
of `product_i p_i`, and the sum of its partition coefficients is `-1`.

### 2.3 Parity events give the full Walsh table

Put

```text
P_S=Delta_(i in S) A_i,
q_S=mu(P_S)=d(P_S,emptyset),
epsilon_i=(-1)^(X_i)=1-2X_i,
m_S=E product_(i in S)epsilon_i=1-2q_S.                (2.7)
```

The parity points form a Boolean-group metric:

```text
d(P_S,P_R)=q_(S Delta R)=(1-m_(S Delta R))/2.          (2.8)
```

Walsh inversion recovers every atom of the joint law:

```text
P((X_1,...,X_r)=x)
 =2^(-r) sum_(S subset [r])
   m_S (-1)^(sum_(i in S)x_i).                         (2.9)
```

For `r>=2`, multilinearity of cumulants and their vanishing when one argument
is constant give the entirely metric formula

```text
kappa(X_1,...,X_r)
 =(-1/2)^r sum_(pi in Part([r]))
   (|pi|-1)!(-1)^(|pi|-1)
   product_(C in pi)(1-2d(P_C,emptyset)).              (2.10)
```

In the unbiased proper-product case, all nonempty proper `m_S` vanish and

```text
P(X=x)=2^(-r)(1+m_[r](-1)^(sum_i x_i)),               (2.11)

E product_i(X_i-1/2)=(-1/2)^r m_[r].                  (2.12)
```

Thus the pure top parameter is exactly
`m_[r]=1-2d(P_[r],emptyset)`.

---

## 3. The dimension-free inequalities actually available

The squared-Hilbert identity (1.2) gives strong metric inequalities.  This
section states them precisely and records why none creates a higher-order
factorization.

### 3.1 Enflo cube inequality

For every integer `k>=1` and every map
`F:{-1,1}^k -> M`, let `epsilon^(j)` be obtained by flipping coordinate
`j`.  Then

```text
E_epsilon d(F(epsilon),F(-epsilon))
 <=sum_(j=1)^k E_epsilon d(F(epsilon),F(epsilon^(j))). (3.1)
```

Proof.  Expand the Hilbert-valued map `1_(F(epsilon))` in Walsh characters.
The left side is
`4 sum_(|S| odd)||Fhat(S)||_2^2`; the right side is
`4 sum_S |S| ||Fhat(S)||_2^2`.  Termwise comparison proves (3.1), with
constant one and no dimension dependence.

Apply (3.1) to

```text
F(epsilon)=Delta_({j:epsilon_j=-1}) C_j.
```

Every antipodal difference is `Delta_j C_j`, while a `j`-edge difference is
`C_j`.  The result is only

```text
mu(Delta_j C_j)<=sum_j mu(C_j),                        (3.2)
```

the parity union bound.  Pairwise mixing does not make its edge costs small.

### 3.2 Markov type

Let `(Z_t)` be any finite stationary reversible Markov chain and let
`F` map its state space to `M`.  For every integer `t>=1`,

```text
E d(F(Z_t),F(Z_0))
 <=t E d(F(Z_1),F(Z_0)).                               (3.3)
```

Indeed, for the self-adjoint Markov operator `P` and the Hilbert-valued
indicator map, the two sides before the factor `t` are
`2<F,(I-P^t)F>` and `2<F,(I-P)F>`.  The scalar inequality
`1-lambda^t<=t(1-lambda)` holds for every `lambda in [-1,1]`, so spectral
calculus proves (3.3).  Equivalently, `(M,sqrt(d))` has Markov type two with
constant one.

### 3.3 Graph Poincare inequality

Let `P` be a finite reversible Markov kernel with stationary law `pi` and
Poincare spectral gap `gamma>0`.  If `Z,Z'` are independent with law `pi`,
then every `F` satisfies

```text
E d(F(Z),F(Z'))
 <=gamma^(-1) E d(F(Z_0),F(Z_1)).                      (3.4)
```

The left side is twice the Hilbert variance and the edge term is twice the
Dirichlet form.  The usual scalar Poincare inequality applies coordinatewise
in `L2(mu)`.

### 3.4 Why the constants do not help

If `E_1,...,E_N` are independent events of common mass `q`, their centered
indicators are orthogonal, and

```text
d(E_i,E_j)=2q(1-q)  (i!=j).                            (3.5)
```

Thus arbitrarily large equilateral simplices occur in the measure algebra.
All of (1.3), (1.4), (3.1), (3.3), and (3.4) accept them.  Averaging their
centered indicators gives

```text
||N^(-1)sum_j(1_(E_j)-q)||_2^2=q(1-q)/N,              (3.6)
```

but no estimate returns the norm of one summand from the average without a
factor of order `sqrt(N)`.  That factor exactly cancels the gain and does not
preserve bounded indicators or Boolean operations.

In a sum grid, pairwise mixing makes the base cell events asymptotically such
an equilateral family.  A line parity or line intersection is a new Boolean
point whose mass already contains the top interaction.  Applying Poincare to
many independent copies of that point again produces (3.5)--(3.6), not decay
of its individual mass.

---

## 4. Orbit isometry and the exact mixing quantifier

Let `T` be an invertible probability-preserving transformation and fix an
event `A` of mass `p`.  Put `A_n=T^(-n)A`.  Then

```text
d(A_m,A_n)=psi(n-m),
psi(k)=2p-2mu(A intersection T^(-k)A).                 (4.1)
```

The profile `psi` is translation invariant and conditionally negative
definite by (1.3).  If `g=1_A-p`, then

```text
<g,U^k g>=p(1-p)-psi(k)/2.                             (4.2)
```

Twofold mixing says exactly

```text
for every fixed E,F in M and every epsilon>0,
there is N=N(E,F,epsilon) such that
|d(E,T^(-n)F)-[mu(E)+mu(F)-2mu(E)mu(F)]|<2epsilon
whenever |n|>=N.                                      (4.3)
```

There is no uniformity over moving `E` or `F`.  This failure is maximal even
in a Bernoulli transformation: for every nontrivial fixed `F` and every
integer `n`, take `E_n=T^(-n)F`.  Then

```text
d(E_n,T^(-n)F)=0,
mu(E_n)+mu(F)-2mu(E_n)mu(F)=2mu(F)(1-mu(F))>0.         (4.4)
```

Thus the one-dimensional orbit-isometry structure does not improve the
mixing modulus; it supplies the most elementary moving-test obstruction.

### 4.1 The desired block estimate is the next mixing order

Assume `T` is mixing through order `r-1`.  For events `A_1,...,A_r`, a
pairwise-separated row `n_1(m),...,n_r(m)`, and a nontrivial partition
`[r]=I disjoint_union J`, set

```text
E_m=intersection_(i in I)T^(-n_i(m))A_i,
F_m=intersection_(j in J)T^(-n_j(m))A_j.              (4.5)
```

The following assertion is equivalent to order-`r` mixing:

```text
d(E_m,F_m)
 -[mu(E_m)+mu(F_m)-2mu(E_m)mu(F_m)] ->0               (4.6)
```

for every such choice.

To prove this, use lower-order mixing to obtain
`mu(E_m)->product_(i in I)mu(A_i)` and the analogous limit for `F_m`.
Equation (2.2) then shows that (4.6) is precisely convergence of the full
`r`-fold intersection to the product.  Conversely, order-`r` mixing and the
proper-order limits imply (4.6).

Consequently, a metric argument has not lowered the theorem if its missing
step is a uniform product-distance estimate for the moving Boolean blocks in
(4.5).  That estimate is the induction step itself.

---

## 5. What ordered sum grids do and do not add

At a finite depth, a sum grid has orbit addresses

```text
tau(v)=sum_(q=1)^d n_(q,v_q),
A_v=T^(-tau(v))A.                                     (5.1)
```

Whenever two addresses diverge, twofold mixing gives, after the appropriate
ordered limit,

```text
d(A_u,A_v)->2p(1-p).                                  (5.2)
```

Hence the metric on the base cell events becomes equilateral.  Every finite
negative-type, hypermetric, Enflo, Markov, or Poincare expression in those
points depends only on cell coincidences and on `p`; it contains no line
top coefficient.

To expose the coefficient one must add a Boolean word supported on a whole
line, for example

```text
Q_v=Delta_(a=0)^(r-1) A_(v with v_q=a).               (5.3)
```

Its distance from `emptyset` is already the line Walsh moment by (2.7).
Distances between `Q_v` in product slabs can again be equilateral while
`d(Q_v,emptyset)` stays fixed.  Recursing only repeats the orthogonal-simplex
calculation (3.5)--(3.6).

More explicitly, after fixing an inner row index `m`, an outer mixing limit
may prove

```text
lim_(n->infinity) d(E_m,T^(-h_n)F_m)
 =mu(E_m)+mu(F_m)-2mu(E_m)mu(F_m).                    (5.4)
```

The threshold in (4.3) depends on `E_m,F_m`.  Neither (1.3) nor any of
(3.1)--(3.4) bounds that threshold.  Passing from (5.4) to a diagonal choice
with `n=m`, or reversing the two ordered limits, is therefore unjustified.
The exact moving-translate example (4.4) shows that no such conclusion is a
formal consequence of metric isometry plus twofold mixing.

This is the first failed step in the recursive metric program.  It is not a
loss in a constant: it is a quantifier exchange.

---

## 6. Exact noisy parity on a finite one-`T` orbit segment

This section tests the crucial objection that an abstract XOR metric might
fail to come from powers of one transformation.  It does come from powers of
one finite transformation, with a stronger interval-independence property.

### Theorem 6.1 (arbitrary marked shape, nonnegative coefficient)

Let `r>=3` and let

```text
0=n_1<n_2<...<n_r=D
```

be arbitrary integers.  For every `theta in [0,1]` there are a finite
probability space `(Omega,mu)`, an invertible measure-preserving map `T`, and
an event `A` such that the binary reads

```text
X_n=1_A o T^n,  0<=n<=D,
```

have joint law

```text
mu(X_0=x_0,...,X_D=x_D)
 =2^(-(D+1))
  [1+theta (-1)^(sum_(i=1)^r x_(n_i))].               (6.1)
```

In particular:

- every coordinate family not containing all marked times
  `{n_1,...,n_r}` is iid fair;
- all distinct reads in the entire interval are pairwise independent;
- the marked `r`-tuple has every proper marginal iid and has top Walsh
  coefficient `theta`.

#### Proof

Work over `F_2` and form

```text
P(z)=sum_(i=1)^r z^(n_i),
V=F_2[z]/(P).                                         (6.2)
```

The vector space `V` has dimension `D`.  Since `P(0)=1`, multiplication by
`z` induces an invertible linear map `L` on `V`.  Let `Omega_0=V^*` with
uniform measure and define

```text
T_0 omega=omega o L,
H_n(omega)=omega(z^n mod P).                           (6.3)
```

The vectors `1,z,...,z^(D-1)` are a basis.  Among
`1,z,...,z^D`, the unique nonzero linear relation is

```text
sum_(i=1)^r z^(n_i)=0.                                (6.4)
```

Indeed, a second relation would be a nonzero polynomial `Q` of degree at
most `D` divisible by `P`.  If `deg Q<D` this is impossible; if `deg Q=D`,
monicity forces `Q=P`.  Therefore `(H_0,...,H_D)` is uniform on the binary
hyperplane whose sole check is the parity in (6.4).

Choose an integer `N>D`.  On
`Omega_1={0,1}^N` take the product Bernoulli law with

```text
E(-1)^(eta_0)=alpha=theta^(1/r),                       (6.5)
```

and let `T_1` cyclically shift the `N` coordinates.  The reads
`eta_0,...,eta_D` are independent.  On
`Omega=Omega_0 times Omega_1`, use `T=T_0 times T_1` and set

```text
X_n=H_n+eta_n mod 2.                                  (6.6)
```

The hard hyperplane law has Walsh transform one only at the empty set and
at the marked set.  Independent noise multiplies a Walsh coefficient on a
set `Q` by `alpha^|Q|`.  Thus the only nonconstant coefficient in the whole
interval is `alpha^r=theta` at the marked set.  Walsh inversion gives (6.1).
Finally take `A={X_0=1}`.  Equations (6.3) and (6.6) make every `X_n` a read
of this one event under `T^n`.  This proves all assertions.  `square`

### Theorem 6.2 (arbitrary sign and arbitrary separation)

For every `r>=3`, `M>=1`, and `theta in [-1,1]`, Theorem 6.1 can be realized
at the arithmetic marked times

```text
S={0,M,2M,...,(r-1)M}                                 (6.7)
```

with the signed coefficient `theta`.  The entire interval
`[0,(r-1)M]` still has law (6.1), now with this signed `theta`.

#### Proof

The construction above gives `|theta|`.  Put `C=rM` and add the finite phase
space `Z/CZ`, with uniform measure and translation `t->t+1`.  Define the
periodic bit

```text
s(t)=1  if the representative of t lies in {0,...,M-1},
     0  otherwise.                                    (6.8)
```

For every `t`, the points `t,t+M,...,t+(r-1)M` visit each of the `r` blocks
of length `M` once, so

```text
sum_(j=0)^(r-1)s(t+jM)=1 mod 2.                       (6.9)
```

If `theta<0`, replace (6.6) by
`X_n=H_n+eta_n+s(t+n) mod 2`; if `theta>=0`, use zero phase.  Conditional on
`t`, adding deterministic bits preserves every fair proper marginal.  The
top Walsh character is multiplied by `-1` in (6.9), independently of `t`.
All other nonconstant characters were already zero.  Hence (6.1) holds with
the desired signed `theta`.  Since `M` is arbitrary, every pair of marked
times can be forced arbitrarily far apart.  `square`

### 6.3 Signed-time and finiteness audit

The transformation is one invertible permutation of a finite set equipped
with an invariant probability measure.  The Bernoulli product weights need
not be rational, but the underlying set is finite; rational `theta` is not
required.  If a uniform finite space is desired, parameters for which the
Bernoulli weights are rational can be cleared by atom replication, and all
other parameters are weak limits.

Arbitrary signed marked times are shifted by their minimum before applying
Theorem 6.1, and then shifted back using invertibility of `T`.  All formulas
are measure-algebra formulas, so fixed points, multiple cycles, and null sets
cause no issue.

The model is periodic and is not claimed to be mixing.  Its role is exact:
it proves that the finite one-orbit identities and all finite probability
metric inequalities are compatible with an undiminished top interaction at
arbitrarily large finite separations.  Any successful argument must use one
fixed mixing `T` coherently across unbounded scales.

---

## 7. A precise no-go theorem for finite metric deductions

For a Boolean word `W` in the reads `X_0,...,X_D`, let `supp(W)` be any set
of coordinates on which it depends.  Let `S` be the marked set in Theorem
6.1.

### Proposition 7.1 (proper-support metric invisibility)

Fix any finite list of Boolean words `W_1,...,W_N`.  If

```text
S not_subset supp(W_i) union supp(W_j)                 (7.1)
```

for every distance `d(W_i,W_j)` used in a proposed conclusion, then all of
those distances are independent of `theta` in the one-`T` models of Section
6.  They equal their values under `D+1` iid fair bits.

#### Proof

The distance `d(W_i,W_j)` depends only on the joint law on
`supp(W_i) union supp(W_j)`.  By (6.1), every coordinate marginal not
containing all of `S` is iid fair.  This proves the assertion.  `square`

### Corollary 7.2

No finite system of negative-type, hypermetric, Enflo, Markov-type, Poincare,
or other universal measure-algebra inequalities can force the top coefficient
to vanish from distances whose joint supports remain proper.  This remains
true after adding the exact identities that the events are Boolean words in
translates of one event under one transformation.

If a tested distance has joint support containing `S`, it may depend on
`theta`; (2.2) and (2.7) show that such a distance already contains the top
correlation.  Universal inequalities still cannot force `theta=0`, because
every `theta in [-1,1]` in Section 6 is an actual measure-algebra orbit
metric.  Additional asymptotic mixing information would have to determine
that full-support distance, which is exactly the missing estimate (4.6).

This dichotomy covers Boolean products as well as parity events.  Either a
metric term has only licensed proper support and is blind to the defect, or
it spans the full coalition and has imported the defect one is trying to
eliminate.

---

## 8. Final classification of the metric mechanism

The metric program supplies useful exact bookkeeping:

```text
top defect
 <=> one proper-block distance has the wrong product value
 <=> one full parity point has the wrong distance from emptyset.          (8.1)
```

It also supplies dimension-free inequalities with optimal constants.  What
it does not supply is a uniform modulus for the moving blocks generated by an
arbitrary separated row.  Recursive sum grids let one freeze those blocks
and apply mixing in a later variable, but returning to the original diagonal
requires an unproved uniformity or limit exchange.  Section 4.1 shows
that the corresponding uniform block statement is equivalent to the next
mixing order, while Theorems 6.1--6.2 show that no finite one-orbit metric
identity can replace it.

Accordingly R-421 closes the following mechanism family:

```text
finite cut/negative-type/hypermetric inequalities
 + one-dimensional orbit isometry
 + recursively frozen Poincare or Markov estimates
 != unrestricted order descent.                                      (8.2)
```

Reopening this family requires a proved infinite-scale, fixed-`T` statement
which is not a generic metric inequality: for example, a uniform estimate
for a specifically origin-tagged moving Boolean class that is demonstrably
weaker than (4.6), or a new identity coupling different frozen rows without
exchanging their ordered limits.  No such statement is claimed here.

**R-421 is completed/registered.  No unrestricted multiple-mixing theorem
and no counterexample are claimed.**
