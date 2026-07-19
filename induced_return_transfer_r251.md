# R-251: induced-return transfer, Kakutani towers, and the stopping-bridge gap

## 0. Outcome

This branch starts from inducing rather than from a joining or spectral
compactification.  Let `A` have positive measure, let `S=T_A`, and let
`tau_A` be the first return time.  There are two exact transfer formulae:

1. an `S`-correlation is a sum of `T`-correlations cut by the moving block
   conditions which say that prescribed physical times are prescribed
   returns to `A`;
2. a `T`-correlation is a sum of `S`-correlations at random return indices,
   cut by the moving bridge conditions that prescribed roof sums equal the
   physical time gaps.

For an arbitrary pairwise-separated signed physical row, the random return
indices in the second formula are pairwise separated **in probability**.
This is an exact, rate-free consequence of the ergodic theorem.  Finite
level truncation has an error uniform in every moving time tuple.  These are
the strongest unconditional transfer facts found here.

They do not give order descent.  The bridge condition is determined by the
whole return-time block between the endpoints.  Ordinary multiple mixing of
`S` controls fixed endpoint observables uniformly over separated
deterministic indices, but it does not control those observables after
conditioning on a different growing bridge event for every index tuple.
The number and the complexity of the bridge cells diverge.  A nonzero
defect localizes to one fixed finite level label, but the product baseline
has no canonical allocation among the moving bridge cells; individual cell
masses may vanish.  Removing this bridge selector is exactly the full
tower-correlation problem, not a lower-order consequence.

There is also a decisive transfer obstruction which must not be suppressed:

> For every nontrivial aperiodic probability automorphism `T`, every
> `q>=2`, and every `epsilon>0`, there is `A` with
> `mu(A)>1-epsilon` such that `T_A` has the cyclic factor of order `q`.

Thus even when `T` is Bernoulli, mixing of all orders, or mixing with zero
entropy, an induced transformation on an arbitrarily large measurable set
need not even be twofold mixing.  Conversely, a constant-height tower over
a mixing `S` has induced map `S` and is not mixing.  Mixing transfers in
neither direction without an additional hypothesis.

One useful positive theorem survives.  Adjoin an independent iid Bernoulli
marker process and induce on a marker at the origin.  The induced map is the
iid positive-increment skew product

```text
(x,(L_j)) |-> (T^(L_0)x,(L_(j+1))),
```

and order-`r` mixing of `T` implies order-`r` mixing of this induced map,
for arbitrary signed separated induced rows.  The converse is unavailable:
the induced correlation is a negative-binomial smoothing of the physical
correlation.  A fully quantified superlacunary spike sequence is erased by
every fixed smoothing parameter.  Taking the marker parameter to one with
the moving row changes the induced transformation and is an illegal
diagonal argument.

No counterexample to Rokhlin's conjecture is claimed.  The induced-return
route is blocked only at the following exact point: one needs a new
origin-sensitive theorem which removes or factorizes the moving roof-sum
bridge selectors with no mixing rate, or a single fixed inducing scheme
whose return-count smoothing preserves an arbitrary sparse bad row with a
uniform nonzero defect.

---

## 1. Signed return cocycles

Let `(X,B,mu,T)` be an invertible ergodic probability automorphism and let
`A in B`, `a=mu(A)>0`.  Recurrence gives the first return time

```text
tau(x)=min{n>=1:T^n x in A}                                  (1.1)
```

for `mu_A`-almost every `x`, where `mu_A=a^(-1)mu|A`.  The induced map is
`Sx=T^(tau(x))x`.  Define the two-sided return cocycle

```text
b(k,x) = sum_(h=0)^(k-1) tau(S^h x),                 k>0,
b(0,x) = 0,
b(k,x) = -sum_(h=k)^(-1) tau(S^h x),                k<0.       (1.2)
```

Then, for every signed integer `k`,

```text
S^k x=T^(b(k,x))x,                                           (1.3)
b(k+l,x)=b(k,x)+b(l,S^k x).                                 (1.4)
```

No positivity convention is imposed on `k`.  In particular, negative
physical configurations are not silently discarded.

### 1.1 Exact formula from induced time to physical time

For measurable `B_i subset A` and arbitrary signed integers `k_i`, put

```text
C(k,s)={x in A:b(k_i,x)=s_i for all i}.                       (1.5)
```

Then Tonelli and the countable partition by cocycle values give

```text
mu_A(intersection_i S^(-k_i)B_i)
 = a^(-1) sum_(s in Z^r)
       mu(C(k,s) intersection intersection_i T^(-s_i)B_i).    (1.6)
```

The extra event in (1.6) is not a harmless fixed set.  For `k>0`,

```text
{b(k,x)=s}
 ={sum_(u=1)^s 1_A(T^u x)=k and T^s x in A},                 (1.7)
```

with `s>=k`; for `k<0`, writing `s=-d<0`,

```text
{b(k,x)=-d}
 ={sum_(u=1)^d 1_A(T^(-u)x)=-k and T^(-d)x in A}.             (1.8)
```

Thus (1.6) cuts a physical correlation by a contiguous block-count event
whose length and definition move with `(k,s)`.  Ordinary mixing of `T`
does not permit replacing this event by its measure.

### 1.2 Normalizing arbitrary signed rows

For either `T` or `S`, invariance permits subtracting one common time:

```text
mu(intersection_i T^(-n_i)E_i)
 =mu(intersection_i T^(-(n_i-c))E_i).                         (1.9)
```

For a sequence of rows, first pass to one of the finitely many subsequences
on which the ordering permutation of the labeled times is fixed.  One may
then subtract the least time in each row.  This keeps every set attached to
its fixed label, preserves all pairwise differences, and turns the ordered
row nonnegative.  Alternatively one can subtract a fixed labeled time and
retain signed values.  All formulae below use the latter convention and are
valid without the ordering reduction.

---

## 2. The exact Kakutani-tower formula

Let

```text
Omega_A={(x,j):x in A, 0<=j<tau(x)}.                          (2.1)
```

Give it probability measure

```text
nu_A(F)=a int_A sum_(j=0)^(tau(x)-1) 1_F(x,j) dmu_A(x).       (2.2)
```

Kac's formula `int_A tau dmu_A=1/a` normalizes (2.2).  The map
`Phi(x,j)=T^j x` is an isomorphism modulo null sets from the standard
Kakutani tower to `(X,mu,T)`.

For `z in Z`, strict monotonicity and recurrence give unique integers
`Q(z;x)` and `L(z;x)` such that

```text
b(Q(z;x),x)<=z<b(Q(z;x)+1,x),
L(z;x)=z-b(Q(z;x),x),
0<=L(z;x)<tau(S^(Q(z;x))x).                                  (2.3)
```

Starting at tower point `(x,j)`, abbreviate

```text
Q_i=Q(j+n_i;x),       L_i=L(j+n_i;x).                         (2.4)
```

Then

```text
T^(n_i)(T^j x)=T^(L_i)S^(Q_i)x                               (2.5)
```

and, for arbitrary measurable `E_0,...,E_(r-1) subset X`,

```text
mu(intersection_i T^(-n_i)E_i)
 =a int_A sum_(j=0)^(tau(x)-1)
       product_i 1_(E_i)(T^(L_i)S^(Q_i)x) dmu_A(x).           (2.6)
```

This formula is exact for signed `n_i`.

### 2.1 The random return indices really separate

If `n_v>n_u`, then directly from the tower coordinates,

```text
Q_v-Q_u=sum_(h=n_u+1)^(n_v) 1_A(T^(j+h)x).                   (2.7)
```

Since `Phi_*(nu_A)=mu` and `mu` is invariant, the distribution of the
right side is the distribution of

```text
N_A(d,y)=sum_(h=1)^d 1_A(T^h y),       d=n_v-n_u, y~mu.       (2.8)
```

Ergodicity gives `N_A(d,y)/d -> a` in probability.  Consequently, for
every fixed `K` and every pairwise-separated row sequence `(n_i^(m))`,

```text
nu_A{min_(i<j)|Q_i^(m)-Q_j^(m)|<K}
 <=sum_(i<j) mu{N_A(|n_i^(m)-n_j^(m)|)<K} ->0.                (2.9)
```

This is ordinary convergence along the original row, not Cesaro
convergence and not a subsequence statement.  It uses no rate of mixing;
ergodicity suffices.

### 2.2 Uniform finite-level truncation

For `H>=0`, set

```text
theta_H=nu_A{(x,j):j>H}
       =a int_A (tau(x)-H-1)_+ dmu_A(x).                      (2.10)
```

Integrability of `tau` gives `theta_H->0`.  Since every time translate of
the tower level has the same distribution,

```text
nu_A{max_i L_i>H}<=r theta_H                                  (2.11)
```

uniformly in the entire signed tuple `(n_i)`.  Thus replacing (2.6) by its
restriction to `L_i<=H` costs at most `r theta_H` for indicator
correlations.

Define the fixed level sections

```text
E_i[l]={x in A:tau(x)>l and T^l x in E_i}.                    (2.12)
```

Let `G_H subset X` be the fixed image under `Phi` of the tower levels
`0,...,H`.  Then the truncated quantity below is simply

```text
C_H(n;E)=mu(intersection_i T^(-n_i)(E_i intersection G_H)),   (2.12a)
```

so truncation has not introduced a tuple-dependent observable.

Normalize `n_0=0`.  On the starting representation `Q_0=0`, `L_0=j`.
Partitioning (2.6) by the remaining return indices and levels gives the
exact truncated identity

```text
C_H(n;E)
 =a sum_(l in {0,...,H}^r) sum_(q in Z^r:q_0=0)
    int_A product_i 1_(E_i[l_i])(S^(q_i)x)
      product_(i=1)^(r-1)
       1_{b(q_i,x)=n_i+l_0-l_i} dmu_A(x),                    (2.13)
```

with

```text
|mu(intersection_i T^(-n_i)E_i)-C_H(n;E)|<=r theta_H.        (2.14)
```

For each `x` exactly one term of (2.13) is active.  The last product in
(2.13) is the **roof-sum bridge selector**.  Formula (2.9) says that its
mass is asymptotically concentrated on separated `q`-tuples; it does not
say that the selector is independent of the endpoint sections.
For a fixed row the displayed sum is actually finite: `b(q,x)` has the
same sign as `q` and `|b(q,x)|>=|q|`, so an active term has
`|q_i|<=|n_i|+H`.

Also

```text
mu(E_i)=a sum_(l>=0) mu_A(E_i[l]),                            (2.15)
```

and truncating (2.15) at `H` costs at most `theta_H`.  Hence both the
correlation and its proposed product limit admit uniform finite-level
truncations.  The only remaining moving object of nonuniform and unbounded
complexity is the bridge selector.

---

## 3. Mixing does not transfer under arbitrary inducing

### 3.1 A nearly full induced set with a cyclic factor

> **Theorem 3.1 (cyclic marker obstruction).**  Let `T` be a nontrivial
> aperiodic probability automorphism.  For every integer `q>=2` and every
> `epsilon>0`, there is `A` with `mu(A)>1-epsilon` such that `T_A` has an
> eigenvalue `exp(2 pi i/q)` and therefore is not mixing.

**Proof.**  By the Rokhlin lemma choose `B` so that

```text
B,TB,...,T^(q-1)B are pairwise disjoint,
mu(union_(i=0)^(q-1)T^iB)>1-epsilon.                          (3.1)
```

Put `A=union_(i=0)^(q-1)T^iB`.  The first return of a point in `T^iB`,
`i<q-1`, to `A` is its next `T`-iterate, in `T^(i+1)B`.  Starting in
`T^(q-1)B`, write `R_B(b)=min{n>=1:T^n b in B}`.  Disjointness gives
`R_B(b)>=q`, and the candidate next `A`-hit is at time
`R_B(b)-(q-1)`, when the orbit lands in `B`.  If an earlier time `n` landed
in `T^iB`, then
`0<n+q-1-i<R_B(b)` and `T^(n+q-1-i)b in B`, contradicting the definition
of `R_B(b)`.  Therefore `T_A` advances the phase

```text
T^iB |-> T^(i+1 mod q)B.                                     (3.2)
```

The `q` phase sets all have `mu_A`-measure `1/q`.  The function which is
`zeta^i` on `T^iB`, `zeta=exp(2 pi i/q)`, satisfies
`f o T_A=zeta f`.  QED.

Every nontrivial mixing automorphism is aperiodic, so Theorem 3.1 applies
under the hypotheses of the main problem.  It applies in particular to a
finite-state Bernoulli automorphism and to any classical zero-entropy
mixing rank-one automorphism.  Thus neither entropy nor arbitrarily large
`mu(A)` repairs the transfer.

There is a fully explicit near-full finite-state version.  Fix
`0<delta,p<1` and take the stationary two-sided Markov chain on

```text
{a_0,...,a_(q-1),c}
```

with deterministic transitions `a_i->a_(i+1)` for `i<q-1`, transitions
`a_(q-1)->a_0` with probability `1-delta` and `a_(q-1)->c` with probability
`delta`, and transitions `c->a_0` with probability `p` and `c->c` with
probability `1-p`.  Its shift is invertible and mixing because the finite
transition matrix is irreducible and aperiodic.  For
`A={x:x_0 in {a_0,...,a_(q-1)}}`, successive visits to `A` cycle
deterministically through the `a_i`; hence the induced shift has the same
order-`q` eigenvalue.  Its stationary mass is

```text
mu(A)=q/(q+delta/p),                                          (3.3)
```

which tends to one as `delta->0` for fixed `q,p`.  The classical
finite-state mixing-Markov
Bernoulli theorem also identifies this source as a Bernoulli automorphism;
the elementary mixing conclusion above does not require that theorem.

### 3.2 The reverse transfer also fails

Let `S` be any mixing automorphism of `(Y,nu)`.  On
`Y x {0,...,q-1}` with product of `nu` and normalized counting measure,
define

```text
T(y,i)=(y,i+1), i<q-1;        T(y,q-1)=(Sy,0).                 (3.4)
```

For `A=Y x {0}`, the return time is constantly `q` and `T_A=S`.  But
`T` has the phase eigenvalue `exp(2 pi i/q)` and is not mixing.  Hence
mixing of an induced map does not imply mixing of the tower either.

Ergodicity is different: for positive `A` in an ergodic system, `T_A` is
ergodic, and the tower over an ergodic induced map is ergodic when `A`
sweeps out.  The marker theorem shows exactly why replacing `ergodic` by
`mixing` in this standard fact is false.

---

## 4. A valid positive transfer: independent regenerative markers

Let `(Omega,P,sigma)` be the two-sided iid Bernoulli-`p` shift,
`0<p<1`, and put

```text
R=T x sigma,
A=X x {omega:omega_0=1}.                                     (4.1)
```

Under the Palm law `P(.|omega_0=1)`, the successive two-sided gaps
`(L_j)_(j in Z)` between markers are iid geometric variables on
`{1,2,...}`.  Coding by the gap sequence identifies the induced map with

```text
S(x,L)=(T^(L_0)x,sigma L)                                    (4.2)
```

on `(X x N^Z,mu x gamma_p^Z)`.  For signed `k`, define

```text
Z_0=0,
Z_k=sum_(h=0)^(k-1)L_h,                  k>0,
Z_k=-sum_(h=k)^(-1)L_h,                  k<0.                 (4.3)
```

Then `S^k(x,L)=(T^(Z_k(L))x,sigma^kL)`.

> **Theorem 4.1 (order-preserving regenerative induction).**  If `T` is
> mixing of order `r`, then the induced map (4.2) is mixing of order `r`.
> This holds for every finite `r>=2` and arbitrary signed induced-time rows
> whose pairwise differences tend to infinity.

**Proof.**  It is enough by bounded approximation to use functions

```text
F_i(x,L)=f_i(x)h_i(L),                                       (4.4)
```

where each `h_i` is a bounded cylinder function.  Conditional on `L`, the
`X` integral in the row `(k_i)` is

```text
int_X product_i f_i(T^(Z_(k_i)(L))x)dmu(x).                   (4.5)
```

Because every gap is at least one,

```text
|Z_(k_i)(L)-Z_(k_j)(L)|>=|k_i-k_j|                            (4.6)
```

for all `L`.  The sequential definition of order-`r` mixing is equivalent,
for the fixed functions `f_i`, to the assertion that the supremum of the
error over **all** tuples with minimum gap at least `K` tends to zero as
`K->infinity`.  (If this failed, one could select one violating tuple for
each `K`.)  Hence (4.5) converges to `product_i int f_i dmu` uniformly in
`L`.

After integrating in `L`, the remaining factor is

```text
int product_i h_i(sigma^(k_i)L) dgamma_p^Z.                   (4.7)
```

For sufficiently separated `k_i`, the finite coordinate windows of the
`h_i` are disjoint, so (4.7) is exactly the product of their means.  Linear
combinations prove the claim for finite unions of measurable rectangles
`B x C` with `C` a finite-coordinate cylinder.

For arbitrary measurable sets `D_i` in the induced product space, choose
such finite rectangle unions `D_i'` with
`(mu x gamma_p^Z)(D_i triangle D_i')<eta`; this algebra generates the
product sigma-algebra.  Uniformly in every signed tuple `k`, invariance and
the union bound give

```text
|P(intersection_i S^(-k_i)D_i)
 -P(intersection_i S^(-k_i)D_i')|
 <=sum_i P(D_i triangle D_i'),                               (4.7a)
```

while telescoping products gives

```text
|product_i P(D_i)-product_i P(D_i')|
 <=sum_i P(D_i triangle D_i').                               (4.7b)
```

First take the row limit for the `D_i'`, and then let `eta->0`.  QED.

For a bare iid symbolic system and the one-coordinate marker
`A={omega_0=1}`, this reduces to the familiar fact that successive return
words are iid; the induced map is Bernoulli and mixes of all orders.  The
contrast with Theorem 3.1 is intentional: a regenerative coordinate marker
has much more structure than an arbitrary measurable inducing set.

### 4.1 Why this theorem has no usable converse

Even for functions independent of the gap coordinates, induced
correlations average physical correlations at the random times `Z_k`.
For one gap this is negative-binomial smoothing.  Fixed smoothing can erase
arbitrarily sparse ordinary spikes.

> **Lemma 4.2 (superlacunary smoothing stress).**  Fix `0<p<1`.  Let
> `G_k=L_0+...+L_(k-1)` for iid geometric-`p` variables, and choose integers
> `2<=N_1<N_2<...` with `N_(j+1)>=N_j^3`.  For the bounded sequence
> `u(n)=1_{n in {N_j:j>=1}}`,
> ```text
> E u(G_k) ->0,                                                (4.8)
> ```
> although `u(N_j)=1` for every `j`.

**Proof.**  The negative-binomial mass function has
`sup_n P(G_k=n)<=C_p k^(-1/2)`, by Stirling's formula.  A fixed central
window `[k/(2p),2k/p]` contains at most one `N_j` for all large `k`.
The total mass of all smaller and all larger `N_j` is bounded by the two
large-deviation tails outside that window, which tend to zero
exponentially.  The possible central atom is `O(k^(-1/2))`.  QED.

This is an abstract scalar stress test, not a claimed dynamical
counterexample.  It proves that no Tauberian step valid for all bounded
correlation arrays can invert (4.8).

One can make the marker follow a chosen physical row `n_m` by taking
`p_m=1-o(1/n_m)`: then the first `n_m` gaps are all one with probability
tending to one.  But `p_m` defines a different inducing system for every
`m`.  Mixing of each fixed system supplies a threshold depending on that
system, and gives no statement along the diagonal `(p_m,n_m)`.  This is
exactly the prohibited adaptive-set maneuver.

---

## 5. What a least failed order becomes after inducing

Suppose `r` is a least failed order for the mixing `T`.  After fixed-set
approximation and subsequence selection, take a row with

```text
|mu(intersection_i T^(-n_i^(m))E_i)-product_i mu(E_i)|>=delta>0. (5.1)
```

Fix one inducing set `A` once and for all.  It may be chosen using the
entire bad sequence and the fixed sets, but it may not change with `m`.
Choose `H` so that
`2r theta_H<delta/4`.  Equations (2.13)--(2.15) then retain a nonzero
aggregate defect among finitely many level labels and finitely many return
index tuples for each row.  Equation (2.9) permits
discarding, with `o(1)` total mass,
all cells whose `q`-tuple has a pairwise gap below any fixed `K`.

Here is the precise finite localization.  Put

```text
p_(i,H)=a sum_(l=0)^H mu_A(E_i[l]),       P_H=product_i p_(i,H). (5.2)
```

For a level label `l=(l_0,...,l_(r-1))` and `q_0=0`, define

```text
B_(m,l,q)(x)=product_(i=1)^(r-1)
  1_{b(q_i,x)=n_i^(m)+l_0-l_i},
F_(l,q)(x)=product_i 1_(E_i[l_i])(S^(q_i)x),                  (5.3)
```

and

```text
D_(m,l)=a sum_(q:q_0=0) int_A B_(m,l,q)F_(l,q)dmu_A
         -a^r product_i mu_A(E_i[l_i]).                       (5.4)
```

Expansion of the finite product `P_H` and (2.13) give the exact identity

```text
C_H(n^(m);E)-P_H=sum_(l in {0,...,H}^r)D_(m,l).               (5.5)
```

The truncation bounds imply `|C_H-P_H|>3delta/4`.  Since there are only
`(H+1)^r` level labels, after a subsequence there is one **fixed** label
`l*` such that

```text
liminf_m |D_(m,l*)|>=3delta/(4(H+1)^r).                       (5.6)
```

For every fixed `K`, the total actual-correlation mass of all nonseparated
return-index cells obeys

```text
a sum_l sum_(q:min_(i<j)|q_i-q_j|<K)
 int_A B_(m,l,q)F_(l,q)dmu_A
 <=nu_A{min_(i<j)|Q_i^(m)-Q_j^(m)|<K}->0.                    (5.7)
```

Thus the first term of (5.4) may be restricted, in aggregate, to separated
`q` at `o(1)` cost.  This is the strongest canonical localization.  The
levelwise product baseline in (5.4) has no distinguished decomposition
among the `q`-cells.  Assigning it artificial bridge weights cannot turn
(5.6) into a defect of one cell relative to the product of that cell's
section marginals.

This is a genuine localization result:

```text
the failed physical correlation is an aggregate of endpoint correlations
of S at pairwise-separated return indices, conditioned on exact roof-sum
bridges.
```

Minimality of `r` says that every proper aggregate endpoint marginal in the
original physical row tends to product.  More explicitly, by (2.12a) each
proper truncation is a correlation of the fixed sets `E_i intersection
G_H`, and hence tends to the product of their measures.  It does not say
that the proper marginal is product inside each bridge cell.  In
particular, the localization (5.6)--(5.7) is not an ordinary lower-order
failure for `S`.

The tempting use of multiple mixing of `S` would replace, for separated
`q`,

```text
int_A product_i 1_(E_i[l_i])(S^(q_i)x)dmu_A
```

by the product of the means.  But the actual summand is

```text
int_A 1_{b(q_i,x)=n_i+l_0-l_i for every i}
       product_i 1_(E_i[l_i])(S^(q_i)x)dmu_A.                 (5.8)
```

The selector in (5.8) changes with `m,q,l`, spans the whole intervals
between the endpoints, and can be correlated with every endpoint.  It is
not one more fixed observable at a separated time.  Uniform mixing for a
fixed finite family of endpoint sets therefore does not apply.

For a row of physical diameter `D_m`, every active index satisfies
`|q_i|<=D_m+H`, so there are at most
`(2(D_m+H)+1)^(r-1)` return-index labels for each fixed level label.  This
upper bound is nonuniform in `m`; an individual actual-correlation cell can
have vanishing mass, and its bridge event changes with `m`.  This is a
triangular-array warning, not a pigeonhole localization of the product
baseline.  No fixed set required by the definition of mixing has been
produced.

### 5.1 A fixed marker cannot track unbounded rows at positive mass

For any fixed inducing set, Kac's formula gives the quantitative tail bound

```text
mu_A{tau>D}<=1/(aD).                                          (5.9)
```

Hence the part of a fixed base on which a physical block of length `D`
stays inside one return excursion has measure tending to zero.  More
generally, integrability gives the uniform level-tail estimate (2.10).
Thus a fixed marker cannot code arbitrarily long moving rows in one finite
return block while retaining a uniform portion of the defect.

For each individual row one may choose a Rokhlin base `B_m` of height
larger than `D_m`.  Necessarily `mu(B_m)<=1/(D_m+1)`, and the induced maps
`T_(B_m)` vary with `m`.  Invoking mixing separately for this family gives
thresholds depending on `m` and yields no limit for one transformation.
Choosing `B_m` after seeing the row is therefore useful for a finite model
only, not for the required ordinary limiting assertion.

One may try to choose a single multiscale castle after seeing the entire
sequence.  If the scales occupy disjoint columns, their masses must tend to
zero.  If they are nested return blocks of one fixed base, (5.9) forces the
same conclusion.  These estimates rule out those two architectures:
disjoint positive-mass scale columns and arbitrarily long excursions over
one fixed positive-measure base.  They are not a general no-go theorem for
all possible overlapping and rearranged multiscale castles.

### 5.2 A coboundary-jitter return clock creates an eigenvalue

There is also an arithmetic obstruction to replacing the random return
clock by a deterministic clock up to a fixed coboundary.

> **Lemma 5.1.**  Suppose for some integer `q>=2` and measurable
> integer-valued `g` one has
> ```text
> tau(x)=q+g(x)-g(Sx)                                         (5.10)
> ```
> almost everywhere.  Then the tower transformation `T` has the eigenvalue
> `zeta=exp(2 pi i/q)` and is not mixing.

**Proof.**  On `Omega_A` put

```text
F(x,j)=zeta^(j-g(x)).                                         (5.11)
```

Away from a tower top, `F o T=zeta F`.  At the top, (5.10) gives

```text
F(Sx,0)=zeta^(-g(Sx))
        =zeta^(tau(x)-g(x))=zeta F(x,tau(x)-1).               (5.12)
```

Thus the same identity holds everywhere modulo null sets.  Since `|F|=1`
and `zeta!=1`, this is a nonzero nonconstant `L^2` eigenfunction and is
incompatible with mixing.  QED.

In this case `b(k,x)=qk+g(x)-g(S^k x)`, so the physical clock has only
coboundary jitter around `qk`; its pointwise deviation need not be bounded.
Lemma 5.1 explains why such a perfectly de-smoothing fixed inducing scheme
cannot occur inside a mixing `T`.  The lemma does not assert that every
slowly spreading clock has this form; that stronger claim would need a new
cocycle-rigidity theorem.

---

## 6. Stress tests

### 6.1 Bernoulli systems

- A one-coordinate iid marker produces iid return words and validates
  Theorem 4.1.
- A different measurable set supplied by Theorem 3.1 gives the same
  Bernoulli automorphism an induced map with a finite cyclic factor.
- Therefore no proof may say simply that inducing preserves mixing even in
  the strongest classical source class; it must use the special marker
  structure explicitly.

### 6.2 Zero-entropy mixing

Theorem 3.1 is entropy-free.  Applied to a classical mixing rank-one
zero-entropy automorphism, it gives an arbitrarily large induced set whose
return map is not mixing.  Thus passing to zero entropy, the Pinsker factor,
or a rank-one marker does not validate a transfer step.  Adjoining the iid
marker of Section 4 proves a correct theorem on a positive-entropy product,
but the negative-binomial smoothing prevents transferring a sparse failed
row back to the original zero-entropy coordinate.

### 6.3 Rigidity and finite markers

A nontrivial rigid probability automorphism cannot be mixing: if
`T^(h_m)->Id` weakly on sets, then
`mu(E intersection T^(-h_m)E)->mu(E)`, contrary to mixing for
`0<mu(E)<1`.  Hence genuine global rigidity is not an admissible hidden
hypothesis in the main problem.  Finite Rokhlin towers do create local
rigid-looking blocks in every aperiodic system, but their bases at height
`H` have mass at most `1/H`; Section 5.1 rules out promotion by disjoint
positive-mass scale columns or by nested long excursions over one fixed
positive-measure base.  It does not rule out every overlapping multiscale
architecture.

### 6.4 Superlacunary rows

Lemma 4.2 shows that a row supported at `N_(j+1)>=N_j^3` is invisible to
every fixed geometric return-count smoothing.  Such a row also defeats any
argument which only gives a density-one, Cesaro, local-limit, or bounded
window result.  Pairwise separation alone places no density or additive
regularity assumption on the failed configurations.

---

## 7. Exact surviving lemma and theorem-strength gap

The strongest unconditional lemma of this route is the combination of
(2.9), (2.11), and (2.13):

> For one fixed positive-measure inducing set, every arbitrary signed
> pairwise-separated physical row has a uniformly accurate finite-level
> representation as an aggregate of induced endpoint correlations whose
> return-index tuples are pairwise separated in probability.  Every term
> is conditioned on an exact, explicitly displayed return-cocycle bridge.

To finish an order descent one would need at least one of the following new
statements.

1. **Bridge removal:** a rate-free estimate, uniform over all relevant
   cocycle target values, which factorizes the selected integral (5.8) in
   total aggregate error;
2. **fixed-cell localization:** a mechanism turning a nonzero aggregate
   bridge defect into a nonzero correlation of fixed sets along one
   separated deterministic induced row;
3. **unsmoothing:** a theorem peculiar to genuine one-orbit higher
   correlations which recovers arbitrary superlacunary physical spikes
   from one fixed regenerative time change.

Statement 1 for all endpoint sets and all physical rows is a reformulation
of multiple mixing for the tower and is therefore theorem-strength.
Statement 2 is false for unrestricted triangular arrays because the cell
masses may vanish.  Statement 3 is false for unrestricted bounded scalar
arrays by Lemma 4.2.  No additional identity specific to one mixing
`Z`-orbit was found here that proves any of them.

This blocks only the induced-return family.  It does not assert that other
proof mechanisms are blocked.

---

## 8. Quantifier and circularity audit

1. All cocycles and tower coordinates are two-sided.  Negative times are
   handled by (1.2) and (2.3), and common-time normalization preserves
   labeled sets.
2. The inducing set `A` is fixed before taking the row limit in Sections 2
   and 5.  Every place where `A_m` or `p_m` would vary is explicitly marked
   as an invalid diagonal argument.
3. Level truncation is uniform in all moving times by invariance, not by a
   hidden mixing rate.
4. Random return indices separate in probability along the original full
   sequence.  This is not upgraded to deterministic separation without
   retaining the bridge selector.
5. Theorem 3.1 proves, rather than assumes, the failure of mixing transfer.
   No claim that `T_A` is mixing is used anywhere except under the explicit
   regenerative hypotheses of Theorem 4.1.
6. Theorem 4.1 treats every fixed finite order and arbitrary signed
   pairwise-separated induced rows.  Its approximation from tensor-cylinder
   functions to measurable sets has a time-uniform symmetric-difference
   bound.
7. Lemma 4.2 is labeled an abstract smoothing stress and is not presented
   as a dynamical counterexample.
8. The bridge-removal statement is not cited as standard or inferred from
   multiple mixing of the endpoints.  It is recorded as the exact
   theorem-strength gap.
