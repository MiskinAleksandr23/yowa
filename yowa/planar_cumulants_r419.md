# R-419 — Planar cumulants, ordered gaps, and the Boolean Gram boundary

## 0. Outcome

The total order on `Z` does give canonical scalar algebra.  After a correct
finite-order-type reduction, an arbitrary signed separated tuple has

```text
0=t_1(m)<t_2(m)<...<t_r(m),
g_j(m)=t_(j+1)(m)-t_j(m),
min_j g_j(m)->infinity.                              (0.1)
```

On this ordered tuple one may use classical cumulants (all set
partitions), free cumulants (noncrossing partitions), Boolean cumulants
(interval partitions), or monotone cumulants (ordered noncrossing
partitions).  At a least failed order they do not distinguish the defect:
for fixed centered bounded observables all four top cumulants equal the
top moment up to `o(1)`, while every proper cumulant tends to zero.  The
difference between the four calculi appears only after repetitions,
collisions, or products have been introduced.

There is one exact positive theorem.  If `B_n` denotes the Boolean
cumulant and the variables are real, then

```text
B_(2k)(a_1,...,a_k,b_k,...,b_1)=<v_a,v_b>,
v_a=Q M_(a_k)Q...Q M_(a_1)1,                         (0.2)
```

where `Qh=h-(int h)1`.  Thus reversed-row Boolean cumulants are a genuine
Gram kernel.  Cutting a word and applying Cauchy--Schwarz gives factors of
arities `2j` and `2(r-j)`.  Their maximum is always at least `r`, so this
positive recursion does not descend arity.  At a balanced cut it preserves
the old arity, and at an unbalanced cut one branch increases it.

No corresponding positivity holds for classical, free, or monotone
cumulants.  For one centered fair sign their fourth cumulants are,
respectively, `-2,-1,-1/2`.  More sharply, a reversed-row matrix of free
fourth cumulants can have a negative eigenvalue even under a
three-wise-independent four-sign law.

Planarity can also create a false top interaction.  If `A,B` are
independent fair signs, then

```text
R_4(A,A,B,B)=0,             R_4(A,B,A,B)=1.           (0.3)
```

The second value is the crossing pairing which the noncrossing inversion
omits.  More generally, two independent pure-top rows have zero top planar
cumulant in copy-major order and product-sized top planar cumulant in
role-major order.  Ordered sum grids can realize either combinatorial
order depending on which scale dominates.  Qualitative twofold mixing can
separate a fixed row from a sufficiently remote copy, but it gives no
uniform assurance that the required separating shift lies below the next
moving gap.  Repeating the grid therefore either stores the defect in a
disconnected interval partition or records a crossing copy partition as a
spurious planar top term; neither outcome produces a lower-order scalar.

Finally, the finite parity laws are not the only stress.  A stationary
aperiodic regenerative sign process can be made mixing of all orders,
`(r-1)`-wise independent at all distinct sites, and can have a nonzero
top cumulant on every row in any prescribed separated sequence.  The
coefficients necessarily tend to zero in the construction, as multiple
mixing requires.  This is an actual fixed one-`T`, fixed-observable
off-diagonal stress against every pointwise inequality which bounds a top
planar cumulant only by proper row cumulants.  It is not a counterexample
to multiple mixing.

Thus the order on `Z` supplies an exact interval telescope and the Boolean
Gram theorem, but no arbitrary-order upgrade from twofold mixing.  No such
upgrade is claimed here.

---

## 1. Signed rows: the quantifiers and the only legitimate sorting

Let `T` be invertible and probability preserving, and write

```text
U^n f=f o T^n,                 n in Z.                (1.1)
```

Suppose `n_1(m),...,n_r(m)` are arbitrary signed integers with

```text
delta_m=min_(i!=j)|n_i(m)-n_j(m)| -> infinity.        (1.2)
```

Eventually the entries are distinct.  There are only `r!` possible strict
orders.  On a subsequence having one fixed order `sigma`, relabel the
**pairs** `(f_i,n_i)` once and put

```text
t_j(m)=n_(sigma(j))(m)-n_(sigma(1))(m).               (1.3)
```

Then (0.1) holds and every adjacent gap is at least `delta_m`.  Common
translation invariance gives

```text
int product_i U^(n_i(m))f_i dmu
 =int product_j U^(t_j(m))f_(sigma(j)) dmu.           (1.4)
```

This accounts for every negative original time.  One must not sort the
times at each `m` while leaving the functions in their old positions:
free, Boolean, and monotone cumulants depend on the induced linear order.

The subsequence reduction is enough for ordinary convergence, not merely
for subsequential convergence.  If an arbitrary row sequence failed to
converge, it would have a bad subsequence bounded away from the desired
limit; one of its finitely many order types would give a bad fixed-order
subsequence.  Proving decay for every fixed order type therefore proves
decay on the original sequence.

Repeated times which arise later in a doubled word are different.  They
are not a separated tuple, and lower-order mixing says nothing about their
collision moments.  Choosing an order among ties can change a planar
cumulant, as (0.3) shows.

---

## 2. Four exact cumulant dictionaries

Let `I` be a finite linearly ordered label set, let `X_i` be bounded
commuting random variables, and set

```text
m_J=E product_(j in J)X_j                              (2.1)
```

with the order on every block induced from `I`.  Denote the lattice of all
partitions by `Pi(I)`, its noncrossing sublattice by `NC(I)`, and the
interval partitions by `Int(I)`.

### 2.1 Classical, free, and Boolean inversion

The classical cumulants `C_J`, free cumulants `R_J`, and Boolean cumulants
`B_J` are defined exactly by

```text
m_I=sum_(pi in Pi(I)) product_(V in pi) C_V,
m_I=sum_(pi in NC(I)) product_(V in pi) R_V,
m_I=sum_(pi in Int(I)) product_(V in pi) B_V.         (2.2)
```

Consequently

```text
C_I=sum_(pi in Pi(I)) mu_Pi(pi,1_I) product_(V in pi)m_V,
R_I=sum_(pi in NC(I)) mu_NC(pi,1_I) product_(V in pi)m_V,
B_I=sum_(pi in Int(I))(-1)^(|pi|-1)product_(V in pi)m_V.
                                                               (2.3)
```

For `Pi(I)`, `mu_Pi(pi,1_I)=(-1)^(|pi|-1)(|pi|-1)!`.
Thus the interval cumulant is precisely the Boolean cumulant; there is no
second scalar interval notion hidden in the order.

### 2.2 The monotone convention

For `pi in NC(I)`, partially order its blocks by nesting, with an inner
block required to precede an outer block.  Let `e(pi)` be the number of
linear orders of the blocks extending this partial order.  The standard
monotone cumulants `H_J` are the triangular family determined by

```text
m_I=sum_(pi in NC(I)) [e(pi)/|pi|!]
                         product_(V in pi)H_V.        (2.4)
```

The coefficient is equivalently the reciprocal nesting-tree factorial.
Writing (2.4) fixes the convention completely; reversing the monotone
orientation produces the analogous reversed formulas.

At order three the four formulas are

```text
m_123=C_123+C_12C_3+C_13C_2+C_23C_1+C_1C_2C_3,

m_123=R_123+R_12R_3+R_13R_2+R_23R_1+R_1R_2R_3,

m_123=B_123+B_12B_3+B_1B_23+B_1B_2B_3,

m_123=H_123+H_12H_3+H_1H_23+(1/2)H_13H_2
                    +H_1H_2H_3.                     (2.5)
```

The crossing/noncrossing distinction first appears at order four.

### 2.3 Centering is a reduction, not an internal Boolean invariance

Classical and free cumulants of order at least two vanish when one
argument is constant and hence are unchanged by adding constants to their
arguments.  Boolean and monotone cumulants do not have this internal-unit
property.  For example,

```text
B_3(X,1,Z)=Cov(X,Z),
H_3(X,1,Z)=(1/2)Cov(X,Z).                            (2.6)
```

Accordingly, below we first replace the orbit observables by their fixed
centered parts and then take all four cumulants of that centered tuple.  We
do not identify those Boolean or monotone cumulants with cumulants of the
uncentered tuple.

---

## 3. At a least failed order every top calculus is the same

Assume `T` mixes at every order below `r`, and let
`f_1,...,f_r` be fixed centered real contractions.  For an ordered row as
in (0.1), write

```text
X_j(m)=U^(t_j(m))f_j,
epsilon_m=max_(empty!=J proper subset [r])
                    |E product_(j in J)X_j(m)|.       (3.1)
```

There are finitely many proper subsets, and lower-order mixing gives

```text
epsilon_m->0.                                         (3.2)
```

The same statement is uniform over all tuples for these fixed functions
whose minimum gap is at least `D`: otherwise selecting one violating tuple
for each increasing `D` would contradict the sequential definition of
lower-order mixing.  It is not uniform over moving block products.

### Theorem 3.1 (quantified pure-top collapse)

For every fixed `r` there are finite constants
`K_r^C,K_r^R,K_r^B,K_r^H` such that, whenever
`0<=epsilon_m<=1`,

```text
|C_[r](m)-m_[r](m)| <=K_r^C epsilon_m^2,
|R_[r](m)-m_[r](m)| <=K_r^R epsilon_m^2,
|B_[r](m)-m_[r](m)| <=K_r^B epsilon_m^2,
|H_[r](m)-m_[r](m)| <=K_r^H epsilon_m^2.             (3.3)
```

Every proper cumulant of each convention tends to zero.  In particular,
a least-order nonzero centered moment is the same asymptotic nonzero top
cumulant in all four calculi.

#### Proof

In each sum (2.3), the one-block term is `m_[r]`.  Every other partition
has at least two proper blocks.  Each block moment is bounded by
`epsilon_m`, so its product is at most `epsilon_m^2`.  Summing the finitely
many absolute Moebius coefficients proves the first three inequalities.
For example one may take

```text
K_r^C=sum_(pi in Pi(r), |pi|>=2)(|pi|-1)!,
K_r^R=sum_(pi in NC(r), |pi|>=2)|mu_NC(pi,1)|,
K_r^B=2^(r-1)-1.                                     (3.4)
```

For monotone cumulants, induct on the size of a block in (2.4).  A
singleton cumulant is zero.  Every proper cumulant of size at least two is
`O_r(epsilon_m)`, and every non-one-block term for the top cumulant is a
product of at least two such proper cumulants.  The finite weighted sum is
`O_r(epsilon_m^2)`.  The same induction on every proper label set proves
the last assertion.  QED.

If a limiting row law has product proper marginals, the conclusion is
exact rather than asymptotic:

```text
C_[r]=R_[r]=B_[r]=H_[r]=m_[r],
C_J=R_J=B_J=H_J=0       (empty!=J proper subset [r]). (3.5)
```

Thus changing the partition lattice names the pure top defect but does not
remove it.

---

## 4. Order four: exact differences and failed positivity

For four centered variables put `c_ij=E X_iX_j`.  Directly from the four
partition formulas,

```text
C_1234=m_1234-c_12c_34-c_13c_24-c_14c_23,
R_1234=m_1234-c_12c_34-c_14c_23,
B_1234=m_1234-c_12c_34,
H_1234=m_1234-c_12c_34-(1/2)c_14c_23.                (4.1)
```

In particular, relative to the interval cut `12|34`,

```text
B_4=Cov(X_1X_2,X_3X_4),
R_4=B_4-c_14c_23,
H_4=B_4-(1/2)c_14c_23,
C_4=B_4-c_13c_24-c_14c_23.                           (4.2)
```

These formulas isolate exactly what planarity omits.  They also settle
the proposed positivity question.

### Proposition 4.1 (no free or monotone cumulant Gram positivity)

Let `e` be a centered fair sign.  Then

```text
C_4(e,e,e,e)=-2,
R_4(e,e,e,e)=-1,
H_4(e,e,e,e)=-1/2,
B_4(e,e,e,e)=0.                                      (4.3)
```

Hence a universal PSD representation for doubled classical, free, or
monotone cumulants is impossible.

There is a matrix version in the exact reversed-row orientation.  Let
`(X_1,X_2,X_3,X_4)` be uniform on the eight sign vectors satisfying

```text
X_1X_2X_3X_4=-1.                                    (4.4)
```

Every proper marginal is fair product.  Put
`a=(X_1,X_2)` and `b=(X_4,X_3)`, and form the kernel whose `(p,q)` entry is
the fourth cumulant of `p` followed by the reverse of `q`.  Then

```text
K_C=K_R=[[0,-1],[-1,0]],
K_H=[[1/2,-1],[-1,1/2]],
K_B=[[1,-1],[-1,1]].                                  (4.5)
```

The classical and free matrices have eigenvalue `-1`, the monotone matrix
has eigenvalue `-1/2`, while the Boolean matrix is PSD.  Thus the absence
of a free Gram theorem is not merely the negative diagonal in (4.3).

### Proposition 4.2 (crossing contractions become free top cumulants)

If `A,B` are independent fair signs, then

```text
R_4(A,A,B,B)=0,
R_4(A,B,A,B)=1,
B_4(A,B,A,B)=H_4(A,B,A,B)=1,
C_4(A,B,A,B)=0.                                      (4.6)
```

The unique nonzero proper contraction in the alternating word is the
crossing partition `{1,3}|{2,4}`.  Classical inversion subtracts it;
noncrossing and interval inversion cannot see it.  Thus a positive doubled
free cumulant can be entirely classically disconnected energy.

For comparison, the reverse word gives

```text
R_4(A,B,B,A)=0,       H_4(A,B,B,A)=1/2,
B_4(A,B,B,A)=1,       C_4(A,B,B,A)=0.                (4.7)
```

The same commuting multiset therefore produces different planar top
coefficients under adjacent, alternating, and nested orders.  The temporal
order cannot be discarded after a sum-grid composition.

---

## 5. The exact Boolean Gram theorem

Let `P h=(int h dmu)1`, `Q=I-P`, and let `M_a` denote multiplication by
`a`.  Expanding each gap in the interval-partition recursion, or simply
inducting on (2.2), gives the operator formula

```text
B_n(a_1,...,a_n)
 =<1,M_(a_1)Q M_(a_2)Q...Q M_(a_n)1>.               (5.1)
```

This formula holds without centering.

### Theorem 5.1 (reversed-row Boolean Gram kernel)

For a complex row `a=(a_1,...,a_k)` set

```text
v_a=Q M_(a_k)Q...Q M_(a_1)1.                         (5.2)
```

With the convention `<xi,eta>=int conjugate(xi)eta dmu`,

```text
B_(2k)(conjugate(a_1),...,conjugate(a_k),
       b_k,...,b_1)=<v_a,v_b>.                       (5.3)
```

For real variables this is (0.2).  Consequently every finite matrix of
these reversed-row Boolean cumulants is PSD.

#### Proof

The adjoints of `Q` and `M_a` are `Q` and `M_(conjugate a)`.  Move the
left word in `<v_a,v_b>` across the inner product and use `Q^2=Q`; the
result is exactly the word in (5.1).  QED.

Cutting a real word after `j` and applying Cauchy--Schwarz to (5.1) yields

```text
|B_n(a_1,...,a_n)|^2
 <= B_(2j)(a_1,...,a_j,a_j,...,a_1)
    B_(2(n-j))(a_n,...,a_(j+1),a_(j+1),...,a_n).     (5.4)
```

Both factors are nonnegative.  This is the precise positive
largest-gap inequality; no analogous assertion is made for the other
three cumulants.

### Corollary 5.2 (the arity ledger cannot descend)

At a cut of an `n`-letter word the two arities in (5.4) are

```text
2j,             2(n-j).                              (5.5)
```

For every `1<=j<n`,

```text
max{2j,2(n-j)}>=n,                                   (5.6)
```

with equality only at a balanced cut.  Hence repeated use of (5.4) always
has a branch whose arity never falls below the starting arity.  At `n=3`
the factors have orders `2` and `4`; at the middle cut of `n=4` both have
order `4`.  Boolean positivity therefore supplies no induction from all
orders below `n`.

For a pure parity row of signs with top coefficient `rho`, all proper
interval products are centered.  Formula (5.2) gives

```text
v_(X_1,...,X_r)=product_i X_i-rho,
B_(2r)(X_1,...,X_r,X_r,...,X_1)=1-rho^2.             (5.7)
```

Across any proper cut, each factor in (5.4) is `1`, while the left side is
`rho^2`.  Hard parity saturates the inequality.  The Gram norm is a
boundary residual, not a forced proper scalar cumulant.

---

## 6. The largest physical gap does not make mixing uniform

For an ordered row choose a largest adjacent gap, passing to a subsequence
so its index `j` is fixed.  Put

```text
G_m=t_(j+1)(m)-t_j(m),
A_m=product_(i<=j)U^(t_i(m)-t_j(m))f_i,
D_m=product_(i>j)U^(t_i(m)-t_(j+1)(m))f_i.           (6.1)
```

Then the top moment has the exact two-block form

```text
E product_i U^(t_i(m))f_i = E[A_m U^(G_m)D_m].       (6.2)
```

Both `A_m` and `D_m` have norm bounded independently of `m`, and their
means tend to zero under the proper-order hypotheses.  They are not fixed
observables: their internal spans and measurable complexity move with the
row.  Twofold mixing asserts decay of

```text
E[A U^nD]-EA ED                                      (6.3)
```

for each fixed pair `A,D`; it is not uniform over `A_m,D_m`.

Uniformity over the whole centered unit ball is impossible for every
nontrivial invertible system.  On `L^2_0`, choose a fixed unit vector `h`
and the moving vector `D_n=U^(-n)h`; then

```text
<h,U^nD_n>=1.                                        (6.4)
```

Equivalently, the operator norm of `U^n` on `L^2_0` is always one.  The
special product form in (6.1) might conceivably be more rigid, but at
`r=3` the assertion that it prevents (6.4) is exactly threefold mixing:

```text
E[f_1 U^g f_2 U^(g+h)f_3]->0
```

uniformly as `min(g,h)->infinity`.  Naming `g` or `h` the largest gap has
not lowered this theorem strength.

The Boolean inequality (5.4) is valid at the largest cut, but one of its
two doubled factors has arity at least `r` and contains repeated or
reflected variables.  Such a factor is not a proper separated subtuple to
which the induction hypothesis applies.

---

## 7. Ordered two-scale sum grids

The simplest grid already shows both possible planar outcomes.  Let

```text
A={a_1<...<a_r},       d(A)=min_i(a_(i+1)-a_i),
L(A)=a_r-a_1,          H={0,h}.                      (7.1)
```

If `h>L(A)`, the sums `A+H` are ordered copy-major:

```text
a_1,...,a_r,h+a_1,...,h+a_r.                         (7.2)
```

If `0<h<d(A)`, they are ordered role-major:

```text
a_1,a_1+h,a_2,a_2+h,...,a_r,a_r+h.                  (7.3)
```

Take two independent sign rows `X=(X_1,...,X_r)` and
`Y=(Y_1,...,Y_r)`, each with product proper marginals and top moments
`rho` and `sigma`.  In copy-major order the partition

```text
{all X positions}|{all Y positions}                 (7.4)
```

is an interval partition.  Independence and the moment formulas give

```text
C_(2r)=R_(2r)=B_(2r)=H_(2r)=0.                       (7.5)
```

In role-major order, (7.4) is a crossing partition when `r>=2`.  A block
moment is nonzero only when that block contains a complete copy.  Hence no
nontrivial noncrossing or interval partition contributes, and

```text
B_(2r)=R_(2r)=H_(2r)=rho sigma,
C_(2r)=0.                                            (7.6)
```

This proves exactly that the planar top term in role-major order can be a
disconnected product of old top interactions.

There is also an exact dynamical limitation.  For a fixed finite row word

```text
F_A=product_i U^(a_i)f_i,                            (7.7)
```

twofold mixing lets one choose `h` sufficiently large that

```text
E[F_A U^hF_A]=(E F_A)^2+o(1).                        (7.8)
```

If `A=A_m` moves, the required threshold for `h` depends on the moving
function `F_(A_m)`.  One can always choose `h_m>L(A_m)` after fixing the
row, producing copy-major order.  One cannot infer that a suitable mixing
shift exists in the constrained window

```text
1<<h_m<d(A_m)                                        (7.9)
```

needed for role-major order.  That inference is precisely a uniform
mixing estimate over the moving row words.

Iterating (7.8) at successively larger outer scales produces moments close
to `rho^(2^d)`.  In copy-major order this value is carried by a product of
`2^d` old interval cumulants; the new top planar cumulant is zero.  If
`|rho|<1`, the product attenuates.  In role-major abstract order it may be
recorded as a crossing planar top term, but it still has arity
`2^d r` and is classically disconnected.  Neither repeated composition
deletes a role or produces a fixed lower-order orbit correlation.

---

## 8. Exact counterstresses

### 8.1 Pure-top laws

For `r>=3` and `|rho|<=1`, put

```text
nu_rho(x_1,...,x_r)=2^(-r)(1+rho product_i x_i).     (8.1)
```

Every proper marginal is fair product and

```text
C_[r]=R_[r]=B_[r]=H_[r]=rho,                         (8.2)
```

while every nonempty proper cumulant in all four conventions is zero.
Thus no universal inequality

```text
|K_[r]|<=F((K_J)_(empty!=J proper subset [r])),
F(0)=0,                                              (8.3)
```

can hold for any one of the four cumulants.  This is an abstract
probability-law obstruction.  By itself it says nothing about whether the
same law can occur on infinitely many escaping rows of fixed observables
under one mixing transformation.

### 8.2 Exact one-orbit rows with constant defect, but no mixing

The origin requirement is not vacuous.  On `Z/12Z` with the rotation
`Tu=u+1`, let a sign `f` have the cyclic word

```text
(-,-,-,-,-,+,+,+,-,+,+,+).                          (8.4)
```

Then `(f(u),f(u+4),f(u+8))` is uniform on the four odd-parity triples.
Consequently the integer rows

```text
(0,12k+4,24k+8)                                     (8.5)
```

have adjacent gaps tending to infinity, every pair is independent, and
every top third cumulant equals `-1`.

Likewise, on `Z/8Z` the word

```text
(-,-,-,+,-,+,+,+)                                   (8.6)
```

has `(f(u),f(u+2),f(u+4),f(u+6))` uniform on all eight odd-parity
quadruples.  The rows

```text
(0,8k+2,16k+4,24k+6)                                (8.7)
```

have product proper marginals and top fourth cumulant `-1`.

These are exact separated rows of powers of one transformation, not
generic lane laws.  The rotations have a finite cyclic factor and are not
weakly mixing.  Their product with a Bernoulli shift is still not mixing.
Thus (8.4)--(8.7) verify orbit provenance but do not challenge a theorem
assuming twofold mixing.

### 8.3 A fixed mixing regenerative process with infinitely many soft rows

The following stress retains both a fixed mixing transformation and a
fixed observable, at the necessary cost that its coefficients tend to
zero.

#### Theorem 8.1 (stationary hyperedge-renewal stress)

Fix `r>=3` and any pairwise distinct normalized shapes

```text
S_m={0=s_(m,1)<...<s_(m,r)=b_m},
min_(i<j)|s_(m,i)-s_(m,j)|->infinity.                (8.8)
```

There is a stationary mixing sign process `(X_n)_(n in Z)` such that:

1. every set of fewer than `r` distinct coordinates is iid fair;
2. for every `m`,

   ```text
   E product_(s in S_m)X_s=a_m !=0;                  (8.9)
   ```

3. the law on the row `S_m` is exactly `nu_(a_m)`, and hence all four top
   cumulants equal `a_m` while all proper row cumulants are zero;
4. `a_m->0`.

The shift of this one process is mixing of all orders.

#### Construction and proof

Put `L_m=b_m+1`.  Choose positive probabilities `q_m` so rapidly decreasing
that

```text
sum_(m>=1)q_m<1,
sum_(m>=1)q_m exp(L_m)<infinity,                     (8.10)
```

and put `q_0=1-sum_m q_m`, `L_0=1`.  Concatenate iid blocks whose type is
`m` with probability `q_m` and whose length is `L_m`, and take the
stationary two-sided version of this renewal process.  Its mean block
length is

```text
bar L=sum_(m>=0)q_mL_m<infinity.                     (8.11)
```

A type-`m` block beginning at `c` carries the `r`-edge `c+S_m`.  These
edges are disjoint because each lies inside its own block.  Conditional on
the block tiling, independently put a noisy-parity law of any fixed
coefficient `theta_m !=0` on each type-`m` edge and put independent fair
signs on all unused sites.  This defines a stationary marked regenerative
process.

The support of the renewal lengths has gcd one because `L_0=1`; (8.10)
gives an exponential residual-life tail.  The elementary aperiodic renewal
coupling therefore couples the future after a remote renewal to an
independent stationary future with error tending to zero.  Hence the full
marked process is absolutely regular, in particular mixing.  A mixing
regenerative process is mixing of every finite order by cutting between
successive ordered observation windows.  Its sign-coordinate factor has
the same property.

The stationary intensity of type-`m` block starts is `q_m/bar L`.  Since
all shapes are normalized and distinct, the set `S_m` is a complete edge
exactly when zero is a type-`m` block start.  If it is not a complete edge,
its intersection with each edge is proper.  Conditional proper edge
marginals and unused signs are product fair, so its full product has mean
zero.  Therefore

```text
a_m=theta_m q_m/bar L.                                (8.12)
```

The same conditional argument shows that every set of fewer than `r`
coordinates is iid fair.  All its nonconstant proper Walsh moments vanish,
and the only nonzero Walsh coefficient on `S_m` is (8.12); its row law is
exactly (8.1).  Finally `q_m->0`, so `a_m->0`.  QED.

Theorem 8.1 refutes a same-row algebraic implication from vanishing proper
cumulants to a vanishing top cumulant even for actual separated rows of a
fixed all-orders-mixing process.  It does not refute ordinary multiple
mixing: its top coefficients do tend to zero.  A hypothetical proof must
use cross-row fixed-process consistency strongly enough to prove that
decay, not a pointwise planar inequality.

---

## 9. Quantifier audit and exact frontier

The verified implications are

```text
least failed order
  => one fixed temporal order on a bad subsequence
  => all proper moments and all proper planar cumulants vanish
  => C_[r],R_[r],B_[r],H_[r] all equal the top moment up to o(1);

ordered interval inversion
  => exact Boolean operator word
  => reversed-row Boolean Gram positivity
  => doubled arities 2j and 2(r-j), with one >=r;

ordered sum-grid composition
  => copy-major disconnection or role-major crossing signal
  -/-> a proper fixed orbit cumulant.
```

The following inferences are false without additional input:

```text
pairwise or (r-1)-wise independence -/-> zero planar top cumulant,
positive doubled free cumulant       -/-> connected dependence,
largest numerical gap               -/-> uniform two-block mixing,
repeated Boolean Cauchy--Schwarz     -/-> strictly smaller arities,
pointwise fixed-row mixing thresholds-/-> a role-major moving grid.
```

Every use of lower-order mixing above concerns a fixed finite list of
observables and the actual separated tuple.  The regenerative stress has
one fixed transformation and one fixed coordinate observable; its
nonzero coefficients decay.  The cyclic stresses have constant
coefficients but fail mixing.  No model here has both a fixed mixing
transformation and a nondecaying top coefficient on an escaping row, and
no proof excluding such a coefficient from twofold mixing has been found.

Accordingly, the total order on `Z` yields a rigorous planar bookkeeping
and one exact Boolean positivity theorem, but it does not close the
arbitrary-tuple/all-order quantifier.  No solution of the Rokhlin multiple
mixing problem is asserted.
