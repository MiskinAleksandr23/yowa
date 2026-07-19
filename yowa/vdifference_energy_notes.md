# R-080: origin-sensitive van der Corput and the cluster-energy barrier

## 0. Outcome

Let `r>=3` be a least failed mixing order and put `s=r-1`.  After a
common translation of the times, centering the witnesses, and passing to a
subsequence, there are bounded centered functions `f_0,...,f_s`, normalized
offsets

```text
d_0(m)=0,       min_(i!=j)|d_i(m)-d_j(m)| -> infinity,
```

and a nonzero limit

```text
c_m=int f_0 product_(i=1)^s U^(d_i(m))f_i dmu -> c!=0.       (0.1)
```

Writing

```text
F_m=product_(i=1)^s U^(d_i(m))f_i,
```

one may arrange `F_m -> F` weakly in `L^2`, where `F!=0`.  The strongest
selection statement re-audited here is the following.  One can thin the
same bad rows so that

```text
<F_j,F_k> -> ||F||_2^2>0              as min(j,k)->infinity, j!=k,       (0.2)
```

while **every one of the `2s` times occurring in this inner product is
pairwise separated**.  Thus nonzero Hilbert energy does not force any
cross-row collision.  It can always be placed on a genuinely separated
`2r-2`-point correlation.

There are three further exact conclusions.

1. Every cross-row bounded-collision pattern is a partial matching.  If it
   has `q` matched pairs, its cluster count is exactly `2s-q`.  Lower-order
   mixing reaches the resulting Gram correlation only for a perfect
   matching `q=s`; positivity at shift zero supplies no energy at the
   row-dependent shift needed to create such a matching.
2. For every split with the anchor on a block containing at least one other
   role, (0.1) is a persistent diagonal duality between **two weakly null**
   bounded sequences, in every reflexive `L^p`/`L^(p')` pair.  Banach--Saks,
   random signs, conditional expectations, and uniform convexity do not
   contradict such a diagonal duality.
3. An iterated multiplicative/Gowers derivative either has `2^q s`
   collision-free clusters on the original space, or is an order-`r`
   correlation on a `2^q`-fold product system with increment-dependent
   observables.  It never becomes an order `<r` correlation merely by
   differencing.

The exact type mismatch is visible without operator notation.  The oriented
two-step joining composition adds two configuration vectors coordinatewise,
so the two moving factors for each role land in one base coordinate.  Its
correlation is

```text
C(g+d(j)+d(k)).                                             (0.3)
```

The Gram norm uses two separate copies of every nonanchor role:

```text
<F_j,F_k>
 =int product_i U^(d_i(j)) conjugate(f_i)
              product_i U^(d_i(k)) f_i dmu.                (0.4)
```

Equations (0.3) and (0.4) have respectively `r` and `2r-2` orbit sites and
are not related by polarization.

A sparse noisy-parity hyperstar constructed below is an exact adversarial
model.  It uses literal variables `X_n` at integer-labelled sites, has
product laws for every set of at most `r-1` sites, has (0.1), (0.2), and in
fact

```text
C(d(m))=rho!=0,
C(g+d(j)+d(k))=0
```

for every fixed `g` and all sufficiently large `j,k`.  It deliberately is
not stationary under translation of the integer labels.  At the perfect
parity endpoint, imposing that missing stationarity creates a finite-state
one-dimensional recurrence and is incompatible with a nontrivial mixing
process.  For a soft defect `0<|rho|<1`, no analogous rate-free stationary
cycle inequality has been obtained.

Consequently the surviving lemma is an **energy amplification without order
reduction**.  A successful reopening must prove a stationary, fixed-orbit
identity which transfers zero-shift Gram energy to a fully matched alignment
or to a subcritical cluster configuration.  Such an identity would rule out
a least failed order and is theorem-strength; it is not a Hilbert-space van
der Corput lemma.

## 1. Least-order normalization and weak coalition limits

Let `U f=f o T`.  Suppose that `T` is mixing of every order less than `r`
and that order `r` fails.  Expanding indicator witnesses around their means
shows that, after a subsequence, there are real `f_i in L^infinity(mu)` with

```text
int f_i dmu=0,
```

for which (0.1) holds.  Indeed, every term in the centered expansion which
uses a proper subset of the roles tends to zero by the corresponding lower
mixing order.  A common time translation puts one selected anchor at zero.
Passing through one of finitely many role permutations handles tuples whose
linear ordering changes with `m`; no positivity of the times is used.

For any anchor `a`, set

```text
d_i^(a)(m)=n_i(m)-n_a(m),
F_m^(a)=product_(i!=a) U^(d_i^(a)(m))f_i.                (1.1)
```

We generally take `a=0` and omit the superscript.

### Lemma 1.1 (coalition threshold)

After a subsequence, `F_m -> F` weakly in `L^2`, and

```text
<f_0,F>=c,
int F dmu=0,
||F||_2>=|c|/||f_0||_2>0,                               (1.2)

||F_m||_2^2 -> product_(i=1)^s ||f_i||_2^2.             (1.3)
```

For every proper nonempty `I subsetneq {1,...,s}`,

```text
product_(i in I) U^(d_i(m))f_i ->0 weakly in L^p         (1.4)
```

for every fixed `1<p<infinity`.

**Proof.**  The `F_m` are uniformly bounded, so take a weak `L^2` cluster.
Equation (0.1) gives the first part of (1.2).  Order-`s` mixing gives
`int F_m -> product_i int f_i=0`, and also gives (1.3) after replacing
`f_i` by `|f_i|^2`.

For (1.4), test first against bounded `h`.  The fixed test at time zero and
the `|I|<=s-1` remote sites form at most `|I|+1<=s` separated clusters.
Lower-order mixing factors the integral, and a centered factor makes the
limit zero.  Uniform `L^infinity` bounds and density of bounded functions in
`L^(p')` extend this to weak `L^p` convergence.  QED.

This lemma identifies the exact threshold.  Every proper coalition is weakly
null.  Only the full `s`-site coalition can leave a nonzero weak shadow at
the anchor.

## 2. Coherent Gram energy on collision-free rows

The ordinary Schur-complement estimate gives a positive average of the
inner products `<F_j,F_k>`.  Weak convergence gives a more sharply
quantified collision-free extraction.

### Lemma 2.1 (collision-free coherent energy extraction)

Assume `F_m -> F` weakly in `L^2`, with the offsets in (0.1).  There is a
strictly increasing sequence `m_k` such that, on writing `G_k=F_(m_k)` and
`e_i(k)=d_i(m_k)`, the following hold.

For all `k>l`,

```text
min_(1<=i,j<=s)|e_i(k)-e_j(l)| >= k,                    (2.1)
```

and, for a prescribed summable positive sequence `epsilon_l ->0`,

```text
|<G_l,G_k>-||F||_2^2| <=2 epsilon_l.                    (2.2)
```

After increasing `m_k` if necessary, the within-row separation is at least
`k` as well.  Hence the `2s` times in the exact formula

```text
<G_l,G_k>
 =int product_(i=1)^s U^(e_i(l))conjugate(f_i)
              product_(i=1)^s U^(e_i(k))f_i dmu         (2.3)
```

are pairwise separated as `min(k,l)->infinity`, whereas (2.3) tends to the
positive number `||F||_2^2`.

**Proof.**  Since `F_m ->F` weakly,

```text
<F_m,F> -> ||F||_2^2.                                   (2.4)
```

Choose `m_l` far enough that the error in (2.4) is below `epsilon_l`.
Once `m_1,...,m_(k-1)` are fixed, weak convergence permits `m_k` to be
chosen so that

```text
|<F_(m_l),F_(m_k)>-<F_(m_l),F>|<epsilon_l
```

for every `l<k`.  There are only finitely many tests at stage `k`.
Moreover, each `|d_i(m)|->infinity`, so the new `m_k` may simultaneously be
chosen with every `d_i(m_k)` at distance at least `k` from the finitely many
old offsets.  Original within-row separation supplies the last condition.
The triangle inequality proves (2.2), and (2.3) is the definition of the
Gram inner product.  QED.

Thus a proposal that first proves nonzero Gram energy and then tries to
deduce that two rows must have many close sites has the implication
backwards: the energy itself survives after all cross collisions have been
removed.

### Corollary 2.2 (Banach--Saks ledger)

There is a further subsequence for which

```text
||(1/N)sum_(k=1)^N G_k-F||_2 ->0,                        (2.5)

(1/N^2)sum_(j,k<=N)<G_j,G_k> ->||F||_2^2.               (2.6)
```

If `||G_k||_2<=M`, a positive proportion (depending only on
`||F||_2/M`) of the ordered off-diagonal pairs have real inner product at
least `||F||_2^2/2` for all large `N`.

**Proof.**  The Hilbert Banach--Saks theorem gives (2.5), and expanding its
square gives (2.6).  The diagonal contributes only `O(1/N)`.  Comparing the
average with the upper bound `M^2` proves the positive-proportion statement.
Lemma 2.1 is stronger for the selected sequence: every sufficiently late
off-diagonal pair has the same limiting common energy.  QED.

## 3. Exact collision taxonomy for pair differences

Consider arbitrary index pairs `(p_k,q_k)` with
`min(p_k,q_k)->infinity`, and the two normalized rows

```text
{d_1(p_k),...,d_s(p_k)},
{d_1(q_k),...,d_s(q_k)}.                                (3.1)
```

After a subsequence, each of the finitely many cross differences is either
eventually a fixed integer or tends to infinity in modulus.

### Lemma 3.1 (bounded collisions form a matching)

The pairs `(i,j)` for which

```text
d_i(p_k)-d_j(q_k)=c_(ij)                                (3.2)
```

eventually form a partial matching between the two role sets.  If there are
`q` such pairs, the union in the Gram correlation has exactly

```text
2s-q                                                       (3.3)
```

separated clusters.

If `q=s`, lower-order mixing evaluates the limit as a product of fixed-lag
two-function integrals,

```text
lim_k <F_(p_k),F_(q_k)>
 =product_((i,j) in M) int U^(c_(ij))conjugate(f_i) f_j dmu,   (3.4)
```

up to the harmless sign convention in (3.2).  If `q<s`, the cluster count
in (3.3) is at least `s+1=r`, and mixing through order `s` gives no value.

**Proof.**  One site in the first row cannot stay a bounded distance from
two sites in the second row: subtracting the two bounded differences would
make two within-row sites remain a bounded distance apart, contrary to
separation.  The same holds with the rows reversed, proving the matching
claim.  Merging each matched pair proves (3.3).  For a perfect matching the
`s` merged clusters separate, and order-`s` mixing gives (3.4).  QED.

A row-dependent global translation can manufacture one match, for example
by replacing `F_(q_k)` with `U^(d_i(p_k)-d_j(q_k))F_(q_k)`.  The known
energy is `<F_p,F_q>` at translation zero.  There is no inequality that
transfers it to this moving translation.  Positive-definite coefficients
may equal one at zero and vanish at every nonzero integer.

Lemma 2.1 is the decisive quantifier audit: even after retaining the full
common energy, one may impose `q=0` in Lemma 3.1.  Therefore a collision
pigeonhole principle cannot be extracted from van der Corput.

## 4. Asymmetric `L^p` groupings

Choose a nontrivial role split `I disjoint_union J={0,...,s}` with
`0 in I`, `2<=|I|<=r-1`, and `J!=empty`.  Put

```text
A_m=f_0 product_(i in I\{0}) U^(d_i(m))f_i,
B_m=product_(j in J) U^(d_j(m))f_j.                     (4.1)
```

Then

```text
int A_m B_m dmu ->c.                                    (4.2)
```

### Lemma 4.1 (badness as weak-null diagonal duality)

For every conjugate pair `1<p,p'<infinity`, after viewing the bilinear
pairing in the usual complex-conjugate convention,

```text
A_m ->0 weakly in L^p,
B_m ->0 weakly in L^(p'),                               (4.3)
```

while (4.2) remains nonzero.

**Proof.**  Test `A_m` against a bounded function.  The test and `f_0`
form one fixed block, and the `|I|-1` remote centered factors are singleton
clusters.  There are `|I|<=r-1` clusters, so lower-order mixing gives zero.
For `B_m`, the bounded test is a fixed cluster beside `|J|<=r-2` remote
centered factors, again at most `r-1` clusters.  Uniform boundedness and
density give (4.3) in every finite `L^p`.  QED.

This formulation is already sharp at `r=3`: take `I={0,1}` and `J={2}`.
Both sequences are weakly null even though their matched diagonal pairing
does not vanish.

Banach--Saks gives subsequences whose ordinary averages converge strongly
to zero, but the diagonal contribution to the pairing of those averages is
only `N/N^2`.  Random signs retain the diagonal only at square-root scale:

```text
E_epsilon int [N^(-1/2)sum_m epsilon_m A_m]
                  [N^(-1/2)sum_m epsilon_m B_m] dmu
 =N^(-1)sum_m int A_mB_m dmu ->c.                       (4.4)
```

At that scale neither randomized norm tends to zero.  For `p=2`, its mean
square is exactly the average of the individual squared norms.  In general
the Khintchine square-function bounds give the same obstruction.

The abstract model `A_m=B_m=R_m`, with independent Rademacher functions
`R_m`, has both sequences weakly null and diagonal pairing one.  Hence no
uniform convexity, Mazur, random-sign, or reflexive-duality principle can
remove the diagonal.  The one-orbit multiplication pattern, not the Banach
geometry, would have to supply the missing extra identity.

## 5. Repeated differencing and Gowers-style derivatives

There are two ways to write a multiplicative derivative, and neither lowers
the mixing order.

### 5.1 Differencing the moving products

An index derivative such as

```text
D_h F_m=conjugate(F_m)F_(m+h)                           (5.1)
```

contains two complete `s`-site rows.  A `q`-fold derivative contains
`2^q s` sites before collisions.  By the same recursion as Lemma 2.1, any
preassigned finite number of retained rows can be chosen so that every
site from a different row is separated from every other site.  Thus the
generic cluster count of the `q`-cube is exactly

```text
2^q s.                                                   (5.2)
```

The index relation `m+omega dot h` has no dynamical relation to the time
vector `d(m+omega dot h)`.  Arbitrary separated tuples may be thinned so
that it creates no time collision at all.

Repeated Cauchy--Schwarz therefore expands the first uncontrolled order.
Forcing repeated indices creates factors such as `|F_m|^2`; those are Gram
contractions, not coordinatewise addition of the original configuration
vectors.

### 5.2 Differencing the scalar configuration correlation

Let

```text
C(x)=int f_0 product_(i=1)^s U^(x_i)f_i dmu,
x in Z^s.                                                (5.3)
```

For fixed `h in Z^s`,

```text
C(x+h)conjugate(C(x))                                   (5.4)
```

is an order-`r` correlation for `T x T`: at role `i`, use the fixed product
observable `U^(h_i)f_i tensor conjugate(f_i)` (with the corresponding
anchor convention).  A `q`-fold scalar derivative is similarly an
order-`r` correlation for `T^(x 2^q)`.  Products inherit all already known
lower mixing orders, but the arity remains exactly `r`.

If the increment `h` moves with the bad tuple, the role observables in this
product representation move as well.  Applying qualitative mixing to them
would be an impermissible uniformity assertion.  Thus the two presentations
of a derivative give either many clusters on `X` or the same forbidden
number of clusters on a product system.

### 5.3 Conditional expectations and energy increments

Weak convergence and Mazur's lemma provide finite convex combinations of
the `F_m` converging strongly to `F`.  The support size and the largest time
used by those combinations grow with the approximation.  Translating one
fixed combination far away is controlled by mixing, but comparing it with
later moving rows again produces the `2s`-cluster correlation (2.3).

Likewise, projecting onto the sigma-algebra generated by the first `N`
coalitions is an increasing, moving decoder.  Lower-order mixing controls
each fixed proper subcoalition but gives no bound uniform in `N`.  The
hyperstar in Section 7 makes this failure exact: averages of noisy row
parities converge strongly to the latent anchor, although every proper row
marginal is product.

## 6. Oriented composition is not a Gram square

The distinction can be written entirely with indicator functions.  For
`x=(x_1,...,x_s)`, define `C(x)` by (5.3).  The group action on an
off-diagonal joining satisfies

```text
R_x R_y Delta=R_(x+y)Delta.                              (6.1)
```

At a least failed order, the pure-joining lemma evaluates every fixed
translate of the ordered two-step limit as

```text
lim_j lim_k [C(g+d(j)+d(k))-product_i int f_i]=0.        (6.2)
```

In (6.2), the `j` and `k` increments in role `i` add before evaluation;
they occupy the single time `g_i+d_i(j)+d_i(k)`.

By contrast, weak convergence of the coalition products gives

```text
lim_j lim_k <F_j,F_k>=||F||_2^2>0,                      (6.3)
```

where (0.4) has two distinct sites for each role.  Even

```text
C(d(k)-d(j))                                            (6.4)
```

is not (0.4): (6.4) contains the anchor `f_0` and one copy of each other
role, whereas the Gram expression contains no `f_0` and contains two
copies of every nonanchor role.

For `r=3`, with `d(m)=(a_m,b_m)`, the contrast is

```text
C(d(j)+d(k))
 =int f_0 U^(a_j+a_k)f_1 U^(b_j+b_k)f_2 dmu,            (6.5)

<F_j,F_k>
 =int U^(a_j)conjugate(f_1) U^(b_j)conjugate(f_2)
       U^(a_k)f_1 U^(b_k)f_2 dmu.                       (6.6)
```

The first is a triangle and the second is generically a four-site
configuration.  Complex polarization recovers sesquilinear expressions of
the form (6.6); it necessarily inserts conjugation/an adjoint.  It cannot
turn separated copies into coordinatewise sums.  This is the scalar version
of the oriented `NN` versus positive-Gram `N* N` mismatch.

## 7. A sparse noisy-parity hyperstar with exact two-step scalar nullity

This example keeps literal site overlaps and the scalar root-addition test,
while isolating stationarity as the missing graph-origin property.

Fix `s>=2` and `0<|rho|<1`.  Let

```text
A, R_(m,1),...,R_(m,s-1)          (m>=1)
```

be independent fair signs.  Let `Z_m` be independent signs, independent of
the preceding variables, with `E Z_m=rho`.  Choose pairwise disjoint integer
petal labels `p_(m,1),...,p_(m,s)` and put

```text
X_0=A,
X_(p_(m,i))=R_(m,i)                         (i<s),
X_(p_(m,s))=A Z_m product_(i=1)^(s-1)R_(m,i).            (7.1)
```

All other `X_n` may be independent fair signs.

### Lemma 7.1 (hyperstar law)

Every family of at most `s` distinct site variables is jointly independent
and fair.  For the row

```text
E_m={0,p_(m,1),...,p_(m,s)},                            (7.2)
```

the density relative to independent fair signs is

```text
1+rho product_(n in E_m)x_n.                            (7.3)
```

In particular every proper row marginal is product and

```text
E product_(n in E_m)X_n=rho.                            (7.4)
```

Moreover, for

```text
F_m=product_(i=1)^s X_(p_(m,i)),
```

one has

```text
F_m=A Z_m ->rho A weakly in L^2,
E(F_mF_l)=rho^2                    (m!=l).               (7.5)
```

**Proof.**  The map from `(A,R_(m,1),...,R_(m,s-1),Z_m)` to one row is
bijective, and the row product equals `Z_m`, proving (7.3)--(7.4).

For a global character in the site variables to have nonzero expectation,
the selected petals in each row must be either empty or the full petal.
If `K` is the set of fully selected petals, the anchor must be selected with
parity `|K|`, and the expectation is `rho^|K|`.  Thus the nonzero Fourier
supports are exactly the finite symmetric differences of the hyperedges
`E_m`.  The smallest nonempty such support has size `s+1`, proving
`s`-wise independence.  Finally, `F_m=A Z_m`; the centered variables
`A(Z_m-rho)` are mutually orthogonal, hence weakly null.  This proves (7.5).
QED.

The asymmetric split from Section 4 is also exact here.  With

```text
A_m=A R_(m,1),
B_m=product_(i=2)^s X_(p_(m,i))=A Z_m R_(m,1),          (7.6)
```

both sequences are weakly null and `E(A_mB_m)=rho`.

### Lemma 7.2 (sparse labels and oriented sums)

The labels can be chosen so that, for

```text
v_m=(p_(m,1),...,p_(m,s)) in Z^s,                       (7.7)
```

all coordinates in different late rows are pairwise separated and, for
every fixed `g in Z^s`,

```text
E[X_0 product_(a=1)^s X_(g_a+p_(j,a)+p_(k,a))]=0        (7.8)
```

whenever `min(j,k)` is sufficiently large (depending on `g`).

**Proof.**  One explicit choice is

```text
p_(m,a)=2^(E_(m,a)),
E_(m,a)=2^(sm+a+L),                                    (7.9)
```

with fixed `L>=2`.  These labels and all their within- and cross-row
differences escape.

For fixed `g_a` and large `j,k`, the integer

```text
g_a+2^(E_(j,a))+2^(E_(k,a))                             (7.10)
```

is not one of the pure powers in (7.9).  If `j!=k`, its binary expansion
has two high bits, and the fixed bounded correction affects only lower bits.
If `j=k`, the high exponent is `E_(j,a)+1`, which is not a power of two and
hence is not any exponent `E_(m,b)`; a nonzero fixed correction again only
changes low bits.  The coordinates in (7.10) are also distinct for large
indices.

By the Fourier-support calculation in Lemma 7.1, a character consisting of
the anchor and exactly `s` distinct petal sites can have nonzero expectation
only when those petals are exactly the petal set of one `E_m`.  Every site
in (7.10) lies outside the entire original petal set, so (7.8) follows.
QED.

Define the scalar row function

```text
C(x)=E[X_0 product_(a=1)^s X_(x_a)].                    (7.11)
```

Then Lemmas 7.1--7.2 give

```text
C(v_m)=rho,
C(g+v_j+v_k)=0                                         (7.12)
```

for all fixed translates `g` and all late `j,k`, while the Gram limit in
(7.5) is `rho^2`.  Thus this single model simultaneously satisfies:

- literal multiplication of variables at integer-labelled sites;
- every lower (`<=r-1`) site marginal product;
- a persistent bad diagonal;
- complete collision-free Gram energy;
- the translated oriented two-step scalar annihilation law.

It is therefore stronger than an abstract XOR joining for auditing an
energy argument.  Its deliberate missing property is exact and visible:
the law of `(X_n)_(n in Z)` is not invariant under integer translation.  A
constraint is placed on `E_m` but generally not on `h+E_m`.  Hence there is
no measure-preserving shift with `X_n=X_0 o T^n` having this law.

### 7.3 What exact stationarity does at the perfect endpoint

At `|rho|=1`, (7.4) is an almost-sure parity equation.  If a stationary sign
process has, for one finite shape `E={e_0<...<e_s}`,

```text
product_(i=0)^s X_(n+e_i)=constant                     (7.13)
```

almost surely for one `n`, stationarity makes (7.13) hold for every `n`
simultaneously after removing a null set.  Writing `X_n=(-1)^(Y_n)` turns it
into an affine linear recurrence over `F_2` whose endpoint coefficients are
nonzero.  Every bi-infinite solution is determined by the
`e_s-e_0` coordinates in one window; the solution space is finite and the
shift permutes it.  A mixing invariant probability on a finite permutation
system is a point mass at a fixed point.  It cannot have a fair coordinate
and the proper-product marginals of (7.3).

This proves that the perfect hyperstar cannot have the missing stationary
one-orbit origin.  It does **not** settle the soft case.  When
`0<|rho|<1`, (7.13) is only a statistical bias, not a recurrence; dividing
or iterating such noisy constraints attenuates the bias and requires a
uniform certificate-cost estimate unavailable from qualitative mixing.

### 7.4 Bernoulli control

If the same sparse labels are placed in the ordinary iid Bernoulli shift,

```text
F_m=product_(i=1)^s X_(p_(m,i))
```

are mutually orthogonal Walsh characters.  They converge weakly to zero and
all top row correlations vanish.  Thus the hyperstar phenomenon is not
created by sparse geometry alone.  Conversely, the independent-replica
Walsh fan can realize (7.5) inside a mixing system only by allowing the role
observable or replica track to depend on `m`; that loses the fixed-observable
orbit quantifier of the problem.

## 8. Quantifier and theorem-strength audit

1. **Arbitrary signs and orderings.**  Only differences of times occur.
   A common shift and a finite-permutation subsequence normalize every
   signed tuple.  No step assumes a positive cone or an arithmetic
   progression.
2. **Ordinary versus Cesaro convergence.**  Lemma 2.1 gives ordinary limits
   along a selected sequence.  Banach--Saks and van der Corput add only
   Cesaro statements and are never substituted for the required ordinary
   correlation limit.
3. **Cluster count.**  A Gram pair has `2r-2-q` clusters with `q` matches.
   One alignment is not enough; only `q=r-1` reaches lower-order mixing.
4. **Moving tests.**  Rewriting a many-site product as one `L^2` vector does
   not make it a fixed observable.  The normalized template changes with
   the row, and qualitative mixing is not uniform over that family.
5. **Product systems.**  Scalar Gowers derivatives stay at arity `r` on a
   product transformation.  Product inheritance of lower orders does not
   supply order `r`.
6. **Joining circularity.**  The translated ordered limit (6.2) is retained
   explicitly.  The hyperstar satisfies its scalar consequence but still
   has nonzero Gram energy, so replacing oriented composition by a positive
   square is invalid even after two-step scalar annihilation.

The strongest proved dynamical consequence is Lemma 2.1: every least-order
defect yields coherent positive Gram energy on collision-free separated
`2r-2`-point configurations.  This is genuine information about the bad
sequence, but it points upward in arity.

The first missing assertion can be stated precisely:

> For coalition products arising from fixed observables along powers of one
> mixing automorphism, prove that a nonzero zero-shift common component
> forces a nonzero Gram coefficient along a sequence of translations whose
> collision matching has size `r-1`, or forces another correlation with at
> most `r-1` separated clusters.

Applied to a least failed order, this assertion would contradict (3.4) and
the lower-order limits and therefore prove the desired induction step.  It
is consequently theorem-strength.  Hilbert positivity, asymmetric `L^p`
duality, random signs, repeated differencing, and scalar two-step
annihilation do not imply it; Lemma 7.2 satisfies all of those abstract
consequences except stationary fixed-orbit provenance.

This route overlaps the older Gram family R-025 at the Schur bound and the
`2r-2` cluster count.  The additions here are the fully coherent
collision-free extraction with explicit quantifiers, the weak-null
asymmetric `L^p` formulation at every `r`, the product-system audit of all
finite Gowers derivatives, and the literal-site hyperstar satisfying the
translated oriented two-step scalar nullity.  These refinements do not
provide the missing order reduction.

## 9. Indicator-function audit

No functional reformulation above weakens the original set quantifiers.
Here is the reduction written explicitly.  For the original measurable
sets put

```text
f_i=1_(A_i)-mu(A_i).
```

With `U f=f o T`, one has

```text
1_(T^(-n_i)A_i)=U^(n_i)1_(A_i).
```

Expanding the product gives the exact identity

```text
mu(intersection_i T^(-n_i)A_i)-product_i mu(A_i)
 =sum_(I subset {0,...,s}, |I|>=2)
     [product_(j notin I)mu(A_j)]
     int product_(i in I)U^(n_i)f_i dmu.                (9.1)
```

Every proper `I` on the right tends to zero by mixing of order
`|I|<=r-1`; the singleton terms are identically zero.  Hence failure for
the fixed sets is, after an ordinary subsequence, exactly failure of the
full centered term (0.1), with the same fixed centered indicators in every
row.  A common time shift changes `n_i` to `n_i-n_0` and leaves the integral
unchanged.  Negative times are valid because `T` is invertible.  Passing to
a role-permutation subsequence only relabels the same finite list of fixed
sets.

All uses of lower-order mixing in Lemmas 1.1, 3.1, and 4.1 concern a fixed
finite product of these centered indicators and one fixed bounded test.
The extension from rectangle indicators to bounded tests is the standard
finite simple-function approximation, followed by `L^2` density; its error
is bounded by the fixed uniform `L^infinity` norms and is independent of the
moving times.  No tuple-dependent approximation or mixing threshold is
introduced.

The subsequence in Lemma 2.1 is legitimate for an obstruction audit: an
ordinary nonzero limit along that retained sequence would still violate
the universal mixing conclusion.  Its recursion chooses `m_k` only after
finitely many earlier scalar weak-convergence tests and finitely many time
avoidance inequalities.  Equations (2.1)--(2.2) therefore hold
simultaneously, and the minimum separation of the `2s`-site union tends to
infinity in the required ordinary sense.

Finally, the hyperstar can also be stated entirely with measurable sets
`B_n={X_n=1}`.  Every at-most-`s` subfamily has product intersection law,
while for a bad row

```text
P(intersection_(n in E_m) B_n)-2^(-r)=rho 2^(-r).       (9.2)
```

Thus its sign calculation is exactly a measurable-set correlation defect,
not merely a formal moment tensor.  What prevents it from being an example
for the problem is solely the explicitly checked absence of a
measure-preserving shift realizing `B_n=T^(-n)B_0`, not any change from sets
to functions.
