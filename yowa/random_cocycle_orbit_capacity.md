# R-147: random-cocycle orbit capacity and the fixed-`T`/fixed-`G` skew test

## 0. Scope and verdict

R-146 supplies one fixed binary sign `G` and a mixing free-abelian field in
which every Frobenius simplex has a fixed nonzero top moment.  The most
direct way to put its many directions on one `Z`-orbit is a skew product:
let a mixing base choose successive group translations and let one
automorphism accumulate them.

This note carries out that construction with both `T` and `G` fixed.  The
skew product is genuinely invertible and mixing.  Nevertheless, along
every ordinary pairwise-separated `r`-tuple, the top correlation of `G`
tends to zero.  The reason is an exact orbit-capacity estimate.  Successive
long orbit blocks give independent diffuse random-walk increments, whereas
an `r`-cell relation in the simplex field requires all increments to lie on
one common Frobenius-dilated simplex.  Its probability is bounded by a
product of `r-2` convolution concentration functions.

Thus the iid/random-walk semidirect product closes the two-by-two gap only
by destroying the defect.  Deterministic compact affine/monomial
semidirect products are already excluded more generally by R-110: a mixing
bounded-exponent affine `Z`-system is mixing of all orders.  A remaining
non-affine skew construction would need a mixing cocycle whose long block
sums retain positive synchronized simplex mass despite ordinary base
mixing.  Independent increments, finite-state Markov increments with a
uniform mixing tail, and every diffuse convolution model cannot do this.

---

## 1. The soft bilateral simplex field

Fix `r=s+1>=3`.  Put

```text
Gamma=Z^s,
R=F_2[u_1^(+-1),...,u_s^(+-1)],
L=1+u_1+...+u_s.                                      (1.1)
```

Let

```text
K={h in F_2^Gamma:
    h_v+sum_(i=1)^s h_(v+e_i)=0 for every v}.          (1.2)
```

Give `K` Haar measure, independently take iid signs `E_v` of mean
`0<t<1`, and observe

```text
X_v=(-1)^(h_v)E_v.                                    (1.3)
```

Let `nu_t` be the law of `X` and use the lattice-translation convention
`(S^gX)_0=X_g`.
The `Gamma`-action is twofold mixing (R-140), and

```text
E X_v X_(v+2^k e_1)...X_(v+2^k e_s)=t^r             (1.4)
```

for every `v` and `k>=0`.

For a finite set `F subset Gamma`, let

```text
p_F=sum_(v in F)u^v.
```

Haar duality and independence of the channel noise give the exact moment
formula

```text
E product_(v in F)X_v
 ={t^|F|, if p_F belongs to (L),
   0,     otherwise.}                                 (1.5)
```

The minimum weight of a nonzero multiple of `L` is `r`.  We also use the
equality classification proved in R-139:

```text
|F|=r and p_F in (L)
 iff p_F=u^v L^(2^k)
 iff F=v+2^k{0,e_1,...,e_s}.                          (1.6)
```

All statements remain valid for a multiset after cancelling positions of
even multiplicity.  If a collision reduces a nonempty parity support below
`r`, its moment is zero by the minimum-distance theorem; if every position
cancels, its contribution is bounded by the collision event below.

---

## 2. A mixing random-walk skew product

Choose a finitely supported aperiodic probability `q` on `Gamma` whose
support generates `Gamma`; for example take a lazy nearest-neighbor walk.
Write

```text
c_n=||q^(*n)||_infinity.                              (2.1)
```

The local central limit theorem, or the elementary concentration theorem
for an aperiodic random walk on `Z^s`, gives

```text
c_n ->0.                                               (2.2)
```

Let

```text
Omega=Gamma^Z,       P=q^Z,
sigma((omega_j)_j)=(omega_(j+1))_j.                   (2.3)
```

On `Omega times supp(nu_t)` define

```text
A(omega,x)=(sigma omega,S^(omega_0)x).                 (2.4)
```

It is invertible, with

```text
A^(-1)(omega,x)=(sigma^(-1)omega,S^(-omega_(-1))x),   (2.5)
```

and preserves `P tensor nu_t`.

For `n>0` put

```text
Q_n(omega)=sum_(j=0)^(n-1)omega_j.                    (2.6)
```

Then

```text
A^n(omega,x)=(sigma^n omega,S^(Q_n(omega))x).          (2.7)
```

### Proposition 2.1 (mixing of the skew product)

The single `Z`-automorphism `A` is mixing.

#### Proof

It is enough to test functions

```text
F(omega,x)=a(omega_[-M,M])f(x),
H(omega,x)=b(omega_[-M,M])h(x),                       (2.8)
```

where `a,b` are base cylinders and `f,h` are bounded fiber functions from
a dense cylinder algebra.  For `n>2M+2`, condition on the finitely many
increments seen by the two base cylinders and by the two boundary pieces
of `Q_n`.  The middle sum is independent and has law
`q^(*(n-O(M)))`.  Thus the fiber term is an average of

```text
<f,S^(a+gamma+b)h>
```

against this convolution law, with `a,b` ranging over fixed finite sets.

The `Gamma`-action is mixing, so for every `epsilon` this coefficient is
within `epsilon` of `int f int h` outside a finite subset of `Gamma`.
By (2.2), every translate of the middle convolution assigns that finite
set mass tending to zero, uniformly over the finitely many boundary
values.  The base cylinders themselves are independent once separated.
The correlation in (2.8) therefore tends to the product of the means.
Density completes the proof.  QED.

The construction now has both objects missing from the two stress models:
one fixed mixing transformation `A` and one fixed sign

```text
G(omega,x)=X_0(x).                                    (2.9)
```

The following theorem shows exactly why the defect is lost.

---

## 3. The orbit-capacity estimate

Let

```text
0=n_0<n_1<...<n_s,
d_j=n_j-n_(j-1),             1<=j<=s.                 (3.1)
```

The successive random-walk increments

```text
D_j=Q_(n_j)-Q_(n_(j-1))                              (3.2)
```

are independent, with laws

```text
p_j=q^(*d_j).                                         (3.3)
```

### Lemma 3.1 (Frobenius-simplex capacity)

Let `W={0,e_1,...,e_s}`.  Then

```text
P({Q_(n_0),...,Q_(n_s)}=v+2^kW
   for some v in Gamma,k>=0)
 <=r! product_(j=2)^s ||p_j||_infinity.               (3.4)
```

#### Proof

If the ordered path endpoints form such a simplex, there are a permutation
`pi` of the `r` vertices and `k>=0` such that

```text
D_j=2^k(w_(pi(j))-w_(pi(j-1))),       1<=j<=s.        (3.5)
```

For one fixed `pi`, the first differences in (3.5), as `k` varies, are
distinct nonzero vectors.  Hence

```text
sum_(k>=0) product_(j=1)^s
 p_j(2^k(w_(pi(j))-w_(pi(j-1))))
 <= product_(j=2)^s ||p_j||_infinity
    sum_(k>=0)p_1(2^k(w_(pi(1))-w_(pi(0))))
 <= product_(j=2)^s ||p_j||_infinity.                 (3.6)
```

Sum over at most `r!` permutations.  Translation `v` disappears upon
taking successive differences.  QED.

### Lemma 3.2 (collision bound)

The probability that two of the `r` endpoints coincide is at most

```text
sum_(0<=a<b<=s) c_(n_b-n_a).                          (3.7)
```

#### Proof

The displacement `Q_(n_b)-Q_(n_a)` has law
`q^(*(n_b-n_a))`, so its mass at zero is at most the corresponding
`l-infinity` norm.  Apply the union bound.  QED.

### Theorem 3.3 (ordinary top mixing for the fixed skew sign)

For the fixed `A,G` in (2.4), (2.9),

```text
|E product_(j=0)^s G o A^(n_j)|
 <=sum_(a<b)c_(n_b-n_a)
   +t^r r! product_(j=2)^s c_(d_j).                   (3.8)
```

Consequently, for every sequence of arbitrary signed `r`-tuples whose
pairwise differences tend to infinity,

```text
E product_(j=0)^s G o A^(n_j(m)) ->0.                 (3.9)
```

#### Proof

Condition on the base path.  Away from collisions, (1.5)--(1.6) say that
the fiber moment is zero unless the endpoints form a translated
Frobenius simplex, in which case its absolute value is `t^r`.  Lemmas
3.1--3.2 give (3.8).

For an arbitrary signed tuple, subtract the least time and pass to one of
finitely many role orderings.  Pairwise separation says that every
successive ordered gap `d_j` and every difference `n_b-n_a` tends to
infinity.  Equations (2.2) and (3.8) give (3.9).  Since every subsequence
has a further fixed-order subsequence with limit zero, the whole sequence
has limit zero.  QED.

This is ordinary convergence on the prescribed configurations, not a
Cesaro or density-one statement.

---

## 4. Markov and deterministic semidirect variants

The proof uses only two quantitative facts about the cocycle blocks:

1. successive blocks are independent (or close enough in total variation
   for the displayed finite event);
2. each block-sum law has concentration norm tending to zero.

Therefore the same conclusion holds for a finite-state mixing Markov
increment process after conditioning on its boundary states, provided the
conditional block-sum laws satisfy a uniform version of (2.2).  Boundary
state sums add only a fixed finite multiplicative constant to (3.4).

At the opposite deterministic extreme, suppose the fiber is a compact
abelian bounded-exponent group and one tries

```text
A(y)=Phi(y)+b                                           (4.1)
```

or an affine semidirect extension in which the selected sign is observed
through a full-column-rank memoryless channel.  R-110 applies to the one
`Z`-automorphism `A`: if it is twofold mixing, then it is mixing of all
orders, and the observation channel reflects every order.  Thus no compact
affine choice of `Phi,b`, monomial or otherwise, can retain the R-140
simplex coefficient along a separated orbit.  The earlier monomial
one-axis chord obstruction is a geometric special case of this stronger
conclusion.

These two results cover the natural ends of the skew spectrum:

```text
deterministic affine orbit:       excluded by R-110;
independent diffuse cocycle orbit: defect probability tends to zero.
```

### 4.1 The exact coboundary alternative

There is a complementary correlated cocycle which keeps a positive
simplex alignment probability, but it exposes precisely why mixing then
fails.  Let `(b_n)_(n in Z)` be iid and uniform on

```text
W={0,e_1,...,e_s},
```

and take the telescoping cocycle

```text
c(omega)=b_1-b_0.                                      (4.2)
```

Its accumulated displacement is

```text
Q_n=b_n-b_0.                                           (4.3)
```

At `r` separated times, the iid values of `b` enumerate `W` with
probability `r!/r^r`.  On that event the orbit sites are the translated
simplex `W-b_0`, so the fixed fiber sign retains at least the positive
contribution

```text
t^r r!/r^r.                                            (4.4)
```

However, the skew product is measurably conjugate to a product with the
identity fiber.  Indeed,

```text
Psi(omega,x)=(omega,S^(-b_0)x)
```

satisfies

```text
Psi A_c Psi^(-1)=sigma times Id.                       (4.5)
```

Thus the synchronized fiber coordinate is an invariant nontrivial factor
and `A_c` is not mixing.  More generally, if a commuting fiber
automorphism `R` is inserted,

```text
A_(c,R)(omega,x)=(sigma omega,R S^(b_1-b_0)x),
```

then the same conjugacy gives `sigma times R`.  Choosing `R` as an
independent Bernoulli temporal shift repairs mixing, but it places the
`r` separated observations in independent temporal layers and makes their
top moment zero.  Choosing an `R` which preserves a nonzero separated top
moment merely transfers the original multiple-mixing problem to `R`.

Adding an independent diffusive increment to (4.2) also has an exact
interpretation: the coboundary is removed by `Psi`, leaving the diffusive
skew of Theorem 3.3, so the capacity again tends to zero.  Hence the two
explicit mechanisms are sharp:

```text
endpoint synchronization by a coboundary -> invariant fiber;
mixing repair by diffuse increments       -> vanishing simplex capacity.
```

---

## 5. Exact remaining construction problem

To beat Theorem 3.3, a non-affine cocycle must have, for some ordinary
separated times, a fixed positive probability that its long successive
block sums satisfy the synchronized relations (3.5), or some different
fiber top relation of comparable capacity.  At the same time its skew
product must remain twofold mixing for every pair of fixed events.

This is not supplied by ordinary base mixing.  A simplex-alignment event
depends on the entire moving blocks, so qualitative mixing of fixed base
cylinders gives no uniform estimate for it.  Conversely, inserting a
common latent row label into all long blocks with positive probability can
destroy twofold mixing by making that label recoverable at remote times.
The construction must avoid both failures.

The invariant property exposed here is therefore not another finite word
identity.  A single orbit partitions an ordered time tuple into successive
blocks.  In every independent or uniformly Markovian skew realization,
those blocks contribute diffuse convolution laws, and the `r`-ary relation
family has vanishing product capacity.  The free-abelian field of R-140
places the roles directly on one relation and has no such block
factorization.

A general theorem asserting vanishing capacity for every mixing cocycle
would prove an order-reduction statement of the original strength; it is
not claimed here.  The proved theorem closes the iid and uniformly Markov
semidirect constructions exactly.

---

## 6. Quantifier and circularity audit

1. The skew product `A` and sign `G` are fixed standard objects; neither
   changes with the tested time tuple.
2. `A` is proved mixing from the twofold mixing of the fiber action and
   random-walk escape, independently of the desired higher-order limit.
3. The top limit uses the exact Fourier moment formula and the proved
   equality classification, not an assumption that pairwise independence
   implies joint independence.
4. The estimate is uniform over all scales `k` because one increment
   probability is summed over the distinct vectors `2^k d`; no infinite
   union bound is hidden.
5. Negative and interlaced original times are handled by common
   translation and a finite ordering subsequence.
6. No assertion is made for an arbitrary mixing cocycle.  Only the
   independent-increment and stated uniformly Markov variants are closed.
