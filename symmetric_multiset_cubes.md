# R-139: symmetric multiset cubes, simplex boundaries, and the depth diagonal

## 0. Scope and outcome

Fix a least failed order `r>=3`, normalize a bad row by a common
translation,

```text
p_0(m)=0,             min_(i!=j)|p_i(m)-p_j(m)| -> infinity,       (0.1)
```

and retain the common-scale cubes of R-129.  After quotienting the ordered
depth-`d` cells by permutation of the depth axes, a cell is a multiset

```text
a=(a_0,...,a_(r-1)) in N^r,             |a|=d,                    (0.2)
```

and its physical time is `sum_i a_i p_i(m)`.  A line is indexed by a
multiset of degree `d-1` and consists of its `r` one-letter extensions.
Over `F_2` its incidence operator is multiplication by

```text
L=x_0+...+x_(r-1).                                             (0.3)
```

This note computes that operator completely at the low-boundary end.  At
every depth its minimum nonzero boundary is exactly `r`; it has no cycles.
For `r>=3`, every minimum boundary is a translated Frobenius row
`x^a sum_i x_i^(2^s)`.  Thus increasing a **fixed** symmetric depth never
produces a boundary visible to already-known orders `<r`.

The result is sharp as a compatibility statement.  The kernels of the
line-parity equations form a surjective zero-face inverse system.  Haar
measure on this system, followed by site noise, gives a full-support
noisy-XOR law simultaneously at every depth, with literal axis symmetry,
literal zero-face recursion, and the same prescribed line law on every
line.  It is the multiset/Ledrappier replacement for the nonsymmetric
tensor filling excluded in R-129.

The cyclic tag does not repair a bounded-depth argument.  For the allowed
superlacunary rows `p_i(m)=B_m^i`, every cell in every preassigned finite
depth has a different, pairwise separated physical time.  Conversely,
finite-field trace stages realize every prescribed bounded-depth multiset
diagram with one periodic generator and with all its cells separated.
Hence a descent has to use one fixed mixing system across an unbounded
depth/scale diagonal, not merely the finite identities.

Finally, the depth-after-scale averaging operator

```text
A_m=r^(-1) sum_i U^(p_i(m))                                  (0.4)
```

does kill every centered fixed-stage line average as depth tends to
infinity.  This supplies no contradiction: the line defect is exactly the
constant component.  In the noisy multiset code the centered variance can
be computed and tends to zero at order `d^(-(r-1)/2)` (for the ordered
multinomial average), while every line keeps the same nonzero top moment.

All statements below allow arbitrary signed original times.  Positivity is
used only in one explicit superlacunary stress sequence, which is enough to
audit a proposed universal descent.

---

## 1. The homogeneous simplex incidence operator

Let

```text
V_d={a in N^r: |a|=d},        E_d=V_(d-1),                       (1.1)
```

and identify a subset of `E_d` with its square-free coefficient vector,
or equivalently with a homogeneous polynomial

```text
q=sum_(a in E_d) q_a x^a in F_2[x_0,...,x_(r-1)]_(d-1).         (1.2)
```

The odd boundary of that edge set is

```text
partial_d q=Lq in F_2[x_0,...,x_(r-1)]_d.                       (1.3)
```

Here and below `wt(f)` is the number of nonzero monomials of `f`.

### Theorem 1.1 (exact minimum boundary and absence of cycles)

For every `r>=2`, every `d>=1`, and every nonzero homogeneous `q` of
degree `d-1`,

```text
wt(Lq)>=r.                                                       (1.4)
```

Equality is attained by every monomial `q`.  Consequently

```text
min_(q!=0) wt(partial_d q)=r,       ker(partial_d)={0}.          (1.5)
```

#### Proof

For a nonzero polynomial `f`, write `Newt(f)` for the convex hull of its
exponent support.  Over any integral domain,

```text
Newt(fg)=Newt(f)+Newt(g).                                       (1.6)
```

Indeed, for every linear functional `ell`, the `ell`-initial form of a
product is the product of the two initial forms.  It is nonzero because the
polynomial ring is a domain, so the support functions add.  Equality of
support functions proves (1.6); no characteristic-zero argument is being
used.

The Newton polytope of `L` is the full `(r-1)`-simplex

```text
Delta=conv(e_0,...,e_(r-1))                                    (1.7)
```

in the homogeneous affine hyperplane.  Hence
`Newt(Lq)=Delta+Newt(q)` has dimension `r-1`.  Every polytope of dimension
`r-1` has at least `r` vertices, and each of those vertices is an exponent
in the support of `Lq`.  This proves (1.4).  A monomial multiple of `L` has
exactly `r` terms.  Finally, the polynomial ring is a domain and `L!=0`, so
`Lq=0` implies `q=0`.  QED.

Thus there are no finite line circuits at all, and there is no nonempty
edge family with odd boundary of size `<r`.  The next result determines all
families at the minimum.

### Theorem 1.2 (classification of minimum boundaries)

Assume `r>=3`.  For nonzero homogeneous `q` of degree `d-1`,

```text
wt(Lq)=r                                                        (1.8)
```

if and only if there are `a in N^r` and `s>=0` with

```text
|a|+2^s=d,
Lq=x^a L^(2^s)=x^a sum_i x_i^(2^s),
q=x^a L^(2^s-1).                                               (1.9)
```

For `r=2`, the same statement holds with an arbitrary integer `k>=1` in
place of `2^s`:

```text
Lq=x^a(x_0^k+x_1^k),       |a|+k=d.                            (1.10)
```

#### Proof

Put `Q=Newt(q)` and `P=Delta+Q`.  If `Lq` has exactly `r` terms, then `P`
is an `(r-1)`-polytope with exactly `r` vertices, hence a simplex.  We use
the following elementary simplex-summand fact:

> If `Delta+Q` has exactly `r` vertices in the homogeneous
> `(r-1)`-space, then for some vector `a` and scalar `c>=0`, the exposed
> vertices of `Q` are `a+c e_i`, and the vertices of `Delta+Q` are
> `a+(c+1)e_i`.

To verify it, consider the `r` open normal cones `C_i` on which `e_i` is
the unique maximizer of `Delta`.  The normal fan of a Minkowski sum is the
common refinement of the two normal fans.  Each `C_i` must contain a
full-dimensional cone of the sum.  Since the sum has only `r` vertices,
there can be no subdivision, so one vertex `q_i` of `Q` maximizes
throughout `C_i`.  On the common wall of `C_i` and `C_j`, continuity of the
support function gives

```text
q_i-q_j=c_(ij)(e_i-e_j).                                      (1.11)
```

For three indices, adding the three differences shows all the `c_(ij)`
are one scalar `c`; convexity gives `c>=0`.  The two-variable case is the
same one-dimensional segment statement.  This proves the quoted fact.

All vertices are lattice points, so `k=c+1` is a positive integer.  Since
the whole support of `Lq` has only the `r` vertices, for some `a in N^r`

```text
Lq=x^a sum_i x_i^k.                                           (1.12)
```

The common exponent `a` is nonnegative because, for each coordinate, it
occurs unchanged at every other vertex.  The irreducible linear form `L`
does not divide the monomial `x^a`, so it divides `sum_i x_i^k`.

For `r>=3`, substitute
`x_(r-1)=x_0+...+x_(r-2)` and then set all variables except `x_0,x_1`
equal to zero.  We get

```text
(x+y)^k=x^k+y^k.                                              (1.13)
```

All intermediate binomial coefficients are therefore even.  By Lucas'
binary criterion this holds exactly when `k` is a power of two.  Conversely
the Frobenius identity gives `L^(2^s)=sum_i x_i^(2^s)`.  For `r=2`,
`x_0+x_1` divides `x_0^k+x_1^k` for every `k` because the latter vanishes
at `x_1=x_0`.  Division gives (1.9)--(1.10).  QED.

In particular, for `r>=3` every minimum boundary is another `r`-row,
translated by `a` and dilated by a power of two.  It is not a lower-order
configuration.

### 1.3 Finite sanity check

Direct enumeration was used only to test the formulas, not in their proof.
For all feasible pairs `2<=r<=5`, `1<=d<=5` (up to `2^20` edge subsets),
the observed minima were respectively `2,3,4,5`.  The counts of minimizers
also match Theorem 1.2; for example for `r=3` and `d=1,...,5` they are

```text
1, 4, 9, 17, 28
 =sum_(2^s<=d) binom(d-2^s+2,2).                              (1.14)
```

---

## 2. A coherent full-support noisy-XOR tower at every depth

Write a sign configuration additively as `k in F_2^(V_d)`.  Define the
line code

```text
C_d={k: sum_i k_(a+e_i)=0 for every a in E_d}
   =(im partial_d)^perp.                                      (2.1)
```

Theorem 1.1 says that all constraints are independent and that the dual
distance of `C_d` is exactly `r`.

### Lemma 2.1 (surjective zero-face maps)

The restriction

```text
pi_d:C_d -> C_(d-1),       (pi_d k)_a=k_(a+e_0)                (2.2)
```

is a surjective linear map for every `d>=1` (where `C_0=F_2`).

#### Proof

If `k in C_d`, the depth-`d` constraint indexed by `a+e_0` is precisely the
depth-`d-1` constraint for its zero-face restriction, so the map lands in
`C_(d-1)`.

For surjectivity, suppose a character represented by a homogeneous
polynomial `h` of degree `d-1` annihilates `pi_d(C_d)`.  Its pullback is the
character `x_0 h` on `C_d`, hence

```text
x_0 h in C_d^perp=im partial_d=(L).                            (2.3)
```

Since `gcd(x_0,L)=1` in the polynomial UFD, `L` divides `h`.  Therefore
`h in C_(d-1)^perp`, so the original character was already trivial on
`C_(d-1)`.  The annihilator of the image is trivial, and finite-dimensional
duality gives surjectivity.  QED.

Let `K^(d)` be Haar-uniform on `C_d`.  Lemma 2.1 and the uniqueness of Haar
measure let us couple all depths so that

```text
K^(d)_(a+e_0)=K^(d-1)_a                    almost surely.       (2.4)
```

Equivalently, take Haar measure on the compact inverse limit.  A vertex in
that inverse limit is indexed by

```text
n=(a_1,...,a_(r-1)) in N^(r-1);                               (2.5)
```

adding zero letters only increases `a_0` and leaves `n` unchanged.

### Theorem 2.2 (all-depth soft completion)

For every `rho in (-1,1)` there is a coupled family of random sign arrays

```text
X^(d)=(X^(d)_a)_(a in V_d),             d=0,1,...,             (2.6)
```

such that:

1. `X^(d)_(a+e_0)=X^(d-1)_a` almost surely;
2. after lifting `a` back to an ordered `d`-tuple, the array is pointwise
   invariant under every permutation of its depth axes;
3. every line has the full-support noisy-parity law

   ```text
   P((X_(a+e_i))_i=x)=2^(-r)(1+rho product_i x_i);             (2.7)
   ```

4. every set of fewer than `r` distinct cells is iid fair;
5. every finite depth array has full support on all sign assignments.

#### Proof

Put `b=|rho|^(1/r)<1`, and let `(Z_n)_(n in N^(r-1))` be independent signs
of mean `b`, independent of the Haar code tower.  Define a deterministic
projective gauge `epsilon_d(a)` as follows:

```text
epsilon_d(a)=1                                      if rho>=0;
epsilon_d(a)=-1                                     if rho<0 and r is odd;
epsilon_d(a)=(-1)^(a_1+...+a_(r-1))                 if rho<0 and r is even.
                                                                    (2.8)
```

It obeys `epsilon_d(a+e_0)=epsilon_(d-1)(a)`.  Its product around every
line is `sign(rho)`: in the last case the exponent is

```text
N+(r-1)(N+1)=rN+r-1=1 mod 2.                         (2.9)
```

Now put, in sign notation,

```text
X^(d)_a=epsilon_d(a) (-1)^(K^(d)_a) Z_(a_1,...,a_(r-1)).       (2.10)
```

The first two assertions are literal from (2.4), (2.5), and multiset
indexing.  On a line the Haar-code signs have product `+1`; the noise/gauge
product has expectation `rho`.  Every proper character on that line has
weight `<r` and hence is not in the dual code, so its expectation is zero.
Fourier inversion gives (2.7), and the same dual-distance argument gives
item 4 for arbitrary cells.  Finally every finite assignment of the `Z_n`
has positive probability because `b<1`; convolution with any code word
therefore gives positive probability to every finite `X` assignment.
QED.

The inverse-limit code itself has the one-sided generalized Ledrappier
presentation

```text
k_n+sum_(i=1)^(r-1) k_(n+e_i)=0,       n in N^(r-1).            (2.11)
```

For `r=3` this is the three-dot relation.  Thus R-129's nonsymmetric
`W tensor W` filling is indeed excluded, but it is replaced by a
commutative all-depth algebraic filling which has exactly the new
symmetries.  Independent site noise makes the filling full-support without
changing any `<r` marginal.

---

## 3. Evaluation on one cyclic time axis

For a normalized integer row `p=(p_0,...,p_(r-1))`, define

```text
ev_p:F_2[x_0,...,x_(r-1)] -> F_2[u,u^(-1)],
ev_p(x_i)=u^(p_i).                                             (3.1)
```

If a line family is `q`, the distinct physical cells left after all
same-time parity cancellations are exactly the Laurent support of
`ev_p(Lq)`.  The abstract lower bound can decrease only when two different
multisets have the same integer sum-time.

### Lemma 3.1 (the exact arbitrary-shape fixed-depth ledger)

Fix a depth bound `D` and an arbitrary signed separated row sequence
`p(m)`.  After a subsequence, every pair of padded cells of depth at most
`D` has time difference either eventually equal to one fixed integer or
tending to infinity in absolute value.  The relation

```text
a~b  iff  tau_a(m)-tau_b(m) is eventually constant             (3.2)
```

is an equivalence relation, and the chosen base times of distinct classes
are pairwise separated.

Consequently, for a fixed bounded-depth product of cell observables, group
all cells in one class using their fixed relative offsets into one fixed
compound observable `F_j`.  If the number `k` of classes is `<r`, already
known order-`k` mixing gives

```text
int product_(j=1)^k U^(c_j(m))F_j dmu -> product_j int F_j dmu. (3.3)
```

The same conclusion holds for a network selected from the finite set of
all depth-`D` binary line networks: first pass to a subsequence on which the
selected network is fixed.

#### Proof

There are only finitely many padded cells and pairs.  For an integer
sequence, pass to a subsequence on which it is constant if bounded and has
absolute value tending to infinity otherwise; a finite diagonal extraction
does this simultaneously.  Bounded differences are eventually constant,
and the triangle identity makes (3.2) an equivalence relation.  Differences
between inequivalent classes escape.  Moving each cell by its fixed offset
into the class representative produces fixed `F_j`; (3.3) is precisely
mixing of order `k`.  The last assertion uses finiteness of the depth-`D`
coefficient space.  QED.

This is all that lower-order mixing licenses for an arbitrary resonant
shape.  In particular, a fixed nonzero offset is absorbed into a compound
observable; it is not incorrectly treated as either equality or a
separated pair.

### Proposition 3.2 (fixed depths can be completely collision-free)

Let `B_m->infinity`, and put

```text
p_0(m)=0,       p_i(m)=B_m^i,       1<=i<r.                    (3.4)
```

For every fixed depth `D`, all distinct vertices in
`V_0 union ... union V_D`, identified through zero-face padding to `V_D`,
have distinct physical times; moreover every two distinct such times have
difference tending to infinity as `m->infinity`.

#### Proof

After padding, a difference has the form

```text
sum_(i=1)^(r-1) c_i B_m^i,         |c_i|<=D,                   (3.5)
```

with some `c_i!=0`.  If `j` is the largest such index and `B_m>2D+1`, its
leading term dominates the sum of all lower terms:

```text
|sum_i c_i B_m^i|
 >=B_m^j-D sum_(i<j)B_m^i >= B_m^j/2 -> infinity.              (3.6)
```

QED.

The row (3.4) satisfies the full pairwise-separation hypothesis (0.1).
Consequently, no proof valid for all separated rows can assert that a
depth chosen before `m` must contain an additive collision.  For this row,
Theorem 1.1 remains the literal physical statement

```text
wt(ev_(p(m))(Lq))>=r                                          (3.7)
```

for every edge network of depth at most `D`.  Edge networks using several
depths are included: pad every lower level by powers of `x_0` to the maximum
depth, which is exactly the zero-face recursion and changes no physical
time because `p_0=0`.

If the depth is allowed to depend on `m`, cyclicity eventually supplies
sparse physical multiples.  After shifting all signed powers to make an
ordinary polynomial with constant term one, every binary polynomial
divides some `u^N+1` over a finite extension cycle.  The corresponding
multiplier can have unbounded degree and unbounded Hamming weight.  This is
the R-120/R-122 certificate barrier in the multiset language: qualitative
mixing gives no estimate uniform in that moving network.

The equality cases add a useful exact ledger.  By Theorem 1.2, every
abstract boundary of size `r` is, up to a common monomial,

```text
sum_i x_i^(2^s).                                             (3.8)
```

On the cyclic time axis it is the translated row

```text
{c+2^s p_i(m):0<=i<r}.                                      (3.9)
```

Its pairwise differences still escape.  The Frobenius cancellation thus
returns exactly the failed arity, never an arity licensed by minimality.
With role-specific witness functions the situation is even less favorable:
two incidences at the same cell cancel only when their observable types
also agree.  The untyped polynomial bound must not be silently used as a
typed cancellation theorem.

### Quantifier conclusion

At a least failed order, lower-order mixing can evaluate a fixed boundary
only if, after physical merging, it contains fewer than `r` pairwise
separated distinct times.  Theorems 1.1 and Proposition 3.2 show that no
fixed-depth-before-limit argument can guarantee this.  This statement does
not deny that a resonant particular row may have useful collisions; it
rules out their use in the universal arbitrary-row induction.

---

## 4. Crossing with strong conditional-replica decoders

R-130 licenses correlations of at most `r-1` pairwise separated common
translations of bounded functions which converge strongly to fixed
functions.  The symmetric incidence network does not manufacture the
missing collision.

### Proposition 4.1 (linear licensed-cancellation no-go)

At any bounded collection of symmetric depths, every nontrivial product of
line top characters has, after zero-face padding, at least `r` exposed cell
characters.  It is never constant and is never supported on at most
`r-1` cells.  On the superlacunary cyclic rows (3.4), the same assertion
holds for the physical time characters for all sufficiently large `m`.

#### Proof

After padding, the product is represented by one homogeneous `q`; its
exposed character is `Lq`.  Apply Theorem 1.1, and then Proposition 3.2.
QED.

Thus a strongly decoded factor does license the **analytic** use of a
self-dependent common shift, but no bounded-depth XOR network gives an
exact geometric identity involving only the licensed `<r` translations.
The minimum cases (3.8) use exactly `r` exposed translations.  Applying
order-`r` factorization to them would assume the desired conclusion.

### Proposition 4.2 (Frobenius strong recovery without descent)

The all-depth soft tower itself exhibits exact strong decoding at unbounded
depth.  Take `0<rho<1`, let `A_n=(-1)^(K_n)` be the latent Haar-code signs in
the inverse coordinates (2.5), and let the site-noise mean be
`b=rho^(1/r)`.  For every `s>=0`,

```text
A_n product_(i=1)^(r-1) A_(n+2^s e_i)=1.                       (4.1)
```

Consequently the remote parities

```text
C_s(n)=product_(i=1)^(r-1) X_(n+2^s e_i)                       (4.2)
```

are, conditional on `A_n`, iid signs with

```text
E(C_s(n)|A_n)=b^(r-1) A_n.                                    (4.3)
```

They recover `A_n` almost surely and strongly by their empirical average.
Nevertheless

```text
E(A_n|X_n)=b X_n,                                             (4.4)
```

so the recovered latent bit is not measurable from the noisy zero cell.

#### Proof

In inverse coordinates the constraint polynomial is
`P=1+y_1+...+y_(r-1)`.  The Frobenius identity
`P^(2^s)=1+sum_i y_i^(2^s)` gives (4.1).  The noise sets in (4.2) are
disjoint for different `s`, and (4.1) turns the latent part of each remote
product into the same `A_n`; this proves conditional iid and (4.3).  The
strong law, followed by bounded convergence, gives almost-sure and `L2`
recovery.  A one-bit Bayes calculation for the fair sign `A_n` observed
through `X_n=A_nZ_n` gives (4.4).  QED.

This is a particularly sharp R-130 stress.  Strong recovery is genuinely
available, but it consumes the unbounded depths `2^s`.  Every exact
Frobenius identity uses the center plus `r-1` remote cells, hence exactly
`r` exposed cells, in agreement with Theorem 1.2.  Moreover distinct latent
centers are pairwise independent by the dual-distance theorem.  The decoded
tail can therefore be strictly finer than the visible zero cell without
becoming one common invariant factor or yielding a lower-order
cancellation.

There is also a sharp finite-decoder stress.  Choose two distinct parameters

```text
-1<rho_-<rho_+<1,                                            (4.5)
```

and, conditional on a fair secret `S in {-,+}`, take iid replica towers
with the law of Theorem 2.2 at parameter `rho_S`.  Infinitely many replicas
recover `S` almost surely by the empirical average of one fixed line parity.
However, for every fixed depth `D` and every fixed number `k` of replicas,
the two conditional laws on the observed finite arrays have the same full
support.  Hence their likelihood ratio is finite and positive everywhere,
the posterior variance of `S` is strictly positive, and no function of
that bounded network equals `S`.  Since the finite observation space is
fixed, its measurable subspace is closed in `L2`; a sequence confined to
it cannot converge strongly to `S` either.

This is not asserted to be an off-diagonal limit.  It tests exactly the
proposed inference from symmetric all-line laws plus conditional-replica
recovery: strong recovery inherently consumes an unbounded number of
complete observations.  Once that complexity grows, Proposition 4.1 still
blocks every purely linear bounded-depth cancellation, while a nonlinear
identity would require additional cyclic-origin information not contained
in the finite laws.  Full support makes clear that no deterministic
nonlinear finite identity is hidden in the softened tower.

---

## 5. Periodic trace stages realize every bounded depth with one generator

The preceding tower is a static algebraic model.  The next construction
retains literal powers of one transformation at every bounded depth.

### Theorem 5.1 (collision-free cyclic realization of a finite multiset cone)

Fix `r>=3`, a depth `D`, a separation target `M`, and `0<rho<1`.  There are
a finite probability space, one invertible periodic transformation `R`, a
single fair sign observable `G`, and integer times

```text
s_0=0,s_1,...,s_(r-1)                                       (5.1)
```

such that:

1. all distinct multiset sums of depth at most `D`, after zero padding,
   are at cyclic and ordinary distance greater than `M`;
2. every common-scale line

   ```text
   (G o R^(c+s_i))_(i=0)^(r-1)                              (5.2)
   ```

   occurring in those depths has exactly the noisy-parity law of parameter
   `rho`;
3. the whole finite multiset array has full support;
4. axis permutation, zero-face recursion, and every commensurability word
   of powers of one generator hold pointwise.

#### Proof

Take a large field `K=F_(2^h)` and a primitive element `theta`.  We first
choose nonzero field elements

```text
v_0=1,v_1,...,v_(r-2) F_2-linearly independent,
v_(r-1)=v_0+...+v_(r-2).                                    (5.3)
```

Every proper subfamily of the `r` elements is linearly independent and
their full sum is zero.

We may additionally require that their discrete logarithms
`v_i=theta^(s_i)` avoid every relation

```text
sum_i c_i s_i = t mod (2^h-1),
sum_i c_i=0,       |c_i|<=D,       |t|<=M,                    (5.4)
```

except the trivial `c=0,t=0`.  Here is a complete finite-avoidance
argument.  Treat `v_1,...,v_(r-2)` as variables and
`v_(r-1)=1+sum_(i=1)^(r-2)v_i`.  After clearing negative powers, each
nontrivial equation in (5.4) is a nonzero polynomial of degree bounded in
`r,D,M`: the coordinate variables and `1+sum v_i` are distinct irreducibles
in the rational function field, so no nonzero exponent vector gives an
identity.  Schwartz--Zippel removes `O_(r,D,M)(2^(h(r-3)))` tuples, whereas
the number for which (5.3) is independent is asymptotic to
`2^(h(r-2))`.  (For `r=3`, the bad set is a bounded set of roots in one
variable.)  Large `h` therefore leaves a valid tuple.  Taking standard
integer representatives of the logarithms gives item 1: a difference of
two padded multisets is one of the vectors `c`, and cyclic distance `>M`
implies ordinary distance `>M` as well.

On uniform `A in K`, let `R` multiply `A` by `theta`.  Adjoin an independent
cyclic noise word `z in {+-1}^(Z/NZ)`, `N=2^h-1`, whose coordinates have
mean `b=rho^(1/r)`, and let `R` shift this word by one.  Put

```text
G(A,z)=(-1)^(Tr_(K/F_2)(A)) z_0.                             (5.5)
```

At the cell indexed by a multiset `a`, the trace character has field index

```text
w_a=product_i v_i^(a_i).                                    (5.6)
```

The indices on the line above `a` are `(w_a v_i)_i`.  Every proper family
is linearly independent, while their full sum is
`w_a sum_i v_i=0`.  Hence the trace signs on a proper subline are iid fair
and the full line product is `+1`.  The noise sites are distinct by (5.4),
so their top product has mean `b^r=rho`; Fourier inversion proves item 2.
The independent noise on all distinct finite cell times has full support,
proving item 3.  Item 4 follows from addition of the integer exponents and
from using powers of this single `R`.  QED.

The period, field, and transformation change with `D` and `M`, and every
such `R` is nonmixing.  Thus Theorem 5.1 is not a counterexample to the
conjecture.  It does show that no bounded-depth proof can distinguish
cyclic origin by a finite list of exact word identities.  R-134 strengthens
this audit further: every such finite algebraic diagram can also be
approximated by separated powers inside a mixing finite-state Markov shift,
with the system allowed to depend on the diagram.  The missing information
is coherence of unbounded depths inside the one fixed mixing `T`.

---

## 6. The common-scale averaging operator

Let `U` be the Koopman unitary of a mixing `T` and, for one fixed stage `m`,
put

```text
A_m=r^(-1) sum_i U^(p_i(m)).                                (6.1)
```

### Lemma 6.1 (fixed-stage depth decay)

For every centered `f in L2(mu)` and every fixed `m`,

```text
||A_m^d f||_2 ->0                         as d->infinity.       (6.2)
```

#### Proof

In the spectral representation of `U`, the multiplier is

```text
a_m(z)=r^(-1) sum_i z^(p_i(m)).                              (6.3)
```

Equality in the triangle inequality gives `|a_m(z)|=1` only when all
`z^(p_i(m)-p_0(m))=1`.  This is a finite set of roots of unity because the
row has at least two distinct times.  Mixing makes the spectral measure of
every centered vector atomless (indeed Rajchman), so that set has measure
zero.  Dominated convergence applied to `|a_m|^(2d)` proves (6.2).  Signed
times cause no change.  QED.

Now let `u_0,...,u_(r-1)` be bounded sign witnesses and define the moving
line-top function

```text
H_m=product_i U^(p_i(m))u_i,       rho_m=int H_m dmu.           (6.4)
```

The average of all ordered depth-`d` translates of that line is exactly

```text
r^(-d) sum_(i_1,...,i_d) U^(p_(i_1)+...+p_(i_d))H_m
 =A_m^d H_m.                                                   (6.5)
```

For fixed `m`, Lemma 6.1 applied to `H_m-rho_m` gives

```text
A_m^d H_m -> rho_m 1                 strongly in L2.           (6.6)
```

Thus a nonzero top defect gives only the trivial lower bound
`||A_m^dH_m||_2>=|rho_m|`; it does not force a centered power or cumulant
to stay nonzero.

### Proposition 6.2 (exact noisy-code stress for the averaging decay)

In Theorem 2.2 take `0<rho<1`, so the gauge is one and the site noises have
common mean `b=rho^(1/r)`.  For a degree-`n` base edge `a`, let

```text
Y_a=product_(v in edge(a)) X_v=product_(v in edge(a)) Z_v.     (6.7)
```

Let

```text
w_n(a)=n!/(a_0!...a_(r-1)!) r^(-n)                           (6.8)
```

be the ordered multinomial weight and `S_n=sum_a w_n(a)Y_a`.
Then

```text
E S_n=rho,
Var(S_n)=Theta_r,rho(n^(-(r-1)/2)).                            (6.9)
```

Consequently `S_n->rho` in every finite `L^p`, and every centered moment
and cumulant tends to zero although every line has top moment `rho`.

#### Proof

Two distinct multiset edges meet in at most one vertex.  Each edge has at
most `r(r-1)` other edges meeting it.  Therefore

```text
Cov(Y_a,Y_b)=0                              if the edges are disjoint;
Cov(Y_a,Y_b)=b^(2r-2)-b^(2r)                if they meet once;
Var(Y_a)=1-rho^2.                                           (6.10)
```

All displayed covariances are nonnegative.  The diagonal terms give the
lower bound `(1-rho^2) sum_a w_n(a)^2`, while bounded overlap degree and
`2xy<=x^2+y^2` give an upper bound `C_r sum_a w_n(a)^2`.
The latter sum is the collision probability of two independent
`Multinomial(n;1/r,...,1/r)` variables.  Stirling's formula (or the fixed
dimensional local central limit theorem) gives

```text
sum_a w_n(a)^2=Theta_r(n^(-(r-1)/2)).                         (6.11)
```

This proves (6.9).  Since `|S_n|<=1`, `L2` convergence implies convergence
of all finite moments and cumulants.  QED.

The order of limits is decisive.  Formula (6.6) chooses depth after fixing
`m`; the common-scale joining tower first fixes depth and sends `m` to
infinity.  To combine them one would need `m` large enough for a depth-`d`
cluster test and simultaneously `d` large enough for the stage-`m`
spectral decay.  The two thresholds are uncontrolled and can cross in the
wrong order.  Strong convergence of a decoder permits replacing that
decoder by a fixed function uniformly under the contraction `A_m^d`, but
it supplies no identity saying that the translated decoded factors in
(6.5) are the same factor: they are the corresponding `T`-translates.
Hence the averaging device does not create the geometric cancellation
missing in Proposition 4.1.

---

## 7. Audit and exact frontier

1. The polynomial proof is characteristic-free up to the explicit
   characteristic-two equality classification.  No finite enumeration is
   used as proof.
2. A common shift normalizes `p_0=0`; every evaluation statement uses
   Laurent polynomials and therefore permits negative original times.
3. Multiple depths are homogenized only by literal zero-role padding.  No
   remote face is identified with a zero face.
4. Proposition 3.2 is an allowed separated sequence, not an assertion that
   every row is superlacunary.  It is used to refute a universal
   fixed-depth collision lemma.
5. Theorem 5.1 uses one generator and realizes all fixed-depth identities,
   but its generator changes with the requested diagram and is periodic.
   It is not applied as a mixing transformation.
6. Lemma 6.1 fixes `m` before sending depth to infinity.  It is never
   exchanged with the graph-cluster limit.
7. The soft tower is full-support.  It supplies a compatibility/stress
   model, not an off-diagonal cluster of one mixing automorphism.

The strongest surviving theorem is therefore exact: the complete
commutative common-scale incidence complex has injective boundary and
minimum distance `r` at **every** depth, and it admits a coherent
full-support soft completion with the required line laws.  All minimum
boundaries are Frobenius copies of the original arity.  This closes the
bounded-depth symmetric-cube and bounded-depth strong-decoder routes.

An origin-sensitive descent would have to exploit an unbounded depth whose
complexity is synchronized with the same fixed system and the same moving
row, while retaining a fixed-test or strong-decoder estimate.  Choosing
that depth after the scale yields only the harmless averaging limit (6.6);
choosing it before the scale leaves boundary at least `r`.  Passing between
the two is exactly the unproved depth/scale diagonal, not a consequence of
the all-line law, zero-face recursion, axis symmetry, or any bounded list
of cyclic word identities.
