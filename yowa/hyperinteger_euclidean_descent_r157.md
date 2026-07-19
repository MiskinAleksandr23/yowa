# R-157: hyperinteger Euclidean descent, aligned cancellations, and the tail-secret boundary

## 0. Scope and conclusion

Work after the homogeneous reduction R-141.  Thus `r>=3` is a least
failed order, `T` is mixing, `G` is one fixed fair sign, and in a tracial
ultrapower there are internal Laurent polynomials

```text
p_a=1+sum_(i=1)^(r-1) u^(h_(a,i))
```

whose exponents are separated.  The row signs are

```text
P_a=chi_(p_a)=G product_i theta_(h_(a,i))G,
theta_[k_m]=[(T^(k_m))].
```

After the stable replica extraction, the standard-shift row processes
`(theta_n P_a)_(n in Z)` are conditionally iid over the constant diagonal
`D`.  Their one-site conditional mean is a fixed `R in D`, and
`<1,R>=rho!=0`.

This note tests whether the transferred Euclidean algorithm or Smith
normal form can turn that soft channel into a fixed lower-order
coefficient.  There are three exact positive statements.

1. Internal Smith reduction really does split a gcd character into one
   factor from each row.  If those factors belonged to the
   conditionally-independent **standard-shift** row algebras, their product
   being a standard unit sign would force every factor into the diagonal.
   A quantitative `L2` version is proved below.
2. Every Laurent cancellation which lowers support uses an aligned shift
   equal to a difference of marked row sites.  Those are exactly the
   moving self-dependent shifts omitted by conditional-iid replication.
   Fresh shifts, on which mixing or replica factorization is licensed, do
   not cancel a single site.
3. The martingale energy of a hyperfinite decoder can be zero at every
   standard stage and jump to one only at its nonstandard endpoint.  This
   remains true with complete permutation symmetry and with arbitrarily
   many standard replicas.  Overspill, energy monotonicity, and majority
   amplification therefore do not standardize an internal Bezout word.

The Frobenius row `1+u^H+u^(2H)` shows that even bounded word **count** is
not enough: its quotient to a binomial has weight two, but the required
translation is the infinite aligned shift `H`.  For every
`|rho|<=1/2` the two check signs may both have mean `rho` while their
product has mean zero, exactly as twofold mixing requires of the endpoint.

Consequently the first unproved Euclidean descent is narrower than a
bounded-certificate assertion.  One must prove, from simultaneous fixed
`T` and fixed `G`, that some internal Smith factor has a
character-preserving standard approximation (or that some aligned
cancellation produces a fixed standard observable).  R-142 has the cyclic
Smith identities with a moving observable; R-146 has the fixed observable
and standard conditional replicas without the cyclic kernel.  Neither
supplies this standardization.

All exponents below are signed.  A common monomial normalization handles
negative exponents without changing any character or support count.

---

## 1. Internal Laurent characters and transferred Smith reduction

Let

```text
R_int=*F_2[u,u^(-1)]_hf
```

denote the internal Laurent polynomials with hyperfinite support.  This is
used only internally: for every standard finite list of internal
polynomials, transfer of the ordinary Euclidean algorithm gives an
internal gcd and hyperfinite Bezout coefficients.  No external assertion
that the whole ring is a PID is needed.

For

```text
q=sum_(t in Q)u^t,             Q internal hyperfinite,
```

put

```text
chi_q=product_(t in Q) theta_t G.                     (1.1)
```

The product is an internal unit sign and obeys exactly

```text
chi_(q+q')=chi_q chi_(q'),
chi_(u^s q)=theta_s chi_q.                            (1.2)
```

### Lemma 1.1 (internal Smith split)

For a standard finite list `p_1,...,p_N` there are internal Laurent
polynomials `a_1,...,a_N` and an internal gcd `d` such that

```text
sum_(j=1)^N a_j p_j=d,                                (1.3)
chi_d=product_(j=1)^N chi_(a_jp_j).                   (1.4)
```

If the `p_j` are coprime, normalize `d=1`; then (1.4) is the exact split

```text
G=product_j chi_(a_jp_j).                             (1.5)
```

#### Proof

Apply the ordinary PID/Bezout theorem at every coordinate and transfer it
for the fixed standard value of `N`.  Equation (1.4) follows from (1.2).
Multiplication of every term by one common monomial normalizes a monomial
gcd to one.  QED.

This is a genuine use of the single generator.  In R-146 the row
directions are algebraically independent, so (1.3) is unavailable.  The
point of the next sections is that the factors in (1.4) normally use
nonstandard translations and therefore lie outside the separable row
algebras on which replica independence is known.

---

## 2. The conditional-independent unit-split lemma

The following probability lemma is the strongest exact consequence one
would obtain if a Smith split could be standardized.

### Lemma 2.1 (exact deterministic split)

Let `D,A_1,...,A_N` be sigma-fields in a probability space, and suppose
the `A_j` are conditionally independent over `D`.  Let `F_j` be
`A_j`-measurable unit-modulus functions and let `Z` be a `D`-measurable
unit-modulus function.  If

```text
product_j F_j=Z                                      (2.1)
```

almost surely, then every `F_j` is `D`-measurable.  More precisely, with
`f_j=E(F_j|D)`, one has `|f_j|=1` and `F_j=f_j` almost surely.

#### Proof

Conditional independence and (2.1) give

```text
Z=E(product_jF_j|D)=product_j f_j.                   (2.2)
```

Every `|f_j|<=1`, while the left side has modulus one.  Hence every
`|f_j|=1`.  Since

```text
E(|F_j-f_j|^2|D)=1-|f_j|^2,
```

each conditional variance is zero.  QED.

### Lemma 2.2 (quantitative deterministic split)

Under the same hypotheses, if

```text
||product_jF_j-Z||_2<=epsilon,                        (2.3)
```

then for every `j`

```text
||F_j-E(F_j|D)||_2^2<=2 epsilon.                      (2.4)
```

If `F_j` is only within `delta_j` in `L2` of an
`A_j`-measurable unit contraction, the same conclusion holds with
`epsilon` replaced by `epsilon+sum_j delta_j` and an inessential factor
two in the final distance estimate.

#### Proof

Conditional expectation is contractive, so

```text
||product_j f_j-Z||_2<=epsilon.                       (2.5)
```

Pointwise,

```text
1-product_j|f_j| <= |Z-product_jf_j|.
```

After integration the left side is at most `epsilon`.  Since
`product_l|f_l|<=|f_j|`,

```text
1-|f_j|^2 <=2(1-|f_j|)
           <=2(1-product_l|f_l|).
```

Taking expectations gives (2.4).  Replacing each factor by its nearby
unit contraction costs at most `sum_j delta_j` in the product by the
telescoping inequality.  QED.

### Application to stable replicas

Let

```text
C_a= sigma(theta_n P_a:n in Z)                        (2.6)
```

inside the separable stable-replica limit.  R-108/R-146 gives conditional
iid of the `C_a` over `D`.  Therefore, if every Smith factor
`chi_(a_jp_j)` in (1.4) belonged to `C_j`, Lemma 2.1 would put every one
of them in `D`.

There are two different possible consequences, and they must not be
confused.

* If `a_j` is a standard Laurent polynomial, then

  ```text
  chi_(a_jp_j)=product_(i=0)^(r-1)
                  theta_(h_(j,i)) chi_(a_j),          (2.7)
  ```

  with one fixed standard role observable `chi_(a_j)`.  A nonconstant
  diagonal value in (2.7) is a genuine norm-one typed off-diagonal
  relation; the R-105 norm-one theorem excludes it at the least failed
  order.  Thus a character-preserving bounded Smith certificate would
  close the route.
* Mere membership of an internal factor in `C_j` is weaker.  Its
  diagonal value can be an arbitrary autonomous full-coalition secret,
  not a rolewise character.  R-124/R-133 show that deterministic
  coalition data need not factor into typed phases.  Thus arbitrary
  `L2` standardization is not by itself the needed conclusion; the
  Laurent/role product structure must survive.

This distinction is important.  Internal Euclid supplies (1.4), while
conditional replicas supply Lemma 2.1 only on the standard algebras (2.6).
It supplies neither character-preserving standardization nor a fixed
finite role decoder.

---

## 3. Every useful cancellation is a self-dependent shift

The loss of conditional independence is forced combinatorially, not by a
poor choice of the Euclidean algorithm.

For a finite or internal set `A`, write

```text
p_A=sum_(a in A)u^a.
```

### Lemma 3.1 (collision equation)

Let `A,Q` be internal hyperfinite subsets of `*Z`.  A monomial contributed
by the translated copy `u^t p_A`, `t in Q`, cancels a monomial from the
copy `u^(t')p_A` if and only if

```text
t-t'=a'-a                                             (3.1)
```

for two distinct marked sites `a,a' in A`.  In particular, if

```text
(Q-Q) intersect ((A-A)\{0})=empty,                    (3.2)
```

then

```text
wt(p_A p_Q)=|A||Q|.                                   (3.3)
```

For several row shapes `A_j`, a cancellation between
`u^t p_(A_j)` and `u^(t')p_(A_k)` occurs exactly when

```text
t-t'=a_k-a_j                                         (3.4)
```

for marked sites `a_j in A_j`, `a_k in A_k`.

#### Proof

The two monomials are equal precisely when `t+a=t'+a'`, which is (3.1).
Over `F_2` equal monomials cancel in pairs.  Under (3.2) no two distinct
pairs `(t,a)` have the same sum, proving (3.3).  The same calculation gives
(3.4).  QED.

Equation (3.1) is the exact fresh-versus-aligned fork.

* At fresh translations, all physical cells remain separated.  Ordinary
  lower-order mixing and stable conditional replicas can be applied, but
  (3.3) says support only grows.
* Every translation that reduces Laurent support is a marked row
  difference.  The two translated check signs then share physical sites.
  They are moving observables depending on the row itself, so neither
  ordinary mixing nor replica conditional independence estimates their
  product.

The internal Euclidean algorithm is a sequence of such aligned
cancellations.  Rewriting it as a Smith matrix, a hyperfinite Bezout word,
or a lattice-kernel path does not alter (3.1).  In particular an internal
kernel relation for

```text
tau:*Z^(r-1)->*Z
```

closes only after following self-dependent edges.  Every fixed standard
prefix can be collision-free even though the hyperfinite endpoint is the
identity.

---

## 4. Hyperfinite martingale energy can escape completely

One might hope that the fixed standard output in (1.5) forces some
standard prefix of the Bezout word to carry a fixed amount of information.
The following exact model disproves that probability inference.

Fix an infinite hyperinteger `H`.  Conditional on a fair standard sign
`Z`, put the uniform law on two hyperfinite sign rows

```text
(A_1,...,A_H), (B_1,...,B_H)
```

subject only to

```text
product_(j=1)^H A_j B_j=Z.                            (4.1)
```

The law is invariant under every simultaneous permutation of the `H`
columns and under all permutations within either row which preserve the
single total parity constraint.

### Lemma 4.1 (standard-prefix invisibility)

For every standard `k`, the variables

```text
Z,(A_j)_(j<=k),(B_j)_(j<=k)                           (4.2)
```

are independent fair signs.  If

```text
F_k=sigma(A_j,B_j:j<=k),
```

then

```text
E(Z|F_k)=0                 for every standard k,      (4.3)
E(Z|F_H)=Z.                                          (4.4)
```

Thus the martingale energy is zero at every standard depth and equals one
at the hyperfinite endpoint.

#### Proof

After fixing any proper subset of the `2H` row bits and the value of `Z`,
at least one unrevealed bit can be chosen last to satisfy (4.1).  Every
assignment to the revealed bits therefore has the same number of
completions for each value of `Z`.  This proves (4.2)--(4.3).  Revealing
all bits makes (4.1) a decoder, proving (4.4).  QED.

The model also defeats the standard energy increment argument.  For the
internal filtration `(F_k)_(k<=H)`, monotonicity and

```text
sum_(k<H)
 ||E(Z|F_(k+1))-E(Z|F_k)||_2^2=1                     (4.5)
```

do not imply an appreciable increment at a standard `k`.  The whole mass
may sit at a nonstandard terminal layer, or may be spread into
infinitesimal increments over `H` layers.  Overspill cannot turn (4.4)
into a standard prefix statement because "the final hyperfinite
sigma-field" is external to the standard filtration.

Taking any standard number of independent copies of (4.1), conditional on
`Z`, leaves (4.3) unchanged.  Majority or empirical-law amplification
recovers `Z` only after using the full hyperfinite rows.  Hence conditional
iid replica amplification does not by itself convert a tail decoder into
a deterministic standard anchor factor.

The same construction admits threshold-two variants: encode a one-bit
secret into Shamir shares over an internal field of growing size and hide
each share as the total parity of a hyperfinite row.  Every pair of full
rows recovers the secret, while every standard collection of finite row
prefixes is iid and independent of it.  Thus using many pairwise-coprime
filters, each pair of which has a Bezout decoder, does not repair the
standardization step at the level of abstract conditional laws.

---

## 5. Frobenius rows: bounded word count still has moving geometry

Let `H` be a nonzero infinite hyperinteger and put

```text
p=1+u^H+u^(2H),       q=1+u^H.                        (5.1)
```

Then

```text
pq=1+u^(3H),                                           (5.2)
chi_p theta_H(chi_p)=G theta_(3H)G.                   (5.3)
```

Thus the binomial certificate uses only two row checks.  Nevertheless the
second check is at the aligned shift `H`; the two checks share the sites
`H` and `2H`.  Lemma 3.1 says this overlap is exactly why four sites
cancel.

Suppose both check signs have limiting mean `rho`, while twofold mixing
makes the endpoint moment in (5.3) zero.  The limiting two-sign law is then

```text
P(++ )=(1+2rho)/4,
P(+-)=P(-+)=1/4,
P(-- )=(1-2rho)/4.                                    (5.4)
```

It is a probability law exactly when

```text
|rho|<=1/2.                                           (5.5)
```

For strict inequality it has full support.  Hence a soft defect can pay
for the aligned cancellation by a negative covariance

```text
Cov(chi_p,theta_Hchi_p)=-rho^2                        (5.6)
```

without producing any two-point endpoint coefficient.  This is the sharp
bounded-certificate threshold already visible in R-084/R-149.

The nonmixing toral Frobenius process of R-148 realizes a common family of
such soft rows with every binomial coefficient zero.  R-142 realizes every
fixed finite Frobenius/Smith diagram inside one fixed mixing cyclic
automorphism when the observed sign moves with the stage.  Therefore a
claim based only on Euclidean depth, Bezout weight, positivity, or the
joint law of finitely many aligned checks is false.  The fixed standard
representative of `G` must be used in an infinite cross-scale statement.

R-148's oriented-complement identities are the same phenomenon in another
normalization: rerooting at a marked site cancels a binomial pair, but the
retained signal returns in the complete transformed parity.  No proper
subset receives it.

---

## 6. Bounded local multiplicity does not standardize a certificate

There is a possible refinement of Bezout weight which deserves a separate
audit.  Although a multiplier may contain very many translated rows, one
might hope to choose it so that each physical site participates in only a
bounded number of checks, and then apply replica decoding locally.  This
inference is false even with local multiplicity two, all lower site
marginals product, and arbitrarily many checks.

The construction is most transparent as an `r`-uniform incidence
hypergraph.  A vertex carries a fair sign `X_v`; an edge `e` carries its
check sign

```text
Y_e=product_(v in e)X_v.                              (6.1)
```

The mod-two boundary of a family of edges is the set of vertices of odd
degree, and the product of all check signs is the boundary character.

### Proposition 6.1 (degree-two soft Bezout networks)

Fix `r>=3` and `|rho|<=1/4`.  For arbitrarily large finite edge counts
there are an `r`-uniform hypergraph of maximum vertex degree two and a
probability law on its vertex signs with the following properties.

1. Every set of fewer than `r` vertex signs is iid fair.
2. Every edge check has `E Y_e=rho`.
3. If `r` is odd, the mod-two sum of all edges is one vertex.  If `r` is
   even, it is two vertices.  In both cases the boundary character has
   expectation zero.

Consequently, after assigning distinct superlacunary integer labels to the
vertices, the normalized edge polynomials are pairwise-separated
`r`-term filters, their monomial-translated sum is a singleton (odd `r`) or
a binomial (even `r`), every site has local multiplicity at most two, all
proper site laws are product, every row has the same soft coefficient
`rho`, and the proposed lower-order boundary coefficient is still zero.

#### Proof for the boundary gadget, odd `r`

Take three edges.  Apart from one boundary vertex `v`, split their pairwise
intersections into disjoint sets

```text
|C_12|=|C_13|=(r-1)/2,
|C_23|=(r+1)/2,                                       (6.2)
```

and put

```text
E_1={v} union C_12 union C_13,
E_2=C_12 union C_23,
E_3=C_13 union C_23.                                 (6.3)
```

Every internal vertex has degree two and `v` has degree one, so

```text
E_1 triangle E_2 triangle E_3={v}.                    (6.4)
```

Choose the check-syndrome law

```text
P(Y=y)=2^(-3)[1+rho(y_1+y_2+y_3)].                   (6.5)
```

It is nonnegative for `|rho|<=1/3`, its singleton moments are `rho`, and
all moments of order at least two are zero.  Given `Y`, choose the vertex
signs uniformly in the affine fiber of (6.1).  The three incidence rows
are linearly independent, so every syndrome is feasible and all fibers
have the same size.

Fourier duality says that a vertex character can have nonzero expectation
only if its support is a mod-two sum of incidence rows.  The nonzero row
sums have weights

```text
r,r,r, r+1,r+1,r-1,1,                                (6.6)
```

for coefficients
`100,010,001,110,101,011,111`, respectively.  The
weight-`r-1` and weight-one sums have syndrome moments zero by (6.5), while
the singleton rows of weight `r` have moment `rho`.  Hence every vertex
character of weight below `r` has mean zero, proving property 1, and
(6.4) has mean zero.

#### Proof for the boundary gadget, even `r`

Take a set `C` of `r-1` vertices and two additional vertices `v,w`, and
put

```text
E_1={v} union C,       E_2={w} union C.               (6.7)
```

The boundary is `{v,w}` and the maximum degree is two.  Give the two check
signs the law

```text
P(Y=y)=2^(-2)[1+rho(y_1+y_2)].                        (6.8)
```

This is nonnegative for `|rho|<=1/2`; both singleton means are `rho` and
the pair moment is zero.  Uniform lifting to the vertex fiber again makes
every vertex character of weight below `r` vanish: the only nonzero
incidence sums have weights `r,r,2`, and the weight-two sum has syndrome
moment zero.

#### Adding arbitrarily many checks

Use disjoint four-edge zero-boundary components.  Choose four disjoint
vertex groups `A,B,C,D`, with

```text
|A|=|D|=a,       |B|=|C|=r-a,       1<=a<r,          (6.9)
```

and edges

```text
A union B,  A union C,  D union B,  D union C.        (6.10)
```

Every vertex has degree two and the four incidence rows sum to zero.  On
the even-parity syndrome space `product_iY_i=1`, use density

```text
1+rho sum_(i=1)^4Y_i                                 (6.11)
```

relative to uniform measure.  It is nonnegative for `|rho|<=1/4`, every
singleton syndrome moment is `rho`, every pair moment is zero, every
triple moment is the remaining singleton mean, and the full moment is one.
The row-span characters are: a single row or its complementary triple,
both of vertex weight `r`; a pair, whose syndrome moment is zero; or all
four, whose vertex support is empty.  Thus every nonempty vertex character
of weight below `r` again has mean zero.  Independent disjoint copies of
this component add four checks at a time without changing the boundary or
the maximum degree.  This proves the proposition.  QED.

For `r=3`, the first gadget is the particularly simple identity

```text
(1+u^a+u^b)
 +u^a(1+u^(c-a)+u^(d-a))
 +u^b(1+u^(c-b)+u^(d-b))=1.                           (6.12)
```

The five physical sites `0,a,b,c,d` have degrees `1,2,2,2,2`.
Taking `0<<a<<b<<c<<d` makes all three normalized row shapes separated;
their collective gcd is one.  Formula (6.5) gives every row coefficient
`rho`, all one- and two-site marginals product, and zero singleton
boundary mean.

This does not construct a fixed-`T`, fixed-`G` counterexample.  It proves
the exact limitation of the proposed local argument.  Bounded incidence,
bounded multipliers (indeed monomials in (6.12)), proper-product site laws,
and a soft bias on every check do not force boundary bias.  The aligned
overlaps carry a finite full-support syndrome coupling.  R-134 can place
every fixed such diagram in mixing cyclic Markov approximants with moving
observables, so a successful use of local multiplicity must add an
infinite constant-origin compatibility theorem.

---

## 7. What gcd of the time vector does and does not add

For one row put

```text
d=gcd(h_1,...,h_(r-1)),
h_i=d k_i,
gcd(k_1,...,k_(r-1))=1.                               (6.1)
```

Transfer supplies a Smith matrix in `SL_(r-1)(*Z)` taking the exponent
vector to `(d,0,...,0)`.  Equivalently the internal lattice action

```text
S^v=theta_(sum_i v_i h_i)                             (6.2)
```

has a hyperinteger kernel of rank `r-2`.

If `d` is infinite, the standard copies

```text
theta_(nd)D,                  n in Z,                 (6.3)
```

are pairwise independent for distinct standard `n`, by ordinary mixing.
If `d` is a nonzero standard integer, `theta_d` is the standard mixing
power `T^d`.  Neither case bounds the internal coefficients `k_i` or the
length of a kernel word.

A kernel word gives a hyperfinite loop of powers whose endpoint is exactly
the identity.  Every fixed standard prefix may consist of mutually
separated powers, while closure occurs only after a nonstandard number of
steps.  Lemma 4.1 is the probability-theoretic normal form of the missing
inference: pair independence at every standard prefix and exact closure at
the hyperfinite endpoint are compatible.

In particular, one may not apply multiplicativity to weak limits along the
Euclidean word.  Nor may one use the mean ergodic theorem uniformly after
the current observable has become an internal moving character.  These are
the same moving-observable failures exhibited concretely by R-017/R-050 and
R-142.

---

## 8. Exact first unproved descent and audit

The Euclidean route would close if one could prove either of the following
strictly origin-sensitive statements.

1. **Character standardization.**  From an internal Smith split (1.4) with
   a nonconstant standard gcd character, extract one factor which is
   approximable by a fixed finite Laurent character of its standard row
   process, with an error tending to zero.
2. **Aligned-shift descent.**  Show that a nonzero fixed-sign row channel
   at infinitely many scales forces one aligned cancellation edge to have
   a nonzero coefficient represented by fixed standard observables of
   fewer than `r` separated roles.
3. **Tail-energy localization.**  Prove that the Bezout decoder energy has
   a positive standard martingale layer, in a way using both the fixed
   transformation and fixed sign and not shared by the hyperfinite parity
   model.

Lemma 2.1 would then turn a standardized split into deterministic diagonal
data; the role-character identity (2.7) and R-105 would exclude a
nontrivial norm-one sector.  Lemma 3.1 shows why ordinary mixing controls
only the no-cancellation side, and Lemma 4.1 shows why abstract
martingale/overspill arguments do not prove any of the three statements.

The simultaneous fixed clauses are essential.

```text
R-142: one fixed mixing T and exact internal Smith words,
       but the row sign is moving and stays distance one from D;

R-146: one fixed standard G and the complete conditional-iid replica law,
       but the role directions are free abelian and have no Smith kernel;

R-148: one fixed stationary G and all Frobenius/reroot identities,
       but the stress process is not mixing;

actual problem: fixed mixing T, fixed standard G, and the cyclic kernel
                must be used simultaneously.
```

No step above assumes bounded Euclidean depth, a mixing rate, uniformity
over moving observables, or multiplicativity through a weak limit.  The
first unproved clause is exactly the passage from an aligned internal tail
character to a fixed standard character.  Stating that all such tails are
trivial would already exclude the homogeneous least-order obstruction and
is therefore theorem-strength unless a new fixed-origin estimate is
provided.
