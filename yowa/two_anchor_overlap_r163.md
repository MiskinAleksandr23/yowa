# R-163: two-anchor coalitions, sunflower Bessel descent, and the target--overlap tradeoff

## 0. Scope and outcome

Assume that `r>=3` is a least failed mixing order and use the homogeneous
reduction of R-141.  Thus `T` is mixing through order `r-1`, `G` is one
fixed fair sign, and, after a common translation of every row,

```text
A_m={0,a_1(m),...,a_(r-1)(m)},       gap(A_m)->infinity,
chi_E=product_(n in E) U^nG,
E chi_(A_m)->rho!=0.                                      (0.1)
```

This note asks whether several re-rooted copies can be made to share two
or more literal anchors, so that products of their remote coalitions cancel
to a correlation of order below `r`.

There is one exact positive mechanism.

* If, for every fixed `N`, one can produce `N` bad rows with a common
  target anchor and remote coalition signs `H_(1,m),...,H_(N,m)` such that
  every pairwise symmetric difference contains fewer than `r` separated
  sites, then lower-order mixing makes the `H_(j,m)` asymptotically
  orthonormal.  Since every one has correlation `rho` with the same target,
  Bessel gives

  ```text
  N|rho|^2<=1.                                             (0.2)
  ```

  Arbitrary `N` gives `rho=0`.  A common remote core of size
  `floor(r/2)` is sufficient.  For `r=3` this is exactly a sunflower of
  triples with two common full-row anchors; for `r=4` it is a family of
  three-site coalitions with two common remote anchors.

The required sunflower is not supplied by off-diagonal provenance.

* Distinct translates of an allowed time row share two sites exactly when
  the corresponding rows contain an equal oriented difference.  There are
  pairwise-separated row families whose nonzero oriented differences are
  globally unique; any two distinct translates from the whole family then
  meet in at most one site.
* The complements of one row do have large literal overlap, but they
  predict different anchors.  Translating them so that they predict the
  same anchor replaces the small boundary by the symmetric difference of
  two complete translated rows, generically of size `2r-2`.  This is an
  exact target--overlap tradeoff, not a missing cancellation.
* Relative squaring over two anchors would impose a special conditionally
  independent coupling.  The actual synchronized overlap joining need not
  be that coupling.  A full-support two-row noisy-parity law keeps both row
  coefficients equal to `rho` and makes the lower boundary coefficient
  exactly zero whenever `2|rho|<=1`.
* More generally, every fixed finite contraction, restriction, or
  sunflower diagram is defeated after harmless Bernoulli dilution by the
  exact density `1+rho sum_e chi_e`.  Only an unbounded sunflower can beat
  the soft syndrome budget, and the global-Sidon geometry prevents one
  from being manufactured by translations alone.

For Frobenius triples there really are consecutive two-anchor overlaps.
Besides the sharp `|rho|<=1/2` two-row law, Section 8 gives one infinite
static model with pairwise-independent site signs, the same nonzero bias on
every Frobenius row, and zero moment for every product of two or more
consecutive row checks.  It is built from signs of a tridiagonal Gaussian
field and works for `|rho|<=1/3`.  Thus even the whole overlap chain does
not yield a static contraction.  The model is not a stationary mixing
`Z`-process and is used only as an exact audit of the proposed inference.

The net result is a fully quantified sufficient lemma, together with exact
countermodels to the two-row, finite-sunflower, random-restriction,
relative-square, XOR/Haar, and Frobenius-chain versions which do not prove
its infinite replication hypothesis.

All translations below are integer powers of the one fixed `T`.  Moving
translations are used only in exact finite-stage identities and never
passed through a weak limit.

---

## 1. Licensed translations and certified rows

For an integer set `E` write `E+t={n+t:n in E}`.  Invariance gives the
exact scalar identity

```text
E chi_(E+t)=E chi_E                                     (1.1)
```

for every integer `t`.  In particular `t=t_m` may depend on the row stage
in (1.1).  Multiplication of sign characters also gives the exact identity

```text
chi_E chi_F=chi_(E triangle F).                         (1.2)
```

These two uses of a synchronized moving shift are safe: they are
finite-stage equalities.

The following passages are not licensed when `t_m` moves:

```text
f_m weakly -> f   does not imply   U^(t_m)f_m weakly -> U^t f;
mixing of fixed f,h does not estimate <f_m,U^(t_m)h_m>;
a moving pair {n_m,n_m+d_m} is not one fixed block if |d_m|->infinity.
                                                               (1.3)
```

A **certified row** is a translate `A_(sigma(m))+t_m` of a cofinal
subsequence of (0.1).  Its top character still has limit `rho` by (1.1).
No other pasted or rescaled time set is certified by (0.1).

If a symmetric difference in (1.2) has a fixed cardinality `k<r` and its
distinct sites are pairwise separated, then mixing of order `k` is
licensed and its expectation tends to zero.  If instead it consists of
`r` moving clusters, or contains a block whose internal displacement
moves, lower-order mixing supplies no estimate.

Negative and interlaced times cause no change.  Common translation to put
one chosen anchor at zero is exact for arbitrary integers.

---

## 2. One row: overlap is available only with different targets

Fix one finite row

```text
A={a_0,...,a_(r-1)},       X_i=U^(a_i)G,
P=product_i X_i.                                           (2.1)
```

For each role let

```text
C_i=product_(k!=i)X_k.                                    (2.2)
```

Then, pointwise,

```text
X_i C_i=P,
C_i C_j=X_iX_j                    (i!=j).                (2.3)
```

Along the bad rows this says

```text
<X_i,C_i>->rho,
<C_i,C_j>->0.                                             (2.4)
```

The second limit is genuine twofold mixing.  Thus the complements have
maximal overlap `r-2`, and their product really lowers to two sites.  But
the `r` correlations in the first formula have the `r` different targets
`X_i`.  The two orthonormal families simply have limiting cross-correlation
matrix `rho I_r`, which is compatible with `|rho|<=1` and is realized by
the one-row noisy-parity law.

To compare predictors of one common target, translate the `j`th complete
row by

```text
t=a_i-a_j.                                               (2.5)
```

Then `U^tC_j` predicts `X_i`, and both scalar correlations are `E P`.
In Laurent notation, with `p=sum_k u^(a_k)`,

```text
supp(C_i)=p+u^(a_i),
supp(U^tC_j)=u^t p+u^(a_i),
supp(C_i U^tC_j)=p+u^t p.                               (2.6)
```

Thus target alignment removes the two omitted-target monomials but leaves
the symmetric difference of two complete translated rows.  The translate
`A+t` is known to meet `A` at `a_i`; for a Sidon row it meets nowhere else,
so (2.6) has exactly `2r-2` sites.  No order below `r` controls it.

Conversely, leaving the complements unshifted gives the binomial in (2.3)
but leaves their targets at `a_i` and `a_j`.  Therefore

```text
common target  + certified translation -> generically 2r-2 sites;
large overlap + two-site cancellation   -> different moving targets.
                                                               (2.7)
```

This is the same finite identity as the oriented-complement ledger of
R-148, now expressed as a common-target obstruction.

---

## 3. The exact sunflower--Bessel order-lowering lemma

The following statement uses moving coalitions directly; no weak limit of
the individual coalitions is required.

### Theorem 3.1 (common-target Bessel descent)

Let `N` be fixed.  For every `m` suppose there are certified `r`-rows

```text
E_(j,m)={0} union C_(j,m),       |C_(j,m)|=r-1,
1<=j<=N,                                                 (3.1)
```

such that

```text
E chi_(E_(j,m))->rho_j,                                  (3.2)
```

and, for every `j!=k`,

```text
D_(jk,m)=C_(j,m) triangle C_(k,m)                        (3.3)
```

is nonempty, has eventually constant cardinality below `r`, and its
distinct sites become pairwise separated.  Then

```text
sum_(j=1)^N |rho_j|^2<=1.                                (3.4)
```

In particular, if every `rho_j=rho`, then

```text
N|rho|^2<=1.                                             (3.5)
```

If such a diagram exists for every fixed `N`, then `rho=0`.

#### Proof

Put

```text
H_(j,m)=chi_(C_(j,m)).                                   (3.6)
```

Every `H_(j,m)` is a unit vector in real `L^2(mu)`, and (3.2) says

```text
<G,H_(j,m)>->rho_j.                                      (3.7)
```

For `j!=k`, (1.2), (3.3), and mixing of the already known order
`|D_(jk,m)|<r` give

```text
<H_(j,m),H_(k,m)>->0.                                   (3.8)
```

For arbitrary real coefficients `b_j`, Cauchy--Schwarz gives

```text
|sum_j b_j<G,H_(j,m)>|^2
 <= ||sum_j b_jH_(j,m)||_2^2.                           (3.9)
```

Taking `m->infinity`, the right side tends to `sum_j b_j^2`.  Hence the
linear functional `b|->sum b_j rho_j` has Euclidean norm at most one,
which is exactly (3.4).  Complex phases give the same proof if complex
unit observables are used.  QED.

### Corollary 3.2 (high-core sunflower criterion)

Suppose

```text
C_(j,m)=K_m disjoint-union P_(j,m),
|K_m|=q=floor(r/2),
|P_(j,m)|=r-1-q,                                      (3.10)
```

the petals are pairwise disjoint, and all points in two distinct petals
become pairwise separated.  Then

```text
|C_(j,m) triangle C_(k,m)|
 =2(r-1-floor(r/2))
 ={ r-2, r even,
    r-1, r odd. }                                      (3.11)
```

Thus Theorem 3.1 applies.  Arbitrarily many certified petals force
`rho=0`.

The full rows in (3.10) share the target `0` and the `q` remote core
sites.  The required number of shared remote coalition anchors is

```text
r=3: q=1;     r=4,5: q=2;     r=6,7: q=3;     etc.     (3.12)
```

Two common remote anchors therefore suffice only through `r=5`.  If two
`(r-1)`-site coalitions have exactly two common sites, their symmetric
difference has size `2r-6`, which is below `r` only for `r=4,5`, equals
`r` for `r=6`, and exceeds `r` thereafter.

Theorem 3.1 is a complete order-lowering lemma: it never forms a
`2r-2`-point correlation.  Its missing input is geometric replication of
the high-core sunflower by certified translates.

---

## 4. The cases `r=3` and `r=4` by hand

### 4.1 Triples

Suppose for every fixed `N` there are certified triples

```text
{0,a_m,b_(j,m)},       1<=j<=N,                        (4.1)
```

where all distinct `b_(j,m)` are mutually separated and separated from
`0,a_m`.  Put

```text
H_(j,m)=U^(a_m)G U^(b_(j,m))G.                         (4.2)
```

Every full row gives `<G,H_(j,m)>->rho`, while

```text
H_(j,m)H_(k,m)=U^(b_(j,m))G U^(b_(k,m))G.              (4.3)
```

Twofold mixing sends (4.3) to zero.  Hence `N|rho|^2<=1` and arbitrary
`N` is impossible when `rho!=0`.  Geometrically the full triples have the
two common anchors `0,a_m`.

For only two triples, no contradiction exists at small coefficient.  On
fair signs `A,B,C,D`, the density

```text
2^(-4)[1+rho ABC+rho ABD]                              (4.4)
```

is nonnegative exactly when `2|rho|<=1`.  Both triple moments equal
`rho`, every one- and two-site moment vanishes, and

```text
E(CD)=E[(ABC)(ABD)]=0.                                 (4.5)
```

Thus the relative-independent value `rho^2` for the endpoint pair is not
forced by two-anchor overlap.

### 4.2 Quadruples

For one bad quadruple, the two complements

```text
H_0=X_1X_2X_3,       H_1=X_0X_2X_3                    (4.6)
```

share the two anchors `X_2,X_3` and satisfy

```text
H_0H_1=X_0X_1.                                        (4.7)
```

But `H_0` predicts `X_0` and `H_1` predicts `X_1`.  This is (2.7) in the
smallest case where the phrase “two common coalition anchors” is literal.

The Bessel configuration instead consists of rows

```text
{0,a_m,b_m,c_(j,m)},       1<=j<=N.                    (4.8)
```

Their remote coalitions

```text
H_(j,m)=U^(a_m)G U^(b_m)G U^(c_(j,m))G                 (4.9)
```

share the two remote anchors `a_m,b_m`, predict the same target `G`, and
satisfy

```text
H_(j,m)H_(k,m)=U^(c_(j,m))G U^(c_(k,m))G.             (4.10)
```

Again Theorem 3.1 closes the diagram for arbitrary `N`.

For fixed `N` and `N|rho|<=1`, the exact law

```text
2^(-(N+3))[1+rho ABC sum_(j=1)^N D_j]                  (4.11)
```

has top moment `rho` on every row `{A,B,C,D_j}`, all proper site moments
zero, and every pair of coalition signs in (4.9) orthogonal.  Hence a
fixed number of overlapping quadruples cannot replace the arbitrary-`N`
hypothesis.

---

## 5. Two anchors cannot be forced by translating arbitrary separated rows

Two translated finite sets share two points only if they contain the same
oriented difference.  The following family makes that obstruction exact
at every pair of stages.

### Proposition 5.1 (globally Sidon separated rows)

Fix `r`.  Put

```text
S_m={2^(rm+i)-2^(rm):0<=i<r}.                           (5.1)
```

Then `0 in S_m`, `|S_m|=r`, and `gap(S_m)->infinity`.  Moreover, if

```text
(S_m+t) intersect (S_n+s)                              (5.2)
```

contains two distinct integers, then `m=n`, `t=s`, and the two translated
sets are identical.  Thus any two distinct translates from the whole
family meet in at most one point.

#### Proof

Every positive difference in `S_m` has the form

```text
2^(rm+j)(2^(i-j)-1),       0<=j<i<r.                   (5.3)
```

Its 2-adic valuation is `rm+j`, and its odd part determines `i-j`.
The exponent intervals `[rm,rm+r-1]` for different `m` are disjoint.
Consequently equality of two positive differences forces the same `m`,
the same lower index `j`, and the same upper index `i`.  The same holds for
oriented negative differences.

If two points are common in (5.2), subtracting their two equality
relations gives an equality of nonzero oriented differences.  The
preceding uniqueness forces the same two source points and `m=n`; either
common-point equality then gives `t=s`.  Finally the least positive gap in
`S_m` is at least `2^(rm)`, proving separation.  QED.

Proposition 5.1 is only a time-geometry stress family; it does not assert
that a bad transformation exists along these rows.  It proves that
pairwise separation and permission to take arbitrary integer translates
do not construct even the first two-anchor replica.  A successful use of
Theorem 3.1 must derive repeated differences or additional certified bad
shapes from the persistent correlation itself.

### 5.2 The ordinary Delta-system extraction has only the zero root

There is a complementary distinction between a fixed literal core and the
moving core required in Corollary 3.2.

### Lemma 5.2 (normalized Delta systems)

Let `(A_m)` be any sequence of `r`-sets containing zero and satisfying
`gap(A_m)->infinity`.  Every infinite Delta-system subsequence

```text
A_(m_j) intersect A_(m_k)=K              (j!=k)        (5.4)
```

has

```text
K={0}.                                                     (5.5)
```

In particular the usual infinite Delta-system lemma can extract rows with
pairwise disjoint remote petals, but cannot extract a second fixed literal
anchor.

#### Proof

Certainly `0 in K`.  If a fixed integer `h!=0` belonged to `K`, then
`0,h in A_(m_j)` for every `j`, so

```text
gap(A_(m_j))<=|h|                                        (5.6)
```

along an infinite subsequence, contrary to the hypothesis.  QED.

Equivalently, every fixed nonzero integer occurs in only finitely many
normalized rows.  A direct greedy extraction therefore makes their remote
parts pairwise disjoint.  But two such remote coalition signs have a
symmetric difference of size `2r-2`, not a proper order.  Delta-system
compactness produces precisely the wrong sunflower root.

The core `K_m` in (3.10) is allowed to move with the outer stage `m`.
Constructing it in a triangular family of certified rows requires several
cofinal row stages, after individual translations, to contain the same
moving differences.  That is a synchronized equality of internal gaps;
it is not supplied by Lemma 5.2, and Proposition 5.1 can forbid it for all
stages simultaneously.

### 5.3 Gram positivity produces correlation, not literal overlap

One might hope to begin with the one-common-anchor replicas, use positivity
to find a correlated pair, declare its common information to be a second
anchor, and iterate.  The first scalar conclusion is valid, but the last
step is not.

Suppose `H_(1,m),...,H_(N,m)` are unit coalition signs with

```text
<G,H_(j,m)>->rho.                                       (5.7)
```

Then

```text
||sum_j H_(j,m)||_2^2
 >= |<G,sum_jH_(j,m)>|^2,                               (5.8)
```

and hence

```text
liminf_m 1/(N(N-1)) sum_(j!=k)<H_(j,m),H_(k,m)>
 >=(N|rho|^2-1)/(N-1).                                 (5.9)
```

Thus many replicas force some nonzero pair product.  If their remote
supports are disjoint `(r-1)`-sets, however, that product is a character
on `2r-2` sites.  Formula (5.9) has increased the arity; it has not made
any two integer times equal.

The conditionally-iid extraction of R-146 gives the exact recursion.  In
its notation, remote row signs `H_a` satisfy

```text
E_D H_a=Q,             E Q=0,             <G,Q>=rho,
E_D product_(a in I)H_a=Q^|I|.                         (5.10)
```

At finite graph pullbacks, distinct labels have mutually separated
`(r-1)`-site supports.  Pair disjoint blocks recursively and put

```text
B_(d)=product_(a in I_d)H_a,       |I_d|=2^d.          (5.11)
```

Then the scalar coefficient and physical arity are

```text
b_d=E Q^(2^d),             s_d=2^d(r-1),              (5.12)
```

and

```text
b_1=E Q^2>=|rho|^2,
b_(d+1)=E (Q^(2^d))^2>=b_d^2>=|rho|^(2^(d+1)).        (5.13)
```

So the exact squaring recursion is

```text
(nonzero coefficient, arity s)
       -> (squared-or-larger coefficient, arity 2s).  (5.14)
```

Overlapping label sets cancel whole remote row blocks:

```text
H_IH_J=H_(I triangle J),
physical support size=(r-1)|I triangle J|.             (5.15)
```

The only nonempty block boundary below `r` has
`|I triangle J|=1`; its scalar mean is `E Q=0`.  An
incomplete physical row has conditional expectation zero by the complete-
row formula of R-146.  Hence the replica Gram algebra itself never creates
a second literal site anchor: it either keeps a zero one-block boundary or
retains signal while following the arity growth (5.14).  Replacing a
nonzero high-order scalar correlation by an “overlap variable” would be
exactly the unproved standardization step.

A fixed translation does not evade the proposition.  If `c!=0` is fixed,
the product of row characters on `S_m` and `S_m+c` consists eventually of
`r` clusters, each the fixed two-site block `G U^cG` translated by a point
of `S_m`.  Evaluating their product requires mixing of order `r`, exactly
the unavailable order.  If `c=c_m` moves, even the local block is not
fixed.

---

## 6. Relative squares, finite sunflowers, and random restrictions

### 6.1 Why the relative square is extra structure

Let two `r`-rows share a core of `k` sites.  Write their row characters as

```text
Z_1=A B_1,       Z_2=A B_2,                            (6.1)
```

where `A` is the core character.  A relative-independent gluing over the
core makes `B_1,B_2` conditionally iid.  If

```text
q(core)=E(B_1|core),                                   (6.2)
```

then it gives

```text
E(B_1B_2)=E q^2 >= (E A q)^2=rho^2.                    (6.3)
```

But an actual synchronized off-diagonal overlap is not a relative product
over its moving core.  At finite graph stages the core coordinates are
deterministically related orbit points; disintegration and the graph limit
cannot be interchanged.  Density (4.4) has the same two row coefficients
and makes the left side of (6.3) zero.

Even if (6.3) were licensed, multiplying the two rows leaves

```text
2(r-k)                                                  (6.4)
```

petal sites.  This is below `r` only when `k>r/2`.  For two common full-row
anchors it helps `r=3`, is exactly order `r` at `r=4`, and is above the
available range thereafter.  Relative squaring over two anchors therefore
has both a provenance gap and an arity gap.

### 6.2 Exact finite noisy-sunflower law

Let `e_1,...,e_N` be distinct `r`-subsets of a finite vertex set.  For
coefficients satisfying

```text
sum_j |alpha_j|<=1,                                    (6.5)
```

define

```text
dP/dP_0=1+sum_j alpha_j chi_(e_j),                     (6.6)
```

where `P_0` is the uniform product law on the vertex signs.  Then (6.6) is
nonnegative, and Fourier orthogonality gives

```text
E_P chi_(e_j)=alpha_j,
E_P chi_B=0 for every nonempty B not among the e_j.    (6.7)
```

In particular every set of fewer than `r` vertices is iid fair, even if it
is a small symmetric difference of many overlapping rows.  Taking
`alpha_j=rho` defeats every prescribed finite overlap or contraction
diagram once `N|rho|<=1`.

For two rows one can include a boundary coefficient.  If

```text
dP/dP_0=1+a chi_e+b chi_f+c chi_(e triangle f),        (6.8)
```

then the two row characters take the four sign pairs and positivity is
equivalent to

```text
1+c>=|a+b|,            1-c>=|a-b|.                    (6.9)
```

With `c=0`, this is exactly `|a|+|b|<=1`.  Thus the sharp two-equal-row
threshold is `|rho|<=1/2`.

The coefficient of a hypothetical least-order failure can always be made
arbitrarily small without changing the problem.  Append an independent
Bernoulli shift with a sign `Z_0` of mean `theta`, and replace

```text
(T,G) by (T times B, G Z_0).                            (6.10)
```

The new observable is again a centered sign, the product transformation
is mixing through every order already available, and at distinct row
times its top coefficient is exactly `theta^r rho`.  Hence no proof based
on a fixed number of overlaps or on a positive coefficient threshold can
close the conjecture.

### 6.3 Random restriction does not lower the pure top sector

The one-row limiting sign law is

```text
lambda_rho(x)=2^(-r)(1+rho product_i x_i).             (6.11)
```

For every function `F` on the cube,

```text
E_(lambda_rho)F=E_0F+rho hat(F)([r]).                  (6.12)
```

Therefore any randomized output which, conditional on its external
randomness, depends on a proper coordinate set has exactly the same law
under `lambda_rho` as under the product measure.  If a coalition product
does retain a `rho`-dependent moment, its pulled-back Fourier support uses
all `r` roles with odd incidence.  Calling the merged output a one- or
two-variable statistic does not change the fact that its orbit
implementation consumes the full moving row.

For several rows, (6.6) is the corresponding exact audit: every proper
boundary character produced by a fixed randomized restriction still has
zero mean.  A random restriction can reveal the top bit only by
conditioning on deleted moving roles, in which case those conditioners
restore the total arity to `r`.

---

## 7. Deterministic XOR and Haar tensor-code tests

Hard parity behaves differently from a soft full-support syndrome.  If a
Haar code imposes

```text
chi_e=1,       chi_f=1,                                (7.1)
```

then it also imposes

```text
chi_(e triangle f)=1.                                  (7.2)
```

Thus two hard `r`-rows whose symmetric difference is a nonempty separated
set of size below `r` immediately contradict lower-order mixing.  This is
why exact XOR intuition suggests an order-lowering lemma.

Independent coordinate noise does not repair this while retaining every
edge bias.  If `K` is Haar on the code, `Y_v=K_vN_v`, and every noise mean
`b_v=E N_v` on the used vertices is nonzero, then for every mod-two sum
`B` of code rows,

```text
E chi_B(Y)=product_(v in B)b_v !=0.                    (7.3)
```

In particular a proper boundary remains nonzero.  The additive law (6.6)
is not coordinatewise softening of one deterministic code; it stores the
different row syndromes in a full-support coupling with compensating
negative covariance.

The Haar tensor/simplex stress models evade (7.2) geometrically.  Their
distinguished `r`-lines are identical, disjoint, or meet in only one cell,
and every nonzero dual boundary has weight at least `r`.  A high-core
sunflower as in Corollary 3.2 would lower the dual distance and is therefore
absent.  Re-rooting a transverse line at its one intersection supplies a
common target but no second common remote anchor.

Consequently:

```text
hard XOR + high overlap       -> forbidden proper boundary;
Haar tensor code              -> avoids high overlap;
soft noisy syndrome coupling  -> permits high overlap finitely. (7.4)
```

Only an infinite high-core family defeats the last alternative by Bessel.

---

## 8. An infinite Frobenius overlap-chain countermodel

For the Frobenius triples

```text
p_k=1+u^(2^k)+u^(2^(k+1)),                             (8.1)
```

adjacent rows share the two sites `0,2^(k+1)` and

```text
p_k+p_(k+1)=u^(2^k)+u^(2^(k+2)).                       (8.2)
```

Thus twofold mixing makes the adjacent row-check product tend to zero.
Equations (6.8)--(6.9) give only the sharp bound

```text
|E chi_(p_k)|+|E chi_(p_(k+1))|<=1,                   (8.3)
```

so a common coefficient is allowed up to `1/2`.

The whole path of overlaps also admits a soft static completion.

### Proposition 8.1 (Gaussian-sign Frobenius chain)

For every `|rho|<=1/3` there are fair signs

```text
A,X_0,X_1,...                                           (8.4)
```

such that

1. every two distinct site signs in (8.4) are independent;
2. for every `k>=0`,

   ```text
   E(A X_k X_(k+1))=rho;                               (8.5)
   ```

3. if `Z_k=A X_kX_(k+1)`, then for every consecutive interval of length
   at least two,

   ```text
   E product_(k=a)^b Z_k=0.                            (8.6)
   ```

For strict `|rho|<1/3`, every finite sign pattern has positive
probability.

#### Proof

Put

```text
c=sin(pi rho/2),                 |c|<=1/2.             (8.7)
```

Let `(Y_j)_(j>=0)` be a centered Gaussian field with covariance

```text
E Y_jY_l=1_(j=l)+c 1_(|j-l|=1).                        (8.8)
```

The tridiagonal kernels are positive semidefinite because their spectral
density is `1+2c cos t>=0`.  Set `S_j=sign(Y_j)`.  The Gaussian arcsine
formula gives

```text
E S_jS_(j+1)=(2/pi)arcsin(c)=rho,
E S_jS_l=0                         if |j-l|>=2.         (8.9)
```

Let

```text
Z_k=S_kS_(k+1).                                         (8.10)
```

Then `E Z_k=rho`, while a consecutive product telescopes:

```text
product_(k=a)^b Z_k=S_aS_(b+1).                        (8.11)
```

It has mean zero when `b-a+1>=2` by (8.9).

Choose independent fair signs `A,X_0`, independent of the Gaussian field,
and define recursively

```text
X_(k+1)=A X_k Z_k.                                     (8.12)
```

Then `A X_kX_(k+1)=Z_k`, proving (8.5)--(8.6).  Also, for `i<j`,

```text
X_iX_j=A^(j-i) product_(k=i)^(j-1)Z_k.                 (8.13)
```

If `j-i` is odd, the independent fair factor `A` makes its mean zero.  If
`j-i` is even, the product in (8.13) has length at least two and (8.6)
applies.  Finally `AX_j` contains the independent fair factor `X_0`, so it
also has mean zero.  Fairness plus zero pair moment gives pairwise
independence.  For strict inequality the finite Gaussian covariance is
positive definite and every orthant has positive mass; the recursive lift
then has full support.  QED.

Identify `A` with the site `0` and `X_k` with the site `2^k`.  Proposition
8.1 gives the same nonzero top coefficient on every row (8.1), exact
product law on every proper subrow, and zero on every consecutive
Frobenius cancellation, however long.  Unused integer sites may be filled
with independent fair signs.

This law is not claimed to be shift invariant or to arise from a single
mixing automorphism.  It is an exact countermodel to any proof which uses
only the static infinite Frobenius overlap diagram, pairwise-independent
site marginals, and the identities (8.2).  A dynamical proof would still
have to exploit one fixed stationary `T,G` beyond these data.

---

## 9. General overlap counting and finite circuit obstruction

For two full `r`-rows with `k` common anchors, their character product has
`2(r-k)` sites.  For two remote coalitions of size `r-1` with `q` common
sites, their product has

```text
2(r-1-q)                                                (9.1)
```

sites.  These counts are exact when there are no additional coincidences.
They give the thresholds

```text
full rows lower order       iff k>r/2;
remote coalitions lower     iff q>(r-2)/2,
                            iff q>=floor(r/2).          (9.2)
```

Using three or more coalitions with only a two-site common core does not
improve this automatically.  Their product is the character of the
mod-two hypergraph boundary.  Any fixed circuit whose boundary has size
below `r` is covered by the additive syndrome law (6.6) after dilution:
all row means remain nonzero and that boundary mean is zero.  R-157 gives
explicit degree-two circuits with singleton or binomial total boundary for
every `r`, making the same point even with bounded local incidence.

An unbounded family can force a contradiction only when its overlap graph
has enough simultaneous orthogonality.  The high-core sunflower makes it
a complete graph and Theorem 3.1 applies.  A path, such as the Frobenius
chain, has no such Bessel growth; Proposition 8.1 realizes this distinction
exactly.

---

## 10. Surviving lemma, exact missing step, and quantifier audit

### Strongest rigorous lemma

Theorem 3.1 and Corollary 3.2 give a rate-free, arbitrary-coefficient,
ordinary-limit order-lowering criterion.  If a least-order bad sequence
admits arbitrarily large certified common-target sunflowers with
`floor(r/2)` common remote anchors, it cannot be bad.

### Exact unresolved step

One would have to derive those certified sunflowers, or another overlap
graph with vanishing handle capacity, from the fact that all rows come
from one fixed mixing `T` and one fixed sign `G`.  Pairwise separation does
not do it by Proposition 5.1.  Re-rooting one row gives overlap only for
different targets by (2.7).  Relative independence over a moving core is
not inherited by an off-diagonal graph limit.  No random restriction or
fixed finite circuit repairs these facts by Section 6.

This missing replication statement is strictly stronger than the static
pure-top joining identities and is not assumed here.  If proved for every
least-order defect it would, together with R-141 and Theorem 3.1, prove the
full conjecture by minimal failed order.

### Adversarial tests

1. **Noisy parity:** (4.4), (4.11), and (6.6) preserve every row bias and
   kill every proposed proper boundary for any fixed finite diagram after
   dilution.
2. **Deterministic XOR/Haar:** high overlap does force a proper hard
   boundary, but tensor/simplex codes avoid high overlap and general soft
   laws are not coordinatewise noise softenings of one Haar skeleton.
3. **Frobenius rows:** adjacent rows have literal two-anchor overlaps;
   Proposition 8.1 passes the entire static overlap chain with nonzero
   bias and all proper site marginals product.
4. **Global-Sidon times:** Proposition 5.1 prevents two-anchor translated
   replicas at the purely integer-geometric level.

### Quantifiers and convergence

1. `N` is fixed before `m->infinity` in Theorem 3.1.  Only after obtaining
   `N|rho|^2<=1` for every standard `N` is `N` allowed to grow.
2. Every application of lower-order mixing is to a set of at most `r-1`
   distinct pairwise-separated orbit sites.  No Cesaro, density-one, or
   subsequential-in-the-conclusion convergence is used.
3. Moving translations occur only in the exact identities (1.1), (1.2),
   and (2.6).  No moving observable is treated as fixed.
4. The finite and Gaussian laws are stress models for intermediate
   lemmas, not counterexamples to the target theorem.  Proposition 5.1 is
   a time-set geometry example, not a claimed bad mixing sequence.
5. The common-target sunflower criterion treats arbitrary integer times,
   including negative and interlaced ones, because all statements are
   invariant under common integer translation.
