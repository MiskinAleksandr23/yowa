# R-738: the set-partition address ladder and the true R-519 diagonal

## 0. Verdict

The normalized address interpolation has an exact finite-dimensional
calculus.  It also has a provenance break which is easy to hide if two
different diagonals are given the same name.

Let `R=2t>=6`, let `N=|W_d|`, and let

```text
E_d=binom(W_d,2),             M=|E_d|=N(N-1)/2.       (0.1)
```

For every partition `pi` of the `R` physical edge-role slots there is a
unit cumulative address vector `v_pi`.  For any two partitions,

```text
<v_pi,v_tau>
 =M^(|pi join tau|-(|pi|+|tau|)/2).                  (0.2)
```

Here `pi join tau` is the transitive closure of the two equality relations.
Consequently one adjacent block split has overlap `M^(-1/2)`.  The formula
comes entirely from the collision incidence shared by the two cumulative
supports.  Exact equality-pattern strata are orthogonal.

There are two relevant coarse nodes.

1. The R-737 extreme common-edge node has one block: all `R` role edges are
   equal.  It models the R-445 common-word/common-edge diagonal.
2. The protected R-519 Gram diagonal has `t` blocks: the ket and bra edge in
   pair `i` are equal, but the `t` arm edges are internally endpoint-disjoint.

For `t>=2` the internally disjoint R-519 diagonal is orthogonal to the
extreme common-edge node.  Thus R-519 positivity does not supply the first
coefficient of the extreme R-737 chain.  Its natural interpolation is the
shorter pair-splitting chain with `t` adjacent splits.

The physical normalization makes the obstruction sharper.  If `pi` has
`k` blocks, its unit-vector coefficient `Q_(d,pi)` is `M^((R-k)/2)` times
the literal R-519-weighted raw sum.  An adjacent split therefore changes
that factor by `sqrt(M)`.  Equality, or even an `o(1)` chronology error, for
the two unnormalized sums does not imply

```text
Q_(d,tau)-Q_(d,pi)=o(1).                             (0.3)
```

The actual one-`T` pure-power alignment of R-732, the R-724 Gram identities,
and the summable chronology theorem of R-732 do not provide this
normalization-compensating identity.  A finite conditional-expectation Gram
stress has unit energy at the pair diagonal and energy `M^(-j)` after `j`
splits.  Hence positivity, PSD, and conditional-expectation structure alone
permit the full dimension loss.

The earliest missing physical gate is now typed precisely:

```text
marked R-445/R-519 origin
 -> a positive, correctly normalized pi_pair coefficient;       OPEN

positive pi_pair coefficient
 -> total normalized pair-rematching influence o(1);            OPEN

the two gates + the R-737 complexity hypotheses
 -> positive discrete coefficient -> CI contradiction.         PROVED
                                                               conditionally
```

R-738 proves the partition, incidence, normalization, and finite-stress
statements.  It does not prove either open origin arrow, construct a bad
one-`T` row, or settle multiple mixing.

---

## 1. Unit cumulative partition vectors

Index the R-519 edge-role slots by

```text
S={0,1} times [t],                                   (1.1)
```

where `0,1` are the ket and bra arms.  For a partition `pi` of `S`, write
`B_pi(a)` for the block containing `a` and set

```text
v_(N,pi)
 =M^(-|pi|/2)
   sum_((e_B)_(B in pi) in E_d^|pi|)
      tensor_(a in S) delta_(e_(B_pi(a))).           (1.2)
```

The blocks and tensor slots retain their physical labels.  Even when two
different blocks are assigned the same edge, the assignment is recovered
from its tensor coordinates.  Hence the `M^|pi|` summands are distinct
orthonormal basis tensors and

```text
||v_(N,pi)||_2=1.                                    (1.3)
```

### Lemma 1.1 (exact overlap)

For partitions `pi,tau` of `S`,

```text
<v_(N,pi),v_(N,tau)>
 =M^(|pi join tau|-(|pi|+|tau|)/2).                  (1.4)
```

In particular, if `tau` is obtained from `pi` by splitting one block into
two, then

```text
<v_(N,pi),v_(N,tau)>=M^(-1/2).                       (1.5)
```

#### Proof

A tensor belongs to both sums exactly when its edge labels are constant on
every block of both partitions.  Equivalently, they are constant on the
blocks of the transitive equality closure `pi join tau`.  There are
`M^|pi join tau|` such tensors.  Multiplying their two coefficients proves
(1.4).  Under one split, `pi join tau=pi` and `|tau|=|pi|+1`, giving (1.5).
QED.

The vectors in (1.2) are cumulative incidence vectors, not exact equality
kernels.  If `Eq(e)` is the exact partition of `S` induced by equality of
the role-edge labels and

```text
u_tau=(M)_(|tau|)^(-1/2)
       sum_(Eq(e)=tau) delta_e,                       (1.6)
```

then the `u_tau` are orthonormal and

```text
v_(N,pi)
 =sum_(tau obtained by merging blocks of pi)
    sqrt((M)_(|tau|)/M^|pi|) u_tau.                  (1.7)
```

Thus (1.5) is precisely shared collision mass.  If one instead removes all
new collisions after each split, adjacent exact strata have disjoint
support and zero overlap.  No Markov transition from one exact physical
incidence type is hidden in (1.5).

---

## 2. The global CI endpoint

Let `CI_(N,R)` be the set of ordered `R`-tuples of unordered edges whose
`2R` endpoints are all distinct.  Its exact cardinality is

```text
C_(N,R)=|(CI_(N,R))|=(N)_(2R)/2^R.                  (2.1)
```

Let `pi_disc` be the discrete partition and put

```text
z_(M,R)=v_(N,pi_disc),
z_CI=C_(N,R)^(-1/2) sum_(e in CI_(N,R))delta_e.      (2.2)
```

Then

```text
<z_(M,R),z_CI>=sqrt(C_(N,R)/M^R),                    (2.3)
||z_(M,R)-z_CI||_2^2
 =2-2sqrt(C_(N,R)/M^R) ->0                           (2.4)
```

for fixed `R` as `N->infinity`.  This is the exact sense in which collision
removal leaves the finest flat vector unchanged asymptotically.

Every nondiscrete partition has a block containing at least two role slots.
Every tensor in its support repeats one entire edge, hence repeats both
endpoints.  Therefore

```text
Proj_CI v_(N,pi)=0             if |pi|<R.             (2.5)
```

Equations (2.4) and (2.5) must not be combined into an interpolation by
continuity: the norm jump occurs only at the discrete node.  R-478 removes
incidence sectors from a fully expanded physical sum; it does not map a
unit nondiscrete address vector to `z_CI`.

---

## 3. The extreme chain and the R-519 pair chain

### 3.1 Extreme common-edge chain

Choose any ordering of `S` and define

```text
pi_k={{1},...,{k-1},{k,...,R}},          1<=k<=R.    (3.1)
```

Then `pi_1` is the one-block common-edge node and `pi_R=pi_disc`.  Lemma 1.1
gives

```text
<v_(pi_k),v_(pi_(k+1))>=M^(-1/2),
<v_(pi_1),v_(pi_R)>=M^((1-R)/2).                     (3.2)
```

For the positive rank-one contraction

```text
P_all=|v_(pi_1)><v_(pi_1)|,                          (3.3)
```

the energy at node `k` is

```text
<v_(pi_k),P_all v_(pi_k)>=M^(-(k-1)).                (3.4)
```

This is the R-737 chain.  Its first node is a useful extreme stress, but it
is not the protected Gram diagonal in R-519.

### 3.2 The true protected pair diagonal

Define

```text
pi_pair={{(0,i),(1,i)}:i in [t]},       |pi_pair|=t. (3.5)
```

The cumulative vector `v_(N,pi_pair)` permits coincidences and shared
endpoints between different `i`.  The literal protected R-519 Gram diagonal
uses the internally endpoint-disjoint arm index set

```text
A_(N,t)={(e_1,...,e_t): the 2t endpoints are distinct},
D_(N,t)=|A_(N,t)|=(N)_(2t)/2^t,                      (3.6)
```

and its unit address vector is

```text
b_pair^disj
 =D_(N,t)^(-1/2)
   sum_((e_i) in A_(N,t))
     tensor_(i=1)^t(delta_(e_i) ket tensor delta_(e_i) bra). (3.7)
```

The exact comparisons are

```text
<b_pair^disj,v_(N,pi_pair)>=sqrt(D_(N,t)/M^t)->1,    (3.8)
<b_pair^disj,v_(N,pi_1)>=0                 (t>=2),   (3.9)
<b_pair^disj,z_CI>=0.                                (3.10)
```

Equation (3.8) only removes internal arm collisions.  Equation (3.9) says
that an internally disjoint tuple of at least two edges cannot have one edge
in every role.  Equation (3.10) says that the ket/bra repetitions still keep
the protected diagonal outside the global CI endpoint.

Thus the R-445 common-configuration diagonal, the R-519 protected pair
diagonal, and the R-516 global CI endpoint are three different incidence
types.

### 3.3 Pair-by-pair splitting

For `0<=j<=t`, let `sigma_j` split the ket and bra slots of the first `j`
pairs and leave the remaining pairs matched.  Then

```text
sigma_0=pi_pair,       sigma_t=pi_disc,
|sigma_j|=t+j.                                       (3.11)
```

The exact cumulative-vector ledger is

```text
<v_(sigma_j),v_(sigma_(j+1))>=M^(-1/2),              (3.12)
<v_(pi_pair),v_(sigma_j)>=M^(-j/2),                  (3.13)
<v_(pi_pair),z_(M,R)>=M^(-t/2).                      (3.14)
```

For the physical restricted start,

```text
<b_pair^disj,v_(sigma_j)>
 =sqrt(D_(N,t)) M^(-(t+j)/2),                        (3.15)
|<b_pair^disj,v_(sigma_j)>|^2
 =D_(N,t)M^(-(t+j)).                                 (3.16)
```

Hence the rank-one stresses based on `v_(pi_pair)` and `b_pair^disj` give

```text
<v_(sigma_j),|v_(pi_pair)><v_(pi_pair)|v_(sigma_j)>
 =M^(-j),                                            (3.17)

<v_(sigma_j),|b_pair^disj><b_pair^disj|v_(sigma_j)>
 =D_(N,t)M^(-(t+j))=(1+o_R(1))M^(-j).               (3.18)
```

The loss is already `M^(-1)` at the first split.

---

## 4. Exact R-519 normalization

Retain the R-737 convention

```text
c_N=2sqrt(M)/N=sqrt(2(N-1)/N).                       (4.1)
```

Let `Gamma_d(e_a:a in S)` be one literal chronological R-519 coefficient
field with all arm, role, cut, and payload labels frozen.  For a partition
`pi` with `k=|pi|` blocks define its unit address coefficient

```text
Q_(d,pi)
 =(c_N sigma^2)^R M^(-k/2)
   sum_((e_B)_(B in pi) in E_d^k)
     Gamma_d(e_(B_pi(a)):a in S).                   (4.2)
```

At the discrete partition the scale is exactly physical:

```text
(c_N sigma^2)^R M^(-R/2)=(2sigma^2/N)^R.            (4.3)
```

For every partition also define the literal R-519-weighted raw sum

```text
S_(d,pi)
 =(2sigma^2/N)^R
   sum_((e_B) in E_d^k)Gamma_d(e_(B_pi(a)):a in S).  (4.4)
```

Then

```text
Q_(d,pi)=M^((R-k)/2) S_(d,pi),
S_(d,pi)=M^(-(R-k)/2) Q_(d,pi).                     (4.5)
```

If `tau` is one adjacent split of `pi`, the normalized stability assertion
is therefore

```text
M^((R-k-1)/2)S_(d,tau)
 -M^((R-k)/2)S_(d,pi)=o(1).                         (4.6)
```

Even the exact equality `S_(d,tau)=S_(d,pi)` would normally make the first
term only `M^(-1/2)` times the second.  What is needed is a physical
amplification

```text
S_(d,tau) approximately sqrt(M) S_(d,pi)             (4.7)
```

at the appropriate vanishing raw scale.  This is why an unnormalized
rematching statement does not solve the problem.

For the internally disjoint protected diagonal, set

```text
Qhat_(d,pair)
 =(c_N sigma^2)^R D_(N,t)^(-1/2)
   sum_((e_i) in A_(N,t))Gamma_d(e_1,e_1,...,e_t,e_t), (4.8)

That_(d,pair)
 =(2sigma^2/N)^R
   sum_((e_i) in A_(N,t))Gamma_d(e_1,e_1,...,e_t,e_t). (4.9)
```

Since `R=2t`,

```text
Qhat_(d,pair)=M^t D_(N,t)^(-1/2) That_(d,pair),
That_(d,pair)=sqrt(D_(N,t))M^(-t) Qhat_(d,pair).     (4.10)
```

R-519 proves positivity of the protected Gram completion and bounds its
literal physical diagonal aggregates; it does not give a depth-independent
lower bound for the unit coefficient in (4.8).  Passing from a nonzero
fixed inherited sector to (4.8) is a moving-flat lower-angle assertion.
That is a provenance gate, not a normalization convention.

---

## 5. What the current one-`T` theorems do and do not imply

### 5.1 Pure powers align chronology, not equality partitions

R-732 proves that independently nested weak limits of pure powers of the
same Koopman operator align because their exponents add.  An adjacent move
`pi -> tau` does something different: it replaces one repeated edge label
by a new independently summed edge label and changes the unit normalization
by `M^(-1/2)`.  It is not a permutation of nesting order for the same pure
power word.  Therefore the automatic one-`T` part of R-732 gives no instance
of (4.6).

### 5.2 R-724/R-727 Gram positivity has no split-angle lower bound

R-724 gives exact residual-PSD relations between a finite licensed
mixed-anchor catalogue.  It does not identify adjacent address partitions
or couple the `M` new edge choices introduced by a split.  R-727 proves the
matching finite obstruction: even prescribed grouped Gram data admit zero
energy in a complete flat history direction.  The rank-one contractions in
(3.17)--(3.18) are already PSD and show the same loss in the present type.

This does not claim that the finite stress realizes every R-724 marginal in
one law.  It shows only that the consequences actually exported from those
reports--positivity and finite Gram compatibility--do not imply a positive
address-rematching angle.

### 5.3 Summable chronology still needs a normalized lower frame

The second theorem of R-732 can exchange adjacent moving limits when the
response-weighted cross densities lie in a common compact Rajchman envelope;
an all-depth schedule additionally needs a summable modulus.  Even perfect
control of an unnormalized chronological sum leaves the factor in (4.5)
untouched.  R-732 itself requires that the physical lower frame survive the
summable ledger.  No compact envelope or lower frame for the family
`Q_(d,sigma_j)` has been extracted from the marked row.

Thus R-732 may become a chronology component after a normalized address
intertwiner is supplied.  It does not supply that intertwiner.

---

## 6. Finite conditional-expectation stress

The dimension loss is compatible with an actual finite conditional
expectation at the Gram level.  Let `L` be either `M^t`, indexing all arm
edge tuples, or `D_(N,t)`, indexing the internally disjoint tuples.  On

```text
Omega={-1,1}^L                                      (6.1)
```

with uniform measure, let `(X_alpha)_(alpha<=L)` be the coordinate signs,

```text
S_L=sum_alpha X_alpha,       C=E[ . | sigma(S_L)].  (6.2)
```

Exchangeability gives the exact identity

```text
C X_alpha=S_L/L.                                    (6.3)
```

Consequently, on the first-chaos span of the orthonormal `X_alpha`,

```text
<X_alpha,C X_beta>=1/L,
C|_(first chaos)=|L^(-1/2)1><L^(-1/2)1|.            (6.4)
```

Under the identification of these coordinates with the pair-equal address
basis, (6.4) is exactly `|v_(pi_pair)><v_(pi_pair)|` in the unrestricted
case and `|b_pair^disj><b_pair^disj|` in the restricted case.  Thus
(3.17)--(3.18) occur in a finite probability model whose operator is an
orthogonal conditional expectation.  All functions are bounded because
the space is finite.

The conditional expectation has a nonlinear range outside first chaos;
only its invariant first-chaos compression is asserted to be rank one.
The model is a static implication stress for conditional-expectation/PSD
Gram information.  It is not claimed to be a proper-product hierarchy, a
stationary one-`T` off-diagonal cluster, or a simultaneous realization of
the full R-724/R-727 catalogue.

---

## 7. The first exact missing identities

The origin route has two ordered gates.

### Gate P0: correct starting-node provenance

From the marked R-445 coefficient and the actual protected R-519 square,
one must first produce a single chronological coefficient field, fixed cut
and fixed compiler for which

```text
Re Q_(d,pi_pair)>=epsilon>0                          (7.1)
```

along an infinite depth set, after licensing removal of the internal arm
collisions in (3.8).  Equivalently one may start with (4.8), provided the
same compiler controls the asymptotic replacement by `v_(pi_pair)`.

Neither positivity of `That_(d,pair)` nor a positive coefficient at the
one-block common-edge node is (7.1): the former has the vanishing physical
factor (4.10), while the latter is support-disjoint from (3.7).  This is the
earliest missing provenance statement.

### Gate P1: normalized adjacent rematching

Conditional on P0, the first missing transition identity is, for
`0<=j<t`,

```text
Q_(d,sigma_(j+1))-Q_(d,sigma_j)=o(1),                (7.2)
```

uniformly enough that

```text
I_d^pair
 =sum_(j=0)^(t-1)|Q_(d,sigma_(j+1))-Q_(d,sigma_j)|
 ->0.                                                (7.3)
```

In literal raw normalization, (7.2) is exactly

```text
M^((R-t-j-1)/2)S_(d,sigma_(j+1))
 -M^((R-t-j)/2)S_(d,sigma_j)=o(1).                  (7.4)
```

No registered one-`T` identity has the form (7.4).  If P0, P1, and the
fixed bounded local-projective compiler hypotheses of R-737 were proved,
telescoping would give a positive discrete coefficient.  R-478 would remove
its remaining cross-role endpoint collisions, and R-733/R-506/R-516 would
force the CI endpoint to zero.  That conditional closing argument is valid;
the two origin gates are open.

---

## 8. Scope ledger

```text
unit set-partition norm and join-overlap formula;              PROVED
exact collision-stratum decomposition;                         PROVED
global CI count and nondiscrete CI-disjointness;                PROVED
extreme and pair-splitting overlaps/energies;                   PROVED
true protected R-519 pair diagonal distinguished from pi_all;  PROVED
exact Q versus raw R-519 normalization;                         PROVED
finite conditional-expectation rank-one stress;                PROVED

R-732 pure powers / compact chronology
 -> normalized adjacent split stability;                        NOT PROVED
positivity/finite Gram consequences exported by R-724/R-727
 -> positive split angle;                                      FALSE
                                                                  in type
marked origin -> positive normalized pi_pair coefficient;       OPEN
marked origin -> total pair-rematching influence o(1);          OPEN
```

The companion checker is
`verify_r738_set_partition_address_ladder.py`.  It uses exact integer and
rational arithmetic to verify the partition overlaps, equality-incidence
counts, CI counts, both chains, R-519 scale ratios, and the finite
conditional-expectation compression.

**Status:** candidate primary report pending independent hostile audit.
