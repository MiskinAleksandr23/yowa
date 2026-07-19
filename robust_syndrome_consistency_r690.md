# R-690 — robust consistency of several moving syndrome fields

## 0. Scope and exact verdict

This branch starts after the audited homogeneous centered-sign reduction at
a least failed order.  Thus there is one fixed stationary sign process

```text
X_n=X_0 o T^n,                 E X_0=0,
```

of one mixing automorphism, and normalized Laurent polynomials

```text
P_m=sum_(a in S_m) u^a,        |S_m|=r,
sep(S_m)->infinity,
c(P_m):=E chi_(P_m)(X)->rho!=0.                         (0.1)
```

All nonempty proper subchecks of `P_m` have expectation tending to zero.
The purpose here is to use information which is present only because all
the syndrome fields

```text
Y_m=Phi_(P_m)X
```

coexist in the same process.  In particular they obey every Laurent
syzygy, not merely their separate one-row moment conditions.

The exact conclusions are these.

1. The cross-shape identity

   ```text
   Phi_(P_l)Y_m=Phi_(P_m)Y_l                              (0.2)
   ```

   is pointwise and contains at most `2r` raw syndrome occurrences.  It is
   a **zero-boundary** identity.  The law on those `2r` occurrences can
   satisfy (0.2) and give every occurrence any prescribed common mean in
   `[-1,1]`.  Thus the commutator itself does not propagate a soft mean to
   a proper character.

2. For every finite catalogue of `r`-term shapes, there is a number
   `epsilon_C>0` such that every signed `|rho|<epsilon_C` is realized by a
   primitive finite-state Markov sign process in which every catalogue row
   has exactly the law

   ```text
   2^(-r)(1+rho product_i x_i).                         (0.3)
   ```

   All proper row moments vanish exactly, every top moment is exactly
   `rho`, and all cross-shape syzygies hold automatically.  The proof uses
   the exact translation-orbit Walsh moment map; its integrated covariance
   Hessian at fair Bernoulli is literally the identity.  This is an
   application of the registered R-188 local stationary extension theorem,
   not a new global compactness result.

3. A length-`k` parity certificate can force a centered proper boundary
   only above the exact threshold

   ```text
   |rho|>1-1/k.                                         (0.4)
   ```

   Below that threshold there is an explicit correlated-error law with
   every check mean `|rho|` and with fair certificate parity.  More
   generally, for the actual (unreoriented) syndrome signs with nonnegative
   means and logical relative coset distance `delta`, the first-moment
   threshold is `rho>1-delta`; for a coordinate-transitive code this
   threshold is sharp.  A negative favored orientation requires the
   corresponding affine-coset distance and is not silently assigned the
   same `delta`.  Arbitrarily many alternative paths of length `k` do not
   improve the positive-bias linear-code threshold.

4. The usual bounded-degree obstruction persists even when the number of
   shape types grows.  If `M` weight-`r` shapes are each supplied with `K`
   translated checks, then any fixed nonzero physical character which is
   determined by those syndromes has relative coset distance at most

   ```text
   delta<=r/K,                                          (0.5)
   ```

   independently of `M`.  This is the growing-catalogue version of R-039's
   fixed-family degree bound.  It rules out balanced common-shift
   replication as an error-correcting amplifier.  It does not rule out a
   genuinely anchored catalogue having only one specially aligned check
   of each of infinitely many different types.

5. Noetherianity and gcd stabilization for each fixed finite catalogue do
   not control the occurrence norm of a Bezout or binomial certificate.
   The separated Sidon trinomials

   ```text
   P_N=1+u^N+u^(N^2)                                   (0.6)
   ```

   already require at least `N` row occurrences in any one-row binomial
   certificate.  For `N=2^k`, the registered exact value is `3^k-1`.
   Four-term and arbitrary-`r` superlacunary examples have the same
   divergence.  Therefore a certificate necessarily multiplies the soft
   signal along an unbounded number of checks in the adversarial family.

6. After a finite catalogue is frozen, ordinary twofold mixing legitimately
   supplies arbitrarily many nearly uncorrelated **outer translates of the
   whole catalogue**.  Their logical endpoints are translated as well.
   Aligning those endpoints again destroys the freely chosen shift and
   reintroduces moving readers.  The legal common-shift extraction therefore
   concentrates an empirical error ledger but cannot turn its many moving
   logical bits into one fixed two-point witness.

7. The asymmetric anchored regime also has an exact finite stress for every
   strict softness: a star of arbitrarily many disjoint remote petals has
   iid biased syndrome signs, canonical pure-top law on every row, and a
   fair anchor.  Its remote-petal majority predicts the anchor, but the
   decoder and every petal reader grow with the catalogue.  Thus even
   independence of the anchored syndrome **signs** is not itself a fixed
   mixing witness.

The surviving frontier is an origin-specific theorem for an anchored,
growing collection of genuinely different shapes: it would have to rule
out correlated syndrome errors or produce one fixed proper reader without
paying the growing certificate norm.  None of the exact syzygy, finite
Gibbs, Noetherian, replica, or code-distance facts below supplies that
theorem.  No unrestricted order descent is claimed in this report.

All polynomial algebra below is over

```text
R=F_2[u,u^(-1)].
```

Negative exponents are allowed throughout.  Multiplication by a Laurent
monomial merely translates a character and will be used only to choose a
finite-support representative with minimum exponent zero.

## 1. Fourier and cellular identities

For a finite Laurent polynomial `A`, write

```text
chi_A(X)=product_(a in supp A) X_a,
(Phi_A X)_n=chi_(u^n A)(X).                            (1.1)
```

Addition of polynomials is symmetric difference of supports.  Directly
from (1.1),

```text
chi_(A+B)=chi_A chi_B,
Phi_A Phi_B=Phi_(AB).                                  (1.2)
```

The second identity includes every cancellation mod `2`: at coordinate
`n`, both sides are the product of `X_(n+a+b)` over pairs `(a,b)`, and a
site survives precisely when it has odd multiplicity.

Consequently, for any two rows,

```text
Phi_(P_l)Y_m
 =Phi_(P_l P_m)X
 =Phi_(P_m P_l)X
 =Phi_(P_m)Y_l.                                       (1.3)
```

In coordinates this says

```text
product_(a in supp P_l) Y_m(n+a)
 =product_(b in supp P_m) Y_l(n+b).                   (1.4)
```

Moving the right side to the left gives a parity relation among at most
`2r` raw syndrome signs.  Repeated identical occurrences cancel.  The
boundary in the original `X` variables is zero; (1.4) is not a binomial or
a proper-role output.

### Proposition 1.1 (one commutator accepts every soft mean)

Let `k=2r`, so `k` is even.  For every `rho in (-1,1)` there is a strictly
positive probability law on signs `Z_1,...,Z_k` such that

```text
product_(i=1)^k Z_i=1 almost surely,
E Z_i=rho                 for every i.                (1.5)
```

The endpoints `rho=+/-1` are obtained by the all-plus/all-minus point
masses.

**Proof.**  On the even-parity subgroup put

```text
nu_theta(z)=Z(theta)^(-1)
 exp(theta sum_i z_i) 1_(product_i z_i=1).            (1.6)
```

It is exchangeable.  Its common mean `m(theta)` is continuous, and

```text
k m'(theta)=Var_(nu_theta)(sum_i Z_i)>0               (1.7)
```

for finite `theta`, because the support contains vectors having different
numbers of negative coordinates.  Since `k` is even, both the all-plus and
all-minus vectors lie in the support, so `m(theta)->+/-1` as
`theta->+/-infinity`.  There is a unique `theta` with `m(theta)=rho`.
QED.

This is a static stress, not a realization of the whole infinite field.
Its exact role is narrower: no argument may infer a proper coefficient
from one Koszul/commutator relation and the one-coordinate syndrome means.

## 2. Exact finite-catalogue stationary realization

This section records the strongest finite consistency audit in the precise
form needed here.

Fix nonzero weight-`r` Laurent polynomials

```text
P_1,...,P_M.                                           (2.1)
```

For every `j`, take every nonempty subpolynomial of `P_j`.  Identify two
such polynomials when one is a Laurent translate of the other, and choose
the unique representative whose minimum exponent is zero.  Let

```text
C={A_1,...,A_s}                                       (2.2)
```

be the resulting set of distinct translation-orbit representatives.
Mark an orbit as top if it contains some `P_j`; otherwise it is proper.
This marking is unambiguous: translation preserves support cardinality,
whereas a top row has cardinality `r` and a proper subcheck has cardinality
at most `r-1`.  Different top rows in the same orbit are deliberately
deduplicated and receive the same requested moment.

### Theorem 2.1 (finite catalogue with exact pure-top row laws)

There is `epsilon_C>0` such that, for every real signed
`|rho|<epsilon_C`, a two-sided stationary full-support primitive
finite-state Markov sign process `X` satisfies

```text
E chi_A(X)=rho,       A in C top,
E chi_A(X)=0,         A in C proper.                  (2.3)
```

It follows that every displayed `P_j` row has exactly the probability law

```text
P((X_a)_(a in supp P_j)=x)
 =2^(-r)(1+rho product_a x_a).                        (2.4)
```

The process is exponentially mixing and hence mixing of every finite
order.  All identities (1.3) hold pointwise.

**Proof.**  Let `D=max_i max supp(A_i)` and use the finite-range potential

```text
phi_lambda(x)=sum_(i=1)^s lambda_i chi_(A_i)(x).       (2.5)
```

Its transfer matrix acts on binary words of length `D`.  The allowed edges
are the de Bruijn transitions and every allowed edge has a strictly
positive exponential weight.  The de Bruijn graph is strongly connected
and aperiodic, so the matrix is primitive.  Perron--Frobenius gives a
unique equilibrium Markov chain; its pressure `p(lambda)` is real analytic
near zero (in fact for every finite `lambda`).

The moment map is

```text
F_i(lambda)=partial_i p(lambda)=E_lambda chi_(A_i).    (2.6)
```

At `lambda=0` the equilibrium is fair iid Bernoulli, so `F(0)=0`.  The
pressure Hessian is the integrated covariance

```text
partial_j F_i(0)
 =sum_(n in Z) E_0[chi_(A_i)chi_(u^n A_j)].           (2.7)
```

Every summand is zero unless `A_i=u^n A_j`, in which case it is one.  A
nonempty finite Laurent support has no nonzero translation stabilizer: its
minimum and maximum would both move.  Since (2.2) contains one normalized
representative from each orbit, exactly the term `i=j,n=0` survives.
Therefore

```text
DF(0)=I_s.                                            (2.8)
```

The analytic inverse-function theorem now gives a neighborhood of zero in
moment space.  For a quantitative formulation, choose `a_C>0` so that

```text
||DF(lambda)-I||_(infinity->infinity)<=1/2
       whenever ||lambda||_infinity<=a_C.             (2.9)
```

Shrinking `a_C` if necessary, the contraction proof of the inverse theorem
shows that the cube of radius `epsilon_C=a_C/2` is in the image of `F`.
Use the target vector which is `rho` on top orbits and zero on proper
orbits.  This proves (2.3).

Finally Fourier inversion on the `r` displayed signs says

```text
P(X_S=x)=2^(-r) sum_(B subset S)
 E product_(b in B)X_b product_(b in B)x_b.           (2.10)
```

Only the empty and full subsets survive under (2.3), giving (2.4).
Primitivity gives exponential mixing and all finite mixing orders.  Since
the syndrome fields are actual cellular images of this `X`, their
syzygies need no separate consistency proof.  QED.

The radius `epsilon_C` depends on the entire catalogue, its spans, and its
number of translation orbits.  Nothing above supplies a positive lower
bound as catalogues grow.  Passing to weak limits can retain the moments
and lose mixing.  Those two quantifiers are exactly why Theorem 2.1 is a
finite audit rather than the desired one-common-process conclusion.

## 3. One soft certificate: the optimal correlated-error threshold

Let `C_1,...,C_k` be oriented signs with

```text
E C_i>=a,                   0<=a<=1,                  (3.1)
L=product_(i=1)^k C_i.                                (3.2)
```

If the original row mean is negative, multiply every occurrence by its
eventual sign before applying this section.  Equation (3.2) then acquires
only a deterministic sign, irrelevant when its proper boundary expectation
tends to zero.

### Lemma 3.1 (optimal first-moment certificate bound)

One always has

```text
E L>=max(-1,1-k(1-a)).                                (3.3)
```

In particular, if `E L=0`, necessarily

```text
a<=1-1/k.                                             (3.4)
```

For every `0<=a<=1-1/k`, there is a joint law with `E C_i=a` for every
`i` and `E L=0`.  Thus (3.4) is sharp without further stochastic input.

**Proof.**  Put `epsilon=(1-a)/2`.  If `L=-1`, at least one check is
negative, so

```text
P(L=-1)<=sum_i P(C_i=-1)<=k epsilon.                  (3.5)
```

This gives (3.3).

For sharpness, first use the law `D_0` which gives probability `1/2` to
the all-plus vector and probability `1/(2k)` to each vector with exactly
one negative coordinate.  Then

```text
E_(D_0) C_i=1-1/k,       E_(D_0)L=0.                 (3.6)
```

The fair iid law has both expectations zero.  Their convex mixture with
weight `a/(1-1/k)` on `D_0` gives the assertion.  QED.

The construction has maximally correlated certificate errors.  It is the
exact reason that a common soft bias cannot be multiplied along a long
certificate as though the checks were independent.  At the other extreme,
independent checks give `E L=a^k`, which also vanishes when the certificate
length grows.

## 4. All alternative certificates at once

The preceding ledger has a code-theoretic form which includes every
alternative path and every exact cycle relation.

Let `B:F_2^V->F_2^E` be a finite syndrome map.  Suppose a logical bit is
determined by the syndrome, so there is a nonzero linear functional

```text
tau:im(B)->F_2,
tau(Bx)=<b,x>.                                         (4.1)
```

Equivalently, `b` has at least one certificate in the row span of `B`.
Define

```text
d_tau=min{wt(y):y in im(B), tau(y)=1},
delta_tau=d_tau/|E|.                                  (4.2)
```

All different certificates for `b` are different linear expressions for
the same functional `tau`.  Their parity outputs are pointwise identical;
they are not repeated noisy observations of `b`.

### Theorem 4.1 (logical-coset ledger)

If `Y=Bx` is the actual syndrome word and every actual syndrome sign obeys

```text
E (-1)^(Y_e)>=a,              e in E,                 (4.3a)
```

then the logical sign `L=(-1)^tau(Y)` obeys

```text
P(L=-1)<=(1-a)/(2 delta_tau),
E L>=1-(1-a)/delta_tau.                               (4.3)
```

Thus a positive lower bound follows exactly when

```text
a>1-delta_tau.                                        (4.4)
```

This is a linear-code statement for the displayed actual signs.  Replacing
them by `(-1)^(Y_e+t_e)` changes the relevant quantity to the affine
distance

```text
d_(tau,t,gamma)
 =min{wt(y+t):y in im(B), tau(y)+gamma=1}.             (4.4a)
```

The same proof applies with this affine distance and logical phase
`gamma`.  It reduces to `d_tau` when `t in im(B)` and
`gamma=tau(t)`.  In particular, a common negative orientation cannot in
general reuse `d_tau`; the all-one orientation need not be a codeword.

**Proof.**  For every realization `y=Bx`,

```text
d_tau 1_(tau(y)=1)<=wt(y).                            (4.5)
```

The expected right side is at most `|E|(1-a)/2`.  Divide and use
`E L=1-2P(L=-1)`.  QED.

### Theorem 4.2 (sharpness for a transitive syndrome code)

Assume a group of coordinate permutations acts transitively on `E`,
preserves `C=im(B)` and `tau`, every coordinate projection on `C` is
nonzero, and `tau` is nonzero.  Then for every

```text
0<=a<=1-delta_tau                                     (4.6)
```

there is a probability law on `C` for which every syndrome sign has mean
`a` and the logical sign is fair.

**Proof.**  Choose `y_*` in the logical-one coset with weight `d_tau` and
average its orbit under the transitive group.  Give total mass `1/2` to
the zero word and total mass `1/2` to that orbit.  The logical bit is fair,
and every syndrome coordinate is one with probability

```text
d_tau/(2|E|),                                         (4.7)
```

so its sign mean is `1-delta_tau`.  Uniform measure on the linear code
has every nonzero coordinate and the nonzero logical functional fair.
Mix the two laws.  QED.

### Corollary 4.3 (arbitrarily many paths do not amplify)

Take `J` disjoint length-`k` paths and impose that the parity on every path
is the same logical bit.  The syndrome code is

```text
C={y in F_2^(Jk):
   sum_(e in path j)y_e is independent of j}.         (4.8)
```

It is coordinate-transitive, and

```text
d_tau=J,           delta_tau=1/k.                    (4.9)
```

For every `J` and every `0<=a<=1-1/k`, all checks can therefore have mean
`a` while the common endpoint parity is fair.  Conditional on logical
failure, one correlated error is placed in every path.  Increasing the
number of alternative certificates changes neither the threshold nor the
soft signal.

This corollary is an exact abstract probability model.  A proposed
off-diagonal proof may exploit additional origin information, but it must
identify that information explicitly; the full list of linear certificate
relations and equal check biases is insufficient.

## 5. Balanced replication with a growing number of shapes

R-039 proves the bounded-degree obstruction for a fixed finite family.
The following elementary form keeps the number of types visible.

Let `S_1,...,S_M` be arbitrary integer supports with `|S_j|<=r`.  For each
type take a set `Q_j` of exactly `K` translations and include the checks

```text
q+S_j,            q in Q_j.                           (5.1)
```

There are `MK` checks.  A physical coordinate `v` belongs to at most `r`
checks of a fixed type, because for every `s in S_j` there is at most one
translation `q=v-s`.

### Theorem 5.1 (growing-catalogue relative-distance bound)

For every nonzero syndrome-determined physical logical parity

```text
0!=b in im(B^T),                                      (5.2a)
```

the syndrome coset distance satisfies

```text
d_b<=rM,
delta_b<=r/K.                                         (5.2)
```

The same bound holds for the number of edge-disjoint certificates sharing
that fixed boundary after division by the total number `MK` of checks.

**Proof.**  Choose `v in supp(b)` and flip only the physical bit at `v`.
The logical parity changes, while the syndrome changes only on checks
incident to `v`, at most `rM` of them.  This word is an admissible
competitor in the logical-one coset.  Every certificate for `b` must use an
odd number of incident checks at `v`; edge-disjoint certificates use
different such checks.  QED.

The ratio in (5.2) is independent of `M`.  Hence taking more and more
shape types and then giving every frozen type more and more common-shift
replicas cannot create positive relative soundness.  The theorem does not
cover the asymmetric anchored regime `K=1`, in which all different shapes
may deliberately share the target coordinate.  Controlling the joint
errors of that anchored infinite catalogue is one exact surviving route.

### Proposition 5.2 (finite anchored star for every soft bias)

Fix `M`, `r>=3`, and pairwise disjoint sets `A_1,...,A_M`, each of size
`r-1`, none containing the anchor `0`.  Put

```text
P_j={0} union A_j.                                    (5.3)
```

For every `rho in [-1,1]`, the law on the finite physical vertex set
`V={0} union_j A_j` with density relative to fair product

```text
f_rho(x)=product_(j=1)^M(1+rho chi_(P_j)(x))          (5.4)
```

is normalized and has the following exact properties:

```text
C_j=chi_(P_j) are iid signs of mean rho;
every nonempty character of weight <r has mean zero;
every P_j row has the pure-top law (0.3);
X_0 is fair and independent of (C_1,...,C_M).         (5.5)
```

Writing the remote predictor `Z_j=chi_(A_j)`, one has

```text
Z_j=X_0 C_j,
E(X_0 Z_j)=rho,
E(Z_i Z_j)=rho^2                 (i!=j).              (5.6)
```

For `rho>0`, the majority of the `Z_j` therefore recovers `X_0` with
probability tending to one as `M->infinity`.

**Proof.**  The incidence vectors of the `P_j` are linearly independent,
because every row has its private petal.  Expanding (5.4), every nonempty
term is a nontrivial Walsh character and integrates to zero, proving
normalization.  Equivalently, the syndrome map onto `F_2^M` is surjective,
uniform fibers are used, and the output syndrome law is the product law of
mean `rho` signs.

A sum of `k` distinct row vectors has weight

```text
k(r-1)+1_(k odd)>=r.                                  (5.7)
```

Hence no nonempty character of weight below `r` lies in their span.  This
proves the proper-moment and row-law assertions.  Adding the anchor
character to any row sum is still nonzero, so `X_0` is fair and independent
of the complete syndrome vector.  Equations (5.6) are pointwise or follow
from syndrome independence.  The law of large numbers for the iid `C_j`
gives the final statement.  QED.

This is the scalar anchored version of the junction-tree/private-petal
compiler in R-667.  It is not stationary under all translations and is not
an infinite off-diagonal construction.  Its purpose is to expose the
remaining fixedness issue: the decoder uses all `M(r-1)` remote variables,
and making every petal internally separated makes `Z_j` a moving rather
than fixed block observable.  Twofold mixing cannot be applied uniformly
to the correlations in (5.6).

## 6. What ordinary common-shift extraction really gives

Fix first:

1. a finite row catalogue;
2. every Laurent multiplier and certificate occurrence;
3. every Boolean function of the resulting finite syndrome vector which
   will be tested;
4. an accuracy `eta` and a replica count `K`.

Only after these choices are fixed, twofold mixing recursively chooses
integers `q_1,...,q_K` so far apart that, for every two functions `H,H'`
in the frozen finite test list and `a!=b`,

```text
|E[(H o T^(q_a))(H' o T^(q_b))]-EH EH'|<eta.         (6.1)
```

Indeed, at the `b`th step there are only finitely many forbidden
correlations with the already fixed shifts, and ordinary mixing handles
each fixed pair.  For a centered bounded `H`, (6.1) gives

```text
E |K^(-1)sum_a H o T^(q_a)|^2
 <=||H||_2^2/K+eta.                                  (6.2)
```

This is a legitimate ordinary, not Cesaro, extraction.  It proves
concentration of empirical error frequencies for outer translates of one
frozen template.

It does not identify their logical bits.  If a frozen certificate has
boundary `B`, its `a`th outer copy has boundary `u^(q_a)B`.  These are
different translated endpoint observables.  Recentring them all onto one
endpoint changes the internal check offsets by the `q_a`; the functions to
which (6.1) was applied are no longer fixed separated translates.  Pairwise
covariance would control majority error if the copies encoded one common
truth, but (6.1) supplies different translated truths.  It also does not
determine an arbitrary joint law.  Thus common-shift extraction cannot be
inserted before the catalogue is frozen, and its legal order does not repair
(4.3) or (5.2).

## 7. Noetherian and gcd information versus occurrence cost

For every fixed finite family `P_1,...,P_M`,

```text
(P_1,...,P_M)=(gcd(P_1,...,P_M)).                     (7.1)
```

Every later polynomial relation is generated by finitely many syzygies and
Bezout identities.  This is algebraic existence only.  The probability
ledger sees the occurrence norm

```text
cost(A_1,...,A_M)=sum_j wt(A_j)                       (7.2)
```

in a presentation `sum_j A_jP_j=B`.  Lemma 3.1 pays once for every
occurrence in (7.2).

For the infinite tail, normalized gcds

```text
d_N=gcd(P_m:m>=N)                                    (7.3)
```

exist because each ideal is already generated by a finite subfamily, but

```text
d_N divides d_(N+1).                                 (7.4)
```

This is a descending chain of ideals.  Noetherianity does not force it to
stabilize.  The Frobenius family `P_m=d^(2^m)` has `d_N=P_N`, so the reader
degree escapes exactly while every finite tail has a principal generator.

### Lemma 7.1 (a direct superlacunary occurrence lower bound)

Let

```text
P_N=1+u^N+u^(N^2),       N>=2.                        (7.5)
```

If a Laurent polynomial `Q` satisfies

```text
P_N Q=u^a+u^b,          a!=b,                         (7.6)
```

then

```text
wt(Q)>=N.                                             (7.7)
```

**Proof.**  Multiply by a monomial and reverse if necessary so that the
two endpoints in (7.6) are `0<L`, and `min supp Q=0`.  Unique lowest and
highest terms show

```text
L=N^2+max supp Q>=N^2.                                (7.8)
```

Write `q_t` for the coefficient of `u^t` in `Q`, with `q_t=0` for `t<0`.
For `0<=t<N^2`, coefficient comparison gives

```text
q_t+q_(t-N)=1_(t=0).                                  (7.9)
```

Hence

```text
q_0=q_N=q_(2N)=...=q_((N-1)N)=1.                    (7.10)
```

These are `N` distinct monomials.  QED.

For `N>2` the support `{0,N,N^2}` is Sidon, and its minimum internal gap
tends to infinity.  When `N=2^k`, R-433 proves the sharper exact minimum

```text
min wt(Q)=3^k-1                                      (7.11)
```

and gives the least binomial lag `N(N^2-1)`.  For four roles, the registered
family

```text
(1+u^p)(1+u^q),       p,q odd coprime,               (7.12)
```

has least quotient weight exactly `pq`; choosing `p,q-p->infinity` makes
all distinct sites separated.  For every fixed `r>=3`, the power supports

```text
{0,N,N^2,...,N^(r-1)}                                (7.13)

are Sidon for `N>=3`, pairwise separated, and satisfy the bounded
dissociation hypothesis of R-039 for every prescribed certificate cap once
`N` is large.  Their minimum certificate weights therefore diverge.

These examples also audit signed exponents: translating (7.5)--(7.13) or
reversing them changes neither support weight nor certificate cost.

## 8. Hard, soft, and Frobenius cross-scale tests

### 8.1 Hard constraints

If one fixed nonzero check has expectation `+1` or `-1`, every translate of
that check is deterministic on one common conull set.  A finite family then
descends by its gcd to an affine finite-state recurrence.  Every stationary
mixing measure on the finite recurrence fiber is a point mass, incompatible
with a centered coordinate.  Thus literal hard translated parity is rigid.

For moving checks with `|c(P_m)|->1`, one only has small violation
probabilities.  A certificate of cost `C_m` gives a contradiction under

```text
C_m(1-|c(P_m)|)->0.                                  (8.1)
```

The limit `|c(P_m)|->1` alone is insufficient when `C_m` grows as in
Section 7.

### 8.2 The Frobenius trinomial

Let `d=1+u+u^2`, `N=2^m`, and

```text
P_m=d^(2^m)=1+u^N+u^(2N).                             (8.2)
```

Then

```text
P_(m+1)=P_m^2,
Y_(m+1)=Phi_(P_m)Y_m,
(1+u^N)P_m=1+u^(3N).                                 (8.3)
```

The last identity is a two-check certificate.  If `E Y_m(0)->rho`, then
twofold mixing of `X_0` and `X_(3N)` gives

```text
|rho|<=1/2.                                           (8.4)
```

This is exact but not an arbitrary-soft conclusion.  At the local moment
level the threshold is sharp: two signs `A,B` with common mean `rho` and
`E AB=0` exist exactly for `|rho|<=1/2`, as follows from

```text
P(A=a,B=b)=1/4(1+rho a+rho b).                        (8.5)
```

For sufficiently small `rho`, Theorem 2.1 realizes simultaneously any
fixed finite depth of (8.3), its proper moments, and its syzygies in an
actual all-orders-mixing Markov process.  The process and range change with
the depth.  Passing from every finite depth to one common infinite process
is precisely the missing nonuniform step.

### 8.3 One-shape primitive compiler for every strict softness

For any fixed normalized nonmonomial `P` and every `0<|rho|<1`, the noisy
linear recurrence

```text
Phi_P X=E,
```

with iid syndrome signs of mean `rho` has a full-support primitive
finite-state Markov solution.  Its Fourier coefficients are

```text
c(A)=rho^(wt Q),     A=PQ,
c(A)=0,              A notin(P).                     (8.6)
```

Thus one fixed soft row, all its translations, its exact cellular
identities, and all proper pair mixing are compatible for every strict
softness.  A binomial quotient of weight `C` has endpoint coefficient
`rho^C`.  This compiler changes with the moving shape and therefore is a
local stress, not a counterexample.

## 9. Riesz, Gibbs, and finite Walsh catalogues

Theorem 2.1 is the correct finite Gibbs test.  A simpler finite static test
is also useful: if selected check characters are linearly independent,
put iid biased signs on their syndrome coordinates and use the uniform law
on every fiber of the linear syndrome map.  Then every selected check has
mean `rho`, all their finite dependencies are exactly those of the code,
and a character represented by `C` selected checks has coefficient
`rho^C`.  Anchored superlacunary hyperforests give such independent finite
lists even though completing all translation orbits later creates Koszul
relations.

An infinite ordinary `L^2` Riesz density cannot carry (0.1): distinct
escaping characters with coefficients bounded away from zero violate
Parseval square summability.  A translation-invariant interaction with a
nondecaying coupling at every scale is outside summable-influence Gibbs
uniqueness, while treating all rows as dissociated ignores (1.3).  These
facts exclude regular infinite completions but do not exclude a singular
non-summable common law.  The latter is the same global compatibility
frontier, not a finite pressure computation.

## 10. Exact comparison with registered branches

The provenance ledger is important because several attractive parts of
this route were already known.

* **R-084.**  It already proves the multi-filter pressure/cycle ledger,
  exhibits the weight-`2r` Koszul cycles, constructs simultaneous finite
  mixing Gibbs adversaries, and proves the bounded-certificate threshold.
  Theorem 2.1 strengthens the statement of the finite stress to exact
  prescribed top moments and exact zero proper subcheck moments, but its
  proof is exactly the R-188 translation-orbit moment-map mechanism.
  Lemma 3.1 is the sharp correlated-error form of R-084's union bound, not
  a new order descent.

* **R-188 and R-210.**  R-188 proves the local stationary extension theorem
  with the identity pressure Hessian.  R-210 uses full-support Walsh
  hypergraph laws and R-188 charts to defeat finite entropy inequalities.
  Section 2 is their exact application to the deduplicated catalogue of all
  top and proper subchecks; the explicit cardinality audit prevents a top
  orbit from being assigned both `rho` and zero.

* **R-039.**  It already proves the logical-coset ledger, the fixed-family
  degree obstruction, and superlacunary absence of bounded certificates.
  The genuinely additional bookkeeping here is Theorem 4.2's exact
  transitive-code sharpness, Corollary 4.3's unlimited alternative-path
  model, and Theorem 5.1's cancellation of a growing number `M` of types in
  a balanced `M by K` translated catalogue.

* **R-667.**  Its private-vertex/Laurent-domain theorem says finitely many
  distinct translates of one shape have no nonzero zero-boundary cycle.
  Cross-shape commutators do have cycles; Proposition 1.1 shows that those
  cycles alone accept every soft bias.  There is no conflict: one statement
  is one-orbit injectivity and the other uses at least two shape types.
  Proposition 5.2 is an explicit anchored-star specialization of R-667's
  junction-tree density and is not claimed as a new compiler.

* **R-671.**  It proves physical binomial divisibility, exact quotient
  placement, the formal-versus-physical distance distinction, and the
  primitive per-shape compiler.  Lemma 7.1 is only a short self-contained
  lower bound for its escaping physical quotient; the exact trinomial cost
  is R-433.  No binomial theorem is newly claimed here.

* **R-672.**  It proves that entropy saturation of one fixed syndrome makes
  the syndrome iid and kills later fixed-weight separated outputs through
  a fixed remainder reader.  The present finite Gibbs and correlated-code
  models live below that saturation or let the reader/certificate escape;
  they neither contradict nor improve its strict pointwise entropy slack.

* **R-092/R-403/R-592.**  They already contain the common-measure Fourier,
  ideal, entropy, Gibbs/Riesz, and joint-syndrome rank audits.  Section 9 is
  included only to prevent a finite Riesz or additive-entropy argument from
  being mistaken for cross-shape amplification.

## 11. Quantifier, sign, and adversarial audit

1. **Arbitrary signed times.**  Every finite support may contain negative
   exponents.  Orbit normalization uses a monomial only after the support is
   fixed and never changes its cardinality or coefficient.

2. **Both signs of `rho`.**  The finite moment map accepts signed targets,
   the one-certificate inequality may orient that fixed product and retain
   its deterministic boundary sign, and the commutator law accepts every
   signed mean because `2r` is even.  The multi-certificate linear-code
   bounds in Section 4 are deliberately stated only for actual syndrome
   signs with nonnegative means; a negative favored orientation uses the
   affine distance (4.4a), which need not equal `d_tau`.

3. **Every `r>=3`.**  Sections 1--6 are independent of `r` except through
   check weight.  The explicit trinomial is the `r=3` stress, (7.12) is an
   `r=4` stress, and (7.13) gives arbitrary `r`.  For `r=2` the target is
   ordinary mixing and no higher-order reduction is needed.

4. **Hard versus soft.**  Literal hard constraints and near-hard constraints
   satisfying (8.1) are excluded.  No hard conclusion is silently applied
   at a fixed `0<|rho|<1`.

5. **Correlated errors.**  Lemma 3.1, Theorem 4.2, and Corollary 4.3 are
   explicit countermodels to independence among checks.  Pairwise mixing
   is used only in the legally frozen outer extraction (6.1).

6. **Fixed readers.**  Every claimed mixing contradiction has a fixed
   endpoint character before its lag tends to infinity.  Majority decoders,
   quotient characters, and aligned catalogues whose supports grow are not
   called fixed observables.

7. **Ordinary convergence.**  The only dynamical selection in Section 6 is
   a finite recursive choice followed by an ordinary limit.  No density-one,
   Cesaro, IP, or random-tuple substitute is used.

8. **One process versus finite compilers.**  The Gibbs and primitive Markov
   systems depend on the finite catalogue or shape.  They test proposed
   finite lemmas only and are never assembled into a claimed counterexample.

9. **Superlacunary/Sidon shapes.**  Lemma 7.1 and (7.13) show explicitly
   that absence of short certificates is compatible with complete internal
   separation.  Koszul zero cycles remain present across shape types.

10. **No hidden theorem-strength step.**  The missing anchored-infinite-
    catalogue decorrelation/localization statement would already convert
    the least failed row into a fixed proper witness.  It is recorded as the
    frontier and is not assumed.

## 12. Strongest surviving lemma and precise frontier

The strongest exact package specific to this branch is:

```text
all finite cross-shape syzygies + all exact pure-top row marginals
    are realized by a primitive mixing Markov process near rho=0;

all alternative parity certificates for one boundary
    are governed sharply by one logical coset distance;

J alternative length-k certificates admit a fair logical bit
    with every actual check mean rho whenever 0<=rho<=1-1/k;

M growing shape types, each with K balanced translated replicas,
    still have relative logical distance at most r/K;

an arbitrary finite anchored star is compatible for every rho,
    but its successful remote majority is a growing reader.
```

Accordingly, a successful cross-shape proof must use a property not present
in any finite syndrome code or balanced common-shift catalogue.  The first
unresolved configuration is a one-common-`T`, anchored family of infinitely
many genuinely different moving shapes, in which every check shares a fixed
physical role and the remaining roles escape.  One would need to prove,
from its off-diagonal origin and ordinary twofold mixing, either

```text
(a) concentration/orthogonality of the anchored syndrome errors,
(b) a fixed proper conditional reader with nonzero response, or
(c) a bounded/tight nonzero-boundary certificate,
```

without assuming independence, multiplying `rho` through unbounded cost,
or moving the endpoint observable.  Establishing any of these in the
required unrestricted form is not achieved here.
