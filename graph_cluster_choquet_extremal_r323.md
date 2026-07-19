# R-323 — Choquet extremization and data-processing equality inside the graph-cluster boundary

## 0. Verdict

Fix a least failed order `r=s+1` and an actual nonproduct limit of
pairwise-separated off-diagonal graph joinings.  A fixed finite partition
turns that limit into a finite law `p` whose every proper marginal is the
corresponding product law `q` and whose full chi-square interaction is
positive.  This note tests whether maximizing a normalized version of that
defect, followed by a Choquet or data-processing equality argument, forces
a multiplicative-domain or hard Latin endpoint.

The answer for the available operations is negative.

1. The class of genuine separated graph clusters for one fixed `T` is
   compact, and fixed finite-partition chi-square is continuous.  Thus an
   honest graph-cluster maximizer exists.  Passing to the closed convex hull
   adds no larger chi-square value, and an extreme point of that convex hull
   can still be chosen from the graph-cluster class.
2. This extremality is only relative to that compact graph hull.  It is not
   diagonal ergodicity, a joining-theoretic extreme point, or a
   multiplicative-domain statement.  Diagonal ergodic components retain all
   proper product marginals but are not known to retain graph origin.
3. Factors and tensor powers preserve graph origin, but they change the
   transformation or the finite quantization.  Convex mixtures, ergodic
   components, conditional squares, and joining composition have no proved
   graph-origin-preserving operation on the original rows.
4. Chi-square data processing has an exact equality theorem, but equality
   says only that the likelihood ratio for the binary experiment
   `joint law versus product law` is a sufficient statistic.  It does not
   say that one role is determined by the others or that a conditional
   Markov channel has a norm-one multiplicative-domain vector.
5. Tensor powers expose a normalization dichotomy.  The bounded transform

   ```text
   theta=D_chi2/(1+D_chi2)
   ```

   tends to one for the tensor powers of every nonproduct law.  Its endpoint
   is merely mutual singularity of the infinite joint and product laws.  It
   does not imply hard common data.  If instead chi-square or mutual
   information is normalized by the capacity of a hard Latin endpoint,
   soft parity does not amplify: its normalized information remains strict
   (and the capacity-normalized chi-square even tends to zero).  Maximal
   correlation and the chi-square SDPI coefficient relative to the fixed
   product input tensorize by taking a maximum and also remain strict.
6. The full-support noisy-parity law has every proper marginal product,
   operator norm `|rho|`, chi-square `rho^2`, fixed-input chi-square SDPI
   coefficient `rho^2`, strict normalized mutual information, and trivial deterministic
   anchor/coalition intersection for every finite or countable tensor power.
   Its stationary iid extension is Bernoulli and hence an ergodic extreme
   invariant joining.  It therefore survives every extremal argument which
   has forgotten graph origin.  It is not asserted to be an off-diagonal
   graph cluster of a mixing `Z`-automorphism; proving that would be the
   conjecture-strength issue the argument is meant to avoid.

The strongest surviving theorem is consequently a compact maximization
principle for a fixed quantized graph hull, together with a complete closure
and equality ledger.  No graph-origin-preserving operation is found which
strictly increases a soft, hard-endpoint-sensitive functional while staying
inside one compact class.  Without such an operation, maximality supplies
only the tautology that every data-processed image has no larger defect.

---

## 1. The genuine graph-cluster class

Let `T` be an invertible probability-preserving transformation which is
mixing of every order less than `r`.  For an integer tuple

```text
n=(n_0,...,n_(r-1)),
Delta_n=(x |->(T^(n_0)x,...,T^(n_(r-1))x))_*mu,        (1.1)
sep(n)=min_(i!=j)|n_i-n_j|.                           (1.2)
```

Define `C_r(T)` to be the set of all ordinary weak limits

```text
Delta_(n(m))->lambda,       sep(n(m))->infinity.       (1.3)
```

All weak topologies below can be defined from a fixed countable generating
algebra, so no topological regularity of `T` is being assumed.

### Lemma 1.1 (compactness with the origin tag retained)

`C_r(T)` is compact.  Every `lambda in C_r(T)` is invariant under the
diagonal action `T^(times r)` and has

```text
(pi_I)_*lambda=mu^I                 (I proper [r]).    (1.4)
```

#### Proof

The joining space with fixed one-coordinate marginals is compact metrizable.
To prove closedness, let `lambda_j in C_r(T)` and `lambda_j->lambda`.  For
each `j`, choose one graph row from a sequence defining `lambda_j` such that
its separation is at least `j` and its integrals against the first `j`
members of a fixed dense family of bounded rectangle tests differ from
those of `lambda_j` by at most `1/j`.  The selected diagonal rows converge
to `lambda` and remain separated.  Thus `lambda in C_r(T)`.

Each `Delta_n` is diagonally invariant, hence so is its limit.  If `I` is
proper, its projected tuples remain pairwise separated.  Mixing of order
`|I|<r` gives (1.4).  QED.

The compactness in Lemma 1.1 is stronger than merely taking an arbitrary
invariant joining limit: every point still has an explicit ordinary
off-diagonal origin.

---

## 2. Exact closure ledger

The following operations preserve the graph tag.

### Proposition 2.1 (licensed operations)

Let `lambda in C_r(T)` be realized by the rows `n(m)`.

1. **Fixed root translations and role permutations.**  For fixed integers
   `c_i`, the joining `(T^(c_0) times...times T^(c_(r-1)))_*lambda` is
   realized by `n_i(m)+c_i`.  A fixed role permutation merely permutes the
   same tuple.  Separation is unchanged asymptotically.
2. **Factors.**  If `pi:(X,T)->(Y,S)` is a factor, then

   ```text
   (pi^(times r))_*lambda in C_r(S)                    (2.1)
   ```

   along the same rows.
3. **Finite tensor powers.**  For every `N>=1`,

   ```text
   lambda^(tensor N) in C_r(T^(times N)),              (2.2)
   ```

   again along the same rows.
4. **Countable tensor powers.**  On the standard countable product,

   ```text
   lambda^(tensor N) in C_r(T^(times N)),              (2.3)
   ```

   where `N` in (2.3) denotes a countably infinite copy set.  Convergence
   follows first on finite-copy cylinders and then on the product sigma
   algebra.
5. **Independent rolewise stochastic factors.**  A finite memoryless
   channel can be implemented by adjoining an independent Bernoulli noise
   process to `T` and taking a shift-equivariant factor.  At separated graph
   times the required noise coordinates are distinct, so the induced limit
   is the rolewise independent stochastic image of `lambda`.  It is a
   genuine graph cluster of a factor of `T times B`.

All product transformations in items 3--5 remain mixing of every order
less than `r`, by rectangle factorization and bounded approximation.

#### Proof

Items 1 and 2 follow directly by applying the displayed maps to every
finite graph joining.  For item 3,

```text
(Delta_(n(m)))^(tensor N)
 =Delta_(n(m)) for the transformation T^(times N),    (2.4)
```

and weak convergence of a fixed finite tensor power gives (2.2).  The same
identity on every finite-copy cylinder proves item 4.  For item 5, realize
the stochastic kernel from an iid uniform coordinate `u_j` at every time
`j`; a factor code applies the kernel to the symbolic name of `x` and
`u_j`.  Pairwise separation makes the finitely many noise coordinates in
one graph row distinct for all sufficiently large `m`.  QED.

The following operations are not licensed.

### Proposition 2.2 (operations which lose graph origin)

No general graph-cluster closure theorem is available for:

```text
convex mixtures;
diagonal ergodic components;
conditional relative squares;
composition of the limiting Markov channels;
Choquet components in the full invariant joining simplex.      (2.5)
```

Interleaving two sequences converging to `lambda_1` and `lambda_2` does
not converge to a nontrivial convex combination; it merely has the two
cluster points.  Relative squaring and channel composition use a fixed
limiting middle law, while finite graph rows have moving singular middle
laws.  These are discontinuous operations at a graph-to-product marginal
limit.

The exact positive statement for ergodic components is only this: in the
diagonal ergodic decomposition

```text
lambda=int lambda_omega dtheta(omega),                (2.6)
```

almost every `lambda_omega` still satisfies (1.4).  Indeed, its projection
to a proper role set decomposes the ergodic product measure `mu^I`, so that
projection is `mu^I` almost surely.  Nothing in this argument selects
`lambda_omega` by ordinary graph rows.

---

## 3. A normalized finite-partition defect

Let `P={A_a:a in E}` be a finite measurable partition with all atom masses

```text
pi(a)=mu(A_a)>0.                                      (3.1)
```

For `lambda in C_r(T)`, let `p_lambda` be the law on `E^r` of the `P`-names
of its coordinates, and put

```text
q=pi^(tensor r).                                      (3.2)
```

By (1.4), every proper marginal of `p_lambda` is the corresponding marginal
of `q`.  Define

```text
D_P(lambda)
 =chi^2(p_lambda||q)
 =sum_(a in E^r) (p_lambda(a)-q(a))^2/q(a),           (3.3)

theta_P(lambda)=D_P(lambda)/(1+D_P(lambda)).          (3.4)
```

Because all proper Hoeffding coefficients vanish, (3.3) is exactly the full
`r`-way chi-square interaction, not a sum containing lower-order terms.

### Lemma 3.1 (finite detection and continuity)

If `lambda!=mu^r`, a finite partition `P` can be chosen with
`D_P(lambda)>0`.  For fixed `P`, both `D_P` and `theta_P` are continuous on
`C_r(T)`.

#### Proof

Rectangles from a countable generating algebra determine measures.  A
nonproduct `lambda` therefore differs from product on a rectangle; a finite
common refinement of the finitely many coordinate sets in that rectangle
gives the required `P`.  For fixed `P`, the finitely many cell masses
`p_lambda(a)` depend continuously on the joining in the generating-algebra
topology, and (3.3)--(3.4) are finite continuous expressions.  QED.

Consequently every fixed quantization has a genuine graph-cluster
maximizer.

### Corollary 3.2 (compact maximization)

There exists `lambda_* in C_r(T)` such that

```text
D_P(lambda_*)=max_(lambda in C_r(T))D_P(lambda).       (3.5)
```

This conclusion does not assert that the maximum is the ambient hard
capacity of the finite alphabet.

---

## 4. What Choquet theory adds, and what it does not add

Let

```text
K_P=closed convex hull C_r(T)                          (4.1)
```

inside the compact joining space.  Since `C_r(T)` is compact, `K_P` is the
compact set of barycenters of probability measures on `C_r(T)`.  Milman's
converse to Krein--Milman gives

```text
Ext(K_P) subset C_r(T).                               (4.2)
```

There is also a direct variational statement.  If
`bar lambda=int lambda dxi(lambda)`, then Jensen gives

```text
D_P(bar lambda)<=int D_P(lambda)dxi(lambda).          (4.3)
```

Thus

```text
max_(K_P)D_P=max_(C_r(T))D_P.                         (4.4)
```

One may choose a graph-cluster point carrying at least the defect of any
convex barycenter.  This is a rigorous origin-preserving use of convexity.

It supplies no hardening.  An extreme point of `K_P` is extreme only among
convex combinations of graph-cluster points.  Its diagonal ergodic
components may lie outside `K_P`, and (4.2) says nothing about the
conditional operator's multiplicative domain.  Conversely, taking an
ergodic extreme point of the full compact convex set of invariant
proper-product joinings invokes Proposition 2.2 and loses graph origin.

The operator-norm defect

```text
beta(lambda)=||N_lambda||,                            (4.5)
```

where `N_lambda:L2_0(mu)^(tensor s)->L2_0(mu)` is the top conditional
channel, is even less suited to compact maximization: joining convergence
is weak-operator convergence of `N_lambda`, and operator norm is lower,
not upper, semicontinuous.  Its supremum need not be attained.

---

## 5. Exact chi-square data processing

The equality case can be stated without dynamical notation.

### Lemma 5.1 (likelihood sufficiency, not multiplicative domain)

Let `P,Q` be probability laws on a finite set with `Q>0`, let

```text
L=dP/dQ,
```

and let `K` be a stochastic channel with output `Z`.  Then

```text
d(PK)/d(QK)(Z)=E_(Q(dx)K(x,dz))(L(X)|Z),              (5.1)

chi^2(PK||QK)
 =||E_(Q(dx)K(x,dz))(L(X)-1|Z)||_(L2(QK))^2
 <=||L-1||_(L2(Q))^2
 =chi^2(P||Q).                                        (5.2)
```

Equality holds if and only if

```text
L(X)=g(Z) modulo the joint law Q(dx)K(x,dz)            (5.3)
```

#### Proof

Equation (5.1) is Bayes' formula, with conditional expectation taken under
the joint reference law `Q(dx)K(x,dz)`.  Equation (5.2) is the contraction
of conditional expectation from that joint `L2` space to `L2(QK)`.
Equality in an orthogonal projection holds exactly when the input
likelihood is already an output-measurable function, which is (5.3).  QED.

Condition (5.3) means that `Z` is sufficient for distinguishing the two
hypotheses `P` and `Q`.  It does not mean that either coordinate of a
coupling is determined by the other.  Those are different Markov
operators:

```text
binary-experiment projection: L2(P versus Q) -> L2(Z),
conditional joining channel: L2(remote roles) -> L2(anchor). (5.4)
```

Equality in the second channel at norm one would give genuine deterministic
common data.  Equality in (5.2) need not.

There is also a basic logical obstruction to deriving equality from
maximality.  If `lambda_*` maximizes `D_P` and `K` is a graph-preserving
data-processing operation, one obtains only

```text
D(K lambda_*)<=D(lambda_*).                           (5.5)
```

Maximality gives the same inequality; it does not reverse it.  To invoke
the equality condition one would first need an independent theorem that
the processed image is also a maximizer, or an operation which strictly
increases the functional away from a hard endpoint.  Tensorization is the
only natural candidate, and the next section shows its exact limitation.

---

## 6. Tensor powers and the normalization dichotomy

Let `p!=q` be a finite law and its product reference, and write

```text
D=chi^2(p||q)>0.                                      (6.1)
```

For `N` independent copies, the likelihood ratio is the product of the
copy likelihood ratios.  Hence

```text
1+chi^2(p^(tensor N)||q^(tensor N))
 =int product_(j=1)^N L_j^2 dq^(tensor N)
 =(1+D)^N,                                            (6.2)

D_N=(1+D)^N-1.                                        (6.3)
```

The bounded normalization (3.4) therefore obeys

```text
theta_N=1-(1-theta)^N->1.                             (6.4)
```

If `p` comes from an actual graph cluster, Proposition 2.1 shows that every
finite tensor law in (6.2) also has actual graph origin, on `T^(times N)`.
The countable tensor joining has graph origin on `T^(times N)` for a
countable copy set.

Nevertheless, the endpoint in (6.4) is only the classical infinite-product
singularity

```text
p^(tensor N) perpendicular q^(tensor N),              (6.5)
where N is now a countably infinite copy set,
```

of two distinct iid laws.  Every finite full-support tensor power remains
mutually absolutely continuous with its product reference; (6.5) is only
the countable-product limit.  The distinguishing event uses the full tuple
of all roles across the copy axis.  It is not a random variable separately
measurable from one role and from its complementary coalition.  Indeed, the
event supplied by the law of large numbers is constant almost surely under
each of the two hypotheses, so it is not nonconstant common data inside the
joint law.

One might instead normalize by the maximum chi-square capacity of a hard
secret-sharing endpoint.  In the fair binary parity family, one copy has
hard capacity `D_hard=1`; `N` copies, viewed as an alphabet of size `2^N`
in each role, have hard capacity

```text
D_hard,N=2^N-1.                                       (6.6)
```

Indeed, every cell likelihood is at most `2^N`: its mass is bounded by an
`(r-1)`-role marginal cell of mass `2^(-N(r-1))`, while the product cell
has mass `2^(-Nr)`.  Hence `E_qL^2<=2^N E_qL=2^N`, and deterministic
coordinatewise parity attains equality.

For a soft law with `D<1`, (6.3) gives

```text
D_N/D_hard,N=((1+D)^N-1)/(2^N-1)->0.                 (6.7)
```

Thus the normalization which recognizes the hard Latin endpoint does not
amplify a soft defect.  The normalization which amplifies every defect has
singularity, not hardness, as its endpoint.

There is a sharper likelihood-level audit for noisy parity.  Under the
product reference, with independent full-parity signs `H_j`,

```text
L_N=product_(j=1)^N(1+rho H_j)
   =sum_(F subset [N])rho^|F| H_F.                    (6.8)
```

After normalizing `L_N-1` to have `L2` norm one, the coefficient of the
degree-`N` hard tensor is

```text
rho^N/sqrt((1+rho^2)^N-1)->0.                         (6.9)
```

The degree-`k` squared mass is

```text
binom(N,k)rho^(2k)/((1+rho^2)^N-1).                  (6.10)
```

Thus even the normalized likelihood energy does not concentrate on a hard
top tensor.  Dividing the signed pure tensor `(p_rho-q)^(tensor N)` by
`|rho|^N` would produce that tensor algebraically, but it is a zero-mass
signed measure, not `p_rho^(tensor N)-q^(tensor N)`, and has no graph-joining
provenance.

---

## 7. The full-support noisy-parity stress

Let `A,Y_1,...,Y_s` be signs and, for `0<|rho|<1`, define

```text
p_rho(a,y_1,...,y_s)
 =2^(-(s+1))(1+rho a product_(i=1)^s y_i).            (7.1)
```

Put

```text
Z=product_(i=1)^sY_i.                                 (7.2)
```

Every proper marginal of (7.1) is the fair product law, because summing
over any omitted sign kills the perturbation.  The law has full support.

### Proposition 7.1 (complete functional ledger)

For the law (7.1):

```text
E(AZ)=rho;                                             (7.3)

D_chi2(p_rho||q)=rho^2;                               (7.4)

theta=rho^2/(1+rho^2);                                (7.5)

I(A;Y_1,...,Y_s)
 =I(A;Z)
 ={(1+rho)log(1+rho)+(1-rho)log(1-rho)}/2;            (7.6)

beta= maximal correlation(A;Y_1,...,Y_s)=|rho|;       (7.7)

eta_chi2=the chi-square SDPI coefficient relative
         to the fixed fair input/reference=rho^2.      (7.8)
```

For every nontrivial bipartition `B|B^c` of the `s+1` roles, the
deterministic intersection

```text
sigma((X_i)_(i in B)) intersect sigma((X_i)_(i in B^c)) (7.9)
```

is trivial.

#### Proof

The likelihood ratio relative to the fair product law is

```text
L=1+rho AZ.                                           (7.10)
```

Equations (7.3)--(7.5) follow immediately from orthogonality of the sign
`AZ`.  Conditional on `Z`, `A` passes through a binary symmetric channel
with correlation `rho`, while the remaining `s-1` remote sign degrees of
freedom are independent noise.  This proves the sufficiency identity in
(7.6), and direct evaluation of `E_q L log L` gives its displayed value.

On the Walsh basis, for the anchor-versus-remotes split the only
nonconstant singular pair of the conditional channel is

```text
Z ->rho A.                                             (7.11)
```

For an arbitrary bipartition, the same calculation replaces `A` and `Z`
by the full parities on the two respective blocks.  Hence every such
maximal correlation is `|rho|`, and the chi-square contraction coefficient
relative to the fixed fair input is its square.  Since
`|rho|<1`, a nonconstant variable
measurable from both sides of (7.9) would, after centering and normalizing,
have correlation one, a contradiction.  QED.

This model separates data-processing equality from hardness.  Compressing
the whole remote tuple to its parity `Z` preserves chi-square and mutual
information exactly, because (7.10) depends only on `(A,Z)`.  Yet (7.9) is
trivial and the conditional channel norm is strictly less than one.
Likelihood sufficiency has not produced a multiplicative-domain vector.

### Proposition 7.2 (tensor powers remain soft in the common-data sense)

For every finite or countably infinite copy set, the deterministic
intersection between all anchor copies and all remote copies under
`p_rho^(tensor N)` is trivial.  Finite tensor powers satisfy

```text
maximal correlation=|rho|,
eta_chi2 for the fixed fair product input=rho^2,
I_N=N I_1.                                             (7.12)
```

Consequently the information normalized by the hard anchor entropy is

```text
I_N/(N log 2)=I_1/log 2<1.                            (7.13)
```

#### Proof

The finite product conditional operator has Walsh singular values
`rho^|J|` over nonempty copy subsets `J`.  Its largest centered singular
value is therefore `|rho|`.  This proves the first two identities in
(7.12); additivity gives the third.  A nonconstant deterministic common
variable would give maximal correlation one, so no finite product has one.

For countably many copies, approximate any two `L2` functions by their
finite-copy conditional expectations.  The finite maximal-correlation
bound passes to the limit and remains `|rho|<1`.  Hence the countable
intersection is also trivial.  QED.

Equations (6.4) and (7.12) now coexist:

```text
theta(p_rho^(tensor N),q^(tensor N))->1,
but maximal correlation stays |rho|<1.                (7.14)
```

This is the decisive stress against interpreting normalized chi-square
extremality as a hard endpoint.

---

## 8. Extremality and exact graph admissibility of noisy parity

Place an iid copy of (7.1) at each ordinary time `t in Z` and let the
diagonal transformation be the bilateral shift.  Every coordinate process
is a fair Bernoulli shift, every proper collection of coordinate processes
is independent, and the full joining system is Bernoulli.  It is therefore
ergodic and an extreme point of the compact convex set of diagonal-invariant
joinings with these prescribed proper marginals.

The noise remains genuinely soft.  The anchor process and the remote
coalition process form a coordinatewise BSC of correlation `rho`, so the
countable-time version of Proposition 7.2 makes their deterministic common
sigma algebra trivial.  Ergodic or Choquet extremality has not removed the
iid parity noise.

At one letter there is a convex identity

```text
p_rho=((1+rho)/2)p_1+((1-rho)/2)p_(-1),               (8.1)
```

but the stationary iid law `p_rho^(tensor Z)` is not the invariant mixture
of the two hard stationary laws: its sign noise is refreshed at every time.
Its Bernoulli ergodicity makes this distinction exact.

There are therefore two answers to whether noisy parity is an admissible
extremal.

- **In the ambient invariant proper-product joining class:** yes.  Its iid
  stationary extension is an ergodic extreme point, and all the soft
  functional values above remain strict.
- **In the genuine class `C_r(T)` of off-diagonal clusters of one mixing
  `Z`-automorphism:** not established.  For the literal Bernoulli shift,
  widely separated coordinate blocks converge to product, so (7.1) is not
  obtained from its ordinary graph rows.  No theorem promotes the abstract
  ergodic joining to a graph cluster of some mixing `T`.

Thus noisy parity cannot be used as a counterexample to the desired
multiple-mixing theorem.  It is an exact adversarial model for every step
which uses only proper marginals, ergodicity, Choquet extremality,
data-processing equality, tensorization, or invariant joining structure and
does not use an additional identity peculiar to one-generator graph origin.

---

## 9. Audit of the alternative functionals

The same boundary appears for the other natural choices.

### 9.1 Top-channel operator norm

`beta(lambda)=||N_lambda||` has the correct hard endpoint `beta=1`, where
norm attainment gives a deterministic anchor-versus-coalition variable.
But:

```text
joining compactness gives only lower semicontinuity of beta;
tensor products satisfy beta(p_rho^(tensor N))=|rho|;
data processing only decreases beta;
equality can come from selecting one tensor copy.      (9.1)
```

No maximizing or amplifying step forces `beta=1`.

### 9.2 Chi-square SDPI

For the fixed fair input/reference, the coefficient tensorizes as a
maximum, so noisy parity retains the strict value `rho^2` at every tensor
depth.  Equality under a sufficient statistic identifies the optimal binary
channel direction, not a deterministic coordinate factor.  This qualifier
is essential: the unrestricted channel-only coefficient for a product BSC
can be increased by correlated input laws concentrated near remote
codewords, and is not the functional asserted here.

### 9.3 Mutual information

For fixed finite quantization, mutual information is continuous and obeys
data processing.  It is additive under tensor products.  Dividing by hard
anchor entropy leaves the strict constant in (7.13); using a bounded
transform such as `1-exp(-I)` makes every positive iid information rate tend
to one, but that endpoint is again joint-versus-product singularity.  The
equality `I(A;Y)=I(A;Z)` in noisy parity is ordinary sufficiency with
residual BSC noise.

### 9.4 Finite-alphabet ambient maximization

If one maximizes over the entire polytope of one-letter proper-product laws,
the binary parity segment reaches a hard endpoint at `|rho|=1`.  That
operation decomposes the soft law into (8.1).  Proposition 2.2 is precisely
why the endpoint components cannot be substituted for an actual soft graph
cluster: convex deconvolution is not selection of a subsequence of graph
rows.

---

## 10. Exact surviving gap

The compact graph-hull theorem permits the following legitimate starting
point:

```text
choose one fixed finite partition P;
maximize D_P over C_r(T);
retain an actual separated graph sequence converging to the maximizer.    (10.1)
```

To turn (10.1) into a proof, one still needs a new operation `Phi` satisfying
all three properties

```text
Phi(C_r(T)) lies in the same compact graph-origin class;
D_P(Phi(lambda))>=D_P(lambda);
strict inequality holds for every soft nonproduct lambda.                 (10.2)
```

At an extremal maximizer, (10.2) would force the hard equality case.  None
of the audited operations has these properties:

```text
factors/noise:                 defect decreases;
tensor powers:                 system and quantization change;
hard-capacity normalization:   soft parity does not amplify;
bounded chi-square transform:  endpoint is only singularity;
ergodic/Choquet components:     graph origin is lost;
conditional square/composition:graph origin is lost.                     (10.3)
```

Producing `Phi` from a same-row identity special to powers of one fixed `T`
would be genuinely new information.  Merely assuming every relevant
pairwise-independent joining is product, or treating the conditional square
as another graph cluster, would be circular.

---

## 11. Quantifier and circularity audit

1. `C_r(T)` uses ordinary convergence along arbitrary integer tuples with
   all pairwise differences escaping; no Cesaro or density replacement is
   made.
2. Common normalization of times is unnecessary, and all closure statements
   allow signed integers.
3. Tensor powers use the same separated tuple in every copy; independent
   rows or independently chosen stages are not substituted.
4. Factors are fixed shift-equivariant maps before the graph stage varies.
5. Ergodic components preserve proper product marginals but are never called
   graph clusters.
6. The conditional replica square is never called an off-diagonal cluster.
7. Noisy parity is used only as an abstract invariant extremal stress, not as
   a claimed mixing-`Z` graph realization.
8. Chi-square equality is kept typed as a likelihood-sufficiency statement;
   it is not identified with multiplicative-domain equality for the joining
   channel.
9. Infinite tensor singularity is not converted into a nonconstant common
   variable.
10. The remaining operation (10.2) is explicitly unproved and is not used to
    assert multiple mixing.

Status: completed/registered.
