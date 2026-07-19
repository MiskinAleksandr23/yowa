# R-329: stable formulas, diagonal matching, and canonical bases

## 0. Scope and verdict

This round audits one narrowly model-theoretic proposal.  The atomless
probability algebra is stable, so each fixed formula has the double-limit
property.  Could one apply that fact to independently indexed halves of a
bad row, turn the nonzero matched diagonal into a definable common factor or
canonical base, and then use the fact that all entries came from powers of
one automorphism?

The exact answer is negative at the level of stability alone.

1. A bad row gives a single fixed Hilbert formula and a cross-row matrix

   ```text
   C_(m,n)=<a_m,b_n>,       C_(m,m)->c!=0.              (0.1)
   ```

   After a common row translation, `a_m` is weakly null by twofold mixing.
   After thinning, `b_m` is weakly convergent.  Both iterated limits of
   `C_(m,n)` therefore exist and equal zero.
2. Hilbert weak compactness proves the double-limit equality with all
   quantifiers.  It does not evaluate a coupled diagonal.  Arbitrarily large
   finite submatrices can be thinned to `c delta_(m,n)`, and an ultrapower
   contains the exact delta matrix.
3. Independent copies of the complete bad-row cluster law give an exact
   stationary matrix `c delta_(m,n)`.  This is a stable equality-tag, not an
   order pattern.
4. The diagonal type has a nontrivial canonical base in its own destination
   cell; off-diagonal types are nonforking.  The canonical bases form an
   independent, weakly null family.  Stability records the matching label
   but does not identify the labels or create a common standard factor.
5. A soft XOR Bernoulli shift makes this calculation explicit.  Its
   diagonal canonical base is the current partner coordinate, while the two
   complete process factors have trivial deterministic intersection.  At
   hard XOR the common factor exists cell by cell, but those factors move
   independently under the shift.
6. Ordinary stationarity and even standard cyclicity of the replica labels
   preserve `delta_(m,n)`.  A hyperfinite cyclic permutation does the same.
   What is missing is a theorem saying that the replica-label match is
   definable by a fixed standard term in the original `T`-structure.
7. In probability-algebra language, the assertion that the last role is
   nonforking from the other roles is exactly that the cluster joining is
   product.  Thus the origin-sensitive nonforking promotion needed here is
   equivalent to the desired multiple-mixing step, not a consequence of
   general stability.

The Hilbert delta obstruction itself was already isolated in R-046 and
R-055, and the generalized-indiscernible equality tag in R-185.  The new
content of this note is the fixed physical matrix with its fully quantified
weak-compactness extraction, the explicit canonical-base computation, and
the audit of stationarity/internal cyclicity at that canonical-base level.
No entropy or tail argument is used.

---

## 1. A fixed physical formula from one bad row

Let `T` be an invertible probability automorphism which is mixing through
order `r-1`, where `r>=3` is a least possibly failed order.  By multilinear
centering and passage to real or imaginary parts, take real functions

```text
f_0,...,f_(r-1) in L^infinity(mu),
int f_i dmu=0,             ||f_i||_infinity<=1,         (1.1)
```

and integer rows with

```text
min_(i!=j)|n_i(m)-n_j(m)|->infinity,
c_m=int product_(i<r)U_T^(n_i(m))f_i dmu ->c!=0.       (1.2)
```

A common translation of a row does not change `c_m`.  Put

```text
s_m=m-n_0(m),            t_i(m)=n_i(m)+s_m,            (1.3)
a_m=U_T^m f_0,
b_m=product_(i=1)^(r-1)U_T^(t_i(m))f_i.                (1.4)
```

Then `||a_m||_2,||b_m||_2<=1` and

```text
C_(m,n)=<a_m,b_n>,       C_(m,m)=c_m.                  (1.5)
```

All time dependence is now in the parameters `a_m,b_n`; the formula

```text
phi(x,y)=<x,y>                                             (1.6)
```

is fixed.  This distinction is essential: writing a new formula containing
`T^(n_i(m))` for every `m` would not invoke stability of one formula.

**Lemma 1.1 (one weak-null half).**  The sequence `(a_m)` converges weakly
to zero in `L^2(mu)` using only twofold mixing of `T`.

**Proof.**  For bounded `h`,

```text
<h,U_T^m f_0> -> conjugate(int h) int f_0=0.            (1.7)
```

Bounded functions are dense in `L^2`, and the `a_m` have uniformly bounded
norm.  QED.

By Hilbert weak compactness and Eberlein--Smulian, pass to a subsequence,
without changing notation, for which

```text
b_m ->b weakly in L^2.                                  (1.8)
```

The diagonal limit in (1.2) is retained.

**Proposition 1.2 (physical iterated-limit ledger).**  For the thinned
matrix (1.5), both ordinary iterated limits exist and

```text
lim_m lim_n C_(m,n)
 =lim_n lim_m C_(m,n)=0,                               (1.9)
```

while `C_(m,m)->c!=0`.

**Proof.**  For fixed `m`, (1.8) gives

```text
lim_n C_(m,n)=<a_m,b>,
```

and Lemma 1.1 then sends this value to zero as `m->infinity`.  For fixed
`n`, Lemma 1.1 directly gives `lim_m C_(m,n)=0`; its outer limit is zero.
The diagonal identity is (1.5).  QED.

Thus the actual one-`T` matrix already satisfies the stable double-limit
conclusion.  Stability has not compared the coupled choice `n=m` with either
independent Fubini order.

---

## 2. The exact Hilbert double-limit theorem

The relevant stable-formula fact can be proved without any model-theoretic
black box.

**Theorem 2.1 (fully quantified Hilbert double limit).**  Let `H` be a real
or complex Hilbert space and let `(x_m)`, `(y_n)` be norm-bounded sequences.
Assume that all four scalar limits appearing below exist:

```text
alpha_m=lim_n <x_m,y_n>       for every m,
alpha=lim_m alpha_m,
beta_n=lim_m <x_m,y_n>        for every n,
beta=lim_n beta_n.                                      (2.1)
```

Then

```text
alpha=beta.                                             (2.2)
```

**Proof.**  Choose a weakly convergent subsequence
`y_(n_j)->y`.  Since the inner limits in (2.1) are full limits,

```text
alpha_m=<x_m,y>                                         (2.3)
```

for every `m`.  Choose a weakly convergent subsequence
`x_(m_i)->x`.  Equations (2.1)--(2.3) give

```text
alpha=lim_i<x_(m_i),y>=<x,y>.                           (2.4)
```

For fixed `n`, the other full inner limit gives

```text
beta_n=<x,y_n>.                                         (2.5)
```

Taking the full outer limit along the subsequence `(n_j)` yields

```text
beta=lim_j<x,y_(n_j)>=<x,y>=alpha.                      (2.6)
```

QED.

The same statement for nets follows from weak compactness of the closed
bounded ball.  The sequential form is exact here because all fixed
observables generate a separable `L^2` space.

Every event formula `mu(A intersect B)` is a Hilbert pairing of indicators.
A fixed finite block-correlation predicate is a finite linear combination
of such pairings, or a pairing of two bounded block products.  Therefore
Theorem 2.1 is the concrete double-limit property of the probability-
algebra formulas used in this round.  General stability of the atomless
probability algebra gives the same conclusion for every definable
predicate, but no stronger diagonal conclusion.

For comparison,

```text
H_(m,n)=1_{m<=n}                                        (2.7)
```

has iterated limits `1` and `0` and is forbidden by stability.  In contrast,

```text
D_(m,n)=delta_(m,n)=<e_m,e_n>_(l^2)                    (2.8)
```

has both iterated limits zero and diagonal one.  It is itself a Hilbert
formula matrix and hence is the canonical stable matching stress.

---

## 3. Quantitative extraction of the delta marker

The physical matrix can be thinned to finite delta matrices of arbitrary
size; this is stronger than merely knowing (1.9).

**Lemma 3.1 (finite almost-delta extraction).**  Suppose

```text
x_m->0 weakly,       y_m->y weakly,
<x_m,y_m>->c.                                          (3.1)
```

For every integer `N>=1`, every `epsilon>0`, and every starting index `M`,
there are

```text
M<=m_1<...<m_N                                          (3.2)
```

such that

```text
|<x_(m_j),y_(m_j)>-c|<epsilon,
|<x_(m_i),y_(m_j)>|<epsilon       whenever i!=j.       (3.3)
```

**Proof.**  Choose the indices recursively.  When choosing `m_j`, make it
large enough that

```text
|<x_(m_j),y_(m_j)>-c|<epsilon,
|<x_(m_j),y>|<epsilon/2,
|<x_(m_j),y_(m_i)>|<epsilon                    (i<j),
|<x_(m_i),y_(m_j)-y>|<epsilon/2                (i<j).  (3.4)
```

The first condition follows from the diagonal limit, the next two from
`x_m->0`, and the last from `y_m->y`.  For `i<j`, the two orientations in
(3.3) follow respectively from the last two conditions in (3.4) and from

```text
|<x_(m_i),y_(m_j)>|
 <=|<x_(m_i),y>|+|<x_(m_i),y_(m_j)-y>|<epsilon.         (3.5)
```

The earlier index `m_i` was chosen with the second condition of (3.4).
QED.

**Corollary 3.2 (exact ultrapower marker).**  A Hilbert ultrapower contains
bounded sequences `(hat x_j)`, `(hat y_j)` with

```text
<hat x_i,hat y_j>=c delta_(i,j).                        (3.6)
```

**Proof.**  For stage `N`, apply Lemma 3.1 with error `1/N`, starting after
`N`, and retain the resulting first `N` pairs.  For each fixed label `j`,
take its `j`th pair along stages `N>=j` and pass to a nonprincipal metric
ultraproduct.  Equations (3.3) become (3.6).  QED.

This corollary is a spreading template, not a claim that the `hat x_j` and
`hat y_j` are standard powers of the original functions.  Their row labels
are external ultraproduct tags.  R-023's standard-copy audit is exactly the
warning that weak standard part is not multiplicative and that the constant
copy is not definable inside the ultrapower.

---

## 4. Exact independently indexed bad blocks

Let `lambda` be a cluster joining of the original row graph joinings.  On a
least-order failure its proper coordinate marginals are product:

```text
lambda_I=mu^I       for every proper I subsetneq [r].  (4.1)
```

Fix a nontrivial partition `[r]=I disjoint_union J` and, on one `lambda`
cell, put

```text
P=product_(i in I) f_i(x_i),
Q=product_(j in J) f_j(x_j).                            (4.2)
```

Then (4.1), centering, and (1.2) give

```text
E_lambda P=E_lambda Q=0,
E_lambda PQ=c.                                         (4.3)
```

Take iid cells with law `lambda`, indexed by `k in Z`, and let `S` shift the
cell index.  Write `P_k=P o S^k`, `Q_k=Q o S^k`.

**Proposition 4.1 (exact stable bad-block matrix).**  The cell shift `S` is
Bernoulli and mixing of all orders, and

```text
E(P_m Q_n)=c delta_(m,n).                               (4.4)
```

**Proof.**  A matched cell has value `c` by (4.3).  Distinct cells are
independent and each block product is centered, giving zero.  The shift of
an iid standard alphabet is Bernoulli.  QED.

This exact model keeps the complete bad law inside each cell, not merely its
one coefficient.  It is the block-replica construction behind R-185 and
R-316.  What (4.4) adds to the present audit is a literal fixed-formula
matrix on which the canonical base can be computed.  It must not be called
an off-diagonal realization by the original `T`: the new shift moves whole
copies of `lambda` and does not generate the internal row shapes
`n_i(m)` from one original source point.

---

## 5. Conditional-law factors and canonical bases

The canonical-base calculation can be stated measure-theoretically.  Let
`X` be a standard-valued random variable and let `B` be a countably generated
probability algebra.  Choose a countable Boolean generator `D` of the Borel
sets in the range of `X`, and define

```text
CB(X/B)=sigma(E(1_{X in D}|B):D in D).                 (5.1)
```

Changing the generator does not change this completed sigma-algebra: it is
the smallest subalgebra of `B` over which the conditional law of `X` is
measurable.  In the stable theory of atomless probability algebras, its
canonical parameter in the usual imaginary sort is interdefinable with the
model-theoretic canonical base of `tp(X/B)`.  For a single binary event, its one conditional
probability already generates (5.1).

Let

```text
B_infinity=sigma(Q_n:n in Z)                            (5.2)
```

in the iid construction of Section 4, and put

```text
h_m=E(P_m|B_infinity).                                  (5.3)
```

**Lemma 5.1 (canonical bases are orthogonal tags).**  For every `m`,

```text
h_m=E(P_m|Q_m),
<h_m,Q_m>=c,
||h_m||_2>=|c|/||Q||_2.                                (5.4)
```

For `m!=n`,

```text
E(P_m|Q_n)=0,
<h_m,h_n>=0.                                           (5.5)
```

Moreover

```text
CB(P_m/B_infinity) subset sigma(Q_m),                  (5.6)
```

the factors in (5.6) are mutually independent, and each is nontrivial when
`c!=0`.

**Proof.**  All cells other than `m` are independent of the pair
`(P_m,Q_m)`, which proves the first identity and (5.6).  Conditional
expectation gives `<h_m,Q_m>=<P_m,Q_m>=c`; Cauchy--Schwarz gives the norm
bound.  Different cell factors are independent, and every `h_m` is centered,
which proves orthogonality.  If (5.6) were trivial, `h_m=E P_m=0`, contrary
to (5.4).  QED.

Thus a nonzero diagonal does produce a nontrivial canonical base, but it
produces a **different base in every matched cell**.  The family is exactly
the Hilbert tag family of (2.8).  Neither weak compactness nor stability
turns it into one nonzero common factor.

There is also no general implication from “nontrivial canonical base” to a
deterministic common factor of the source and parameter algebras.  The next
model makes that distinction exact.

---

## 6. Soft XOR: an explicit canonical-base computation

Fix `0<|rho|<1`.  In every cell `k in Z`, take independent fair signs
`A_k,B_k` and an independent sign `N_k` with `E N_k=rho`.  Put

```text
C_k=A_k B_k N_k.                                       (6.1)
```

Then the cell law is

```text
P(A_k=a,B_k=b,C_k=c)=2^(-3)(1+rho abc).                (6.2)
```

Every proper role marginal is fair product, while

```text
E(A_kB_kC_k)=rho.                                      (6.3)
```

Split the roles by

```text
P_k=A_kB_k,                Q_k=C_k=P_kN_k.             (6.4)
```

The cell shift is a Bernoulli automorphism, and

```text
E(P_mQ_n)=rho delta_(m,n).                              (6.5)
```

**Proposition 6.1 (exact soft-XOR canonical base).**  With
`B_infinity=sigma(Q_n:n in Z)`,

```text
E(P_m|B_infinity)=rho Q_m,                              (6.6)
CB(P_m/B_infinity)=sigma(Q_m)                           (6.7)
```

modulo completion.  For `n!=m`, `P_m` is independent from `Q_n`, so its
type over `Q_n` is the nonforking extension of its parameter-free type.  The
diagonal type over `Q_m` forks over the empty algebra whenever `rho!=0`.

**Proof.**  The pair `(P_m,Q_m)` consists of a fair sign sent through a
binary symmetric channel with correlation `rho`, so

```text
E(P_m|Q_m)=rho Q_m.                                    (6.8)
```

Other cells are independent, proving (6.6).  For the event `{P_m=1}` its
conditional probability is `(1+rho Q_m)/2`.  Since `rho!=0`, this conditional
probability recovers the event `{Q_m=1}` and proves (6.7).  Independence and
nonforking coincide in the atomless probability algebra.  QED.

Despite (6.7), the two complete process factors have no nontrivial
deterministic common part.

**Proposition 6.2 (no common factor at soft XOR).**  Put

```text
A_P=sigma(P_k:k in Z),       A_Q=sigma(Q_k:k in Z).    (6.9)
```

Then

```text
A_P intersect A_Q={emptyset,Omega} mod 0.              (6.10)
```

**Proof.**  The conditional expectation operator from `L^2(A_P)` to
`L^2(A_Q)` sends each nonempty Walsh character to

```text
product_(k in F)P_k |-> rho^|F| product_(k in F)Q_k.   (6.11)
```

Hence its operator norm on the centered subspace is `|rho|`.  If a centered
`H` is measurable with respect to both factors, represent it as `F(P)` and
`G(Q)`.  Then

```text
||H||_2^2=E(F(P)G(Q))
 <=|rho| ||F||_2||G||_2=|rho|||H||_2^2.                (6.12)
```

Since `|rho|<1`, `H=0`.  Indicators of common events are therefore constant.
QED.

At the hard endpoint `rho=1`, one has `Q_k=P_k`: the XOR law gives an exact
cellwise common factor.  But the factors `sigma(P_k)` are independent for
different `k`, and the Bernoulli shift sends the `k`th factor to the
`(k+1)`st.  Hard XOR therefore changes “no common factor” into “a moving
family of common factors”; it still does not produce one fixed nonzero
factor shared by all matched rows.

---

## 7. Stationarity and internal cyclicity preserve matching

The soft-XOR construction is stronger than abstract block exchangeability:

```text
P_m=U_S^mP_0,              Q_m=U_S^mQ_0,               (7.1)
CB(P_m/B_infinity)=U_S^m sigma(Q_0).                   (7.2)
```

Thus both sides are standard powers of fixed observables under one mixing
automorphism, and the canonical bases are covariant under the same shift.
Stationarity says

```text
CB_(m+h)=U_S^h CB_m;                                    (7.3)
```

it does not say `CB_(m+h)=CB_m`.  The stable Toeplitz matrix

```text
rho 1_{m-n=0}                                          (7.4)
```

is perfectly compatible with mixing: the exceptional diagonal is the fixed
lag zero, while mixing concerns `|m-n|->infinity`.

This does not realize the original bad separated shapes.  In (7.1) the
whole bad law is one alphabet cell.  Within an original bad row, every
relative time tends to infinity.  Passing from the physical matrix of
Section 1 to (7.1) has replaced that geometry by a new replica-time
coordinate.

Finite and internal cycles do not restore it.  On `N` iid soft-XOR cells,
cyclic rotation gives

```text
E(P_aQ_b)=rho 1_{a=b mod N}.                            (7.5)
```

An ultraproduct over `N->infinity` has an internal cyclic permutation and
retains the exact delta matrix on all standard labels.  Equality of labels
is invariant under simultaneous rotation, so cyclicity preserves rather
than erases the matching relation.

For the original row sequence, a formal map `m|->m+1` on row labels is not
generally induced by any one standard power of `T`: the vector of differences

```text
(n_i(m+1)-n_i(m))_(i<r)                                (7.6)
```

need not be constant across roles or across `m`.  In an ultrapower it may be
represented by hyperinteger powers, but standard-orbit membership is not a
definable predicate in the language with only `T`.  Consequently neither
stationarity of the replica model nor internal cyclicity descends the
matching tag to a fixed standard `T`-definable factor.

---

## 8. The exact nonforking statement is the target

Let `lambda` be an invariant cluster joining of a separated row, and let
`A_i` be its coordinate probability algebras.  In the language with the
automorphism named, replace `A_i` by its full standard orbit closure

```text
tilde A_i=join_(k in Z) T^k A_i.                        (8.1)
```

Lower-order mixing says that every proper family of the `tilde A_i` is
probabilistically independent; in stable-theory language it is a proper-face
nonforking circuit.

**Theorem 8.1 (target/nonforking equivalence).**  Under the standing
proper-marginal hypothesis (4.1), the following are equivalent.

1. `lambda=mu^r`.
2. The coordinate algebras `A_0,...,A_(r-1)` are jointly independent.
3. In the pure probability algebra,

   ```text
   A_(r-1) independent_from join_(i<r-1)A_i over emptyset.   (8.2)
   ```

4. In the theory with the automorphism named,

   ```text
   tilde A_(r-1) independent_from
       join_(i<r-1)tilde A_i over emptyset.             (8.3)
   ```

5. The conditional-law factor, equivalently the canonical base, of the last
   coordinate over the other coordinates is parameter-free/trivial.
6. Every centered rectangular coefficient

   ```text
   int product_(i<r)g_i(x_i)d lambda                    (8.4)
   ```

   is zero.

**Proof.**  Product measure is equivalent to independence of the coordinate
sigma-algebras, giving `1<=>2`.  Nonforking in the atomless probability
algebra is conditional probabilistic independence.  Since (4.1) already
makes the first `r-1` coordinate algebras jointly independent, this gives
`2<=>3` and the canonical-base formulation `3<=>5`.  The cluster joining is
invariant; product joining makes all standard orbit closures independent, while (8.3)
implies independence of their time-zero subalgebras, giving `1<=>4`.
Finally rectangular bounded functions determine a probability measure, so
`2<=>6` by a monotone-class argument.  QED.

Quantified over every separated row and every cluster joining, statement 1
is precisely mixing of order `r`.  Hence the implication

```text
every proper role family nonforking
+ all roles have finite-stage power provenance from one T
=> the full role family nonforking                         (8.5)
```

is the desired induction step itself.  Stability permits finite dependence
circuits and does not prove (8.5).

The same boundary appears already for one split.  Let `(X,Y)` and
`(X',Y')` be iid copies of a joint law.  Then

```text
tp(X/Y)=tp(X'/Y)                                        (8.6)
```

implies `X` is independent of `Y`, because `X'` is independent of `Y` and
equality of types gives

```text
E f(X)g(Y)=E f(X')g(Y)=E f(X)E g(Y)                    (8.7)
```

for all bounded tests.  Thus identifying a diagonal canonical base with an
off-diagonal nonforking base is not harmless label descent; it is exactly
the one-role rematching/product assertion isolated in R-316.

---

## 9. Final boundary

The stable-formula route proves, with no missing compactness step,

```text
physical bad-row matrix
 -> fixed Hilbert formula
 -> commuting independent iterated limits
 -> arbitrarily accurate finite c delta matrices.       (9.1)
```

It does not prove

```text
matched diagonal type = an off-diagonal nonforking type. (9.2)
```

The stress models locate every failed shortcut:

```text
<e_m,e_n>=delta_(m,n):
    Hilbert weak compactness and stability allow matching;

soft XOR Bernoulli shift:
    diagonal Cb_m=sigma(Q_m), off-diagonal type nonforking,
    but the two process factors have trivial common part;

hard XOR:
    a common factor exists only cell by cell and moves with m;

finite/internal cycles:
    simultaneous cyclicity preserves equality of labels;

original powers of T:
    the row-label shift is not one fixed standard T-term.              (9.3)
```

A successful model-theoretic continuation would require an origin-sensitive
standardness theorem: finite-stage singular graph provenance from one fixed
`T` would have to make the matching canonical base non-escaping, or make the
matched type equal its nonforking rematching, while retaining the bad
coefficient.  The first conclusion is false for generic stable or stationary
models; the second is equivalent to the target by Theorem 8.1.  Stability
therefore classifies the defect as an escaping equality tag but does not
eliminate it.
