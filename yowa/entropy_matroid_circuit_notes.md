# R-072: entropy circuits, translated elimination, and the marked-group gap

## 0. Verdict

There is an exact entropy-circuit calculation, but it does not by itself
produce a matroid.

Let `C` have `r` finite-alphabet coordinates, all with one-coordinate
entropy `L`, and suppose every proper marginal on `C` is product.  If

```text
tau = sum_(i in C) H(X_i)-H(X_C),
```

then

```text
H(X_S)=|S|L                         (S proper subset of C),
H(X_C)=rL-tau,
H(X_i|X_(C\{i}))=L-tau              (i in C),
0<=tau<=L.                                                   (0.1)
```

Thus a nonproduct law with `0<tau<L` is only a **soft statistical
circuit**.  It becomes the scaled uniform-matroid circuit `U_(r-1,r)`
exactly at the additional entropy-saturation equality `tau=L`.  Noisy
parity realizes every intermediate value.

Even exact local circuits need a simultaneous equality before they
eliminate as exact circuits.  If two perfect circuits have only one common
vertex `e`, with private petals `A,B`, the exact obstruction is

```text
gamma=I(A;B|e).                                           (0.2)
```

The union with `e` deleted is a perfect circuit if and only if `gamma=0`.
When `gamma>0`, every one-vertex deletion of that union has total
correlation exactly `gamma`.  This is the precise Shannon-submodularity
cost which a one-row law does not control.

There are three separate negative conclusions.

1. Minimal nonproduct sets do not satisfy circuit elimination.  Two noisy
   parity defects can use different information channels of their common
   vertex while the deleted endpoint is exactly product.
2. Locally saturated quasigroup circuits do not make the ambient entropy
   vector matroidal.  A nonabelian group example leaves a fractional
   conjugacy-class dependence in the eliminated endpoint.
3. Global dependence extremality gives equality of **posterior vectors**.
   Finite attainment gives a common finite-block posterior and general
   attainment gives only a countable pro-row posterior.  Neither equality
   says `tau=L`, supplies the conditional independence (0.2), or puts the
   common variable at one standard orbit site.

There is also a sharp positive one-dimensional theorem.  If a fixed finite
alphabet process on `Z` has one fixed finite perfect circuit at every
translate, the two extreme coordinates give a reversible finite-memory
recurrence.  The process has finite support and a finite period, hence a
two-point circuit.  In a finite-field Laurent model this is the fact that a
polynomial with nonzero endpoints divides a binomial.  Finiteness, not
Laurent Noetherianity, is doing the work.

The off-diagonal problem never supplies that hypothesis at a finite
standard level.  At finite graph stages the circuit law is approximate and
its support moves.  It becomes exact only in a marked higher-rank limit or
at hyperinteger positions in an ultrapower.  A binomial or circuit
consequence there can require a moving distance and a growing number of
translated relations.  The only direct transfer estimate is
`certificate cost times row error`.  Global/pro extremality gives no bound
on that product.

## 1. The finite symbolic input and two meanings of circuit

Let `r>=3` be a least failed mixing order.  Choose one finite partition
`P` which detects a nonproduct cluster joining and put

```text
xi_n=P o T^n,                 pi=Law(xi_0),
L=H(pi)>0.                                                    (1.1)
```

After a common translation, a finite permutation subsequence, and a
further subsequence, the times may be written

```text
0=c_(0,m)<c_(1,m)<...<c_(r-1,m),
min_(i!=j)|c_(i,m)-c_(j,m)| -> infinity,                     (1.2)
```

and the `r`-name laws converge to a law `lambda` on `A^r`.
Minimality of `r` gives

```text
lambda_S=pi^S for every proper S,       lambda!=pi^r.         (1.3)
```

The ordering in (1.2) is only notation.  Starting with arbitrary signed
times, subtract their minimum after selecting one of finitely many order
types.  Equivalently, retain signed Laurent exponents and multiply by a
monomial.  Every statement below depends only on differences and therefore
includes negative times.

For finite variables let

```text
h(S)=H(X_S).                                                (1.4)
```

It is important to distinguish the following notions.

* A **statistical circuit** is an inclusion-minimal set whose joint law is
  not the product of its one-coordinate laws.
* An equal-entropy **perfect entropy circuit** is a set `C` for which

  ```text
  h(S)=|S|L                    (S proper subset of C),
  h(C)=(|C|-1)L.                                           (1.5)
  ```

  Each coordinate is then determined by all the others.
* A global entropy polymatroid is **matroidal at scale `L`** if `h/L` is a
  matroid rank function on every finite set.  Having a few restrictions of
  the form (1.5) does not imply this global property.

The first notion records pure top-order dependence, including noisy
dependence.  Only the second is a circuit of the entropy rank in the usual
matroid sense.

### Lemma 1.1 (the exact one-row ledger)

Let `C` have `r` coordinates of entropy `L` and suppose all proper
marginals are product.  Define

```text
tau=TC(X_C)=sum_(i in C)H(X_i)-H(X_C).                    (1.6)
```

Then (0.1) holds.  In particular, `C` is a perfect entropy circuit if and
only if `tau=L`.

**Proof.**  The proper-product hypothesis gives `h(S)=|S|L` for every
proper `S`.  Therefore

```text
H(X_i|X_(C\{i}))
 =H(X_C)-H(X_(C\{i}))
 =(rL-tau)-(r-1)L=L-tau.                                (1.7)
```

Conditional entropy is nonnegative, so `tau<=L`; total correlation is
nonnegative, so `tau>=0`.  Equality `tau=L` is exactly zero conditional
entropy in (1.7) for every `i`, and gives (1.5).  QED.

For uniform `q`-point coordinates and `tau=log q`, the support has exactly
`q^(r-1)` points, all of mass `q^(-(r-1))`, and projection after deleting
any coordinate is a bijection.  Hence the missing coordinate is an
`(r-1)`-ary quasigroup (a Latin hypercube) function of the others.  The
converse is immediate.  Associativity and commutativity are not involved.

### Example 1.2 (noisy parity fills the whole soft interval)

For fair signs let

```text
P_rho(x_1,...,x_r)=2^(-r)(1+rho product_i x_i),
-1<=rho<=1.                                                (1.8)
```

Every proper marginal is uniform product and, in bits,

```text
tau=d(rho)=1-h_2((1+rho)/2),
H(X_i|X_(-i))=h_2((1+rho)/2).                            (1.9)
```

For `0<|rho|<1` this is a statistical circuit but not a matroid circuit.
Only exact parity, `|rho|=1`, is `U_(r-1,r)`.

Scaling a rational entropy vector does not repair the issue.  If
`tau/L=a/b`, then scaling makes the singleton rank `b` and the last
increment `b-a`, an integer strictly between zero and the full singleton
rank.  This can be a discrete polymatroid, but it still gives no functional
recovery and no ordinary matroid circuit.

## 2. Exact entropy equalities and what circuit elimination would need

For arbitrary finite variable families, Shannon submodularity has the exact
gap

```text
h(S)+h(R)-h(S intersect R)-h(S union R)
 =I(X_(S\R);X_(R\S)|X_(S intersect R)).                 (2.1)
```

Thus equality holds if and only if the two private blocks are conditionally
independent over the intersection.  Monotonicity has the exact gap

```text
h(S union {i})-h(S)=H(X_i|X_S),                         (2.2)
```

and equality holds if and only if `X_i` is a measurable function of `X_S`.
These are the only entropy equality cases used below.

There is a useful global quantization criterion.  If every singleton has
entropy `L` and

```text
h(S)/L is an integer for every finite S,                         (2.3)
```

then `h/L` is a matroid rank function: entropy gives normalization,
monotonicity and submodularity, while subadditivity gives
`h(S)/L<=|S|`.  Conversely, a matroidal entropy vector has (2.3).
One-row proper marginals and extremality supply no such global integrality.

### Lemma 2.1 (two partial circuits have a shared-entropy capacity)

Let `e,A,B` be disjoint blocks, and put

```text
tau_A=I(e;A),             tau_B=I(e;B).                (2.4)
```

Then

```text
I(A;B)
 =tau_A+tau_B-H(e)+H(e|A,B)+I(A;B|e),                 (2.5)

I(A;B)>=max(0,tau_A+tau_B-H(e)).                      (2.6)
```

Equality in the untruncated lower bound holds exactly when `e` is
determined by `(A,B)` and `A` and `B` are conditionally independent given
`e`.

**Proof.**  Expand each mutual information in conditional entropies.  The
right side of (2.5) becomes

```text
H(e)-H(e|A)-H(e|B)+H(e|A,B)+I(A;B|e)=I(A;B).
```

The two last terms in (2.5) are nonnegative.  QED.

If both petals determine a common `L`-bit secret, (2.6) forces at least
`L` bits of endpoint dependence.  Partial defects can instead use disjoint
parts of the entropy capacity of `e`.

### Example 2.2 (statistical circuits violate elimination)

Let `e,a_i,b_i` be fair signs, with `1<=i<=r-1`, and give the full vector
the density

```text
2^(-(2r-1))
 (1+alpha e product_i a_i+beta e product_i b_i),
|alpha|+|beta|<=1.                                     (2.7)
```

The sets

```text
C_A={e,a_1,...,a_(r-1)},
C_B={e,b_1,...,b_(r-1)}                                (2.8)
```

are noisy-parity statistical circuits.  Summing over `e` shows that all
`a_i,b_j` together are exactly product.  Hence there is no statistical
circuit in `(C_A union C_B)\{e}`.  Minimal nonproduct sets therefore do not
satisfy the matroid circuit-elimination axiom.

For `alpha=beta=1/2`, each circuit deficit is

```text
d(1/2)=0.1887218755 bits,                              (2.9)
```

the full density in (2.7) has deficit `1/2` bit, and the submodularity gap
is

```text
I(A;B|e)=1/2-2d(1/2)=0.1225562489 bits.               (2.10)
```

The endpoint remains product because the two defects together do not
saturate the one-bit common vertex in (2.6).

### Example 2.3 (a sharp discrete-polymatroid gap)

Take independent fair bit pairs

```text
A_i=(Y_i,Z_i),       B_i=(P_i,Q_i),       1<=i<=r-1,
e=(xor_i Y_i, xor_i P_i).                              (2.11)
```

Every vertex has entropy two bits.  Every proper marginal of `C_A` and
`C_B` in (2.8), now interpreted with the pair-valued vertices, is product,
but each full set has only a one-bit entropy deficit.  The complete entropy
vector is

```text
H(X_S)=2|S|-1_(C_A subset S)-1_(C_B subset S).         (2.12)
```

The endpoint `A union B` is product and entropy submodularity for
`C_A,C_B` is exactly tight.  Nevertheless each alleged circuit has
normalized rank `r-1/2`, not `r-1`.  A matroid containing both as circuits
would force the endpoint rank down by one full unit, whereas (2.12) leaves
it free.  Equality in submodularity cannot substitute for entropy
saturation of the shared vertex.

## 3. The exact perfect-circuit elimination lemma

The positive equality case is as sharp as the counterexamples.

### Lemma 3.1 (conditional independence is exact elimination)

Let

```text
C_1={e} union A,        C_2={e} union B,
C_1 intersect C_2={e},                                  (3.1)
```

and suppose both are perfect entropy circuits with common singleton entropy
`L`.  Put `D=A union B` and

```text
gamma=I(A;B|e).                                         (3.2)
```

Then

```text
H(D)=(|D|-1)L-gamma,                                    (3.3)
H(D\{x})=H(D)                 for every x in D,          (3.4)
TC(D\{x})=gamma               for every x in D.          (3.5)
```

Consequently the deleted union `D` is a perfect entropy circuit if and
only if

```text
gamma=0, equivalently A is conditionally independent of B given e. (3.6)
```

**Proof.**  Each circuit makes `e` a function of its petal.  It also makes
each `a in A` a function of `(e,A\{a})`, and similarly on `B`.  Thus, after
deleting `e`, one can compute it from the opposite petal and recover any
one missing element.  This proves (3.4).

Apply (2.1) to `C_1,C_2`.  Since `e` is already a function of `D`,

```text
gamma=H(C_1)+H(C_2)-H(e)-H(D)
     =(|A|+|B|-1)L-H(D),                               (3.7)
```

which is (3.3).  Equation (3.4) and the sum of the singleton entropies give
(3.5).  If `gamma=0`, every maximal proper subset of `D` is product, hence
so is every proper subset, and (3.4) makes `D` a perfect circuit.  The
converse follows from (3.5).  QED.

In a genuine matroid, the analogue of (3.6) is automatic because all rank
increments are zero or one.  In an entropic polymatroid, (3.2) is an
uncontrolled real number.  This is the exact point at which importing the
matroid circuit axiom would beg the question.

The single-intersection case is not artificial for translates on `Z`.  If
`C` is finite and `d=max C-min C`, then `C` and `C+d` meet in exactly the
pair consisting of the old maximum and the new minimum.  Hence any proposed
translation-elimination proof must at least provide (3.6) for this pair of
rows.

### Example 3.2 (nonabelian exact circuits do not globalize)

Let `G` be a finite nonabelian group, `q=|G|`, and take independent uniform

```text
X,Y_1,...,Y_(r-2),       R=Y_1...Y_(r-2),
Z=XR,                    W=RX.                         (3.8)
```

Both

```text
C_Z={X,Y_1,...,Y_(r-2),Z},
C_W={X,Y_1,...,Y_(r-2),W}                              (3.9)
```

are exact `q`-ary `[r,r-1]` MDS/quasigroup circuits.  Deleting any variable
from either ordered word relation gives a bijective parametrization by the
remaining independent uniform variables.

Nevertheless

```text
W=X^(-1)ZX.                                             (3.10)
```

Conditionally on `Z=g`, the variable `W` is uniform on the conjugacy class
`Cl(g)`.  Therefore

```text
H(Z,W)=log q+kappa,
kappa=q^(-1) sum_(g in G) log |Cl(g)|,
0<kappa<log q.                                          (3.11)
```

Every endpoint subset omitting `Z` or `W` is product.  The pair `{Z,W}` is
a soft statistical circuit, but not a matroid two-circuit; every larger
endpoint set containing the pair has it as a dependent proper subset.
Thus there is no perfect entropy circuit in the set demanded by circuit
elimination with `e=X`.

For `G=S_3`, in bits,

```text
log q=log_2 6,
kappa=(1/2)log_2 3+1/3,
H(Z,W)/log_2 6=1.4355245321.                            (3.12)
```

A matroid rank on the pair is one or two; this entropy vector is
`0.4355245321` normalized rank units from the required two-circuit.  The
example works for every `r>=3`, and shows why nonabelian quasigroup
cancellation cannot be replaced by Laurent addition.

## 4. What entropy extremality actually attains

The entropy analogue of the explained-variance functional in R-045 can be
stated exactly.  Fix a finite anchor variable `Q`.  For a finite remote
coalition `W` in an anchored separated cluster law, set

```text
J(Q;W)=I(Q;W),
D_I(Q)=sup J(Q;W),                                      (4.1)
```

where the supremum ranges over all finite coalition sizes and all their
cluster laws.  Fixed-input mutual information is convex in the channel.
Anchored finite amalgamation, exchangeable replication, and the finite
off-diagonal cap therefore give the same compactness ledger as R-045.

### Proposition 4.1 (posterior equality, finite or pro)

There is a countable pro-off-diagonal row `W_infinity`, every finite
truncation of which occurs in a finite anchored cluster law, such that

```text
I(Q;W_infinity)=D_I(Q).                                 (4.2)
```

It can be exchangeably replicated as rows `W_j`, conditionally iid over a
directing variable `Theta`, so that

```text
Q -- Theta -- W_j,
P(Q in .|W_j)=P(Q in .|Theta)       almost surely.      (4.3)
```

If a fixed finite row `W` attains `D_I(Q)`, the same equality holds with
that finite row.  For an `epsilon`-maximizer,

```text
E D_KL(P_(Q|Theta) || P_(Q|W)) <=epsilon,               (4.4)
E ||P_(Q|Theta)-P_(Q|W)||_1^2 <=2epsilon                (4.5)
```

when logarithms are natural.

**Proof ledger.**  Choose finite rows with information at least
`D_I(Q)-2^(-m)` and amalgamate them consistently.  Conditional information
along the increasing row sigma-algebras converges to (4.2).  Replicate the
whole row as in the relative de Finetti construction of R-045.  Every finite
number of finite row truncations lies in the closed convex hull of an
off-diagonal cluster class, so its information about `Q` is at most
`D_I(Q)`.  Martingale convergence first in the truncation and then in the
number of rows gives `I(Q;Theta)<=D_I(Q)`.  The Markov chain gives

```text
I(Q;Theta)-I(Q;W)
 =I(Q;Theta|W)
 =E D_KL(P_(Q|Theta)||P_(Q|W)).                         (4.6)
```

At equality the KL divergence vanishes, proving (4.3); near equality gives
(4.4), and Pinsker gives (4.5).  QED.

The common object in (4.3) is the posterior vector

```text
Z=P(Q in .|W)=P(Q in .|Theta).                         (4.7)
```

It is nonconstant when `D_I(Q)>0`, but it need not determine `Q` and need
not be independent of proper subcoalitions of `W`.  It is therefore not
automatically a secret-sharing or matroid vertex.

### Example 4.2 (noisy XOR attains but does not saturate)

Let `H,A_j` be independent fair signs, let `E` be an independent sign of
mean `rho`, and put

```text
Q=HE,                 W_j=(A_j,HA_j).                  (4.8)
```

The one-row anchored density is `1+rho qab`; all proper marginals of
`(Q,A_j,HA_j)` are product.  Yet

```text
I(Q;W_j)=1-h_2((1+rho)/2)<1,
P(Q in .|W_j)=P(Q in .|H).                             (4.9)
```

Thus the global equality may be attained by one row while the original
anchor circuit has residual conditional entropy.  The new secret `H` and
the two shares happen to form a perfect parity circuit, but `H` is a block
decoder/directing variable, not the original orbit coordinate `Q`.

With uniform shares on `Z/4Z`, the common statistic
`H=(X+Y) mod 2` is a balanced two-coloring with two points of each color in
every row and column.  It is an exact common finite secret but not a Latin
square.  For more than two shares, the common posterior can even leak to a
proper coalition while the noisy anchor remains independent of that
coalition.  Hence neither commonness nor finite attainment supplies MDS
saturation.

For a genuine MDS row over `F_q`, a uniform syndrome `H` is reconstructed
from all `r-1` shares and independent of every proper share coalition.  If
`Q=H+E` with independent full-support noise, then

```text
TC(Q,W)=I(Q;H)=log q-H(E)<log q.                       (4.10)
```

Again extremality may identify the exact syndrome while leaving the anchor
as a soft circuit.

Most importantly, in the nonattainment case (4.7) is measurable only from
the infinite pro-row.  Its finite cylinder approximations have increasing
coalition size and changing decoder.  Equality after the martingale limit
does not put an exact circuit in any finite standard cluster law.

## 5. Fixed circuits on `Z` are finite recurrences

The following theorem classifies the endpoint that this route would reach
if finite standardization actually succeeded.

### Theorem 5.1 (finite-alphabet one-dimensional circuit rigidity)

Let `(X_n)_(n in Z)` be a stationary process on a finite alphabet `A` and
let `C` be a finite set with `min C=0`, `max C=d`.  Suppose that, for every
`n`, the variables on `n+C` form a perfect entropy circuit.  Then the
support of the process has at most `|A|^d` bi-infinite sequences.  There is
an integer

```text
1<=P<=(|A|^d)!                                         (5.1)
```

such that

```text
X_(n+P)=X_n almost surely for every n.                 (5.2)
```

Thus `{n,n+P}` is a two-point entropy circuit whenever `H(X_0)>0`.  A
mixing process satisfying the hypotheses is trivial.

**Proof.**  The maximum coordinate in `n+C` is a function of the earlier
coordinates in that cell.  Hence a length-`d` state

```text
(X_n,...,X_(n+d-1))                                    (5.3)
```

determines the next symbol.  The minimum coordinate is also determined by
the other circuit coordinates, so the same state determines the preceding
symbol.  A bi-infinite support point is therefore uniquely determined by
one of the at most `|A|^d` states in (5.3).  The shift permutes this finite
support; its permutation order gives (5.1)--(5.2).  A finite invertible
mixing system has only one atom.  QED.

Only endpoint recoverability was used; proper-product marginals are more
than enough.  The theorem applies equally to nonassociative quasigroup
rules: a fixed ordered Latin recurrence is still a bijective finite-state
recurrence.

### Corollary 5.2 (finite-field Laurent classification)

Let

```text
p(u)=a_0+a_1u+...+a_du^d in F_q[u],
a_0 a_d!=0,                                             (5.4)
```

and represent the translate-generated linear matroid by

```text
V=F_q[u,u^(-1)]/(p),       v_n=u^n mod p.              (5.5)
```

The quotient has `q^d` elements and `u` is a unit.  If `P` is its
multiplicative order, then

```text
P<=q^d-1,             u^P-1 in (p).                   (5.6)
```

Thus every such finite-field recurrence has parallel positions
`v_(n+P)=v_n`; equivalently, `p` divides a binomial.  Primitive polynomials
show that the exponential scale in (5.6) is sharp in general.

The same conclusion holds for a finite abelian alphabet and an
endomorphism-valued recurrence whose two endpoint coefficients are
automorphisms: the companion state map is a permutation of a finite state
set.  A character relation with a noninvertible endpoint coefficient is
not a perfect circuit and cannot be used to infer this conclusion.

### Noetherianity alone is not the reason

Over `Q`, let

```text
p(u)=u^2-u-1,
V=Q[u,u^(-1)]/(p),          v_n=u^n mod p.              (5.7)
```

The relation module is the principal ideal `(p)`, generated by the
translates of the three-point circuit `{0,1,2}`.  The vectors `v_n` span a
two-dimensional space, every three are dependent, and no two are parallel.
Indeed, a parallel pair would make `p` divide `u^k-c`; its two roots would
then have root-of-unity ratio, which they do not.  This is the
translation-invariant finitary uniform matroid `U_(2,Z)`: all circuits have
three elements and there is no two-point circuit.

Thus even a principal Laurent ideal over a Noetherian PID need not contain
a binomial.  Over a finite field, the extra fact is that the quotient and
its unit group are finite.  Abstract shift-invariant finitary matroids are
broader still; `U_(k,Z)` already shows that translation invariance plus a
finite circuit does not imply periodic parallel classes.

## 6. Where the exact translated circuits actually live

There are four levels which must not be identified.

### 6.1 Finite standard graph stages

For each `m`, all translates of the moving cell

```text
C_m={c_(0,m),...,c_(r-1,m)} subset Z                  (6.1)
```

exist simultaneously in the original process.  But their law is only
close to `lambda`; proper marginals are only close to product and a
deterministic circuit extracted in a limiting or distillation argument has
a nonzero stage error.  The support and diameter of `C_m` change with `m`.

### 6.2 The marked affine limit

Put `alpha_i=[c_(i,m)]` in an ultrapower, or extract all fixed affine words
on an ordinary diagonal subsequence.  The maps

```text
S_i=U^(alpha_i)                                         (6.2)
```

generate a standard separable action of a quotient of `Z^(r-1)`.  The
moving cell becomes the fixed marked cell

```text
{0,e_1,...,e_(r-1)}.                                   (6.3)
```

Its law is exactly `lambda`, and every translate in the marked group has
that law.  If `lambda` happened to satisfy `tau=L`, these would be exact
translated perfect circuits.  They are circuits in the marked action, not
a fixed finite-offset recurrence for the original standard `Z` generator.

The distinction is real.  Over `F_q` on `G=Z^(r-1)`, the principal
algebraic action

```text
sum_(i=0)^(r-1) x_(g+e_i)=0,       e_0=0,              (6.4)
```

has an exact perfect linear circuit on every translate of (6.3).  The
Laurent ideal is generated by

```text
1+u_1+...+u_(r-1).                                     (6.5)
```

No nonzero binomial in one generic coordinate direction lies in this
ideal; in particular its intersection with `F_q[u_1^(+-1)]` is zero.  For
`r=3` this is the Ledrappier three-dot mechanism.  Exact marked circuits
therefore do not force a finite periodic factor for a chosen rank-one
subaction.

### 6.3 The global extremal row

Finite mutual-information attainment places the common posterior (4.7) on
one fixed **block** row in the replicated limit.  At finite graph stages,
two copies of that decoder are only asymptotically equal.  General
attainment places it on a countably infinite pro-row.  In neither case is
the posterior a scalar coordinate of the original `Z` process.

### 6.4 The hyperfinite cyclic relation

All marked directions are internally powers of one generator.  Internal
Euclid/Bezout or finite-field recurrence therefore produces a binomial at
each finite stage.  Its coefficients, endpoint distance, number of row
uses, and decoder complexity may all be unbounded.  Standard mixing sees a
fixed word before its time tends to infinity; it is not uniform over these
internal words.

This answers the main provenance question: exact translated circuit laws
are available only after passing to a marked/pro/hyperfinite object unless
one separately proves finite standardization.  The original off-diagonal
origin does not presently supply simultaneous finite standard circuit
axioms.

## 7. Quantitative stress tests

### 7.1 A stationary mixing noisy recurrence

Put `d=r-1`.  Let `N_n` be iid signs of mean `rho`, `0<|rho|<1`, and use
the `d`-step recurrence

```text
X_(n+d)=N_n product_(j=0)^(d-1) X_(n+j).               (7.1)
```

The uniform law on the `2^d` states is stationary.  Since both noise signs
have positive probability, the state chain is irreducible and aperiodic,
hence mixing.  Every length-`r` window has the noisy-parity law (1.8), and
the entropy rate is `h_2((1+rho)/2)>0`.

Multiplying two adjacent checks cancels their common variables:

```text
X_n X_(n+d+1)=N_n N_(n+1).                             (7.2)
```

The eliminated endpoint is not an exact two-circuit.  Its correlation is
`rho^2` and its information deficit is

```text
d(rho^2)=1-h_2((1+rho^2)/2).                           (7.3)
```

Iterating (7.2) along disjoint blocks gives endpoint correlation
`rho^(2k)` after `2k` original checks, hence

```text
d(rho^(2k)) ~ rho^(4k)/(2 ln 2).                       (7.4)
```

Soft circuit elimination attenuates rather than preserves the signal.
At `|rho|=1`, (7.2) becomes `X_(n+d+1)=X_n`, exactly the periodic branch of
Theorem 5.1.

### 7.2 MDS and one-dimensional algebraic recurrences

A uniform `[n,k]` MDS code has entropy vector

```text
H(X_S)=min(|S|,k) log q,                               (7.5)
```

so it really is the scaled uniform matroid `U_(k,n)`.  A one-dimensional
finite-field realization with a fixed recurrence is nevertheless finite
and periodic by Corollary 5.2.  As the recurrence degree or the moving
off-diagonal diameter grows, its period and its binomial multiplier can
escape every fixed standard bound.

Finite cyclic polynomial-evaluation and LFSR models make every `r-1`
selected coordinates independent while one `r`-set is an exact circuit;
the whole name uses only `O_r(log N)` entropy.  They show that many
translated circuit constraints can be globally redundant.  The systems are
finite and nonmixing, so they are finite-name and tower tests, not
counterexamples to the target.

### 7.3 Zero-entropy tower approximants

On a Rokhlin tower, a periodic or LFSR name can be imposed away from the
top and bottom with error of order

```text
tower complement + cell diameter/tower height.         (7.6)
```

Thus every fixed finite circuit calculation is compatible with arbitrarily
small tower error and sublinear name entropy.  Deriving a distant endpoint
by `C_m` translated checks enlarges the exceptional set by at most
`C_m` times (7.6).  A tower height chosen after a fixed calculation does
not give a bound uniform in a moving certificate.

This audit does not construct a bad mixing zero-entropy process.  The
periodic labels or partitions move with the approximation.  It shows only
that zero name entropy and tower compactness do not make translated
constraints nonredundant or standardize their circuit certificates.

### 7.4 Nonabelian quasigroups

One ordered equation

```text
x_1 x_2 ... x_r=g                                      (7.7)
```

over a finite group is a perfect circuit under the uniform fiber law,
whether or not the group is abelian.  More generally, a finite
nonassociative quasigroup recurrence still falls under Theorem 5.1.  What
fails is global elimination: Example 3.2 produces conjugacy-class entropy
which no Laurent character sees.  There is no legitimate passage from a
generic quasigroup circuit to an abelian character module.

## 8. Why there is no cost-free compactness step

Suppose a stage-`m` local deterministic relation fails on a set of measure
`epsilon_m`, and a proposed circuit or Laurent consequence uses `C_m`
translated copies.  The direct estimate is only

```text
error of consequence <= C_m epsilon_m.                 (8.1)
```

The same product appears when approximate decoder equalities are composed,
or when a finite cylinder approximation to the pro posterior is inserted
into a growing recurrence certificate.

Neither of the implications

```text
epsilon_m->0 and C_m<infinity for each m
    => some subsequence has C_m epsilon_m->0,           (8.2)

exact Loeb equality
    => all hyperfinitely many translates agree off one null set           (8.3)
```

is valid.  For example `epsilon_m=2^(-m)` and
`C_m=2^(2m)` defeat every subsequence.  A Loeb-null singleton in a
hyperfinite cycle has translates whose union is the entire cycle.

Laurent Noetherianity says that ideal membership has a finite certificate
for each fixed polynomial.  It gives no uniform bound as the exponents,
alphabet factor, or polynomial change.  Even the finite-field binomial in
(5.6) may have exponentially growing distance.  In the marked action,
the one-variable elimination ideal can be zero.  Compactness of entropy
vectors only gives another entropic polymatroid; it does not quantize all
increments to `0` or `L`.

The pro extremal argument has the same ledger.  If `e_M` is the posterior
error of a finite cylinder and `C_M` is the least standard circuit
presentation cost of its decoder and geometry, martingale convergence gives
only `e_M->0`.  It supplies no estimate on `e_M C_M`.

## 9. Exact surviving theorem and gap strength

For arbitrary least failed order `r>=3`, and for arbitrary signed separated
time tuples, the rigorous chain is

```text
least-order finite law
 -> one soft top-rank defect tau in (0,L]
 -> global finite near-maximizers
 -> exact common posterior on a pro row
 -> exact marked/hyperfinite translated relations only after taking a limit.
                                                                    (9.1)
```

If `tau=L`, the limiting row itself is a quasigroup/MDS circuit.  If two
such rows meet in one vertex, Lemma 3.1 identifies the additional exact
condition `I(A;B|e)=0` needed for cost-free elimination.  If a fixed circuit
with that structure descends to a standard finite subset of the original
`Z` process, Theorem 5.1 immediately gives a finite periodic factor and
contradicts nontrivial mixing.

None of the following is supplied by the present off-diagonal and global
extremal ledgers:

1. entropy saturation `tau=L` rather than a noisy value;
2. global entropy quantization or the simultaneous conditional independence
   in (3.6);
3. finite-order attainment rather than a countable pro-row;
4. realization of the common posterior as one fixed finite standard orbit
   block;
5. a bound coupling approximation error to translated elimination cost.

The statistical-circuit, split-secret, nonabelian, noisy-recurrence,
finite-field, infinite-field, marked Ledrappier, and tower examples isolate
these failures separately.  They are not asserted to be bad off-diagonal
limits of one fixed mixing transformation.  Their force is that any proof
must use a new simultaneous identity peculiar to the constant one-generator
graph origin; no entropy/submodularity equality, quasigroup cancellation,
Laurent Noetherianity, or compactness principle currently supplies it.

The missing finite-standardization/cost estimate would imply the desired
least-order conclusion once combined with Theorem 5.1.  It is therefore a
theorem-strength gap, not a routine circuit-elimination lemma.
