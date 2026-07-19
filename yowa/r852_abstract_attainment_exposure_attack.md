# R-852: abstract attainment gives a bounded common secret, not a finite graph decoder

## 0. Verdict

**ONE POSITIVE SUBCASE / EXACT ABSTRACT FIREWALL / ORIGIN GATE OPEN.**
The C4 arrow in R-850 can be sharpened, but it cannot be obtained from
conditional expectation, multiplicative-domain structure, functional
calculus, or ordinary finite-tensor approximation alone.

There is first a useful positive correction.  The equality vector produced
by R-817 is not merely an arbitrary `L2` vector.  Its approximating sequence
has one uniform `L-infinity` bound, so its weak `L2` limit `h` has the same
bound.  Conditional-expectation equality then says literally

```text
h(Y_1,...,Y_s)=f(X)                         lambda-a.s.       (0.1)
```

for one fixed bounded nonconstant source observable `f=Qh`.  Moreover every
centered bounded Borel function of `h` is again a pure-top equality vector.
In particular abstract attainment always exposes a fixed bounded
finite-valued perfect secret.

What is missing is **rolewise algebraicity**, not boundedness or abstract
determinism.  A finite-valued function on a product need not have finite
Schmidt rank.  An exact compact pairwise-independent model below has a
binary common secret

```text
H(y,z)=q(y+z),
q=+1 on [0,1/2), q=-1 on [1/2,1),                    (0.2)
```

and every centered equality vector is a multiple of `H`, while `H` has
infinite Schmidt rank.  Its iid path lift is a diagonal-invariant mixing
self-joining of one Bernoulli transformation, all three pair marginals are
product, and **every** nonconstant common equality vector still has infinite
Schmidt rank.  Thus even mixing, invariance, pairwise independence, a binary
secret and a fixed bounded equality vector do not imply C4.  This lift is
not a separated off-diagonal graph cluster (and it has positive, in the
circle version infinite, entropy), so it is an abstract firewall rather
than a counterexample to threefold or multiple mixing.

Ordinary tensor approximation does not repair the gap.  Fejer sums give
uniformly bounded finite tensors converging to (0.2) in `L2`, with equality
defect tending to zero, but their ranks tend to infinity and no one of them
is an exact decoder.  More generally, restriction to a graph carrier is
not continuous in product `L2`: for every graph and every `N` there is a
`0/1` finite tensor of product norm `N^(-1/2)` whose graph pullback is
identically one.  Consequently one may not replace product-`L2`
approximation by graph-norm approximation or diagonalize moving
approximants without a new uniform graph estimate.

There are two exact positive exposure subcases.

1. In the triple case, if the actual R-817 selected modes have Schmidt rank
   bounded by one fixed `R`, their weak limit has rank at most `R`.  A
   bounded finite-rank pure-top kernel has a Schmidt expansion with bounded
   centered factors, so it is precisely an admissible fixed algebraic
   tensor and R-823 applies.
2. If the common secret has a nontrivial finite-valued continuous decoder
   on a compact product model, its level sets are clopen and are finite
   unions of rectangles.  It is then an exact bounded algebraic tensor.
   Mere continuity of an infinite-valued decoder gives only uniform moving
   approximants and is insufficient for the finite-rank R-823/R-838 route.

Neither positive premise is supplied by the frozen compiler.  Its
finite-projective payload is finite across the two **endpoint** legs in
`R times R`, where `R=X^(r-1)`; its endpoint factors may be arbitrary
functions of all remote roles.  It therefore gives no uniform Schmidt-rank
bound across the two remote roles when `r=3`.

The residual C4 statement is consequently origin-sensitive:

### `G_graph-origin-equality-algebraic-exposure`

Use the literal cofinal scalar-power origin (and, if essential, the
zero-entropy localization) to prove that the bounded common equality algebra
contains one nonconstant rolewise finite-rank element, or prove a terminal
decoder exclusion that works directly for the bounded infinite-rank common
secret.  Abstract conditional-expectation and compact-model arguments do
not supply this.

No graph-origin counterexample, threefold-mixing theorem, or universal
multiple-mixing theorem is claimed.

---

## 1. What R-817 attainment actually exposes

Let `lambda` be a joining of a source `X` and remote product
`Y=(Y_1,...,Y_s)`, and let

```text
(Qv)(x)=E_lambda[v(Y)|X=x].                              (1.1)
```

Assume every source--proper-remote face is product, as in R-817.  Let
`M_top` denote the closed pure-top Hoeffding sector on the remote product.

### Lemma 1.1 (the R-817 weak limit remains bounded)

Suppose

```text
h_n in M_top,       ||h_n||_infinity<=C,
h_n ->h weakly in L2.                                    (1.2)
```

Then `h in M_top` and `||h||_infinity<=C`.

**Proof.**  The set

```text
B_C={v in L2: |v|<=C a.e.}                               (1.3)
```

is convex and `L2`-closed: an `L2`-convergent sequence has an almost
everywhere convergent subsequence.  A norm-closed convex set in a Hilbert
space is weakly closed.  Hence `h in B_C`.  The closed linear space
`M_top` is weakly closed as well.  QED.

This applies to both R-817 branches.  The linear modes (R-817 (3.7)) have a
uniform bound, while the quadratic top lifts have the explicit bound
`2^s C^2` in R-817 (2.12).

### Lemma 1.2 (norm equality is a literal common secret)

For every `v in L2` one has

```text
||v||_2^2-||Qv||_2^2
 =E_lambda |v(Y)-Qv(X)|^2.                              (1.4)
```

Consequently, if `||Qh||_2=||h||_2`, then with `f=Qh`,

```text
h(Y)=f(X)                         lambda-a.s.,
||f||_infinity<=||h||_infinity.                         (1.5)
```

**Proof.**  Equation (1.4) is the Pythagorean identity for conditional
expectation.  Equality makes its nonnegative right side zero.  The bound
on `f` follows either from (1.5) or from the Markov `L-infinity`
contraction.  QED.

For bounded functions define the common algebra

```text
C_lambda={v in L-infinity(Y):
           v(Y)=g(X) lambda-a.s. for some g}.             (1.6)
```

In the coupling representation this is exactly the multiplicative domain
of `Q`: pointwise Kadison equality is the conditional variance

```text
Gamma_Q(v)(x)=E[|v(Y)-Qv(x)|^2|X=x].                     (1.7)
```

Thus multiplicative-domain closure does give all bounded Borel functional
calculus of `h`; it does not give a tensor-rank statement.

### Lemma 1.3 (functional calculus preserves the full top)

Let `Phi` be bounded Borel.  Put

```text
w=Phi(h)-E Phi(h).                                       (1.8)
```

Then `w in M_top`, `w(Y)=Phi(f(X))-E Phi(f)`, and `Q` is isometric on `w`.

**Proof.**  Equality is immediate from (1.5).  For every proper remote
coalition `Y_I`, the face hypothesis makes `X` independent of `Y_I`.
Therefore

```text
E[Phi(h(Y))|Y_I]
 =E[Phi(f(X))|Y_I]=E Phi(f),                              (1.9)
```

which is exactly the vanishing of every proper Hoeffding projection of
`w`.  QED.

If `h` is nonconstant, a threshold of either its real or imaginary part
gives a Borel set of probability strictly between zero and one.  Lemma 1.3
therefore produces a nonzero centered binary equality vector.  This is the
maximal automatic gain from truncation and functional calculus: binary does
not mean finite Schmidt rank.

---

## 2. When finite rank would be enough

For this section specialize to two remote roles.  Identify
`L2(Y) tensor_2 L2(Z)` with Hilbert--Schmidt kernels/operators.

### Lemma 2.1 (bounded finite rank is bounded algebraic rank)

Let `v in L-infinity(Y times Z)` have finite Schmidt rank `R`.  Then it has
an expansion

```text
v(y,z)=sum_(r=1)^R sigma_r conjugate(phi_r(y)) psi_r(z),  (2.1)
```

in which every `phi_r` and `psi_r` is bounded.  If `v` is pure top, all
these factors can be chosen centered.

**Proof.**  Let `A_v` be the Hilbert--Schmidt operator with kernel `v`.
For `u in L2(Z)`,

```text
|(A_vu)(y)|<=||v(y,.)||_2||u||_2
             <=||v||_infinity||u||_2.                    (2.2)
```

Hence every nonzero left singular vector
`phi_r=sigma_r^(-1)A_v psi_r` is bounded.  Applying the same argument to
`A_v^*` bounds the right singular vectors.  Pure-top centering says that
the constant vector lies in the kernels of both `A_v` and `A_v^*`; the
nonzero singular spaces are therefore centered.  QED.

Thus a bounded finite-rank equality vector has exactly the admissible form
required by R-823.  Expanding its squared decoder error is a fixed finite
tensor test, so graph-cluster convergence gives the literal strong decoder.

### Lemma 2.2 (a uniform Schmidt-rank cap survives weak attainment)

If `v_n ->v` weakly in the Hilbert tensor product and

```text
Schmidt-rank(v_n)<=R                                    (2.3)
```

for one fixed `R`, then `Schmidt-rank(v)<=R`.

**Proof.**  Every `(R+1) times (R+1)` minor formed from fixed domain and
range vectors vanishes for `v_n`.  Weak Hilbert--Schmidt convergence passes
each matrix entry, hence each such finite determinant, to the limit.  If
`v` had rank at least `R+1`, suitable domain vectors and dual range vectors
would give a nonzero minor.  QED.

Combining Lemmas 1.1, 1.2, 2.1 and 2.2 proves the following exact C4
subcase:

```text
R-817 marked attainment
+ one uniform Schmidt-rank bound on the selected top modes
 -> one fixed bounded admissible finite tensor
 -> the R-823/R-838 attained branch.                       (2.4)
```

The rank bound must apply to the actual selected linear modes or quadratic
top lifts.  It is not enough that each mode separately has some finite rank
depending on depth.

The endpoint-projective hypothesis in R-788/R-826 does not prove (2.3).
There

```text
xi=sum_l F_l tensor G_l in L-infinity(R) tensor_alg L-infinity(R),
R=X times X                                              (2.5)
```

for the triple case.  The two tensor legs in (2.5) are the two Cantor
**endpoints**.  Each `F_l` and `G_l` is allowed to be an arbitrary bounded
function of both remote roles.  Restriction to an endpoint and the
pure-top projection can consequently have unbounded or infinite Schmidt
rank across those roles.

---

## 3. A compact binary firewall

Let `Torus=R/Z` with Haar measure `m`, let `eps` be a fair sign, and put

```text
Omega=Torus times {+1,-1},       mu=m times law(eps).      (3.1)
```

Define the balanced half-circle sign

```text
q(t)=+1, 0<=t<1/2;
q(t)=-1, 1/2<=t<1.                                    (3.2)
```

Take independent Haar variables `A,B,R` and independent fair signs
`E,D`.  Set

```text
Y=(A,E),       Z=(B,D),
S=q(A+B mod 1),
X=(R,S).                                                (3.3)
```

All three variables have law `mu`.

### Proposition 3.1 (pairwise product and exact binary equality)

Every pair among `X,Y,Z` is independent.  With

```text
H(Y,Z)=q(A+B),       f(X)=S,                              (3.4)
```

one has `H(Y,Z)=f(X)` surely, `E H=0`,

```text
E[H|Y]=E[H|Z]=0,       ||QH||_2=||H||_2=1.              (3.5)
```

**Proof.**  For each fixed `a`, `a+B` is Haar and the two half circles
have equal measure.  Hence `S` is a fresh fair sign conditional on `Y`;
the same holds conditional on `Z`.  The variable `R` is independent of
everything else.  This proves the pair products and (3.5).  QED.

### Proposition 3.2 (the centered equality space is one-dimensional and
infinite rank)

If

```text
F(X)=G(Y,Z)                         lambda-a.s.,           (3.6)
```

then both sides are a function of `S`.  Hence the centered equality space
is `C H`.  The kernel `H` has infinite Schmidt rank.

**Proof.**  Conditional on `S`, the fresh Haar variable `R` is independent
of the remote pair.  In (3.6) two conditionally independent random
variables are equal.  Their conditional variances must both vanish, so
both are functions of `S`.  Since `S` is binary, the centered space is
`C H`.

For the rank assertion, the Fourier coefficients of (3.2) obey

```text
hat q(0)=0,
hat q(n)=0 for nonzero even n,
hat q(n)!=0 for every odd n.                             (3.7)
```

The kernel expansion

```text
q(a+b)=sum_n hat q(n) exp(2 pi i n a)exp(2 pi i n b)     (3.8)
```

therefore has infinitely many nonzero diagonal singular modes.  The unused
sign coordinates only tensor (3.8) with constants and do not change its
rank.  QED.

This already refutes the abstract implication

```text
pairwise independence + bounded binary equality
 -> nonzero finite-rank equality.                         (3.9)
```

It also shows why finite-dimensionality of the equality **space** is not
enough: here its centered dimension is one, but its sole generator has
infinite Schmidt rank.

### Proposition 3.3 (invariant mixing self-joining with no finite-rank
common observable)

Take iid copies of (3.3) at every `t in Z`, and let the diagonal shift act
on the three path coordinates.  Then:

1. every marginal is the same Bernoulli shift on `Omega^Z`;
2. every pair of complete paths is independent;
3. the threefold joining is diagonal invariant and mixing;
4. its common source/remote `L2` space is `L2(S_t:t in Z)`;
5. every nonconstant member of that common space has infinite Schmidt rank
   as a kernel of the two remote paths.

**Proof.**  The first three claims follow site by site.  The same
conditional-independence argument as in Proposition 3.2, now conditional
on the whole sign path `S`, proves claim 4.

For claim 5, expand a nonconstant `F(S)` in the Walsh basis

```text
F(S)=sum_(A finite subset Z) c_A product_(t in A)S_t.     (3.10)
```

Some `c_A` with nonempty `A` is nonzero.  For finitely supported integer
vectors `alpha`, put

```text
e_alpha(a)=exp(2 pi i sum_t alpha_t a_t).                 (3.11)
```

After substituting `S_t=q(a_t+b_t)`, the coefficient of
`e_alpha(a)e_alpha(b)` is

```text
c_A product_(t in A)hat q(alpha_t)                        (3.12)
```

whenever `supp(alpha)=A` and every `alpha_t` is odd.  It is nonzero for
infinitely many `alpha`, obtained by varying any one odd coordinate.  No
other Walsh support contributes to these Fourier positions.  Thus the
kernel operator has infinitely many nonzero entries in distinct diagonal
domain/range modes and has infinite rank.  QED.

The joining in Proposition 3.3 is nonproduct because of the deterministic
relation at every site.  It is not an off-diagonal graph cluster of its
Bernoulli marginal: for cylinder tests, three pairwise-separated scalar
shifts eventually use disjoint iid coordinate windows and factor exactly;
density gives mixing of all orders.  This is the precise missing provenance
in the firewall.

### 3.4 A finite-entropy discrete variant

The firewall does not rely on nonatomic one-site entropy.  Let
`p_n=2^(-n)`, `n>=1`, and let one role alphabet be

```text
Omega_d=N times {+1,-1},       law(n,sigma)=p_n/2.        (3.13)
```

For independent `Y=(N,A)`, `Z=(M,B)`, put

```text
kappa(n,m)=+1 if n=m, and -1 otherwise,
S=A B kappa(N,M),
X=(R,S),       R independent with law p.                  (3.14)
```

The fresh sign `B` (respectively `A`) makes `S` fair conditional on `Y`
(respectively `Z`), so all pairs are product.  The sections
`m |-> kappa(n,m)` are linearly independent: for a finite relation, testing
outside its support first makes the sum of coefficients zero, and testing
inside then makes each coefficient zero.  Hence the binary equality kernel
has infinite rank.  Its iid path lift is an invariant mixing self-joining
of a Bernoulli shift with entropy

```text
H(p)+1=sum_(n>=1)n 2^(-n)+1=3 bits.                       (3.15)
```

The one-site kernel has zero row and column means because of the signs.
The Walsh support decomposition of path `L2` places distinct finite time
sets in orthogonal input/output Hoeffding blocks.  Compressing a purported
finite-rank common kernel to any nonzero Walsh block gives a tensor power
of the infinite-rank one-site kernel, a contradiction.  Thus claim 5 of
Proposition 3.3 also holds in this finite-entropy version.

Neither stationary firewall has zero entropy.  They prove that the desired
exposure is not a theorem of Markovness, invariance, mixing, pairwise
independence or the multiplicative domain.  They do not decide whether
zero entropy plus literal scalar-power graph origin forces exposure.

---

## 4. Why truncation and finite tensors still move

### 4.1 Uniformly bounded finite tensors converge, but none is exact

Let `F_N` be the Fejer kernel on the circle and put

```text
q_N=q*F_N,
H_N(a,b)=q_N(a+b).                                      (4.1)
```

Then

```text
||H_N||_infinity<=1,
H_N is a bounded finite top tensor,
||H_N-H||_2->0.                                         (4.2)
```

Because `H` lies in the equality space and
`D=(I-Q^*Q)^(1/2)` is a contraction,

```text
||D H_N||_2<=||H_N-H||_2->0.                            (4.3)
```

Thus the firewall contains the strongest soft approximation one could ask
for: uniformly bounded finite-rank approximate equality modes converging
strongly to a fixed bounded binary equality.  Nevertheless every `H_N`
has only finitely many Fourier modes while `H` has all odd modes.  No fixed
`H_N` has zero defect, and the ranks must tend to infinity by Lemma 2.2.

Conditional expectations onto finite product partitions, Mazur convex
combinations and spectral cutoffs give the same type of moving family.  The
orthogonal projection onto the equality space need not preserve finite
rank: in Proposition 3.2 it sends any test with a nonzero `H` coefficient
to a multiple of the infinite-rank kernel `H`.

### 4.2 Product `L2` does not control a singular graph

Let `(X,mu)` be atomless, let `T` be invertible, fix integers `a,b`, and put
`d=b-a`.  Choose a measurable partition

```text
X=P_1 disjoint_union ... disjoint_union P_N,
mu(P_i)=1/N.                                            (4.4)
```

Define the bounded algebraic tensor

```text
w_(N,d)(y,z)=sum_(i=1)^N 1_(P_i)(y)1_(T^d P_i)(z).       (4.5)
```

The rectangles are disjoint and therefore

```text
||w_(N,d)||_(L2(mu^2))^2=1/N.                           (4.6)
```

On the graph carrier `y=T^a x`, `z=T^b x=T^d y`, exactly one summand in
(4.5) equals one.  Hence

```text
w_(N,d)(T^a x,T^b x)=1 a.e.,
||w_(N,d) o (T^a,T^b)||_2=1.                            (4.7)
```

So graph restriction is discontinuous from product `L2` even on the
unit ball of bounded algebraic tensors.  An arbitrary product-`L2`
equivalence class is worse: it can be changed freely on the product-null
graph without changing its class, while its graph pullback changes on a
set of full graph measure.

For a sequence of finite approximants `v_m->h`, cluster convergence can be
used legally only after `m` is fixed.  It gives a limiting decoder error of
order `||v_m-h||`, not an error tending to zero with the graph-row index for
one fixed `v_m`.  Choosing `m=m(j)` reintroduces a moving test; neither weak
joining convergence nor twofold mixing is uniform on that family.  The
same-origin comparison in R-823 then also compares different tensors and
loses its fixed integrand.

### 4.3 What compact models do and do not add

If `h` has a continuous representative on a compact product and the source
observable is represented continuously, weak convergence of graph measures
does give a literal fixed decoder for `h`.  Stone--Weierstrass also gives
uniform finite-tensor approximants.  Neither statement makes an
infinite-valued `h` a finite tensor, so the finite Schmidt cycle of
R-838 still does not follow.

There is one exact topological subcase.  If a nonconstant common decoder

```text
D:Y times Z ->F                                           (4.8)
```

is continuous and `F` is finite discrete, every level set is clopen.  A
clopen subset of a compact product is compact and is covered by finitely
many open rectangles contained in it.  The finite Boolean algebra generated
by those rectangles expresses its indicator as a finite sum of rectangle
indicators.  Thus `D` is a bounded algebraic tensor.  Pairwise privacy
centers its factors via the Hoeffding projection, and C4 closes.

A general measurable common factor need not admit such a product-continuous
finite quotient.  Proposition 3.2 is binary already, so functional
quantization cannot manufacture one.

---

## 5. Exact C4 status

The audited implication table is now:

```text
R-817 marked saturation
 -> fixed nonzero pure-top equality h                         PROVED
 -> h is bounded with the inherited uniform cap               PROVED
 -> h(Y)=f(X), and bounded functional calculus gives
    a fixed binary pure-top perfect secret                     PROVED

bounded binary perfect secret
 -> finite-dimensional equality space                         POSSIBLE
 -> nonzero finite Schmidt-rank equality                       FALSE abstractly

uniform rolewise Schmidt-rank cap on the selected R-817 modes
 -> fixed bounded admissible finite tensor                     PROVED

continuous finite-valued decoder on a compact product model
 -> fixed bounded admissible finite tensor                     PROVED

finite endpoint-projective R-788 payload
 -> uniform rolewise Schmidt-rank cap                          NOT PROVED

product-L2 finite-tensor approximation
 -> graph-norm approximation                                  FALSE

compact model + continuous infinite-valued decoder
 -> fixed finite-rank decoder                  NOT IMPLIED BY APPROXIMATION

zero entropy + one cofinal separated scalar-power graph origin
+ bounded pure-top equality
 -> algebraic exposure or direct infinite-rank exclusion       OPEN.
```

Accordingly C4 should no longer be described as a boundedness or abstract
determinism gap.  It is the exact passage from a bounded joint common factor
to a rolewise algebraic observable that remains meaningful on the singular
one-generator graph carriers.  The compact and invariant firewalls show
that any proof must use structure absent from an arbitrary pairwise-
independent joining; the natural remaining candidates are literal graph
origin, zero entropy, or a new decoder argument that does not require finite
rank.

## Frozen inputs

```text
graph_origin_norm_attainment_audited_r817.sha256
attained_graph_decoder_reroot_audited_r823.sha256
theorem_wide_dependency_audit_r850.sha256
```
