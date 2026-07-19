# R-905: noisy de la Rue rigidity fails without scalar off-diagonal chronology

## 0. Verdict

**THE EXACT LOGICAL EDGE OF DE LA RUE THEOREM 3.5 IS IDENTIFIED / A
NONZERO STRICT TOP CORRELATION DOES NOT ROBUSTIFY ITS UNIFORM-SUPPORT OR
EXTENSION-COUNT ARGUMENT / SHARED-ROOT REPLICAS AMPLIFY ONLY THROUGH A
NONSEPARABLE GROWING-RANK READER / AN APERIODIC FINITE-ALPHABET STATIONARY
ZERO-ENTROPY FIREWALL WITH NO NONTRIVIAL PERIODIC FACTOR IS CONSTRUCTED /
THE FIREWALL IS NOT MIXING AND NOT A SAME-ONE-`T` OFF-DIAGONAL CLUSTER /
R-904 FIXED-PALETTE UNIFORM MOVING COMPLEXITY INCORPORATED / ONLY THE
SCALAR BLOCK-INFORMATION OR CONDITIONAL-INNOVATION RELEASE REMAINS OPEN.**

For `s=2`, a failure of triple mixing supplies a pairwise-independent
threefold self-joining `lambda` of one finite-alphabet process.  In the
strict packet branch there are fixed centered bounded readers `g,h` on the
second and third coordinates for which

```text
v(y,z)=g(y)h(z),               K v=E_lambda[v(Y,Z)|X],
0<theta=||Kv||_2^2/||v||_2^2<1.                         (0.1)
```

The hope tested here was that de la Rue's exact one-dimensional `3-dot`
argument might survive quantitatively: block the readers, make conditional
replicas, decode with small error, and recover either a periodic factor or
positive entropy.

It does not survive from pairwise-independent joining data.  There are
three exact obstructions.

1. For an arbitrary full-support finite law `pi`, the top perturbation

   ```text
   lambda_e(x,y,z)=pi(x)pi(y)pi(z)
                    [1+e a(x)b(y)c(z)]                  (0.2)
   ```

   has all three pair marginals equal to `pi tensor pi`, has a nonzero
   strict top correlation, and leaves `pi` completely arbitrary.  Thus the
   uniform-support lemma at the heart of de la Rue's proof has no noisy
   analogue based on one nonzero correlation.

2. In the exact shared-root parity channel, every separable superrole
   reader, normalized in the two separate fair role marginals, obeys

   ```text
   |E[A f(Y_1,...,Y_m)g(Z_1,...,Z_m)]|<=rho<1           (0.3)
   ```

   for every finite `m`.  This is an injective/pure correlation norm, not
   an `L2` norm assertion for the nonproduct joint multirow remote law.  A
   dictatorship attains `rho`; replication does not improve this pure
   coefficient.  The replica average does approach response ratio one,
   but it is the nonseparable rank-`m` sum

   ```text
   m^(-1) sum_l Y_l Z_l.                                (0.4)
   ```

   Grouping replicas also destroys independence of the two remote
   superroles.  Hence neither a pure-reader extraction nor the hypotheses
   of the exact PIJ theorem are preserved by amplification.

3. There is a globally consistent finite-alphabet stationary firewall.
   Code an irrational circle rotation by a binary Sturmian generator.  If
   `U,V` are independent Haar points and

   ```text
   W=2V-U mod 1,                                        (0.5)
   ```

   the three coded rotation processes have the same law and are pairwise
   independent.  Mix this joining with the independent product with weight
   `0<beta<1`.  Fixed finite-cylinder approximations to the characters
   `chi_(-1)(U),chi_2(V),chi_1(W)` give exactly a strict response

   ```text
   0<theta<=beta^2<1.                                   (0.6)
   ```

   The marginal process is ergodic, aperiodic, finite-alphabet and zero
   entropy, and it has no nontrivial periodic factor.  The product component
   even gives a uniform full-support floor on every finite block triple.

The last model disproves every proposed conclusion from **stationarity,
zero entropy, pairwise-independent self-joining, and a strict finite-cylinder
top correlation alone**.  It is deliberately not mixing: irrational
rotation has nontrivial eigenfunctions.  It is also not asserted to be an
off-diagonal graph-cluster limit of powers of one mixing transformation.
Its marginal is ergodic, but the displayed joining is not; the assertion
about absence of periodic factors concerns the marginal process.
Producing a mixing zero-entropy version from arbitrary joining data would
enter the recognized open PID frontier, so no such model is claimed.

Consequently, the only possible positive theorem must use the missing
input literally: the one-dimensional chronology of a fully separated
off-diagonal cluster of powers of one common mixing zero-entropy `T`.
Neither blocking, ordinary Fano/list decoding, support weights, the
relative-iid compiler, nor a local robust extension count extracts that
input.  R-904 does make one genuine advance inside this scalar route: it
legally fixes a finite Schur palette and proves uniform `o(N)` complexity
for every moving below-gap triple.  What it does not prove is linear block
mutual information, or the stronger positive-density conditional-innovation
condition, needed to contradict that upper bound.  No triple-mixing or
universal multiple-mixing theorem is proved.

---

## 1. What de la Rue Theorem 3.5 actually uses

The primary source is Thierry de la Rue,
[*2-fold and 3-fold mixing: why 3-dot-type counterexamples are impossible
in one dimension*](https://arxiv.org/abs/math/0603154), Theorem 3.5.
Let `X,Y,Z` be three copies of the same finite-alphabet stationary process,
pairwise independent under a self-joining, and assume the exact pointwise
law

```text
Z_i=F(X_i,Y_i)                         for every i.       (1.1)
```

Then the process is periodic or has entropy at least `log 2`.
Janvresse--de la Rue later extended the finite-width PIJ conclusion to a
continuous, equivalently fixed-window, decoder; that is a separate stronger
input and gives positive entropy in the aperiodic case.

Here is the exact mechanism of the 2006 proof.  For every block length `N`,
put

```text
pi_N=Law(X_[0,N)),             L_N=supp(pi_N),
p_N=|L_N|.                                             (1.2)
```

The coordinatewise map (1.1) induces a deterministic block map

```text
Z_[0,N)=F_N(X_[0,N),Y_[0,N)).                          (1.3)
```

The three block variables still share `pi_N` and are pairwise independent.
De la Rue's finite lemma says that `pi_N` is uniform on `L_N`.  Its proof
uses exactness twice.

* For each fixed `y`, the map `x ->F_N(x,y)` transports `pi_N` to itself.
  Exact determinism and equality of the input/output support sizes make it
  a permutation of `L_N` preserving all atom weights.
* Independence of `X` and `Z` says every pair `(x,z)` of positive atoms
  occurs.  Since `z=F_N(x,Y)` exactly, some `y` connects every `x` to every
  `z`.  Weight preservation along these exact edges forces all atoms of
  `pi_N` to have one common weight `1/p_N`.

Uniformity turns support combinatorics into probability identities.  Every
length-`N` word has the same number

```text
a_N=p_(N+1)/p_N                                       (1.4)
```

of right extensions.  In particular `a_N` is an integer.  Stationarity
makes `(a_N)` nonincreasing: every extension of a word is also an extension
of its length-`N` suffix.  Thus either `a_N=1` eventually, giving a periodic
process, or `a_N>=2` for every `N`, giving entropy at least `log 2`.

Every rigid step is an equality statement:

```text
deterministic conditional law
 -> exact support map
 -> exact weight-preserving permutation
 -> exact connectivity of every positive atom pair
 -> uniform block law
 -> common integer extension count.                    (1.5)
```

A nonzero covariance, small Bayes error, or high response norm supplies
none of these equalities.

---

## 2. A sharp one-block firewall to robust uniformity

Let `E` be any finite set, let `pi` be any full-support probability on
`E`, and choose nonzero bounded real functions `a,b,c` with

```text
int a dpi=int b dpi=int c dpi=0.                        (2.1)
```

For a nonzero `e` satisfying

```text
|e| ||a||_infinity ||b||_infinity ||c||_infinity<1,     (2.2)
```

define (0.2).  It is a positive full-support probability law.  Summing out
any one coordinate kills the perturbation, so

```text
lambda_e^(X,Y)=lambda_e^(X,Z)=lambda_e^(Y,Z)=pi^2.      (2.3)
```

Nevertheless

```text
E_lambda_e[a(X)b(Y)c(Z)]
 =e ||a||_2^2 ||b||_2^2 ||c||_2^2 !=0.                 (2.4)
```

The associated channel already has the strict geometry.  For
`v(x,y)=a(x)b(y)`,

```text
E[v(X,Y)|Z=z]=e ||a||_2^2||b||_2^2 c(z),               (2.5)
```

and, after normalizing `v`, its squared response ratio is

```text
theta=e^2 ||a||_2^2||b||_2^2||c||_2^2 in (0,1).        (2.6)
```

The strict upper bound follows from (2.2).  But `pi` was arbitrary: its
atoms may differ by any prescribed ratios.  Thus even positivity, common
law, exact pairwise independence, full support, and a strict top response
do not imply approximate uniformity of the marginal law.

This construction is a one-block implication firewall.  Applying it
independently to unrelated `pi_N` does not provide a projectively consistent
stationary process, and no such claim is made.  Section 5 supplies the
globally stationary firewall.

### Why average decoder error cannot repair the finite lemma

Suppose `D(X,Y)` predicts `Z` with total error `epsilon`.  The exact proof
needs a good edge for every positive atom pair `(x,z)`, whose product mass is
`pi(x)pi(z)`.  A total error estimate says nothing about pairs with

```text
pi(x)pi(z)<=epsilon.                                    (2.7)
```

For long zero-entropy blocks the minimum positive atom mass can decrease
arbitrarily faster than any rate available from a fixed decoder.  Even an
error chosen after the block length only gives a moving decoder and a
moving role catalogue.  It does not make the conditional law a point mass,
turn its sections into permutations, or make the extension number common
to all words.

An atomwise theorem strong enough to revive (1.5) would have to control the
decoder error relative to **every** positive block atom and remain coherent
under restriction from length `N+1` to `N`.  Neither Fano's average error,
strict Gram geometry, nor ordinary mixing gives this.

---

## 3. Exact shared-root parity: pure superreaders do not amplify

Let `A` be a fair sign.  Conditional on `A=a`, take `m` independent rows
`(Y_l,Z_l)` with

```text
P(Y_l=y,Z_l=z|A=a)=1/4(1+rho a y z),
0<rho<1.                                                (3.1)
```

For one row, `(A,Y_l,Z_l)` is pairwise independent and

```text
E[Y_lZ_l|A]=rho A.                                      (3.2)
```

This is the exact binary strict channel used as the full-support model in
R-900/R-902.

For `S subset [m]`, write `y_S=product_(l in S)y_l` and expand arbitrary
real readers in the Walsh bases of the two role bundles:

```text
f(y)=sum_S fhat(S)y_S,
g(z)=sum_S ghat(S)z_S.                                  (3.3)
```

Conditional row independence gives

```text
E[A y_S z_T]=0                         if S!=T,
E[A y_S z_S]=rho^|S|                  if |S| is odd,
E[A y_S z_S]=0                        if |S| is even.    (3.4)
```

Therefore

```text
E[A f(Y^m)g(Z^m)]
 =sum_(|S| odd) rho^|S| fhat(S)ghat(S).                 (3.5)
```

Parseval and Cauchy--Schwarz now give the sharp bound

```text
|E[A f(Y^m)g(Z^m)]|
 <=rho ||f||_2||g||_2.                                  (3.6)
```

The bound is independent of `m`, and `f(y)=y_l`, `g(z)=z_l` attains it.
Thus conditional replication does not improve the root correlation of a
single separable superrole reader.

The norms in (3.6) are the two **separate** fair-role `L2` norms appearing
in the Walsh expansions.  The joint law of `(Y^m,Z^m)` is not product, as
the next subsection shows.  Therefore (3.6) is an injective/pure-tensor
coefficient bound; it does not silently license a Haar product carrier or
identify the actual `L2` norm of `f(Y^m)g(Z^m)` under the multirow law.

By contrast, the nonseparable diagonal sum

```text
M_m=m^(-1)sum_(l=1)^m Y_lZ_l                            (3.7)
```

satisfies

```text
E[M_m|A]=rho A,
||M_m||_2^2=rho^2+(1-rho^2)/m,
||M_m-rho A||_2^2=(1-rho^2)/m.                          (3.8)
```

Its normalized response ratio tends to one.  Regrouped across the two
roles, however, (3.7) has exact matrix/Schmidt rank `m`.  Formula (3.6)
and (3.8) cleanly separate the two facts:

```text
finite shared-root evidence amplifies;                         YES
one rank-one pure superreader amplifies;                         NO
growing diagonal rank amplifies;                               YES. (3.9)
```

This pure-reader conclusion has deliberately narrow scope.  De la Rue's
deterministic map may be an arbitrary nonlinear function of both input
blocks, not a separable product.  Formula (3.6) blocks the proposed
finite-pure graph extraction, not every possible noisy PIJ argument.

### 3.1 Grouping replicas loses pairwise independence

The root remains independent of each separate bundle `Y^m` and `Z^m`.
But for distinct rows `i!=j`,

```text
E[(Y_iY_j)(Z_iZ_j)]
 =E[(Y_iZ_i)(Y_jZ_j)]=rho^2,                            (3.10)
```

whereas both factors `Y_iY_j` and `Z_iZ_j` have mean zero.  Hence `Y^m`
and `Z^m` are not independent as soon as `m>=2`.

The same obstruction is intrinsic to any strict relative-iid packet
compiler.  If `v_l=g(Y_l)h(Z_l)` has nonzero root response `eta`, then

```text
E[conj(v_i)v_j]=||eta||_2^2>0.                           (3.11)
```

If the two role bundles were independent, their proper-role iid laws and
the centering of `g,h` would instead make (3.11) zero.  The dependence that
allows common-root denoising is exactly the dependence that removes the
pairwise-independent superrole hypothesis.

### 3.2 Finite full support prevents exact decoding

Put `H_l=Y_lZ_l`.  Given either root sign, every pattern `h in {+-1}^m`
has positive likelihood

```text
P(H^m=h|A=a)=product_l (1+rho a h_l)/2>0.               (3.12)
```

Thus no finite number of replicas determines `A`.  Majority error tends
to zero exponentially but is positive for every finite `m`.  This is the
finite-versus-infinite common-support boundary audited in R-900/R-902; a
small-error decoder is not an exact PIJ decoder.

---

## 4. Blocking, Fano, and list decoding stop at zero rate

### 4.1 Blocking does not turn correlation into a map

A fixed finite-cylinder reader can be made a time-zero reader by passing to
a fixed block presentation of the process.  Pairwise independence survives
this recoding.  What does not appear is the missing statement

```text
third block = one deterministic function of the other two blocks.       (4.1)
```

A scalar covariance says only that one conditional kernel is not constant.
The full-support laws (0.2), (3.1), and Section 5 make every finite
conditional law genuinely noisy.

### 4.2 One-site information need not tensorize in ordinary time

For one fixed pairwise-independent joining, a nonzero finite-reader top
correlation gives positive one-site mutual information between one
coordinate and the pair of the other coordinates.  But if the marginal
process has zero entropy, then for every fixed finite block presentation

```text
I(X_[0,N);(Y,Z)_[0,N))<=H(X_[0,N))=o(N).                (4.2)
```

Thus the information rate is zero.  Positive one-site dependence can be
repeated with almost complete temporal redundancy.

R-904 removes the old moving-partition complexity nuisance for the active
strict `s=2` packet route.  At the channel-exposure stage, before selecting
the scalar tail, it legally chooses fixed finite-valued centered readers
`phi,psi`.  With

```text
xi_j=(U^(a_j)phi)(U^(b_j)psi)/d,
X_i=xi_i,                 Y_(j,k)=xi_k-theta xi_j,       (4.2a)
```

all `X_i` and `Y_(j,k)` lie in two fixed finite palettes.  Their strict
Schur covariance gives one triple-independent one-site bound

```text
I(X_i;Y_(j,k))>=gamma>0                                 (4.2b)
```

for all late triples.  If `P=sigma(phi) join sigma(psi)`, every length-`N`
joint output name reads only six translated `P`-interval names, whence

```text
H((X_i,Y_(j,k))_[0,N))
 <=6H(P_[0,N))=o(N)                                    (4.2c)
```

uniformly even when the triple moves with `N` and its six physical centers
remain below-gap.  Therefore the uniform-complexity half of the moving
R-879 gate is now proved for `s=2`.  The sole missing implication is from
the uniform one-site lower bound (4.2b), together with literal fixed-reader
scalar chronology, to linear block mutual information or positive-density
conditional innovation.  Ordinary information inequalities do not make
that implication.

### 4.3 Fano hardening gives a zero-rate secret, not entropy

R-879 proves that relative-iid row averaging can make

```text
H(C_[0,N)|all m_N packet rows)=o(H(C_[0,N))),           (4.3)
```

where `H(C_[0,N))=o(N)` and `m_N` grows.  It also gives privacy only against
the lower-order fixed coalitions licensed by twofold mixing.  The complete
growing coalition is not protected.

A list decoder changes only the final Fano term.  It neither restores
pairwise independence of the two superrole bundles nor makes the finite
posterior support a singleton.  Replica index is not ordinary `T`-time;
turning iid replica labels into a time shift creates positive relative
entropy rather than a zero-entropy proof on the original system.

The R-904 six-interval estimate concerns one Schur triple.  It does not
uniformly bound the hard decoder with a growing number `m_N` of replica
rows: the elementary fixed-palette bound there is
`2m_N H(P_[0,N))`, which need not be `o(N)` or `o(H(C_[0,N)))`.  Thus the
R-879 growing-coalition/Fano fork remains exactly as stated.

---

## 5. A globally stationary zero-entropy strict firewall

The local law (0.2) already kills a blockwise uniformity inference.  The
following construction additionally supplies projective consistency,
stationarity, a finite alphabet, aperiodicity, and absence of periodic
factors.

### 5.1 The circle joining

Let `R_alpha x=x+alpha` on the circle `T=R/Z`, where `alpha` is irrational,
and let `m` be Haar measure.  Take `U,V` independently Haar and define

```text
W=2V-U mod 1.                                           (5.1)
```

Call the law of `(U,V,W)` `lambda_G`.  It is a threefold self-joining of
the rotation:

```text
2(V+alpha)-(U+alpha)=W+alpha.                           (5.2)
```

It is pairwise independent.  The pair `(U,V)` is product by construction;
for fixed `u`, the map `v ->2v-u` pushes Haar to Haar, and for fixed `v`,
the map `u ->2v-u` does the same.  Hence `(U,W)` and `(V,W)` are also
Haar product.

Fix `0<beta<1` and set

```text
lambda_beta=(1-beta)m^3+beta lambda_G.                  (5.3)
```

This remains a stationary pairwise-independent self-joining.

### 5.2 Binary finite-alphabet coding

Use the standard two-set Sturmian generating partition of `R_alpha`, for
example the partition with one atom `[1-alpha,1)` after choosing
`alpha in (0,1)`.  Its two-sided symbolic coding is one-to-one modulo the
orbits of the endpoints and gives a binary stationary process `xi`
measure-theoretically isomorphic to the irrational rotation.

Consequently `xi` is

```text
finite-alphabet, ergodic, aperiodic, and h(xi)=0.        (5.4)
```

It has no nontrivial periodic factor.  A factor which is a cycle of order
`q>1` would supply a nonconstant eigenfunction with a `q`-th root of unity
as eigenvalue.  The eigenvalues of the irrational rotation are

```text
{exp(2 pi i k alpha): k in Z},                          (5.5)
```

and irrationality leaves no root of unity except one.

Push (5.3) through the same symbolic coding in all three coordinates.  The
result is therefore a pairwise-independent stationary self-joining of
three copies of this one finite-alphabet zero-entropy process.

The marginal rotation process is ergodic.  The joining `lambda_G` is not:
for example `V-U` is invariant under the diagonal rotation.  The convex
mixture `lambda_beta` is also nonergodic.  No ergodicity of the joining is
needed for the firewall, and no such property is claimed.

### 5.3 A fixed strict finite-cylinder response

Write `chi_k(t)=exp(2 pi i k t)`.  On `lambda_G`,

```text
chi_(-1)(U) chi_2(V)=chi_1(W).                          (5.6)
```

Let `A_N` be the finite sigma-field generated by the symbolic coordinates
from `-N` through `N`, and let

```text
g_N=E[chi_(-1)|A_N],
h_N=E[chi_2|A_N],
r_N=E[chi_1|A_N].                                       (5.7)
```

These are centered bounded finite-cylinder readers.  Since the coding is
generating, they converge in `L2(m)` to their respective characters.
Pairwise independence lets one telescope the triple product using `L2`
bounds, so

```text
E_lambda_beta[conj(r_N(W))g_N(U)h_N(V)] ->beta.         (5.8)
```

Choose one finite `N` for which (5.8) is nonzero and put
`v_N=g_N tensor h_N`.  The remote marginal is `m^2`, so `v_N` is centered
and

```text
||v_N||_2=||g_N||_2||h_N||_2>0.                         (5.9)
```

Let `K_beta v=E_lambda_beta[v(U,V)|W]`.  The product component in (5.3)
and the centering in (5.9) give the exact operator identity

```text
K_beta v_N=beta K_G v_N.                               (5.10)
```

Conditional expectation is a contraction, hence

```text
||K_beta v_N||_2<=beta||v_N||_2.                        (5.11)
```

Equation (5.8) makes the left side nonzero.  After normalizing `v_N`,

```text
0<theta_N=||K_beta v_N||_2^2/||v_N||_2^2
             <=beta^2<1.                               (5.12)
```

This is exactly a fixed bounded simple root witness against a fixed pure
product of two bounded simple remote readers in the strict branch.
Taking real and imaginary parts in (5.8) supplies real centered
finite-cylinder readers if real syntax is required.

The mixture is genuinely noisy even before symbolic coding.  Given the
complete values `(U=u,V=v)`, its conditional root law is

```text
Law(W|U=u,V=v)=(1-beta)m+beta delta_(2v-u).              (5.12a)
```

It therefore has no deterministic decoder even from both complete remote
rotation states when `0<beta<1`.

### 5.4 Full support and the extension-count firewall

For any three positive-probability cylinder events `A,B,C`, (5.3) gives

```text
lambda_beta(A times B times C)
 >=(1-beta)mu(A)mu(B)mu(C)>0.                           (5.13)
```

Thus the strict joining has a uniform likelihood floor relative to the
independent product on every finite symbolic block.  Nevertheless its
marginal is Sturmian.  Its word complexity is

```text
p_N=N+1,                                                (5.14)
```

and its word probabilities need not be uniform.  Right-extension counts
vary between one and two; the ratio

```text
p_(N+1)/p_N=(N+2)/(N+1)                                (5.15)
```

is not even an integer.  Therefore full support, a product lower bound, and
a strict correlation do not robustify either the uniform-word lemma or the
common-integer extension count.

The construction is not a counterexample to triple mixing.  Its marginal
rotation is not mixing, and (5.3) is not asserted to be a fully separated
off-diagonal cluster of powers of one mixing zero-entropy transformation.
Its exact role is to prove that the omitted hypotheses, rather than a local
information inequality, must do all remaining work.

---

## 6. What off-diagonal graph origin really adds

Let a mixing zero-entropy process `T` have separated integers

```text
min(|p_j|,|q_j|,|p_j-q_j|)->infinity                   (6.1)
```

and suppose

```text
(x,T^(p_j)x,T^(q_j)x)_*mu ->lambda.                     (6.2)
```

Mixing makes every pair marginal of `lambda` product.  The origin (6.2)
adds the following information which is absent from Sections 2 and 5.

1. Every limiting role is approached by a power of the same scalar
   transformation, not by an arbitrary stationary coupling.
2. All physical times obey one signed linear chronology and can be rerooted
   by subtracting a common time.
3. The triangular compiler of R-883/R-895 can select finitely many later
   graph rows whose joint limit is conditionally iid over the same physical
   root while every literal remote time remains separated.
4. Every reader comes from one fixed process algebra translated by powers
   of `T`; a successful argument may therefore compare different graph
   stages before taking their weak limits.

What (6.2) has **not** supplied is equally exact:

```text
a fixed finite-width deterministic PIJ decoder;         NO
ordinary-time tensorization of one-site dependence;     NO
uniform lower bounds on moving block atom masses;       NO
pairwise independence after grouping root replicas;    NO
a fixed finite pure decoder at response norm one.       NO. (6.3)
```

The relative-iid theorem exploits item 3 and reaches (3.8), but Sections 3
and 4 show why that does not enter de la Rue's equality proof.

R-904 extracts one additional positive consequence of item 4: finite-valued
channel re-exposure gives one fixed Schur palette, the one-site mutual
information is uniformly positive, and the six-interval block complexity
is uniformly `o(N)` over moving below-gap triples.  This still supplies no
ordinary-time tensorization.

### 6.1 The exact remaining noisy-de-la-Rue release

A useful sufficient new result could have either of the following forms.

#### `G_R905-same-T-fixed-syntax-hardening`

From (6.1)--(6.2) and one strict response (0.1), construct a nontrivial
finite-alphabet factor and a pairwise-independent self-joining of three
copies of that factor in which one time-zero symbol is a deterministic
function of fixed finite windows in the other two copies.

The Janvresse--de la Rue PIJ theorem would then give positive entropy or
periodicity, both impossible for a nontrivial factor of a mixing
zero-entropy system.

#### `G_scalar-Z-fixed-palette-below-gap-Schur-tensorization(2)`

Use the fixed finite-valued readers and variables (4.2a).  Prove constants
`c>0`, lengths `N_r->infinity`, and late triples `i_r<j_r<k_r` whose six
physical centers are pairwise more than `3N_r` apart, such that

```text
I((X_(i_r))_[0,N_r);(Y_(j_r,k_r))_[0,N_r))>=cN_r.       (6.4)
```

The already proved uniform bound (4.2c) contradicts (6.4).  Alternatively,
it is enough, more strongly, to prove a positive lower density of
conditional one-site innovation after conditioning on the output past.
No additional moving-
partition complexity hypothesis remains in this `s=2` fixed-palette gate.

Neither release is proved.  An atomwise extension-count version would have
to replace average Fano error by coherent relative control on every positive
block atom and would be at least as new.

### 6.2 Why this is theorem-strength

If a pairwise-independent self-joining `lambda` is nonproduct, finite
cylinder tensors are dense, so there are centered finite-cylinder
`f,g,h` with

```text
int f(x)g(y)h(z) dlambda !=0.                            (6.5)
```

Conversely (6.5) makes the joining nonproduct.  Thus, after the already
closed response-norm-one edge is removed, excluding every strict response
arising from (6.2) is precisely the remaining triple-mixing problem, not a
known corollary of Theorem 3.5.

The rotation firewall proves that arbitrary stationary joining algebra
cannot do it.  The parity calculation proves that finite shared-root
replication plus pure syntax cannot do it.  Any successful proof must use a
new scalar-chronology statement before the graph limit erases the literal
powers of `T`.

---

## 7. Quantifier and dependency ledger

The legal positive statements are

```text
exact pointwise 3-dot PIJ
 ->uniform block law and common integer extensions
 ->periodic or entropy >=log 2;                          DE LA RUE 3.5

strict top correlation + pairwise independence
 ->uniform block law;                                    FALSE
                                                top perturbation (2.2)

fixed finite shared-root replicas
 ->arbitrarily accurate nonseparable decoder;            PROVED/AUDITED
 ->stronger separable pure-reader correlation;            FALSE IN PARITY MODEL
 ->pairwise-independent remote superroles;                FALSE

finite-valued s=2 channel re-exposure
 ->fixed Schur palette and uniform one-site MI;            PROVED R-904
 ->uniform six-interval moving complexity o(N);            PROVED R-904
 ->linear block MI / conditional innovation;               OPEN

Fano/list accuracy for a growing coalition
 ->positive ordinary-time entropy rate;                  NO ARROW

stationary + zero entropy + pairwise-independent
 self-joining + strict finite-cylinder response
 ->periodic factor or positive entropy;                  FALSE
                                      irrational-rotation firewall

mixing zero entropy + same-one-T fully separated
 off-diagonal origin + strict response
 ->fixed-width PIJ or linear moving fixed-palette MI;    OPEN

triple mixing from twofold mixing;                       OPEN
universal finite-order mixing;                           OPEN
same-one-T graph counterexample;                         NONE. (7.1)
```

The report uses the repaired/audited entropy hardening R-879/R-891, the
repaired/audited shared-root replica compiler R-883/R-895, and the audited
finite common-support theorem R-900/R-902.  It also incorporates the
finite-valued re-exposure and uniform six-interval complexity proved in
R-904.  The external theorem boundary is checked against the 2006 primary
source, not inferred from a secondary summary.

The strongest new conclusion is negative but exact: the noisy de la Rue
route has no purely joining-theoretic robustification.  What remains is not
to improve Fano constants.  It is to derive a fixed finite equality or a
linear moving fixed-palette Schur information/innovation release from the
chronology of powers of one mixing zero-entropy transformation.
