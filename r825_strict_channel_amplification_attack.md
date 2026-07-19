# R-825: strict graph-channel amplification has an exact Cartesian ceiling

## 0. Verdict

Let `lambda` be the weakly mixing, pairwise-independent threefold cluster
left by R-819, and let

```text
K:L2(mu_y tensor mu_z)->L2(mu_x),
Kv=E_lambda[v(y,z)|x],
K_0=K|_(H_y tensor H_z):H_y tensor H_z->H_x,
H=L2_0(mu).                                             (0.1)
```

Assume the genuinely strict branch

```text
0<rho:=||K_0||<1.                                      (0.2)
```

Independent Cartesian powers do **not** amplify (0.2).  For every finite
`N`, the centered top channel of `lambda^(tensor N)` has the exact
orthogonal block form

```text
K_[N],0 = 0 direct-sum
          direct-sum_(emptyset!=S subset [N]) K_0^(tensor |S|),
||K_[N],0||=max_(emptyset!=S subset [N]) rho^|S|=rho.   (0.3)
```

The all-copy-active block has norm `rho^N`, while a singleton active block
retains norm `rho`.  Consequently, for arbitrary centered noninteractive
codings,

```text
|E F(X^N)G(Y^N,Z^N)|
 <=rho ||F||_2 ||G||_2.                                (0.4)
```

This is the exact maximal-correlation tensorization ceiling.  It includes
repetition, parity, majority, arbitrary nonlinear finite-valued local
processing, and randomized processing with independent private randomness.
Shared public randomness can of course create an unrelated common output
and is not channel amplification.  In particular, normalized
outputs cannot agree exactly:

```text
||F-G||_2^2>=2(1-rho),                                 (0.5)
P(F!=G)>=(1-rho)/2                                     (0.6)
```

in (0.6) for centered sign outputs.

Contractive polar functional calculus and well-typed compositions of the
limiting conditional channels also do not amplify.  Powers of
`A_0=K_0K_0^*` have norm `rho^(2m)`, and every word containing `q` uses of
the strict channel or its adjoint has norm at most `rho^q`.  The polar
partial isometry has norm one only because it inserts the noncontractive
inverse `A_0^(-1/2)` on a spectral block.  It is an abstract Hilbert-space
intertwiner, not a conditional expectation produced from `lambda`.

There is one identified real escape from (0.3): use many conditionally independent
remote rows over the **same** root `X`, rather than independent Cartesian
roots.  In the noisy-parity model, common-root majority recovers `X` with
error tending to zero.  But this relative power is outside the
least-order/product-face category:

```text
expanded roles: each (X,A_i,B_i) is a nonproduct proper face;
grouped roles:  (A^N,B^N) is not a product pair.        (0.7)
```

At graph level it is a synchronized common-root/diagonal-before-limit
construction.  Spatializing it on a product base is exactly the moving-base
barrier of R-124/R-812.  Thus it is not supplied by universal Cartesian-
power or product-source closure.

The iid noisy-parity joining makes every bound sharp, is Bernoulli under
the time shift, and is not a graph-origin counterexample.  No productness,
threefold mixing, multiple mixing, norm-one channel, or attained secret is
proved here.  R-825 closes the proposed independent-amplification route and
isolates the origin-sensitive evasion tested here: correlated same-root/same-row
replication before the weak limit.

---

## 1. One-copy sector ledger

Every pair marginal of `lambda` is product.  Hence, with the orthogonal
decomposition

```text
L2(mu_y tensor mu_z)
 =C1 direct-sum (H_y tensor 1) direct-sum (1 tensor H_z)
      direct-sum (H_y tensor H_z),                    (1.1)
```

the conditional channel satisfies

```text
K1=1,
K(H_y tensor 1)=0,
K(1 tensor H_z)=0,
K(H_y tensor H_z)=K_0(H_y tensor H_z) subset H_x.     (1.2)
```

The last inclusion follows because every top input has mean zero and
conditional expectation preserves the mean.  Thus `K` is block diagonal
between constants, killed one-face sectors, and the top channel.

The Hirschfeld--Gebelein--Renyi maximal correlation between the root and
the full remote pair is

```text
rho_m(X;(Y,Z))
 =sup |E f(X)g(Y,Z)|/(||f||_2||g||_2)
 =||K_0||=rho,                                        (1.3)
```

where both functions are centered.  Indeed, the one-face components of
`g` are killed by (1.2), so only its top component matters.  Conversely an
approximate norming sequence for `K_0` makes the supremum in (1.3)
arbitrarily close to `rho`.  No norm attainment is required.

For three separately coded roles, (1.3) gives the stronger-looking but
immediate multilinear bound

```text
|E f(X)g(Y)h(Z)|<=rho ||f||_2||g||_2||h||_2,          (1.4)
```

for centered `f,g,h`.  Here the remote pair marginal is product, so
`||g(Y)h(Z)||_2=||g||_2||h||_2`.

---

## 2. Exact Cartesian tensorization

Consider `N` independent copies of the entire joining.  For a role such as
`Y^N`, use the ordinary Hoeffding decomposition

```text
L2(mu^N)=direct-sum_(E subset [N]) H_E,
H_E=(tensor_(i in E) H_i) tensor
    (tensor_(i notin E) C1).                           (2.1)
```

The centered role space is the sum over `E!=emptyset`.  Hence the remote
top space decomposes as

```text
H_(Y^N) tensor H_(Z^N)
 =direct-sum_(E,F nonempty) H_E^Y tensor H_F^Z.        (2.2)
```

Conditional independence of the Cartesian copies gives

```text
K_[N]=K^(tensor N).                                    (2.3)
```

Fix a block `(E,F)` in (2.2).  At coordinate `i` there are four cases.

```text
i notin E union F:  the local input is 1 tensor 1, so K gives 1;
i in E\F:           the local input lies in H tensor 1, so K kills it;
i in F\E:           the local input lies in 1 tensor H, so K kills it;
i in E intersect F: the local input is top and K gives K_0.    (2.4)
```

Therefore the whole block is killed unless `E=F=S`.  On a surviving block
it is exactly

```text
K_0^(tensor |S|):
 H_S^Y tensor H_S^Z ->H_S^X.                          (2.5)
```

Distinct `S` land in orthogonal output sectors.  Equations (2.2)--(2.5)
prove the block formula (0.3), including

```text
||K_0^(tensor |S|)||=rho^|S|.                         (2.6)
```

Because singleton supports occur, the norm is exactly `rho`, even if the
one-copy norm is not attained.  Because `rho<1`, forcing every copy to be
active attenuates the norm to `rho^N`.

The same proof applies to the full centered space
`L2_0((Y tensor Z)^N)`: sectors with an unmatched active role are killed,
and the surviving nonconstant sectors are precisely the same `S!=emptyset`
blocks.  Thus

```text
rho_m(X^N;(Y^N,Z^N))=rho.                             (2.7)
```

### 2.1 Product-source closure is legal but inert

If the original cluster is obtained from

```text
lambda_j=(Id,T^(a_j),T^(b_j))_*mu ->lambda,            (2.8)
```

then on the Cartesian source `(X^N,mu^N,T^(tensor N))`, using the same
exponent row gives

```text
(Id,(T^(tensor N))^(a_j),(T^(tensor N))^(b_j))_*mu^N
 ->lambda^(tensor N).                                  (2.9)
```

The product transformation is mixing, and a finite Cartesian power of the
weakly mixing cluster is weakly mixing.  All three pair marginals remain
product.  Thus (2.9) is a completely legal use of universal product-source
closure.  Formula (0.3) shows exactly why it produces no contradiction: it
repeats the strict channel with the same ceiling.

If `lambda` is nonproduct, every Cartesian power is nonproduct by projection
onto one copy.  Hence neither nonproductness nor weak mixing disappears;
only the all-copy-active coefficients shrink.

---

## 3. Arbitrary noninteractive coding cannot beat `rho`

Let `F=F(X^N)` and `G=G(Y^N,Z^N)` be arbitrary centered square-integrable
functions.  Conditional-expectation duality and (2.7) give

```text
|E conjugate(F)G|
 =|<F,K_[N]G>|
 <=rho ||F||_2||G||_2.                                (3.1)
```

No linearity of `F` or `G` as functions of their raw inputs is assumed.
Thus thresholds, majority, likelihood ratios, arbitrary finite alphabets,
and neural or Boolean encoders are already included.  Independent local
randomness can be appended as an extra Cartesian factor and then averaged;
it cannot increase (3.1).  Equivalently, maximal correlation is monotone
under every local Markov kernel.

If `||F||_2=||G||_2=1`, rotate one complex phase to maximize the real part.
Then

```text
E|F-G|^2
 =2-2 Re E(conjugate(F)G)
 >=2(1-rho).                                          (3.2)
```

For centered signs, `E(FG)=1-2P(F!=G)`, giving (0.6).  In particular, no
finite noninteractive coding of independent copies creates a nonconstant
deterministic common variable.

For three separate centered encoders `F(X^N),G(Y^N),H(Z^N)`, the product
pair marginal yields

```text
|E FGH|<=rho ||F||_2||G||_2||H||_2.                   (3.3)
```

This directly rules out repetition/majority amplification of the separated
three-linear response.  Parity across all copies uses the block
`S=[N]` and has ceiling `rho^N`; using only one copy attains the supremal
ceiling `rho`; no nonlinear compromise exceeds it.

---

## 4. Sharp independent and common-root noisy parity ledgers

Fix `0<rho<1` and signs with one-site law

```text
P(X=x,A=a,B=b)=1/8(1+rho xab).                       (4.1)
```

All pair marginals are uniform products and

```text
E[XAB]=rho,
K_0(AB)=rho X.                                       (4.2)
```

On `N` independent copies, Walsh characters give the exact formula

```text
K_[N](A_E B_F)
 =rho^|E| X_E     if E=F,
 =0               if E!=F.                           (4.3)
```

Thus (0.3) is sharp: the singleton character has singular value `rho`, and
the full parity has singular value `rho^N`.  Majority of the independent
root bits and majority of their noisy parities is just one particular pair
of functions in (3.1), so its correlation is at most `rho`.

Now change exactly one feature.  Draw a single fair root sign `X`, and
conditional on it draw the rows `(A_i,B_i)`, `1<=i<=N`, independently with
law (4.1).  Put `C_i=A_iB_i`.  Then

```text
P(C_i=c|X=x)=1/2(1+rho xc).                            (4.4)
```

For odd `N`, the MAP sign decoder is majority and its advantage is

```text
b_N=E[X sign(sum_i C_i)]
   =1-2 P(Bin(N,(1+rho)/2)<N/2)
   <1,               b_N->1.                          (4.5)
```

The associated `L2` maximal correlation also tends to one.  With
`c=arctanh(rho)`, the posterior is

```text
E[X|C_1,...,C_N]=tanh(c sum_i C_i),
beta_N^2=E[tanh^2(c sum_i C_i)] ->1.                   (4.6)
```

This does not contradict (2.7): the copies in (4.4)--(4.6) share their
root and are not Cartesian independent.

### 4.1 Exact product-face failure

Treat the common-root law as a joining of the expanded roles

```text
X,A_1,B_1,...,A_N,B_N.                                (4.7)
```

For `N>=2`, the subjoining `(X,A_i,B_i)` is a proper role face and has top
moment `rho`.  Hence the hypothesis that every proper role face is product
already fails.

Alternatively group it as three roles `X,A^N,B^N`.  The first two grouped
pairs are product, but the third is not: for distinct `i,j`,

```text
E[A_iB_i A_jB_j]
 =E[E(A_iB_i|X)E(A_jB_j|X)]
 =rho^2,
E[A_iB_i]=E[A_jB_j]=0.                                (4.8)
```

Thus `(A^N,B^N)` is not a product pair.  No regrouping above preserves the
minimal three-role pair-product typing while retaining the amplifier.

Extending (4.1) independently over ordinary time makes the joining
Bernoulli, hence mixing and weakly mixing under the diagonal shift.  It is
not a separated scalar-power graph cluster of that Bernoulli marginal,
because Bernoulli graph rows at separated times converge to product.  It is
a sharp ambient firewall, not a counterexample to the theorem.

### 4.2 General common-root ceiling

For a general joining disintegrate

```text
lambda(dx,dw)=mu(dx) eta_x(dw),       w=(y,z),
D(x)=eta_x.                                             (4.9)
```

In the relative power `mu(dx) product_i eta_x(dw_i)`, infinitely many rows
determine `D(x)`.  For a fixed centered `f(X)`, martingale convergence gives

```text
sup_(||G_N||<=1)|E f(X)G_N(W_1,...,W_N)|
 ->||E(f|D)||_2.                                      (4.10)
```

Thus common-root replication reaches norm one for the specified mode only
when that mode is measurable from `D`.  Importantly, `K_0!=0` itself does
supply at least one such nonzero mode: choose a top tensor `v` with

```text
f=K_0v!=0.
```

Then

```text
f(x)=integral v(y,z)dD(x)(y,z),                        (4.11)
```

so `f` is `sigma(D)`-measurable and its common-root replica correlations
tend to one.  This strengthens, rather than weakens, the typing firewall:
the genuine amplifier exists, but it exits the pair-product class.

For a **preassigned marked mode** known only to have a nonzero coefficient
against the channel, one gets merely `E(f|D)!=0`; measurability need not
follow.  The pure noisy-parity model has `D` determining `X` and makes
(4.10) tend to one.  The hidden-directing-variable firewall of R-125 shows
that the limit can remain strictly below one for such a preassigned marked
mode.

---

## 5. Functional calculus and polar normalization

Put

```text
A_0=K_0K_0^*:H_x->H_x,
B_0=K_0^*K_0:H_y tensor H_z->H_y tensor H_z.          (5.1)
```

Both are positive contractions and

```text
||A_0||=||B_0||=rho^2.                                (5.2)
```

Consequently

```text
||A_0^m||=||B_0^m||=rho^(2m),                         (5.3)
||A_0^mK_0||<=rho^(2m+1),
||K_0B_0^m||<=rho^(2m+1).                             (5.4)
```

More generally, if `R` and `S` are contractions on the appropriate output
and input spaces, then

```text
||R K_0 S||<=rho.                                     (5.5)
```

Every well-typed word in conditional expectations, their adjoints, local
Markov preprocessing, and tensor identities is a composition of
contractions.  If the word traverses the strict channel or its adjoint `q`
times, submultiplicativity gives the ceiling `rho^q`.  No such physical
word creates norm one.

For a bounded Borel function `phi` with `||phi||_infinity<=1`,

```text
||phi(A_0)K_0||<=rho.                                  (5.6)
```

Spectral projection and smoothing therefore cannot help.  The polar
decomposition used in R-819 is

```text
K_0^*=V A_0^(1/2).                                    (5.7)
```

On `E=1_[epsilon,rho^2](A_0)H_x`, the partial isometry is

```text
V E=K_0^* A_0^(-1/2)E.                               (5.8)
```

The inverse factor has norm at least `1/rho>1` on every nonzero slice
meeting the top spectral edge, and at most `1/sqrt(epsilon)` only after the
slice is fixed.  It is deliberately noncontractive.  Formula (5.8) proves
an abstract spectral embedding; it is not generated by conditional
expectation or local data processing.  In special algebraic examples its
polar top map may admit some Markov extension, but choosing that extension
changes/deconvolves the joining and is not an operation on the original
graph sequence.

The exact residual gain is visible without estimates.  On the support of
`A_0`,

```text
K_0 V=A_0^(1/2).                                      (5.9)
```

Thus the polar isometry embeds a spectral mode of value `t`, but sending it
back through the actual channel retains only gain `sqrt(t)<1`.  To build a
right inverse of the form `B=K_0^* psi(A_0)` one would need
`psi(t)=t^(-1)`, and then `B` has input gain `t^(-1/2)>1`.  This is the
precise noncontractive step hidden by the word "normalize".  Moreover
`A_0^(-1/2)` need not preserve positivity, constants, bounded functions,
or multiplication, so the Hilbert polar map is not a multiplicative-domain
decoder.

Normalizing `A_0^m` by `rho^(-2m)` has the same defect.  It may manufacture
an operator of norm one, but the scalar gain is external, destroys the
Markov normalization, and has no literal unweighted graph realization.

---

## 6. Reroots and cycle compositions

Permuting the three coordinates gives three flattenings of the same
trilinear top form,

```text
K_x:H_y tensor H_z->H_x,
K_y:H_z tensor H_x->H_y,
K_z:H_x tensor H_y->H_z.                              (6.1)
```

Their norms need not be equal.  This is already visible for a small
pairwise-independent perturbation.  On a three-point uniform alphabet take
two bounded orthonormal centered functions `e_0,e_1` and the pure-top
coefficient tensor

```text
C_000=1,       C_011=1,       C_101=1/2,              (6.2)
```

all other coefficients zero.  For sufficiently small `epsilon`,

```text
d lambda/d mu^3
 =1+epsilon sum_(i,j,k) C_ijk e_i(x)e_j(y)e_k(z)       (6.3)
```

is positive and has product pair marginals.  The squared flattening norms
of `C` are

```text
x | yz: 2,
y | zx: 5/4,
z | xy: 5/4.                                          (6.4)
```

The iid time lift is Bernoulli.  Hence weak mixing and pairwise independence
do not identify the reroot norms.  This model is again not graph origin.

It follows that `||K_x||=rho<1` alone says nothing quantitative about a
different reroot norm.  If some reroot already has norm one, that is a
separate norm-one branch of R-815/R-817, not amplification of `K_x`.
For every well-typed limiting-channel cycle that actually contains `K_x`
or `K_x^*`, all other conditional factors remain contractions, so its norm
is at most `rho`; repeated traversal gives `rho^q` as in Section 5.

The literal finite graph cycle is different.  For the row `(0,a_j,b_j)`,

```text
U^(a_j) U^(b_j-a_j) U^(-b_j)=I,                       (6.5)
```

and the same-row Gram form of R-819 tends to `I`, while the successively
crossed form tends to `K_0^*K_0`.  Replacing (6.5) by a product of the weak
limits would exchange a synchronized diagonal with an iterated/crossed
limit.  Weak-operator multiplication is not jointly continuous.

Thus a same-index graph cycle can evade the post-limit ceiling only by
being kept **before** the limit.  It is another presentation of the same
common-root/correlated-replica escape in Section 4, not a functional
calculus of the strict limiting channel.

---

## 7. Why the escape is not product-source closure

There are three distinct constructions.

```text
independent Cartesian power:
  product_i lambda(dx_i,dy_i,dz_i);
  independent roots x_i; legal graph cluster of T^(tensor N);
  maximal correlation exactly rho.                         (7.1)

relative/common-root power:
  mu(dx) product_i lambda(dy_i,dz_i|x);
  one shared root x; can amplify the directing factor;
  product-face typing fails by (4.7)--(4.8).                (7.2)

synchronized finite graph bundle:
  x |->(T^(a_(j_i))x,T^(b_(j_i))x)_i;
  one shared moving graph base; may approximate (7.2) only through
  a separate joint extraction and growing arity.            (7.3)
```

At each fixed graph row the remote pair is deterministic from `x`; it is
not an iid draw from the limiting kernel `eta_x`.  Conditional iid replicas
exist naturally only after disintegrating the limit.  Transporting them
back to separated graph rows requires a common-root replica theorem and
then uses `1+2N` orbit sites.  If the `2N` remote sites are treated as
separate roles, each original bad triple is a nonproduct proper face.  If
they are grouped into two product-source roles, their mutual marginal is
not product.  If one instead attempts to replace the moving common graph
base by `mu^(tensor N)`, one makes precisely the R-124 moving-base exchange.
Equivalently, identifying the independent roots by
`x_1=...=x_N` restricts functions on `X^N` to a generally singular
diagonal.  That restriction is not a bounded map on `L2(mu^N)`, so it is
not a hidden local contraction covered by Cartesian closure.

Therefore the amplifier (7.2) is real, but it is not a closure operation in
the minimal pair-product graph category.  Making it legal while preserving
all product faces would be an additional order-descent theorem, not a
consequence of R-813 or Cartesian powering.

---

## 8. Relation to R-813, R-815, and R-819

### R-813

R-813 isolates universal weak mixing of pair-face-product literal clusters.
If `lambda` is already weakly mixing, every finite Cartesian power in
(2.9) is weakly mixing too.  Its strict channel norm remains `rho`, so
universal Cartesian-power closure supplies neither an invariant factor nor
a contradiction.  Common-root powers are not qualifying clusters because
their proper faces fail.

### R-815

R-815 distinguishes positive response, operator norm one, and attained
equality.  R-825 proves that a positive strict response cannot be promoted
from the first level to either hard level by independent repetition or
noninteractive coding.  The polar partial isometry does not change this:
it is not the original Markov channel.  Even common-root noisy-parity
majority has norm below one at every finite replica count; it approaches
one only with growing arity and a changing decoder.

### R-819

R-819 identifies the exact same-row/crossed discontinuity

```text
same row: I,          crossed rows: K_0^*K_0.           (8.1)
```

R-825 tensorizes the already-taken weak limit and therefore sees only the
crossed contraction.  The identified evasion tested here is to retain a synchronized
same row or common root before taking the limit.  Showing that this
diagonal-before-limit structure forces `K_0=0`, norm-one saturation, or an
attained mode is exactly the still-open same-sequence graph-origin gate;
it cannot be obtained from (0.3).

---

## 9. Scope ledger

```text
one-copy HGR coefficient equals ||K_0||;                       PROVED

Cartesian top channel block decomposition (0.3);              PROVED

rho_m(X^N;(Y^N,Z^N))=rho;                                    PROVED

all-copy tensor block has norm rho^N;                         PROVED

noninteractive coding/majority/repetition ceiling;            PROVED

contractive functional calculus or limiting-channel cycle
amplifies rho to one;                                         NO

polar normalization is a physical Markov graph operation;     NOT PROVED

common-root relative replicas can amplify noisy parity;       PROVED

common-root amplifier preserves pair-product/minimal-order
typing;                                                        FALSE

universal product-source closure supplies common-root replicas; NO

weakly mixing strict K_0 graph cluster is product;             OPEN

R-813 universal cluster weak mixing;                           OPEN

R-815/R-817 hard-mode origin bridge;                           OPEN

threefold/multiple mixing theorem;                             OPEN

graph-origin counterexample;                                  NONE.
```

The identified remaining origin-sensitive operation is a product-face-preserving
spatialization or elimination of the common-root/same-index replica.  No
such operation is proved here.
