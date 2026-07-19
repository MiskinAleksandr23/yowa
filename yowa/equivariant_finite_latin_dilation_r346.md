# R-346 — Finite Latin dilations of soft pairwise-independent laws, local-channel impossibility, and approximate equivariant graph convolution

## 0. Scope and exact outcome

This note tests a fixed-arity soft-to-hard proposal.  Start with a
pairwise-independent three-fold off-diagonal cluster

```text
lambda in Prob(X^3),                                      (0.1)
```

choose finite observables in its three roles, and try to enlarge each
finite alphabet so that the enlarged law is the graph law of a Latin
operation.  There are two exact positive statements.

1. Every **rational finite** pairwise-independent law has a finite Latin
   dilation.  This is a direct application of Hilton's amalgamation
   theorem for outline Latin systems.  Thus static fixed-arity Latin
   hardening is always available at the level of a finite table.
2. On every nontrivial aperiodic atomless probability system, for every
   finite set of powers of `T` and every positive error, there is a full
   measured Latin operation which is equivariant for those powers outside
   that error.  The operation is obtained from an odd cyclic Rokhlin
   approximation and can be chosen medial.

Neither statement supplies the required dynamical hardening.

* The Hilton dilation is a correlated three-role extension.  It is not a
  relatively independent or coordinate-local extension of the original
  joining.  A precise conditional-variance argument proves that no
  faithful coordinate-local extension can turn a genuinely soft
  conditional kernel into a graph.
* A relatively Bernoulli lift of an off-diagonal cluster gives exactly
  such independent local noise, so it retains the softness.
* If `Q_m` is chosen almost equivariant at the moving times of a physical
  graph row, then coordinatewise application of `Q_m` to two independent
  copies of that row returns the same row, up to the equivariance error.
  Hence these moving Latin operations retain, rather than erase, the
  moving graph support.  Weak convergence of the rows cannot be applied
  to the moving tests containing `Q_m`.

Consequently the finite dilation theorem identifies a genuine static
hardening, but the assertion that its correlated fine labels have one
off-diagonal origin is additional.  Producing that origin in a mixing
zero-entropy extension would already supply the hard endpoint excluded by
R-336; a relatively mixing extension cannot do so by the local-channel
theorem below.

No conclusion in this note assumes that a static Latin dilation is an
off-diagonal cluster.

---

## 1. Rational pairwise-independent tables

Let `A,B,C` be finite sets.  Let

```text
p=(p_(abc))_(a in A,b in B,c in C)                       (1.1)
```

be a probability table with one-coordinate marginals
`alpha=(alpha_a)`, `beta=(beta_b)`, and `gamma=(gamma_c)`.
Assume pairwise independence:

```text
sum_c p_(abc)=alpha_a beta_b,
sum_b p_(abc)=alpha_a gamma_c,
sum_a p_(abc)=beta_b gamma_c.                            (1.2)
```

Suppose all entries in (1.1), and hence all marginals, are rational.
Choose an integer `N` so that

```text
f_a=N alpha_a,       g_b=N beta_b,       h_c=N gamma_c,
t_(abc)=N^2 p_(abc)                                    (1.3)
```

are nonnegative integers.  Enlarging `N` if necessary always achieves
this.  Equations (1.2) become

```text
sum_c t_(abc)=f_a g_b,
sum_b t_(abc)=f_a h_c,
sum_a t_(abc)=g_b h_c.                                  (1.4)
```

Also

```text
sum_a f_a=sum_b g_b=sum_c h_c=N.                         (1.5)
```

We use the following standard finite combinatorial theorem with its exact
hypotheses.

### Imported theorem 1.1 (Hilton's outline-Latin amalgamation theorem)

Let `A,B,C` be finite, let `f,g,h` be positive integer weights with the
same total `N`, and let `t_(abc)` be nonnegative integers satisfying
(1.4).  Then there exist sets `R,S,L`, each of cardinality `N`, surjections

```text
rho:R->A,        sigma:S->B,        ell:L->C             (1.6)
```

whose fibre sizes are `f,g,h`, and a Latin square

```text
q:R times S -> L                                        (1.7)
```

such that

```text
#{(r,s):rho(r)=a, sigma(s)=b, ell(q(r,s))=c}=t_(abc).    (1.8)
```

Here Latin means that every row and every column of `q` is a bijection
onto `L`.  This is the finite converse saying that every outline Latin
system is an amalgamation of a Latin system.  The theorem is applied only
to the integer data (1.3)--(1.5).

### Theorem 1.2 (finite Latin dilation)

Every rational finite pairwise-independent table (1.1)--(1.2) is a
coordinate factor of a uniform Latin graph law.  Explicitly, if `R_0` and
`S_0` are independent uniform variables on `R` and `S`, and

```text
L_0=q(R_0,S_0),                                         (1.9)
```

then

```text
(rho(R_0),sigma(S_0),ell(L_0)) has law p.               (1.10)
```

The three fine variables `R_0,S_0,L_0` are pairwise independent uniform
variables, and any two determine the third.

#### Proof

Every pair `(r,s)` has probability `N^(-2)`.  Equation (1.8) therefore
gives

```text
P(rho(R_0)=a,sigma(S_0)=b,ell(L_0)=c)
   =t_(abc)/N^2=p_(abc),                                (1.11)
```

which proves (1.10).  The first two fine variables are independent by
construction.  For fixed `r`, the map `s|->q(r,s)` is a bijection; hence
`(R_0,L_0)` is uniform on `R times L`.  The column assertion gives the
same conclusion for `(S_0,L_0)`.  The Latin divisions recover the missing
fine variable from either of the other pairs.  QED.

### Corollary 1.3 (arbitrarily accurate finite-observable dilation)

Let `lambda` be a pairwise-independent law on three standard probability
spaces and let `P_i` be finite measurable partitions.  For every
`epsilon>0`, the table of the three `P_i`-names can be changed in total
variation by at most `epsilon` to a rational pairwise-independent table,
and that table has a finite Latin dilation.

#### Proof

Delete zero-mass atoms from the three alphabets, so that all entries of
the one-coordinate marginals are positive.  Write

```text
p=alpha tensor beta tensor gamma+h,                      (1.12)
```

where `h` belongs to the rational linear subspace

```text
V={v:sum_a v_(abc)=sum_b v_(abc)=sum_c v_(abc)=0}.       (1.13)
```

For `0<t<1`, replace `p` temporarily by

```text
p^t=(1-t)p+t(alpha tensor beta tensor gamma).            (1.14)
```

This changes total variation by at most `t` and is strictly positive on
the reduced alphabet.  Choose rational probability vectors
`alpha',beta',gamma'` close to the three marginals.  Since `V` has a
basis with rational coordinates, choose a rational `h' in V` close to
`(1-t)h`.  Then

```text
p'=alpha' tensor beta' tensor gamma'+h'                  (1.15)
```

has exactly the three product pair marginals, is rational, and is
strictly positive when the approximations are sufficiently close.  First
choose `t<epsilon/3` and then the approximations close enough that
`||p'-p^t||_TV<2epsilon/3`.  Apply Theorem 1.2.  QED.

The corollary is deliberately an approximation statement.  It does not
assert a compatible inverse system of Latin dilations for a refining
sequence of partitions.

---

## 2. Why the static dilation is not a local extension

Let `(X_i,A_i,mu_i)`, `i=0,1,2`, be standard probability spaces and let
`lambda` be a joining.  Disintegrate in the last coordinate:

```text
lambda(dx_0,dx_1,dx_2)
 =lambda_01(dx_0,dx_1) kappa_(x_0,x_1)(dx_2).            (2.1)
```

A faithful coordinate-local extension consists of standard spaces `Z_i`,
factor maps `pi_i:Z_i->X_i`, and kernels `K_i(x_i,dz_i)` supported on
`pi_i^(-1){x_i}`, with joint law

```text
tilde(lambda)(dx,dz)
 =lambda(dx_0,dx_1,dx_2) product_(i=0)^2 K_i(x_i,dz_i). (2.2)
```

Thus, conditional on the coarse triple, the new labels in the three roles
are independent and each is produced locally from its own coarse
coordinate.

### Theorem 2.1 (local channels cannot harden a soft output)

Under (2.1)--(2.2), if `Z_2` is measurable modulo null sets with respect
to `sigma(Z_0,Z_1)`, then `kappa_(x_0,x_1)` is a Dirac probability for
`lambda_01`-almost every `(x_0,x_1)`.  Equivalently, `X_2` was already a
measurable function of `(X_0,X_1)` under `lambda`.

The analogous assertion holds after every permutation of the roles.  In
particular, a genuinely soft joining cannot become a full Latin graph by
a faithful coordinate-local extension.

#### Proof

Choose a countable Boolean generator `(D_j)` of `A_2`.  Because the local
labels `Z_0,Z_1` are conditionally independent of `(X_2,Z_2)` given
`(X_0,X_1)`, one has

```text
P(X_2 in D_j | Z_0,Z_1)
 =kappa_(X_0,X_1)(D_j).                                  (2.3)
```

If `Z_2` is measurable from `(Z_0,Z_1)`, then so is
`X_2=pi_2(Z_2)`.  Therefore the conditional variance of
`1_(D_j)(X_2)` given `(Z_0,Z_1)` is zero.  By (2.3) that variance is

```text
kappa_(X_0,X_1)(D_j)
  [1-kappa_(X_0,X_1)(D_j)],                              (2.4)
```

so every generator probability is zero or one almost everywhere.
Intersecting the corresponding full-measure sets over `j`, the kernel is
zero-one on a countable generator and hence is Dirac on the standard
Borel space.  QED.

### Remark 2.2 (where Hilton's fine labels are correlated)

In Theorem 1.2 the fine variables project to the coarse variables, but
their conditional law given the coarse triple is not the product of three
coordinate kernels unless the coarse law was already hard in the relevant
direction.  The Latin constraint correlates the fine row, column, and
symbol labels.  That correlated conditional law is precisely the resource
missing from (2.2).

---

## 3. A relatively Bernoulli lift retains the soft kernel

Let `(X,mu,T)` be invertible and let `(Y,nu,S)` be Bernoulli.  Put

```text
tilde(T)=T times S.                                      (3.1)
```

Suppose for pairwise-separated triples `n(m)` that

```text
(x |->(T^(n_0(m))x,T^(n_1(m))x,T^(n_2(m))x))_*mu
   ->lambda.                                             (3.2)
```

Since a Bernoulli automorphism is mixing of all orders,

```text
(y |->(S^(n_0(m))y,S^(n_1(m))y,S^(n_2(m))y))_*nu
   ->nu^3.                                               (3.3)
```

The two source coordinates are independent, so the lifted off-diagonal
laws converge to

```text
lambda times nu^3.                                      (3.4)
```

This is a faithful coordinate-local extension with
`K_i(x_i,dy_i)=nu(dy_i)`.  Theorem 2.1 gives the following exact warning.

### Corollary 3.1

If one conditional coordinate of `lambda` is not Dirac over the other
two, the corresponding coordinate of (3.4) is not measurable from the
other two lifted roles.  Adding independent Bernoulli randomizers cannot
turn a soft off-diagonal cluster into a hard Latin graph.

The conclusion concerns the actual limiting joining, not merely entropy:
even an arbitrarily large independent randomizer supplies no correlated
fine labels of the kind used in Theorem 1.2.

---

## 4. Approximate equivariant medial Latin operations from odd towers

The opposite proposal is to put a moving Latin operation directly on the
base system.  The following construction shows that finite-time
equivariance itself is never an obstruction.

For automorphisms `R_1,R_2` of a standard probability space write

```text
d_u(R_1,R_2)=mu{x:R_1x != R_2x},                         (4.1)
```

after choosing mod-zero representatives.  Only estimates invariant under
null modifications are used.

### Lemma 4.1 (odd periodic approximation)

Let `T` be aperiodic.  Given `M>=1` and `delta>0`, there are an odd integer
`H`, a standard probability space `(B,beta)`, a probability isomorphism

```text
theta:X -> B times Z/HZ,                                 (4.2)
```

and an automorphism

```text
P(b,i)=(b,i+1)                                           (4.3)

such that

```text
d_u(T^n,P^n)<delta             for every |n|<=M.          (4.4)
```

#### Proof

Choose an odd Rokhlin tower height `H` so large that its top and omitted
remainder have total measure below `delta/(2M+2)`.  Refine the base and
remainder, if needed, to identify the completed space with
`B times Z/HZ`, and close each tower column cyclically on its top level.
The resulting periodic `P` differs from `T` on a set of measure below
`delta/(2M+1)`.  A union bound along an orbit segment gives

```text
d_u(T^n,P^n)<=|n| d_u(T,P)<delta                         (4.5)
```

for `|n|<=M`; the inverse powers obey the same estimate.  Standard equal
height subdivision absorbs the small remainder without changing the
bound.  QED.

Assume now that `X` is atomless.  The base `B` may be taken atomless and
identified with a compact metrizable abelian Haar probability group
`(G,+)`.  On `G times Z/HZ` define

```text
Q((b,i),(c,j))=(b+c, 2i-j).                              (4.6)
```

Since `H` is odd, multiplication by `2` is a permutation of `Z/HZ`.

### Theorem 4.2 (finite-set approximate equivariant Latin operation)

Let `T` be aperiodic on a standard atomless probability space.  For every
finite `F subset Z` and every `epsilon>0`, there is a jointly measurable
operation `Q:X times X->X` such that:

```text
(a) every row and every column of Q is a measure-space isomorphism;
(b) Q is medial almost everywhere;
(c) mu^2{(x,y):Q(T^n x,T^n y)!=T^n Q(x,y)}<epsilon
    for every n in F.                                   (4.7)
```

#### Proof

Take `M=max_(n in F)|n|` and apply Lemma 4.1 with
`delta<epsilon/3`.  Transport (4.6) through `theta`.

For fixed `(b,i)`, addition by `b` and the map `j|->2i-j` are
measure-space bijections; for fixed `(c,j)`, addition by `c` and
`i|->2i-j` are bijections because `H` is odd.  This proves (a).
The operation is affine on the abelian group `G times Z/HZ`, with
commuting coefficient endomorphisms, so the medial identity

```text
Q(Q(x,y),Q(z,w))=Q(Q(x,z),Q(y,w))                        (4.8)
```

holds identically.

It is exactly equivariant for `P` because

```text
2(i+1)-(j+1)=2i-j+1.                                    (4.9)
```

For a fixed `n`, failure of the desired `T`-identity can occur only when
`T^n` and `P^n` differ at `x`, at `y`, or at `Q(x,y)`.  The three
variables have marginal `mu`, the last because `Q` is Latin.  Hence the
failure probability is at most

```text
3 d_u(T^n,P^n)<epsilon.                                 (4.10)
```

This proves (c).  QED.

For a nontrivial mixing transformation atomlessness and aperiodicity are
automatic, so Theorem 4.2 applies in the setting of the conjecture.

---

## 5. The moving operation preserves a physical graph row

For an `r`-tuple `n=(n_0,...,n_(r-1))`, denote its graph law by

```text
Delta_n=(x |->(T^(n_0)x,...,T^(n_(r-1))x))_*mu.          (5.1)
```

Let `Q` be a measured Latin operation and set

```text
E_n(Q)=max_i mu^2{
 Q(T^(n_i)x,T^(n_i)y)!=T^(n_i)Q(x,y)}.                  (5.2)
```

### Proposition 5.1 (approximate graph idempotence)

Coordinatewise application of `Q` to two independent `Delta_n` rows
satisfies

```text
|| (Q^r)_*(Delta_n times Delta_n)-Delta_n ||_TV
   <= r E_n(Q).                                         (5.3)
```

#### Proof

Take independent `x,y` with law `mu` and put `w=Q(x,y)`.  The Latin
property gives `w_*mu^2=mu`.  Couple the coordinatewise output

```text
(Q(T^(n_i)x,T^(n_i)y))_(i<r)                            (5.4)
```

with the physical row

```text
(T^(n_i)w)_(i<r).                                       (5.5)
```

The two vectors disagree with probability at most the union bound in
(5.3), while (5.5) has law `Delta_n`.  The coupling inequality proves the
claim.  QED.

### Corollary 5.2 (no weak-limit substitution for moving Latin tests)

Let `Delta_(n(m))->lambda` with pairwise separation, and choose by Theorem
4.2 a medial full Latin operation `Q_m` such that

```text
E_(n(m))(Q_m)->0.                                       (5.6)
```

Then

```text
(Q_m^r)_*(Delta_(n(m)) times Delta_(n(m)))->lambda.      (5.7)
```

Even if the action of `Q_m` on two independent samples from the **fixed**
limit `lambda` is made highly random by choices inside the Rokhlin bases,
one may not replace `Delta_(n(m))` by `lambda` in (5.7).  The test
functions containing `Q_m` move with `m`; ordinary weak convergence is
only uniform over a fixed finite family of tests.  Equation (5.7) is an
explicit witness of the moving graph support retained by those tests.

This is the same quantifier boundary as a proposed diagonal choice

```text
first choose Q_m from the m-th time tuple,
then invoke convergence of the m-th row on Q_m.          (5.8)
```

The order in (5.8) is invalid without a uniform mixing rate or a compact
preselected family of operations.  Theorem 4.2 supplies neither.

---

## 6. Exact dynamical boundary

The finite table theorem and the tower theorem solve different static
parts of a possible soft-to-hard argument:

```text
soft finite pairwise-independent table
    --Hilton--> correlated hard Latin dilation;           (6.1)

finite moving set of powers of T
    --odd tower--> approximately equivariant medial Latin operation. (6.2)
```

They do not compose into a graph-origin-preserving map.

1. In (6.1), the fine labels in the three roles are conditionally
   correlated.  A product lift of the original system supplies only local
   independent labels, which cannot harden by Theorem 2.1.
2. In (6.2), the operation depends on the moving time tuple.  Proposition
   5.1 shows that it reads and preserves the exact finite graph relation
   which disappears from every fixed rectangular test in the weak limit.
3. Asking for a fixed limiting operation would give exact equivariance.
   If its graph law were the homogeneous hard off-diagonal endpoint, the
   coordinatewise idempotence theorem of R-336 would force mediality.  In
   the mixing zero-entropy reduction the parastrophic compact-group
   theorem then excludes the nontrivial endpoint.
4. Asking an extension to manufacture the correlated Hilton labels while
   retaining a single off-diagonal origin is not a routine relative
   extension.  If the extension is relatively mixing of all orders, its
   fibre labels converge to the local product form (2.2); if it is not,
   the required higher fibre joining is precisely new multiple-mixing
   structure and must be proved rather than assumed.

Thus the strongest surviving lemma is the exact static finite Latin
dilation, together with an exact impossibility theorem for all faithful
local-channel realizations.  The unresolved arrow is a correlated,
fixed-arity, graph-origin-preserving dilation.  It is not supplied by
finite partitions, Bernoulli randomization, Rokhlin periodic
approximations, or weak compactness of the moving operations.

---

## 7. Quantifier audit

* All statements in Sections 1--3 concern exactly three roles; no
  induction to higher order is asserted.
* Theorem 4.2 treats signed powers by the uniform metric estimate for
  inverse powers.
* The finite set `F` is chosen before `Q`; Corollary 5.2 explicitly
  forbids using the resulting moving `Q_m` as a fixed weak-convergence
  test.
* Total-variation estimate (5.3) is uniform in measurable sets but depends
  on the chosen operation through `E_n(Q)`.
* Hilton's theorem is used only for rational finite tables.  No exact
  measurable inverse-limit Latin operation is inferred from its finite
  approximations.
* No static pairwise-independent Latin law is labelled an off-diagonal
  cluster without a separate construction.

## 8. Supplement: tensor powers and conditional stars

The companion audit `equivariant_soft_latin_dilation_r346.md` proves the
uniform maximal-correlation version of the local-channel obstruction for
all arities.  It also computes the exact one-anchor noisy-parity star: the
anchor cut tends to maximal correlation one while every remote cut stays
at `|rho|`.  Finally it records the sharp boundary that a product of stars
anchored at all roles makes every cut tend to one but still leaves one
nonproduct deleted-anchor face per role.  These results strengthen the
local no-go above without claiming that the abstract noisy-parity stress is
an off-diagonal cluster.
