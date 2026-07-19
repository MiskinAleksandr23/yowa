# R-350 — The mixed common-block graph arrow, strong support transport, and the residual cyclic-power constraint

## 0. Scope and conclusion

R-340 constructs, in the hard `r=3` endpoint, a nonmedial `A_5` law which
simultaneously has synchronized count collisions and genuine Fubini
proper-slab products.  It fails one precise property of an actual mixed
off-diagonal array: the mixed law must be a graph-cluster of its one-block
source under the diagonal action induced by the same fixed transformation.

This note writes that arrow as an equality of pushforwards and conditional
kernels and tests whether it forces a new finite identity.  There are four
exact conclusions.

1. The two nested orders are the two sides of one commuting finite graph
   square, but weak limits of the square need not commute.  Each order has
   its own rigorous graph-recursion equation on fixed tests.
2. If the hard row error is `epsilon_n`, every fixed common block and even
   the synchronized diagonal `m=n` inherits all of its line-support
   equations with error at most the number of cells times `epsilon_n`.
   More generally, every fixed finite product of translated relation
   defects converges strongly.  This is the complete finite support
   consequence of the graph arrow; it gives no conditional-kernel or
   same-point role identity.
3. Dirac conditional kernels at finite graph stages do not survive weak
   limits as a rigidity property.  On an atomless standard space,
   multi-graph joinings of arbitrary measure-preserving automorphisms are
   weakly dense in all finite self-joinings.  Moreover arbitrary prescribed
   diagonal and two Fubini limits can be stitched from such graph joinings.
   Hence neither graph determinism at each stage nor the mere existence of
   both nested limits excludes the R-340 `A_5` kernel.
4. The residual condition is genuinely narrower: all stage maps must be
   powers of **one fixed** `T`, and the common-block and outer graph maps
   commute before the limits.  The hard strong estimates control only the
   relation ideal and collapse to R-331/R-335.  Passing a general fixed
   cross-cell test through both orders, or proving compactness of the
   corresponding conditional kernels, remains an origin-sensitive
   statement of threefold-mixing strength.

Thus R-350 does not derive role alignment.  It isolates the exact arrow and
proves that every weakening which forgets the common cyclic generator has
an explicit graph-kernel counterstress.

---

## 1. The exact finite commuting square

Fix `r=3` and a marked row `p(m)=(p_0(m),p_1(m),p_2(m))`.  For a common
block of `d` axes put

```text
Delta_d={(c_0,c_1,c_2) in N^3:c_0+c_1+c_2=d},
q_c(m)=sum_(j=0)^2 c_j p_j(m).                       (1.1)
```

The common-block graph map is

```text
C_m:X->X^(Delta_d),
C_m(x)_c=T^(q_c(m))x.                                (1.2)
```

On `X^(Delta_d)` let

```text
S=T^(times Delta_d).                                 (1.3)
```

The outer-row graph map is

```text
G_n:X^(Delta_d)->(X^(Delta_d))^3,
G_n(z)=(S^(p_i(n))z)_(i=0)^2.                        (1.4)
```

Conversely, first form the ordinary row map

```text
R_n:X->X^3,
R_n(x)=(T^(p_i(n))x)_(i=0)^2,                        (1.5)
```

put `R=T times T times T` on `X^3`, and define

```text
H_m:X^3->(X^3)^(Delta_d),
H_m(y)_c=R^(q_c(m))y.                                (1.6)
```

After the canonical coordinate identification

```text
(X^(Delta_d))^3 = (X^3)^(Delta_d),                   (1.7)
```

one has the pointwise equality

```text
G_n o C_m = H_m o R_n                               (1.8)
```

for every `m,n`.  At cell `(c,i)`, both sides are
`T^(q_c(m)+p_i(n))x`.  This is the exact finite graph square; it uses only
commutativity of integer powers and is valid for signed times.

Assume, along ordinary subsequences already chosen, that

```text
(C_m)_*mu -> eta_d,
(R_n)_*mu -> lambda.                                 (1.9)
```

There are two mixed laws:

```text
eta^(right)
 =lim_n (G_n)_*eta_d
 =lim_n lim_m (G_n C_m)_*mu,                         (1.10)

eta^(left)
 =lim_m (H_m)_*lambda
 =lim_m lim_n (H_m R_n)_*mu.                         (1.11)
```

The equalities on the right are legitimate because for a fixed outer
stage the corresponding pushforward is continuous in the source measure.
Equation (1.8) does not imply `eta^(right)=eta^(left)`.

### Proposition 1.1 (fixed-test graph-recursion equations)

For every fixed bounded `F_0,F_1,F_2` on `X^(Delta_d)`,

```text
int prod_i F_i(z_i)deta^(right)
 =lim_n int prod_i F_i(S^(p_i(n))z)deta_d(z).        (1.12)
```

For every fixed bounded family `K_c` on `X^3`,

```text
int prod_c K_c(y_c)deta^(left)
 =lim_m int prod_c K_c(R^(q_c(m))y)dlambda(y).       (1.13)
```

No test in (1.12) may depend on `n`, and no test in (1.13) may depend on
`m`.  These are ordinary limits in their declared orders.

Equations (1.12)--(1.13), rather than an equality of the two output laws,
are the two genuine arrows supplied by the marked graph sequence.

### Conditional-kernel form

Disintegrate `eta^(right)` over its first two slabs:

```text
eta^(right)(dz_0,dz_1,dz_2)
 =eta^(right)_(01)(dz_0,dz_1)
   K^(right)(z_0,z_1;dz_2).                           (1.14)
```

At finite stage, the three slabs in `(G_n)_*eta_d` are deterministic
images of one source `z`; on the graph support, the conditional kernel is
a Dirac mass.  Equation (1.12) says only that the integrals of these Dirac
kernels against fixed tests converge.  It does not say that
`K^(right)` is Dirac, nor that the finite kernels converge pointwise or in
total variation.  The analogous statement holds for (1.13).

---

## 2. What hard support transports uniformly through the square

Let finite response maps `f_i:X->Q_i` satisfy a full-division relation
`mathcal R subset Q_0 times Q_1 times Q_2` along the row, with

```text
epsilon_n
 =mu{(f_i(T^(p_i(n))x))_i notin mathcal R}->0.       (2.1)
```

### Proposition 2.1 (uniform common-block support)

For every common-block stage `m`, every count cell `c in Delta_d`, and
every outer stage `n`, the failure probability of the outer relation at
the physical cell `(c,i)` is exactly `epsilon_n`:

```text
mu{(f_i(T^(q_c(m)+p_i(n))x))_i notin mathcal R}
 =epsilon_n.                                         (2.2)
```

Consequently all outer relations on the complete common block hold
simultaneously outside a set of measure at most

```text
|Delta_d| epsilon_n.                                 (2.3)
```

The estimates hold for arbitrary `m=m(n)`, in particular on the
synchronized diagonal `m=n`.

#### Proof

Translate the event in (2.1) by the common integer `q_c(m)` and use
`T`-invariance.  Sum the failure indicators over the fixed finite set
`Delta_d`.  QED.

For a unit-modulus hard relation, the same proof gives an `L2` identity at
each cell, and the telescoping product inequality gives, for a finite cell
set `E`,

```text
||product_(c in E) h_n(T^(q_c(m(n)))x)-1||_2
 <=|E| ||h_n-1||_2.                                  (2.4)
```

Thus every fixed element of the algebraic ideal generated by translated
line defects tends strongly to zero, uniformly in the common stage.

### Corollary 2.2 (support closure adds no kernel identity)

All finite hard-line, parastrophic, and count-simplex support consequences
of (1.8) are already consequences of (2.2)--(2.4).  They persist on both
nested limits and on every partial or full diagonal.  They do not compare
`K^(right)` with `K^(left)`, do not make either kernel Dirac, and do not
identify two role maps at one cell.

The nonmedial count-simplex and mixed laws of R-335/R-340 satisfy exactly
this complete support package.  Hence a successful use of (1.12) must test
a fixed cross-cell function outside the closed relation-defect ideal.

---

## 3. Weak density of finite graph kernels

The next theorem shows why finite-stage determinism is not, by itself, the
missing cross-cell property.

### Theorem 3.1 (multi-graph joinings are weakly dense)

Let `(Y,nu)` be an atomless standard probability space and let `k>=2`.
For every `k`-fold self-joining `theta` of `nu`, every finite measurable
partition `P` of `Y`, and every `delta>0`, there are invertible
measure-preserving maps `R_1,...,R_(k-1)` such that the graph joining

```text
theta_R=(Id,R_1,...,R_(k-1))_*nu                    (3.1)
```

has exactly the same `P^k` atom table as `theta`, after an arbitrarily
small preliminary refinement of `P`.  In particular graph joinings of
arbitrary automorphisms are weakly dense in all finite self-joinings.

#### Proof

It suffices to match one finite partition table.  By atomlessness, subdivide
each atom of `P` into pieces indexed by tuples
`a=(a_0,...,a_(k-1))`, with the piece inside the source atom `P_(a_0)`
having measure

```text
theta(P_(a_0) times ... times P_(a_(k-1))).          (3.2)
```

For each coordinate `j>=1`, independently subdivide every target atom
`P_b` into pieces indexed by tuples with `a_j=b`, using the same measures
(3.2).  The marginal condition on `theta` says that the required pieces
fill every source and target atom exactly.  Between the source piece
indexed by `a` and the coordinate-`j` target piece indexed by `a`, choose a
measure-space isomorphism.  Their union is an invertible pmp map `R_j`.

For `y` in the source piece `a`, the tuple
`(y,R_1y,...,R_(k-1)y)` lies in the rectangle indexed by `a`.  Hence its
partition table is (3.2).  Simultaneous refinement over a finite list of
tests and standard martingale approximation prove weak density.  QED.

The theorem applies in particular to the R-340 mixed `A_5` joining and its
non-Dirac conditional kernel.  It can be approximated on every fixed
finite test by Dirac graph kernels.  What Theorem 3.1 does not provide is
commutation of the `R_j`, representation as powers of one map, or
compatibility of the approximants at different stages.

### Proposition 3.2 (arbitrary two-order graph stitching)

Let `theta^+`, `theta^-`, and `theta^0` be three finite self-joinings of an
atomless standard space.  There is a two-index family of graph joinings
`Q_(m,n)` such that

```text
lim_m lim_n Q_(m,n)=theta^+,
lim_n lim_m Q_(m,n)=theta^-,
lim_m Q_(m,m)=theta^0.                               (3.3)
```

#### Proof

Choose graph-joining sequences `Q_j^+->theta^+`,
`Q_j^-->theta^-`, and `Q_j^0->theta^0` by Theorem 3.1.  Put

```text
Q_(m,n)=Q_m^+ if n>m,
         Q_n^- if m>n,
         Q_m^0 if m=n.                               (3.4)
```

For fixed `m`, the `n`-tail is the constant joining `Q_m^+`; the outer
`m`-limit is `theta^+`.  The reverse order and diagonal are identical.
QED.

Thus even the package

```text
every finite stage is a deterministic graph;
both Fubini limits exist;
the diagonal limit exists;                           (3.5)
```

imposes no relation among the three output kernels once the maps are
allowed to vary freely.  Proposition 3.2 is a probability-model stress,
not a graph array of powers of one `T`.

---

## 4. The residual one-generator compatibility

For the actual square (1.8), all maps are powers of one transformation.
Equivalently, the stage maps belong to one cyclic group and satisfy all
relations

```text
S^a S^b=S^(a+b)=S^b S^a                              (4.1)
```

before any limit.  Theorem 3.1 and Proposition 3.2 discard precisely this
constraint.

At the level of weak operator limits, (4.1) gives no automatic product
identity.  Multiplication of bounded operators is not jointly continuous
in the weak operator topology.  It becomes continuous if one factor
converges strongly or compactly, but the hard support estimate (2.4)
gives strong convergence only on the finite ideal generated by relation
defects.  R-331 proves that this ideal already collapses to the depth-zero
hard relation.  It does not contain arbitrary conditional-kernel tests.

The two nested arrows (1.12)--(1.13) therefore leave the following exact
problem.

```text
Find a fixed bounded cross-cell observable Phi, not reducible to a finite
sum/product of hard relation defects, for which the common cyclic origin
forces enough strong or compact convergence to pass the commuting square
(1.8) through both weak limits.                             (4.2)
```

If `Phi` is chosen to be the missing role-alignment or multiplicative-
domain test, (4.2) would exclude the R-340 `A_5` kernel.  No such strong
convergence follows from qualitative twofold mixing alone in this note.

There are two useful strength checks.

1. With `d=0`, equation (1.12) is exactly an ordinary threefold
   off-diagonal graph limit of the original mixing system.  A theorem
   excluding every hard full-division output from this arrow already
   settles the hard endpoint of the threefold-mixing problem.
2. Replacing the cyclic powers in (1.8) by arbitrary automorphisms reduces
   the problem to Theorem 3.1 and is false.  Replacing ordinary convergence
   by a diagonal/Fubini equality contradicts the Bernoulli kernel of R-340.

Hence (4.2) is genuinely origin-sensitive; it is neither a routine joining
disintegration nor a consequence of the set-partition operad.

---

## 5. Conditional-kernel audit of the R-340 stress

In the R-340 mixed law, the source common-block law is `S_d`.  Write its
complete role arrays as `A(X),B(X),C(X)`.  The output kernel is

```text
K_A5(X^0,X^1;dX^2)
 =K_d(A(X^0)B(X^1),dX^2),                            (5.1)
```

where `K_d(c,.)` chooses `d+1` independent Haar anchors and reconstructs
the triangular state with `C`-array `c`.  This kernel is:

* equivariant under simultaneous group translation of the appropriate
  role arrays;
* supported on every internal and external full-division equation;
* pairwise private, since every pair of complete slabs is product;
* non-Dirac, with exactly `|A_5|^(d+1)` points in every finite fiber;
* nonmedial.

Theorem 3.1 approximates (5.1) by Dirac graph kernels on every finite
partition.  The iid-time lift makes (5.1) shift-equivariant but its
Bernoulli source graph-clusters are product, so it fails (1.12).  This
locates the failure exactly at cyclic off-diagonal provenance, not at
measurability, invariance, equivariance, support, or finite graph
approximability.

---

## 6. Quantifier and circularity audit

1. Equations (1.8), (2.2), and (2.4) are finite-stage identities and allow
   arbitrary signed integers.
2. The limits in (1.10)--(1.13) are ordinary nested limits.  They are not
   exchanged or identified.
3. The tests in the graph-recursion equations are fixed before the
   corresponding outer limit.
4. The diagonal choice `m=n` is used only in the exact support estimate,
   where invariance makes the bound uniform.  No distributional diagonal
   conclusion is inferred.
5. The graph-density theorem uses arbitrary automorphisms and is explicitly
   not applied as if those maps were powers of the given `T`.
6. Dirac finite kernels are not claimed to converge pointwise.  Only their
   integrals on fixed partitions converge.
7. Proper pair marginals are never promoted to full independence.
8. The residual statement (4.2) is not called a proof.  For `d=0` it
   contains the hard threefold problem, which records its theorem strength.

---

## 7. Registry ledger

### Proposed mechanism

Use the exact finite commuting graph square and both nested graph-recursion
arrows to promote the combined common-block/Fubini hard law of R-340 to a
shared role rectangle or fixed multiplicative domain.

### Strongest rigorous lemmas

The pushforward diagram (1.8) and fixed-test arrows (1.12)--(1.13) are
exact.  Every fixed finite hard-support consequence propagates uniformly
through arbitrary common stages and synchronized diagonals
(Proposition 2.1).  Multi-graph joinings of arbitrary automorphisms are
weakly dense, and arbitrary diagonal/two-order limits can be stitched from
them (Theorem 3.1 and Proposition 3.2).

### Exact unresolved step

Exploit that all graph maps in (1.8) are commuting powers of one fixed
`T` to obtain strong/compact convergence on a fixed cross-cell test outside
the relation-defect ideal.  Neither hard support nor weak compactness gives
this.

### Strength classification

Finite support transport and arbitrary-graph approximation are strictly
weaker than the conjecture.  The residual cyclic-power lemma is already the
hard threefold-mixing endpoint when `d=0`; a proof at `d>=1` would need to
use genuinely additional common-block structure.

### Concrete tests

The R-340 `A_5` conditional kernel; its Bernoulli time lift; arbitrary
finite partition graph approximants; the half-graph two-order stitching;
and the uniform same-marked-row hard-defect estimate.

### Adversarial objections remaining

Arbitrary graph maps need not commute or belong to one cyclic action.
Weak limits do not preserve products of commuting maps.  The available
strong convergence is confined to a support ideal that the nonmedial
count-simplex stresses already satisfy.

**Status:** completed as the exact mixed graph-arrow and conditional-kernel
audit.  The arbitrary-graph route is blocked; reopen only with a new
cyclic-power invariant or a fixed cross-cell strong-convergence mechanism.
