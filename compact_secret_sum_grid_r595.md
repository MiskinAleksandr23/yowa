# R-595 — Compact-secret sum-grid compatibility and the asymmetric phase kernel

## 0. Verdict

Let `r=s+1>=3` be a least failed order.  Normalize one exponent to zero and
suppose

```text
p_0(m)=0,
lambda_m=Law_mu((T^(p_i(m))x)_(i<r)) ->lambda,
delta_m=min_(i!=j)|p_i(m)-p_j(m)| ->infinity.          (0.1)
```

Every proper role marginal of `lambda` is product.  Assume that its
diagonal system `(X^r,lambda,S=T^(times r))` has a nontrivial compact
metrizable factor

```text
kappa:(X^r,lambda,S)->(K,nu,R).                        (0.2)
```

By R-098, every centered function of this factor is orthogonal to every
proper complete-role block.  R-591 excludes its product-density and
ergodic rolewise-rank-one sectors.  The question here is whether the honest
one-`T` sum grid forces more.

It does force a useful, exact, but asymmetric compact-label law.
For the legal order `l->infinity` first and `m->infinity` second, sample at
the intermediate stage

```text
Y=(Y_0,...,Y_s)~lambda,
Z_ij=T^(p_i(m))Y_j.                                    (0.3)
```

After an outer subsequence, there are uniform limits `a_i` of
`R^(p_i(m))` in the compact closure of the `R`-action.  In the final grid
put

```text
Theta=kappa(row 0),
R_i^K=kappa(row i),
C_j^K=kappa(column j).                                 (0.4)
```

Then

```text
R_i^K=a_i Theta.                                       (0.5)
```

Every proper collection of the **complete columns** is independent, with
each column having law `lambda`, so every proper collection of `(C_j^K)`
is iid with law `nu`.  This does not say that the coordinates inside one
column are independent; each complete column has the possibly nonproduct law
`lambda`.  The joint kernel

```text
Q_Theta=Law((C_j^K)_(j<r) | Theta)                    (0.6)
```

is equivariant for `nu`-almost every `Theta`:

```text
Q_(R Theta)=(R^(times r))_*Q_Theta.                    (0.7)
```

This is the strongest unconditional compact-label compatibility.

For an ergodic finite or compact Kronecker factor, realize `K` as a compact
metrizable abelian group, `nu=m_K`, and `R theta=theta+alpha` with a dense
cyclic orbit.  Write `a_i theta=theta+b_i`.  Diagonal invariance upgrades
(0.6)--(0.7) to the exact normal form

```text
R_i^K=Theta+b_i,
C_j^K=Theta+D_j,
Theta~m_K independent of D=(D_j)_(j<r).                (0.8)
```

If `gamma_j in Khat`, proper-column independence is equivalent to

```text
hat(rho_D)(gamma_0,...,gamma_s)=0                     (0.9)
```

for every nontrivial tuple supported on a proper role set and satisfying
`product_j gamma_j=1`.  Tuples with nontrivial product are already killed
by the common Haar phase `Theta`; full-support balanced Fourier modes of
`D` are unrestricted.

For `K=Z/qZ`, `zeta=exp(2 pi i/q)`, the entire joint Fourier law is

```text
E zeta^[sum_i u_i R_i^K+sum_j n_j C_j^K]
 =1_(sum_i u_i+sum_j n_j=0)
    zeta^(sum_i u_i b_i) E zeta^(sum_j n_jD_j).       (0.10)
```

Thus compactness produces a common phase and a residual **shape secret**
`D`; it does not produce a rolewise character.  An arbitrary hard or noisy
additive coalition channel fits (0.8)--(0.10): take independent Haar
`D_0,...,D_(r-2)` and put

```text
D_(r-1)=E-sum_(j<r-1)D_j.                              (0.11)
```

Every proper `D`-marginal is product Haar.  If `q` divides `r`, then

```text
sum_j C_j^K=E,                                         (0.12)
```

so the full column labels retain any prescribed hard or noisy phase while
all proper columns remain independent.

The reverse ordered grid has the transposed asymmetry: columns are one
compact orbit and proper collections of rows are independent.  Finite-time
commutativity identifies an axis permutation with a change in the order of
limits; it does not identify the two limiting laws.  Indeed, equality even
at the compact-label level would immediately kill the factor: a pair of
row labels is supported on a translation graph over `K`, while the
corresponding proper pair of column labels has law `m_K tensor m_K`.
These agree only when `K` is trivial.

Equicontinuity does not supply this missing interchange.  It can be used
only after the inner limit, when a line actually has law `lambda` and
`kappa` is defined.  The factor map is merely `lambda`-almost surely
defined on a law singular to the product and to the finite graph supports.
It has no canonical value on `lambda_m`, and continuous or finite-tensor
approximants must be fixed before the graph stage is moved.  Reversing that
choice order is exactly the unsupported double-limit step.

The synchronized diagonal `m=l` gives a different exact fact: every finite
array is symmetric, and every row and column has law `lambda_m`, so every
diagonal cluster is transpose invariant with line law `lambda`.  What is
lost is the ordered proof that proper collections of complete columns are
independent.  Establishing that independence along `m=l` would require a
uniform moving-observable multiple-mixing statement; it is not a
consequence of least-order proper marginals.  Thus diagonal symmetry and
ordered-axis independence are presently available on different limits.

The period-two Hadamard and period-three clock secrets of R-591 show that
privacy plus a compact phase need not have any complete-process rolewise
rank-one character.  R-104 tensor-code grids and noisy parity show that
projective grid fillability and even pointwise interchange retain arbitrary
full-coalition modes.  A mixing Markov-clock centralizer sequence shows that
a compact phase may appear only in the limit of continuous spectra when
literal powers and fixed observables are dropped.  None is claimed to be a
counterexample with the full one-generator power provenance in (0.1).

The route therefore isolates a clean new sufficient statement rather than
proving it:

```text
compact-label Fubini theorem:
the two ordered limits have the same compact row/column label law.       (0.13)
```

Equation (0.13) would force `K` to be trivial before R-105 is needed.
Absent (0.13), a character relation among rows lives on complete rows with
nonproduct orbit coupling, while a hard relation among columns uses moving
complete-column secrets.  Neither is the fixed rolewise norm-one relation
required by R-105.

---

## 1. Setup, factor scope, and safe evaluation

Write

```text
Gamma_m x=(T^(p_0(m))x,...,T^(p_s(m))x).              (1.1)
```

The only uses of least-order minimality below are

```text
(pi_J)_*lambda=mu^J               for J proper,       (1.2)
```

and its consequence that proper complete-role process blocks are
independent.  No exponent is assumed positive or ordered.  The common
translation giving `p_0=0` is valid for arbitrary signed integer times.

A compact factor in (0.2) is understood as a standard measurable factor.
Choose a compact metric model on which `R` is an isometry; the closure

```text
A=closure{R^n:n in Z} subset Homeo(K)                  (1.3)
```

is a compact monothetic, hence abelian, group of isometries.  The factor
map `kappa` remains only a `lambda`-equivalence class.

This causes no problem after a line marginal is exactly `lambda`.  If a
sequence of grid laws has every relevant line marginal equal to `lambda`,
then bounded functions of `kappa` can be approximated in `L2(lambda)` by
finite rectangular functions.  The approximation error is uniform over
the grid sequence because the line marginal is fixed.  Telescoping products
of these approximants shows that joint laws of finitely many line labels
pass to the limit.

It would be invalid to use the same argument on a finite graph line with
law `lambda_m`.  An `L2(lambda)` approximation gives no error estimate in
`L2(lambda_m)`; the measures may be mutually singular.  This is the same
representative boundary quantified in R-591.

### 1.1 Ergodic versus nonergodic compact factors

The asymmetric theorem in Section 2 needs no ergodicity.  The group normal
form in Section 3 assumes the compact factor is ergodic.  Every ergodic
equicontinuous `Z`-system is a rotation on a compact monothetic homogeneous
space.  Since the acting closure is abelian, that space is a compact
abelian quotient and may be written as `(K,m_K,theta->theta+alpha)`.

For a nonergodic compact factor, (0.5)--(0.7) remain exact.  The Haar-plus-
shape form applies fiberwise over its invariant base, but conditioning on
that base need not preserve the proper product marginals or graph
provenance.  No componentwise conclusion is silently recombined.

---

## 2. The legal forward grid and its compact labels

For two stages put

```text
Z_ij^(m,l)=T^(p_i(m)+p_j(l))x,
eta_(m,l)=Law((Z_ij^(m,l))_(i,j<r)).                   (2.1)
```

First fix `m` and let `l->infinity`.  Grouping a rectangle by its `j`
index freezes every `m`-dependent observable.  The ordinary graph limit
gives the exact sampling law

```text
Y=(Y_0,...,Y_s)~lambda,
Z_ij=T^(p_i(m))Y_j.                                   (2.2)
```

Call its law `eta_m`.  Take a common outer subsequence such that

```text
eta_m ->eta,
R^(p_i(m))->a_i uniformly on K,       0<=i<=s.        (2.3)
```

The second convergence follows from compactness of (1.3), simultaneously
for the finitely many roles.  Since `p_0(m)=0`, `a_0=id`.

### Theorem 2.1 (asymmetric compact-label sum-grid law)

Under `eta`:

1. every complete row and every complete column has law `lambda`;
2. every proper collection of complete columns is independent, with joint
   law `lambda^J`;
3. with `Theta=kappa(row 0)` and `R_i^K=kappa(row i)`, equation (0.5)
   holds;
4. the column labels `C_j^K=kappa(column j)` have every proper marginal
   equal to `nu^J`;
5. the joint law `sigma=Law(Theta,C_0^K,...,C_s^K)` is invariant under
   `R^(times(r+1))`, and its conditional kernel satisfies (0.7)
   `nu`-almost everywhere.

#### Proof

Every row in (2.2) is

```text
row i=S^(p_i(m))Y,                                    (2.4)
```

so it has law `lambda` and

```text
kappa(row i)=R^(p_i(m))kappa(Y).                      (2.5)
```

The safe fixed-line approximation from Section 1 passes (2.5) through
(2.3), proving (0.5).

For a proper set `J` of columns, `(Y_j)_(j in J)` has law `mu^J` by
(1.2).  The columns in (2.2) are `(Gamma_mY_j)_(j in J)`, so their joint
law is exactly `lambda_m^J`.  Passing to (2.3) gives `lambda^J`.  Applying
`kappa` separately proves the proper label marginal statement.  This is
independence of distinct complete columns; no product assertion is made
inside a column.

Every `eta_m`, hence `eta`, is invariant when `T` is applied to every
cell.  Applying the equivariant line factor makes `sigma` invariant under
the simultaneous `R` action.  Uniqueness of disintegration gives (0.7)
for an appropriate version of the kernel.  QED.

### 2.1 The first representation identities

Let `phi in C(K)` be an `A`-eigenfunction, so for a character
`xi in Ahat`,

```text
phi(a theta)=xi(a)phi(theta),       a in A.            (2.6)
```

Then (0.5) gives the correctly typed scalar identity

```text
phi(R_i^K)=xi(a_i)phi(Theta).                          (2.7)
```

Every finite-dimensional `A`-invariant subspace of `C(K)` decomposes into
such scalar eigenspaces because `A` is compact abelian.  Thus every
observable row ratio supplied by the compact action is fixed.  This is a
compact-orbit identity, not a typed role identity: each `R_i^K` is a
function of all `r` cells in one complete row, and the row-label coupling
is maximally synchronized.  The proper-product hypothesis needed by R-105
holds on the opposite, column axis.

For a genuinely nonabelian coordinatization of `K`, the closure of the one
`Z`-action is still the abelian group `A`.  Decomposing the induced
finite-dimensional `A`-modules gives only identities of the form (2.7).
Thus Peter--Weyl supplies no extra noncommutative interchange identity; the
ergodic homogeneous-space quotient reduces to the scalar formulas of
Section 3.

---

## 3. Ergodic compact rotations: common phase plus shape secret

Assume now

```text
K compact metrizable abelian,
nu=m_K,
R theta=theta+alpha,
closure{n alpha:n in Z}=K.                             (3.1)
```

Write `a_i theta=theta+b_i`.  The measure `sigma` in Theorem 2.1 is
invariant under simultaneous translation by `alpha`; continuity of
pushforward on the compact label space makes it invariant under the closure,
that is, under every simultaneous translation by `t in K`.

Define

```text
D_j=C_j^K-Theta.                                      (3.2)
```

Under simultaneous translation, `D` is fixed and only `Theta` changes.
Therefore the law of `(Theta,D)` is invariant under every translation in
its first coordinate.  It has the unique form

```text
Law(Theta,D)=m_K tensor rho_D.                         (3.3)
```

This proves (0.8), including the independence assertion.

### Theorem 3.1 (Fourier classification of the shape law)

Let `gamma=(gamma_0,...,gamma_s) in Khat^r` and put
`Gamma=product_j gamma_j`.  Then

```text
E product_j gamma_j(C_j^K)
 =1_(Gamma=1) hat(rho_D)(gamma).                       (3.4)
```

The column-label vector has every proper marginal equal to `m_K^J` if and
only if

```text
hat(rho_D)(gamma)=0                                   (3.5)
```

for every nontrivial proper-support `gamma` with `Gamma=1`.

More generally, for row characters `chi_i` and column characters
`gamma_j`,

```text
E[product_i chi_i(R_i^K) product_j gamma_j(C_j^K)]
 =product_i chi_i(b_i)
  1_[(product_i chi_i)(product_j gamma_j)=1]
  hat(rho_D)(gamma).                                  (3.6)
```

#### Proof

Insert `R_i^K=Theta+b_i` and `C_j^K=Theta+D_j` from (0.8).  Independence
in (3.3) separates the `Theta` and `D` expectations.  Haar orthogonality
kills the first expectation unless the displayed product character is
trivial.  The proper-marginal equivalence follows because characters
determine probability measures on compact metrizable abelian groups.  QED.

The condition is deliberately weak.  It says nothing about full-support
balanced modes.  It also says nothing about any `D` mode whose product
character is nontrivial, because the common Haar phase already masks that
mode in `C`.

### 3.1 Finite cyclic form

For `K=Z/qZ`, normalize `R theta=theta+1`, let
`zeta=exp(2 pi i/q)`, and identify characters with residues.  Formula
(3.6) becomes (0.10), with every equality of coefficient sums read modulo
`q`.

An exact sharp family is obtained by taking independent Haar
`D_0,...,D_(r-2)`, an independent noise `E`, and (0.11).  Every proper
`D`-marginal is product: if the last role is omitted this is immediate; if
an input role is omitted, its unobserved Haar value one-time-pads the last
role.  Formula (3.4) then gives every proper `C`-marginal as product Haar.

When `q|r`, (0.12) follows.  At a hard endpoint `E=e` the complete column
labels satisfy a deterministic norm-one relation.  With non-Haar noise,
their full character has any prescribed coefficient

```text
rho=E zeta^E.                                         (3.7)
```

Neither case yields a fixed rolewise phase on the original source.

### 3.2 Ergodic-component ratios do not preserve the grid input

Every difference between any two row or column labels is invariant under
the simultaneous rotation.  In (0.8) these are generated by the fixed row
differences `b_i-b_k`, the column differences `D_j-D_k`, and the cross
differences `D_j-b_i`.  Hence on an ergodic component of the complete grid
law all finite-cyclic ratios

```text
gamma(L_u^K) conjugate(gamma(L_v^K)),                 (3.8)
```

where each `L` is a row or column, are constants.  In the normal form
(3.3), the component parameter is precisely the invariant shape `D` (up
to the harmless choice of parametrization), and all labels on one component
are fixed translates of one common phase.

If `lambda` is ergodic, extremality ensures that almost every ergodic grid
component still has every row and column marginal equal to `lambda`.
Likewise the iid open-corner marginal is retained when its diagonal product
action is ergodic, as it is for a mixing source.  These facts strengthen the
static componentwise projectivity but do not restore graph origin.

This does not create the input required by R-105.  Conditioning on `D`
turns the columns into one synchronized compact orbit and destroys their
proper product law; the latter is recovered only after averaging the shape
components with `rho_D`.  Moreover an ergodic component of the limiting
label law is not thereby an unweighted graph cluster of the original
transformation.  Componentwise constant ratios therefore cannot be
recombined into a rolewise character with literal one-generator
provenance.

---

## 4. Reverse order, projective grids, and the missing interchange

If `m->infinity` is taken first and `l->infinity` second, the identical
calculation with axes transposed gives a law `eta^rev` in which columns are
compact-orbit coupled and every proper collection of complete rows is
independent with law `lambda`.

At finite stages

```text
transpose_* eta_(m,l)=eta_(l,m).                      (4.1)
```

After iteration this says that transposition changes the order label of
the weak limits.  It does not say `eta=eta^rev`.

### Proposition 4.1 (label-level Fubini would kill the factor)

Suppose the forward compact row/column label law were invariant under
axis transposition.  Then `K` is trivial.

#### Proof

Choose two distinct indices, possible because `r>=3`.  By (0.8), the two
row labels have law

```text
(Theta+b_i,Theta+b_k)_*m_K,                            (4.2)
```

supported on a translation graph.  The corresponding two columns are a
proper subfamily and have law `m_K tensor m_K`.  A graph coupling of an
invertible translation equals the product coupling only when `m_K` is a
point mass.  QED.

Thus an interchange theorem only for compact label tests would already be
stronger than a rolewise factorization theorem: it eliminates the compact
factor directly.

### 4.1 Why equicontinuity does not exchange the limits

Equicontinuity supplies the uniform convergence in (2.3) only after the
inner limit has produced the actual `lambda`-state `Y`.  Before that limit,
a row has law `lambda_l`, and `kappa` has no canonical value there.

For a bounded character `chi o kappa`, choose a fixed finite rectangular
approximation in `L2(lambda)`.  One may then send the inner graph stage to
infinity and only afterwards use compactness in the outer stage.  Reversing
the limits would require one approximation to be uniform over the moving
singular laws `lambda_l`, or would evaluate a `lambda`-null representative
on their graph supports.  Neither follows from finite dimensionality,
equicontinuity, or Peter--Weyl theory.

Matrix coefficients of the compact rotation are almost periodic **on the
limiting joining system**.  The raw two-scale source correlations are not
matrix coefficients of that system until one weak limit has already been
taken.  Hence a WAP/double-limit theorem cannot be inserted earlier.

### 4.2 The synchronized diagonal `m=l`

There is a tempting symmetric route which must be kept separate.  At a
finite diagonal stage put

```text
Z_ij^(m,m)=T^(p_i(m)+p_j(m))x.                         (4.3)
```

Then `Z_ij^(m,m)=Z_ji^(m,m)` pointwise.  Also row `i` is
`Gamma_m(T^(p_i(m))x)`, so invariance of `mu` gives every row, and hence
every column, law `lambda_m`.  Consequently every weak diagonal cluster
`eta^diag` is transpose invariant, all its complete lines have law
`lambda`, and applying `kappa` to those limiting lines is safe.  In fact
row label `i` equals column label `i` under `eta^diag`.

The missing statement is

```text
proper collections of complete columns under eta^diag have law lambda^J.
                                                               (4.4)
```

The proof of Theorem 2.1 does not apply: it freezes `m`, takes the other
scale to infinity, and only then obtains independent base states `Y_j`.
Along `m=l`, all grouped observables move together, and a proper collection
of complete columns contains many source times with additive collisions.
Least-order mixing controls fixed proper role subtuples of one row, not
these moving blocks.

If (4.4) were proved and the compact labels retained the ordered orbit law,
transpose symmetry would place a translation-graph pair and a Haar-product
pair in the same label law; Proposition 4.1 would force `K` to be trivial.
But obtaining both inputs on this diagonal is exactly a uniform
moving-observable/Fubini theorem.  The diagonal route therefore supplies
symmetry without proper-axis independence, complementary to the ordered
route's independence without symmetry.

### 4.3 Ordered projective compatibility

R-104/R-226 give projectively consistent finite ordered sum grids by
taking one scale limit at a time.  Applying `kappa` to every axis line is
legal because each limiting line has law `lambda`.  This gives a
projectively compatible family of compact line labels **for each fixed
axis order**.  On the newly added outer axis, parallel labels are
translates `a_i` of one common phase, while the proper-slab recursion lies
on the inner independent axis.

Permuting axes also permutes the order of weak limits.  The output is an
order-indexed family, not one axis-exchangeable compact array.  Averaging
over orders loses the deterministic orbit identity and does not preserve
the nonlinear proper-slab statements.

---

## 5. Exact boundary with R-105

There are two tempting norm-one relations, neither of the required type.

1. From (0.5), for every character `chi`,

   ```text
   chi(R_i^K) conjugate(chi(R_k^K))
    =chi(b_i-b_k).                                     (5.1)
   ```

   These are functions of two complete rows.  The row coupling is one
   synchronized compact orbit, not a proper-product off-diagonal joining.

2. If a full-support Fourier coefficient of `D` has modulus one, the
   complete column labels obey a deterministic character relation.  Each
   column label is `kappa` applied to all `r` cells of a moving column.
   Finite source realizations are moving tensor approximants, not fixed
   role observables on `X`.

R-105 applies only after a literal relation

```text
product_i g_i(x_i)=constant                 lambda-a.s. (5.2)
```

has been obtained from fixed unit phases `g_i:X->T`.  Equivalently, one
needs a character of `kappa` to factor rolewise.  R-591 closes that case
and shows that finite product densities cannot help.  Equations
(0.8)--(0.10) do not manufacture (5.2); they merely move the high-rank
secret from line states to the residual shape law `D`.

---

## 6. Stress tests and objections

### 6.1 Period-two Hadamard secret

R-591 constructs, for every `M=2^k>1`, an ergodic proper-product joining
whose compact factor is a two-cycle and whose nonconstant eigencharacter
has a displayed Hadamard rank `M`.  The complete-process Walsh argument
proves that it has no alternative rolewise rank-one representative.

Theorem 2.1 would see only its clock label `Theta in Z/2Z`; it forgets the
Hadamard Schmidt sectors.  Therefore no inference from the common-phase
normal form to a rolewise character is valid.  This model is an abstract
joining stress, not a claimed power cluster or a proof that its full state
law admits the R-099 grid.

### 6.2 Period-three secret

The period-three Bernoulli-times-cycle model in R-591 has eigencharacters
`omega^Theta` and `omega^(2Theta)` and a rank-three rectangular
representative, but neither character factors rolewise on the complete
processes.  It stresses the same implication without powers-of-two rank.
The cyclic checker below uses `q=r=3`, where a hard shape law satisfies

```text
C_0+C_1+C_2=0                                         (6.1)
```

with every proper `C`-marginal product Haar, exactly the unrestricted
full balanced mode in (3.5).

The R-591 line law itself has an exact full `3 by 3` completion.  Let
`w=(1,1,-1)`, let `w_t=w_(Theta+t)` for one common uniform
`Theta in Z/3Z`, and let `a,b,c,d` be iid fair sign processes independent
of `Theta`.  With multiplication and division interpreted pointwise, put

```text
[ a          b          w/(ab) ]
[ c          d          w/(cd) ]
[ w/(ac)     w/(bd)     w abcd ].                     (6.2)
```

The product of every row and every column is the same clock process `w`.
In each line the first two displayed processes are iid fair and independent
of `Theta`, and the third is their unique clock completion.  Thus every
line has exactly the period-three R-591 law, the upper-left `2 by 2` corner
is iid, and every line secret is the same `omega^Theta`.  R-591 Proposition
4.2 nevertheless excludes a complete-process rolewise rank-one
representative for both nontrivial clock characters.

This is a sharp static-projectivity objection, not an ordered-Theorem-2.1
model: two complete lines share `Theta` and are not independent.  It shows
that a common two-direction compact label plus an iid open corner still
does not imply rolewise descent.

There is also an explicit full-grid stress over `Z/3Z`.  Choose a uniform
`2 by 2` core `(a,b;c,d)` and complete it to

```text
[ a       b       -a-b     ]
[ c       d       -c-d     ]
[ -a-c    -b-d     a+b+c+d ].                         (6.3)
```

Every row and column is uniform on the zero-sum plane, every proper pair of
complete rows or columns is independent, and transposition preserves the
grid law.  The diagonal rotation by one has period three because three
times the common shift vanishes.  Thus even a symmetric, pointwise
interchangeable finite grid can retain a period-three full-line compact
mode.  This is an algebraic/R-104-type fillability stress, not a claimed
one-`T` power cluster and not the high-rank R-591 example.

### 6.3 R-104 tensor-code grids

R-104 gives one projectively consistent family with iid interiors, the
same noisy-parity law on every axis line, and pointwise interchange at all
depths.  Its tensor-code boundary keeps a full-coalition mode.  Thus finite
or projective grid fillability, even stronger than the ordered laws used
here, cannot by itself kill the shape secret.

The R-104 process lift has no periodic Kronecker clock, and its abstract
axes are not powers of one fixed mixing generator.  It is a stress of the
grid implication, not a counterexample satisfying every hypothesis of
R-595.

### 6.4 Hard and noisy additive parity

Construction (0.11) realizes the full label classification itself.  Hard
`E` gives a deterministic top relation; non-Haar `E` gives any soft root
coefficient.  Proper roles remain exactly Haar.  Hence neither positivity,
finite alphabet, nor a noise gap promotes (0.9) to vanishing of the full
balanced spectrum.

### 6.5 Mixing Markov clocks and centralizer graphs

The R-591 Markov clock on `Z/qZ` has correlation

```text
[(1-epsilon_m)zeta]^n                                  (6.4)
```

and continuous spectrum for every `epsilon_m>0`, while its laws converge
to the periodic phase as `epsilon_m->0`.  All clocks can live in one fixed
countable-product mixing source.  Adding a clock track to an iid Haar track
gives commuting centralizer graph maps whose limits have the compact label.

These maps are not powers of the one fixed generator acting on fixed
observables.  The model shows exactly why compactness of the limiting phase
does not supply a uniform finite-stage representative or mixing rate.

### 6.6 Typed and nonabelian grid fillings

R-105 constructs row--column completions for independent role tracks and
even for nonmedial finite quasigroups.  They satisfy every line law and the
iid-corner condition while row and column roles read different tracks in
one cell.  Thus abstract grid fillability does not align codings.

A nonabelian compact target gives no shortcut.  The closure of one
equicontinuous `Z`-action is abelian, and an ordered nonabelian product law
would be additional rolewise data not contained in the Kronecker factor.
R-105's nonabelian Pinsker localization applies only after that ordered
rolewise relation has independently been produced.

---

## 7. Quantifier and provenance audit

1. `p_0=0` is obtained by a common translation.  All remaining powers may
   be positive or negative; compact limits use the whole group `A`.
2. Least-order minimality is used only for proper complete-role products.
   It is not promoted to mixing of the diagonal joining.
3. The inner scale is sent to infinity with every outer observable fixed.
   Only after (2.2) exists are compactness and equicontinuity used.
4. `kappa` is evaluated only on lines whose marginal is exactly `lambda`.
   No `lambda`-almost-sure representative is inserted into a finite graph
   support.
5. Proper columns iid `lambda` means independence between distinct complete
   column vectors.  It says nothing about independence among the `r` cells
   within one column.
6. The reverse grid is a separate ordered limit.  Finite commutativity
   transposes the order label; it does not prove Fubini interchange.
7. On the synchronized diagonal `m=l`, transpose symmetry and limiting
   line law `lambda` are exact, but proper collections of complete lines
   are not known to be independent.
8. Uniform convergence of compact powers is used for finitely many fixed
   roles after a subsequence.  It supplies no uniform mixing estimate in a
   moving tensor approximant.
9. The group/Haar normal form assumes an ergodic compact factor.  Invariant
   component conditioning can freeze ratios, but it need not preserve
   proper-axis independence or graph provenance.
10. Full-support balanced modes of `D` are deliberately retained.  No
   proper-to-full Fourier inference is made.
11. R-105 is invoked only if a fixed original-role factorization (5.2) is
    separately proved.
12. Higher grids are projectively compatible within each nested order, not
    axis exchangeable across different orders.
13. The Hadamard, period-three, R-104, noisy-parity, and centralizer-clock
    models are scope-specific stresses.  None is called a counterexample to
    the original multiple-mixing problem.

---

## 8. Strongest lemma, exact gap, and strength

The strongest new lemma is Theorem 2.1 together with the Haar-shape
classification Theorem 3.1:

```text
legal one-T ordered grid + compact diagonal factor
 => common compact row phase + equivariant proper-product column kernel
 => (ergodic case) independent residual shape D with only balanced
    proper Fourier modes forced to vanish.                         (8.1)
```

This is strictly stronger than merely applying R-098 to each line, because
it records their joint row/column coupling and all mixed character moments
in (3.6).  It is strictly weaker than a rolewise character or a medial
operation.

There are two exact surviving targets.

### Target A: compact-label Fubini

Prove that the forward and reverse ordered grids agree after applying
`kappa` to every row and column.  Proposition 4.1 would make every compact
factor trivial.  This asks for uniform control of a singular moving factor
representative and is therefore theorem-strength.

### Target B: rolewise character descent

Prove that some nontrivial character of `kappa` has a fixed rolewise
factorization (5.2).  R-591 and R-105 then exclude it.  The shape laws
(0.11) and the high-rank R-591 models show that privacy, compactness, finite
rank, and grid fillability do not imply this abstractly.

No order reduction is proved.  The report converts the compact branch into
an exact asymmetric phase-kernel classification and identifies label-level
Fubini as a sufficient one-generator statement stronger than the original
rank-one target.

---

## 9. Registry summary

**Mechanism.**  Push the R-098 compact full-coalition factor through the
honest R-099 ordered sum grid, using equicontinuity only after the inner
graph limit.

**Strongest lemma.**  The forward grid has compact row labels
`R_i^K=a_iTheta`, proper-independent complete columns, and an equivariant
kernel from `Theta` to their labels.  For an ergodic compact rotation this
is exactly `C_j^K=Theta+D_j` with `Theta` Haar independent of `D`; only
balanced proper Fourier modes of `D` vanish.

**First gap.**  The reverse ordered grid has the transposed asymmetry, but
the two laws cannot be interchanged.  Equality only on compact labels would
already force the factor to be trivial.  The synchronized diagonal has
exact transpose symmetry and line law `lambda`, but lacks the ordered
proper-axis independence needed to invoke that contradiction.

**R-105 boundary.**  Row character ratios live on synchronized complete
rows; column hard relations live on moving complete-column secrets.  A
fixed original-role character factorization is still missing.

**Tests and objections.**  Period-two Hadamard and period-three clock
secrets; hard/noisy additive parity; R-104 tensor-code projective grids;
typed/nonmedial grid fillings; mixing Markov clocks and centralizer graphs;
signed times, arbitrary least order, singular representatives, and the two
orders of limits.

**Files.**  This report is `compact_secret_sum_grid_r595.md`; finite cyclic
kernel, Fourier, grid-asymmetry, Hadamard, period-three, tensor-code, and
Markov-clock identities are checked by
`verify_r595_compact_secret_sum_grid.py`.

**Status.**  Completed with an exact compact-label kernel theorem and a
sharp Fubini/rank-one boundary.  The singular high-rank compact branch is
not eliminated.
