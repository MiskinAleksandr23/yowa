# R-081: simultaneous Boolean-cube compression and scattering leakage

## 0. Outcome

Let `r>=3` be a least failed mixing order and use the homogeneous sign
normal form of R-056.  Put `s=r-1`.  Besides the full remote coalition, a
bad row contains the `2^s-2` nonempty proper coalition products

```text
z_(E,m)=product_(j in E) U^(n_j(m))G,
emptyset != E proper_subset R={1,...,s}.
```

They can all be thinned **simultaneously**, rather than one complementary
pair at a time.  If

```text
q_m=z_(R,m) -> p weak-star in L^infinity,
tau(f)=int f dmu,                 lambda(f)=int fp dmu,
```

and `J e_E=e_(E^c)`, then for every prescribed countable unital star
algebra of multipliers there is one isometry

```text
V:l^2(N) tensor C^(2^s-2) -> L^2(X)
```

such that, modulo trace class,

```text
V* M_f V = I tensor D(f),
D(f)=tau(f)I+lambda(f)J.                                (0.1)
```

Every split `E|E^c` is one two-by-two corner of this single formula.  The
joint formula does not add a hidden positivity inequality: with
`P_+=(I+J)/2` and `P_-=(I-J)/2`,

```text
D(f)=(tau(f)+lambda(f))P_+ +(tau(f)-lambda(f))P_-,      (0.2)
```

so its two scalar states are integration against `(1+p)mu` and `(1-p)mu`.

For the anchored sign, `tau(G)=0` and `lambda(G)=rho!=0`, hence

```text
D(G)=rho J,
D(G^2)-D(G)^2=(1-rho^2)I.                              (0.3)
```

When `0<|rho|<1`, the missing mass has a type-correct Halmos scattering
dilation.  In the Calkin algebra, on the original channel and its leakage
channel, multiplication by `G` has the selfadjoint unitary matrix

```text
[[rho J, sqrt(1-rho^2) I],
 [sqrt(1-rho^2) I, -rho J]].                            (0.4)
```

When `|rho|=1`, the full remote product converges strongly to `rho G`, and
after thinning

```text
M_G V-rho VJ
```

is trace class.  Thus the maximal case lies in the multiplicative domain;
it is not killed by it.

Exact subset multiplication gives the regular Boolean action only before
the two boundary vertices `emptyset,R` are removed.  On the interior cube,
every proper toggle has a two-dimensional kernel and cokernel per row.
After infinitely many rows this is noncompact, non-Fredholm boundary
leakage.  Koopman conjugacy gives additional scalar compression formulas,
but compression is not multiplicative or covariant.

Finally, there is an exact infinite noisy-hyperstar probability model which
realizes (0.1), all subset identities, all complementary splittings, and
the entire leakage matrix for arbitrary admissible `p`.  It is deliberately
**not** a stationary realization by powers of one observable.  In
particular, the perfect-star endpoint is not a counterexample to the
multiple-mixing problem.  The sole surviving issue is an identity using
simultaneous stationary one-orbit provenance which is absent from this
model.

## 1. Least-order homogeneous setup

Let `U f=f o T`.  After the standard least-order reduction, R-056 permits
us to work on a fixed mixing extension with one centered real sign

```text
G^2=1,                    int G dmu=0,                  (1.1)
```

and, after a common time translation,

```text
n_0(m)=0,
min_(0<=i<j<=s)|n_i(m)-n_j(m)| -> infinity,
int product_(j=0)^s U^(n_j(m))G dmu ->rho!=0.           (1.2)
```

The extension retains every mixing order below `r`.  No ordering or sign
condition is imposed on the integers in (1.2).

For `E subset R={1,...,s}`, set

```text
z_(E,m)=product_(j in E)U^(n_j(m))G,
q_m=z_(R,m).                                            (1.3)
```

Since the underlying probability space is standard, the weak-star unit
ball of `L^infinity` is metrizable on bounded sets.  Pass to a subsequence
such that

```text
q_m ->p weak-star,              |p|<=1.                 (1.4)
```

Mixing of order `s=r-1` and (1.2) give

```text
int p=0,                   int Gp=rho.                  (1.5)
```

### Lemma 1.1 (every interior coalition is weakly null)

If `emptyset!=E proper_subset R`, then

```text
z_(E,m) ->0 weakly in L^2(mu).                          (1.6)
```

**Proof.**  Test against fixed bounded `h`.  The test at time zero and the
`|E|` remote roles form `|E|+1<=s=r-1` separated clusters.  Lower-order
mixing factors the correlation, and the centered remote factors make it
zero.  Bounded tests are dense in `L^2` and the `z_(E,m)` are signs.  QED.

Let

```text
I={E:emptyset!=E proper_subset R},       d=|I|=2^s-2,
J e_E=e_(E^c) on C^I.                                  (1.7)
```

The complement map is a fixed-point-free involution, so `J=J*=J^(-1)`.

### Lemma 1.2 (the full same-row matrix)

For every fixed `f in L^infinity`,

```text
int f z_(E,m)z_(F,m) dmu
 -> tau(f)1_(E=F)+lambda(f)1_(F=E^c),                  (1.8)
```

where `tau(f)=int f` and `lambda(f)=int fp`.

**Proof.**  Since the variables are signs,

```text
z_(E,m)z_(F,m)=z_(E triangle F,m).                     (1.9)
```

If `E=F`, (1.8) is exact.  If `F=E^c`, (1.9) is `q_m`
and (1.4) applies.  In every other case `E triangle F` is a nonempty
proper subset of `R`, so Lemma 1.1, with the fixed test `f`, gives zero.
QED.

Thus the Boolean-cube matrix is forced, not guessed.

## 2. One joint trace-class gliding hump

### Theorem 2.1 (simultaneous Boolean-cube compression)

Let `A_0` be any countable unital star algebra in `L^infinity(X)`.  There
is a subsequence of (1.2) and an isometry

```text
V:l^2(N) tensor C^I ->L^2(X)                           (2.1)
```

such that for every `f in A_0`,

```text
V*M_fV-I tensor (tau(f)I+lambda(f)J) in S_1.           (2.2)
```

The same selection may satisfy any prescribed finite-stage separation
requirements and, simultaneously for every fixed `k in Z`,

```text
V*U^kV-I tensor C_k in S_1,
C_k e_E=c(k)^|E| e_E,
c(k)=int G U^kG dmu.                                   (2.3)
```

**Proof.**  First define the raw synthesis map on basis vectors by

```text
X(e_m tensor e_E)=z_(E,m).                             (2.4)
```

At recursive stage `N`, only finitely many old rows, subsets, multipliers,
and integers `|k|<=N` are present.  Lemma 1.1 makes all old-new and
new-old coefficients tend to zero.  Lemma 1.2 gives the new diagonal
block.  Choose the new original index so that every required error is
bounded by a geometrically summable number depending on all its indices.
The sum of the absolute values of all matrix errors is then finite.  Such a
matrix is trace class, being the absolutely convergent sum of its matrix
units.  Starting sufficiently far out and decreasing the tolerances also
gives

```text
X*X-I in S_1,                 ||X*X-I||<1/2.            (2.5)
```

For (2.3), at one row lower-order mixing groups the two copies around each
remote role.  If `E=F`, it yields `c(k)^|E|`; if `E!=F`, a singleton role
block has mean zero.  There are at most `s` remote blocks, so only orders
at most `r-1` are used.  Off-diagonal rows are handled by the same finite
recursive tests.

Set

```text
V=X(X*X)^(-1/2).                                       (2.6)
```

Functional calculus gives `(X*X)^(-1/2)-I in S_1`, and the ideal property
proves (2.2)--(2.3).  QED.

The theorem concerns one countable multiplier algebra, not all of a
nonatomic `L^infinity` simultaneously.  It extends in uniform norm to
`C*(A_0)`.  A countable generating Boolean algebra is enough to include all
fixed observables ever used in a proposed argument, but it gives no uniform
control of row-dependent multipliers.

## 3. Positivity, multiplicative domain, and every split

Let `pi` be the Calkin quotient.  Formula (2.2) gives a unital completely
positive symbol map

```text
D(f)=tau(f)I+lambda(f)J.                               (3.1)
```

With `P_+/-=(I+/-J)/2`,

```text
D(f)=phi_+(f)P_+ +phi_-(f)P_-,
phi_+(f)=int f(1+p)dmu,
phi_-(f)=int f(1-p)dmu.                                (3.2)
```

Both `phi_+` and `phi_-` are states because `|p|<=1` and `int p=0`.
Consequently complete positivity of the whole `d`-channel matrix is
equivalent to the already visible two-corner inequalities.  In particular,
for `f>=0`,

```text
|lambda(f)|<=tau(f).                                   (3.3)
```

There is no determinant inequality coupling different complementary pairs:
they are merely repeated copies of the two states in (3.2).

For real `f`, the Calkin leakage is

```text
D(f^2)-D(f)^2
 =[phi_+(f^2)-phi_+(f)^2]P_+
  +[phi_-(f^2)-phi_-(f)^2]P_-.                        (3.4)
```

Thus `f` is in the multiplicative domain exactly when it is constant
`(1+p)mu`-almost everywhere and constant `(1-p)mu`-almost everywhere
(the two constants may differ on disjoint supports).

For the anchored sign,

```text
D(G)=rho J,             D(G^2)-D(G)^2=(1-rho^2)I.      (3.5)
```

Every pair `E,E^c` gives the same corner

```text
[[tau(f),lambda(f)],
 [lambda(f),tau(f)]].                                  (3.6)
```

Using all splittings simultaneously therefore supplies multiplicity, not a
new inequality.

## 4. The exact leakage dilation

Write `P=VV*` and `A=V*M_GV`.  Then

```text
L=(I-P)M_GV,
L*L=I-A*A=(1-rho^2)I modulo compact operators.         (4.1)
```

Suppose `0<|rho|<1` and put `a=1-rho^2`.  Discarding a finite-dimensional
kernel if necessary and taking the polar normalization of `L` gives an
isometry `W` in the Calkin category, with range orthogonal to that of `V`.
The identities `M_G=M_G*=M_G^(-1)` and (4.1) then give, relative to
`V direct_sum W`,

```text
[M_G]=[[rho J,sqrt(a)I],
       [sqrt(a)I,-rho J]].                              (4.2)
```

The right side squares to the identity.  Hence the missing mass in (3.5)
is a legitimate complementary scattering channel, not an index defect.
The compression `A` is a compact perturbation of the invertible operator
`rho J`, so its Fredholm index is zero.  Its Calkin `K_1` class is zero as
well: it has an invertible lift of index zero.  The `J` eigenspace
projections likewise produce no `K`-theoretic obstruction.

### The maximal endpoint

If `|rho|=1`, Cauchy equality in (1.5) and `|p|<=1` imply

```text
p=rho G almost everywhere.                             (4.3)
```

More directly,

```text
||q_m-rho G||_2^2=2-2rho int Gq_m ->0.                 (4.4)
```

Since multiplication by every `z_(E,m)` is isometric,

```text
||M_Gz_(E,m)-rho z_(E^c,m)||_2 ->0.                    (4.5)
```

Thin so that the column norms in (4.5) are summable.  After the Gram
normalization this proves

```text
M_GV-rho VJ in S_1.                                    (4.6)
```

Thus maximal defect makes the channel essentially reducing; it does not
contradict sign involutivity.

An exact stationary parity equation for one fixed finite shape would give
a finite-state affine recurrence and hence cannot support a fair mixing
process.  Equation (4.4), however, gives only approximate equations for
shapes whose diameters grow.  If a Laurent/translated certificate uses
`L_m` copies, the telescoping error is at best `L_m||q_m-rho G||_2`.
Qualitative convergence gives no bound on this product.  Replacing the
unbounded certificate by a bounded one would be precisely the missing
order-reduction mechanism; no such bound follows from (4.4).

## 5. Exact Boolean multiplication and boundary leakage

On the full finite cube let

```text
L_D e_E=e_(E triangle D),          E,D subset R.        (5.1)
```

The `L_D` are commuting sign unitaries and `L_D L_F=L_(D triangle F)`.
Let `P_I` remove the two vertices `emptyset,R`.  The interior toggles are

```text
A_D=P_I L_D P_I.                                       (5.2)
```

For `D in I`,

```text
ker A_D=span{e_D,e_(D^c)},
coker A_D=span{e_D,e_(D^c)}.                           (5.3)
```

The remaining vertices are permuted bijectively.  Replication over
`l^2(N)` makes the kernel and cokernel infinite-dimensional, so these
operators are not Fredholm and their boundary defect is not compact.  The
full toggle has no boundary:

```text
A_R=J.                                                 (5.4)
```

Complementation commutes with every `A_D`, but products of the `A_D` need
not obey the Boolean group law because an intermediate path may hit one of
the deleted vertices.  The discrepancy is a fixed nonzero finite matrix
on every row, hence remains noncompact after replication.

At the literal row level,

```text
M_(z_(D,m))z_(E,m)=z_(D triangle E,m).                 (5.5)
```

This does not define one fixed multiplier on all rows: the multiplier in
(5.5) depends on `m`.  Boundary outputs are the repeated constant vector
`1` and the full coalitions `q_m`; the synthesis map of repeated constants
is not even bounded on `l^2`.  Treating the family in (5.5) as a single
bounded multiplication operator is therefore a type error.  All possible
orders of singleton toggles merely redistribute this same boundary
leakage.

## 6. What one Koopman generator actually adds

The signs satisfy the exact identity

```text
M_(U^kG)=U^k M_G U^(-k).                               (6.1)
```

Theorem 2.1 records the genuine fixed-`k` consequence

```text
[V*U^kV]=C_k=diag_(E in I)c(k)^|E|,                    (6.2)
```

where `c(k)->0` by twofold mixing.  Also

```text
[V*M_(U^kG)V]=rho_kJ,
rho_k=int (U^kG)p dmu ->0.                             (6.3)
```

The last limit again uses twofold mixing, since `p` is centered.

It is invalid to compress (6.1) multiplicatively.  Inserting
`P=VV*` around the three factors gives one main term and three leakage
terms.  The main term has symbol

```text
C_k (rho J) C_(-k)=rho c(k)^s J,                       (6.4)
```

whereas the left side has symbol `rho_kJ`.  The difference is exactly
carried by the terms containing `I-P`.  Neither tends to a nonzero limit as
`|k|->infinity`, and there is no reason for equality at fixed `k`.

Trying to include all translated cyclic subspaces in `V` does not remove
the issue.  A translation depending on two selected rows can align their
moving sites, so the required orthogonality is not uniform over all
translations.  Fixed windows can be added by the recursion, but an
unbounded window restores the moving-certificate problem.

## 7. Finite and infinite exact scattering adversaries

These are probability/operator tests, not dynamical counterexamples.

### 7.1 One finite noisy-parity row

Let `(A,X_1,...,X_s)` have law

```text
P(a,x_1,...,x_s)=2^(-(s+1))(1+rho a product_j x_j).     (7.1)
```

Every proper marginal is product.  On the remote Walsh space,

```text
E[A|X_1,...,X_s]=rho product_jX_j.                     (7.2)
```

Hence compression of multiplication by `A` is exactly `rho L_R`.
Remote coordinate multiplication gives all commuting toggles `L_D`.
Restricting to the interior Walsh characters gives exactly `rho J`, every
partial toggle (5.2), and the leakage (4.2).  This realizes all finite
subset, positivity, commutation, and scattering identities for every
`|rho|<=1`.

### 7.2 An infinite common-base hyperstar for arbitrary `p`

Let `(B,beta)` be a standard probability space, let `p in L^infinity(B)`
be real with `|p|<=1` and `int p=0`, and let `G` be a fair sign on `B` with
`int Gp=rho`.  Conditional on `b`, take independent signs `Q_m` with

```text
E[Q_m|b]=p(b),                                          (7.3)
```

and independent fair signs `Y_(m,1),...,Y_(m,s-1)`.  Put

```text
X_(m,j)=Y_(m,j)                              (j<s),
X_(m,s)=Q_m product_(j<s)Y_(m,j).                       (7.4)
```

Then the full petal product is `q_m=Q_m`, while every proper petal Walsh
character has conditional mean zero.  For

```text
z_(E,m)=product_(j in E)X_(m,j),        E in I,         (7.5)
```

the entire family is orthonormal and, for every `f in L^infinity(B)`,

```text
<z_(E,m),M_f z_(F,n)>
 =1_(m=n)[tau(f)1_(E=F)+lambda(f)1_(F=E^c)].            (7.6)
```

Thus (0.1) holds **exactly**, for the whole base multiplier algebra and all
rows at once.  The relations (5.5) are literal multiplication identities.
Moreover `Q_m-p` are mutually orthogonal conditionally centered vectors,
so

```text
q_m ->p weakly in L^2.                                 (7.7)
```

For `p=rho G`, write `Q_m=G N_m` with independent biased noises of mean
`rho`; this is the noisy hyperstar of R-080.  At `|rho|=1`, `Q_m=rho G`
and (4.6) is exact.  For `0<|rho|<1`, the orthogonal conditional noise gives
exactly the leakage channel (4.2).

The construction has a distinguished common base and petal types.  There
is no translation-invariant law asserted on integer sites with

```text
X_(m,j)=U^(n_j(m))G
```

for one fixed Koopman generator.  In particular, even the perfect model is
not a counterexample to Rokhlin's conjecture.  One can replicate the whole
package over `t in Z` and let a Bernoulli shift move `t`; this realizes all
fixed translations of the package and (6.1) for the base signs, but the
petal roles remain typed rather than powers of the same observable.  This
pinpoints, rather than removes, the stationary one-orbit condition.

## 8. Quantifier, indicator, and circularity audit

1. **All orders.**  The construction is valid for every `r>=3`, with
   `s=r-1`.  For `r=3`, `I` has two elements and the theorem reduces to the
   two-channel R-078 corner.  For higher `r`, all `2^s-2` coalitions are
   handled jointly.
2. **Signed arbitrary tuples.**  Only pairwise differences occur.  The
   common normalization `n_i-n_0` is valid for negative times because `T`
   is invertible.  No arithmetic progression or positive cone is used.
3. **Ordinary convergence.**  Every thinning retains an ordinary nonzero
   bad subsequence.  Trace-class selection uses finitely many fixed tests at
   each stage, not Cesaro convergence or a density-one set.
4. **Fixed versus moving multipliers.**  Formula (2.2) is simultaneous on a
   prescribed countable fixed algebra.  The row multipliers in (5.5) are
   not inserted into twofold mixing or into (2.2).
5. **Indicators.**  Failure for measurable sets expands, after centering,
   into a nonzero full `r`-fold centered correlation because every proper
   term vanishes by lower-order mixing.  R-056 converts it on one fixed
   mixing extension into the centered sign `G`; the half-measure event
   `{G=1}` satisfies `1_{G=1}-1/2=G/2`.  Conversely, all sign formulas here
   are therefore exact measurable-set formulas after this fixed scaling.
   Approximation by simple functions has the standard time-uniform
   telescoping bound and introduces no moving error.
6. **No hidden joining theorem.**  The statement that the Calkin leakage,
   toggle boundary, or conjugacy leakage is compact would give `rho=0` from
   (3.5) and would therefore eliminate the least failed order.  None is
   inferred from proper marginals or compression.

## 9. Exact frontier

The strongest rigorous lemma is Theorem 2.1: every homogeneous least-order
obstruction yields one joint Boolean-cube Riesz channel with the complete
symbol (0.1), all fixed Koopman-power compressions (2.3), and the exact
scattering dilation (4.2).  This is strictly more simultaneous bookkeeping
than choosing one split, but its extra multiplicity is exhausted by the
hyperstar model.

The unresolved step is now precise:

> Derive from the fact that every petal sign is a power of one fixed
> observable under one mixing automorphism a compactness, covariance, or
> bounded-certificate identity which eliminates the nonzero complement
> amplitude `lambda(G)=rho`, while retaining arbitrary pairwise-separated
> signed tuples.

The finite noisy-parity row and the infinite hyperstar satisfy every
Boolean, CP, multiplicative-domain, leakage, Fredholm, and fixed-translation
identity proved above.  They fail only the stated simultaneous stationary
one-orbit provenance.  Declaring that provenance to make the compression
multiplicative, the range reducing in the soft case, or the translated
certificate uniformly bounded would be equivalent to supplying the missing
least-order argument, not a consequence of the present lemmas.
