# R-164: covariant Markov dilations, Rudolph lifting, and the hidden-synergy factor

## 0. Question and verdict

Let `r=s+1>=3` be a least failed order and let

```text
lambda(dx,dy)=mu(dx) eta_x(dy),       y in X^s,       (0.1)
```

be a nonproduct separated cluster joining.  Every proper coordinate
marginal is product.  Its top conditional-expectation channel is

```text
C:L^2_0(mu)->L^2_0(mu^s),
Cf(y)=E_lambda(f(x)|y),                                (0.2)
```

and `C U=U^(tensor s) C`.

This note tests the following proposed order-lowering mechanism: dilate `C`
or the replica kernel `eta_x` to a compact/isometric extension of `T`, turn
the nonzero top coefficient into a nondecaying two-point coefficient in the
extension, prove that extension weakly mixing from the proper marginals, and
then apply Rudolph's theorem that twofold mixing lifts to weakly mixing
isometric extensions.

The mechanism has an exact conditional form, but none of its three new
inputs follows from the channel.

1. The canonical covariant Stinespring dilation is exactly the joining
   system `(X^(s+1),lambda,T^(s+1))`.  A nonzero top coefficient is a
   same-time covariance there, not a failure of twofold mixing.
2. A Hilbert-space unitary dilation of `C` is generally not positive or
   Koopman.  Positive Markov/path and replica dilations exist, but a soft
   coefficient becomes a one-step correlation which can decay normally.
3. Proper product marginals imply neither weak mixing nor relative
   compactness of the joining extension.  One explicit hidden-synergy
   family realizes separately:

   * compact hidden motion and persistent correlation, but not weak mixing;
   * weak mixing and persistent correlation, but not an isometric extension;
   * the iid noisy-parity Bernoulli joining, which is mixing and has a
     nonzero top channel, but has positive relative entropy and is
     noncompact.

The Furstenberg--Zimmer/Rudolph conclusion that does survive is a
localization theorem: in a weakly mixing extension of a mixing base, its
maximal compact intermediate factor is mixing.  Hence a nondecaying
two-point coefficient must live above that compact factor.  A proof by this
route must first derive from the same-sequence off-diagonal tag both a
nonzero compact projection and a fixed-orbit realization of the moving top
product.  Static positivity, Stinespring covariance, proper marginals, and
replication do not provide either assertion.

---

## 1. The canonical covariant Stinespring dilation

Let

```text
Q:L^infinity(mu^s)->L^infinity(mu),
Qg(x)=int g(y)eta_x(dy).                              (1.1)
```

This is a normal positive unital, hence completely positive, map.  Put

```text
K=L^2(lambda),
(Vh)(x,y)=h(x),
pi(g)=multiplication by g(y).                         (1.2)
```

Then `V` is an isometry and

```text
V^* pi(g) V=multiplication by Qg.                     (1.3)
```

The closed span of `pi(g)Vh` is all of `K`, so this is the minimal
commutative Stinespring representation.  Diagonal invariance of `lambda`
gives a Koopman unitary `W` on `K` satisfying

```text
W V=V U,
W pi(g)W^*=pi(U^(tensor s)g).                         (1.4)
```

Thus Stinespring covariance has not constructed a new system: it has
recovered the original joining extension over the root coordinate.

For centered bounded `f` on the root and `G` on the remote product, the top
coefficient is

```text
int f(x)G(y)dlambda
 =<Vf,pi(G)V1>.                                      (1.5)
```

Equation (1.5) is at time zero.  If the joining system is mixing, then

```text
<Vf,W^n pi(G)V1> ->0.                                (1.6)
```

There is no conflict between (1.5) being nonzero and (1.6).  The iid
noisy-parity joining in Section 5 is an explicit mixing example.

---

## 2. Hilbert unitary dilation is not an isometric probability extension

The centered map `C` is a contraction between two Hilbert spaces.  Its
Julia/Halmos dilation uses the defect operators

```text
D_C=(I-C^*C)^(1/2),       D_(C^*)=(I-CC^*)^(1/2)     (2.1)
```

and a block unitary on the corresponding direct sum.  Because `C`
intertwines the Koopman representations, the defect operators commute with
the relevant representations and the block unitary can also be made
covariant.

This does not make it a Koopman dilation.  Already on one noisy-parity
Fourier mode, `C` is multiplication by `rho`, `0<|rho|<1`, and the Julia
block contains

```text
[ rho                 sqrt(1-rho^2) ]
[ sqrt(1-rho^2)       -rho          ].                (2.2)
```

It has a negative entry and is not positive on the natural two-point
lattice.  More generally, a positive unitary on an `L^2` probability space
which fixes `1` is a lattice isomorphism and hence a Koopman operator; an
arbitrary Hilbert block dilation has no such order structure.

There is also a terminology boundary.  Every fiber automorphism acts
unitarily, hence isometrically, on its fiber `L^2`.  A Furstenberg--Zimmer
isometric extension is much stronger: its fibers are compact metric
homogeneous spaces and the cocycle acts by their isometries, equivalently
the relative `L^2` space is generated by finite-rank invariant
`L^infinity(base)`-modules.  Infinite-dimensional Hilbert unitarity does
not imply this relative compactness.

---

## 3. Positive path dilation and why one-step dependence is harmless

The relative square of the channel gives a positive self-adjoint Markov
operator on the root:

```text
P=C^*C.                                                (3.1)
```

It has a standard stationary reversible Markov-chain dilation.  On the
two-sided path space, the path shift `R` is an invertible
measure-preserving transformation and, for root-coordinate observables,

```text
<f,U_R^n g>=<f,P^n g>.                                (3.2)
```

This is a genuine positive/Koopman dilation, unlike (2.2).  But the
spectral theorem for the positive contraction `P` gives

```text
P^n -> projection onto Fix(P)       strongly.         (3.3)
```

Nonzero `C` only implies a nonzero one-step quadratic form
`<f,Pf>=||Cf||_2^2`.  It does not imply a nonzero limit in (3.2).  A
centered fixed vector of `P` is equivalent to norm equality for `C`, hence
to a deterministic common factor of the root and the full remote
coalition.  This is the perfect-secret endpoint treated by R-105; the soft
channel need not have it.

For the iid noisy-parity process, the Walsh characters satisfy

```text
C^*C chi_F=rho^(2|F|)chi_F,            F finite.      (3.4)
```

Thus (3.2) is mixing on the centered coordinate algebra although the
one-step top channel is nonzero.

---

## 4. What Furstenberg--Zimmer plus Rudolph actually proves

We use Rudolph's theorem with `k=2` in its exact form recorded in R-158:
if a finite-measure transformation is twofold mixing, then every weakly
mixing isometric extension on a compact metric homogeneous fiber is
twofold mixing.

Let

```text
pi:(Z,nu,S)->(X,mu,T)                                 (4.1)
```

be an ergodic extension, and let `Z_c` be its maximal compact intermediate
factor in the Furstenberg--Zimmer tower:

```text
X <- Z_c <- Z,                                       (4.2)
```

where `Z_c->X` is isometric and `Z->Z_c` is relatively weak mixing.

### Proposition 4.1 (compact-part localization)

If `T` is mixing and `S` is weakly mixing, then the factor transformation
on `Z_c` is mixing.  Consequently every nondecaying two-point coefficient
of `S` has a nonzero component orthogonal to `L^2(Z_c)`; it cannot be
supported entirely on the relative compact part.

#### Proof

A factor of the weakly mixing system `S` is weakly mixing.  If `Z_c->X` is
presented as one compact homogeneous-fiber isometric extension, Rudolph's
theorem makes `Z_c` mixing.  In the formulation where a relatively compact
extension is an inverse limit of isometric factors, every such factor is
weakly mixing and hence mixing by Rudolph; approximation by a finite-stage
factor then makes the inverse limit mixing as well.  Correlations of
centered `Z_c`-observables therefore tend to zero.  Orthogonal projection
onto a factor intertwines the Koopman operators, giving the last assertion.
QED.

In particular, if the **whole** extension `Z->X` is isometric and `S` is
weakly mixing, then `S` is mixing.  Hence the proposed contradiction would
be valid if one had fixed observables `F,G`, `|k_m|->infinity`, and

```text
<F,U_S^(k_m)G> ->delta!=0.                            (4.3)
```

Neither (4.3), weak mixing of `S`, nor isometry of the extension follows
from a nonzero same-time channel coefficient.

---

## 5. One hidden-synergy family tests all three missing hypotheses

Let `(N,nu,R)` be any stationary sign process, `N_t in {+-1}`, with

```text
E N_0=rho!=0.                                         (5.1)
```

Independently sample `s` fair Bernoulli sign processes
`A^1,...,A^s`, and define `s+1` role processes by

```text
X_i=A^i                         (1<=i<=s),
X_0=N product_(i=1)^s A^i.                            (5.2)
```

### Lemma 5.1 (proper privacy and exact hidden factor)

Every proper family of the role processes in (5.2) is an independent
family of fair Bernoulli processes.  The full joining system is isomorphic
to

```text
(N,R) times (fair Bernoulli shift)^s,                 (5.3)
```

and

```text
product_(i=0)^s X_i=N,
E product_(i=0)^s X_i(0)=rho.                         (5.4)
```

Viewed over the root process `X_0`, the extension is the direct product
with `(N,R)` and `s-1` fair Bernoulli shifts.

#### Proof

If a proper role family omits `X_0`, the assertion is immediate.  If it
contains `X_0`, it omits some pad `A^j`; Haar multiplication by that whole
iid sign process makes `X_0` an independent fair Bernoulli process even
after conditioning on `N` and all displayed pads.

From all roles one recovers `N` by their product, while `A^i=X_i` for
`i>=1`, proving (5.3)--(5.4).  For the relative statement, retain
`X_0,N,A^1,...,A^(s-1)`; the missing pad is determined by (5.2), and the
retained variables have the product law because the last fair pad makes
`X_0` independent of the others.  QED.

This one formula gives the following exact stress tests.

### 5.2 Compact and persistent, but not weakly mixing

Let `N` be a nonconstant sign coding of an ergodic compact rotation, with
nonzero mean.  Then the full joining is ergodic and has the rotation as a
hidden compact factor.  It has nondecaying centered two-point coefficients,
but it is not weakly mixing.  Every proper role marginal is nevertheless
Bernoulli product.  Thus proper marginals do not prove the weak-mixing
hypothesis needed by Rudolph.

### 5.3 Weakly mixing and persistent, but not isometric

Let `N` be a weakly mixing, nonmixing stationary sign process with nonzero
mean and a nondecaying centered coordinate correlation.  Such a sign
process is obtained from any weakly mixing nonmixing system: choose a
bounded real witness `h`, replace it by a small affine function
`rho+epsilon h` taking values in `[-1,1]`, and use independent Bernoulli
randomized rounding at each time.  Its sign correlation is the correlation
of the conditional means.

Then (5.3) is weakly mixing but not mixing, and the fixed hidden observable
`N_0=product_i X_i(0)` supplies (4.3).  The extension over the mixing root
cannot be isometric: otherwise Rudolph's theorem would make it mixing.
Thus weak mixing plus a persistent top-secret factor does not produce
relative compactness.

### 5.4 The mandatory iid noisy-parity Bernoulli joining

Let `N_t` be iid signs of mean `rho`, `0<|rho|<1`.  Then (5.2) is exactly
the stationary noisy-parity proper-product joining.  Its full joining
system is Bernoulli and mixing.  For every finite time set `F`,

```text
C chi_F=rho^|F| product_(i=1)^s chi_F(X_i),           (5.5)
```

so `||C||_(L^2_0)=|rho|`, with infinitely many orthogonal singleton
characters attaining that singular value.  The channel is nonzero and
noncompact.

Even after quotienting out the `s-1` dispensable pads, the subextension
generated by the root and the remote parity statistic is the binary
memoryless channel

```text
remote parity=X_0 N.                                  (5.6)
```

It has positive relative entropy `H(N_0)>0`.  An isometric extension on a
compact homogeneous fiber has zero relative Kolmogorov--Sinai entropy: an
isometric fiber cocycle has a fixed finite epsilon-net at every orbit
length, so its relative name covering numbers grow subexponentially; finite
partitions follow by metric approximation.  Hence neither (5.6) nor the
full noisy-parity joining is an isometric extension of the root.

This example satisfies positivity, complete positivity, covariance,
mixing of the full joining, every proper product marginal, and a strict
top coefficient.  It refutes any compact-dilation theorem using only those
hypotheses.

---

## 6. Replica dilation gives the base correlation, not a persistent one

The conditional-iid replica law of the kernel is

```text
tilde lambda(dx,d(y_j)_(j in Z))
 =mu(dx) product_(j in Z)eta_x(dy_j).                 (6.1)
```

Equivariance of `eta_x` makes

```text
S(x,(y_j)_j)=(Tx,(T^(tensor s)y_(j+1))_j)            (6.2)
```

an invertible measure-preserving extension of `T`.  Suppose for fixed
centered tests that

```text
QG=c f.                                               (6.3)
```

With `F(x,y)=f(x)` and `H(x,y)=G(y_0)`, conditional expectation gives the
exact identity

```text
<F,U_S^n H>
 =<f,Q(U^(tensor s n)G)>
 =c<f,U^n f> ->0.                                    (6.4)
```

The last limit is ordinary twofold mixing of `T`.  If one shifts only the
replica index and omits the coordinatewise `T` in (6.2), invariance would
require `eta_(Tx)=eta_x`; ergodicity then makes the kernel constant on a
countable determining algebra.  Thus the most natural fixed replica shift
either retains the root as an invariant factor or transforms the top
coefficient into an ordinary decaying base coefficient.

Replication can recover a tail secret, as in R-115/R-117, but does not turn
that secret into a compact time fiber.

---

## 7. Compactness is not closed under graph limits

At every finite off-diagonal stage the remote tuple is a deterministic
function of the root, so the extension over the root has a singleton fiber.
This does not survive weak convergence.  The elementary two-coordinate
example already suffices: for a mixing Bernoulli transformation,

```text
(Id,T^n)_*mu ->mu tensor mu.                           (7.1)
```

Every left-hand extension over the first coordinate is deterministic and
therefore trivially isometric.  The limiting product extension has an
independent Bernoulli fiber, positive relative entropy, and is not
isometric.  Conditional kernels and relative compactness are not weakly
closed even along powers of one fixed mixing generator.

The same issue appears spectrally.  If an invariant cluster joining has an
eigenfunction `H` with eigenvalue `zeta`, approximate it by one fixed
cylinder function and pull that cylinder back along the graph joinings.
One obtains moving unit vectors `H_m in L^2(mu)` with

```text
||U H_m-zeta H_m||_2 ->0.                             (7.2)
```

Mixing forbids a fixed eigenfunction but not moving approximate
eigenvectors.  Thus even a hidden compact factor in the cluster limit does
not automatically descend to a compact factor of `T`.

The R-109 same-sequence grid recursion is stronger than the single weak
limit (7.1), but no proved consequence of that tag gives a uniformly
finite relative module.  Static tensor/noisy-parity grids show that
projective faces and proper-product slabs alone do not do so.

---

## 8. Exact sufficient criterion and remaining dynamic tag

The Rudolph route would close under the following fully explicit
origin-sensitive package.

### Proposition 8.1 (marked isometric-orbit criterion)

Assume there exist

1. a compact metric homogeneous-fiber isometric extension
   `pi:(Z,S)->(X,T)`;
2. weak mixing of `S`;
3. fixed centered `F,G in L^2(Z)` and integers `|k_m|->infinity` such that

   ```text
   <F,U_S^(k_m)G>
    =int product_(i=0)^s U^(p_i(m))f_i dmu+o(1).      (8.1)
   ```

Then the marked `r`-point coefficient tends to zero.

#### Proof

Rudolph makes `S` mixing, so the left side of (8.1) tends to zero.  QED.

The content is entirely in constructing the three items.  Stinespring gives
a fixed extension but only the same-time identity (1.5).  Replica dilation
gives (6.4), not (8.1).  Finite graph stages give moving deterministic
extensions and no common compact fiber.  Proper marginals give neither
item 1 nor item 2, by Section 5.

One potentially useful stronger tag would be a **uniform relative-module
bound**: a nonzero part of the pulled-back moving row products lies, for all
stages, in one fixed finite-rank `L^infinity(X)`-module, with the graph
updates acting by one compact unitary cocycle and with the marked row index
becoming one cocycle iterate.  Such a bound passes to a compact intermediate
factor and supplies the first half of Proposition 8.1.  No such uniformity
follows from ordinary mixing or weak convergence; asserting it for the
whole top channel excludes the noisy-parity example but is presently an
origin-sensitive theorem-strength statement.

For a profinite cocycle, a persistent marked return in every finite quotient
would enter the rigidity theorem R-158.  The missing construction is again
prior: neither the CP channel nor Furstenberg--Zimmer canonically produces a
profinite cocycle whose partial sums encode the arbitrary separated row.

---

## 9. Quantifier and applicability audit

1. Rudolph is used only with `k=2`, an arbitrary finite-measure mixing base,
   and a weakly mixing isometric extension.  No entropy or Bernoulli
   hypothesis is inserted into Proposition 4.1 or 8.1.
2. A nonzero coefficient at time zero is never called a failure of mixing.
   The required ordinary sequence `|k_m|->infinity` is explicit in (4.3)
   and (8.1).
3. Proper product marginals are process-level statements in the examples,
   not merely one-time pairwise independence.
4. The hidden-rotation and weakly-mixing/nonmixing examples are abstract
   invariant self-joinings, not claimed off-diagonal limits of the
   Bernoulli shift.  They test exactly the step which forgets graph origin.
5. The mandatory noisy-parity example is mixing and full support.  It
   defeats compactness even after passing to the minimal transmitted parity
   statistic, not only because of dispensable pad entropy.
6. All formulas are invariant under common translation of the original
   integer row.  Negative or interlaced marked times cause no change in the
   conditional criterion (8.1).

The exact frontier is therefore narrower than “find a Stinespring
dilation.”  One must extract from the literal powers of one fixed mixing
automorphism a fixed compact cocycle, prove its total extension weakly
mixing despite possible top-secret eigenfactors, and realize the prescribed
moving `r`-point row as one ordinary two-point orbit in that extension.
