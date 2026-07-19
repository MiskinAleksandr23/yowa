# R-476: stationary Gaussian spatialization and the hyperinteger tail

## 0. Scope and outcome

This note tests whether the complete-grid Gaussianization of R-463 can be
made spatial enough to control the first unclassified quadratic coefficient
of R-457.  There are four exact conclusions.  The stationary
spatialization and the fresh Rajchman stress are new here; the quadratic
regression/shell recursion is the certified R-468 input needed to track
the coefficient without losing its one-`T` origin.

1. The diagonal Koopman polynomials of R-463 may be chosen so that their
   entire stationary processes, at every fixed finite set of ordinary
   `T`-shifts, converge to the Gaussian action associated with the Koopman
   representation of `T`.  Since `T` is mixing, this limiting Gaussian
   action is mixing of all orders.

2. For the fixed-arity physical hierarchy, the quadratic observable

   ```text
   q_d=(A_dh)^2-||h||_2^2
   ```

   has the exact newest-outer-face regression proved in R-468

   ```text
   J_d^*q_d=r^(-1)q_(d-1).                           (0.1)
   ```

   Thus `q_d` has a nonzero limiting norm but converges weakly to zero
   against every fixed nested outer zero face.  If

   ```text
   e_d=q_d-r^(-1)J_dq_(d-1),
   K_d=<C_dq_d,q_d^(tensor(r-1))>,
   ```

   then the R-151 reducing identities give the exact fresh-shell
   recursion

   ```text
   K_d=r^(-r)K_(d-1)
       +<C_de_d,q_d^(tensor(r-1))
          -r^(-(r-1))J_d^(tensor(r-1))
                       q_(d-1)^(tensor(r-1))>.       (0.2)
   ```

   Complete outer faces are not themselves known to be product.  The
   proof of (0.1) does not assume that: it conditions an arbitrary
   old-face test on the one or two suffix cells in each quadratic
   monomial, then uses `T`-mixing, `(T times T)`-mixing, and the proper
   `{0,a,b}` base-row marginal for the sole vertical collision.  This
   R-468 mechanism is precisely what makes the orientation compatible
   with R-151.

3. There is a fixed mixing Gaussian automorphism, one fixed first-chaos
   vector `h`, literal chronological complete-grid polynomials `P_N`, and
   genuinely fresh integers

   ```text
   H_N>diam(supp P_N),       H_N->infinity,
   ```

   such that the stationary process of `P_Nh` agrees on every prescribed
   fixed window with the stationary Gaussian process of `h`, while

   ```text
   <P_Nh,U^(H_N)P_Nh> -> rho>0.                      (0.3)
   ```

   The construction uses a dissociated Riesz product whose individual
   high-frequency coefficients tend to zero; its spectral measure is
   Rajchman.  Hence (0.3) is an exact standard-shift versus hyperinteger
   failure inside one mixing system, even with complete-grid geometry and
   fresh-shell chronology.  In the Hilbert ultrapower the internal power
   maps the limiting Gaussian factor to a second Gaussian factor at angle
   `rho`, not to an escaping standard translate.

4. In one Bernoulli automorphism there is also a moving Gaussian factor
   and `r` commuting internal powers such that every individual internal
   factor is iid Gaussian and every proper family of them has product
   law, while their full joining is non-Gaussian and nonproduct.  This
   stronger top-only stress deliberately pre-encodes the hypertranslations
   in the moving observable, so it fails the R-468 fresh-shell chronology.
   It proves that Gaussian marginal factors, proper-product internal
   marginals, and one-generator hyperpower commutativity still do not
   replace that chronology.

Consequently Gaussian all-orders mixing controls the iterated limit
"first take the complete-grid limit, then send ordinary shifts to
infinity."  It does not control the diagonal in which both the statistic
and the fresh shifts move.  Formula (0.2) identifies the part of `K_d`
which survives precisely in that nonstandard tail.

---

## 1. Stationary spatialization of the R-463 diagonal

Let

```text
H_R=L2_0(X,mu;R),             Uf=f o T
```

be the real Koopman representation.  Choose a countable real vector
space `D` of bounded functions which is dense in `H_R`, is invariant under
all integer powers of `U`, and whose bounded part is dense in every finite
`L^p` needed below.  Enumerate `D`, with repetitions if necessary.

R-463 Corollary 1.2 supplies ordinary finite Laurent polynomials

```text
P_N=sum_(a in F_N)c_(N,a)U^a                         (1.1)
```

coming from literal finite complete-grid graph stages, such that, for the
first `N` members of `D`, every joint moment of total degree at most `N`
is within `1/N` of its Gaussian Wick value.  The sites in `F_N` are
distinct and their minimum gap tends to infinity.  We only use this
certified assertion in the present section.

For `f in D` define the stationary field

```text
X_N(f,k)=P_N(U^kf)=U^k(P_Nf),       k in Z.           (1.2)
```

The second equality follows because every `P_N` is a Laurent polynomial
in the one operator `U`.

### Theorem 1.1 (local stationary Gaussian limit)

For every finite list `(f_i,k_i)`, `f_i in D`, and every multi-index
`alpha=(alpha_i)`,

```text
int product_i X_N(f_i,k_i)^(alpha_i) dmu
 -> E product_i G(f_i,k_i)^(alpha_i),                (1.3)
```

where `G` is the centered Gaussian field with covariance

```text
E[G(f,k)G(g,l)]=<U^kf,U^lg>
                =<f,U^(l-k)g>.                      (1.4)
```

Consequently the laws of the countable stationary fields `X_N` converge
locally weakly to the law of `G`.

#### Proof

Because `D` is invariant under `U`, every input `U^(k_i)f_i` occurs in
the enumeration.  For fixed `(f_i,k_i,alpha_i)`, all inputs occur among
the first `N` entries and the total degree is at most `N` once `N` is
large.  The R-463 moment assertion then gives (1.3), with covariance

```text
<U^(k_i)f_i,U^(k_j)f_j>,
```

which is (1.4).

The second moments are eventually bounded.  Hence every fixed
finite-dimensional family is tight.  The convergence of all its moments,
together with uniform bounds on moments of every fixed higher degree,
allows passage of moments to every subsequential weak limit.  A
multivariate Gaussian law is moment determinate, so the only possible
limit is the Gaussian vector in (1.3).

For completeness, enumerate the countable index set `D times Z`.  Uniform
second-moment bounds and coordinate thresholds whose reciprocal squares
are summable give tightness on the countable product by the union bound.
Finite-dimensional uniqueness therefore gives local weak convergence of
the whole field.  Stationarity follows already from (1.2).  QED.

### Proposition 1.2 (the limiting action is mixing of all orders)

If `T` is mixing, the shift on the Gaussian field `G` in Theorem 1.1 is
mixing of every finite order.

#### Proof

Mixing of `T` says

```text
<f,U^ng> ->0                                           (1.5)
```

for bounded centered `f,g`; density extends (1.5) to all of `H_R`.
Consider finitely many Gaussian cylinder blocks translated by integers
`n_0,...,n_(m-1)` whose pairwise differences tend to infinity.  Every
cross covariance between the `i`-th and `j`-th block has the form

```text
<f,U^(n_j-n_i+k)g>,                                   (1.6)
```

with `k` fixed, and hence tends to zero by (1.5).  A centered Gaussian
vector is determined by its covariance matrix.  Its limiting covariance
is block diagonal, so the blocks become independent.  This proves the
factorization for bounded continuous Gaussian cylinder functions.
Density of cylinder functions in the Gaussian probability space and the
usual uniform `L^1` telescoping estimate extend the conclusion to all
measurable sets.  The argument works for every finite `m`.  QED.

### Corollary 1.3 (the valid order of limits)

Fix `h in D`, put `sigma^2=||h||_2^2`, and set

```text
q_N(k)=X_N(h,k)^2-sigma^2,
Q(k)=G(h,k)^2-sigma^2.                                (1.7)
```

For every fixed finite tuple `(k_0,...,k_(m-1))`,

```text
int product_i q_N(k_i)dmu -> E product_iQ(k_i).       (1.8)
```

Moreover, for every sequence of ordinary integer tuples whose pairwise
differences tend to infinity,

```text
lim_(j->infinity) lim_(N->infinity)
 int product_i q_N(k_i^(j))dmu=0.                    (1.9)
```

Equation (1.8) follows either from (1.3) at degree `2m` or from the
continuous mapping theorem plus uniform `2m`-moment bounds.  Equation
(1.9) is Proposition 1.2 applied to the centered second-chaos cylinder
`Q(0)`.  No conclusion about

```text
int product_i q_N(k_(i,N))dmu                         (1.10)
```

follows from (1.9): in (1.10) the test and the translations move on the
same diagonal.

---

## 2. Exact outer-face regression of the physical quadratic observable

Return to one fixed physical hierarchy of arity

```text
r=s+1>=5.
```

Let `eta_d` be the literal ordered hierarchy and let

```text
J_d:H_(d-1)->H_d                                     (2.1)
```

be pullback from the newest outer zero face.  Complete outer slabs need
not form a proper-product family.  The following special regression is
nevertheless the exact R-468 theorem.  We include its conditioning audit
because it is the point that makes Gaussian tail escape compatible with
the R-151 cochannel identities.  Let

```text
A_dh=r^(-d/2)sum_(w in [r]^d)J_wh.                   (2.2)
```

Here `h` is bounded, real, centered, and

```text
sigma^2=||h||_2^2,
q_d=(A_dh)^2-sigma^2.                                (2.3)
```

Let `E_d=J_dJ_d^*` be conditional expectation onto the newest outer zero
face.

### Proposition 2.1 (R-468 quadratic outer-face regression)

For every `d>=1`,

```text
J_d^*q_d=r^(-1)q_(d-1),
E_dq_d=r^(-1)J_dq_(d-1).                             (2.4)
```

#### Proof

At a newest outer graph stage, write a cell as `(a,u)`, with outer
letter `a in [r]` and suffix `u in [r]^(d-1)`.  It pulls back to

```text
T^(p_a(m))z_u,             p_0(m)=0.                 (2.5)
```

For an arbitrary old-face test `F`, condition `F` on the one or two
suffix cells occurring in a quadratic monomial.

* A one-cell term with `a!=0` becomes

```text
<G,U^(p_a(m))f>,                                      (2.6)
```

  and tends to zero by twofold mixing.
* If two suffixes `u!=v` occur, their old law is `mu tensor mu`.  For
  `a=b!=0`, product mixing of `T times T` kills the common translate of
  the centered tensor `h tensor h`.  For `a!=b`, elementary-tensor tests
  factor into two ordinary mixing coefficients, at least one of which
  escapes.  Density handles an arbitrary conditional test.
* For a vertical collision `u=v`, `a!=b`, the conditional pairing is

```text
int G(x)h(T^(p_a(m))x)h(T^(p_b(m))x)dmu(x).           (2.7)
```

  If one letter is zero, ordinary mixing applies after absorbing the
  unshifted `h` into `G`.  If both letters are nonzero, (2.7) tests the
  `{0,a,b}` marginal of the original row joining.  It is a proper
  marginal for `r>=5`, hence product, and centering kills the limit.

These conditional projections are representative-safe: first use
bounded continuous tests in a compact model, then approximate in `L2`;
the one- and two-cell marginals are fixed `mu` and `mu tensor mu`, so the
error is uniform over graph stages.

Now group the complete sum by its newest letter:

```text
A_dh=r^(-1/2)sum_(a<r)J_aA_(d-1)h.                  (2.8)
```

Expand `q_d` into the `r` within-slab quadratic terms and the cross
terms.  The three bullets kill every monomial having a nonzero outer
letter.  The all-zero term is exactly `r^(-1)q_(d-1)`.  This proves
(2.4).  Notice that no complete-outer-slab product assertion was used.
QED.

### Corollary 2.2 (stable norm and escape from every fixed face)

For `0<=k<d`, let `J_(d:k):H_k->H_d` be all-zero newest-outer-face
padding.  Then

```text
J_(d:k)^*q_d=r^(-(d-k))q_k.                          (2.9)
```

In particular, for every fixed `k` and `f in H_k`,

```text
<q_d,J_(d:k)f> ->0.                                  (2.10)
```

On the other hand, the exact R-438 fourth identity gives

```text
||q_d||_2^2
 =2sigma^4+r^(-d)(int h^4dmu-3sigma^4)
 ->2sigma^4.                                         (2.11)
```

Thus, if `h!=0`, the quadratic sequence is weakly null against the
outer-zero-face inductive limit but is not norm null.

#### Proof

Iteration of (2.4) gives (2.9), and (2.10) follows by Cauchy--Schwarz.  The
complete-grid variance is `sigma^2`.  Therefore

```text
||q_d||_2^2=E(A_dh)^4-sigma^4,
```

and substitution of the R-438 fourth identity proves (2.11).  QED.

Define the newest-shell martingale difference

```text
e_d=q_d-r^(-1)J_dq_(d-1).                            (2.12)
```

Then `e_d perpendicular J_dH_(d-1)` and

```text
||e_d||_2^2
 =||q_d||_2^2-r^(-2)||q_(d-1)||_2^2
 ->2sigma^4(1-r^(-2)).                               (2.13)
```

The fresh shell therefore carries a fixed positive proportion of the
quadratic energy.

---

## 3. The exact fresh-shell recursion for `K_d`

View `eta_(d+1)` as the proper-product joining of its `r` oldest
innermost slabs, each having law `eta_d`.  In one fixed target
orientation let

```text
C_d:H_d->H_d^(tensor s),
B_d=C_d^*:H_d^(tensor s)->H_d.                        (3.1)
```

The first all-fiber-two coefficient of R-457 is

```text
K_d=<C_dq_d,q_d^(tensor s)>.                         (3.2)
```

R-151 proves the two reducing identities for the newest outer face:

```text
C_dJ_d=J_d^(tensor s)C_(d-1),
B_dJ_d^(tensor s)=J_dB_(d-1).                        (3.3)
```

Put

```text
e_d=q_d-r^(-1)J_dq_(d-1),
z_d=q_d^(tensor s)
      -r^(-s)J_d^(tensor s)q_(d-1)^(tensor s).       (3.4)
```

### Proposition 3.1 (R-468 old/fresh orthogonal splitting)

One has the exact identity

```text
K_d=r^(-r)K_(d-1)+L_d,
L_d=<C_de_d,z_d>.                                    (3.5)
```

The two summands in (3.5) are old-shell and fresh-shell pairings.  In
particular, if

```text
kappa=limsup_d |K_d|,
```

then

```text
limsup_d |L_d| >=(1-r^(-r))kappa.                    (3.6)
```

Moreover,

```text
||e_d||_2^2
 =||q_d||_2^2-r^(-2)||q_(d-1)||_2^2,

||z_d||_2^2
 =||q_d||_2^(2s)-r^(-2s)||q_(d-1)||_2^(2s).          (3.7)
```

#### Proof

Proposition 2.1 puts `e_d` in the new target martingale shell.  The first
identity in (3.3) puts `C_de_d` in the orthogonal remote maximum-shell
block.  Hence

```text
C_dq_d
 =r^(-1)J_d^(tensor s)C_(d-1)q_(d-1)+C_de_d         (3.8)
```

is an orthogonal decomposition.  Likewise, Proposition 2.1 in each
tensor leg makes

```text
q_d^(tensor s)
 =r^(-s)J_d^(tensor s)q_(d-1)^(tensor s)+z_d         (3.9)
```

its orthogonal old/max-shell decomposition.  Pairing (3.8) with (3.9)
kills both cross terms and gives (3.5).  The norm identities are
Pythagoras.  Taking limsups in (3.5) proves (3.6).  QED.

The special R-468 projection theorem is indispensable here.  Static face
compression alone would leave forward and reverse leakage blocks; the
R-151 identities alone would not identify the projection of `q_d` onto
the old face.  Together they show that every persistent coefficient is
rebuilt in one literal newest shell.  However, (2.13) and (3.7) show that
both fresh vectors have nonvanishing norms.  Gaussian one-factor laws do
not estimate their same-depth angle `L_d`.

---

## 4. Hilbert ultrapower form of the tail

Use the newest outer zero-face embeddings to form

```text
H_infty=closure union_d(H_d,J_d).                     (4.1)
```

R-151 gives a consistent contraction

```text
C_infty:H_infty->H_infty^(tensor s).                 (4.2)
```

Regard each `q_d` as a vector of `H_infty` and let `omega` be a free
ultrafilter.  Equations (2.10)--(2.11) imply that

```text
q=[q_d]_omega in H_infty^omega                       (4.3)
```

is nonzero and is orthogonal to the constant copy of `H_infty`.  If
`K_d` has ultralimit `K_omega`, then

```text
K_omega
 =<(C_infty)^omega q,[q_d^(tensor s)]_omega>.        (4.4)
```

The exact recursion (3.5) also produces the newest-shell coefficient

```text
L_omega=< (C_infty)^omega[e_d]_omega,[z_d]_omega>.   (4.5)
```

If `K_omega^-=lim_(d->omega)K_(d-1)`, then exactly

```text
K_omega=r^(-r)K_omega^-+L_omega.                    (4.5a)
```

In particular, Proposition 3.1 permits selection of an ultrafilter with
`L_omega!=0` whenever `limsup|K_d|>0`.  Both entries in (4.5) are
nonstandard tail vectors.  There is no weak--strong pairing: weak nullity
against the constant copy does not make a diagonal coefficient of a
noncompact contraction vanish.

For a spatial diagonal on the original system, an integer sequence
`m_N` defines an internal unitary

```text
beta_[m_N]([f_N])=[U^(m_N)f_N]                       (4.6)
```

on the Hilbert ultrapower.  It commutes with every standard power of `U`,
but it is not itself a standard power.  Standard Gaussian mixing asserts
decay for

```text
<F,U^nG> as the ordinary integer n tends to infinity
```

with `F,G` fixed in the limiting Gaussian factor.  It says nothing about

```text
<[F_N],beta_[m_N][G_N]>                              (4.7)
```

when both vectors move.  The next section makes this distinction exact,
with `m_N` fresh beyond the complete-grid support.

---

## 5. A fresh-hyperinteger stress inside one mixing Gaussian system

This section is independent of a hypothetical bad joining.  Its purpose
is to test the proposed compactness step.  It shows that local Gaussian
process convergence, literal complete-grid factorization, and fresh-shell
chronology do not imply the internal-shift conclusion.

Fix `r>=2` and `0<c<1`.  Choose integers `d_N->infinity` and put

```text
M_N=r^(d_N).                                         (5.1)
```

We recursively choose positive integers `L_N,H_N`.  If

```text
Q_(N-1)=sum_(j<N)(H_j+D_j),
```

choose

```text
L_N>100(Q_(N-1)+N),
D_N=(M_N-1)L_N,
H_N>100(D_N+Q_(N-1)).                                (5.2)
```

On the circle, with normalized Haar measure `m`, put

```text
p_N(z)=M_N^(-1/2)sum_(j=0)^(M_N-1)z^(jL_N),
g_N(z)=M_N^(-1)|p_N(z)|^2.                           (5.3)
```

Then `0<=g_N<=1`, and

```text
p_N(z)=product_(ell=0)^(d_N-1)
 [r^(-1/2)sum_(a=0)^(r-1)z^(a r^ell L_N)].          (5.4)
```

Thus `p_N(U)` is a literal depth-`d_N`, arity-`r` complete-grid
polynomial.  Each new digit scale `r^ell L_N` is larger than the diameter
of all preceding digit sums.  Its full support has diameter `D_N`, while
`H_N>D_N` is a genuinely fresh outer scale.

Define positive trigonometric-polynomial densities

```text
w_K(z)=product_(N=1)^K
 [1+c g_N(z)cos(H_N theta)],       z=e^(itheta).      (5.5)
```

### Lemma 5.1 (dissociation and the Rajchman limit)

Every `w_Km` is a probability measure.  The measures converge weakly to
a symmetric probability measure `sigma`, and

```text
hat sigma(k)->0 as |k|->infinity.                    (5.6)
```

#### Proof

The Fourier support of the nonconstant part of the `N`-th factor is

```text
{+H_N+dL_N,-H_N+dL_N: |d|<M_N}.                     (5.7)
```

The recursion (5.2) has two consequences.  First, no sum obtained by
choosing at most one frequency from each of finitely many distinct sets
(5.7) can be zero: the `H` part of the largest chosen set dominates all
earlier sets and its own `dL` correction.  Second, two such sums cannot
coincide.  If their largest selected `H` signs differ, the `H` term
dominates; if the signs agree but their `d` values differ, `L_N` dominates
all preceding frequencies.  These elementary largest-index estimates
also apply when one representation omits the largest factor.

It follows that the constant coefficient of every finite product in
(5.5) is one, so `w_Km` is a probability measure.  Positivity is pointwise
because every factor is at least `1-c`.  Dissociation makes every Fourier
coefficient stabilize, which defines the weak limit `sigma`.

The Fourier coefficients of `g_N` are

```text
hat g_N(dL_N)=(M_N-|d|)/M_N^2,       |d|<M_N.        (5.8)
```

Hence every nonconstant Fourier coefficient contributed by the `N`-th
factor has absolute value at most `c/(2M_N)`.  By uniqueness, every
nonzero Fourier coefficient of `sigma` is either zero or a product of
factor coefficients.  Along a sequence of frequencies tending to
infinity, the largest factor index in the unique representation tends to
infinity.  The coefficient is therefore at most `c/(2M_N)->0`.  This is
(5.6).  Symmetry follows from (5.5).  QED.

Let `U` be the cyclic orthogonal representation with spectral measure
`sigma`, and let `(Y,nu,S)` be its standard Gaussian action.  Let `h` be
the real first-chaos vector corresponding to the cyclic vector.  Since
`sigma` is Rajchman, every measure absolutely continuous with respect to
`sigma` is Rajchman (approximate its density in `L^1(sigma)` by bounded
trigonometric polynomials).  Thus every matrix coefficient of `U` tends
to zero.  The Gaussian action `S` is mixing, and hence mixing of all
orders by the proof of Proposition 1.2.

Put

```text
x_N=p_N(U)h.                                         (5.9)
```

These are real centered Gaussian variables because the coefficients in
(5.3) are real.

### Theorem 5.2 (exact local law, nonzero fresh correlation)

For every `N`,

```text
||x_N||_2=1.                                         (5.10)
```

For every fixed integer `K` and all sufficiently large `N`, the Gaussian
vectors

```text
(U^kx_N)_(|k|<=K)    and    (U^kh)_(|k|<=K)          (5.11)
```

have exactly the same law.  Nevertheless

```text
<x_N,U^(H_N)x_N>
 =c(2M_N^2+1)/(6M_N^2) ->c/3.                       (5.12)
```

More generally, for every fixed `delta` and all sufficiently large `N`,

```text
<x_N,U^(H_N+delta)x_N>
 =rho_N <h,U^delta h>,
rho_N=c(2M_N^2+1)/(6M_N^2).                         (5.13)
```

#### Proof

Write

```text
|p_N|^2=sum_(|d|<M_N)a_(N,d)z^(dL_N),
a_(N,d)=(M_N-|d|)/M_N.                              (5.14)
```

For fixed `|k|<=N` and `d!=0`, scale separation implies

```text
hat sigma(-k-dL_N)=0.                                (5.15)
```

Indeed, factors preceding `N` cannot reach a nonzero multiple of `L_N`,
the `N`-th factor has an uncancelled `H_N`, and every later factor
dominates the target frequency.  Therefore

```text
<x_N,U^kx_N>
 =int z^k|p_N(z)|^2dsigma(z)
 =hat sigma(-k)=<h,U^kh>.                            (5.16)
```

At `k=0` this proves (5.10).  For a fixed window, all covariances agree
by (5.16); centered Gaussian vectors with the same covariance have the
same law.  This proves (5.11).

At the fresh frequency `H_N`, the only Fourier contribution to the term
with exponent `H_N+dL_N` is the frequency `-H_N-dL_N` from the `N`-th
factor.  Equations (5.8) and (5.14) give

```text
<x_N,U^(H_N)x_N>
 =c/2 sum_(|d|<M_N)
       (M_N-|d|)^2/M_N^3
 =c/(2M_N) int |p_N|^4dm.                            (5.17)
```

The elementary Dirichlet-kernel count is

```text
int |p_N|^4dm
 =sum_(|d|<M_N)[(M_N-|d|)/M_N]^2
 =(2M_N^2+1)/(3M_N).                                 (5.18)
```

Substitution proves (5.12).

For `H_N+delta`, cancellation of the `N`-th `H_N` band leaves the fixed
frequency `delta` in the product of preceding factors.  The same
largest-scale argument shows that no other representation is possible.
Thus the calculation factors into (5.17) times
`hat sigma(-delta)`, proving (5.13).  QED.

### Corollary 5.3 (the internal power leaves the standard Gaussian factor)

Let `omega` be a free ultrafilter and, in the Hilbert ultrapower, set

```text
x=[x_N]_omega,
y=[U^(H_N)x_N]_omega,
beta([f_N])=[U^(H_N)f_N].                            (5.19)
```

Let `G_x` and `G_y` be the closed real Gaussian first-chaos spaces
generated by the standard orbits of `x` and `y`.  Then

```text
beta(G_x)=G_y,
<U^ax,U^by>=rho <U^ah,U^bh>,       rho=c/3.          (5.20)
```

Consequently the orthogonal projection from `G_y` to `G_x` is the scalar
intertwiner `rho I`; in particular

```text
G_y!=G_x,                 G_y not perpendicular G_x. (5.21)
```

The joint standard-orbit family is Gaussian because all its finite
members are ultralimits of Gaussian vectors and their covariances
converge.  Formula (5.20) follows from (5.13).  If `y` belonged to `G_x`,
its covariances with the cyclic span of `x` would force `y=rho x`, but
`||y||=1` and `rho<1`; hence (5.21).

All representatives `H_N` tend to infinity and are beyond the complete
grid supporting `x_N`.  Nonetheless `beta` is one fixed internal
automorphism in the ultrapower, not a limiting standard power acting on
fixed vectors.  Gaussian mixing of the standard action cannot be applied
to it.

---

## 6. A top-only joining of internal Gaussian factors in one Bernoulli system

The Riesz stress shows failure already at two points, so the proper-role
marginals of a least-order hierarchy exclude that particular limit.  The
next construction tests whether adding proper-product internal factors
would make the joint internal joining Gaussian.  It does not.  The price
is explicit and important: the moving observable encodes the future
hypertranslations, so the construction does not have the R-468
fresh-shell chronology.

Fix `r>=3`.  Let

```text
K={v=(v_0,...,v_(r-1)) in (R/Z)^r:
                         sum_av_a=0 mod 1}           (6.1)
```

with Haar probability, and let `T` be the Bernoulli shift on `K^Z`.
Write `V_(a,t)` for coordinate `a` of the symbol at time `t`.  For every
proper subset of the `r` coordinate labels, the corresponding
`V_(a,t)` are independent Haar variables; the full `r`-tuple is not
product.  Symbols at distinct times are independent.

Let `Phi` be the standard normal distribution function and put

```text
g_a=Phi^(-1)(V_(a,0)).                               (6.2)
```

Thus every `g_a` is standard normal.  Every proper subfamily of
`(g_0,...,g_(r-1))` is independent, while the full family is nonproduct.

Choose distinct nonnegative integers `c_0,...,c_(r-1)` such that all
nonzero directed differences `c_b-c_a`, `a!=b`, are distinct.  A finite
Golomb ruler, for example a sufficiently rapidly growing sequence of
powers of `3`, has this property.  Put

```text
n_(a,N)=Nc_a,
x_N=r^(-1/2)sum_(a<r)U^(-n_(a,N))g_a.               (6.3)
```

### Proposition 6.1 (local iid Gaussian law)

For every fixed `K_0`, and all sufficiently large `N`,

```text
(U^kx_N)_(|k|<=K_0)                                 (6.4)
```

is an iid family of standard normal variables.

#### Proof

The component indexed by `(a,k)` in `U^kx_N` reads `g_a` from symbol
time

```text
k-n_(a,N).                                          (6.5)
```

For two different pairs `(a,k)` and `(a',k')` in the fixed window,
equality of these times would give

```text
N(c_a-c_(a'))=k-k'.                                 (6.6)
```

For large `N`, (6.6) is impossible unless `a=a'` and `k=k'`.  Hence all
components in (6.4) use distinct Bernoulli symbols.  Within each sum in
(6.3) they are independent standard normals, so the sum is standard
normal; disjoint component sets make different `k` independent.  QED.

For role `b`, define the internal translate

```text
y_(b,N)=U^(n_(b,N))x_N
 =r^(-1/2)sum_(a<r)U^(n_(b,N)-n_(a,N))g_a.          (6.7)
```

At standard time zero, the diagonal component `a=b` of role `b` is
`g_b` at symbol time zero.  All off-diagonal components use the distinct
nonzero directed-difference times `N(c_b-c_a)`.

### Theorem 6.2 (proper factor productness, full non-Gaussian coupling)

In a Hilbert/probability ultrapower along `N`, let `G_b` be the stationary
factor generated by the standard orbit of `[y_(b,N)]`.  Then:

1. every `G_b` is an iid standard Gaussian factor;
2. every proper family `(G_b)_(b in B)`, `B proper subset [r]`, has its
   product joining;
3. the joining of all `r` factors is nonproduct and non-Gaussian;
4. every `G_b` is the image of the one moving factor generated by
   `[x_N]` under the internal power `[U^(n_(b,N))]` of the same Bernoulli
   transformation.

#### Proof

Fix finitely many standard times.  A component of role `b`, internal
summand `a`, and standard time `k` reads symbol time

```text
k+N(c_b-c_a).                                       (6.8)
```

By the directed-difference assumption, two off-diagonal components in a
fixed window use different symbol times once `N` is large.  They are also
separated from the diagonal time `k`.  The only systematic collision is
that every role has its diagonal component at the same standard time
`k`; those colliding components are exactly

```text
(g_0 o T^k,...,g_(r-1)o T^k).                       (6.9)
```

Every proper subfamily of (6.9) is independent, and different `k` use
independent Bernoulli symbols.  All off-diagonal components are
independent standard Gaussian noises.  It follows that every proper
family of the stationary role processes has product law.  The one-role
claim also follows from Proposition 6.1.

To see that the full joining is not product, put

```text
Z_b=g_b,
E_b=(r-1)^(-1/2)sum_(a!=b)
        U^(N(c_b-c_a))g_a.                           (6.10)
```

For each `N`, the `E_b` are independent standard normals, independent of
the full special vector `Z=(Z_b)`, because all directed differences are
distinct and nonzero.  At time zero,

```text
y_(b,N)=r^(-1/2)Z_b+sqrt((r-1)/r)E_b.               (6.11)
```

If the vector in (6.11) had product standard-normal law, its
characteristic function would imply

```text
phi_Z(t/sqrt(r))=exp[-(2r)^(-1)sum_bt_b^2],          (6.12)
```

because the independent-noise Gaussian factor in the characteristic
function is everywhere nonzero.  Equation (6.12) would make `Z` a
product Gaussian vector, contradicting the Haar relation in (6.1).
Thus the full joining is nonproduct; it is non-Gaussian because a
Gaussian vector with all pair marginals product would itself be product.
The internal-power assertion is the definition (6.7).  QED.

This construction already has commuting powers of one mixing
automorphism, individually Gaussian stationary factors, and product law
on every proper family.  It is not a countermodel to the physical
hierarchy: the observable `x_N` in (6.3) contains the offsets
`-n_(a,N)` before the internal role powers are applied.  Those powers
re-align deliberately planted tracks.  In R-468 the new outer row is
taken after the old depth statistic has been fixed, and the suffix-cell
conditioning proves the exact fresh regression.  Theorem 6.2 therefore
isolates chronology/provenance, rather than Gaussian marginal structure
or hyperpower commutativity, as an indispensable remaining input.

---

## 7. Consequence for the `K_d` route

The stationary spatialization theorem gives genuine information: after
unbounded-arity diagonalization, every fixed collection of ordinary
shifts of the complete-grid polynomials has the law of a mixing Gaussian
action.  Proposition 2.1 gives genuine origin information at fixed
arity: every old-face component of the quadratic statistic is attenuated
by `r^(-1)`, and Proposition 3.1 confines a persistent `K_d` to the fresh
orthogonal shell.

These statements do not overlap in the direction required to kill
`K_d`.

* The R-463 Gaussian limit keeps every shift standard while the polynomial
  depth tends to infinity.  A physical realization of `K_d` chooses a
  new outer row only after the depth-`d` statistic has been fixed, and a
  final diagonal makes those outer shifts hyperintegers relative to the
  moving statistic.
* The exact complete-grid/Rajchman construction in Section 5 proves that
  even local equality with a mixing Gaussian process and a fresh lag
  beyond the polynomial support do not make this diagonal tight.
* In the actual least-order hierarchy, proper role marginals eliminate
  the two-point version of the Section 5 stress.  If the internal copies
  of the Gaussian limit formed a jointly Gaussian joining, pairwise
  product marginals would indeed force their full product.  But local
  Gaussianization proves Gaussianity inside each standard factor; it
  does not prove that the joining of several internally shifted factors
  is Gaussian.  A nonzero `K_d` is exactly a non-Gaussian top coupling of
  individually Gaussianized tail factors.
* Formula (3.5) shows that fixed-face regression cannot repair this:
  persistent mass is regenerated in `e_d`, and both entries of the
  coefficient (3.5) move weakly into the newest shell.

Thus the strongest surviving compactness statement is the exact
decomposition (3.5), not decay of its fresh term.  A successful
continuation of this route would need an additional theorem peculiar to
off-diagonal limits which makes the **joint internal coupling** Gaussian,
or makes the fresh-shell response compact uniformly in depth.  Neither
property follows from twofold mixing, local Gaussian process convergence,
Rajchman spectrum, literal complete-grid factorization, or chronological
freshness alone.

## 8. Audit

1. All limits in Theorem 1.1 use ordinary finite Koopman polynomials and
   fixed standard shifts.  No hyperinteger is inserted before the local
   weak limit.
2. Proposition 2.1 does **not** assume proper-product outer slabs.  Its
   arbitrary old-face test is conditioned on one/two suffix cells;
   ordinary/product mixing and the proper `{0,a,b}` base-row marginal
   remove every nonzero outer letter exactly as in R-468.
3. Proposition 3.1 uses both the forward and adjoint certified R-151
   reduction identities.  It does not replace a compression identity by
   a reducing identity.
4. The Riesz-product stress is one fixed standard mixing Gaussian
   automorphism.  Its spectral measure is Rajchman because the largest
   factor coefficient is `O(M_N^(-1))`, even though the aggregate moving
   coefficient is nonzero.
5. The fresh lag satisfies `H_N>diam(supp p_N)`; the failure is not caused
   by reusing a digit scale.
6. Section 5 is not asserted to be a bad off-diagonal joining and does not
   contradict multiple mixing of the Gaussian automorphism.  The
   observable changes with `N`.  It falsifies only the proposed
   standard-to-internal compactness inference.
7. The remaining fresh-shell assertion is not declared standard or
   technical.  It is precisely the top coupling left in (3.5).
