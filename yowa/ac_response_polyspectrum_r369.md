# R-369 — Absolutely continuous response bands: direct-integral normal form and the graph-origin gap

## 0. Scope and verdict

Let

```text
r=s+1>=3
```

be the least possibly failed mixing order of an invertible probability
automorphism `(X,mu,T)`.  After taking an ordinary pairwise-separated graph
cluster, let `lambda` be a nonproduct self-joining whose every proper
marginal is product.  On

```text
H=L2_0(X,mu),                 V=U^(tensor s) on H^(tensor s),   (0.1)
```

write the target-to-complement top cochannel as

```text
C:H->H^(tensor s),            C U=V C.                         (0.2)
```

Host's theorem, used contrapositively, says that the centered maximal
spectral type `sigma` of `U` has a nonzero absolutely continuous part.  The
proposed continuation is to localize (0.2) on that band, disintegrate `C`
over Lebesgue cyclic subspaces, and obtain a Schatten, Carleson, Hardy, or
polyspectral estimate which creates a fixed two-point obstruction.

The exact outcome is negative, with two concrete positive theorems and two
quantified failure points.

1. Host gives

   ```text
   H_ac(U)!=0,                                                   (0.3)
   ```

   but does not give

   ```text
   C H_ac(U)!=0.                                                (0.4)
   ```

   R-160/R-247 give a nonzero common anchor/convolution submeasure, but it
   may be wholly singular even when the maximal type is mixed.  The mixed
   Rajchman convolution-equivalence model of R-341 realizes this failure
   exactly at the unitary level.
2. Every intertwiner in (0.2) has an operator-valued spectral
   disintegration

   ```text
   C=integral_T^direct-sum C(z) dxi(z),                           (0.5)
   ```

   over a common scalar spectral measure.  On one simple Lebesgue source
   band and `s` simple Lebesgue leaf bands, Haar fiber coordinates give the
   sharper normal form

   ```text
   (D f)(z,w)=a(z,w)f(z),
   a in L-infinity(T_z;L2(T^(s-1)_w)).                            (0.6)
   ```

   Conversely every such measurable field is an intertwiner.  Covariance
   supplies no analyticity or regularity in `z` beyond essential
   boundedness of the fiber norm.
3. There is a sharp Schatten theorem in the opposite direction:

   ```text
   ||C||_ess=||C||.                                             (0.7)
   ```

   Hence a nonzero response is never compact and belongs to no finite
   Schatten class.  In (0.6),

   ```text
   D*D=M_alpha,       alpha(z)=||a(z,.)||_2^2.                   (0.8)
   ```

   The measure `alpha dm` is the only automatic boundary-Carleson datum;
   this is just boundedness of `D`.  Every resulting fixed two-point tail
   is a Fourier coefficient of an `L1` density and tends to zero in both
   signed directions.  It may vanish at every nonzero lag, as in stationary
   noisy parity.
4. The limiting joining does have an honest root-lattice spectral measure:
   for fixed tests its translated response is a coefficient of the
   `Z^s` tensor representation.  This must not be confused with the raw
   higher correlation of the diagonal joining.  R-230 proves that the
   latter need not belong to `B(Z^s)` even for a Bernoulli system.
5. Off-diagonal graph origin does not pass a hidden operator bound to the
   limit.  At each finite graph row the multilinear pullback

   ```text
   f_1 tensor ... tensor f_s
      |-> P_0 product_i U^(d_i)f_i                              (0.9)
   ```

   is unbounded from `H^(tensor s)` to `H`; its norm ratio on centered
   indicators of mass `epsilon` grows as

   ```text
   epsilon^((1-s)/2).                                         (0.10)
   ```

   Only fixed bounded tensors converge.  Moreover, if
   `Delta_(v_m)->lambda`, then

   ```text
   Delta_(v_m+h)->B_h lambda                                  (0.11)
   ```

   ordinarily for each fixed `h`, but convergence is maximally nonuniform:
   at `h=-v_m` the left side is `Delta`, while the right side tends to
   product.  Thus no global polyspectral or operator norm can be moved from
   the limit orbit back to the coupled original indices.

The zero-entropy horocycle map, the R-341 mixed Rajchman representation,
and the stationary noisy-parity channel test the three distinct gaps.
No stress is called a multiple-mixing counterexample.  A positive spectral
continuation would require a new same-power graph theorem proving (0.4)
and imposing genuine fiber regularity before the graph limit; neither
follows from Host's band, covariance, positivity, or the known ordinary
composition limits.

---

## 1. The Host band and the first localization gap

### 1.1 The top cochannel retained by a bad cluster

Let the graph row be normalized as

```text
v_m=(0,d_(1,m),...,d_(s,m)),
min_(i!=j)|d_(i,m)-d_(j,m)|->infinity,                 (1.1)
```

with no ordering or sign restriction, and suppose

```text
Delta_(v_m)->lambda                                    (1.2)
```

ordinarily.  Every proper marginal of `lambda` is product by minimality of
`r`.  If

```text
Q:H^(tensor s)->H,
QF=E_lambda(F(x_1,...,x_s)|x_0),                       (1.3)
```

then `Q` is a contraction and

```text
Q V=U Q.                                               (1.4)
```

Put `C=Q*` on centered spaces.  For bounded centered tests,

```text
<C f_0,f_1 tensor ... tensor f_s>
 =integral conjugate(f_0(x_0)) product_(i=1)^s f_i(x_i)
      d lambda.                                       (1.5)
```

Thus `C U=V C`, `||C||<=1`, and `C!=0` exactly when the pure-top joining
is nonproduct.  Equation (1.2) means precisely that the right side of
(1.5) is the ordinary limit of

```text
integral conjugate(f_0) product_i U^(d_(i,m))f_i dmu  (1.6)
```

for each one fixed bounded tensor.  It does not yet give convergence of
operators on a Hilbert unit ball.

The proper-product marginals are also what place the range in the top
Hoeffding sector: `Q` kills every nonempty proper tensor sector, hence
`C H` is contained in `H^(tensor s)` rather than merely in
`L2(mu^s)`.

### 1.2 What Host's contrapositive says

Let `sigma` be a probability representative of the centered maximal
spectral type of `U`, and write

```text
sigma=sigma_ac+sigma_s                                  (1.7)
```

relative to Haar probability `m`.  Host's pairwise-independent-joining
theorem implies

```text
lambda!=Pi  =>  sigma_ac!=0.                           (1.8)
```

Let `P_ac` and `P_s` be the corresponding reducing spectral projections.
The content of (1.8) is only

```text
P_ac H!=0.                                             (1.9)
```

It gives no positive lower bound for

```text
delta_ac=||C P_ac||,                                   (1.10)
```

and in particular does not say `delta_ac>0`.

This is not a wording issue.  R-160 and R-247 prove that a bad response
produces a fixed nonzero measure `rho` such that, for suitable anchor and
remote tests,

```text
rho<<sigma_(f_0),
rho<<sigma_(f_1)*...*sigma_(f_s).                      (1.11)
```

The conclusion is spectral overlap.  From `sigma_ac!=0` one cannot infer

```text
rho_ac!=0.                                             (1.12)
```

A maximal type can have an unused Lebesgue summand while the common
submeasure in (1.11) lies on its singular summand.  Section 6.1 gives an
exact Rajchman representation with `delta_ac=0`.

### 1.3 Spectral bands are not measurable factors

The projection `P_ac` is self-adjoint and commutes with `U`.  A factor
projection `E_A`, by contrast, is positive, unital, an `L-infinity`
contraction, and has a multiplicatively closed lattice range.  In general
`P_ac` has none of the latter properties.  In particular,

```text
f,g in H_ac  -/->  fg in constants direct-sum H_ac,    (1.13)
```

and `P_ac f` need not be bounded when `f` is bounded.

Consequently one cannot condition `lambda` onto an ``AC factor'', replace
every role test by its AC projection, or reapply Host to `P_sH`.  The
singular subspace is not a probability subsystem.  This is exactly the
Hilbert-versus-spatial distinction isolated in R-216.  R-359 gives the
parallel relative warning: an output may lie in the full relative Pinsker
algebra while belonging to no nontrivial finite-rank relative module.
Neither a spectral nor a module projection manufactures a measurable
factor carrying the desired multiplication.

---

## 2. Operator-valued spectral disintegration

The following statement is the complete information supplied by (0.2).

### Theorem 2.1 (direct-integral normal form)

Let `U` on `H` and `V` on `K` be unitary operators, and let

```text
C:H->K,                 C U=V C.                       (2.1)
```

Choose one finite measure `xi` dominating scalar maximal spectral types of
both representations.  There are direct-integral realizations

```text
H=integral_T^direct-sum H_z dxi(z),
K=integral_T^direct-sum K_z dxi(z),                    (2.2)

(U f)(z)=z f(z),             (V F)(z)=z F(z),          (2.3)
```

where a fiber is allowed to be zero.  In these realizations there is a
measurable essentially bounded field

```text
C(z):H_z->K_z                                         (2.4)
```

such that

```text
(C f)(z)=C(z)f(z),
||C||=essential-sup_z ||C(z)||.                        (2.5)
```

Moreover

```text
C* C=integral_T^direct-sum C(z)*C(z) dxi(z).           (2.6)
```

#### Proof

Equation (2.1) first gives the same identity for Laurent polynomials.
Uniform approximation gives it for continuous functional calculus, and
the bounded Borel functional calculus then gives

```text
C E_U(A)=E_V(A)C                                      (2.7)
```

for every Borel set `A`.  Thus `C` is a module map for the diagonal
algebra `L-infinity(xi)`.  The decomposability theorem for direct integrals
gives (2.4)--(2.5), and taking adjoints fiberwise gives (2.6).  QED.

### Corollary 2.2 (total-frequency band preservation)

The cochannel preserves the Lebesgue decomposition for the **diagonal**
spectral variable:

```text
C H_ac(U) subset H_ac(V),
C H_s(U) subset H_s(V).                                (2.8)
```

Indeed, if the scalar spectral measure of `f` vanishes on a Borel set,
(2.7) makes the spectral measure of `Cf` vanish there as well.

For `V=U^(tensor s)`, (2.8) concerns the product frequency

```text
z=z_1...z_s.                                          (2.9)
```

It does **not** say

```text
C H_ac(U) subset H_ac(U)^(tensor s).                  (2.10)
```

Tensor products of singular bands may have an absolutely continuous
convolution, and mixed tensors may lie in `H_ac(V)`.  Thus even a proof of
`C P_ac!=0` would not localize the individual remote roles on measurable
Lebesgue factors or even on the tensor of their Hilbert AC bands.

### Theorem 2.3 (simple Lebesgue-band normal form)

Let `L_0,L_1,...,L_s` be reducing simple Lebesgue cyclic subspaces for
`U`, each identified with `L2(T,m)` and `U=M_z`.  Put

```text
D=P_(L_1 tensor ... tensor L_s) C|L_0.                (2.11)
```

After the Haar-preserving change of variables

```text
(z,w_1,...,w_(s-1))
 |->(w_1,...,w_(s-1),z/(w_1...w_(s-1))),              (2.12)
```

the target is

```text
L2(T_z;L2(T^(s-1)_w)),
V=M_z.                                                 (2.13)
```

There is a unique measurable field

```text
a_z in L2(T^(s-1)),
essential-sup_z ||a_z||_2<infinity,                    (2.14)
```

such that

```text
(D f)(z,w)=a_z(w)f(z).                                 (2.15)
```

Conversely every field in (2.14) defines an intertwiner.  One has

```text
||D||=essential-sup_z ||a_z||_2,
D*D=M_alpha,
alpha(z)=||a_z||_2^2.                                  (2.16)
```

#### Proof

The coordinate map (2.12) sends Haar measure on `T times T^(s-1)` to Haar
measure on `T^s` and turns multiplication by `z_1...z_s` into multiplication
by `z`.  The source fiber over `z` is one-dimensional and the target fiber
is `L2(T^(s-1))`.  Apply Theorem 2.1.  A linear map from `C` to the target
fiber is multiplication by one vector `a_z`; (2.16) follows by direct
integration.  The converse is immediate.  QED.

Formula (2.15) is the requested operator-valued disintegration.  Its
crucial feature is its lack of hidden smoothness: covariance permits every
essentially bounded measurable `L2`-valued field.  It supplies no Hardy
half-plane, boundary regularity, or preferred fiber vector.

The full joining operator is Markov, but its centered top block is not a
positive map between pointwise ordered algebras: the source and target top
Hoeffding sectors contain no constants and are not algebras.  Hence Markov
positivity does not turn `a_z` into a positive scalar density or an
analytic transfer function.  Section 6.2 tests this with a genuinely
positive joining.

Host supplies a nonzero AC band, not necessarily full Haar type.  If a
cyclic AC measure is `w dm`, then for some `k` the set
`{1/k<=w<=k}` has positive measure.  Restricting to such reducing pieces
and reweighting gives the same statement over `L2(E,m)`; with several leaf
bands one disintegrates their weighted product over (2.9).  Zero fibers are
allowed outside the resulting support.  Thus the full-Haar formulation of
Theorem 2.3 is a normal form, not an extra conclusion silently attributed
to Host.

---

## 3. Schatten, Carleson, Hardy, and fixed two-point coefficients

### Theorem 3.1 (maximal essential norm)

If `U|H` is weakly mixing and `C U=V C`, then

```text
||C||_ess=||C||.                                       (3.1)
```

Consequently

```text
C in S_p for some 0<p<infinity  =>  C=0.              (3.2)
```

#### Proof

Put `P=C*C`.  It is positive and commutes with `U`.  If
`||C||_ess<||C||`, choose `t` strictly between their squared values.  The
spectral projection

```text
E=1_(t,infinity)(P)                                    (3.3)
```

is nonzero and finite dimensional: above the essential norm the spectrum
of a positive operator consists only of isolated eigenvalues of finite
multiplicity.  Since `P` commutes with `U`, the range of `E` is a nonzero
finite-dimensional `U`-invariant subspace.  Weak mixing excludes such a
subspace in `H=L2_0`.  This proves (3.1).  Every finite Schatten-class
operator is compact, giving (3.2).  QED.

Thus a nonzero graph-cluster response has the opposite of Schatten
regularity.  A proof that graph origin placed it in any `S_p` would indeed
close the problem, but it would already prove `C=0`; Sections 4--5 identify
why no such estimate passes from the finite graph rows.

### Corollary 3.2 (the Lebesgue column is noncompact)

If the field in Theorem 2.3 is nonzero, then `D` is not compact.  More
quantitatively, there are `epsilon>0`, pairwise disjoint Borel sets `E_j`
of positive measure, and unit vectors

```text
f_j=1_(E_j)/sqrt(m(E_j))                              (3.4)
```

such that the `Df_j` are orthogonal and

```text
||Df_j||>=epsilon.                                    (3.5)
```

#### Proof

Some level set `{z:alpha(z)>=epsilon^2}` has positive Haar measure.
Split its nonatomic measure into countably many positive pieces and use
(2.15)--(2.16).  Disjoint total-frequency supports make the images
orthogonal.  QED.

This is also the direct-integral reason for the singular delta constraint
in frequency: a nonzero intertwiner is supported on
`z=z_1...z_s`.  It cannot have an ordinary Hilbert--Schmidt kernel on
`T^(s+1)`.

### 3.3 The exact Carleson content

Equation (2.16) gives

```text
0<=alpha in L-infinity(m),
integral |p|^2 alpha dm <=||D||^2 integral |p|^2 dm    (3.6)
```

for every analytic polynomial `p`, and indeed for every `L2` function.
Thus `alpha dm` is a boundary Carleson measure with norm at most
`||D||^2`.  This is a reformulation of boundedness, not an additional
consequence of graph origin.

On a positive level set of `alpha`, normalized restrictions give (3.4)--
(3.5).  Hence the corresponding boundary measure is not a vanishing
Carleson measure unless `D=0`; a compact Carleson embedding cannot encode a
nonzero response.

### 3.4 No Hardy conclusion from bilateral covariance

The field `z|->a_z` in (2.14) may be any measurable field.  Taking

```text
a_z=psi(z)e                                             (3.7)
```

with one fixed unit fiber vector `e` and an arbitrary unimodular
`psi in L-infinity(T)` already gives every possible two-sided measurable
phase.  Such a `psi` need not be the boundary value of an analytic Hardy
function.  The covariance relation uses the bilateral unitary and Laurent
polynomials; it distinguishes no positive cone.  Reflection of a signed
row reverses any proposed Hardy cone.

Even adding analyticity would not extract a lower-order obstruction.  The
constant field in the noisy-parity stress is in every usual Hardy class and
passes (3.6) sharply, while all nonzero-lag two-point coefficients vanish.

### Proposition 3.3 (what the fiber norm produces)

For `f,g in L2(T,m)` in Theorem 2.3,

```text
<D f,V^n D g>
 =integral_T z^n alpha(z) conjugate(f(z))g(z) dm(z),   (3.8)
```

up to the harmless inner-product convention.  Therefore

```text
<D f,V^n D g>->0              as |n|->infinity.       (3.9)
```

The same coefficient equals a fixed two-point coefficient on the source,
because `D*D` commutes with `U`.  It is nonzero at lag zero for a suitable
`f` when `D!=0`, but this is not a mixing obstruction.  It need not be
nonzero at any nonzero lag: `alpha` may be constant.

#### Proof

Use (2.15), integrate first over the fiber, and apply the
Riemann--Lebesgue lemma to the `L1` density
`alpha conjugate(f)g`.  QED.

Thus AC localization makes every fixed pair tail decay.  It does not turn
the top response into a nondecaying two-point coefficient.

---

## 4. Which polyspectral measure exists

### 4.1 The cluster joining has a root spectral measure

For `g=(g_1,...,g_s) in Z^s`, let

```text
W_g=U^(g_1) tensor ... tensor U^(g_s).                 (4.1)
```

For fixed `f_0 in H` and `F=f_1 tensor ... tensor f_s`, the translated
cluster correlation is

```text
Phi_lambda(g)=<C f_0,W_g F>.                           (4.2)
```

This is an honest coefficient of the unitary representation `W` of
`Z^s`.  Therefore there is a finite complex measure

```text
nu_(lambda;f_0,F) on T^s                               (4.3)
```

such that

```text
Phi_lambda(g)=integral_(T^s) product_i z_i^(g_i)
                         dnu_(lambda;f_0,F)(z),         (4.4)
```

and

```text
||nu_(lambda;f_0,F)||_TV<=||C f_0||_2||F||_2.          (4.5)
```

Indeed, with `E_W` the joint spectral measure, put
`nu(A)=<E_W(A)C f_0,F>` and use Cauchy--Schwarz over finite Borel
partitions.

If every `f_i` belongs to an AC cyclic subspace of its individual role,
then the spectral measure of `F` for `W` is absolutely continuous with
respect to `m^s`.  Cauchy--Schwarz for spectral projections gives

```text
nu_(lambda;f_0,F)<<m^s.                                (4.6)
```

Its density is `L1`, so (4.2) tends to zero when `g` leaves finite subsets
of `Z^s`.  This is a valid polyspectral statement for the **fixed cluster
joining**.

### 4.2 The raw higher correlation need not have a measure

The raw correlation of the diagonal system is

```text
Phi_Delta(g)
 =integral conjugate(f_0) product_i U^(g_i)f_i dmu.    (4.7)
```

It is not generally a Hilbert coefficient on `Z^s`: pointwise
multiplication on one copy of `X` is not a bounded map from the Hilbert
tensor product.  R-230 constructs one fixed Bernoulli automorphism and
fixed centered bounded tests for which, already at `s=2`,

```text
Phi_Delta in c_0(Z^2) but Phi_Delta notin B(Z^2).       (4.8)
```

Hence (4.7) is not in general the Fourier transform of a finite
polyspectral measure.  Absolute continuity, countable Lebesgue spectrum,
positivity of the probability state, and even all-orders Bernoulli mixing
do not change (4.8).  Padding by constant roles gives the same obstruction
at higher arity.

There is no contradiction between (4.4) and (4.8): the cluster response is
a bounded conditional-expectation operator because its remote marginal is
product; the diagonal joining at a finite graph stage has a singular
remote marginal and no such Hilbert operator.

### Proposition 4.1 (ordinary local convergence is not uniform)

Suppose (1.2) holds.  Then for every fixed `h in G=Z^(s+1)/Z1`,

```text
Delta_(v_m+h)->B_h lambda                              (4.9)
```

ordinarily.  Nevertheless, for any compatible metric `d` on the joining
space,

```text
liminf_m sup_(h in G)
 d(Delta_(v_m+h),B_h lambda)>=d(Delta,Pi)>0.           (4.10)
```

#### Proof

Fixed translation is continuous, giving (4.9).  In (4.10) choose the
coupled translate `h_m=-v_m`.  Then

```text
Delta_(v_m+h_m)=Delta.                                 (4.11)
```

Since `lambda` has all proper marginals product and `-v_m` leaves finite
subsets of `G`, the all-direction escape theorem gives

```text
B_(-v_m)lambda->Pi.                                    (4.12)
```

For completeness, normalize an arbitrary escaping translate by its zeroth
coordinate and pass to a subsequence on which every remaining coordinate
is either constant or escapes in absolute value.  The constant and
escaping role sets are both proper.  Their `lambda`-marginals are product;
twofold mixing makes the tensor of the escaping tests converge weakly to
the tensor of their means, while the constant block stays fixed.  This
proves (4.12) for both signs without pairwise separation of the translating
vector.

Take the limit in the metric.  The diagonal and product joinings are
distinct in the nontrivial hypothetical system.  QED.

Thus the finite measures in (4.3) describe every fixed translate of the
limit, but no bound on them is uniform in the moving inverse translate
which remembers graph origin.  Replacing fixed `h` by `h_m=-v_m` is the
same-index/iterated-limit exchange, not a spectral argument.

---

## 5. The graph-stage Hilbert map is unbounded

The failure in Section 4 has an operator-level form which can be quantified
without any hypothetical counterexample.

### Theorem 5.1 (diagonal restriction blow-up)

Assume `(X,mu)` is nonatomic and `s>=2`.  For any integers
`d_1,...,d_s`, define on bounded centered elementary tensors

```text
M_d(f_1 tensor ... tensor f_s)
 =P_0 product_(i=1)^s U^(d_i)f_i,                     (5.1)
```

where `P_0` subtracts the mean.  Then `M_d` has no bounded extension

```text
H^(tensor s)->H.                                      (5.2)
```

More precisely, for every sufficiently small `epsilon>0` there is an
elementary tensor `F_epsilon` with

```text
||M_d F_epsilon||_2 / ||F_epsilon||_2
  asymptotic-to epsilon^((1-s)/2).                    (5.3)
```

#### Proof

Choose `A` with `mu(A)=epsilon` and put

```text
h_epsilon=1_A-epsilon,
f_i=U^(-d_i)h_epsilon.                                (5.4)
```

Then each `f_i` is centered and

```text
||F_epsilon||_2
 =product_i||f_i||_2
 =[epsilon(1-epsilon)]^(s/2).                         (5.5)
```

All moving powers cancel in the output:

```text
M_d F_epsilon=P_0(h_epsilon^s).                       (5.6)
```

The function `h_epsilon` equals `1-epsilon` on `A` and `-epsilon` off
`A`.  Direct computation gives

```text
||P_0(h_epsilon^s)||_2^2=epsilon+O(epsilon^2)          (5.7)
```

as `epsilon->0` (with `s` fixed).  Dividing (5.7) by (5.5) proves (5.3)
and the unboundedness.  QED.

The tests in (5.4) move with the finite graph row.  Therefore they do not
contradict lower-order mixing, which controls each fixed list of
observables.  They show exactly why the bounded cluster response cannot be
obtained as a weak-operator limit of uniformly bounded graph-stage maps on
`H^(tensor s)`.

### Corollary 5.2 (no inherited ideal or kernel norm)

Equation (1.6) supplies convergence of the scalar forms

```text
<f_0,M_(d(m))F>                                       (5.8)
```

for each fixed bounded `f_0,F`.  Theorem 5.1 rules out the uniform
boundedness needed to extend (5.8) to an operator topology.  A fortiori no
uniform Schatten norm, Hilbert--Schmidt kernel, vanishing-Carleson norm, or
operator-valued Hardy bound is inherited from the finite graph rows by
compactness.

Any proof of such a bound must use a new estimate which prevents the
moving cancellation (5.4).  Qualitative mixing and pairwise separation do
not provide that estimate.

---

## 6. Mandatory stresses

### 6.1 R-341 mixed Rajchman convolution equivalence

Let `beta` be the symmetric singular Rajchman probability from R-341 with

```text
beta^(*n) equivalent beta             for every n>=2, (6.1)
```

and let

```text
sigma_a=a m+(1-a)beta,                 0<a<1.          (6.2)
```

Then `sigma_a` is mixed Rajchman and

```text
sigma_a^(*n) equivalent sigma_a        for every n>=2. (6.3)
```

Let `U=M_z` on `H=L2(sigma_a)` and `V=U^(tensor s)`.  Choose a Haar-null
set `N` carrying `beta`.  By (6.1), the restriction of the maximal type of
`V` to `N` is equivalent to `beta`.  Direct-integral multiplicity therefore
gives an isometric intertwiner

```text
J:L2(beta)->E_V(N)H^(tensor s).                        (6.4)
```

After the canonical constant rescaling identifying
`P_NL2(sigma_a)` with `L2(beta)`, extend it by zero on the Haar band:

```text
C=J P_N.                                              (6.5)
```

Then

```text
C U=V C,
||C||=||C||_ess=1,
C!=0,
C P_ac=0.                                             (6.6)
```

This realizes exactly the failure of (0.4) while retaining a nonzero AC
maximal band, Rajchman decay, top-tensor covariance, and even equivalence
with every convolution power.  It is a unitary-representation stress, not
a positive Markov cochannel and not an off-diagonal joining.  Its role is
to prove that Host plus the R-160 overlap cannot localize the defect without
new spatial information.

### 6.2 Stationary noisy parity on a Lebesgue band

Let `T` be the fair two-sided Bernoulli shift and, independently at every
time, put on the `r=s+1` role signs the law

```text
2^(-r)(1+rho product_(i=0)^s x_i),       0<|rho|<1.    (6.7)
```

The resulting stationary joining `lambda_rho` has every proper role
process family product.  For a nonempty finite `A subset Z`, write

```text
chi_A(x)=product_(t in A)x_t.                          (6.8)
```

Its top cochannel is diagonal on the Walsh basis:

```text
C chi_A=rho^|A| chi_A^(tensor s).                     (6.9)
```

In particular the first chaos

```text
L_1=closure span{chi_{ {t} }:t in Z}                  (6.10)
```

is a simple Lebesgue cyclic subspace, and

```text
C|L_1=rho J,
J chi_{ {t} }=chi_{ {t} }^(tensor s).                 (6.11)
```

In the coordinates of Theorem 2.3 this is the constant field

```text
a_z(w)=rho,
alpha(z)=|rho|^2.                                     (6.12)
```

Consequently the channel simultaneously has

```text
pure Lebesgue localization,
an H-infinity constant multiplier,
the sharp boundary-Carleson estimate,
||C||=||C||_ess=|rho|,
C notin S_p for every finite p.                        (6.13)
```

Yet every two-role marginal is product.  In particular no cross-role
centered two-point coefficient exists at any lag, and on the base first
chaos

```text
<chi_{ {0} },U^n chi_{ {0} }>=1_(n=0).                (6.14)
```

Thus even the strongest elementary Hardy/Carleson version of the AC
normal form does not extract a nonzero remote pair coefficient.

For cylinder Walsh tests, a translated top moment is nonzero only when the
finitely many shifted time sets in all roles coincide.  Hence, ordinarily,

```text
B_g lambda_rho->Pi            as g leaves finite subsets
                              of Z^r/Z1,               (6.15)
```

with arbitrary signs.  The model is an actual positive stationary
proper-product channel with one common coordinate action.  It is not an
off-diagonal graph cluster of that Bernoulli shift, which mixes of all
orders.  The missing tag is exactly the singular graph-to-boundary origin.

### 6.3 Zero-entropy horocycle with countable Lebesgue spectrum

Let `T` be the time-one map of the classical horocycle flow on a compact
hyperbolic surface.  As recorded in R-216,

```text
T is mixing,
h_mu(T)=0,
L2_0(T) has countable Lebesgue spectrum,                (6.16)
```

while the relevant strong homoclinic group is trivial.  The whole centered
space is `H_ac`, not merely a small band.  Nevertheless the system has no
nontrivial Bernoulli factor and no nontrivial Gaussian factor; the AC
projection supplies neither positivity nor a multiplicatively closed
range.  Marcus's theorem says that this horocycle map is mixing of all
orders, so every separated graph cluster is product.

This stress has no nonzero graph-cluster cochannel, deliberately.  It
shows that even the strongest possible version of Host's output does not
produce the measurable factor, entropy, homoclinic symmetry, or bounded
coordinate algebra needed to spatialize Theorem 2.3.  Countable Lebesgue
spectrum is a Hilbert statement only.

### 6.4 R-230 as the raw-polyspectrum stress

The Bernoulli construction of R-230 has countable Lebesgue spectrum and
fixed centered bounded observables, but its three-point array satisfies
(4.8).  It includes all signed integer pairs and ordinary `c_0` decay.
Therefore neither a finite polyspectral measure nor an operator-valued
Fourier--Stieltjes lift may be inferred from AC spectrum plus genuine
commutative multiplication.  The valid measure is (4.3), after passing to
the proper-product cluster response, not before.

---

## 7. Comparison with the preceding spectral routes

1. **R-160.**  The fixed common submeasure in (1.11) is retained.  R-369
   identifies the missing next implication precisely as
   `rho_ac!=0`, or equivalently a nonzero AC piece of the particular
   response, rather than mere `sigma_ac!=0` for the ambient maximal type.
2. **R-216.**  Host's contrapositive and the horocycle stress are used with
   their exact scope.  No AC spectral projection is called a factor, and no
   external Gaussian system is spatialized inside `X`.
3. **R-230.**  Only the root coefficient of the fixed joining is called
   Fourier--Stieltjes.  The raw higher correlation (4.7) is not assigned a
   polyspectral measure.
4. **R-247.**  Its weak remote-product shadow and convolution domination
   agree with (1.11).  The direct integral describes that one-dimensional
   diagonal spectral shadow; it does not turn the full cumulant array into
   a positive-definite kernel.
5. **R-341.**  Mixed Rajchman convolution equivalence supplies the exact
   `C P_ac=0` representation stress.  Equivalence of spectral types gives
   no uniform Radon--Nikodym, fiber, or Schatten estimate.
6. **R-359.**  The relative compact/Pinsker cancellation reinforces the
   spatial boundary: Hilbert or module decompositions need not yield a
   compact Haar family or a measurable factor retaining the sharp output.

---

## 8. Signed ordinary-limit and quantifier audit

1. Representatives of `G=Z^r/Z1` are normalized by one common time shift,
   never by assuming all entries positive.  Every occurrence of escape is
   in absolute value.
2. The functional calculus in Section 2 is bilateral and uses Laurent
   polynomials.  No Hardy positive cone is inserted after the fact.
3. Equations (1.2), (4.9), (4.12), and (6.15) are ordinary sequential
   limits.  No Cesaro, density-one, ultrafilter, or radial boundary limit is
   substituted.
4. In (4.9), `h` is fixed before `m->infinity`.  Equation (4.10) records
   explicitly why the coupled choice `h=-v_m` cannot be inserted into that
   limit.
5. The spike tests in Theorem 5.1 move with the graph row and are used only
   to disprove a uniform operator bound.  They are never passed through a
   qualitative mixing limit as if fixed.
6. The R-341 example is labeled representation-level; noisy parity is a
   positive stationary proper-product joining but not a graph cluster; the
   horocycle map has the full AC/zero-entropy package but no defect.
7. The finite measure (4.3) belongs to the cluster response.  R-230's raw
   diagonal correlation is never declared Fourier--Stieltjes.

---

## 9. Exact endpoint

The AC spectral branch proves the following conditional theorem.

```text
if the particular top cochannel has a nonzero simple all-leaf Lebesgue
compression, then it has the measurable-column form (2.15), is maximally
noncompact, has only the tautological boundary-Carleson estimate, and all
fixed two-point tails extracted from C*C vanish.                       (9.1)
```

For the actual hypothetical response, Theorem 3.1 already shows that a
Schatten conclusion would force product.  The first unavailable estimate
is not a difficult Schatten exponent: it is any bounded finite-stage
Hilbert operator from which an ideal norm could pass.  Theorem 5.1 shows
that this operator is unbounded with the explicit ratio (5.3).

The first two genuinely new assertions which could reopen the route are

```text
C P_ac!=0 for the response of the same bad off-diagonal cluster;        (9.2)

an origin-sensitive regularity or cancellation identity for its fiber
field which is stable under the fixed-h ordinary limit but also controls
the coupled inverse translates h=-v_m.                                 (9.3)
```

Host, maximal spectral type, covariance, positivity of the limiting
joining, the R-160 common submeasure, and known product-limit composition
identities prove neither (9.2) nor (9.3).  The stresses in Section 6 show
that deleting the same-power graph tag makes each proposed conclusion
false.  Hence the AC-response route gives a precise direct-integral normal
form and a sharp no-Schatten theorem, but no fixed nondecaying two-point
coefficient and no multiple-mixing proof.
