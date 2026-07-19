# R-382 — Adaptive local Gowers norms, uniform rectangular sparsity, and the inverse-complexity trap

## 0. Outcome

Let `r=s+1` be a least possibly failed order and, after fixing one signed
ordering chamber, write the centered correlation on the root lattice as

```text
c(g_1,...,g_s)
 =int f_0 product_(i=1)^s U^(g_i)f_i dmu,               (0.1)
```

where all `f_i` are fixed bounded centered functions.  A bad separated
row can have `|c(v_m)|>=eta` while every pairwise difference among
`0,v_(m,1),...,v_(m,s)` tends to infinity.

This centered form loses no least-order failure.  Expanding each indicator
as its mean plus a centered part, every term omitting at least one role is
a proper-order correlation and converges by minimality (with twofold
mixing as the base case).  Hence any surviving defect is the full product
of fixed centered role functions as in (0.1).

The local-Gowers audit gives one strong origin-specific theorem, but in the
opposite direction from the proposed amplification.

> **Uniform rectangular sparsity.**  Let
> `B=I_1 times ... times I_s` be any product of integer intervals, and let
> at least one side length tend to infinity.  Then
>
> ```text
> sup_(v in Z^s) 1/|B| sum_(h in B)|c(v+h)| ->0.         (0.2)
> ```
>
> The convergence is quantitative in the ordinary two-point
> autocorrelations of one role observable and is uniform in the box
> translate, in arbitrary bounded weights on the box, and in all other
> side lengths.

This is a genuine consequence of the one-`T` multiplication formula.  It
does not hold for a generic bounded array.  It has the following exact
consequences.

1. Embed a root box in a finite cyclic group with fixed positive ambient
   density and extend `c` by zero.  For every fixed `k>=2`, all its local
   `U^k` norms tend to zero uniformly in the center `v`:

   ```text
   ||1_B c(v+.)||_(U^k)^(2^k)
      <=||c||_infinity^(2^k-1)
           E |1_Bc(v+.)| ->0.                           (0.3)
   ```

   Thus a pointwise bad spike cannot force a scale-uniform Gowers lower
   bound on any growing collision-free Cartesian cloud.
2. The same theorem applies to the R-257 nonnegative finite-partition
   Hoeffding chi-square defect `D`, because `D` is a finite sum of squares
   of correlations of the form (0.1).  Hence

   ```text
   sup_v E_(h in B)D(v+h)->0                            (0.4)
   ```

   and every fixed-order local Gowers norm of `D` also vanishes.
3. Nonnegativity retains only the degenerate cube at the central point.  On
   a finite ambient group `Q`, a single spike of height `eta` gives

   ```text
   ||eta 1_{v}||_(U^k)=eta |Q|^(-(k+1)/2^k).            (0.5)
   ```

   For fixed `k` this tends to zero.  If `k` is allowed to grow so that
   `2^k/((k+1)log|Q|)->infinity`, the norm becomes large again, but only
   because all increments of the contributing cube are zero.  An inverse
   theorem at this varying order permits degree `k-1`, and both its
   correlation threshold and complexity bound depend on `k`.  It therefore
   supplies no fixed positive coefficient of fixed complexity.
4. At `k=2` the fully quantified inverse theorem is just Fourier analysis:

   ```text
   ||a||_(U^2)>=delta
       => max_chi |E a chi|>=delta^2.                   (0.6)
   ```

   The proof of (0.2) bounds `E c(v+h)psi(h)` uniformly for **every**
   `|psi|<=1`, so in particular it kills the character in (0.6).  General
   fixed-`k` inverse theorems cannot start because of (0.3).
5. Restricting and renormalizing to a sparse bad cloud evades (0.3), but
   also leaves the setting of a scale-uniform inverse theorem on the root
   lattice.  Its ambient density tends to zero, and inverse complexity can
   encode the cloud itself.  For the diagonal subgroup spike the ambient
   `U^k` norm is exactly `alpha^((k+1)/2^k)`, where `alpha` is the subgroup
   density; relative norm one merely recovers a subgroup of index
   `alpha^(-1)->infinity`.
6. The exact scalar multiplicative derivative of `c` is a correlation on
   `2^k` **independent source replicas**.  A different same-source
   derivative factors rolewise into multiplicative derivatives of the
   `f_i`, but it is not the scalar Gowers derivative.  Confusing these two
   operations is the origin/collision error.  Neither operation lowers the
   number of role blocks.
7. A standard inverse theorem would become useful only after a fixed
   positive local norm on boxes whose side lengths tend to infinity.  If
   one instead uses generalized progressions or clouds of vanishing ambient
   density, the theorem must additionally bound, independently of `m`, the
   step vectors/Freiman embedding into `G`, the nilpotency degree, and the
   Lipschitz/alphabet complexity.  Standard inverse theorems do not bound
   those physical step vectors.  Extracting such a fixed compiler is the
   order-reduction step itself.

The diagonal-subgroup spike, WAP superlacunary markers, Riesz spikes, and
noisy-parity tables pass the sparse-cloud ledger but lack the required
one-`T` graph origin.  Polynomial phases have large fixed-order Gowers norm
only because they occupy positive density, and are excluded by (0.2) from
being an actual centered one-`T` correlation on growing Cartesian root
boxes.  Bernoulli and slow Gaussian systems satisfy (0.2); the latter show
that its quantitative modulus can be arbitrarily slow.

Thus adaptive Gowers analysis does not amplify a bad point.  The exact
surviving possibility is a sparse, row-dependent additive cloud whose
physical embedding complexity escapes.  Turning that object into a fixed
lower-order coefficient is theorem-strength unless a new cyclic graph
identity bounds the embedding independently of the bad row.

---

## 1. Signed chambers and collision-free root boxes

For an arbitrary signed separated tuple, pass to a subsequence with fixed
role ordering and apply one common time translation.  Equivalently, use
the canonical representative of

```text
G=Z^r/Z(1,...,1) ~= Z^s,
g=(0,g_1,...,g_s).                                     (1.1)
```

No positivity of the `g_i` is needed for the root-coordinate arguments.
If one wants to stay in one ordered chamber, first sort the roles and write

```text
0=g_0<g_1<...<g_s,
L(g)=min_(i<j)|g_i-g_j|.                               (1.2)
```

For the box

```text
B_N=[-N,N]^s                                           (1.3)
```

and `N<=L(g)/4`, every `g+h`, `h in B_N`, remains
pairwise separated; with a smaller harmless constant it remains in the
same ordering chamber.  Along a bad separated row one may take

```text
N_m=floor(L(v_m)/(10s))->infinity.                      (1.4)
```

Thus the local boxes used below can be both growing and entirely
collision-free.  Negative original times and interlacing are already
absorbed by the fixed ordering and the common shift.

The use of root coordinates rather than adjacent gaps is deliberate.
Independent variation of `h_i` shifts one role at a time and is the
rectangular geometry in which the one-`T` multiplication formula gives the
uniform estimate below.  Under the unimodular cumulative-gap change of
variables these boxes become fixed-rank parallelepipeds, not necessarily
axis boxes.

---

## 2. Uniform weighted rectangular sparsity

The key estimate is a weighted Wiener lemma with no rate assumption.

### Lemma 2.1 (uniformly weighted orbit averages)

Let `f in L^infinity(mu)` be centered and let `I` be any integer interval
of length `N`.  Put

```text
omega_f(N)^2
 =1/N^2 sum_(|q|<N)(N-|q|)|<f,U^qf>|.                  (2.1)
```

Then `omega_f(N)->0`, and for arbitrary weights `|w_n|<=1`,

```text
||1/N sum_(n in I) w_n U^n f||_2<=omega_f(N).           (2.2)
```

The bound is independent of the location of `I` and of the weights.

#### Proof

Expanding the square and taking absolute values gives

```text
||1/N sum_n w_nU^nf||_2^2
 <=1/N^2 sum_(n,m in I)|<f,U^(m-n)f>|
 =omega_f(N)^2.                                        (2.3)
```

Mixing and centeredness give `<f,U^qf>->0` as `|q|->infinity`.
The triangular Cesaro average in (2.1) therefore tends to zero.  QED.

### Theorem 2.2 (arbitrary-weight root-box estimate)

Let `I_i` be integer intervals of lengths `N_i` and put
`B=product_(i=1)^s I_i`.  For every `v in Z^s` and every function
`psi:B->C` with `|psi|<=1`,

```text
|1/|B| sum_(h in B) psi(h)c(v+h)|
 <=||f_0||_infinity product_(i=2)^s||f_i||_infinity
       omega_(f_1)(N_1).                               (2.4)
```

More generally, for every `1<=j<=s` the right side can be replaced by

```text
||f_0||_infinity product_(i in {1,...,s} minus {j})||f_i||_infinity
    omega_(f_j)(N_j).                                  (2.4')
```

Thus the same bound holds with any centered remote role chosen as the
averaged coordinate.  In particular, the supremum may be taken
simultaneously over `v` and over all `|psi|<=1`.

#### Proof

Fix `h'=(h_2,...,h_s)`.  The average over `h_1` inside (0.1) contains

```text
A_(h')=1/N_1 sum_(h_1 in I_1)
          psi(h_1,h')U^(v_1+h_1)f_1.                   (2.5)
```

Lemma 2.1 gives `||A_(h')||_2<=omega_(f_1)(N_1)`, uniformly
in `h'`, `v_1`, and `psi`.  Multiply by the remaining bounded role
functions, pair with `f_0`, and use `L^2`--`L^2` Holder.  Averaging the
result over `h'` gives (2.4).  QED.

Choose pointwise

```text
psi(h)=overline(c(v+h))/|c(v+h)|                       (2.6)
```

when the denominator is nonzero.  Theorem 2.2 gives

```text
sup_v 1/|B| sum_(h in B)|c(v+h)|
 <=C_f omega_(f_1)(N_1)->0.                            (2.7)
```

This proves (0.2).  Notice its strength and its limitation: it is uniform
over the moving bad center `v`, but it is an averaged density statement.
A single value `|c(v)|>=eta` has weight `1/|B|` and is fully compatible
with (2.7).

### 2.1 The finite-partition defect

For fixed finite role partitions, R-257 writes the full interaction defect
as

```text
D(g)=sum_k |c_k(g)|^2,                                 (2.8)
```

where the sum is finite and every `c_k` is a correlation (0.1) of fixed
bounded centered name functions.  Since each `c_k` is uniformly bounded,

```text
D(g)<=sum_k ||c_k||_infinity |c_k(g)|.                  (2.9)
```

Applying (2.7) term by term yields

```text
sup_v E_(h in B)D(v+h)->0                              (2.10)
```

as any chosen root-coordinate side tends to infinity.  This retains the
nonnegative chi-square defect and uses its actual fixed-partition
one-system formula, not a generic-array approximation.

---

## 3. Local Gowers norms on honest finite models

To avoid silently wrapping physical exponents, take

```text
B_N=[-N,N]^s,
Q_N=(Z/q_NZ)^s,             q_N=8N+1,                  (3.1)
```

embed `B_N` injectively in `Q_N`, and define the zero extension

```text
a_(v,N)(h)=1_(B_N)(h)c(v+h).                            (3.2)
```

The density of `B_N` in `Q_N` stays bounded above and below by constants
depending only on `s`.  A modular cube may still have a wrap relation among
representatives lying in `B_N`; no such relation is asserted to be an
integer root-lattice identity.  Each representative in `B_N` is evaluated
at its displayed physical translation and every representative outside
`B_N` has value zero.  The estimates below use only uniform vertex
marginals, so modular wrap creates no hidden dynamical equation.

For the normalized, **base-averaged** Gowers norm on `Q_N`,

```text
||a||_(U^k)^(2^k)
 =E_(x,h_1,...,h_k in Q_N)
   product_(omega in {0,1}^k) C^(|omega|)
      a(x+omega dot h).                                (3.3)
```

### Proposition 3.1 (all fixed base-averaged local Gowers orders vanish)

If `|a|<=M`, then

```text
||a||_(U^k)^(2^k)<=M^(2^k-1) E_x|a(x)|.                (3.4)
```

Consequently, for every fixed `k>=2`,

```text
sup_v ||a_(v,N)||_(U^k(Q_N))->0.                        (3.5)
```

The same conclusion holds with `D(v+h)` in place of `c(v+h)`.

#### Proof

Take the absolute value of the cube average.  Bound all vertices except
`omega=0` by `M`; the marginal of the remaining vertex `x` is uniform.
This proves (3.4).  Theorem 2.2, respectively (2.10), makes the right side
tend to zero uniformly in `v`.  QED.

This proposition is stronger than failure to find an inverse theorem: it
says that no fixed-order inverse theorem is triggered on the natural
growing collision-free boxes at all.

### Proposition 3.2 (anchored cube averages also vanish)

The anchored cube functional is different from (3.3).  For `y in Q_N`
put

```text
A_(k,y)(a)^(2^k)
 =E_(h_1,...,h_k in Q_N)
    product_(omega in {0,1}^k)|a(y+omega dot h)|.       (3.6)
```

It is not being called a Gowers norm.  If `|a|<=M`, select for example the
vertex `omega=e_1`, bound the other `2^k-1` vertices by `M`, and use that
`y+h_1` is uniform.  This gives

```text
sup_y A_(k,y)(a)^(2^k)
 <=M^(2^k-1)E_x|a(x)|.                                 (3.7)
```

Consequently, for every fixed `k`, both

```text
sup_(v,y) A_(k,y)(a_(v,N))->0                          (3.8)
```

and the analogous assertion for the zero-extended defect hold.  For a
signed or complex scalar cube, its absolute value is bounded by (3.6), so
the same conclusion holds.  This argument uses the uniform marginal of a
non-base vertex; it does not incorrectly average the fixed anchor.

### 3.1 Exact point-spike scaling and degenerate cubes

Let `Q` be any finite abelian group and `delta_v` its point mass.  Directly
from (3.3), all cube vertices equal `v` exactly when

```text
x=v,       h_1=...=h_k=0.                              (3.9)
```

Therefore

```text
||eta delta_v||_(U^k(Q))
 =eta |Q|^(-(k+1)/2^k).                                (3.10)
```

For fixed `k`, this vanishes on growing groups.  On the other hand, if
`2^k/((k+1)log|Q|)->infinity`, the factor in (3.10) approaches one.  An
adaptively increasing Gowers **order** can therefore give an isolated point
a large norm only by counting the completely degenerate cube (3.9).  The
correlation threshold and complexity in the corresponding inverse theorem
are allowed to depend on this growing `k` (and the permitted structural
degree is `k-1`).  No fixed positive coefficient of fixed complexity
follows.

For comparison, the anchored functional at the spike has the distinct
exact value

```text
A_(k,v)(eta delta_v)
 =eta |Q|^(-k/2^k).                                    (3.11)
```

The missing factor `|Q|^(-1/2^k)` is precisely the absence of the average
over the base point.  Both (3.10) and (3.11) vanish for fixed `k`; both can
become large at growing `k` only at the same degenerate zero-increment
cube.

For the nonnegative defect `D`, the central degenerate term gives the lower
bound

```text
||1_BD(v+.)||_(U^k)
 >=D(v)|Q|^(-(k+1)/2^k),                               (3.12)
```

but (3.12) has exactly the fixed-order vanishing or varying-order
quantitative-degeneration alternatives just described.  Removing zero
increments to enforce nondegenerate physical cubes also removes this only
automatic contribution, and the standard Gowers positivity/inverse theorem
no longer applies verbatim.

More explicitly, if `beta_N=E|a_(v,N)|/M`, (3.4) says

```text
||a_(v,N)||_(U^k)<=M beta_N^(1/2^k).                   (3.13)
```

For an adaptive sequence `k=k_N`, this upper bound still tends to zero
when `2^(k_N)=o(log(1/beta_N))`, but becomes noninformative once
`2^(k_N)` is comparable to or larger than `log(1/beta_N)`.  The point
spike formulas show that this loss is real and can be caused entirely by
degenerate cubes.  Since mixing supplies no universal rate for `beta_N`,
there is no rate-independent adaptive choice that both forces a positive
norm and keeps `k` bounded.

---

## 4. Quantified inverse theorems and why their hypothesis disappears

At order two, Fourier analysis gives an exact inverse theorem.  With
normalized Fourier transform on a finite abelian group,

```text
||a||_(U^2)^4=sum_chi |hat a(chi)|^4,
sum_chi|hat a(chi)|^2=||a||_2^2<=1.                    (4.1)
```

Hence

```text
||a||_(U^2)>=delta
 =>max_chi|hat a(chi)|>=delta^2.                        (4.2)
```

Theorem 2.2 is stronger than the contradiction needed for (4.2): after
unwrapping the zero extension, every character is a bounded weight
`psi(h)`, and its correlation with the local array is at most
`C_f omega_(f_1)(2N+1)->0`, uniformly in the character and box center.
Thus no fixed `delta` can occur.

For `k>=3`, write a quantitative inverse theorem schematically as

```text
||a||_(U^k)>=delta
 => |E a Phi|>=epsilon_k(delta),
    complexity(Phi)<=C_k(delta),                       (4.3)
```

where `epsilon_k(delta)>0` and `C_k(delta)<infinity` are independent of
the ambient group size.  The exact form of `Phi` may be a polynomial phase,
nilsequence, or structured factor according to the ambient group.  For
fixed `k,delta`, (3.5) prevents the premise.  Even if one starts from
(4.3), Theorem 2.2 kills its conclusion because `|Phi|<=1` and the bound is
uniform over **all** such weights, without needing compactness of the
structured family.

If `k` is fixed and the only available lower bound is the point
contribution (3.12), then

```text
delta_N=D(v)|Q_N|^(-(k+1)/2^k)->0.                     (4.4)
```

The inverse parameters `epsilon_k(delta_N)` and `C_k(delta_N)` degenerate.
An energy-increment scheme at this threshold may require an unbounded
number of steps and produces no fixed finite partition/factor.  Calling
that dependence technical would be circular: uniform bounded complexity
is exactly what is needed to turn the moving structure into fixed
observables to which mixing applies.

There is an equally exact degeneration when the norm threshold is kept
fixed by increasing `k`.  Let `a_k` be a unit point spike on a cyclic group
with

```text
|Q_k|=floor(exp(2^k/(2(k+1)))).                        (4.5)
```

Then (3.10) gives `||a_k||_(U^k)->exp(-1/2)`, whereas for **every** bounded
weight `Phi_k`,

```text
|E_(Q_k)a_k Phi_k|<=|Q_k|^(-1)
 =exp(-(1+o(1))2^k/(2(k+1))).                          (4.6)
```

Thus any inverse theorem uniform in ambient size but indexed by the
varying order must allow its guaranteed correlation to collapse at least
at the scale in (4.6).  This conclusion does not depend on which structured
class is used: it follows from `|Phi_k|<=1`.  A fixed norm threshold at
`k->infinity` therefore still yields no fixed positive dynamical
coefficient.

---

## 5. Exact multiplicative-derivative ledger

Let `h^1,...,h^k in G`, choose representatives
`h^j=(h_0^j,...,h_s^j)`, and put

```text
Delta_(h^1)...Delta_(h^k)c(g)
 =product_(omega in {0,1}^k) C^(|omega|)
   c(g+sum_j omega_jh^j).                               (5.1)
```

### 5.1 Scalar derivative: independent source replicas

Expanding the product of integrals gives the exact formula

```text
Delta^k c(g)
 =int_(X^(2^k)) product_(omega,i)
    C^(|omega|)[U^(g_i+sum_jomega_jh_i^j)f_i](x_omega)
       dmu^(2^k)((x_omega)_omega).                      (5.2)
```

Thus the scalar Gowers cube is a correlation of the fixed product system
`T^(times 2^k)`, but every replica retains a complete `r`-role block.  The
formula increases the number of physical sites; it does not expose a
proper-role coefficient.

### 5.2 Same-source derivative: a different operation

If one multiplies the integrands before integrating, then

```text
int_X product_omega C^(|omega|)
       [product_i U^(g_i+sum_jomega_jh_i^j)f_i] dmu

 =int_X product_i U^(g_i)
      [Delta_(h_i^1)...Delta_(h_i^k)f_i] dmu.           (5.3)
```

Here the multiplicative `Delta` on the right is defined with the
parity-conjugation convention in the product on the left; no additive
derivative convention is being imported.

This has an attractive rolewise derivative form, but it is not (5.1).
The passage from (5.2) to (5.3) would identify independent source replicas
with one common source, the same singular diagonal operation which fails
throughout the joining audits.  Jensen or Cauchy--Schwarz gives no
defect-preserving equality in that direction.

For the finite-partition `D`, the identical formulas hold on `X times X`
with the fixed kernels `H_i` from R-257.  Scalar derivatives still use
independent copies of `X times X`; same-source derivatives still differ.
Nonnegativity of the final scalar `D(g)` does not equate the two source
couplings.

### 5.3 Collision audit

If the increments in (5.2) are much smaller than the base separation, each
replica remains a separated `r`-tuple.  Equal or bounded increments across
cube vertices deliberately identify the same role at nearby times; these
are the derivative edges used by Gowers--Cauchy--Schwarz, not new
lower-order separated configurations.  Forcing every cross-vertex time to
be separated removes those edges and raises the uncontrolled arity to as
many as `r2^k` sites.  Neither choice creates a fixed lower-order
coefficient.

---

## 6. Sparse adaptive clouds and physical complexity

Proposition 3.1 concerns boxes of positive density in a genuine finite
root-lattice model.  One may instead choose a cloud from the bad set itself
and normalize relative to that cloud.  This changes the problem in two
ways.

1. The cloud density inside its ambient root box tends to zero by (2.7).
   An ambient inverse theorem therefore sees a lower bound which depends on
   that vanishing density.
2. A relative norm on the cloud has no standard translation-invariant
   inverse theorem unless the embedding of the cloud into `G` is also
   controlled.  An arbitrary labeling can make any finite table look like
   a polynomial phase.

The diagonal subgroup gives the exact arithmetic ledger.  In a finite
group let `H` have density `alpha`.  Then

```text
||1_H||_(U^k)^(2^k)=alpha^(k+1),
||1_H||_(U^k)=alpha^((k+1)/2^k).                        (6.1)
```

Relative to `H` the norm is one, while the inverse object is the subgroup
`H` itself, whose index is `alpha^(-1)`.  For the diagonal line inside an
`s`-dimensional box, `alpha asymp N^(1-s)` and the physical index diverges.
The inverse theorem has discovered the sparse support, not a fixed factor
of the dynamical system.

A useful conditional route can now be stated precisely.  Suppose a bad row
produced generalized progressions `P_m` with side lengths tending to
infinity and:

```text
rank(P_m)<=q,
all Freiman step vectors belong to one fixed finite subset of G,
local U^k lower bound>=delta>0,
k,q,delta independent of m.                            (6.2)
```

After a subsequence, the physical coefficient matrix of the progression
would be fixed.  This is necessary for compiling the inverse object into
fixed dynamical data, but it is not by itself sufficient.  If a progression
parameter moves one centered role alone, Theorem 2.2 already kills an
arbitrary bounded inverse weight in that parameter.  For a general fixed
matrix, however, one parameter can move several roles together.  Ordinary
weak-mixing convergence for fixed unweighted linear averages is not a
uniform theorem for the row-dependent base translates and arbitrary
inverse weights.  One would additionally need a fully proved uniform
linear/nilweight cancellation lemma with the exact noncollision
hypotheses.  Assuming that lemma would merely relocate the order-reduction
gap.

Standard local inverse theorems do not provide the second line of (6.2).
Their frequencies, step vectors, denominators, and nilsequence polynomial
parameters are allowed to depend on the input function.  In the present
application that input changes with `v_m`.  Thus a successful sparse-cloud
route needs both (i) physical boundedness of those parameters from the
common-power graph origin and (ii) the corresponding uniform cancellation
theorem.  Neither follows from ordinary weak mixing by a compactness step.

---

## 7. Mandatory stress models

### 7.1 Diagonal subgroup

The profile

```text
a(d_1,...,d_s)=1_(d_1=...=d_s)                         (7.1)
```

has density `asymp N^(1-s)` in a root box.  Its ambient fixed-order Gowers
norm tends to zero by (6.1), while its relative norm on the diagonal is
one.  It is positive definite as a subgroup indicator and is realized by a
quasi-regular/bilateral-shift representation.  It is not known or claimed
to be a higher correlation of one mixing `Z`-automorphism.

### 7.2 Superlacunary WAP and Riesz spikes

The R-257/R-250 translation-finite WAP marker can place unit spikes at a
superlacunary set of zero density in growing Cartesian boxes; row-adapted
sparse clouds can nevertheless retain those spikes.  Positive-definite
Riesz products can retain prescribed dissociated spikes with the same
sparse local behavior.  They pass nonnegativity, WAP or positive-kernel
tests as recorded in their respective constructions, but lack the full
fixed one-`T` off-diagonal graph provenance.  Gowers renormalization on the
spike set merely encodes its escaping Freiman geometry.

### 7.3 Noisy parity and polynomial phases

The table family

```text
2^(-r)[1+rho a(g)product_i x_i]                         (7.2)

is full support for `|rho|<1`, has every proper marginal product, and has
chi-square defect `rho^2a(g)^2`.  It need not be the marginal family of one
stationary process and has no asserted graph origin.

A degree-`k-1` polynomial phase has `U^k` norm one on full boxes, but also
has modulus one on positive density.  The uniform `L^1` theorem (2.7)
therefore excludes such a profile from an actual centered one-`T`
correlation on growing Cartesian root boxes.  Multiplying it by a sparse
marker returns to the vanishing-density/unbounded-complexity case.

### 7.4 Actual Bernoulli and slow Gaussian systems

For fixed Bernoulli cylinders, correlations away from finitely many
collision hyperplanes vanish exactly; their local Gowers norms therefore
vanish even faster than (3.5).  Finite-cylinder approximation extends the
ordinary multiple-mixing conclusion to all bounded Bernoulli observables.

Mixing Gaussian systems also satisfy Theorem 2.2.  Their Rajchman
autocorrelations can decay arbitrarily slowly, so the explicit modulus
`omega_f(N)` can be arbitrarily slow.  This rules out a quantitative box
size selected from the minimum tuple gap alone, but does not affect the
qualitative conclusion for every `N_m->infinity`.  These actual systems are
mixing of all orders and are tests of the estimates, not counterexamples.

### 7.5 Group-action resonances

Ledrappier and related algebraic `Z^2` actions have genuine polynomial or
Frobenius higher-order resonances and can have large local Gowers structure
on sparse algebraic clouds.  They do not have the marked monothetic
one-generator origin of (0.1) and are not transferred to the present
`Z`-action problem.

---

## 8. Limiting joining profile and a second scale audit

Let `v_m` be a bad row with off-diagonal cluster `lambda`.  For every fixed
root displacement `h`,

```text
c(v_m+h)->phi_lambda(h),                               (8.1)
```

where `phi_lambda` is the corresponding coefficient of the translated
joining.  R-366's all-direction escape theorem gives

```text
phi_lambda in c_0(G).                                  (8.2)
```

After a further diagonal choice there are radii `R_m->infinity` such that
the convergence in (8.1) is uniform on `[-R_m,R_m]^s`.  Every fixed-order
local Gowers norm of the translated row on these boxes therefore converges
to that of a growing truncation of a `c_0` function, hence to zero.  This
is consistent with, and weaker than, the uniform quantitative Theorem 2.2.

The two scale choices expose the complete trap:

* fixed radius retains the bad center and may retain a nonzero finite local
  profile, but supplies no escaping inverse scale;
* growing Cartesian radius has vanishing density and vanishing every
  fixed-order Gowers norm;
* growing Gowers order can retain the degenerate cubes, but its inverse
  correlation threshold collapses and its permitted degree/order grows;
* a sparse row-adapted cloud can retain norm only by allowing its physical
  Freiman/nilsequence complexity to escape.

---

## 9. Strength and quantifier audit

1. The uniform weighted estimate (2.4) uses one fixed centered role and
   ordinary twofold mixing only.  It is valid for every `r`, every box
   translate, every bounded weight, and arbitrary signed powers.
2. The box radius can be chosen below a fixed fraction of the actual
   minimum pairwise gap, so every physical vertex stays separated and in
   the selected ordering chamber.  No collision is hidden in the
   application of mixing.
3. Zero extension into `Q_N` prevents modular wraparound from being called
   a root-lattice identity.  Base-averaged and anchored cubes are kept
   distinct in (3.3)--(3.8); their degenerate point-spike contributions are
   separately counted in (3.10)--(3.12).
4. The nonnegative partition defect is handled through its exact finite
   sum of squared fixed correlations.  Positivity is never assumed to
   spread a point to neighboring tuples.
5. Scalar and same-source multiplicative derivatives are distinguished in
   (5.2)--(5.3).  The former preserves independent replicas; the latter is
   not a Gowers derivative of the scalar array.
6. A global density, Cesaro, IP, Ramsey, or favorable-subsequence result is
   not substituted for pointwise mixing.  Rather, (2.7) proves why every
   positive-density inverse mechanism loses a sparse bad point.
7. Standard inverse theorems are used only through the fully quantified
   schema (4.3).  When `k,delta` are fixed, their premise is rigorously
   absent.  When either varies, their quantitative conclusion is not
   uniform; (4.5)--(4.6) force explicit collapse in the guaranteed
   correlation even before structured complexity is considered.
8. The diagonal, WAP, Riesz, noisy-parity, polynomial-phase, and
   Ledrappier models are labeled according to provenance.  None is called
   a counterexample for a mixing `Z`-automorphism.
9. A successful reopening must prove that a bad one-`T` spike lies on a
   sparse additive cloud whose inverse structure has a physical embedding
   of fixed bounded complexity independent of the row.  Such a theorem
   would be weaker than the final assertion only if its bounded-complexity
   conclusion is proved independently; merely restating that a structured
   cloud exists is theorem-strength.

**Status.**  Completed uniform local-density theorem, all-fixed-order
Gowers upper bound, inverse-complexity, derivative, collision, and
provenance audits.  Actual one-`T` multiplication forces every growing
Cartesian neighborhood of a bad point to have vanishing local Gowers norms
at each fixed order.  The only surviving adaptive clouds have vanishing
ambient density or unbounded physical complexity.  No unrestricted order
descent is claimed.
