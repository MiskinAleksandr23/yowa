# R-112: cross-scale soft constraints, polynomial phases, and the finite-scale boundary

## 0. Scope and outcome

This round starts after the finite-alphabet/Pinsker reduction and asks a
strictly cross-scale question.  Suppose fixed centered sign (or phase)
observables have a nonzero top correlation on infinitely many increasingly
separated shapes, and stationarity supplies every translate of every shape.
Can zero entropy, Laurent elimination across several scales, and mixing be
combined to turn the soft coefficient into a fixed two-point obstruction?

There are two exact conclusions.

1. Cross-scale consistency, zero entropy, ergodicity, all translates, and
   the complete vanishing of the proper correlations still do not de-noise a
   soft coefficient.  For every `r>=3` there is one ergodic zero-entropy
   affine toral system, fixed centered signs `f_0,...,f_(r-1)`, and positive
   integers `N_m->infinity` such that

   ```text
   int product_(i in I) f_i o S^(t+iN_m) ->0
                                      for every proper nonempty I subset [r],
   int product_(i<r) f_i o S^(t+iN_m) ->rho_r^* !=0,  (0.1)
   ```

   for every common translate `t`.  For `r>=4` the first line is actually
   zero for every nonzero `N`, before taking a limit.  Every syndrome process
   formed from a fixed `N` has entropy zero, and the constraints for all
   `N` live in the same stationary measure.  No constraint noises are
   declared independent.  The system is deliberately not mixing: the
   compatibility is carried by an explicit Kronecker eigenphase.

2. In the polynomial-phase class there is an exact finite-Laurent
   dichotomy.  Once a finite product of harmonics cancels the polynomial
   coefficients below the top moving coefficient, it is either a constant
   relation or a nontrivial eigenfunction.  The latter has a fixed
   two-point coefficient of modulus one and is forbidden by mixing.  This
   pinpoints exactly how mixing would de-noise the construction below.  It
   is not a general theorem for stationary sign processes.  Indeed, for
   every finite list of Laurent filters there are primitive finite-state
   Gibbs chains with all listed translated checks uniformly biased (and, on
   the Frobenius-trinomial list, every proper check centered), but with no
   eigenfunction and with ordinary two-point mixing.  Thus no finite number
   of scales yields the desired dichotomy without an additional
   infinite-scale or zero-entropy alignment statement.

The construction is a stress model, not an off-diagonal counterexample.  Its
purpose is to show precisely where a proof must use full measure-theoretic
mixing rather than coordinate independence, ergodicity, zero entropy, or a
finite collection of elimination identities.

## 1. A square-wave Fourier ledger

Write `T=R/Z`, use additive coordinates, and put

```text
h(x)=sign(cos(2 pi x)).                                (1.1)
```

The values on the finitely many zeros of the cosine are irrelevant.  The
function is a centered sign and its Fourier coefficients are

```text
hhat(k)=2 sin(pi k/2)/(pi k),  k odd,
hhat(k)=0,                    k even,                 (1.2)
```

where `hhat(0)=0`.  In particular `hhat(-k)=hhat(k)`, and the nonzero
frequencies of `h(Dx)` are exactly

```text
{D q:q is odd}.                                       (1.3)
```

All Fourier arguments below may first be made with the Fejer means of `h`.
These are uniformly bounded by one, preserve the stated frequency support,
and converge to `h` in `L^1(T)`.  A telescoping product estimate therefore
passes every finite product integral to the limit without incorrectly using
`L^2` convergence of the individual factors to control a product of three
or more factors.  Whenever a full `r`-fold coefficient is evaluated
explicitly, the surviving series is absolutely convergent because `r>=3`.

The autocorrelation of `h` will be used in the exceptional `r=3` case.  If
`||s||_T` is distance to the nearest integer, then

```text
R_h(s):=int_T h(x)h(x+s) dx=1-4||s||_T,
                                  0<=||s||_T<=1/2.    (1.4)
```

This follows by taking the symmetric difference of two half-circles.

## 2. The zero-entropy affine polynomial system

Fix `r>=4` for now and put

```text
n=r-1,             d=r-2=n-1.                         (2.1)
```

Choose an irrational `alpha in T`.  On `T^d` with Haar measure write a point
as `x=(x_0,...,x_(d-1))` and associate to it the polynomial phase

```text
P_x(k)=sum_(a=0)^(d-1) x_a k^a + alpha k^d  (mod 1),
                                                       k in Z.             (2.2)
```

Define the affine map `S_alpha` by

```text
P_(S_alpha x)(k)=P_x(k+1).                             (2.3)
```

Equivalently,

```text
(S_alpha x)_a=sum_(b=a)^(d-1) binom(b,a)x_b
                    +binom(d,a)alpha,  0<=a<d.         (2.4)
```

The linear part is an invertible integral upper-triangular matrix with all
diagonal entries one.  Hence `S_alpha` is an invertible Haar-preserving
affine toral map, and

```text
exp(2 pi i x_0) o S_alpha^k=exp(2 pi i P_x(k)).        (2.5)
```

### Lemma 2.1 (ergodic, zero entropy, but with an explicit eigenphase)

`S_alpha` is ergodic and has entropy zero.  It is not weakly mixing: the
nonconstant function

```text
E(x)=exp(2 pi i x_(d-1))                              (2.6)
```

satisfies

```text
E o S_alpha=exp(2 pi i d alpha) E.                    (2.7)
```

**Proof.**  Let `A` be the linear part in (2.4).  Composition by `S_alpha`
sends an integer character `e_k(x)=exp(2 pi i k dot x)` to a scalar multiple
of `e_(A^T k)`.  Every nonfixed orbit of the unipotent integral map `A^T` on
`Z^d` is infinite.  An invariant `L^2` function has Fourier coefficients of
equal modulus along such an orbit, so all of those coefficients vanish.
The fixed lattice of `A^T` is

```text
ker(A^T-I)={ (0,...,0,q):q in Z }.                    (2.8)
```

On this lattice the affine scalar is `exp(2 pi i q d alpha)`, which equals
one only for `q=0`.  Thus invariant functions are constant.

For entropy, `(A^j)_(0<=j<N)` has norm bounded by a polynomial in `N` of
degree at most `d-1`.  A grid on `T^d` of mesh
`c epsilon N^(-(d-1))` therefore gives an `(N,epsilon)` Bowen cover of
polynomial cardinality.  The topological, and hence metric, entropy is zero.
Finally (2.7) follows from the last coordinate of (2.4),
`(S_alpha x)_(d-1)=x_(d-1)+d alpha`.  QED.

If a literal finite-alphabet witness of nonmixing is desired, add the one
auxiliary sign

```text
e(x)=h(x_(d-1))                                       (2.9)
```

to the alphabet containing the role signs below.  It has the fixed
two-point correlations

```text
int e(x)e(S_alpha^k x)dx=R_h(k d alpha),              (2.10)
```

which do not tend to zero (take a subsequence with `k d alpha->0`).  Thus
the finite-alphabet factor generated by `(e,f_0,...,f_(r-1))` is itself
ergodic, zero entropy, and visibly nonmixing; no appeal to an eigenfunction
outside that coding is needed.

This already separates ergodicity from mixing without any entropy issue.
The eigenphase in (2.6), rather than an independent family of check noises,
will synchronize all scales below.

## 3. Fixed signs and vanishing of every proper row

For `0<=i<=n`, put

```text
c_i=(-1)^i binom(n,i),
D_i=2^(v_2(|c_i|)),
a_i=c_i/D_i.                                          (3.1)
```

Thus every `a_i` is an odd nonzero integer.  Define the fixed centered signs

```text
f_i(x)=h(D_i x_0),       0<=i<=n.                     (3.2)
```

At time `k`,

```text
f_i o S_alpha^k(x)=h(D_i P_x(k)).                     (3.3)
```

Neither `f_i` nor the ambient measure depends on the scale `N`.

### Lemma 3.1 (proper AP correlations vanish exactly)

Let `r>=4`, `N` be any nonzero integer, and
`I proper_subset {0,...,r-1}` be nonempty.  Then

```text
int product_(i in I) f_i o S_alpha^(iN) dx=0.         (3.4)
```

The same equality holds after adding an arbitrary common integer translate
to all the times.

**Proof.**  Common translation is removed by invariance, so use the displayed
times.  Expand the signs in Fourier series and integrate the Haar variables
`x_0,...,x_(d-1)`.  A frequency tuple `(ell_i)_(i in I)` can survive only if

```text
sum_(i in I) ell_i i^a=0,       0<=a<=d-1.            (3.5)
```

The factors `N^a` cancel because `N!=0`.

If `|I|<=d`, the first `|I|` equations form a square Vandermonde system, so
all `ell_i=0`.  This contributes zero because every `f_i` is centered.

It remains to take `|I|=d+1=n`, say `I={0,...,n}\{j}`.  The integer kernel
of (3.5) is one-dimensional.  A generator before primitive normalization is

```text
b_i=c_i(i-j),       i!=j.                              (3.6)
```

Indeed `sum_i c_i Q(i)=0` for every polynomial of degree `<n`, and applying
this to `Q(z)=(z-j)z^a`, `a<=n-2=d-1`, proves (3.6).  Rank of the
Vandermonde matrix proves that it spans the kernel.  If
`g=gcd_(i!=j)b_i`, every nonzero integer solution is

```text
ell_i=q b_i/g.                                        (3.7)
```

By (1.3), a nonzero Fourier coefficient of `f_i` requires

```text
v_2(ell_i)=v_2(D_i)=v_2(c_i).                         (3.8)
```

Equations (3.6)--(3.8) would force

```text
v_2(|i-j|)=v_2(g)-v_2(q)       for every i!=j.        (3.9)
```

For `n>=3`, the set of distances from `j` to the other points in
`{0,...,n}` contains both an odd distance and an even distance.  Thus (3.9)
is impossible.  No Fourier tuple survives, proving (3.4).  QED.

The valuation choice in (3.1) is important.  It is a deterministic
cross-role compatibility device, not a declaration that different checks
carry independent errors.

## 4. A nonzero ordinary top limit at infinitely many scales

For `beta in T`, define

```text
F_r(beta)=int_(T^d) product_(i=0)^n
 h(D_i[sum_(a<d)x_a i^a+beta i^d]) dx.                (4.1)
```

Translation continuity in `L^1(T)` and a telescoping product estimate show
that `F_r` is continuous.  Multiplication of the `a`th Haar coefficient by
`N^a` preserves Haar measure, so (3.3) gives the exact identity

```text
int product_(i=0)^n f_i o S_alpha^(iN) dx
       =F_r(alpha N^d),             N!=0.             (4.2)
```

The mean of `F_r` is explicit and nonzero.  Let

```text
B_r=product_(i=0)^n |a_i|,
sigma_r=(-1)^(sum_i (|a_i|-1)/2),                     (4.3)

L_r=(1-2^(-r)) zeta(r),       r even,
L_r=beta_D(r):=sum_(q>=0)(-1)^q/(2q+1)^r,  r odd.    (4.4)
```

### Lemma 4.1 (explicit all-scale Fourier mass)

```text
int_T F_r(beta) dbeta
 =rho_r:=sigma_r [2(2/pi)^r/B_r] L_r !=0.             (4.5)
```

**Proof.**  Averaging `beta` makes the coefficient of degree `d` Haar as
well.  The integer annihilator of the evaluations at `0,...,n` for
polynomials of degree at most `d=n-1` is generated by
`c=(c_0,...,c_n)`.  A surviving frequency tuple therefore has
`ell_i=q c_i`.  Since `ell_i/D_i=q a_i` must be odd, precisely the nonzero
odd integers `q` occur.  Hence

```text
int F_r=sum_(q odd) product_i hhat(q a_i).             (4.6)
```

For positive odd `q`, formula (1.2) gives

```text
product_i hhat(q a_i)
 =sigma_r (2/pi)^r [sin(pi q/2)]^r/(q^r B_r).         (4.7)
```

The negative terms are equal to the positive terms.  If `r` is even,
`[sin(pi q/2)]^r=1`; if `r` is odd, it is
`(-1)^((q-1)/2)`.  Equations (4.4)--(4.7) prove (4.5).  Both series in
(4.4) are positive.  QED.

In particular there is `beta_r in T` such that

```text
|F_r(beta_r)|>=delta_r,
delta_r:=2(2/pi)^r L_r/B_r>0.                         (4.8)
```

Weyl's polynomial equidistribution theorem says that
`{alpha N^d:N>=1}` is equidistributed in `T`.  Choose increasing positive
integers `N_m` with

```text
alpha N_m^d ->beta_r.                                 (4.9)
```

By (4.2) and continuity,

```text
int product_(i=0)^(r-1) f_i o S_alpha^(iN_m) dx
 ->F_r(beta_r),       |F_r(beta_r)|>=delta_r.         (4.10)
```

Together with Lemma 3.1 this proves (0.1) for every `r>=4`, with a fully
explicit uniform lower bound.  For example, at `r=4`,
`c=(1,-3,3,-1)` and (4.8) gives `delta_4=1/27`.

This is ordinary convergence along an explicit subsequence selected by the
compact polynomial phase.  No Cesaro or density-one conclusion is being
substituted for (4.10).

## 5. The order-three model with an explicit coefficient `1/2`

The valuation argument in Lemma 3.1 uses `n>=3`, so order three is handled
separately.  Let `S_alpha x=x+alpha` be an irrational rotation of `T`, and
define the fixed centered signs

```text
f_0(x)=h(x),
f_1(x)=h(2x+1/8),
f_2(x)=h(x).                                          (5.1)
```

Choose increasing `N_m` with

```text
N_m alpha ->1/8  (mod 1).                             (5.2)
```

Put `beta_m=N_m alpha`.  The `0,1` and `1,2` pair
correlations are exactly zero for every `m`: one factor has only odd Fourier
frequencies and the other only twice an odd frequency.  The remaining pair
correlation is

```text
int f_0(x)f_2(x+2 beta_m) dx=R_h(2 beta_m)->R_h(1/4)=0. (5.3)
```

At the limit `beta=1/8`, the pointwise identity

```text
h(x)h(x+1/4)=h(2x+1/4)                               (5.4)
```

holds off a null set.  Therefore (1.4) gives

```text
int h(x) h(2x+2 beta_m+1/8) h(x+2 beta_m) dx
 ->int h(2x+1/4)h(2x+3/8) dx
 =R_h(1/8)=1/2.                                      (5.5)
```

The rotation is ergodic, has zero entropy, and has the nontrivial
eigenfunction `exp(2 pi i x)`.  Thus (5.3)--(5.5) are the exact `r=3`
version of the same phase-storage mechanism.

## 6. One measure, all translated syndrome processes

For each fixed nonzero integer `N`, define the binary syndrome process

```text
Y_t^(N)=product_(i=0)^(r-1) f_i o S_alpha^(t+iN),
                                               t in Z. (6.1)
```

This is a stationary finite-valued factor of the single system
`(T^d,Haar,S_alpha)`.  Consequently

```text
h(Y^(N))=0                                             (6.2)
```

for every `N`, and every finite joint tuple of processes `Y^(N_1),...,Y^(N_L)`
also has entropy zero.  Their means are the left side of (4.2), or the
order-three expression in (5.5).  Thus the cross-scale constraints are
projectively consistent by construction; their noises are generally highly
dependent because they are deterministic functions of one polynomial
orbit.

For `r>=4`, every proper role product on the same AP is identically centered
for every `N` by Lemma 3.1.  At `r=3` it is centered in the required ordinary
limit by (5.3).  These statements concern the fixed role observables in
(3.2) and (5.1); no `m`-dependent observable is inserted into a use of
mixing.

The affine toral system is not mixing, despite the exact proper-correlation
ledger.  Its obstruction is not hidden: (2.7) is a fixed eigenfunction
coefficient.  This is the condition which distinguishes this model from a
candidate Pinsker-factor counterexample.

## 7. Which eliminations use the Kronecker phase

The preceding construction has an exact finite-Laurent description over
the integer Laurent ring.  For a finite harmonic product choose integers
`q_j` and offsets `a_j`, and put

```text
Q(u)=sum_j q_j u^(a_j),
M_s=sum_j q_j a_j^s.                                  (7.1)
```

Cancellation of the first `d-1` polynomial coefficients is

```text
M_0=...=M_(d-2)=0.                                    (7.2)
```

Equivalently, after replacing ordinary powers by falling factorials,
`Q` is divisible by `(u-1)^(d-1)` in `Z[u,u^(-1)]`.

### Lemma 7.1 (finite elimination: constant or eigenphase)

Under (7.2), the phase character

```text
H_Q(x)=exp(2 pi i sum_j q_j P_x(a_j))                 (7.3)
```

satisfies

```text
H_Q(x)=exp(2 pi i[M_(d-1)x_(d-1)+alpha M_d]).         (7.4)
```

Hence exactly one of the following holds.

1. `M_(d-1)=0`: `Q` is divisible by `(u-1)^d` and `H_Q` is a constant
   exact relation.
2. `M_(d-1)!=0`: up to a scalar, `H_Q` is a nontrivial eigenfunction and

   ```text
   int H_Q conjugate(H_Q o S_alpha^k) dx
      =exp(-2 pi i k d alpha M_(d-1)),                 (7.5)
   ```

   which has modulus one for every `k`.

**Proof.**  Substitute (2.2) into (7.3).  Conditions (7.2) erase precisely
the coefficients `x_0,...,x_(d-2)` and leave (7.4).  The last coordinate
changes by `d alpha` under `S_alpha`, proving (7.5).  QED.

This is the exact finite-L dichotomy inside the stress model.  The
finite-difference vector `c_i=(-1)^i binom(n,i)` used in Lemma 4.1 is in the
constant branch: it annihilates every polynomial of degree `<n=d+1`.
The other surviving harmonics in the fixed-leading-coefficient fiber pass
through the eigenphase branch.  Recurrence of the compact quantities
`alpha N^d` in (4.9) synchronizes those branches at different scales.  Thus
the nonzero top limit is not produced by independent recurrence errors; it
is synchronized by the same Kronecker datum which gives (7.5).

In a mixing system alternative 2 is impossible, since (7.5) is a fixed
ordinary two-point correlation.  What is not proved by this lemma is that
an arbitrary soft sign joining admits the harmonic polynomial-phase
representation (7.3).  Making that inference would be the missing
cross-scale structure theorem, not a consequence of zero entropy.

## 8. Why no unrestricted finite-scale dichotomy is available

There is also a direct adversarial reason that a theorem using only finitely
many translated Laurent filters cannot work, even if their biases are
uniformly close to one.

Let

```text
d_0=1+u+u^2 in F_2[u,u^(-1)],
p_j=d_0^(2^j)=1+u^(2^j)+u^(2^(j+1)),  0<=j<L.         (8.1)
```

For `lambda>0`, on the full binary shift take the one-dimensional
finite-range potential

```text
phi_lambda(x)=lambda sum_(j=0)^(L-1) chi_(p_j)(x).    (8.2)
```

Its transfer matrix is the positive weighted de Bruijn matrix, hence is
primitive.  The unique equilibrium state `mu_(L,lambda)` is therefore a
finite-state mixing Markov measure.  If
`b_j=int chi_(p_j)dmu_(L,lambda)`, the variational principle, tested on the
all-plus configuration, gives

```text
h(mu_(L,lambda))+lambda sum_j b_j>=lambda L.
```

Since `h<=log 2`,

```text
b_j>=1-(log 2)/lambda       for every j<L.            (8.3)
```

Here `Phi_(d_0)` is the binary linear cellular automaton with local rule
`y_t=x_t+x_(t+1)+x_(t+2)`.  Its kernel consists of the four 3-periodic
solutions determined by two initial bits.  The potential is invariant under
addition of this kernel.  Convolve the equilibrium state with Haar measure
on the kernel.  The convolution is stationary.  Adjoining one of four
global kernel elements changes every block entropy by at most `log 4` in
both directions, so the entropy rate is unchanged; the potential integral
is unchanged pointwise.  It is therefore another equilibrium state.
Uniqueness makes the convolution equal to the original state.  The
annihilator of this kernel is the Laurent ideal `(d_0)` (the reciprocal
polynomial generates the same ideal), so

```text
muhat(q)=0       whenever q notin (d_0).              (8.4)
```

Every nonempty proper subpolynomial of every `p_j` in (8.1) lies outside
`(d_0)`: the only nontrivial check is a binomial, and
`d_0` divides `1+u^k` exactly when `3|k`, whereas neither `2^j` nor
`2^(j+1)` is divisible by three.  Thus all proper row moments vanish
exactly, while all `L` top rows obey (8.3), in one stationary mixing law.

The chain has no nonconstant eigenfunction of modulus one and its fixed
two-block correlations converge to products in the ordinary sense.  Taking
`lambda` large makes the common bias arbitrarily close to one.  Its entropy
can simultaneously be made arbitrarily small.  Indeed the factor map
`x |-> Phi_(d_0)x` has exactly four global preimages, hence zero relative
entropy, and its time-zero bit has mean `b_0`.  Therefore the fixed-filter
entropy bound gives

```text
h(mu_(L,lambda))
 <=H_2((1+b_0)/2)->0.                                 (8.5)
```

This finite-L law has positive rather than exactly zero entropy.  It does
not defeat the Pinsker reduction.  It does prove the narrower and important
point requested here: no finite number of translated Laurent eliminations,
no fixed lower bound on their normalized biases, and no proper-row
centering can by themselves force a nondecaying two-point or eigen
coefficient.  A valid zero-entropy argument must use one common infinite
family in a way which is stable under full mixing; taking longer and longer
finite Gibbs prefixes does not provide that stability.

## 9. Quantifier and configuration audit

1. **Every finite order.**  Sections 2--4 cover every `r>=4`; Section 5
   covers `r=3`.  The original order `r=2` is exactly ordinary mixing and is
   not an obstruction order.
2. **Pairwise separation.**  The target tuples are
   `(t,t+N_m,...,t+(r-1)N_m)`, whose minimum pairwise gap is `N_m->infinity`.
   They are a restricted AP family because this is a stress model, not a
   proposed proof of the arbitrary-configuration theorem.
3. **Negative times.**  Formula (2.2) is defined for every integer, and the
   Vandermonde and valuation proofs use only `N!=0`.  Replacing `N` by
   `-N` changes `alpha N^d` by the expected sign and changes no proper-row
   conclusion.  Common signed translates are removed only by the legitimate
   invariance of the fixed measure.
4. **Fixed observables.**  The signs in (3.2) and (5.1) depend only on `r`,
   not on `N_m`.  The syndrome (6.1) moves because its time tuple moves; no
   mixing theorem is applied to it as though it were fixed.
5. **No Cesaro replacement.**  Equations (4.10) and (5.5) are ordinary
   limits along the displayed increasing sequences.  Weyl equidistribution
   is used only to choose those sequences, not as the asserted correlation
   conclusion.
6. **No independent-noise assumption.**  Every sign at every scale is a
   deterministic function of the same affine polynomial orbit.  The joint
   entropy of any finite collection of syndrome processes remains zero.
7. **Signs and typed roles.**  All witnesses are literal `{-1,+1}`-valued
   centered functions on one finite product alphabet coding; the auxiliary
   sign (2.9) makes the failure of mixing visible inside that coding.  The roles may
   be different, as the original multiple-mixing problem permits.  Scalar
   homogeneous Laurent PID arguments require the separate cyclic-root
   homogenization step; they cannot silently identify the different
   frequency lattices `D_i` in (3.1).
8. **Where mixing enters.**  The model is ergodic but has the explicit
   eigenfunction (2.6).  Lemma 7.1 shows that its finite eliminations either
   close exactly or expose that eigenfunction.  A general proof still needs
   to derive an analogous fixed observable from an arbitrary off-diagonal
   soft defect.  Neither zero entropy nor finite-scale compatibility does
   that derivation.

## 10. Exact frontier

The strongest new statement is not a multiple-mixing theorem.  It is the
combination

```text
one common ergodic zero-entropy cross-scale sign law
 + exact proper-row vanishing
 + nonzero ordinary top limit at every finite r
 -> still compatible, when a fixed Kronecker eigenphase stores the scales;

finite harmonic Laurent elimination in that class
 -> exact constant relation or fixed eigenfunction;

arbitrary finite Laurent prefixes
 -> mixing centered Gibbs completions with no persistent two-point phase.
                                                               (10.1)
```

Thus a reopening of the cross-scale route must prove an infinite-scale
alignment theorem peculiar to a mixing zero-entropy off-diagonal origin.  It
must turn the soft constraints into a fixed compact/eigen observable or a
fixed nondecaying two-point coefficient without assuming a uniform
certificate length, independent syndrome noise, entropy saturation, or a
polynomial-phase representation.  The toral model shows why zero entropy
and ergodicity alone cannot do this; the finite Gibbs model shows why no
bounded list of scales can do it.
