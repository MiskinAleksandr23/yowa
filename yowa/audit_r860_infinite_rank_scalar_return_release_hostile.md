# R-864: hostile audit of R-860 infinite-rank scalar return release

## 0. Verdict

**CORE ACCEPTED / ONE DECODER-WINDOW QUANTIFIER REQUIRES A PRECISE
CORRECTION / NO TERMINAL RELEASE.**

The frozen R-860 scalarization, projection-tree, exterior and Schatten
ledgers survive independent hostile audit.  Every finite- or infinite-rank
equality kernel outside rank one contains a bounded singular coordinate
with `0<theta<1`.  One recursively chosen literal packet subsequence has a
tail-uniform scalar Gram, and all finite and triangularly growing `P/Q`
trees may be placed on it without assuming a mixing rate.  The scalar path
formula, coherent recombination, individual-energy decay and simultaneous
`N`-range residual are exact.

The exterior calculation is also correctly scoped.  A uniformly bounded
WOT-convergent operator sequence may be tensored a fixed number `m` of
times, and antisymmetric compression gives `e_m(lambda)`.  R-860 never
passes a growing exterior degree through WOT.  The balanced convolution
kernel has exactly the stated spectrum, and it proves that complete static
privacy and constant modulus give no exterior lower bound.  The Schatten
diffusion proof and the full-process Schur/conditional-information identity
are correct.

There is one genuine wording/quantifier defect in Section 5.2.  If a
finite generator is fixed, ordinary martingale approximation **does** allow
one to choose time-zero decoder errors `delta_N->0` with localization radii
`r_N=o(N)`: improve the accuracy arbitrarily slowly and diagonalize.  Thus
the bare sentence that there is “no reason” for an `o(N)` radius is false if
only vanishing error is requested.  Likewise, a Fano penalty need not be
`o(H(C_[0,N)))` for every comparison with zero entropy; `o(N)` is enough for
a per-symbol comparison.

The stronger obstruction intended by R-860 remains valid and should be
read as follows.  An entropy-relative argument which must preserve the
entire sublinear secret entropy needs simultaneously

```text
r_N=o(N),
N h_2(delta_N)=o(H(C_[0,N))).                            (0.1)
```

No martingale theorem or mixing-rate hypothesis in the frozen chain
supplies (0.1).  The block entropy can diverge arbitrarily slowly, while the
radius required at the corresponding accuracy is uncontrolled.  Even the
weaker always-available conditions

```text
r_N=o(N),        delta_N->0,        N h_2(delta_N)=o(N) (0.2)
```

merely reproduce compatibility with `H(C_[0,N))=o(N)` and yield no
contradiction.  This correction does not affect the scalar return reduction
or close its graph-origin gate.

The accepted residual is therefore still

### `G_graph-origin-scalar-return-decoherence`

Use the fully separated same-one-`T` chronology of the selected scalar
packets to destroy the aggregate cross coherence of their growing
projection histories.  R-860 proves no such estimate, constructs no graph
counterexample, and proves neither threefold nor all-orders mixing.

---

## 1. Frozen provenance and audit boundary

The primary manifest `infinite_rank_scalar_return_release_r860.sha256` has
SHA-256

```text
4da2555ab19f766b27e352243f5b5de2a1456aac52aaf2619d2b5097248bb074.
```

It freezes

```text
a96a5822ad645fee2cbbb7affd9aae3ea8eadea6a7c1e8f478c8dff896a477e6
  r860_infinite_rank_scalar_return_release_attack.md

fb2724268d14e2b9f977e405d6c69678964a4b46c25acf3aff705aece8479470
  verify_r860_infinite_rank_scalar_return_release_attack.py
```

and pins the R-857 trace-class reduction and the audited R-855 multirow
ledger.  The primary manifest and checker pass unchanged.  This hostile
audit does not edit the primary artifacts.  Its checker uses different
rational Gram parameters, diagonalizes the convolution covariance rather
than trusting the stated Fourier spectrum, uses a decaying-correlation
Schatten shadow, and explicitly verifies the decoder-radius correction.

The audit assumes the R-857 equality branch:

```text
h(Y,Z)=f(X),
A phi_r=sigma_r psi_r,
Z_j=M_(U^(-b_j)f)U^(-(b_j-a_j)) ->A in WOT,
s=||h||_2^2=sum_r sigma_r^2>0.                           (1.1)
```

No finite graph evaluation of the product-`L2` kernel `h` is used by
R-860.

---

## 2. Singular-coordinate scalarization and the one legal selector

Fix a nonzero singular pair and put

```text
theta=sigma_r^2/s,
xi_j=s^(-1/2)Z_j phi_r.                                  (2.1)
```

R-857 bounds every fixed nonzero singular vector, so every matrix
coefficient used here is an admissible fixed graph test.  The same-row norm
is

```text
||xi_j||^2
 =s^(-1) integral U^(-b_j)|f|^2
                    U^(-(b_j-a_j))|phi_r|^2 dmu
 ->1.                                                    (2.2)
```

The two factors in (2.2) differ by `a_j`; ordinary twofold mixing applies.
The WOT limit gives

```text
xi_j ->sqrt(theta)psi_r weakly.                          (2.3)
```

For fixed `i`, therefore,

```text
L_i=lim_k <xi_i,xi_k>
    =<xi_i,sqrt(theta)psi_r>,
L_i->theta.                                              (2.4)
```

At recursive stage `n`, only finitely many old coefficients and physical
packet times need be controlled.  Taking the new row late makes its norm
close to one, `L_(k_n)` close to `theta`, every old/new Gram close to the
corresponding old `L`, and both new packet times far from all old times.
For selected names `t<n`,

```text
|<xi_(k_t),xi_(k_n)>-theta|<=delta_t+delta_n.            (2.5)
```

Hence one tail, not a new selector for each calculation, is uniformly
ideal.  Given a growing block length, its tail may be placed after the
required error tolerance is fixed.  This licenses errors much smaller than
`4^(-m)` or `1/N` without claiming a quantitative rate for the original
sequence.

If the Schmidt rank is one, its sole weight equals `s`.  If the rank is
finite and at least two, every positive weight is below `s`; the same is
true for every coordinate of an infinite positive summable family.  Thus
`0<theta<1` exists in precisely every non-rank-one branch.  The advertised
rank dichotomy is exhaustive.

---

## 3. Scalar `P/Q` paths and the `N`-span residual

Let

```text
P_j=|xi_j><xi_j|/||xi_j||^2,       Q_j=I-P_j.            (3.1)
```

For ordered retained projections `t_1<...<t_l`, exact multiplication gives

```text
<xi_0,P_(t_1)...P_(t_l)xi_m>
 =C_(0,t_1)G_(t_1)^(-1)C_(t_1,t_2)...
   G_(t_l)^(-1)C_(t_l,m).                               (3.2)
```

Every factor in (3.2) is a scalar and the ideal limit is
`theta^(l+1)`.  Expanding each `Q=I-P` only in this exact finite identity
gives, for `p` retained `P` letters and `q` `Q` letters,

```text
theta^(p+1)(1-theta)^q.                                 (3.3)
```

There is no product of WOT limits.  Before passage to the limit,
distributivity gives

```text
sum_epsilon W_epsilon=<xi_0,xi_m>.                      (3.4)
```

Consequently

```text
sum_epsilon limit W_epsilon=theta,
sum_epsilon |limit W_epsilon|^2
 =theta^2[theta^2+(1-theta)^2]^(m-1)->0.                (3.5)
```

The surviving endpoint energy `theta^2` lies entirely in cross coherence.
This is the scalar coordinate of the audited R-855 matrix tree.

For `N` ideal old rows, their Gram is

```text
(1-theta)I_N+theta 11^*.                                (3.6)
```

The new-row cross vector is `theta 1`.  Sherman--Morrison inversion yields

```text
d_N=N theta^2/[1+(N-1)theta],
1-d_N=(1-theta)(1+N theta)/[1+(N-1)theta].              (3.7)
```

Thus `d_N->theta` and the residual tends to `1-theta`.  The minimum ideal
Gram eigenvalue is `1-theta>0`; choosing the tail entry error `o(1/N)`
before taking the block controls the growing inverse.  Fixed-entry
convergence alone would not suffice, but R-860 does not rely on it alone.

---

## 4. Exterior WOT and the elementary-symmetric firewall

Put

```text
Ahat=A/sqrt(s),        Khat=Ahat^*Ahat,
lambda_r=sigma_r^2/s,  sum_r lambda_r=1.                (4.1)
```

For fixed `m`, uniformly bounded WOT convergence `R_l->K` implies

```text
R_l^(tensor m)->K^(tensor m) in WOT.                    (4.2)
```

Indeed matrix coefficients on algebraic simple tensors are finite products
of scalar coefficients; density and the uniform norm bound finish the
argument.  The antisymmetric subspace is fixed, so compression of (4.2) is
legal.  Singular-value calculus gives

```text
Tr(wedge^m Khat)
 =||wedge^m Ahat||_HS^2
 =e_m(lambda).                                           (4.3)
```

This is a fixed-`m` statement.  R-860 does not infer a growing exterior
degree from one WOT selector.  The Cartesian power action used to realize
(4.2) remains mixing and zero entropy, although it is an independent-copy
Hilbert construction rather than a new scalar observable on the original
one-copy graph.

Infinite rank makes `e_m(lambda)>0` for every fixed `m`.  Conversely a
finite rank `R` kills all `m>R`.  Expanding `(sum lambda_r)^m` over ordered
distinct tuples gives

```text
m! e_m(lambda)<=1.                                      (4.4)
```

The inequality is only an upper bound.

For the group `G=Z/2 times Z/M`, R-860's sign has normalized convolution
spectrum

```text
(1-2/M)^2,           4/M^2 repeated M-1 times,          (4.5)
```

and zero on the other `M` characters.  The independent audit checker forms
the exact covariance matrix, verifies its two nonzero eigenvalues and their
multiplicities, and then checks (4.3).  Its tail mass is

```text
epsilon_M=4(M-1)/M^2.                                   (4.6)
```

Writing `lambda=(1-epsilon_M,t_1,t_2,...)` and using
`e_k(t)<=epsilon_M^k/k!` gives

```text
e_m(lambda)
 <=epsilon_M^(m-1)/(m-1)! ->0                           (4.7)
```

for fixed `m>=2`.  Rows and columns are balanced signs, so the output is
independent of either Haar input.  The circle version has infinitely many
nonzero Fourier modes and permits arbitrarily small positive tail mass.
This validates the claimed complete-privacy exterior firewall.  Its iid
path lift is positive entropy and not a separated graph cluster.

---

## 5. Schatten diffusion

Let

```text
K_n=U^nKhat U^(-n),
rho_N=N^(-1)sum_(n<N)K_n.                               (5.1)
```

The operators are positive trace-class densities.  Conjugation by a mixing
Koopman operator is mixing on `HS(L2_0)`, so

```text
c_d=<Khat,U^dKhat U^(-d)>_HS ->0.                       (5.2)
```

Therefore

```text
||rho_N||_2^2
 =N^(-2)sum_(m,n<N)c_(n-m)->0                           (5.3)
```

by triangular Cesaro summation.  For `p>=2`, monotonicity of Schatten
norms gives `||rho_N||_p<=||rho_N||_2`.  For `1<p<2`, interpolation between
Schatten one and two, with `||rho_N||_1=1`, gives the same limit.  Hence

```text
||rho_N||_p->0        for every p>1.                    (5.4)
```

Purity effective rank and every Renyi entropy of order greater than one
diverge.  The von Neumann entropy is bounded below by the order-two Renyi
entropy, with the extended value `+infinity` allowed.

The rank-one orbit `|U^ng><U^ng|` for a centered fair sign `g` has the same
diffusion in every nontrivial atomless mixing zero-entropy system.  Thus
Schatten spreading cannot be charged to Kolmogorov--Sinai entropy.  The
firewall has no common-secret or separated four-time origin, exactly as
R-860 states.

---

## 6. Full-process Schur algebra and conditional mutual information

For finite `F`, let

```text
C_F=(f(T^nX))_(n in F),
H_F=(h(T^nY,T^nZ))_(n in F).                             (6.1)
```

On the limiting joining `C_F=H_F`.  Under the remote product law, `H_F`
has the source law and is independent of the complete `Y` role and of the
complete `Z` role separately.  Therefore

```text
g ->g(H_F)                                               (6.2)
```

preserves products, conjugation and `L2` norms.  After centering, its image
has zero conditional expectation on either role.  This is exactly the
isometric pure-top Schur-algebra embedding claimed in R-860.

Although the complete role variables need not be finite, `C_F` is finite.
The conditional-information identity is rigorously obtained from

```text
I(Y;Z|C_F)-I(Y;Z)
 =H(C_F|Y)+H(C_F|Z)-H(C_F)-H(C_F|Y,Z).                  (6.3)
```

Here `I(Y;Z)=0`, the first two conditional entropies equal `H(C_F)`, and
the last is zero.  Hence

```text
I(Y;Z|C_F)=H(C_F).                                      (6.4)
```

No undefined differential entropy of `Y` or `Z` is used.  For intervals of
length `N`, the binary factor partition has entropy rate zero, so
`H(C_[0,N))=o(N)`.  Perfect secret sharing consumes exactly this sublinear
budget and creates no entropy-rate contradiction.

The exact block algebra has dimension equal to the number of positive-mass
secret words, not `exp(H(C_F))`.  A distribution may put mass `1-N^(-2)`
on one word and spread the remainder over all other `2^N-1` words.  It has
full support and entropy `o(N)`.  R-860 correctly labels this a finite-law
firewall rather than a stationary construction.  Rare-word deletion gives
only an approximate algebra, and a single common atom can already be an
infinite-Schmidt-rank kernel.  Thus support counting does not expose a
finite-rank common observable.

---

## 7. Decoder-window quantifiers: the required correction

To speak of a time-window radius, first choose a finite generating
partition of the mixing zero-entropy system.  In the standard aperiodic
setting this is licensed by the finite-generator theorem.  Martingale
approximation of the fixed time-zero decoder then gives, for every
`epsilon>0`, a finite radius `R(epsilon)` and a cylinder decoder with error
at most `epsilon`.

The following elementary diagonal lemma corrects the broad reading of
R-860 Section 5.2.

### Lemma 7.1 (slow accuracy always gives a sublinear radius)

There are `delta_N->0` and radii `r_N=o(N)` whose time-zero decoder errors
are at most `delta_N`.

**Proof.**  For integer `k>=1`, choose a nondecreasing radius `R_k` with
error at most `1/k`.  Choose increasing thresholds

```text
N_k>=k R_k.                                              (7.1)
```

For `N_k<=N<N_(k+1)`, use radius `r_N=R_k` and set
`delta_N=1/k`.  Then `delta_N->0` and

```text
r_N/N<=R_k/N_k<=1/k->0.                                 (7.2)
```

`QED`

The same schedule has `N h_2(delta_N)=o(N)`.  Therefore neither a bare
vanishing-error requirement nor a per-symbol Fano comparison creates the
claimed radius obstruction.

What is not automatic is the entropy-relative scale needed by a proof that
must retain essentially all of the common information:

```text
N h_2(delta_N)=o(H(C_[0,N))).                            (7.3)
```

The positive nontrivial mixing factor has `H(C_[0,N))->infinity`, but this
divergence may be arbitrarily slow.  Martingale approximation gives no rate
relating `R(delta)` to (7.3).  Thus no frozen theorem guarantees (7.3) and
`r_N=o(N)` simultaneously.  Conversely, even the always-available weaker
schedule in Lemma 7.1 only says that both the decoder penalty and the secret
entropy are sublinear; it supplies no inequality contradicting either one.

Accordingly, the final entropy verdict of R-860 remains sound, but its
Section 5.2 should be cited with this corrected quantifier:

```text
sublinear-radius vanishing-error decoder:                AVAILABLE;

sublinear radius + error negligible relative to
the actual sublinear secret entropy:                     NOT PROVED;

either statement alone forces positive KS entropy:       FALSE/NOT IMPLIED.
```

---

## 8. Chronology, superlacunarity and final scope

The chosen scalar vector is literally

```text
xi_j=s^(-1/2)(U^(-b_j)f)
                 (U^(-(b_j-a_j))phi_r).                 (8.1)
```

Every projection-tree coefficient is consequently a fixed bounded scalar
catalogue evaluated at powers of the same `T`.  The abstract Gram, exterior,
Schatten and entropy firewalls lack this datum.

The superincreasing example in R-860 correctly shows that the separation
quantifier supplies no bounded additive recurrence.  For
`q_n=2^(2^n)`, every prescribed bounded-coefficient relation among distinct
late scales is dominated by its largest term after deleting a finite
prefix.  This is an arithmetic no-go for a proposed pigeonhole proof, not a
bad graph sequence.

The final audited ledger is

```text
finite/infinite non-rank-one equality
 ->one theta in (0,1) and one tail-uniform scalar family;       PROVED

scalar P/Q tree and coherent return;                            PROVED

N old scalar ranges leave residual 1-theta;                     PROVED

fixed-degree exterior trace equals e_m(lambda);                 PROVED

complete privacy supplies no positive exterior lower bound;     PROVED

conjugacy averages diffuse in every Schatten p>1;               PROVED

full-process Schur embedding and I(Y;Z|C_F)=H(C_F);             PROVED

zero entropy bounds exact block support/rank;                    FALSE

vanishing decoder error can be chosen with r_N=o(N);            PROVED
                                                    audit correction

entropy-relative Fano accuracy and r_N=o(N) simultaneously;     OPEN

same-one-T aggregate scalar return decoherence;                  OPEN

same-one-T counterexample;                                      NONE

threefold or universal all-orders theorem;                      OPEN.
```

Thus R-860 genuinely removes “infinite Schmidt rank” as a separate
geometric case after equality attainment.  It does not remove the scalar
coherence gate, and the corrected decoder-window discussion supplies no
hidden route around that gate.
