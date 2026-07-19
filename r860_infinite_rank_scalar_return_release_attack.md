# R-860: the infinite-rank trace core scalarizes to the same coherent return tree

## 0. Verdict

**RANK-FREE SCALARIZATION / EXACT EXTERIOR AND SCHATTEN DIFFUSION
LEDGERS / FULL-PROCESS SCHUR-ALGEBRA AUDIT / GRAPH-ORIGIN SCALAR
DECOHERENCE OPEN.**

Retain the frozen R-857 equality branch.  After normalizing its nonzero
binary secret, there are

```text
h(Y,Z)=f(X) lambda-a.s.,       ||h||_2^2=||f||_2^2=s,
A phi_r=sigma_r psi_r,         sum_r sigma_r^2=s,
Z_j=M_(U^(-b_j)f)U^(-(b_j-a_j)) ->A in WOT.            (0.1)
```

The remote kernel is pure top, its complete process is independent of each
remote role, and a legal fully separated selector has

```text
Z_i^*Z_k ->K=A^*A !=0 in WOT.                           (0.2)
```

R-860 gives one positive reduction and three exact no-go ledgers.

1. **Rank-free scalarization.**  Choose any singular coordinate with
   `0<theta=sigma_r^2/s<1`.  Such a coordinate exists in every finite rank
   greater than one and in every infinite-rank branch.  The single literal
   packet vector

   ```text
   xi_j=s^(-1/2)Z_j phi_r                               (0.3)
   ```

   admits one infinite legal subsequence with tail Gram

   ```text
   ||xi_j||^2 ->1,             <xi_i,xi_k> ->theta.     (0.4)
   ```

   Its rank-one range projections reproduce the whole R-855 tree:

   ```text
   W_epsilon ->theta^(p+1)(1-theta)^q,
   sum_epsilon W_epsilon ->theta,
   sum_epsilon |W_epsilon|^2
     ->theta^2[theta^2+(1-theta)^2]^(m-1) ->0.          (0.5)
   ```

   The span of `N` old vector ranges captures

   ```text
   d_N(theta)=N theta^2/[1+(N-1)theta] ->theta          (0.6)
   ```

   and leaves residual `1-theta`.  Therefore the infinite-Schmidt branch
   needs no separate infinite-dimensional projection geometry: the same
   scalar coherent-return release that would close R-855 also closes it.
2. Exterior powers preserve the literal selector, but do not amplify it
   uniformly.  With `Khat=K/s` and eigenvalues
   `lambda_r=sigma_r^2/s`,

   ```text
   Tr(wedge^m Khat)=||wedge^m(A/sqrt(s))||_HS^2
                   =e_m(lambda_1,lambda_2,...).         (0.7)
   ```

   Infinite rank makes (0.7) positive for every fixed `m`, but
   `e_m<=1/m!` and there is no positive lower bound even among balanced
   unit-modulus, completely private kernels.  Exteriorization can make the
   signal superexponentially smaller.
3. The covariance orbit has the opposite of compact recurrence.  If

   ```text
   Khat_n=U^n Khat U^(-n),
   rho_N=N^(-1)sum_(n<N)Khat_n,                          (0.8)
   ```

   then mixing of conjugation on Hilbert--Schmidt operators gives

   ```text
   Tr rho_N=1,       ||rho_N||_p ->0 for every p>1.     (0.9)
   ```

   Thus its effective rank and Renyi/von Neumann entropy diverge.  This
   Schatten diffusion occurs for rank-one covariances of binary observables
   in every mixing zero-entropy system, so it cannot be charged to
   Kolmogorov--Sinai entropy.
4. Full process privacy gives an exact isometric Schur-algebra embedding of
   every finite source block algebra into `L2(Y times Z)`, and

   ```text
   I(Y;Z | f_F(X))=H(f_F).                              (0.10)
   ```

   Zero entropy makes the right side `o(|F|)`, exactly the rate allowed by
   perfect secret sharing.  It does not bound the support size, the
   rolewise Schmidt rank of even one block atom, or the localization radius
   needed at the accuracy scale of a sublinear block entropy.

The unified residual can now be stated using only one bounded singular
feature.

### `G_graph-origin-scalar-return-decoherence`

For the literal same-one-`T` vectors (0.3), on a legal growing block force
either

```text
sum_(epsilon!=eta) Re(conjugate(W_epsilon)W_eta) ->0,   (0.11)
```

or a frame bound with `K_m[theta^2+(1-theta)^2]^(m-1)->0`.
Either conclusion contradicts (0.5).  R-860 proves neither.  Abstract
unitary geometry, exterior powers, covariance recurrence, block Shannon
entropy and scalar chronology alone do not supply (0.11).

Consequently R-860 is a sharp reduction, not a proof of threefold mixing.
It constructs no same-one-`T` counterexample.  Even if the scalar gate is
proved, the upstream saturation/payload and theorem-wide arbitrary-arity
gates remain separate.

---

## 1. One Schmidt coordinate gives a legal scalar Gram family

Fix a singular pair `A phi=sigma psi` and put

```text
theta=sigma^2/s,             xi_j=s^(-1/2)Z_j phi.      (1.1)
```

Every nonzero singular vector is bounded by R-857, so all literal graph
tests below are admissible.  The same-row identity gives

```text
||xi_j||^2
 =s^(-1) integral U^(-b_j)|f|^2 U^(-(b_j-a_j))|phi|^2 dmu
 ->1,                                                    (1.2)
```

because the difference of the two displayed times is `a_j`, whose absolute
value escapes, and ordinary twofold mixing gives
`E|f|^2 E|phi|^2=s`.

R-857's WOT limit gives

```text
xi_j ->xi_infinity=s^(-1/2)A phi=sqrt(theta)psi weakly. (1.3)
```

For fixed `i`, therefore,

```text
L_i:=lim_(k->infinity)<xi_i,xi_k>
    =<xi_i,xi_infinity>,
L_i ->||xi_infinity||^2=theta.                          (1.4)
```

Choose a decreasing `delta_n->0`.  Recursively select a row `k_n` so late
that

```text
| ||xi_(k_n)||^2-1 |<delta_n,
|L_(k_n)-theta|<delta_n,
|<xi_(k_t),xi_(k_n)>-L_(k_t)|<delta_n  for t<n.        (1.5)
```

At the same stage make the two packet times
`-b_(k_n),-(b_(k_n)-a_(k_n))` farther than `n` from one another and from
the finite list of old times.  This is possible because `|a_j|`, `|b_j|`
and `|b_j-a_j|` all escape.  Hence the selected family is one infinite
legal scalar-power family and, for `t<n`,

```text
|<xi_(k_t),xi_(k_n)>-theta|<delta_t+delta_n.            (1.6)
```

This proves tail-uniform (0.4).  As in R-855, arbitrarily slowly growing
blocks are obtained by moving their starting positions far enough down this
one subsequence.  No uniform mixing rate is asserted.

If the equality kernel has rank one, `theta=1` and the fixed algebraic
decoder is already the R-823 branch.  If its rank is greater than one,
finite or infinite, every nonzero singular weight is strictly below `s`,
so (1.1) has `0<theta<1`.  These two cases exhaust the equality branch.

---

## 2. Exact scalar P/Q tree and simultaneous old-range residual

For a late selected row let

```text
G_j=||xi_j||^2,
P_j=|xi_j><xi_j|/G_j,             Q_j=I-P_j.            (2.1)
```

These are genuine rank-one orthogonal range projections even when the full
weighted packet `Z_j` is not an isometry.  If projections are retained at
the ordered positions `t_1<...<t_l`, exact multiplication gives

```text
<xi_0,P_(t_1)...P_(t_l)xi_m>
 =C_(0,t_1)G_(t_1)^(-1)C_(t_1,t_2)...
   G_(t_l)^(-1)C_(t_l,m),                              (2.2)
```

where `C_(i,j)=<xi_i,xi_j>`.  Along a legal idealizing block this tends to
`theta^(l+1)`.  Expanding `Q=I-P` only in the exact finite identity (2.2)
shows that a word with `p` letters `P` and `q` letters `Q` has limit

```text
theta^(p+1)(1-theta)^q.                                (2.3)
```

Distributivity gives the exact prelimit recombination

```text
sum_epsilon W_epsilon=<xi_0,xi_m>.                     (2.4)
```

Squaring (2.3) before summing all `2^(m-1)` words gives

```text
S_m=theta^2[theta^2+(1-theta)^2]^(m-1) ->0,            (2.5)
```

whereas squaring their coherent sum gives `theta^2`.  Thus all surviving
mass is asymptotically in cross terms between different projection
histories.  These histories are global Hilbert-space projections, not atoms
of the binary secret process.

For `N` old rows the ideal scalar Gram is

```text
(1-theta)I_N+theta 11^*.                               (2.6)
```

Its eigenvalues are `1-theta` with multiplicity `N-1` and
`1+(N-1)theta` once.  A new row's squared compression and residual are

```text
d_N(theta)=N theta^2/[1+(N-1)theta] ->theta,
1-d_N(theta)
 =(1-theta)(1+N theta)/[1+(N-1)theta] ->1-theta.        (2.7)
```

Growing `N` is legal by choosing the tail Gram error `o(1/N)` before
inverting (2.6).  Adding ranges never exhausts the private scalar component.

This proves that `G_graph-origin-multirow-return-decoherence` from R-855
can be reduced further to its scalar version.  The trace normalization
`Tr Theta=1` used to describe the finite complete Schmidt family is not
needed for any path identity.

---

## 3. Exterior powers: exact signal, no uniform amplification

Normalize

```text
Ahat=A/sqrt(s),       Khat=Ahat^*Ahat,
lambda_r=sigma_r^2/s,       sum_r lambda_r=1.           (3.1)
```

On the antisymmetric tensor power,

```text
||wedge^m Ahat||_HS^2
 =Tr(wedge^m Khat)
 =sum_(r_1<...<r_m)lambda_(r_1)...lambda_(r_m)
 =e_m(lambda).                                          (3.2)
```

Thus infinite rank is equivalent to positivity of (3.2) for every fixed
`m`.  Also

```text
1=(sum_r lambda_r)^m >=m! e_m(lambda),                 (3.3)
```

so the universal upper bound is `1/m!`, in the wrong direction.

The literal selector survives this operation.  Uniform boundedness and
WOT convergence imply

```text
(Z_i^*Z_k)^(tensor m) ->K^(tensor m) in WOT             (3.4)
```

for every fixed `m`; compression to the antisymmetric subspace gives the
exterior limit.  Equation (3.4) is the same graph row on the Cartesian
power `T^(times m)`, which remains mixing and zero entropy.  It does not
turn a WOT limit into trace-norm convergence.

There is no positive lower bound on (3.2), even after imposing balanced
unit modulus and complete section privacy.  On
`G_M=Z/2 times Z/M`, let

```text
r_M(t)=1-2 1_(t=0),
q_M(b,t)=(-1)^b r_M(t),
h_M(y,z)=q_M(y+z).                                     (3.5)
```

Every row and column of `h_M` is a balanced sign and its Schmidt spectrum is

```text
lambda_1=(1-2/M)^2,
lambda_2=...=lambda_M=4/M^2.                           (3.6)
```

Hence the rank tends to infinity while the tail mass
`epsilon_M=4(M-1)/M^2` tends to zero.  For `m>=2`,

```text
e_m(lambda)
 <=epsilon_M^(m-1)/(m-1)! ->0.                         (3.7)
```

Replacing `Z/M` by the circle and flipping the sign on an interval of
arbitrarily small positive length gives one genuinely infinite-rank sign
kernel with the same arbitrarily concentrated leading mode and infinitely
many nonzero Fourier coefficients.  The sum construction makes the output
independent of either Haar input, so all static spherical/privacy identities
hold.  Taking iid time copies makes a stationary mixing full-process model,
but it has positive entropy and is not a separated graph cluster.  It is an
exact exterior-power firewall, not a counterexample.

---

## 4. Conjugacy averages force Schatten diffusion, not recurrence

R-857 proves that conjugation by a mixing Koopman operator is mixing on the
Hilbert space of centered Hilbert--Schmidt operators.  Normalize
`Tr Khat=1` and set

```text
Khat_n=U^nKhat U^(-n),
rho_N=N^(-1)sum_(n=0)^(N-1)Khat_n.                     (4.1)
```

Then `rho_N` is positive trace class with trace one, while

```text
||rho_N||_2^2
 =N^(-2)sum_(m,n<N)<Khat,Ad(U)^(n-m)Khat>_HS
 ->0.                                                   (4.2)
```

Indeed the coefficient in (4.2) tends to zero with `|n-m|`, and its
triangular Cesaro average also tends to zero.  For `p>=2`, Schatten norm
monotonicity gives `||rho_N||_p<=||rho_N||_2`.  For `1<p<2`, interpolation
between `||rho_N||_1=1` and (4.2) gives the same conclusion.  Therefore

```text
||rho_N||_p ->0          for every p>1,                 (4.3)
1/Tr(rho_N^2) ->infinity.                               (4.4)
```

When defined, the von Neumann entropy satisfies
`S(rho_N)>=-log Tr(rho_N^2)->infinity`.  Thus all natural compactness and
bounded-quantum-entropy recurrence hypotheses fail in the residual branch.

This cannot be contradicted by zero Kolmogorov--Sinai entropy.  In any
nontrivial atomless mixing zero-entropy system, take a centered unit binary
observable `g` and

```text
L=|g><g|,             L_n=U^nLU^(-n).                  (4.5)
```

The same proof gives (4.2)--(4.4) for the rank-one densities `L_n`.
Consequently no universal inequality can bound the Schatten/von Neumann
complexity of a Koopman covariance orbit by the classical entropy rate.
Model (4.5) is not a common remote secret and has no all-separated packet
chronology; it is the exact orbit/Schatten firewall.

---

## 5. Full process privacy is an isometric Schur algebra

Let `F` be a finite time set and write

```text
C_F=(f(T^nX))_(n in F),
H_F(y,z)=(h(T^ny,T^nz))_(n in F).                      (5.1)
```

On the limiting joining, `C_F=H_F(Y,Z)`.  Since `X` is independent of
each complete remote role, under the product remote law `mu times mu`,
the finite variable `H_F(Y,Z)` has the source law and is independent of
`Y` and of `Z` separately.

For every bounded function `g` on the support of `C_F`, define

```text
Gamma_F(g)(y,z)=g(H_F(y,z)).                            (5.2)
```

Then

```text
||Gamma_F(g)||_2=||g(C_F)||_2,
Gamma_F(g_1g_2)=Gamma_F(g_1)Gamma_F(g_2),
Gamma_F(conjugate(g))=conjugate(Gamma_F(g)).            (5.3)
```

After centering, every image in (5.3) has zero conditional expectation on
either role.  Thus (5.2) is an exact isometric Schur-algebra embedding of
the finite source block algebra into the pure-top remote algebra.

There is also an exact secret-sharing identity.  Because `Y,Z` are
independent, `C_F` is deterministic from `(Y,Z)` and independent of each
one,

```text
I(Y;Z|C_F)
 =H(C_F|Y)+H(C_F|Z)-H(C_F)-H(C_F|Y,Z)
 =H(C_F).                                               (5.4)
```

For intervals `F=[0,N)`, zero entropy says only

```text
H(C_F)=o(N).                                            (5.5)
```

Equation (5.4) therefore charges exactly a sublinear secret budget, which
is compatible with zero entropy.  Finite group one-time pads attain (5.4)
with equality at every block size.

### 5.1 The support-versus-Shannon firewall

The dimension of the exact algebra in (5.2) is

```text
number of positive-probability C_F words,               (5.6)
```

not `exp(H(C_F))`.  Small Shannon entropy places no upper bound on (5.6).
For example, on `2^N` words put mass `1-N^(-2)` on one word and distribute
the remaining `N^(-2)` over all others.  The support is full while its
entropy is `o(N)`.  These finite laws are only a logical firewall, not a
claimed stationary process.

Discarding rare words gives an approximate small typical algebra, but it
does not give an exact finite rolewise rank.  A single atom kernel
`1_(H_F=w)` may already have infinite Schmidt rank.  Moreover rolewise
partial trace is not pointwise Schur functional calculus: even a
one-dimensional linear space spanned by one infinite-rank kernel can have
an infinite-rank covariance.  Thus the subexponential typical-word count
does not contradict the wandering `K_n` or the exterior ledger.

### 5.2 Decoder-window quantifiers

First choose a finite generating partition of the zero-entropy aperiodic
system.  Martingale approximation of the fixed time-zero decoder gives, for
every `epsilon>0`, a finite radius `R(epsilon)` with error at most
`epsilon`.  A bare sublinear-radius, vanishing-error schedule is therefore
always available: choose radii `R_k` with error at most `1/k`, thresholds

```text
N_k>=kR_k,
```

and for `N_k<=N<N_(k+1)` use `r_N=R_k`, `delta_N=1/k`.  Then

```text
delta_N->0,               r_N/N<=1/k->0,
N h_2(delta_N)=o(N).                                    (5.7)
```

Thus vanishing error alone does **not** create a decoder-radius
obstruction, and a per-symbol Fano comparison only reproduces compatibility
with zero entropy.

What is not automatic for an entropy-relative contradiction is the
stronger simultaneous scale

```text
r_N=o(N),
N h_2(delta_N)=o(H(C_[0,N))).                          (5.8)
```

The nontrivial mixing factor has block entropy tending to infinity, but it
may do so arbitrarily slowly.  Martingale approximation supplies no rate
relating `R(delta)` to (5.8).  Hence the exact remaining circularity is not
sublinear localization by itself; it is localization at an error negligible
relative to the actual sublinear secret entropy.  Neither the always-
available weaker schedule nor (5.8) by itself supplies the missing
same-one-`T` scalar decoherence.

---

## 6. Scalar chronology and the remaining same-one-T gate

The scalar vector in (1.1) has the literal form

```text
xi_j=s^(-1/2)(U^(-b_j)f)(U^(-(b_j-a_j))phi).            (6.1)
```

Consequently every coefficient in the projection tree is built from fixed
bounded observables at scalar powers of the same `T`.  This is the one datum
absent from the unitary, exterior and secret-sharing firewalls.

Pairwise separation alone creates no additive circuit among those powers.
For instance, take a superincreasing catalogue `q_n=2^(2^n)` and set

```text
a_j=q_(2j),              b_j=q_(2j+1).                 (6.2)
```

Then `a_j,b_j,b_j-a_j` all escape and every tail of the two packet-time list
is pairwise increasingly separated.  For every prescribed coefficient
bound, after deleting a finite prefix the largest scale dominates all
bounded signed combinations of the earlier distinct scales, so none can
vanish.  This does not assert that (6.2) is a bad graph sequence; it shows
only that integer pigeonhole or recurrence cannot be demanded from the
standing separation quantifier.

The exact sufficient residual is therefore the scalar estimate (0.11), or
equivalently a subexponential frame inequality for the global rank-one
projection histories.  Ordinary twofold mixing controls every fixed pair
of scalar-time observables.  The sum in (0.11) is an exponentially growing
family of moving four-and-higher-time words.  Setting it to zero is exactly
the missing same-one-`T` release.

The final rank ledger is now particularly short:

```text
rank-one equality kernel
  ->fixed algebraic decoder, handled by R-823;                    PROVED

finite rank at least two
  ->choose one theta in (0,1), scalar return tree;                PROVED

infinite rank
  ->choose one theta in (0,1), the same scalar return tree;       PROVED

literal scalar-power origin
  ->aggregate scalar path decoherence;                             OPEN

upstream equality attainment and arbitrary-order compiler;        OPEN.
```

R-860 does not prove threefold mixing or the universal implication and
produces no same-one-`T` counterexample.  Its gain is that infinite Schmidt
rank is no longer a separate terminal branch: after equality attainment,
all non-rank-one cases meet the single scalar coherent-return gate.
