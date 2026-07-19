# Independent hostile audit of R-746

## 0. Verdict

**ACCEPT.**  The frozen R-746 report correctly isolates one positive
algebraic step and three still-open physical transitions:

```text
completed common-vertex response
  -> external grouped all-common-edge coefficient;              PROVED

external rank-one square
  -> unweighted R-425 arm lower frame after diagonal deletion;  OPEN

grouped old hierarchy
  -> physical interleaved amplified hierarchy;                  OPEN

physical edge response
  -> normalized OA or P0+P1 pair/CI entrance;                    OPEN.
```

The report proves neither multiple mixing nor a counterexample.  Its
stationary Bernoulli construction is an implication stress only and is
explicitly separated from an off-diagonal graph cluster.

---

## 1. Frozen inputs

The audited primary package is frozen at

```text
c0b13fd3786a1962fab01208ef7d47423d90d09a1270949e7f57919d3f961703
  common_vertex_pair_flat_compiler_r746.md

7fc2ce24d475bb57bfc696ff6ded2a0e371871764c9a79e995b03722698f36ad
  verify_r746_common_vertex_pair_flat_compiler.py

b8fa74b2d81d1588c773994ccb04c74916515c72a5e9713fdc49975680b98623
  common_vertex_pair_flat_compiler_r746.sha256
```

The primary manifest and checker pass.  The independent audit checker pins
all three files, reruns the primary checker, and separately reconstructs the
two orientation normalizations, the rank-one-versus-Gram mask stress, the
grouped-history support count, the R-738 exponents, and a finite instance of
the stationary zero-pair-sector construction.

---

## 2. Positive completed common-vertex coefficient

R-745 gives a bounded full-top response `Z_d`, a bounded extraction
`Q_(d,K)`, and

```text
<Z_d,Q_(d,K)>=a_-^2tau^2/2.                          (2.1)
```

For one fixed bounded finite top tensor `y^(eta)`, the approximation

```text
||Q_(d,K)-a_dB_[d]y^(eta)||_2<=delta_K+Aeta          (2.2)
```

is uniform in depth.  Since `||Z_d||_2<=sigma`, choosing the error at most
`a_-^2tau^2/(4sigma)` gives

```text
Re<Z_d,a_dB_[d]y^(eta)>=a_-^2tau^2/4.
```

The bound `a_d<=A` then yields the frozen lower bound

```text
Re<Z_d,B_[d]y^(eta)>=a_-^2tau^2/(4A)>0.              (2.3)
```

The payload catalogue and its bounded factors are fixed before depth moves.
At this stage the address vector is the common-vertex flat

```text
b_V=N^(-1/2)sum_w delta_w^(tensor t),
```

not an R-737/R-738 edge-partition vector.

---

## 3. Exact Hilbert and scalar edge normalizations

The frozen report correctly distinguishes two quantities which differ by a
fixed factor `sqrt(2)`.

In the abstract product of two old address spaces, define for
`e={u,v}`

```text
s_e=2^(-1/2)(delta_u tensor delta_v
                    +delta_v tensor delta_u),
v_E^sym=M^(-1/2)sum_e s_e,
M=N(N-1)/2.                                          (3.1)
```

The `s_e` are unit orthogonal vectors.  Therefore the literal Hilbert
off-diagonal vector is

```text
N^(-1)sum_(u!=v)delta_u tensor delta_v
 =(sqrt(2)/N)sum_e s_e
 =sqrt((N-1)/N)v_E^sym.                              (3.2)
```

Its squared norm is `(N-1)/N`, exactly as direct counting gives.

For the scalar response coefficients, however, the two orientations are
complex conjugates.  With

```text
gamma_e=Re(alpha_u conjugate(alpha_v)),
```

their scalar grouping is

```text
N^(-1)sum_(u!=v)alpha_u conjugate(alpha_v)
 =(2/N)sum_e gamma_e
 =[2sqrt(M)/N] M^(-1/2)sum_e gamma_e,                (3.3)
```

where

```text
2sqrt(M)/N=sqrt(2(N-1)/N).                           (3.4)
```

Equations (3.2) and (3.3) are not identified isometrically.  Both factors
remain bounded above and below, so the external vertex-to-edge conversion
pays no polynomial address loss.  The fixed tensor expansion and finite
orientation polarization preserve depth-independent payload complexity in
this grouped algebraic setting.

---

## 4. Bessel deletion works only for the external rank-one square

Let

```text
F_w=J_w^(tensor t)y^(eta),
alpha_w=<Z_d,F_w>,
c_d=N^(-1/2)sum_w alpha_w.
```

The `F_w` are orthogonal and have common norm `||y^(eta)||_2`.  Bessel gives

```text
N^(-1)sum_w|alpha_w|^2
 <=N^(-1)||y^(eta)||_2^2||Z_d||_2^2=o(1).            (4.1)
```

Thus the external scalar square retains, after deleting `u=v`,

```text
N^(-1)sum_(u!=v)alpha_u conjugate(alpha_v)
 =|c_d|^2-N^(-1)sum_u|alpha_u|^2
 >=|c_d|^2-o(1).                                     (4.2)
```

This is the accepted positive grouped coefficient.

Now let `K_d` be the conditional operator from the remote configuration to
the deleted anchor and let `g_d` be the target test.  Then

```text
Z_d=K_d^*g_d.
```

The matrix behind (4.2) is

```text
K_d^*|g_d><g_d|K_d,                                  (4.3)
```

whereas the unweighted R-425 deleted square gives

```text
K_d^*K_d.                                            (4.4)
```

Cauchy--Schwarz compares their total flat quadratic forms, but the
off-diagonal mask is not a positive map.  Its failure is exact already in
finite dimension.  On an `N`-word orthonormal span, take `K=I` and the unit
flat vector `b`.  Then

```text
<b,K^*Kb>=1,
N^(-1)sum_w<Kdelta_w,Kdelta_w>=1,
masked off-diagonal sum=0.                           (4.5)
```

If `g=b`, the external rank-one square instead has diagonal `1/N` and
off-diagonal mass `1-1/N`.  Hence operator domination before masking gives
no R-425 edge lower frame.  Retaining the anchor rank-one projection would
be an additional weighted operation, not the unweighted anchor-deleted row.
This validates the open gate `G_anchor`.

---

## 5. Grouped versus interleaved chronology

Squaring after the old depth-`d` hierarchy has been completed groups the
replica histories as

```text
(a_1,...,a_d),(b_1,...,b_d).                         (5.1)
```

The hierarchy built from the genuine R-425 amplified row has instead

```text
(a_1,b_1),...,(a_d,b_d).                             (5.2)
```

Already at depth two, (5.1)--(5.2) move `b_1` past `a_2`.  The relevant
test depends on the other moving row index.  R-425 ordinary convergence is
for fixed tests, and multiplication is not continuous in the weak operator
topology.

The R-438 exception does not apply.  R-438 treats complete uniform scalar
grid moments, or coefficient tensors with the needed depth-axis symmetry.
The moving marked arrays

```text
K_d^*|g_d><g_d|K_d,       K_d^*K_d
```

together with the diagonal mask have no registered axis symmetry.  Thus no
R-438 identity exchanges (5.1) and (5.2).

The finite support ledger independently displays the loss.  For amplified
alphabet `{0,1} times [t]`,

```text
|W_d^phys|=(2t)^d,
|C_d|=2t^d,
|C_d|/|W_d^phys|=2^(1-d).                            (5.3)
```

Consequently the unit edge-flat overlap of the coherent support envelope
with the physical edge flat is

```text
sqrt[binom(2t^d,2)/binom((2t)^d,2)]
 =2^(1-d)(1+o(1)).                                   (5.4)
```

The actual grouped cross-arm support can only be smaller.  Hence an
optimistic support embedding still loses the lower frame.  This validates
the separate open gate `G_chron`.

---

## 6. R-738 normalization after a physical compiler is granted

For amplified arity `R=2t`, R-738 gives

```text
Q_d(pi)=M_R^((R-|pi|)/2)S_d(pi).                     (6.1)
```

The block counts are

```text
|pi_all|=1,       |pi_pair|=t,       |pi_disc|=R.
```

Therefore

```text
pi_all -> pi_pair:  M_R^((t-1)/2),
pi_pair -> pi_disc: M_R^(t/2),
pi_all -> pi_disc:  M_R^((R-1)/2).                   (6.2)
```

Each adjacent normalized split requires raw amplification by `sqrt(M_R)`.
These are exact unit-vector scale changes, not bounds which positivity can
absorb.  Nothing in the accepted external square, R-425 positivity, or the
chronology ledger proves one such split.  The direct OA entrance and the
P0+P1 route remain distinct conditional alternatives.

---

## 7. Stationary proper-product zero-pair-sector stress

Let `S_u=product_(i=1)^tR_(i,u)`, let
`G_N=N^(-1/2)sum_uS_u`, and for odd `N` put `H_N=sign(G_N)`.  The density

```text
1+rho XH_N                                             (7.1)
```

is nonnegative for `0<rho<=1`.  Deleting the target kills the perturbation.
Deleting any remote role makes the parity vector iid fair and independent
of the retained roles, so every proper complete-role marginal is product.
The cochannel is `rho H_N`.

The exact moments

```text
EG_N^2=1,        EG_N^4=3-2/N
```

give the stated clipping error and, by interpolation,
`E|G_N|>=1/sqrt(3)`.  Thus one fixed clipping threshold retains the positive
common-word pairing uniformly in odd `N`.

The R-425 square has density

```text
1+rho^2H_N^0H_N^1.                                   (7.2)
```

For a symmetric pure two-cell payload, conditioning on its two binary signs
reduces it to `cR_(i,u)R_(i,v)`.  Walsh orthogonality makes the one-arm
coefficient zero unless every role uses the same address subset.  In the
only remaining two-address case it is

```text
E[H_NS_uS_v]=0,                                      (7.3)
```

because global parity inversion changes the odd majority sign and preserves
the degree-two character.  Hence every protected pair entry vanishes,
including bounded moving choices in the stated pure two-cell class.

The construction is stationary, but the law varies with `N` and is not an
off-diagonal graph cluster of the all-orders-mixing Bernoulli shift.  It
rules out only an origin-free static implication.

---

## 8. Final scope ledger

```text
R745 response -> fixed-payload common-vertex coefficient;       PROVED
external grouped square -> normalized common-edge coefficient; PROVED

external rank-one square -> R425 masked lower frame;            OPEN
grouped coefficient -> physical interleaved coefficient;       OPEN
physical coefficient -> OA;                                    OPEN
physical coefficient -> normalized P0 then P1;                 OPEN

either fully typed conditional route -> CI contradiction;      PROVED
                                                               conditionally

stationary stress -> bad one-T graph row;                       NO ARROW
full multiple-mixing theorem;                                  NOT PROVED
counterexample;                                                 NOT CONSTRUCTED
```

**Final audit status: ACCEPT.**  The frozen primary files remain untouched.

