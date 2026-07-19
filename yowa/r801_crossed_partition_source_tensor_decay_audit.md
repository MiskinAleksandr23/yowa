# R-801: the post-interchange crossed residual is a decaying source-tensor variance

## 0. Verdict

The proposed Gram/variance reduction is **correct**, including its
normalization and conjugations.  For the R-794 finite catalogue, put

```text
k_i=J K_i,                 h_i=J H_i,
q_d=(2N_d)^(-1) sum_i k_i tensor h_i.               (0.1)
```

Then the complete post-interchange crossed residual is exactly

```text
R_d^cross=||P_const^perp q_d||_2^2.                 (0.2)
```

It is therefore real and nonnegative.  This identity uses the **complete**
sum over `i,j`; it is not a termwise positivity assertion.

Writing `i=(x,tau)` and using `JW=VJ` gives a stronger positive result.  If
`S` is tensor flip, `R=V tensor V^(-1)`, `f=JF`, `g=JG`, and

```text
A_(X_d)(R)=N_d^(-1)sum_(x in X_d)R^x,
```

then

```text
q_d=1/2 (I+S)(I tensor V^(C_d))
              A_(X_d)(R)(f tensor g).              (0.3)
```

Since the source transformation is mixing, `T times T^(-1)` is mixing.
For every positive-integer superincreasing packet, the `N_d=2^d` subset
sums are distinct and

```text
P_(x,y in X_d)(|x-y|<=L)<=(2L+1)/2^d.              (0.4)
```

The moving terminal unitary and the flip do not affect the centered norm.
Splitting the correlation sum into bounded and escaping pair differences
therefore proves

```text
R_d^cross ->0                                      (0.5)
```

for **every** such inherited packet.  No spectral adaptation of its
weights is needed.  In fact, the arithmetic argument needs only distinct
integer subset sums; superincrease is the frozen mechanism which supplies
that property.

This removes the asymptotic crossed-partition constant as an independent
gate **after** the centered graph-row/Cesaro interchange has been licensed.
It does not license that interchange.  It also does not prove that the
specific inherited next spacer is a good term of R-794's Cesaro average.
Selecting a new good spacer constructs an adaptive continuation and still
needs the R-793 persistence/origin bridge if the upstream marked witness is
tied to another packet.  Thus neither the actual inherited barycenter nor
the universal multiple-mixing theorem is proved here.

---

## 1. Exact Gram identity from `eta` and `m`

Retain the R-794 notation

```text
eta(dA,dA')=int rho_z(dA)rho_z(dA')dmu(z),
m=rho_A tensor rho_A,

D_(i,j)(A,A')=K_i(A) conjugate(K_j(A')),
E_(i,j)(A,A')=H_i(A) conjugate(H_j(A')).            (1.1)
```

Use the scalar-product convention

```text
<u,v>=int u conjugate(v),
```

linear in the first variable.  Conditional independence over the source
gives

```text
int D_(i,j)deta=<k_i,k_j>,
int E_(i,j)deta=<h_i,h_j>,                          (1.2)
```

where `k_i=JK_i` and `h_i=JH_i`.  On the independent product,

```text
int D_(i,j)dm=(int k_i)dmu conjugate((int k_j)dmu),
int E_(i,j)dm=(int h_i)dmu conjugate((int h_j)dmu). (1.3)
```

Now expand (0.1):

```text
||q_d||_2^2
 =1/(4N_d^2) sum_(i,j)<k_i,k_j><h_i,h_j>,          (1.4)

||P_const q_d||_2^2
 =1/(4N_d^2) sum_(i,j)
   (int k_i)(int h_i)
   conjugate((int k_j)(int h_j)).                  (1.5)
```

Equations (1.2)--(1.5) identify respectively the `eta` and `m` products in
the post-interchange R-795 residual.  Subtracting (1.5) from (1.4) proves
(0.2).

With the convention conjugate-linear in the first variable, (1.2) has the
indices reversed.  Swapping the dummy pair `(i,j)` in the complete double
sum gives the same (0.2).  No conjugated tensor factor is missing.

This proof also explains why one cannot inspect a single signed `(i,j)`
summand.  Positivity occurs only after the full Gram matrix, all
polarizations, and their cross terms have been retained.

---

## 2. Exact subset-sum form

At depth `d`, R-794 has

```text
X_d={sum_(j<d)theta_j a_j:theta_j in {0,1}},
C_d=sum_(j<d)a_j,                    N_d=2^d,

A_x=W^xF,             B_x=W^(C_d-x)G,              (2.1)
```

and the `2N_d` indices are

```text
(K_(x,0),H_(x,0))=(A_x,B_x),
(K_(x,1),H_(x,1))=(B_x,A_x).                       (2.2)
```

Put `f=JF`, `g=JG`.  The intertwining identity `JW^n=V^nJ` gives

```text
k_(x,0) tensor h_(x,0)
 =V^x f tensor V^(C_d-x)g,

k_(x,1) tensor h_(x,1)
 =V^(C_d-x)g tensor V^x f.                         (2.3)
```

Let `S(u tensor v)=v tensor u` and

```text
R=V tensor V^(-1).
```

The first line of (2.3) is

```text
(I tensor V^(C_d)) R^x(f tensor g),                (2.4)
```

and the second is its flip.  Summing (2.3) with the normalization
`1/(2N_d)` proves (0.3).  Equivalently,

```text
A_(X_d)(R)=product_(j<d)(I+R^(a_j))/2.             (2.5)
```

The terminal factor `I tensor V^(C_d)` is unitary, fixes constants, and
commutes with the constant projection.  Tensor flip is also unitary and
fixes constants.  Hence, for

```text
w=P_const^perp(f tensor g),
```

equation (0.3) gives the useful bound

```text
||P_const^perp q_d||_2
 <=||A_(X_d)(R)w||_2.                              (2.6)
```

This is a source-tensor estimate after `J`; it does not pass a Hilbert
tensor limit through the unbounded endpoint multiplication map from R-790.

---

## 3. Diffuse pair differences plus mixing

### Lemma 3.1 (distinct integer sets)

Let `X` be any set of `N` distinct integers and let `x,y` be independent
uniform points of `X`.  For every integer `L>=0`,

```text
P(|x-y|<=L)<=(2L+1)/N.                             (3.1)
```

Indeed, after `x` is fixed there is at most one `y` for each of the
`2L+1` integer values in `[x-L,x+L]`.  For a superincreasing positive
integer packet all binary subset sums are distinct, so (3.1) gives (0.4).

### Lemma 3.2 (mixing sparse averages)

Let `R` be a mixing unitary on a probability-space `L2`, let
`w` be centered, and let `X_d` be distinct finite integer sets with
`|X_d|=N_d->infinity`.  Then

```text
|| |X_d|^(-1)sum_(x in X_d)R^xw ||_2 ->0.          (3.2)
```

For `gamma_w(n)=<R^nw,w>`, expansion of the norm and (3.1) give

```text
||A_(X_d)(R)w||_2^2
 <=||w||_2^2 (2L+1)/N_d
   +sup_(|n|>L)|gamma_w(n)|.                       (3.3)
```

First send `d` to infinity at fixed `L`; then send `L` to infinity.
Mixing makes the second term vanish.  This proves (3.2).

Finally, if `V` is the Koopman unitary of an invertible mixing
transformation, then `R=V tensor V^(-1)` is mixing.  On simple tensors its
matrix coefficient is the product

```text
<V^n f_1,f_2> <V^(-n)g_1,g_2>,                    (3.4)
```

which tends to the product of the four means; density gives the general
claim.  Apply Lemma 3.2 to (2.6), with `N_d=2^d`, to prove (0.5).

The estimate is uniform over the arithmetic packet at each fixed vector
`w`: only distinctness and `2^d` enter (3.3).  It does not assert a mixing
rate uniform over a moving unbounded function catalogue.

---

## 4. Finite polarization and depth order

A bounded finite-projective payload produces a fixed finite polarized list
`(F_alpha,G_alpha,c_alpha)`.  Absorb `c_alpha` into the first factor and
form, **before taking the norm**,

```text
u=sum_alpha c_alpha (JF_alpha tensor JG_alpha).    (4.1)
```

The whole catalogue then has the same formula

```text
q_d=1/2(I+S)(I tensor V^(C_d))A_(X_d)(R)u.         (4.2)
```

Consequently every cross-polarization term occurs automatically when
`||P_const^perp q_d||^2` is expanded.  Applying the proof to separate
signed summands and discarding their cross terms would be incorrect.

The order is important:

```text
freeze the endpoint system, J, and one finite polarized catalogue;
freeze the inherited superincreasing prefix at depth d;
apply (1.1)--(4.2) to its complete 2N_d index list;
send d to infinity;
only afterward remove any fixed finite-projective approximation.        (4.3)
```

For each fixed finite catalogue, `u` in (4.1) does not move with `d`.
A catalogue whose number, coefficients, or base functions move with `d`
would require a uniform mixing or compactness input not proved here.

The literal ternary packet and every arbitrary-weight packet licensed by
R-793 are superincreasing, so their fixed finite catalogues satisfy this
decay theorem.  No replacement of one packet by another occurs in (0.5).

---

## 5. What the reduction removes and what remains

### 5.1 Removed after interchange

The R-795/R-797 post-interchange constant was previously written as a
crossed `D|E` versus `A|A'` full-top residual.  Equations (0.2)--(0.5) show
that its **complete packet average** is not an arbitrary crossed moment:
it is a source-tensor variance whose nonconstant part is killed by diffuse
subset-sum differences and mixing of `T times T^(-1)`.

The finite `Z/3Z` value `36-16=20` remains a valid static type firewall.  It
shows that proper-face algebra alone does not identify one fixed crossed
moment.  It is not a source-tensor, all-address, asymptotic packet stress
and therefore does not contradict (0.5).

### 5.2 Centered double-limit remains open

R-794 starts with invariant projections `P_eta` and `P_m`, not constants.
R-795 reaches the factored residual only after exchanging a graph-row limit
with a source common-translation Cesaro limit.  The present argument starts
**after** that interchange.  It proves neither uniform spectral exclusion
for the moving graph-row catalogue nor the metastable cofinal intersection
needed to license the centered step.

Thus the corrected logical arrow is

```text
licensed centered graph-row/Cesaro interchange
+ exact source-tensor identity (0.2)
+ inherited-packet difference diffusion
 -> complete post-interchange residual is o_d(1).              (5.1)
```

It is not an assertion that the endpoint actions on `eta` and `m` are
ergodic.

### 5.3 Actual spacer and packet chronology remains open

The number `E_d^inv` in R-794 is the limiting Cesaro average over a **new
candidate** spacer `a` of nonnegative values
`||b_(d+1)(a)||_2^2`.  Even if (5.1) eventually gives
`E_d^inv=o(1)`, it yields existence of good arbitrarily late candidates;
it does not make the already prescribed next inherited spacer good.

Choosing such a candidate recursively constructs an adaptive packet.  If
the persistent marked scalar was compiled on a different inherited packet,
R-793 shows that complement arithmetic alone does not transport the
witness.  A persistence/origin bridge, or prior authorization to choose the
compiler packet after the endpoint system is fixed, is still required.

Nor does (0.5) directly estimate the physical barycenter `b_d`; it estimates
the post-interchange constant part of the next-spacer invariant average.
The physical diagonal, centered interchange, and packet chronology must
not be collapsed into this one variance identity.

---

## 6. Final ledger

```text
complete post-interchange eta-minus-m double sum
 -> ||P_const^perp q_d||_2^2;                              PROVED

i=(x,tau), JW=VJ
 -> symmetrized R=V tensor V^(-1) subset-sum mean;          PROVED

source T mixing
 -> T times T^(-1) mixing;                                 PROVED

superincreasing integer packet
 -> distinct subset sums and bound (0.4);                   PROVED

every inherited superincreasing packet
 -> R_d^cross->0 for each fixed finite catalogue;           PROVED

finite polarization
 -> one fixed vector before the norm, all cross terms kept; PROVED

static crossed stress 36-16=20
 -> obstruction to complete packet asymptotic decay;        FALSE

R-794 invariant projections
 -> constants from source mixing alone;                     FALSE

pointwise/fixed-row centered ergodicity
 -> graph-row/Cesaro limit interchange;                     FALSE

centered double-limit / metastable Fejer gate;              OPEN

small next-spacer Cesaro invariant
 -> prescribed inherited next spacer is good;               FALSE

adaptive good-spacer selection
 -> persistence of the inherited marked witness;            OPEN R-793

R-801 alone
 -> decay of the actual inherited b_d or multiple mixing;    NOT PROVED.
```

## Frozen inputs

```text
r787_cantor_common_secret_spectral_attack.md
r793_packet_replacement_bridge_audit.md
audit_r793_packet_replacement_bridge_hostile.md
r794_direct_adaptive_physical_diagonal_attack.md
r795_literal_graph_invariant_release_attack.md
r797_metastable_double_cesaro_fusion_attack.md
```

