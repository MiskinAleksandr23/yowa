# R-824: marked average-Gamma saturation and the diagonal/relative-square boundary

## 0. Verdict

R-817 proves that marked average saturation would remove the norm-attainment
gap.  This report attacks that saturation on the exact R-791/R-804 leaf
family.  None of the proposed soft mechanisms proves it.

There is, however, a canonical exact normal form.  Let `H_top` be the
remote pure-top Hilbert space, let `Q:H_top->L2_0(mu)` be the graph-cluster
top channel, and let the phase-persistent finite leaf family be

```text
h_(d,x)=P_top A_(d,x),          r_(d,x)=Qh_(d,x),
w_(d,x)>=0,                     sum_x w_(d,x)=1.    (0.1)
```

Define the finite-rank positive empirical covariance

```text
K_d=sum_x w_(d,x)|h_(d,x)><h_(d,x)|.               (0.2)
```

Then the desired scalar is exactly

```text
bar d_d
 =sum_x w_(d,x) int Gamma_Q(h_(d,x))
 =Tr[(I-Q^*Q)K_d]
 =||(I-Q^*Q)^(1/2)V_d||_(HS)^2,                    (0.3)
```

where `V_de_x=sqrt(w_(d,x))h_(d,x)`.  Equivalently, on the common-anchor
relative square

```text
kappa^[2](dz,da,da')=mu(dz)kappa_z(da)kappa_z(da'),

C_d(a,a')
 =1/2 sum_x w_(d,x)|h_(d,x)(a)-h_(d,x)(a')|^2,    (0.4)

bar d_d=int C_d(a,a') dkappa^[2].                 (0.5)
```

The kernel `C_d` is nonnegative, uniformly bounded on the frozen catalogue,
and vanishes identically on the diagonal `a=a'`.

For fixed depth `d`, write `X_d` for the finite leaf set and freeze the
bounded finite test space

```text
W_d=span{1,h_x,conjugate(h_x),h_x conjugate(h_y):x,y in X_d}.
                                                               (0.5a)
```

Let `J_j` denote literal substitution on `W_d`.  It is not a globally
defined bounded operator from the fixed product `H_top` to the source `L2`.
The two-replica kernel `C_d` belongs to the finite span of tests
`u tensor v` with `u,v in W_d`, so both its one-row and nested two-row
limits are licensed after `W_d` is frozen.  Put, column by column,

```text
G_(j,k;d)
 =sum_x w_(d,x)<J_jh_(d,x),J_kh_(d,x)>
 =<J_jV_d,J_kV_d>_(HS).                            (0.6)
```

Here the Hilbert--Schmidt notation abbreviates the displayed finite column
sum; it does not extend `J_j` to all of `H_top`.

The pullback is multiplicative on its own graph marginal, but it is not an
isometry from the fixed product Hilbert space `H_top`.  What graph
convergence gives, for each fixed `d`, is only the diagonal one-row limit

```text
lim_j G_(j,j;d)=Tr K_d.                            (0.7)
```

At every finite row the exact identity is instead
`J_j(|h|^2)=|J_jh|^2`, or equivalently the same-row difference kernel
`C_d(Gamma_jz,Gamma_jz)=0`.

The licensed triangular two-row limit is

```text
lim_j lim_k G_(j,k;d)=Tr(QK_dQ^*)                 (0.8)
```

and (0.3) is the difference between the limits (0.7) and (0.8).  Thus
saturation is exactly a moving diagonal-to-relative-square interchange:

```text
same-index graph identity C_d(G_jz,G_jz)=0
 -> two-distinct-row relative limit of C_d is o(1),
uniformly after the growing leaf catalogue is fixed.           (0.9)
```

Ordinary graph convergence proves (0.8) for each fixed `d`; it gives no
reason for its value to approach the diagonal.  Positive definiteness,
Fejer averaging and randomized row selectors do not supply that reason.
The bilateral-shift Gram matrix `G_(j,k)=1_(j=k)` is the sharp Hilbert
firewall.

The fixed mark also gives no positive minimax estimate for (0.3).  For a
bounded centered mark `m`, its quadratic leaf response sees

```text
Tr[M_m QK_dQ^*],                                   (0.10)
```

and the linear part sees one first moment `Qv_d`.  These quantities can
give a lower bound on output energy, but not the near-equality

```text
Tr(QK_dQ^*)=Tr K_d-o(1).                           (0.11)
```

R-791's noisy proper-independent channel realizes a persistent marked
response with a fixed strict norm loss.  Graph origin is therefore the
only possible extra input; the mark/positivity ledger itself stops at a
positive channel lower bound, as in R-815.

The other proposed routes stop sharply.

* R-799 controls an `N_d^2` crossed source-tensor average after separate
  conditional expectations.  The `N_d` leaf-diagonal contribution which
  forms (0.3) has weight `1/N_d` there and can disappear while every leaf
  defect stays order one.
* R-810 shows that pulling the crossed tensor back to the physical diagonal
  adds an unbounded diagonal trace and a same-fiber covariance.  Those are
  precisely the operations needed to recover the conditional variance.
* R-812 spatializes a positive nonsaturated value as two complete graph
  rows with one common source root.  That is an honest rooted witness, not
  a contradiction; separating the root changes the relative square.
* Spectral/Fejer averaging computes the offdiagonal side of (0.8) and can
  make it smaller than the diagonal.  It does not force equality.
* R-804 random subcubes preserve the expected leaf defect exactly.  A
  phase-good event need not intersect a low-defect event unless small
  average defect is already assumed.

There is an exact literal graph-origin firewall without the mark.  On a
Bernoulli product cluster, `Q` kills the top sector.  For a fixed symmetric
two-endpoint payload one can take

```text
h_(d,x)=1/2(U_R^xF+U_R^(C_d-x)F),                  (0.12)
```

with the displayed translates orthogonal.  Then every leaf has
`int Gamma_Q(h_(d,x))=1/2`, although every finite same-index graph pullback
is multiplicative and has zero graph-stage conditional variance.  Hence
scalar graph origin, fixed payload, exact Cantor geometry and mixing do not
imply saturation.  This example has zero R-791 marked response because
`Qh=0`, so it is not a counterexample to the marked gate.

More sharply, saturation is not stable under a mark-invisible payload
augmentation at the level of the limiting marked response.  Conditional on
the existence of any actual phase-persistent graph family, take its product
with an independent Bernoulli shift and add a fixed small copy of (0.12) to
the top payload.  The new limiting leaves have the same `c_(d,x)` and the
same `Qh_(d,x)`, so the R-791 limiting response `Y_(d,x)` and its marked
phase are unchanged, but their average Gamma is increased by a fixed
positive constant.  Raw finite-row squares do change: this argument does
not identify the augmented unmarked packet term by term.  This is a
conditional graph-typed firewall, not an actual bad joining: the starting
persistent family is precisely the hypothetical theorem branch.  Its force
is only that phase persistence plus graph origin cannot imply saturation
for arbitrary allowed payload representatives without a licensed
response-minimal compression.

The corrected sufficient gate is therefore

### `G_response-minimal-relative-square-saturation`

For the actual phase-persistent R-791/R-804 family, first perform a licensed
response-minimal replacement of its fixed finite payload: preserve the
scalars `c_(d,x)` and the target outputs `Qh_(d,x)` (hence the limiting
marked response), while choosing legal graph-derived representatives in
the response classes

```text
h equivalent to h'  iff  Qh=Qh'.                  (0.12a)
```

Abstractly the least-norm representative is
`h_min=P_((ker Q)^perp)h`; the missing license is that these representatives
can be obtained, or approximated in the target order, by one admissible
fixed bounded finite-projective payload without losing the compiler
chronology.  Then prove, for the resulting minimal representatives and
uniformly over later legal graph choices,

```text
int C_d dkappa^[2]=Tr[(I-Q^*Q)K_d] ->0.            (0.13)
```

Under (0.13), R-817 gives a nonzero attained pure-top equality.  Neither
the response-minimal compression nor (0.13) is proved.  The gate is a new
origin-rigidity theorem: it converts a soft nonproduct marked graph channel
into a deterministic top mode.  It is theorem-strength, but it is not
logically equivalent to the universal theorem, because the attained
decoder/PID frontier remains after it.

No saturation theorem, universal multiple-mixing theorem, or graph-origin
counterexample is claimed.

---

## 1. The empirical covariance operator

Fix one depth and suppress `d`.  Let the finite leaf weights be `w_x` and
define

```text
V:ell2(X)->H_top,              Ve_x=sqrt(w_x)h_x,
K=VV^*=sum_xw_x|h_x><h_x|.                         (1.1)
```

The operator `K` is positive, finite rank and trace class.  Directly,

```text
Tr K=||V||_(HS)^2=sum_xw_x||h_x||_2^2,

Tr(QKQ^*)=||QV||_(HS)^2=sum_xw_x||Qh_x||_2^2.     (1.2)
```

For

```text
D_Q=(I-Q^*Q)^(1/2),                                (1.3)
```

the integrated conditional-variance identity gives

```text
bar d
 =Tr K-Tr(QKQ^*)
 =Tr(D_Q^2K)
 =||D_QV||_(HS)^2.                                 (1.4)
```

This is the exact operator content of average saturation.  For every
`epsilon>0`, spectral calculus also gives

```text
Tr[1_(D_Q^2>=epsilon)K]<=bar d/epsilon.            (1.5)
```

Thus saturation means that the empirical leaf energy concentrates in
approximate multiplicative-domain spectral subspaces.  It does not by
itself give an attained vector: those spectral subspaces can weakly escape.
R-817's fixed mark on the same selected leaves is exactly what prevents
that escape after (1.4) has been proved.

### 1.1 Exact marked-response ledger

Let the frozen source mark `m` be bounded and centered.  Put

```text
v=sum_xw_x conjugate(c_x)h_x                     (1.6)
```

with the harmless conjugation adjusted to the scalar-product convention.
Pairing the averaged R-791 leaf square with `m` gives

```text
2Re<m,Qv>+Tr[M_mQKQ^*].                            (1.7)
```

The centering subtraction in `S(|Qh_x|^2)` disappears because `m` is
centered.  Formula (1.7) is exact for the fixed bounded catalogue.  An
`L2` mark can be reached by bounded approximation using the uniform leaf
bound.

The two safe estimates are only

```text
|Tr[M_mQKQ^*]|<=||m||_infinity Tr(QKQ^*),
|<m,Qv>|<=||m||_2||Qv||_2.                         (1.8)
```

They lower-bound some output energy when the mark persists.  They contain
no upper bound on `Tr K-Tr(QKQ^*)`.  Even if the linear branch is absent,
a marked value `delta` merely forces

```text
Tr(QKQ^*)>=delta/||m||_infinity,                   (1.9)
```

not that the channel ratio approaches one.  R-815's noisy full-support
stress and R-791's noisy PI stress are exact finite realizations of this
gap.

Positive marked minimax therefore cannot prove (1.4) from the current
premises.  It would need a near-maximal response equality, not a persistent
nonzero response.

---

## 2. The conditional two-replica kernel

Disintegrate the cluster as

```text
kappa(dz,da)=mu(dz)kappa_z(da).                    (2.1)
```

For one leaf,

```text
1/2 int |h(a)-h(a')|^2
       kappa_z(da)kappa_z(da')mu(dz)
 =||h||_2^2-||Qh||_2^2.                            (2.2)
```

Indeed, the two square terms both integrate to `||h||^2`, while conditional
independence gives

```text
int h(a)conjugate(h(a'))dkappa^[2]=||Qh||_2^2.     (2.3)
```

Average (2.2) to obtain (0.4)--(0.5).  The kernel obeys

```text
C_d>=0,                    C_d(a,a)=0,
||C_d||_infinity<=2C^2                             (2.4)
```

when `||h_(d,x)||_infinity<=C`.

This identity removes a possible ambiguity: average Gamma is not an
unspecified operator error.  It is one ordinary nonnegative bounded test
on the two-replica relative square.  The difficulty is that the test moves
with the full Cantor leaf catalogue.

### 2.1 Literal graph spatialization

For graph pullbacks

```text
(J_jh)(z)=h(Gamma_j(z)),                            (2.5)
```

same-index evaluation gives

```text
int C_d(Gamma_jz,Gamma_jz)dmu(z)=0                 (2.6)
```

at every finite row.  R-789's same-sequence relative-power lemma gives,
for fixed `d` and in the licensed triangular order,

```text
int C_d dkappa^[2]
 =lim_j lim_k int C_d(Gamma_jz,Gamma_kz)dmu(z).    (2.7)
```

Equation (2.7) is exactly (0.8) subtracted from (0.7).  Passing the zero in
(2.6) to (2.7) would identify a singular diagonal joining with the
conditional relative square.  Weak joining convergence does not license
that operation, even for a fixed test.

For the growing `C_d`, the required statement is stronger still: after
the finite catalogue is frozen and the two distinct rows are selected,
the resulting bound must be uniform enough to survive `d->infinity` in
the declared target order.

---

## 3. Two-index Gram and Fejer audit

With `V_d` from Section 1, define the positive-definite graph-index kernel
by pulling back its finitely many bounded columns

```text
G_(j,k;d)=<J_jV_d,J_kV_d>_(HS).                    (3.1)
```

Again, (3.1) is finite-column notation, not a global `L2` operator claim.

The diagonal values need not equal `Tr K_d` at finite `j`, because `J_j`
is typed on the varying graph marginal rather than as an isometry from the
fixed product `H_top`.  For each fixed depth, one-row graph convergence and
the nested two-row convergence give respectively

```text
lim_j G_(j,j;d)=Tr K_d,
lim_jlim_k G_(j,k;d)=Tr(QK_dQ^*).                  (3.2)
```

For arbitrary probability weights `alpha_j`, positivity gives only

```text
sum_(j,k)alpha_jalpha_k G_(j,k;d)
 =||sum_jalpha_jJ_jV_d||_(HS)^2>=0.                (3.3)
```

It supplies no comparison between the diagonal limit and the nested
offdiagonal limit in (3.2).  The exact Hilbert firewall is an orthonormal
sequence `u_j`:

```text
G_(j,k)=<u_j,u_k>=1_(j=k).                         (3.4)
```

Its diagonal is one, every separated offdiagonal coefficient is zero, and

```text
1/M^2 sum_(j,k<=M)G_(j,k)=1/M->0.                 (3.5)
```

Fejer averaging strengthens the offdiagonal escape rather than recovering
the diagonal.  The bilateral shift on one Bernoulli coordinate realizes
(3.4) with literal scalar powers.

The same observation defeats a spectral trace route.  Pointwise Rajchman
decay controls separated `G_(j,k;d)` for each fixed feature; it is compatible
with maximum diagonal norm.  A uniform spectral gap at norm one would be a
new hypothesis, and moving majority modes show it cannot be inferred from
mixing.

### 3.1 Random row selectors

Let two row indices coincide with probability `theta` and otherwise be
chosen in a late separated triangular pair.  Their expected Gram value is,
up to the graph approximation error,

```text
theta Tr K_d+(1-theta)Tr(QK_dQ^*).                 (3.6)
```

Varying `theta` merely interpolates between the two unknown endpoints.  No
stationarity identity makes (3.6) independent of `theta`.  Taking
`theta->0` recovers the relative square; taking `theta->1` recovers the
singular graph diagonal.  Randomization does not compare them.

---

## 4. Why the R-799/R-810/R-812 routes stop

### 4.1 R-799 washes out the leaf diagonal

R-799 forms a complete crossed source-tensor square normalized by
`N_d^2`.  Average Gamma is normalized by `N_d` and keeps the same-leaf
diagonal.  An orthonormal family makes the distinction exact:

```text
1/N sum_x (||h_x||^2-||Qh_x||^2)=1               (Q=0),

||1/N sum_x h_x||^2=1/N->0.                       (4.1)
```

All `N` diagonal pairs have disappeared inside an `N^2` average.  Source-
tensor mixing and the diffuse-difference estimate in R-799 are therefore
consistent with order-one average leaf Gamma.

The actual R-799 tensor is more structured than (4.1), but its proved
estimate still occurs after `J tensor J` and controls a crossed double
average.  It contains no upper bound on the separately normalized
same-leaf conditional variance.

### 4.2 R-810 identifies the missing operations, not a bound

R-810 proves that returning from the crossed tensor to the current physical
packet requires:

```text
source-diagonal evaluation of a separately read tensor;
same-fiber covariance from multiplying before conditional expectation.
                                                               (4.2)
```

The first map is unbounded from `L2(mu tensor mu)` to `L2(mu)`; the second
can carry a pure full-top parity secret while every proper pair face is
product.  These are exactly the diagonal/same-fiber operations appearing
in conditional variance.  R-799 deliberately removes them before applying
source-tensor mixing.  Thus R-810 supplies no sign or continuity estimate
which could turn R-799 decay into (0.13).

The normalizations also differ: R-810 studies the squared norm of a leaf
barycenter and hence all `x,y` cross terms, whereas (0.3) is the average of
the individual leaf norm defects.  Neither quantity bounds the other from
the frozen identities.

### 4.3 R-812 retains the common root

If `bar d_d>=epsilon`, (0.5) is a positive mean of a bounded two-replica
kernel.  R-789 spatializes it with two late rows from the same graph
sequence.  As in R-812, the two complete remote rows share the one source
root which defines conditional independence.  A positive portion can be
selected as an ordinary common-root paired-row witness.

That witness is not forbidden.  Keeping the root keeps the relative-square
covariance; translating one root away changes the conditional coupling to
an independent product and changes (0.5).  Pairing corresponding moving
roles over a fixed product base is the R-124 moving-base barrier.  Hence
R-812 gives honest provenance for nonsaturation, not its elimination.

---

## 5. R-804 subcubes and marked minimax

Let `d(omega)=int Gamma_Q(h(omega))>=0` be the leaf defect on one inherited
binary packet.  R-804's block law makes a sampled subcube vertex uniform
on the inherited cube.  Therefore its positive disintegration gives not
only the barycenter identity but also

```text
E_Z[2^(-m)sum_epsilon d(c_Z(epsilon))]
 =2^(-D)sum_omega d(omega).                        (5.1)
```

Thus random restriction preserves expected defect; it does not contract
it.  R-804 gives a fixed positive probability of a phase-good subcube.
Without an upper bound on the right side of (5.1), the phase-good event and
a low-defect event may be disjoint.  A union bound produces an intersection
only after small average Gamma has already been assumed.

The same obstruction appears at the leaf level.  Markov's inequality can
select a low-defect marked leaf exactly as R-817 does **once** the average
defect tends to zero.  It cannot prove the premise.  Minimax over a positive
packet law only rearranges the two expectations.

---

## 6. Literal graph-origin leaf firewall

Let `T` be a Bernoulli shift, let the remote role product carry its diagonal
Koopman action `U_R`, and take a pairwise-separated scalar graph sequence
whose cluster is product.  On the centered pure-top sector,

```text
Q=0.                                                (6.1)
```

Choose a bounded unit pure-top Bernoulli cylinder `F` whose distinct
diagonal translates are orthogonal, and the fixed symmetric endpoint tensor

```text
xi_B=(1 tensor F+F tensor 1)/2.                    (6.2)
```

The exact R-788/R-789 leaf is

```text
e_(d,x)=1/2(U_R^xF+U_R^(C_d-x)F).                  (6.3)
```

For the literal packet `x in W_(d-1)`, one has
`2x<=2C_(d-1)<C_d`, so `x` and `C_d-x` are distinct for every leaf.  The two
translates are therefore orthogonal and

```text
||e_(d,x)||_2^2=1/2,       Qe_(d,x)=0,
int Gamma_Q(e_(d,x))=1/2.                          (6.4)
```

There is no midpoint exception.  Every finite graph pullback is
multiplicative on its graph marginal, and the same-index kernel (2.6) is
exactly zero; no isometry from the fixed product Hilbert space is asserted.
Nevertheless

```text
bar d_d=1/2.                                       (6.5)
```

This is a genuine one-`T`, fixed-payload, scalar-power graph-origin stress
for the diagonal/relative-square inference.  It is not a stress for the
full marked premise: `Qe_(d,x)=0`, so its R-791 leaf square and every fixed
marked response are zero.

### 6.1 Conditional mark-invisible augmentation

Now suppose, only conditionally, that an actual mixing system `T_0`, graph
cluster `kappa_0`, fixed bounded finite-projective payload `xi_0` and mark
`m_0` realize a persistent R-791/R-804 family.  Form

```text
T=T_0 times T_B,                                    (6.6)
```

where `T_B` is an independent Bernoulli shift, and use the same scalar
powers on the two factors.  At every finite row the graph joining is the
product of the `T_0` graph row and the Bernoulli graph row; hence its cluster
is `kappa_0` times the product Bernoulli cluster.  Extend `m_0` trivially
over the Bernoulli coordinate and add to the fixed payload

```text
xi=xi_0+epsilon xi_B.                              (6.7)
```

Here `xi_B` is the one fixed bounded symmetric finite-projective tensor from
(6.2), so `xi` stays within the exact bounded catalogue and is independent
of `d`.  Linearity of the exact Cantor leaf construction gives
`A_(d,x)^new=A_(d,x)^old+epsilon e_(d,x)`.  The Bernoulli leaf is centered,
pure top and orthogonal to the old factor, while its conditional output is
zero.  Hence

```text
c_(d,x)^new=c_(d,x)^old,
Qh_(d,x)^new=Q_0h_(d,x)^old,                       (6.8)
```

so the **limiting** R-791 response

```text
Y_(d,x)=2Re(conjugate(c_(d,x))Qh_(d,x))
          +S(|Qh_(d,x)|^2)
```

and therefore its marked phase are unchanged.  The raw finite-graph leaf
square is not unchanged: it contains Bernoulli and cross terms before the
cluster limit.  On the other hand, orthogonality in the product factor gives

```text
bar d_d^new
 =bar d_d^old+epsilon^2/2.                         (6.9)
```

All role proper faces, the one-product-source description and literal
scalar-power graph provenance are preserved by the product construction.
Therefore a universal soft implication, applied to arbitrary admissible
payload representatives,

```text
phase persistence + graph origin -> saturation                   (6.10)
```

cannot be justified by the currently listed properties.  One must first
license removal of mark-invisible top energy.  Equation (6.9) is
conditional, not an actual multiple-mixing counterexample: its old
persistent factor is the hypothetical branch whose existence the theorem
seeks to exclude.  It does not prove that the canonical unaugmented compiler
family fails saturation.

---

## 7. Exact status of saturation

The original gate can now be stated without hidden compactness:

### `G_same-sequence-diagonal/offdiagonal-average-Gamma-saturation`

For the one actual fixed phase-persistent leaf family selected by the
compiler, prove in the target order

```text
Tr[(I-Q^*Q)K_d]
 =lim_jlim_k int C_d(Gamma_jz,Gamma_kz)dmu(z)
 ->0,                                               (7.1)
```

while every same-index integral is zero.  The estimate must keep the fixed
payload, mark, readers, tails and later-tail chronology.

Equations (0.3)--(0.9) prove that this is exactly a moving relative-square
release.  None of the soft mechanisms tested here proves it.  Moreover,
Section 6.1 shows that the statement is not stable under mark-invisible
payload augmentation.  A viable positive version therefore needs the
weakest additional input that removes this exact ambiguity:

```text
licensed response-minimal replacement in each class h~h' iff Qh=Qh'.
                                                               (7.2)
```

At Hilbert-space level this means replacing `h` by
`P_((ker Q)^perp)h`, the unique least-norm representative with the same
output.  What is open is not that abstract projection, but its realization
(or target-order approximation) by one legal fixed bounded
finite-projective graph payload, with the mark and chronology preserved.

After (7.2), the still-open assertion is (0.13) for those representatives.
If it holds, R-817 selects one marked approximate equality mode and obtains
a nonzero attained top equality.  R-823 and the R-487/PID frontier show that
even this does not yet finish the universal theorem.

Saturation is therefore theorem-strength in the following precise sense:

```text
soft marked nonproduct response
+ same-sequence scalar graph provenance
 -> empirical energy concentrates in the multiplicative domain. (7.3)
```

That is a new deterministic-secret rigidity theorem, not a consequence of
ordinary mixing, proper faces or WOT graph convergence.  It is a sufficient
route, not an established necessary property of every possible witness and
not an equivalence to the final theorem.

---

## 8. Final ledger

```text
R-791 average integrated Gamma
 -> positive trace Tr[(I-Q^*Q)K_d];                            PROVED

the same trace
 -> relative-square difference-kernel integral (0.5);          PROVED

same-index literal graph evaluation
 -> zero difference kernel;                                    PROVED

two distinct graph rows in triangular order
 -> relative-square value / Tr(QK_dQ^*);                       PROVED

same-index zero at every finite row
 -> moving two-row relative-square value tends to zero;         FALSE as a
                                                        soft inference

persistent fixed marked response
 -> positive lower bound on some output energy;                 PROVED

persistent fixed marked response
 -> trace saturation Tr(QK_dQ^*)=TrK_d-o(1);                   NO ARROW

positive-definite graph-index Gram kernel
 -> diagonal equals separated offdiagonal limit;                FALSE
                                                        shift firewall

R-799 crossed N_d^2 average decay
 -> N_d-normalized average leaf Gamma decay;                    FALSE

R-810 diagonal/covariance ledger
 -> a bounded signed transfer estimate for Gamma;               FALSE

R-812 paired complete rows
 -> elimination of the common-root relative-square witness;     OPEN

R-804 positive random subcube restriction
 -> expected average Gamma decreases;                           FALSE
                                                        equality (5.1)

Bernoulli product graph cluster + fixed Cantor leaf payload
 -> average Gamma tends to zero;                                FALSE
                                                        value 1/2

the same Bernoulli stress
 -> persistent marked R-791 response;                           FALSE
                                                        response zero

phase-persistent graph family + mark-invisible Bernoulli payload
 -> phase changes;                                              FALSE
                                                        conditional (6.8)

G_response-minimal-relative-square-saturation
 -> nonzero attained pure-top equality;                         PROVED
                                                        by R-817

response-minimal compression;                                  OPEN
relative-square saturation after compression;                  OPEN
attained decoder/PID contradiction;                             OPEN
universal multiple mixing theorem;                              OPEN
graph-origin counterexample;                                    NONE CLAIMED.
```

R-824 therefore does not close saturation.  It identifies its exact
operator and graph kernel, rules out six soft routes, and shows why any
successful proof must use response-minimal one-generator origin rather than
the bare phase-persistent family.

---

## 9. Frozen provenance

```text
fcfab6f79d34274b3ee48f900c4e479c3478f3dc5741dc8b7405e9ccfe85063d  r817_graph_origin_norm_attainment_attack.md
e4ab25e8a98ead0393edaacf9f7ccc867b8b58bd9e75787717826c6a1731db2d  audit_r817_graph_origin_norm_attainment_hostile.md
d26fd2360b3e71de0f58c44dc1cd0ce58d8fd20dac100e564fcc1ca39587453e  r791_carre_du_champ_multiplicative_domain_attack.md
338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c  r804_positive_block_subcube_packet_bridge_attack.md
f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933  r799_crossed_partition_gram_variance_attack.md
59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2  r810_current_energy_crossed_variance_comparison_attack.md
09ce1e9869d10a5230cc7580690aaef2694468800607c6686b45bca225356a41  r812_physical_replica_invariant_secret_unification_attack.md
134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005  r789_same_sequence_full_top_equivalence_audit.md
a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061  r788_strict_cofinal_two_leaf_product_gate.md
cea149184237f4ee7beb4c7a7cdc548690385c38e57564c63e1abac3ccf80726  r815_hard_response_equality_pid_frontier_attack.md
```
