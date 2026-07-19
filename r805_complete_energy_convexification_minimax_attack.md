# R-805: convexifying complete positive energies does not fuse the cofinal rectangle

## 0. Verdict

Passing from the signed centered polarization terms in R-803 to the
**complete physical energy** removes one possible cancellation trap, but it
does not prove `G_centered-four-row-cofinal-Fejer-fusion`.

There is one exact positive selection statement.  If, for one translation
length `M`, a probability distribution on admissible literal late row tuples
satisfies

```text
sum_s lambda_s [M^(-1)sum_(a=1)^M ||B_(s,a)||_2^2] < epsilon,  (0.1)
```

then one literal tuple in its support has the bracketed complete energy below
`epsilon`, and one translation in that same tuple has energy below
`epsilon`.  No signed-term cancellation occurs in this selection.

Mazur, Banach--Saks and weak lower semicontinuity do not supply (0.1).  They
control instead the energy of a convexified response,

```text
||sum_s lambda_s Y_s||^2
 <=sum_s lambda_s||Y_s||^2,                         (0.2)
```

with exactly the wrong inequality direction.  Convexifying the underlying
row functions also inserts mixed-row cross terms and changes the linear
weight `lambda_s` on a literal diagonal into quadratic weights
`lambda_s lambda_t`.

This failure persists for complete nonnegative positive-definite energies in
one mixing Koopman system.  On countably many independent Bernoulli lanes let

```text
u_(n,c)=n^(-1/2)sum_(t=1)^n X_(t,c),
r_n(a)=<U^a u_(n,c),u_(n,c)>=(1-|a|/n)_+,
e_n(a)=|r_n(a)|^2.                                  (0.3)
```

The quantity `e_n(a)` is the exact rank-one physical energy

```text
e_n(a)=||K_(n,c)U^a u_(n,c)||^2,
K_(n,c)h=<h,u_(n,c)>,                               (0.4)
```

and is positive definite as a tensor-square matrix coefficient.  Yet

```text
for every fixed n:       Cesaro_a e_n(a)->0,
for every fixed a:       e_n(a)->1 as n->infinity.  (0.5)
```

More sharply, for `0<eta<1` put

```text
N_eta(M)=ceil(2M/eta).                              (0.6)
```

Every row `n>=N_eta(M)` is `eta`-accurate on the whole finite block relative
to the pointwise limit `e_infinity(a)=1`, and every such row satisfies

```text
M^(-1)sum_(a=1)^M e_n(a)>=1-eta.                    (0.7)
```

Thus no convex distribution supported on graph-accurate late rows has small
average complete energy.  This obstruction uses neither signs nor a crossed
constant: every fixed-row Cesaro residual is exactly zero.

Distinct Bernoulli color lanes make the Banach--Saks failure quantitative.
The vectors can be chosen orthonormal, so their arithmetic convex blocks
converge strongly to zero.  The physical energy of the averaged vector is
then `O(q^(-2))`, while the affine average of the `q` literal complete
energies is at least `1-eta`.  All correlations in this calculation are
nonnegative; the loss is diagonal dilution, not phase cancellation.

There is also an exact minimax gap.  For the payoff `e_n(a)`, arbitrary
probability randomization gives

```text
sup_lambda inf_nu sum_(n,a)lambda_n nu_a e_n(a)=0,
inf_nu sup_lambda sum_(n,a)lambda_n nu_a e_n(a)=1.  (0.8)
```

The missing hypothesis in Sion-type interchange is compactness/tightness of
the cofinal row family in a topology controlling the complete energy.  Mass
escapes to longer rows.

Bounded odd-majority windows give the same firewall with `||u_n||_infinity=1`;
their window complexity grows with `n`.  Hence unboundedness is not the
analytic issue.  Neither construction is asserted to be a literal
same-sequence four-row graph compiler.  They prove that positivity, positive
definiteness, one-source mixing, convexity, weak compactness and minimax alone
cannot close the gate.  A graph-specific no-escape/norm-precompactness or
affine average-energy estimate remains new input.

R-799 still removes the crossed residual **after** a licensed centered
interchange.  The present firewall has zero fixed-row residual and therefore
sits before that theorem.  Packet/marked-scalar persistence remains a
separate chronology gate.  No universal multiple-mixing theorem and no
graph-origin counterexample is claimed.

---

## 1. The exact complete-energy selection lemma

Freeze one inherited depth, all hard marks, finite readers, collision colors,
polarizations and an initial row-tail cutoff `J_0`, as in R-803.  For a legal
literal compound row tuple `s` and translation `a`, let

```text
B_(s,a) in mathcal K                              (1.1)
```

be the **whole** finite physical response before expanding its squared norm
into signed polarization terms.  Put

```text
F_M(s)=1/M sum_(a=1)^M ||B_(s,a)||_mathcal K^2.     (1.2)
```

This includes every cross-polarization and both physical replicas.  In
particular `F_M(s)>=0` for every literal tuple.

### Lemma 1.1 (affine complete-energy selection)

Let `A_M` be any set of admissible literal tuples, for example the tuples
beyond both `J_0` and the complete finite-catalogue graph threshold for
`|a|<=M`.  If a finitely supported probability vector `lambda` on `A_M`
satisfies

```text
sum_(s in A_M)lambda_s F_M(s)<=epsilon,             (1.3)
```

then there are `s_* in A_M` and `1<=a_*<=M` with

```text
F_M(s_*)<=epsilon,
||B_(s_*,a_*)||_mathcal K^2<=epsilon.               (1.4)
```

**Proof.**  If every supported `F_M(s)` exceeded `epsilon`, their convex
average would exceed it.  Once `s_*` is selected, the same argument on the
nonnegative `M` summands of (1.2) selects `a_*`.  `QED`

This is the legitimate way in which convexification could help.  It
preserves one literal same-row tuple because the averaged object in (1.3)
is the affine average of the constituent **energies**, not the norm of an
averaged response.  If every tuple in the support also carries the required
marked-packet provenance, the selection preserves that provenance at this
stage.  It does not prove that an adaptively chosen `a_*` was the previously
prescribed next packet digit.

A quantitative version is immediate: if the left side of (1.3) is at most
`delta epsilon`, then the total `lambda`-mass of tuples with
`F_M(s)>epsilon` is at most `delta`.

The missing statement is precisely the upper bound (1.3).  None of the
frozen compactness principles gives it.

---

## 2. What convexity and lower semicontinuity actually give

Package the finite translation block as

```text
Y_(s,M)=M^(-1/2)(B_(s,1),...,B_(s,M))
         in mathcal K^M.                            (2.1)
```

Then `F_M(s)=||Y_(s,M)||^2`.  For a probability vector `lambda`, write

```text
bar Y=sum_s lambda_sY_(s,M).                        (2.2)
```

The Hilbert variance identity is

```text
sum_s lambda_sF_M(s)
 =||bar Y||^2+sum_s lambda_s||Y_(s,M)-bar Y||^2.    (2.3)
```

Mazur or Banach--Saks may make the first term small.  They say nothing about
the nonnegative dispersion term.  Formula (2.3) gives an exact conditional
repair:

```text
small convexified response + small convex variance
 -> small affine average energy
 -> one good literal tuple by Lemma 1.1.            (2.4)
```

The second premise in (2.4) is a norm-tightness/no-escape hypothesis.  It is
not a consequence of weak compactness; an orthonormal sequence has zero
weak limit, convex blocks converging strongly to zero, and dispersion
tending to one.

Weak lower semicontinuity has the same direction problem.  From
`Y_s weakly ->Y` one gets only

```text
||Y||^2<=liminf_s||Y_s||^2.                         (2.5)
```

A zero limiting or convexified energy is therefore compatible with every
literal constituent having energy one.  An upper-semicontinuity or norm-
precompactness input would be needed to reverse the inference.

There are two distinct notions of row averaging.

1. Averaging the complete compound row laws makes (1.3) affine.  Lemma 1.1
   can then select a constituent, but compactness supplies no reason for
   the affine energy to be small.
2. Averaging the row functions first and then squaring produces

   ```text
   <sum_s lambda_sK_s,V^a sum_t lambda_tH_t>
    =sum_(s,t)lambda_s lambda_t<K_s,V^aH_t>.        (2.6)
   ```

   The off-diagonal terms have no literal same-row certificate, and the
   diagonal terms carry `lambda_s^2`, not the affine weights `lambda_s` in
   (1.3).

Thus (2.6) can be small while every complete energy in (1.3) is large.  The
next section realizes this with all correlations nonnegative.

---

## 3. Exact positive-definite mixing firewall

Let

```text
Omega={-1,1}^(Z times N),                           (3.1)
```

with product measure, and let `T` shift the `Z` coordinate simultaneously
on every color lane.  This is one mixing Bernoulli transformation.  Write
`X_(t,c)` for the coordinate signs and `U` for its Koopman operator.

For `n>=1` and a color `c`, define the centered degree-one function

```text
u_(n,c)=1/sqrt(n) sum_(t=1)^n X_(t,c).              (3.2)
```

It has `L2` norm one.  Direct overlap counting gives

```text
r_n(a)=<U^a u_(n,c),u_(n,c)>
      =(1-|a|/n)_+.                                 (3.3)
```

Let the row reader be the norm-one rank-one functional

```text
K_(n,c)h=<h,u_(n,c)>.                               (3.4)
```

The complete scalar output and physical energy are

```text
b_(n,c)(a)=K_(n,c)U^a u_(n,c)=r_n(a),
e_n(a)=||b_(n,c)(a)||^2=r_n(a)^2.                   (3.5)
```

This is already the whole squared norm; no signed summand has been isolated.
It also has the independent-replica four-factor expansion

```text
e_n(a)=E_[omega,omega']
 [u_n(omega)u_n(T^aomega)
  u_n(omega')u_n(T^aomega')].                       (3.6)
```

The Toeplitz kernel is positive semidefinite.  Indeed,

```text
e_n(a)=< (U tensor conjugate(U))^a
              (u_n tensor conjugate(u_n)),
              u_n tensor conjugate(u_n)>.           (3.7)
```

Consequently, for arbitrary complex `z_p` and integers `a_p`,

```text
sum_(p,q) z_p conjugate(z_q)e_n(a_p-a_q)>=0.        (3.8)
```

The tensor representation is mixing on the centered cyclic sector, but the
moving vectors concentrate their spectral mass near the invariant point.

For each fixed `n`, (3.3) has finite support, so

```text
lim_(M->infinity) 1/M sum_(a=1)^M e_n(a)=0.         (3.9)
```

For each fixed `a`, `e_n(a)->1`.  More quantitatively, if `1<=a<=M` and
`n>=N_eta(M)` from (0.6), then

```text
0<=1-e_n(a)
 =2a/n-a^2/n^2
 <=2M/n<=eta.                                      (3.10)
```

This proves both finite-block `eta`-accuracy relative to `e_infinity=1`
and the lower bound (0.7).  Therefore for every probability vector supported
on the accurate tail,

```text
sum_n lambda_n F_M(n)>=1-eta.                       (3.11)
```

Lemma 1.1 cannot fire because its premise is false, not because positive
selection loses a witness.

This example has the most favorable possible fixed-row constant: it is
zero.  The obstruction is entirely the centered row/Cesaro interchange;
there is no `36-16=20` crossed residue to blame.

---

## 4. Exact Banach--Saks/Mazur dilution without signs

Choose distinct colors `c_s` and lengths `n_s->infinity`, and put

```text
u_s=u_(n_s,c_s).                                    (4.1)
```

The vectors are orthonormal, hence weakly null.  Their arithmetic blocks

```text
z_q=1/q sum_(s=1)^q u_s                            (4.2)
```

satisfy

```text
||z_q||_2^2=1/q->0.                                 (4.3)
```

This is an exact Banach--Saks convex block, not merely a subsequential
existence statement.  Different color lanes remain orthogonal after every
common translation, so

```text
<U^a z_q,z_q>=1/q^2 sum_(s=1)^q r_(n_s)(a),
|<U^a z_q,z_q>|^2<=1/q^2.                           (4.4)
```

On the other hand, choose the whole block after the threshold
`N_eta(M)`.  Then

```text
1/q sum_(s=1)^q e_(n_s)(a)>=1-eta
                         for every 1<=a<=M.         (4.5)
```

Equations (4.4)--(4.5) compare the energy of the convexified row with the
affine average of literal complete energies.  The first tends to zero and
the second stays near one.  Every displayed `r_(n_s)(a)` is nonnegative.
There is no phase cancellation: the convexified row simply retains
quadratic diagonal mass `q*(1/q)^2=1/q`, whereas the affine literal mixture
retains linear diagonal mass `q*(1/q)=1`.

Mazur blocks behave the same way.  Strong approximation of the weak limit
zero concerns `z_q`; it neither bounds (4.5) nor turns `z_q` into one of its
constituents.  Calling the averaged function a graph row would erase the
same-row provenance and insert the mixed-color terms of (2.6).

---

## 5. Minimax and the moving-tail constraint

Let `P(N)` denote countably additive probability measures on the positive
integers, and use `e_n(a)` as a bounded bilinear payoff after randomization.

For every row distribution `lambda`, dominated convergence and (3.9) give

```text
lim_(a->infinity)sum_n lambda_n e_n(a)=0.            (5.1)
```

Therefore the row player, if committed first, cannot keep a positive payoff:

```text
sup_(lambda in P(N)) inf_(nu in P(N))
 sum_(n,a)lambda_nnu_a e_n(a)=0.                    (5.2)
```

Conversely, for every translation distribution `nu`, pointwise convergence
`e_n(a)->1` and dominated convergence give

```text
lim_(n->infinity)sum_a nu_a e_n(a)=1.               (5.3)
```

Hence

```text
inf_(nu in P(N)) sup_(lambda in P(N))
 sum_(n,a)lambda_nnu_a e_n(a)=1.                    (5.4)
```

This is the claimed minimax gap (0.8).  The probability simplex on a
countable noncompact index set does not supply the compactness required for
Sion's equality; probability mass can escape to later and longer rows.

The graph-accuracy constraint is even more explicit.  Once a Cesaro block
`1<=a<=M` is chosen, every allowed row lies beyond `N_eta(M)`, and (3.11)
forces payoff at least `1-eta`.  Choosing a row distribution first and a
very late translation afterward reverses the legal order and loses the
finite-block graph approximation.

Compactifying the row index adds an ideal boundary point carrying the
coefficient `e_infinity=1`.  That boundary point is not a literal graph row
and does not restore a small affine constituent.

---

## 6. A uniformly bounded Koopman version

The degree-one functions (3.2) have growing `L_infinity` norm.  This is not
essential to the convexity firewall.  On one Bernoulli lane, for odd `n`
put

```text
f_n=sign(sum_(t=1)^n X_t),
||f_n||_infinity=||f_n||_2=1,
E f_n=0.                                             (6.1)
```

Let

```text
rho_n(a)=<U^a f_n,f_n>,
epsilon_n(a)=|rho_n(a)|^2.                           (6.2)
```

Again `epsilon_n` is a complete rank-one nonnegative positive-definite
energy.  For `a>=n`, the two windows are independent, so `rho_n(a)=0`.

For `1<=a<n`, split the two windows into a shared sum `C` of `n-a` signs
and two disjoint sums `L,R` of `a` signs.  If

```text
sign(C+L)!=sign(C+R),                               (6.3)
```

then `|C|<=a`.  The largest atom of a sum of `n-a` fair signs is at most
`1/sqrt(n-a)`, and there are at most `2a+1` integer values in that interval.
Consequently

```text
P(f_n!=U^af_n)<=(2a+1)/sqrt(n-a),
rho_n(a)>=1-2(2a+1)/sqrt(n-a).                      (6.4)
```

Given `M` and `eta`, choose an odd `n` with

```text
n-M >= [2(2M+1)/eta]^2.                             (6.5)
```

Then for every `a<=M`,

```text
rho_n(a)>=1-eta,
epsilon_n(a)>=(1-eta)^2.                            (6.6)
```

Every fixed bounded row still has Cesaro energy zero, while sufficiently
late rows are uniformly large on the rectangle which selected them.  The
window complexity grows with `n`; this is not a claim that the frozen
literal four-row graph catalogue realizes majority windows.  It does show
that an `L_infinity` bound, positivity and one mixing Koopman action do not
repair the convexity argument.

---

## 7. Consequences for R-794/R-797/R-799/R-803

The exact interfaces now separate as follows.

### R-794

R-794 uses nonnegativity after the post-graph invariant is known: if the
Cesaro limit of the complete physical energies is small, one physical
spacer can be selected.  R-805 confirms that selection and extends it to an
affine row mixture via Lemma 1.1.  It also proves that

```text
every fixed finite-row Cesaro energy is zero
 -/-> the post-row-limit Cesaro energy is zero.      (7.1)
```

The firewall has left side zero for every row and right side one.

### R-797/R-803

The old warning that convex blocks change a nonlinear same-row coefficient
survives even after the whole squared norm is retained.  If one averages
the energies, literal selection is valid but no small average is available.
If one averages the functions, a small convexified norm is available but it
is not the affine average of literal energies.  Formula (4.5) quantifies the
gap with no signs.

Thus `G_centered-four-row-cofinal-Fejer-fusion` is not a consequence of
Mazur, Banach--Saks, weak lower semicontinuity, or minimax applied to the
complete nonnegative energy.

### R-799

R-799 proves decay of the complete crossed Gram variance after the centered
same-row interchange.  In the R-805 firewall every fixed-row Cesaro
constant is already zero, so residual control has nothing to remove.  The
failure is exactly the unlicensed interchange which precedes R-799.

A stronger alternative graph gate would be:

### `G_complete-energy-affine-cofinal-smallness`

For every sufficiently large reached depth, every required error,
translation lower bound and row-tail cutoff, find `M` and a finite
probability distribution supported on graph-accurate literal compound row
tuples such that the affine complete-energy average (1.3) is small enough
to tend to zero with depth.

Lemma 1.1 would then return one literal tuple and one physical translation,
bypassing signed centered fusion.  This gate is stronger than the current
R-803 scalar gate, and no frozen result proves its premise.  A usable
structural substitute is norm precompactness/uniform spectral exclusion of
the complete response catalogue, or the two quantitative terms in (2.4).

Even after either graph gate, choosing the good translation must still be
licensed as an adaptive continuation of the upstream marked packet.

---

## 8. Final ledger

```text
small affine average of complete literal energies
 -> one good literal row and one good translation;              PROVED

small energy of a convexified row
 -> small affine average of constituent energies;               FALSE
                                      wrong direction (2.2)--(2.3)

weak lower semicontinuity
 -> an upper bound on literal row energies;                      FALSE

small convexified energy + small convex variance
 -> one good literal row;                                       PROVED

nonnegative complete physical energy + positive definiteness
 + one mixing Koopman source + fixed-row Cesaro decay
 -> cofinal row/Cesaro fusion;                                  FALSE
                                      firewall (3.1)--(3.11)

Banach--Saks/Mazur convex blocks
 -> one small constituent complete energy;                      FALSE
                                      exact nonnegative dilution (4.1)--(4.5)

Sion/minimax without cofinal compactness
 -> interchange of row and translation choices;                FALSE
                                      exact gap 0 versus 1

uniform L_infinity bound on moving tests
 -> cofinal complete-energy fusion;                             FALSE
                                      bounded majority windows

R-799 crossed Gram-variance decay
 -> centered same-row interchange;                              NO ARROW

G_complete-energy-affine-cofinal-smallness
 -> literal physical energy/spacer selection;                   SUFFICIENT, OPEN

G_centered-four-row-cofinal-Fejer-fusion;                        OPEN

adaptive selected spacer
 -> inherited marked scalar persists;                           OPEN SEPARATE

R-805
 -> universal multiple mixing or graph-origin counterexample;   NOT OBTAINED.
```

## Frozen inputs

```text
r794_direct_adaptive_physical_diagonal_attack.md
r797_metastable_double_cesaro_fusion_attack.md
r799_crossed_partition_gram_variance_attack.md
r803_centered_four_row_cesaro_interchange_attack.md
```
