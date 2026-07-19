# R-802: actual physical path commutator and R-751 typing attack

## 0. Verdict

R-800 packages the six nonlocked `00/P,11/Q` sectors into one exact chart-
grading commutator, but that commutator is analytically tautological.  This
note tries to replace it by the actual common-past conditional-projection
commutator required by R-751.

There are two canonical constructions, and neither has both required
properties.

1. Before the graph readers are split into WOT limits, the two legal
   finite-row sorting operations are replacements inside one commutative
   product algebra.  They commute exactly and retain the full sorting
   zero-loop.  Their zero commutator is not the selected nonzero mirror
   residual.
2. After spatializing one limiting Markov reader, an orthogonal conditional
   projection exists on that reader's joining space.  But the selected
   response is a projection **sandwich** with a frozen-weight atom frame,
   insertion multiplier, top selector, chart embedding and normalized
   tail.  The two mirror readers have not been put on one response-
   preserving common joining.  The response operator itself is generally
   not a conditional-expectation projection.

The sector audit is therefore:

```text
matching-row:
  one-reader spatialization exists;
  paired common-past commutator factorization is NOT ESTABLISHED;
  even if granted, R-751 decay needs a new rho=o(1) estimate;

protected/chart-changing:
  a single reader commutator leaves explicit multiplier/chart
  commutators; one-commutator factorization FAILS without new releases;

post-reader:
  pointwise fixed-future projection bounds can be written conditionally;
  the target order needs uniform/cofinal rho decay, which is FALSE as a
  soft conditional-expectation implication and OPEN for the actual table.
                                                               (0.1)
```

Thus none of the six sector blocks currently has both an actual R-751
factorization and the decay needed to close it.  Matching-row is the
closest conditional candidate; protected terms first need chart/multiplier
release, and post-reader terms need the same-order uniformity already
isolated by R-774/R-775.  This is a typing no-go for the proposed shortcut,
not a proof that no other physical commutator construction can exist.

No universal multiple-mixing theorem and no dynamical counterexample are
claimed.

---

## 1. The exact R-751 interface

Let `mathcal R subset mathcal A,mathcal B` be sigma-fields on one probability
space and let

```text
P_R=E(.|mathcal R),       P_A=E(.|mathcal A),
P_B=E(.|mathcal B),
Q_A=P_A-P_R,             Q_B=P_B-P_R.              (1.1)
```

Nestedness gives

```text
P_AP_B-P_BP_A=Q_AQ_B-Q_BQ_A,
rho(A,B|R)=||Q_AQ_B||_op,
||[P_A,P_B]||_op<=2rho(A,B|R).                     (1.2)
```

Therefore an actual response term of the form

```text
Delta=<xi,[P_A,P_B]psi>                            (1.3)
```

obeys

```text
|Delta|<=2rho(A,B|R)||xi||_2||psi||_2.             (1.4)
```

There are three independent requirements in using (1.4):

1. both order operations must be orthogonal conditional-expectation
   projections on one common physical probability space;
2. the **selected** weighted response, not merely the complete sorting
   zero-loop, must equal (1.3) with its marks, tails and chronology;
3. `rho` or the particular matrix coefficient must tend to zero in the
   target nested order.

R-751 proves (1.4) after these requirements.  It does not prove any of
them for the R-796 six-sector residual.

For a fixed finite response catalogue, genuinely typed terms can be
combined without dropping complex weights.  Put a component label into
the common past and take the Hilbert direct sum.  With

```text
Xi=direct-sum_e sqrt(|omega_e|)xi_e,
Psi=direct-sum_e phase(omega_e)sqrt(|omega_e|)psi_e, (1.5)
```

one gets one block commutator and

```text
|sum_e omega_e Delta_e|
 <=2 rho_max
   (sum_e|omega_e|||xi_e||_2^2)^(1/2)
   (sum_e|omega_e|||psi_e||_2^2)^(1/2).            (1.6)
```

This is a valid finite-linearity device only after every component has the
same kind of physical typing.  Direct sum cannot manufacture that typing.

---

## 2. The only unconditional same-row sorting operators commute

At one finite source row, retain the two old factors `t_0,t_1` and their
two natural replacements `n_0,n_1`.  The two legal complete paths are

```text
n_0n_1-t_0t_1
 =(n_0-t_0)t_1+n_0(n_1-t_1)                       (path A)
 =t_0(n_1-t_1)+(n_0-t_0)n_1.                      (path B) (2.1)
```

Equivalently, on the finite formal word algebra let `S_0` replace slot zero
and `S_1` replace slot one.  Then

```text
S_0S_1=S_1S_0,       [S_0,S_1]=0.                 (2.2)
```

On the literal physical source this is simply commutativity of the bounded
orbit-factor multiplication operators.  It preserves every finite-row
intermediate vertex and proves equality of the two complete retelescopes.

It does not kill a selected mirror corner.  For example, take

```text
t_0=1, t_1=5, n_0=3, n_1=3, D=n_0-t_0=t_1-n_1=2. (2.3)
```

Both paths in (2.1) equal `4`, while the R-779 signed mirror bracket is

```text
-Dt_1+n_0D=D(n_0-t_1)=-4                         (2.4)
```

and the other bracket has the same nonzero value.  Their **difference** is
the zero-loop.  Hence

```text
legal finite sorting commutator =0
 -/-> selected coupled residual =0.                (2.5)
```

The selected residual appears only after the telescope is decomposed into
marked corners and intermediate vertices are assigned to different reader
sectors.  Replacing the commuting `S_0,S_1` by noncommuting conditional
projections is an additional operation, not a reformulation of (2.2).

---

## 3. Why a graph reader is not already the R-751 projection

### 3.1 One-reader spatialization

For a fixed graph cluster joining `kappa(dz,da)=mu(dz)kappa_z(da)`, let

```text
J_X:L2(mu)->L2(kappa),       J_RF(z,a)=F(a),
J_Xf(z,a)=f(z).                                      (3.1)
```

The Markov reader is

```text
Q=J_X^*J_R,                                           (3.2)
```

and the conditional expectation onto the anchor field is the orthogonal
projection

```text
P_X=J_XJ_X^*,       J_XQ=P_XJ_R.                    (3.3)
```

Thus one reader can be represented by a projection **between two different
embeddings**.  The reader `Q` on its source/remote Hilbert spaces need not
be idempotent.  For example,

```text
Q=[3/4 1/4]
  [1/4 3/4]                                           (3.4)
```

is a positive constant-preserving Markov operator from a binary joining,
but `Q^2!=Q`.

The R-767 insertion has the stronger shape

```text
P_0 M_D V_kappa P_top h.                             (3.5)
```

Multiplication by a centered divided difference, the top selector and the
outer projections do not turn (3.5) into an orthogonal projection.  To
compose the `P` and `Q` orientations as `P_AP_B` and `P_BP_A`, one would
also need one common joining which carries both embeddings, both normalized
tails and the actual same-row mixed moments.  Taking an abstract relative
product of the two joining laws is not licensed: it changes the coupled
full-top response which R-756 protects.

### 3.2 The frozen atom frame is generally not a projection

Let `chi_(gamma,a,b)` be a pulled-back physical atom indicator, let
`p_gamma^g` be its frozen grouped-law weight, and let

```text
h_(gamma,a,b)=chi_(gamma,a,b)/sqrt(p_gamma^g),
S_(a,b)=sum_gamma |h_(gamma,a,b)><h_(gamma,a,b)|.   (3.6)
```

If its actual physical mass is

```text
q_gamma(a,b)=int chi_(gamma,a,b)dmu,                (3.7)
```

then `h_gamma` is an eigenvector of `S_(a,b)` with eigenvalue

```text
q_gamma(a,b)/p_gamma^g.                             (3.8)
```

For positive atoms, `S_(a,b)^2=S_(a,b)` holds only when every current mass
equals its frozen grouped mass.  The R-749 physical AFS scalar keeps
`p_gamma^g` fixed; active renormalization by `q_gamma(a,b)` would change
that scalar.  For instance, `p^g=(1/2,1/2)` and `q=(3/4,1/4)` give
eigenvalues `3/2,1/2`.

Therefore the actual hard-mark frame in the six raw sectors cannot be
called a conditional-expectation projection merely because its alphabet
is finite and its atom masses are bounded away from zero.  This obstruction
already affects the matching-row candidate before the later chart and
chronology issues are considered.

---

## 4. The exact multiplier-commutator expansion

Grant temporarily the missing common spatialization and suppose two order
paths contain one bounded multiplier `M`:

```text
P_A M P_B-P_B M P_A.                               (4.1)
```

There is an exact decomposition

```text
P_A M P_B-P_B M P_A
 =M[P_A,P_B]+[P_A,M]P_B-[P_B,M]P_A.                (4.2)
```

If `M` is measurable with respect to the common past `mathcal R`, then it
commutes with both conditional expectations and (4.2) reduces to

```text
M[P_A,P_B].                                         (4.3)
```

In that ideal chart-stable case R-751 gives

```text
|<xi,M[P_A,P_B]psi>|
 <=2||M||_infinity rho(A,B|R)||xi||_2||psi||_2.    (4.4)
```

If `M` changes with the protected root, atom, phase, arm or chart, the last
two terms in (4.2) remain.  Their soft bounds are only order one:

```text
||[P_A,M]||_op,||[P_B,M]||_op<=2||M||_infinity.    (4.5)
```

Chart transports and unequal outer embeddings create analogous defects in
addition to (4.2).  Hence the protected/chart-changing sectors cannot be
compressed to one R-751 reader commutator until those defects have been
proved to vanish or assigned to a registered release.

---

## 5. Audit of the three mirror pairs

### 5.1 Matching-row pair

The `00/P` and `11/Q` terms do share their literal finite source row.  Each
limiting reader separately has the spatialization (3.1)--(3.3).  This is
the strongest current positive statement.

It stops short of (1.3) for three reasons.

1. The two reader spatializations are not supplied on one common
   response-preserving joining.
2. The fixed-weight hard-mark frame (3.6) need not be a projection.
3. The selected insertion is a first-order marked reader coefficient, not
   the difference of the two complete projection compositions.

If a future lemma supplies a common spatialization, corrects the frame
without changing the scalar, and proves an exact common-past identity of
the form (4.3), then matching-row terms enter R-751.  Even then only the
bound (4.4) is proved: the required response-specific `rho_d->0` remains a
new analytic estimate.  Thus

```text
matching-row factorization: CONDITIONAL / NOT ESTABLISHED;
matching-row decay:         OPEN even after factorization.     (5.1)
```

### 5.2 Protected/chart-changing pair

Here the active coordinate is a side-offset/root row or changes the hard
mark, arm, phase, reader or chart.  It is therefore not one fixed
`mathcal R`-measurable multiplier carried through both orders.  Even under
the optimistic common projection model, (4.2) leaves the two explicit
multiplier commutators.  If the two charts use different embeddings, there
is also a transport defect before (4.2) can be written.

Putting every changing object into the alleged common past does not solve
the problem: it makes the corresponding conditional operation trivial
while leaving the selected marked response outside the commutator.

Consequently

```text
protected single-commutator factorization: NOT TYPED;
protected decay from R751:                  NO CURRENT ARROW.   (5.2)
```

A chart/root-lock release or estimates for every extra term in (4.2) must
occur first.  A surviving chart-stable remainder could then be reconsidered
under the matching-row interface.

### 5.3 Post-reader pair

Fixing one future branch `t` before the matching row `m` may permit a
fixed-test reader spatialization.  The target order does the opposite: the
normalized tail `h_t`, atom window and sometimes the relevant future field
are selected after `m`.  A pointwise R-751 bound would therefore involve a
moving family

```text
rho_(m,t)=rho(A_m,B_(m,t)|R_m).                     (5.3)
```

To exchange the order one needs a cofinal estimate uniform over the legal
future tail, or directly the scalar analogue,

```text
sup_(legal late t) rho_(m,t)->0                     (5.4)
```

after all earlier parameters have been frozen.  Qualitative twofold mixing
or fixed-test WOT gives only convergence for each fixed `t`.

The quantifier failure occurs for literal conditional expectations.  On a
Bernoulli sign space let

```text
mathcal R=constants,
mathcal A_m=sigma(X_m),
mathcal B_t=sigma(X_1,...,X_t).                     (5.5)
```

Then exactly

```text
rho(A_m,B_t|R)=1_(m<=t).                            (5.6)
```

For each fixed `t`, this is zero for all late `m`; for each fixed `m`, it is
one for all late `t`.  Hence the two iterated orders are zero and one.  This
is an R-751 quantifier stress on an actual conditional-expectation family,
not a realization of the full R-767 response.

Therefore

```text
post-reader factorization for each fixed future test:
    CONDITIONAL on the same missing common spatialization;

post-reader target-order factorization/decay:
    OPEN and not implied by pointwise R751 bounds.               (5.7)
```

Estimate (5.4), or equality of the relevant scalar iterated limits, is
essentially the R-774 `G_post-reader-raw-WAP` / R-775 same-order origin
transfer in conditional-correlation language.

---

## 6. Projection status alone supplies no smallness

Even after all typing is granted, two genuine conditional expectations can
have an order-one commutator.  On the uniform three-point space take

```text
mathcal A={{1,2},{3}},       mathcal B={{1},{2,3}},
mathcal R={empty,Omega}.                                  (6.1)
```

Their conditional-expectation matrices are

```text
P_A=[1/2 1/2 0],        P_B=[1   0   0],
    [1/2 1/2 0]             [0 1/2 1/2]
    [0   0   1]             [0 1/2 1/2].                 (6.2)
```

Direct calculation gives

```text
[P_A,P_B]=(1/4)[ 0 -1  1],
                  [ 1  0 -1]
                  [-1  1  0],

rho(A,B|R)=1/2,
||[P_A,P_B]||_op=sqrt(3)/4,
<e_1,[P_A,P_B]e_2>_(L2(unif))=-1/12,
<sqrt(3)e_1,[P_A,P_B]sqrt(3)e_2>_(L2(unif))=-1/4.  (6.3)
```

This satisfies the R-751 bound but does not decay.  The secret-sharing
stress in R-751 can even give conditional maximal correlation one while
all visible pairwise marginals are product.  Thus proper faces and
projection structure do not supply the missing `rho=o(1)` estimate.

---

## 7. A sufficient physical gate and quantitative ledger

The following is a sufficient interface; it is not claimed to be necessary
or absolutely minimal.

### `G_actual-six-sector-R751-path`

Before separate `P/Q` WOT limits, decompose the frozen six-sector scalar as

```text
R_d^(6)=sum_(e in F_d)
 omega_e<xi_(e,d),M_(e,d)[P_(A,e,d),P_(B,e,d)]psi_(e,d)>
 +E_d^mult+E_d^chart+E_d^comp+e_d,                 (7.1)
```

where:

1. every `P_(A,e,d),P_(B,e,d)` is an actual conditional expectation on one
   common physical finite-row probability space with one common past;
2. every `M_(e,d)` is common-past measurable and preserves the insertion,
   mark, inverse shift, normalized tail and target chronology;
3. `E_d^mult` contains exactly the extra terms in (4.2), `E_d^chart` every
   chart/embedding transport defect, and `E_d^comp` the finite sorting
   vertices not present in the selected two corners; none is discarded;
4. the catalogue is fixed finite after the response is frozen, or has a
   stated uniform weighted bound; and
5. in the target nested order,

   ```text
   sum_e |omega_e| ||M_(e,d)||_infinity
          rho_(e,d)||xi_(e,d)||_2||psi_(e,d)||_2=o(1),
   E_d^mult+E_d^chart+E_d^comp+e_d=o(1).            (7.2)
   ```

Then R-751 gives exactly

```text
|R_d^(6)|
 <=2sum_e |omega_e| ||M_(e,d)||_infinity
       rho_(e,d)||xi_(e,d)||_2||psi_(e,d)||_2
   +|E_d^mult+E_d^chart+E_d^comp+e_d|=o(1).        (7.3)
```

The frozen inputs do not establish (7.1) or (7.2).  The sector audit says
where they fail:

```text
matching-row: common projection space/frame identity + rho decay;
protected:    multiplier/chart defects before rho is relevant;
post-reader:  common projection space + cofinal uniform rho decay.
                                                               (7.4)
```

This gate is more explicit than calling the R-800 block remainder "one
commutator": it distinguishes the always-available grading commutator, the
zero finite sorting commutator, and the useful but unconstructed R-751
conditional-projection commutator.

---

## 8. Exact ledger

```text
complete finite same-row sorting paths
 -> commuting replacement operators and exact zero-loop;          PROVED

their zero commutator
 -> selected 00/P minus 11/Q response;                              FALSE

one limiting Markov reader
 -> one conditional-projection sandwich on its joining;           PROVED

Markov reader / frozen hard-mark frame
 -> orthogonal conditional-expectation projection on source;       FALSE

two separately spatialized P/Q readers
 -> one response-preserving common-past projection pair;           OPEN

matching-row selected pair
 -> actual R751 commutator factorization;                           OPEN

protected/chart-changing selected pair
 -> one reader commutator with no extra terms;                      FALSE
                                                    identity (4.2)

post-reader fixed-test projection bound
 -> target-order/cofinal rho decay;                                 FALSE
                                                    Bernoulli (5.5)--(5.6)

actual typed projection commutator
+ response-specific rho=o(1)
 -> scalar decay by R751;                                           PROVED

G_actual-six-sector-R751-path
 -> R_d^(6)->0 by (7.3);                                           PROVED

premises of that gate for any complete one of the six current sectors; OPEN

universal multiple-mixing theorem;                                 OPEN
dynamical counterexample;                                          NONE CLAIMED.
```

The useful next lemma is not “the two finite paths commute”—they already
do.  It must identify the **selected** matching-row response with a common-
past projection commutator while retaining the frozen atom normalization
and both tails, then prove a response-specific conditional-correlation
decay.  Protected and post-reader terms require their additional releases
listed in (7.4).

---

## 9. Frozen provenance

```text
ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174  r800_six_sector_block_gram_completion_attack.md
a419dc2ea99fd65913e3b95676e8b371048394cc899b6e91a0861eddf6051ceb  verify_r800_six_sector_block_gram_completion_attack.py
4b1e6402b3542f5ed5b978e11b2956659489c7d054a5ed1e6ed532087d64c7eb  six_sector_block_gram_completion_r800.sha256
e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052  r751_physical_kernel_soft_no_go.md
21f7d62c7792256e9d0c390f79b9141dcfb103b3ddff9a88f778d3437004dff0  r764_first_swap_hs_pairing_attack.md
55e10ad739a3a5bfc12ef72f0a70de6181baa6539559703ff5537a2af44dcaf8  r765_first_swap_joint_tensor_attack.md
04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28  r774_reader_last_exhaustion_attack.md
bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385  r775_same_order_origin_self_transpose_attack.md
b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119  r779_midpoint_mirror_tail_transfer_attack.md
a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2  r796_fixed_reader_compiler_exhaustiveness_audit.md
5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133  r756_psd_identification.md
```
