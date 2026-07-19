# R-863: hostile audit of response-minimal strict spectrum R-859

## 0. Verdict

**REPAIR REQUIRED / ONE FALSE ENDPOINT SPAN PASSAGE / REMAINING CORE
LEMMAS ACCEPTED.**

Most of frozen R-859 survives independent hostile audit.  In particular:

- `nu_d(B)=Tr[K_d 1_B(S_d)]` is a finite positive measure even when
  `K_d` and `S_d` do not commute;
- the trace, output, defect and edge-tightness identities are exact;
- response minimality removes only the atom at zero, and the near-kernel and
  fixed-mark firewalls are valid;
- the fixed-depth graph selector and every fixed finite operator-valued
  `P/Q` path limit are legal;
- the weighted Hilbert--Schmidt integrals are correct without a commutation
  assumption on `K_d`;
- the common/private dilation, compact-commutant lemma, and typed distinction
  from R-857 are correct.

Claim 4 and Section 5 are not valid as written when `S_d` has eigenvalue
one.  The ideal `N`-row Gram is then singular on equality-sector difference
directions.  Moore--Penrose inversion is not continuous under the available
pairwise Gram convergence, and projections onto the actual simultaneous row
span need not converge to the Moore--Penrose projection of the limiting
Gram.

There is an exact counterexample.  Take `E=R^2`,

```text
S=diag(1,t),                       0<t<1.               (0.1)
```

In an ambient Hilbert space choose orthonormal `c,v,r_1,r_2,...`.  Let

```text
e_j=alpha_j c+beta_j v,
w_j=-beta_j c+alpha_j v,
g_j=sqrt(t)w_j+sqrt(1-t)r_j,
J_j(x,y)=x e_j+y g_j,                                  (0.2)
```

where `alpha_j^2+beta_j^2=1`, all `beta_j` are distinct, and
`beta_j->0`.  Every `J_j` is an isometry,

```text
J_j ->Q in WOT,                  Q^*Q=S,
J_i^*J_j ->S                                           (0.3)
```

uniformly on late pairs.  But any two old equality vectors `e_i,e_j` span
`span{c,v}` exactly.  Therefore their row ranges already capture squared
norm `t` from the strict vector `g_k`, while R-859 predicts

```text
D_2(t)=2t^2/(1+t)<t.                                   (0.4)
```

The independent checker realizes (0.2) rationally at `t=9/25`, obtaining
actual capture `9/25=153/425` versus the claimed `81/425`.

The theorem route is salvageable by an exact dichotomy, but the frozen text
must be repaired:

```text
S_d has eigenvalue 1
 -> a bounded fixed-depth equality vector is already attained; BYPASS C3;

no attained equality vector
 -> max spectrum(S_d)<1 at every fixed d;
 -> the N-row Gram is uniformly invertible on difference directions;
 -> the stated D_N/R_N formulas and N->infinity residual limit are legal.
```

Thus the correct patch is to delete the assertion that endpoint cases follow
from the Moore--Penrose formula, insert the attainment-or-strict-upper-gap
dichotomy, and state the graph-span formula only in the second branch.  The
abstract ideal common/private dilation continues to realize the continuous
endpoint formulas, but pairwise graph Gram limits alone do not.

One theorem-wide status update is also needed.  R-862's bounded polynomial
filter removes approximate-null output escape while preserving a fixed mark.
Therefore R-859's claim that an additional uniform inverse/tightness
principle is needed applies to proving edge-tightness for the **unfiltered
original leaves**, not to every possible analytic route through C3.  The
visible strict-band graph coherence gate remains open in either formulation.

R-859/R-863 proves neither C3 saturation, a graph-origin counterexample, nor
multiple mixing.  The fixed-payload spectral-edge release remains open.

---

## 1. Frozen provenance

The primary manifest `response_minimal_strict_spectrum_r859.sha256` has
SHA-256

```text
fff69ffae34ea44519c563e8eab34b0cfa46dbcbabebca10ea1cc99cf2de116b.
```

It freezes

```text
cfac66b38c90d92e7c99de445003cd74532cd927a6d63403578f8b6fe5447e1e
  r859_response_minimal_strict_spectrum_attack.md

04b04f45662201ce10019ba8ca1348a29ba6142712b34d15e4a2ee3b945952ca
  verify_r859_response_minimal_strict_spectrum_attack.py
```

and pins the audited R-824/R-826 bundles and the frozen R-855/R-857 inputs.
The primary manifest and checker pass, but their checks do not test
discontinuity of simultaneous-range projection at an eigenvalue-one limit.
R-863 did not edit a primary artifact.

The independent hostile checker has SHA-256

```text
432d6f70f0bdc352c114aaa74cc033240c243f729aba6c29af43e0690b0a894e
  verify_audit_r859_response_minimal_strict_spectrum_hostile.py
```

and contains the exact endpoint counterexample.

---

## 2. The noncommuting empirical spectral measure

Let `E=ran K_d`, suppress `d`, and put

```text
S_E=P_E S|_E,
nu(B)=Tr[K 1_B(S_E)].                                  (2.1)
```

Although `K` need not commute with `S_E`, (2.1) is positive.  If
`P=1_B(S_E)`, then

```text
Tr(KP)=Tr(PKP)>=0.                                     (2.2)
```

Finite-dimensional spectral additivity makes `nu` a finite positive
measure.  For every bounded Borel `phi`, spectral decomposition and cyclicity
give

```text
integral phi(t)dnu(t)=Tr[K phi(S_E)].                  (2.3)
```

Since `K=P_EKP_E`, ambient and compressed first moments agree:

```text
Tr K=integral 1dnu,
Tr(SK)=Tr(S_EK)=integral t dnu,
Tr[(I-S)K]=integral(1-t)dnu.                           (2.4)
```

No product such as `KS_E` is being declared positive; only its cyclic trace
is used.

Every positive-weight leaf lies in `E`, and `K` is positive definite on its
range.  Response minimality gives `E subset (ker Q)^perp`.  Hence for
`0!=h in E`,

```text
<h,S_Eh>=<h,Sh>=||Qh||^2>0.                            (2.5)
```

Thus `S_E>0` as a finite matrix and `nu({0})=0`.  Its least eigenvalue may
still tend to zero with depth.

---

## 3. Defect and edge-tightness

Let `delta_d=int(1-t)dnu_d` and assume the frozen uniform trace bound
`nu_d([0,1])<=M`.  For every fixed `epsilon>0`,

```text
epsilon nu_d([0,1-epsilon])<=delta_d.                  (3.1)
```

Conversely,

```text
delta_d
 <=nu_d([0,1-epsilon])+epsilon M.                      (3.2)
```

Equations (3.1)--(3.2) prove

```text
delta_d->0
 iff nu_d([0,1-epsilon])->0 for every epsilon>0.       (3.3)
```

The total-mass bound is essential in the reverse implication and is present
because the legal leaves are uniformly bounded.

For the output measure

```text
omega_d(B)=Tr[K_d S_d^(1/2)1_B(S_d)S_d^(1/2)],        (3.4)
```

cyclicity and commutation of the spectral functions give

```text
domega_d(t)=t dnu_d(t),
delta_d=int_(0,1] (1-t)/t domega_d(t).                 (3.5)
```

This formula is finite at each fixed depth because `S_d>0`, but it has no
uniform integrability near zero.

---

## 4. Response minimality, near-kernel escape, and the mark

The diagonal firewall

```text
Se_0=rho^2e_0,
Se_n=epsilon_ne_n,
epsilon_n downarrow0,
K_n=|e_0><e_0|+|e_n><e_n|                             (4.1)
```

has `ker S=0` but

```text
Tr(SK_n)->rho^2>0,
Tr[(I-S)K_n]->2-rho^2>0.                               (4.2)
```

It proves that exact kernel removal does not control approximate-null input
energy.  The scalar strict channel `S=rho^2I` likewise has the exact ratio

```text
defect=(rho^(-2)-1) output.                             (4.3)
```

The noisy-parity probability model in R-859 is normalized and positive; all
proper marginals are uniform product, `QH=rho X`, and

```text
Center(|Q(1+H)|^2)=2rho X.                             (4.4)
```

Thus a fixed mark can coexist with a strictly lossy response-minimal sector.
Its iid lift has the stated positive-entropy/non-graph scope.

Under the frozen phase-persistent selection, a positive fixed marked average
does imply a positive average output energy.  In the linear branch this is
Cauchy--Schwarz/Jensen applied to `Qh_x`; in the quadratic branch the uniform
`L-infinity` leaf bound controls the centered square by the output `L2`
energy.  After the R-817 branch split one obtains

```text
Tr(SK_d)=sum_xw_x||Qh_x||^2>=c_0>0.                   (4.5)
```

Equation (4.5) says only `int t dnu_d>=c_0`; it does not imply (3.3).

---

## 5. Fixed-depth graph selector

Fix `d` first.  The finite empirical space `E_d` is spanned by bounded
admissible leaf tensors from one fixed-depth catalogue.  Literal substitution
therefore defines

```text
J_j:E_d->L2(mu)                                        (5.1)
```

without asserting any graph restriction on the whole product `L2` space.

The one-row product limit gives

```text
J_j^*J_j->I_(E_d),                                     (5.2)
```

and graph-cluster convergence gives `J_j->Q|_(E_d)` in WOT.  For fixed `i`,

```text
J_i^*J_j->J_i^*Q,                                      (5.3)
```

then sending `i` later gives

```text
J_i^*Q->Q^*Q|_(E_d)=S_d.                               (5.4)
```

This is an iterated limit.  A standard triangular selection on a finite
matrix catalogue makes all same-row Grams close to `I` and every selected
late cross Gram close to `S_d`.  Because depth is already frozen, only
finitely many payload offsets occur.  Each new scalar-power row can avoid a
growing finite neighborhood of all prior physical times.  Hence arbitrary
fixed blocks, and slowly growing blocks with prescribed accuracy, are legal.

No uniform-in-depth convergence or higher-order mixing has been used.

---

## 6. Operator-valued `P/Q` paths

For late rows put

```text
G_j=J_j^*J_j,
Pi_j=J_jG_j^(-1)J_j^*.                                (6.1)
```

Individual `G_j` tend to `I`, so their inverses are stable.  If a path
retains projections at `t_1<...<t_l`, exact multiplication gives a finite
product of cross Grams and individual `G_t^(-1)`.  Along the selector it
tends to

```text
S_d^(l+1).                                             (6.2)
```

Expanding every complementary projection `I-Pi_t` by inclusion-exclusion
therefore yields, for a word with `p` range and `q` complementary choices,

```text
W_epsilon->S_d^(p+1)(I-S_d)^q.                        (6.3)
```

No multiplication of WOT limits occurs: the exact finite matrix identity is
formed before taking the block limit.  Summing all words before the limit
telescopes to the endpoint cross Gram, and the limiting binomial identity is

```text
sum_epsilon S_d^(p+1)(I-S_d)^q=S_d.                   (6.4)
```

The endpoint defect found in Section 8 below does not affect (6.1)--(6.4):
only individual row inverses occur here, and those converge to `I` rather
than to a singular multirow Gram.

---

## 7. Weighted Hilbert--Schmidt integrals

Let `F_epsilon(S_d)=S_d^(p+1)(I-S_d)^q` and multiply on the right by
`K_d^(1/2)`.  Even when `K_d` and `S_d` do not commute,

```text
||F_epsilon(S_d)K_d^(1/2)||_HS^2
 =Tr[K_d F_epsilon(S_d)^2]
 =integral F_epsilon(t)^2dnu_d(t).                    (7.1)
```

Summing over the `2^(m-1)` words gives

```text
sum_epsilon||limit Z_epsilon||_HS^2
 =integral t^2[t^2+(1-t)^2]^(m-1)dnu_d(t).            (7.2)
```

The coherent sum is `S_dK_d^(1/2)`, with squared norm

```text
integral t^2dnu_d(t).                                 (7.3)
```

Dominated convergence sends (7.2) to the mass at `t=1`; the factor `t^2`
kills the atom at zero.  Hence the path tree can see visible strict mass via
coherence but is insensitive to sufficiently low spectral mass.  These
formulas pass unchanged.

---

## 8. Failure of the `N`-range graph-span formula at `t=1`

The ideal multirow Gram is

```text
G_N^ideal=I_N tensor(I-S_d)+11^* tensor S_d.           (8.1)
```

At a spectral value `t<1`, its difference directions have eigenvalue
`1-t`; at `t=1` that eigenvalue is zero.  R-859 says the endpoint follows
from the Moore--Penrose projection formula.  This is the invalid step:
Moore--Penrose inverses and range projections are discontinuous when rank
drops.

Here is the counterexample from the verdict in exact detail.  Choose

```text
alpha_j=(j^2-1)/(j^2+1),
beta_j=2j/(j^2+1),
t=9/25.                                                 (8.2)
```

Then (0.2) consists of two orthonormal columns, so `J_j^*J_j=I`.  For
distinct late `i,j`, direct inner products give

```text
<e_i,e_j> ->1,
<g_i,g_j> ->t,
<e_i,g_j>,<g_i,e_j> ->0.                               (8.3)
```

Thus every required pairwise Gram tends to `S=diag(1,t)`, and `J_j` tends
weakly to the map `e_1|->c`, `e_2|->sqrt(t)v`.

For any distinct old indices `i,j`, the determinant of the two coefficient
pairs `(alpha_i,beta_i),(alpha_j,beta_j)` is nonzero.  Hence

```text
span{e_i,e_j}=span{c,v}.                               (8.4)
```

The new strict column is

```text
g_k=sqrt(t)w_k+sqrt(1-t)r_k,
w_k in span{c,v}.                                     (8.5)
```

Its projection on the old full row span therefore has squared norm exactly
`t`; old private vectors are orthogonal to `r_k`.  But inversion of the
singular ideal Gram as if ranges converged continuously gives

```text
D_2(t)=2t^2/(1+t)=81/425,
t=153/425.                                             (8.6)
```

This refutes the claimed actual graph-span limit.  Notice that every vector
`e_j` converges strongly to `c`; normalized infinitesimal difference
directions nevertheless survive in the span.  Strong convergence of each
equality column does not repair range-projection discontinuity.

The abstract common/private dilation chooses all equality columns literally
equal and therefore realizes the Moore--Penrose ideal.  That is one model,
not a consequence of the pairwise graph Gram ledger.

---

## 9. Exact salvage: attainment or a strict upper gap

The false endpoint passage is avoidable in the unresolved branch.  Suppose
`S_dh=h` for `0!=h in E_d`.  More generally, if `h` is an eigenvector of the
compression with eigenvalue one, then

```text
<h,Sh>=<h,S_dh>=||h||^2.                               (9.1)
```

Because `0<=S<=I`, (9.1) implies

```text
(I-S)^(1/2)h=0,
Sh=h                                                   (9.2)
```

in the full remote Hilbert space.  The vector `h` is a finite linear
combination of the fixed-depth bounded admissible leaves.  It is therefore a
bounded attained equality vector and the proof can leave C3 for the attained
C4 branch immediately.

In the complementary branch assume there is no nonzero equality vector.
Then no finite compression `S_d` has eigenvalue one.  Since `E_d` is finite,

```text
0<S_d<=rho_d I,                    rho_d<1.             (9.3)
```

For every `N`, the ideal Gram (8.1) now has lower bound

```text
G_N^ideal >=(1-rho_d)I                                (9.4)
```

on all difference directions.  The common direction has eigenvalue at least
one.  Hence ordinary inverse continuity is uniform in `N` apart from the
finite block-size accumulation of entry errors.  Freeze `d` and `N`, then
choose the triangular graph block so accurate that its matrix-norm error is
small relative to (9.4).  For growing `N`, choose the finite catalogue error
after `N` is fixed.  This legally yields

```text
D_N(S_d)=NS_d^2[I+(N-1)S_d]^(-1),
R_N(S_d)=(I-S_d)(I+NS_d)[I+(N-1)S_d]^(-1.             (9.5)
```

Finite-dimensional spectral convergence then gives

```text
Tr[K_dR_N(S_d)]->Tr[K_d(I-S_d)]=delta_d.              (9.6)
```

Thus the intended residual conclusion is correct after the explicit
attainment-or-strict-upper-gap dichotomy.  The frozen primary must not claim
(9.5) from Moore--Penrose continuity at `t=1`.

---

## 10. Common/private dilation

For any contraction `Q`, put `S=Q^*Q` and `D=(I-S)^(1/2)`.  In one common
output space and mutually orthogonal private copies define

```text
mathcal J_jh=Qh direct_sum (Dh in private copy j).     (10.1)
```

Then exactly

```text
mathcal J_j^*mathcal J_j=I,
mathcal J_i^*mathcal J_j=S              (i!=j).         (10.2)
```

The private coordinate moves weakly to zero, so the common WOT limit is `Q`.
All fixed output marks see the same `Qh`, while the full defect remains in
orthogonal private directions.  Adding complements permits unitary
extensions.  This validates the abstract Gram/mark/cocycle firewall.

At an eigenvalue-one sector `D=0`, all ideal equality columns in (10.1) are
identical; this explains why the ideal Moore--Penrose formula is true for
this particular dilation.  The counterexample in Section 8 shows that graph
pairwise limits do not force that stable realization.

---

## 11. Compact commutant subcase

Intertwining gives `SU_R=U_RS`.  On a centered reducing sector of the mixing
diagonal Koopman action, let `C>=0` be compact and commute with `U_R`.  If
`C!=0`, compact positive spectral theory supplies a nonzero finite-dimensional
positive-eigenvalue eigenspace.  Commutation makes it invariant, contradicting
weak mixing.  Therefore `C=0`.

Applying this to `S` and `I-S` proves

```text
S compact     ->S=0,
I-S compact   ->S=I.                                  (11.1)
```

Any nonzero global strict spectral projection must likewise be
infinite-dimensional.  This is a theorem about the global commuting channel
operator, not about a finite empirical compression `S_d`; the primary keeps
that typing straight.

---

## 12. Typed distinction from R-857

R-859's objects are

```text
S=Q^*Q                         on H_top,
K_d^leaf=sum_xw_x|h_x><h_x|    on H_top.               (12.1)
```

The operator `S` commutes with the diagonal remote Koopman action and is
formed before attainment.  It can be noncompact.

R-857 begins only after a pointwise equality secret exists, reshapes that
one vector into a Hilbert--Schmidt role operator `B_h`, and forms

```text
K_secret=B_h^*B_h              on one remote role.     (12.2)
```

This later operator is trace class and its conjugacy orbit wanders under
mixing.  The spaces, chronology, compactness and covariance laws differ.
A spectral projection of (12.1) need not be one legal payload; a spectral
projection of (12.2) need not be a pointwise Borel common observable.

The typed distinction from R-857 is therefore correct, and the endpoint
repair in Section 9 does not merge the two gates.

---

## 13. R-862 update and final ledger

R-859 correctly observes that crossed path moments start with a factor `t`
and therefore do not directly control unfiltered mass escaping to zero.  It
overstates this only if read as a theorem-wide necessity.  R-862 now uses the
bounded polynomial

```text
p_N(t)=1-(1-t)^N                                       (13.1)
```

to remove approximate-null **output** escape uniformly while preserving the
fixed marked response.  This does not prove original-leaf edge-tightness and
does not spatialize `p_N(S)` as a graph payload, but it reduces the analytic
marked obstruction to a visible strict band.

Accordingly the corrected ledger is

```text
noncommuting empirical measure and trace moments;                    PASS

defect <=> edge-tightness under uniform trace bound;                 PASS

response minimality -> no zero atom, not a lower spectral gap;       PASS

fixed mark -> positive output moment, not edge-tightness;            PASS

fixed-depth all-separated Gram selector;                             PASS

operator P/Q path limits and weighted HS integrals;                  PASS

actual N-range formula when S_d has eigenvalue 1;                    FAIL
                                            range-projection counterexample

attained equality or max spec(S_d)<1 dichotomy;                      PASS

N-range formulas/residual in the no-attainment branch;               PASS

abstract common/private dilation;                                   PASS

compact positive commutant lemma;                                   PASS

typed separation from R-857;                                        PASS

R-862 polynomial bypass of approximate-null analytic branch;         NEW

fixed-payload visible-strict graph coherence release;                 OPEN

C3 saturation / universal multiple mixing;                            OPEN.
```

The audit verdict remains **REPAIR REQUIRED** because Claim 4 is false as
written.  After the precise Section 9 patch, the intended no-attainment
Schur residual and the global open gate survive.
