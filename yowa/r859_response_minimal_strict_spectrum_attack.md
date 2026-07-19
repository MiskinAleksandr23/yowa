# R-859: response minimality removes the kernel, but strict spectrum survives as an operator-valued return tree

## 0. Verdict

**EXACT EMPIRICAL SPECTRAL NORMAL FORM / EXACT RESPONSE-MINIMAL
NEAR-KERNEL FIREWALL / LEGAL OPERATOR-VALUED `N`-ROW RETURN TREE / COMPACT
COMMUTANT SUBCASE CLOSED / SAME-ONE-`T` STRICT-SPECTRUM RELEASE OPEN.**

Grant theorem-wide bridge C2 in its strongest useful form: one fixed
bounded symmetric finite-projective payload has already produced the
actual response-minimal R-791/R-804 leaves, with every reader, mark, tail
and chronology choice preserved.  Thus, on the remote pure-top space
`H_top`,

```text
Q:H_top->L2_0(mu),          S=Q^*Q,       0<=S<=I,
P_0=1_(0,1](S)=P_((ker Q)^perp),
h_(d,x) in P_0H_top.                                      (0.1)
```

Let the normalized leaf weights be `w_(d,x)` and put

```text
K_d=sum_x w_(d,x)|h_(d,x)><h_(d,x)|.                    (0.2)
```

The leaves are uniformly bounded, so `Tr K_d<=M` for one fixed `M`.
R-824 identifies bridge C3 as

```text
delta_d:=Tr[(I-S)K_d] ->0.                              (0.3)
```

R-859 does not prove (0.3).  It sharpens it in six exact ways.

1. On `E_d=ran K_d`, let `S_d=P_(E_d)S|_(E_d)` and define the finite
   positive measure

   ```text
   nu_d(B)=Tr[K_d 1_B(S_d)].                            (0.4)
   ```

   Then

   ```text
   Tr K_d=int 1 dnu_d,
   Tr(SK_d)=int t dnu_d,
   delta_d=int(1-t)dnu_d.                              (0.5)
   ```

   Response minimality says only `nu_d({0})=0`.  Saturation is equivalent
   to the much stronger edge-tightness

   ```text
   nu_d([0,1-epsilon])->0       for every epsilon>0.    (0.6)
   ```

   Persistent marked response gives a positive amount of output energy
   `int t dnu_d`; it does not imply (0.6).
2. Failure of C3 has two spectrally different forms.  Energy may escape
   through eigenvalues tending to zero, where the outputs are
   asymptotically invisible despite exact response minimality, or through
   a visible strict band `eta<=t<=1-epsilon`.  Removing `ker Q` eliminates
   neither.  In polar output coordinates `domega_d=t dnu_d`,

   ```text
   delta_d=int_((0,1]) (1-t)/t domega_d(t).             (0.7)
   ```

   Thus exact least-norm inversion amplifies, rather than erases, a
   low-singular-value output component.
3. Fix `d` before choosing graph rows.  There is a legal arbitrarily long
   selector of literal substitution maps `J_j:E_d->L2(mu)` for which all
   scalar graph times are pairwise separated and

   ```text
   J_j^*J_j ->I_(E_d),       J_i^*J_j ->S_d  (i<j).     (0.8)
   ```

   If `Pi_j` projects onto `ran J_j`, every `P/Q` path through `m-1`
   intermediate ranges has the exact fixed-block limit

   ```text
   J_0^*X_1...X_(m-1)J_m
      ->S_d^(p+1)(I-S_d)^q,                            (0.9)
   ```

   where `p,q` count range and complementary-range choices.  Hence every
   strict spectral value `0<t<1` supports precisely the same binomial
   common/private return tree as the Schmidt weights in R-855.
4. There is an essential attainment/strict dichotomy before projecting on
   simultaneous row ranges.  If `S_d` has eigenvalue one, then its bounded
   eigenvector `h in E_d` satisfies `Sh=h` globally and is already an
   attained equality mode; C3 is bypassed.  In the complementary branch
   `max spec(S_d)<1`.  Only in that branch, projecting a new row onto the
   simultaneous span of `N` old row ranges captures

   ```text
   D_N(S_d)=N S_d^2[I+(N-1)S_d]^(-1) ->S_d,            (0.10)
   ```

   while its Schur residual is

   ```text
   R_N(S_d)
    =(I-S_d)(I+N S_d)[I+(N-1)S_d]^(-1)
      ->I-S_d.                                          (0.11)
   ```

   Consequently, in the no-attainment branch,

   ```text
   Tr[K_d R_N(S_d)] ->delta_d.                          (0.12)
   ```

   Arbitrarily many graph rows retain the entire C3 defect in the
   no-attainment branch; Bessel and span-saturation arguments do not remove
   it.  The corresponding endpoint statement at eigenvalue one is false:
   infinitesimal tilts of equality directions can change a simultaneous
   span discontinuously.  That endpoint is not needed because it has
   already entered the attained branch.
5. The ideal ledger is realized for every contraction.  With
   `D=(I-S)^(1/2)`, the common-plus-private isometries

   ```text
   mathcal J_j h=Qh in H_common  direct_sum  Dh in H_j (0.13)
   ```

   obey `mathcal J_j^*mathcal J_j=I` and
   `mathcal J_i^*mathcal J_j=S` for `i!=j`.  They preserve every common
   output and fixed mark while retaining exactly the response-minimal
   defect.  This is an operator/mark firewall, not a scalar-power graph
   realization.
6. There is one genuine positive subcase.  Since `S` commutes with the
   mixing diagonal Koopman action, a compact `S` on a centered invariant
   sector must be zero, and a compact `I-S` must be zero.  Hence compact
   response channels have no nonzero response-minimal sector, while a
   compact defect forces exact saturation.  More generally, every
   nonzero strict spectral band must be infinite dimensional.  C3's
   remaining obstruction is necessarily diffuse/infinite-rank.

The exact remaining gate is therefore

### `G_fixed-payload-graph-spectral-edge-release`

Use that the response-minimal leaves in (0.1)--(0.2) are all unequal-power
restrictions of **one fixed finite-projective payload**, and that every
`J_j` in (0.8) is a literal separated scalar-power row of one mixing
zero-entropy action, to prove (0.6).  Equivalently, eliminate both

```text
approximate-null escape:  nu_d((0,eta_d))->positive, eta_d->0;

visible strict escape:    nu_d([eta,1-epsilon])->positive. (0.14)
```

For the visible part it is enough to force aggregate decoherence of the
binomial paths in (0.9).  For the approximate-null part one additionally
needs a uniform response-inverse/tightness principle; multirow crossed
cores start with a factor `S_d` and do not see mass converging to zero.
Neither principle follows from ordinary twofold mixing, the fixed mark,
response minimality, positivity, or any finite collection of graph rows.

There is no single already-proved spectral escape lemma combining C3 with
R-857.  Here `S=Q^*Q` commutes with the diagonal action and may be
noncompact.  R-857's later secret core is a trace-class operator which
does **not** commute and whose conjugacy orbit wanders.  It appears only
after C3 attainment and C4 equality exposure.  Spectral projections in
the two arguments also have different typing.  The two gates are
consecutive, not interchangeable.

R-859 proves no saturation theorem, no strict-channel exclusion in the
general diffuse case, no graph-origin counterexample, and no multiple-
mixing theorem.

---

## 1. Exact spectral form after response minimization

The fixed response-minimal payload guarantees

```text
h_(d,x)=P_0h_(d,x),       P_0=P_((ker Q)^perp).         (1.1)
```

Let `E_d` be the finite-dimensional range of `K_d`.  Every positive-weight
leaf belongs to `E_d`, and `K_d` is positive definite on that range.  Put

```text
S_d=P_(E_d)S|_(E_d).                                    (1.2)
```

Since `S=Q^*Q`, for `0!=h in E_d subset P_0H_top`,

```text
<h,S_dh>=||Qh||_2^2>0.                                 (1.3)
```

Thus `0<S_d<=I` as a finite matrix.  Its eigenvalues may approach zero as
`d` grows; (1.3) gives no uniform lower bound.

Functional calculus for the finite matrix `S_d` defines (0.4).  Cyclicity
of the finite trace gives

```text
int 1 dnu_d=Tr K_d,
int t dnu_d=Tr(S_dK_d)=Tr(SK_d),
int(1-t)dnu_d=Tr[(I-S)K_d].                            (1.4)
```

This proves (0.5).  It does not require `K_d` to commute with `S_d`.

Uniform boundedness of the legal leaf catalogue gives

```text
sup_d nu_d([0,1])=sup_d Tr K_d<=M.                     (1.5)
```

For every `epsilon>0`,

```text
epsilon nu_d([0,1-epsilon])<=delta_d,                 (1.6)

delta_d
 <=nu_d([0,1-epsilon])+epsilon M.                      (1.7)
```

Equations (1.6)--(1.7) prove the equivalence of (0.3) and (0.6).
Response minimality proves only that the atom at the left endpoint is
absent at every fixed depth.

### 1.1 Output spectral measure and the inverse penalty

Restrict the channel to the finite empirical space.  Its polar
decomposition is

```text
Q_d:=Q|_(E_d)=W_d S_d^(1/2),
Q_d^*Q_d=S_d.                                          (1.8)
```

Because `S_d>0`, `W_d` is an isometry from `E_d` onto `ran Q_d`.  Define

```text
omega_d(B)=Tr[K_d S_d^(1/2)1_B(S_d)S_d^(1/2)]
           =int_B t dnu_d(t).                         (1.9)
```

The measure `omega_d` is the output-energy spectral measure after the
partial isometry `W_d` is discarded.  Because `nu_d({0})=0`,

```text
Tr(SK_d)=int domega_d,
delta_d=int (1-t)/t domega_d.                         (1.10)
```

Formula (1.10) is the exact response-minimal inverse ledger.  A prescribed
output component at singular value `sqrt(t)` has least input cost `1/t`
and defect-to-output ratio `(1-t)/t`.  Kernel removal makes this finite at
each fixed `d`; it gives no uniform integrability near `t=0`.

### 1.2 What the fixed mark actually gives

The R-791 bound and the uniform leaf bound imply that a persistent fixed
marked response forces, after the phase-persistent selection,

```text
Tr(SK_d)=sum_xw_(d,x)||Qh_(d,x)||_2^2>=c_0>0          (1.11)
```

for some fixed `c_0` (with harmless changes for the linear/quadratic
branch and the normalized weights).  Spectrally this is

```text
int t dnu_d>=c_0.                                     (1.12)
```

This only keeps some response energy from vanishing.  For every fixed
`0<rho<1`, the measure `nu=delta_(rho^2)` has positive first moment and

```text
int(1-t)dnu=1-rho^2>0.                                (1.13)
```

One may also add arbitrary mass at eigenvalues tending to zero without
changing (1.12) appreciably.  Thus a mark can be carried by one response
band while an unavoidable least-norm near-kernel component carries the
defect.  The full-output response quotient prevents simply deleting that
component when its output is small but nonzero.

---

## 2. The exact near-kernel and scalar-strict firewalls

The distinction between `ker Q` and approximate kernel is not semantic.
Let `H=ell2({0,1,2,...})`, choose

```text
S e_0=rho^2e_0,       S e_n=epsilon_n e_n,
0<rho<1,              epsilon_n downward 0.            (2.1)
```

Then `ker S={0}`, so every vector is response minimal for
`Q=S^(1/2)`.  Nevertheless, for

```text
K_n=|e_0><e_0|+|e_n><e_n|,                            (2.2)
```

one has

```text
Tr(SK_n)=rho^2+epsilon_n ->rho^2>0,
Tr[(I-S)K_n]=2-rho^2-epsilon_n ->2-rho^2>0.            (2.3)
```

A fixed output mark can read the `e_0` component forever; the second
component is an exact least-norm preimage of its small nonzero output and
retains asymptotically full defect.  This is an abstract spectral firewall,
not a payload or graph construction.

Even a uniform lower response bound does not solve C3.  If

```text
S=rho^2I,                                               (2.4)
```

then every input is response minimal and

```text
Tr[(I-S)K_d]=(rho^(-2)-1)Tr(SK_d).                     (2.5)
```

This is the sharp R-826 strict-sector lower bound, now expressed for the
whole empirical covariance.  Persistent output forces persistent defect.

There is a finite probability realization of the mark/strict-channel
ledger.  Let `X,A_1,...,A_s` be signs with

```text
P(X=x,A_1=a_1,...,A_s=a_s)
 =2^(-(s+1))[1+rho x product_i a_i].                   (2.6)
```

Every proper role marginal is product.  For

```text
H=product_iA_i,              QH=rho X,                 (2.7)
```

the one-dimensional response sector has `S=rho^2I`, no kernel, and defect
`1-rho^2`.  The bounded leaf `1+H` has

```text
S_centered(|Q(1+H)|^2)=2rho X,                        (2.8)
```

so the fixed mark `X` sees a nonzero phase while the unique minimal top
input remains strictly lossy.  The iid-time lift is an invariant mixing
same-marginal proper-independent joining, but has positive entropy and is
not a separated off-diagonal graph cluster.  Equations (2.6)--(2.8) refute
only a Markov/mark/minimality proof of C3.

---

## 3. Legal `N`-row graph Gram selector

Fix `d`; this order is essential.  Let `E=E_d` and choose a bounded basis
from the finite span of the actual bounded leaves.  For a graph row `j`,
let `J_j:E->L2(mu)` denote literal substitution on that finite catalogue.
No global bounded graph-restriction operator on product `L2` is asserted.

The one-row remote marginal is product, hence

```text
J_j^*J_j ->I_E.                                        (3.1)
```

Graph convergence gives `J_j->Q|_E` weakly.  The same triangular
two-replica argument as R-824 therefore gives

```text
lim_i lim_j J_i^*J_j=(Q|_E)^*(Q|_E)=S_d.              (3.2)
```

For fixed `i`, the limit of `J_i^*J_j` exists as `j->infinity`; those
limits tend to `S_d` as `i->infinity`.  Recursively choose one subsequence
so that every tail pair is as close to `S_d` as desired and every same-row
Gram is as close to `I_E` as desired.  At each finite step also make every
new scalar graph time avoid growing neighborhoods of all old scalar times.
The original row is pairwise separated and every nonroot time escapes, so
this finite avoidance is legal.

Thus blocks of any fixed size, and growing blocks with arbitrarily small
prescribed finite accuracy, satisfy (0.8).  This uses only finite graph
tests and iterated/diagonal selection.  It does not invoke mixing of three
or more fixed observables.

---

## 4. Operator-valued projection paths

For late rows define

```text
G_j=J_j^*J_j,
Pi_j=J_jG_j^(-1)J_j^*.                                (4.1)
```

This is the orthogonal projection onto `ran J_j`.  Take endpoints
`j_0,j_m` and intermediate rows `j_1,...,j_(m-1)`.  For a word
`epsilon in {P,Q}^(m-1)`, let `X_t=Pi_(j_t)` or `I-Pi_(j_t)` and put

```text
W_epsilon=J_(j_0)^*X_1...X_(m-1)J_(j_m).             (4.2)
```

A product retaining projections at `t_1<...<t_l` is exactly

```text
J_0^*Pi_(t_1)...Pi_(t_l)J_m
 =C_(0,t_1)G_(t_1)^(-1)C_(t_1,t_2)...
   G_(t_l)^(-1)C_(t_l,m).                             (4.3)
```

Along the legal idealizing selector it tends to `S_d^(l+1)`.  Expanding
every complementary projection as `I-Pi` proves

```text
W_epsilon ->S_d^(p+1)(I-S_d)^q.                       (4.4)
```

The matrices commute because both factors are functions of the one
positive matrix `S_d`; no commutativity of `K_d` is used.  Summing all
words before the limit gives `J_0^*J_m`, and after the limit gives

```text
sum_epsilon S_d^(p+1)(I-S_d)^q=S_d.                  (4.5)
```

For an eigenvalue `t`, normalized path weights are exactly the Bernoulli
law with complementary-range frequency `1-t`.  Every fixed strict path
dies as its length grows, but exponentially many paths add coherently to
`t`.

The weighted Hilbert--Schmidt version makes the coherence exact.  Put

```text
Z_epsilon=W_epsilon K_d^(1/2).                        (4.6)
```

For an `m`-edge ideal block,

```text
sum_epsilon||limit Z_epsilon||_HS^2
 =int t^2[t^2+(1-t)^2]^(m-1)dnu_d(t),                 (4.7)

||sum_epsilon limit Z_epsilon||_HS^2
 =int t^2dnu_d(t).                                    (4.8)
```

As `m->infinity`, (4.7) retains only the atom at `t=1`, whereas the
off-diagonal path coherence retains

```text
int_((0,1)) t^2dnu_d(t).                              (4.9)
```

Thus multirow decoherence can detect a visible strict band.  It cannot
detect near-kernel mass efficiently: every crossed path starts with the
factor `t`.

---

## 5. In the no-attainment branch, the simultaneous span leaves exactly the C3 defect

The ideal Gram of `N` old rows on `E^N` is

```text
mathcal G_N
 =I_N tensor (I-S_d)+11^* tensor S_d.                 (5.1)
```

In a spectral fiber `t`, it has eigenvalues

```text
1-t                 with multiplicity N-1,
1+(N-1)t            with multiplicity 1.              (5.2)
```

First split off the endpoint correctly.  If `S_dh=h` for a nonzero
`h in E_d`, then

```text
||h||^2=<h,S_dh>=<h,Sh>
```

and positivity of `I-S` gives `(I-S)h=0`.  Because `E_d` is the finite span
of bounded legal leaves, `h` is a bounded attained equality vector.  This
branch bypasses C3 and proceeds to the equality analysis.

Assume from now on that no attained equality exists.  Then every fixed
finite `S_d` obeys

```text
0<S_d<=rho_d I,                 rho_d<1.              (5.2a)
```

The ideal Gram in (5.1) is now invertible, with its difference-direction
eigenvalues bounded below by `1-rho_d`, uniformly in `N`.  A new row has
cross column `(S_d,...,S_d)`.  Direct ordinary inversion on the all-ones
direction gives the compression captured by the old span:

```text
D_N(S_d)=N S_d^2[I+(N-1)S_d]^(-1).                    (5.3)
```

Subtracting from the same-row identity gives

```text
R_N(S_d)=I-D_N(S_d)
 =(I-S_d)(I+N S_d)[I+(N-1)S_d]^(-1).                  (5.4)
```

For every `0<t<=rho_d<1`,

```text
D_N(t)->t,                  R_N(t)->1-t.              (5.5)
```

For fixed `d`, ordinary inverse continuity applies.  Freeze `N` first and
choose the triangular graph accuracy relative to `1-rho_d`; for growing
`N`, choose the accuracy after the finite block size.  Finite-dimensional
dominated convergence and (1.4) then prove

```text
Tr[K_dD_N(S_d)]->Tr(K_dS_d),
Tr[K_dR_N(S_d)]->Tr[K_d(I-S_d)]=delta_d.             (5.6)
```

Hence, in the no-attainment branch, taking more and more legally separated graph rows does not
approximate a response-minimal leaf by the common response alone.  It
recovers the common `S_d` part and leaves precisely the conditional-
variance defect which C3 asks to kill.

One must not extend this statement by Moore--Penrose continuity to an
eigenvalue-one endpoint.  Pairwise Gram convergence does not control the
simultaneous span there: small, row-dependent tilts of equality vectors may
make two old ranges capture an additional strict direction.  R-863 gives an
exact two-dimensional rational counterexample.  The attainment/strict
dichotomy above is the required repair.

---

## 6. Exact common-plus-private contraction firewall

The preceding Gram is positive for every contraction, not only for a
finite scalar example.  Let

```text
D=(I-S)^(1/2).                                          (6.1)
```

Take one common output copy and countably many private copies of `H_top`,
and define

```text
mathcal J_jh=Qh direct_sum (Dh in private copy j).     (6.2)
```

Then

```text
mathcal J_j^*mathcal J_j=Q^*Q+D^2=I,
mathcal J_i^*mathcal J_j=Q^*Q=S       for i!=j.        (6.3)
```

The weak common limit is exactly `Q`; every private component is
orthogonal to all other rows.  If `ker Q={0}`, every input is already
response minimal, yet `D` can be arbitrarily large.  All fixed output
marks read only the common `Qh` components and coexist with this private
energy.  The projections onto the ranges of (6.2) realize Sections 4--5
exactly.

After adding infinite-dimensional complements, each `mathcal J_j` extends
to an ambient unitary, so even the complete relative-unitary cocycle adds
no contradiction.  What (6.2) lacks is decisive: the isometries are not
literal multiplicative substitutions of one fixed payload along scalar
powers of one transformation.  It is a firewall against Hilbert, Gram,
Bessel, Schur, mark and abstract-cocycle proofs only.

---

## 7. A compact-commutant subcase is closed

The intertwining relation gives

```text
SU_R=U_RS.                                              (7.1)
```

Let `H_c` be a centered reducing subspace for the mixing unitary `U_R`.

### Lemma 7.1 (positive compact commutant vanishes)

If `C>=0` is compact on `H_c` and commutes with `U_R`, then `C=0`.

**Proof.**  If `C!=0`, compact positive spectral theory supplies a
positive eigenvalue whose eigenspace is nonzero and finite dimensional.
Commutation makes that eigenspace `U_R`-invariant.  A weakly mixing
unitary has no nonzero finite-dimensional invariant subspace on the
centered space.  Contradiction.  `QED`

Apply the lemma to `S` and `I-S`.

```text
S compact on H_c       ->S=0;
I-S compact on H_c     ->S=I.                          (7.2)
```

Thus a compact response channel has no nonzero response-minimal centered
sector, while compact conditional-variance operator forces exact
saturation.  Also every nonzero finite-rank spectral projection of `S`
inside `(0,1)` is impossible, since it commutes with `U_R`.  Any surviving
strict sector is necessarily infinite dimensional and noncompact.

This does not close C3.  The finite empirical spaces `E_d` may wander
through an infinite strict spectral sector, and neither the fixed mark nor
zero entropy makes their covariance family precompact.

---

## 8. Why the R-857 trace-class core is a later, different gate

R-857 starts only after an attained equality secret has been exposed.  If
`B_h` is the Hilbert--Schmidt kernel operator of that secret, its core

```text
K_secret=B_h^*B_h                                      (8.1)
```

is positive trace class.  It is not the present channel square `S=Q^*Q`.
Their covariance is opposite:

```text
S U_R=U_R S,                                           (8.2)

K_secret,n=U^nK_secret U^(-n),
||K_secret-K_secret,n||_HS^2 ->2||K_secret||_HS^2.     (8.3)
```

If `K_secret` commuted with the mixing Koopman action, Lemma 7.1 would
indeed kill it.  R-857 proves that a genuine nonzero secret instead has a
wandering compact orbit.  Its all-separated relative packets may still
converge weakly to that compact core.

Spectral projection also has different typing at the two stages.  A
projection of `S` is a response-channel Hilbert subspace, but applying it
to all unequal-power leaves need not come from one legal payload.  A
projection of `K_secret` is a finite-rank operator subspace, but need not
be a pointwise Borel function of the common secret and hence need not stay
in its equality algebra.

Therefore the proposed single spectral escape principle would have to
prove two genuinely different assertions:

```text
C3: empirical energy of a noncompact commuting S concentrates at 1;

R-857: an all-separated weighted-Koopman relative packet cannot retain
       a nonzero wandering trace-class core.             (8.4)
```

Neither assertion implies the other.  The first is required before the
second object even exists.

---

## 9. Sharp remaining statement and scope

The exact C3 ledger after granting fixed response-minimal interpolation is

```text
one fixed legal minimal payload
 ->nu_d({0})=0;                                         PROVED/GRANTED

persistent fixed mark
 ->positive output moment int t dnu_d;                  PROVED

the preceding two facts
 ->nu_d concentrates at t=1;                            FALSE abstractly

literal graph rows at every fixed depth
 ->diagonal I / every crossed S_d Gram;                 PROVED

eigenvalue one of a finite compression S_d
 ->bounded global attained equality;                    PROVED

arbitrarily many graph rows, conditional on max spec(S_d)<1
 ->binomial strict return tree and Schur residual I-S_d; PROVED

the same simultaneous-span formula at eigenvalue one;   FALSE
                                      R-863 endpoint counterexample

abstract common/private isometries and unitary cocycle
 ->all these ledgers remain compatible with strict S;    PROVED

compact S or compact I-S on a centered invariant sector
 ->respectively zero response or exact saturation;       PROVED

fixed-payload one-T graph origin
 ->empirical spectral edge release (0.6);                OPEN

response-minimal saturation C3;                          OPEN
strict diffuse channel exclusion;                        OPEN
same-one-T graph counterexample;                          NONE
universal multiple mixing theorem;                       OPEN.
```

The narrowest useful next lemma is (0.6), not merely `ker Q=0` and not a
finite-row Bessel estimate.  A proof must use multiplicativity and the
unequal-power restrictions of the one fixed payload strongly enough to
destroy approximate-null escape and aggregate visible-strict coherence.
Doing so without assuming higher-order mixing would complete C3 and feed
R-817, but R-859 supplies no such release.
