# R-751 hostile memo: what soft structure cannot prove for the direct AFS scalar

## 0. Verdict

The direct R-749 AFS endpoint is well defined without `G_feat`, but none of
the following properties gives it a positive lower bound:

```text
positive semidefiniteness, entrywise positivity, arm-swap covariance,
conditional-expectation origin, or van der Corput cancellation.
```

There is one rigorous conditional criterion.  If the **actual first-swap
scalar defect** is represented by a commutator of two conditional
expectations over a common past, then a response-specific conditional
maximal-correlation bound controls it.  Twofold mixing and the registered
proper-face identities do not supply that operator-norm bound.

There is also an important typing correction.  At depth `d`,

```text
(a_1,...,a_d);(b_1,...,b_d)
        -> (a_1,b_1);...;(a_d,b_d)
```

has `d(d-1)/2` inversions of the written role order.  This is only a
combinatorial count.  In the physical hierarchy `a_j` and `b_j` are two
roles driven by the same ordinary row index `m_j`; they are not two
independent limit axes.  No registered construction supplies all
intermediate adjacent-swap clusters.  A telescoping proof through those
intermediate objects is therefore conditional on an additional compatible
path realization.  Without it, the licensed target remains the direct
grouped-to-interleaved AFS endpoint.

The sharp local stress is a Bernoulli conditional-expectation kernel

```text
e_N(m,n)=E_N^grp 1_(m=n).
```

It comes from literal powers of one all-orders-mixing transformation and is
PSD, nonnegative and transpose invariant, yet every product-like
rectangular exposure loses its order-one synchronized response.  It is not
the literal R-425 first swap, so it is an implication no-go, not an AFS or
Rokhlin counterexample.

No proof or counterexample for the classical multiple-mixing problem is
claimed.

---

## 1. The only licensed scalar endpoints

After fixing the R-749 quantizer, rare-atom threshold and continuity-set
tests, let

```text
G_d=E_(d,delta)^grp(L_d),
I_d=E_(d,delta)^int(L_d).
```

R-749 proves `G_d>=c_*>0` at large depth.  Its direct AFS target is

```text
Re I_d>=G_d-o(1).                                  (1.1)
```

Both sides are concrete finite marked scalar sums; neither needs a common
feature factorization.  The physical depth-`d` construction has ordinary
limit axes `m_1,...,m_d`.  At axis `m_j`, the two roles are the coupled
sequences `a_j(m_j),b_j(m_j)`.  Thus the inversion identity

```text
sum_(j=1)^(d-1)(d-j)=d(d-1)/2                     (1.2)
```

does not create `2d` independently exchangeable limits.

If a future argument constructs, on one compatible one-`T` hierarchy,
intermediate scalar clusters `C_d^(k)` for every role inversion, then the
ordinary telescoping identity

```text
Re C_d^(Q_d)-Re C_d^(0)
 =sum_(k<Q_d) Re(C_d^(k+1)-C_d^(k)),
Q_d=d(d-1)/2,                                      (1.3)
```

is useful.  But existence and common-row compatibility of those
`C_d^(k)` are extra hypotheses.  Splitting the two roles into independent
indices changes the physical provenance and cannot be used to justify
(1.3).  At present (1.1), and at depth two its single ordered-limit gap, are
the correctly typed open assertions.

---

## 2. A rigorous conditional-correlation criterion

Let `R subset A,B` be sigma-fields on one probability space and denote the
orthogonal conditional-expectation projections by `P_R,P_A,P_B`.  Put

```text
Q_A=P_A-P_R,             Q_B=P_B-P_R,
rho(A,B|R)=||Q_AQ_B||_op.                           (2.1)
```

Nestedness gives `P_AP_R=P_R=P_RP_A` and the analogous identities for
`B`.  Hence `Q_A,Q_B` are orthogonal projections off the common past and

```text
P_AP_B-P_BP_A=Q_AQ_B-Q_BQ_A,
||P_AP_B-P_BP_A||_op<=2rho(A,B|R).                 (2.2)
```

Therefore, if the actual first-swap error has first been proved to equal

```text
Delta_d=<xi_d,(P_AP_B-P_BP_A)psi_d>,               (2.3)
```

then exactly

```text
|Delta_d|<=2rho(A,B|R)||xi_d||_2||psi_d||_2.       (2.4)
```

The same conclusion holds for a finite retained sum after summing the
corresponding response weights.  This is a useful lemma only after both
(2.3) and a response-specific small-`rho` estimate have been established.
Neither follows from an algebraic polarization of the scalar.

Qualitative twofold mixing controls each fixed pair of centered tests; it
does not control the operator norm in (2.1) over a future-dependent marked
catalogue.  The failure can be maximal in a proper-face secret-sharing
triple.  For independent fair signs `A,B`, reveal `R=AB`.  Then every pair
among `A,B,R` is independent, but `B=RA`, and

```text
rho(sigma(A,R),sigma(B,R)|sigma(R))=1.             (2.5)
```

Thus conditional expectation gives a criterion, not the missing estimate.

---

## 3. Positivity and van der Corput have no lower frame

For any `c>0`, the finite kernel

```text
K_J(m,n)=c 1_(m=n)                                 (3.1)
```

is PSD, entrywise nonnegative and invariant under transpose.  Nevertheless,

```text
J^(-1)sum_m K_J(m,m)=c,
J^(-2)sum_(m,n)K_J(m,n)=c/J.                       (3.2)
```

So even these stronger static properties do not spread synchronized mass
to a rectangular normalization.  R-726 supplies less: its arm transpose
also reverses the order of the two moving limits.  R-512/R-519 protect
nonnegativity but allow a zero response.

The same kernel is the Gram matrix of orthogonal vectors `y_m` with
`||y_m||_2^2=c`.  For probability weights `alpha_m`,

```text
||sum_m alpha_m y_m||_2^2=c sum_m alpha_m^2
 <=c max_m alpha_m.                                (3.3)
```

Hence every diffuse average vanishes.  Retaining `c-o(1)` forces
`max_m alpha_m->1`; it selects an asymptotically singular synchronized
index.  Van der Corput and Blum--Hanson prove the cancellation in (3.3),
not the positive spreading required by AFS.  Likewise a pair schedule whose
density is at most `C` relative to uniform product measure has diagonal
mass at most `C/J`.

---

## 4. Literal one-`T` conditional-expectation stress

Fix odd `N`.  In the fair two-sided Bernoulli shift choose disjoint
translated coordinate blocks and write

```text
X_(w,m) in {-1,1},       S_m=sum_w X_(w,m),
v_m=N^(-1/2)S_m,         L_m=sign(S_m),
P_m=E(.|sigma(L_m)).                                (4.1)
```

Every `X_(w,m)` is a literal power of one bounded generator; the block
label and its conditional expectation are measurable objects on that same
one-`T` source.  Permutation symmetry gives

```text
P_mX_(w,m)=beta_NL_m,
beta_N=E|S_m|/N=c_N/sqrt(N),
c_N=E|S_m|/sqrt(N).                                 (4.2)
```

Consequently the synchronized off-word coefficient is

```text
E_N^grp
 =||P_mv_m||_2^2-N^(-1)sum_w||P_mX_(w,m)||_2^2
 =c_N^2(1-1/N),                                    (4.3)
```

and `c_N^2->2/pi`.  If only the label and payload block indices are
decoupled, define

```text
e_N(m,n)=||P_mv_n||_2^2
 -N^(-1)sum_w||P_mX_(w,n)||_2^2.                   (4.4)
```

Independence and centering give exactly

```text
e_N(m,n)=E_N^grp 1_(m=n).                          (4.5)
```

Thus (4.5) has conditional-expectation origin in one all-orders-mixing
system while also satisfying every soft property in Section 3.  The
translated finite blocks can use the registered separated word times.

Its scope is deliberately local.  No identity maps the literal R-425
`b_1<->a_2` scalar to (4.4).  The stress proves only that positivity,
conditional-expectation origin, transpose symmetry and diffuse averaging
cannot by themselves prove the direct AFS lower bound.

---

## 5. Hostile audit of the hidden-anchor compiler

This memo also audits the frozen candidate
`r751_hidden_anchor_label_bundle_memo.md`, SHA-256

```text
e19c704774c1e0af67b7fb33f50ea48baa9f19fd0fa19027471db9948cee807e.
```

**Verdict: ACCEPT.**  Its operator typing is exact.  If
`lambda(dx,dy)=nu(dx)kappa_x(dy)`, `Kf(x)=int f(y)dkappa_x(y)`, and `P_L`
is conditional expectation onto a finite anchor label, then the remote
common-label law

```text
rho_L=sum_gamma p_gamma bar(kappa)_gamma tensor bar(kappa)_gamma
```

has bilinear form

```text
int f(y_0)g(y_1)drho_L
 =<Kf,P_LKg>_(L2(nu))
 =<f,K^*P_LKg>_(L2(remote)).                       (5.1)
```

Therefore its arm operator is `K^*P_LK` and has rank at most the number of
label atoms.  If this exact law were an invariant unweighted graph cluster,
the operator would commute with the remote Koopman unitary.  R-747's compact
commutant theorem then makes its quadratic form vanish on the Rajchman flat,
contradicting the positive R-749 response.  The finite-rank graph-provenance
no-go is consequently valid.

The anchor trilemma is also correctly normalized.  One shared full anchor
gives `K^*K=K^*P_LK+K^*(I-P_L)K`, so its residual cancels the desired
deleted response.  Two independent anchors assign mass `p_gamma^2` to a
matching label pair; the density

```text
W(x_0,x_1)=sum_gamma
  1_(A_gamma)(x_0)1_(A_gamma)(x_1)/p_gamma          (5.2)
```

has integral one and changes that mass to `p_gamma`, but it is a weighted
source rather than an unweighted fixed-power graph row.  Adding and then
projecting auxiliary graph anchors leaves the retained finite-stage marginal
unchanged; source-dependent pair selection gives piecewise powers.

The accepted scope is narrow: it closes only an **exact finite-rank
invariant** common-label probability compiler with positive Rajchman
response.  It does not close a moving marked scalar, an approximate
finite-catalog diagonal with a diffuse noncompact limit, or the open
`G_feat/G_AFS/G_graph` routes.

---

## 6. Exact handoff

The surviving lemma must use more than soft kernel geometry.  It must use
the actual ordered one-`T` origin to prove directly that the first physical
marked scalar retains positive response, or it must construct a compatible
intermediate path before any per-swap telescoping is invoked.

```text
conditional projection-commutator bound;                    PROVED
small conditional maximal correlation from twofold mixing;  OPEN
PSD/positivity/CE/symmetry/vdC imply AFS;                    CLOSED NO
physical intermediate adjacent-swap path;                   OPEN
direct scalar AFS endpoint;                                  G_AFS OPEN
same-sequence graph chronology;                              G_graph+chron OPEN
normalized pair-flat entrance;                              G_split OPEN.
```
