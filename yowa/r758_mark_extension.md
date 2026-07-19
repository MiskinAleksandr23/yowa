# R-758: the R-749 matching mark, protected replicas, and the anchor-plane gate

## 0. Verdict

The actual R-749 finite-label object has more structure than an arbitrary
two-arm mark, but that structure does not close `G_mark-ext`.  There are
three different objects which must not be identified.

Let

```text
lambda_d(dx,dy)=nu_d(dx)kappa_x(dy),
x in Omega_d,       y in Y_d=Omega_d^t,              (0.1)
```

and let `L_d(x)` be the completed whole-depth finite label with atoms
`A_gamma`, masses `p_gamma`, and conditional-expectation projection `P_d`.
Then:

1. the grouped R-749 scalar uses the two-anchor matching kernel

   ```text
   W_d(x_0,x_1)
    =sum_gamma p_gamma^(-1)
       1_(A_gamma)(x_0)1_(A_gamma)(x_1);             (0.2)
   ```

2. after changing `nu_d tensor nu_d` by the density `W_d`, one may replace
   the pair kernel by one common label `gamma`; this **coarsened-label law**
   is already marked infinitely extendible and has arm operator
   `K_d^*P_dK_d`; and
3. the literal R-425 construction instead has one exact shared anchor `x`.
   Its mark `L_d(x)` is previsible and its arms are conditionally iid over
   `x`, but its arm operator is the bare square `K_d^*K_d`.  On the
   persistent word sector the desired deleted response of this bare square
   is exactly zero.

Thus the useful marked extension exists abstractly on the **weighted
grouped law**, while the useful unweighted physical square has the wrong
response.  The two independent anchors in (0.2) are deleted anchors, not
the two protected remote arms of R-512.  Moving their whole-depth atom
tests into those arms would repeat the old `G_anchor/G_chron` operation.

There is one natural positive replica construction: take countably many
anchor replicas `X_i` and put a separate edge mark

```text
m_(ij)=W_d(X_i,X_j).                                 (0.3)
```

This gives a jointly exchangeable **edge-marked array**.  It does not give
one mark which remains unchanged when all protected arms are permuted, as
required by R-757.  The distinction is strict.  If `L_1,L_2` are iid with
a nontrivial finite label law, then the full matching value

```text
W(L_1,L_2)=1_(L_1=L_2)/p_(L_1)                     (0.4)
```

has no fixed-mark extension even to more arms than there are label atoms.
Already one rank-one summand, for `0<p=P(L_i=gamma)<1`,

```text
m_gamma=p^(-1)1_(L_1=gamma)1_(L_2=gamma)            (0.4a)
```

has no countably exchangeable fixed-mark extension, even though (0.4a) is a
rank-one separable kernel.  Pairwise product labels force the directing
label law to be deterministic, while `m_gamma>0` would force every one of
countably many labels to equal `gamma` with positive probability.

An exact majority conditional-square model realizes all three ledgers at
once.  The exact shared-anchor square is marked extendible but its bare
operator has zero off-word response.  The coarsened-label square is marked
extendible and has order-one off-word response.  Their difference is
precisely the
within-label anchor residual.  The model is stationary and can be written
with fixed coloured payloads of one Bernoulli shift, but its nonproduct
conditional-square laws are not separated graph clusters of that
all-orders-mixing marginal.  It is an implication stress, not a Rokhlin
counterexample.

The narrow surviving sufficient input is therefore not another abstract
de Finetti theorem.  It is a **same-row anchor-to-protected-plane response
transfer**:

```text
G_match-plane:
on one unweighted physical interleaved row and one protected R-519 cut,
the retained R-749 matching scalar has a bounded source-adapted surrogate
with o(1) error in the normalized response norm, and the resulting finite
polarization stays in the declared protected payload catalogue.          (0.5)
```

This is a matching-specific form of R-757's response estimate.  It includes
the old anchor and chronology provenance; it is not supplied by kernel
separability.  Exact realization of the full finite-label law would be too
strong: R-747/R-751 already rule it out by the compact invariant Rajchman
obstruction when positive response is retained.  A response-only diffuse
realization remains open.

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. Exact type of the R-749 matching scalar

For `f in L2(Y_d)`, write

```text
(K_df)(x)=int f(y)kappa_x(dy).                       (1.1)
```

Let `mathcal G_d=sigma(L_d)` and let

```text
P_d=E(.|mathcal G_d),
nu_(d,gamma)=p_gamma^(-1)1_(A_gamma)nu_d,
bar(kappa)_gamma=int kappa_x dnu_(d,gamma)(x).       (1.2)
```

The full, untruncated grouped label law is

```text
rho_(d,L)=sum_gamma p_gamma
                 bar(kappa)_gamma tensor bar(kappa)_gamma.    (1.3)
```

Use throughout the Hilbert convention
`<f,g>=int conjugate(f)g`.  For bounded `f,g`, direct expansion gives the
two equivalent formulas

```text
int conjugate(f(y^0))g(y^1)d rho_(d,L)
 =<K_df,P_dK_dg>_(L2(nu_d))                         (1.4)

 =int W_d(x_0,x_1)conjugate((K_df)(x_0))
       (K_dg)(x_1)dnu_d(x_0)dnu_d(x_1),             (1.5)
```

where `W_d` is (0.2).  Also

```text
int W_d d(nu_d tensor nu_d)=1.                      (1.6)
```

Thus (0.2) is a probability matching density for the **full** partition.
For the retained R-749 catalogue `Gamma_(d,delta)`, the truncated kernel

```text
W_(d,delta)
 =sum_(gamma in Gamma_(d,delta))p_gamma^(-1)
    1_(A_gamma) tensor 1_(A_gamma)                  (1.7)
```

is bounded by `delta^(-1)` termwise but generally has integral strictly
less than one.  It is only the outer marked scalar sub-sum.  It is not a
joining and has no inherited proper-face law.

In the integral convention of R-749, if

```text
a_(gamma,w)=int_(A_gamma)X_w dnu_d,                 (1.8)
```

then the retained grouped coefficient is

```text
E_(d,delta)^grp
 =N_d^(-1)sum_(u!=w,gamma in Gamma_(d,delta))
    p_gamma^(-1)conjugate(a_(gamma,u))a_(gamma,w).  (1.9)
```

Every summand of (1.9) is separable between two **external completed
anchor copies**.  This is not yet separability between the two remote arms
of a protected R-519 cut.

### 1.1 A useful but limited Hilbert observation

Suppose, on some genuinely protected two-arm law

```text
rho(dy^0,dy^1)=int theta(dy^0)theta(dy^1)dPi(theta), (1.10)
```

a finite pair mark is already arm local:

```text
m(y^0,y^1)=sum_(ell=1)^J
              c_ell a_ell(y^0)conjugate(b_ell(y^1)). (1.11)
```

For `Qh(theta)=theta(h)`, Fubini gives exactly

```text
E[m X(y^0)conjugate(Y(y^1))]
 =sum_ell c_ell
    E[Q(a_ell X)conjugate(Q(b_ell Y))].             (1.12)
```

Hence a finite arm-local separable catalogue needs no global fixed-mark
extension in order to remove conditional covariance.  Finite polarization
then gives protected squares.

This observation does not solve the present gate for two reasons.  First,
the factors in (0.2) live on deleted anchors, not on `y^0,y^1`.  Second,
even an arm-local replacement would multiply the pair payload by a
whole-depth label atom.  R-756 proves that bounded global label rank does
not put such products in the bounded cell-projective R-733 catalogue.
Thus (1.12) is useful only with an additional arm-localization and payload-
stability statement.

There is a canonical abstract posterior localization, and it is important
not to hide it.  Under one independent complete pair
`lambda_d(dx,dy)`, put

```text
r_gamma(y)=E[1_(A_gamma)(X)|Y=y]
           =(K_d^*1_(A_gamma))(y).                  (1.13)
```

For two independent complete pairs, conditioning the anchors on the arms
gives exactly

```text
E[W_d(X_0,X_1)f(Y^0)conjugate(g(Y^1))]
 =sum_gamma p_gamma^(-1)
    E[r_gamma(Y^0)f(Y^0)]
    conjugate(E[r_gamma(Y^1)g(Y^1)]).               (1.14)
```

Thus matching separability can always be absorbed into arm-local posterior
features **on the independent two-anchor law**.  This does not transport
the scalar to the protected exact-anchor law, whose arm operator is
`K_d^*K_d`, and the functions `r_gamma` are whole-depth global posterior
features, not members of the registered bounded cell-projective payload
catalogue.  Realizing (1.14) on the same interleaved protected graph row,
with the same ordinary-limit order, is precisely the old
`G_anchor/G_chron` response-transfer problem.  Posterior localization is
therefore a valid soft Hilbert identity, not the missing origin theorem.

---

## 2. The two conditional squares are different laws

There are two exact countable replica constructions.

### Proposition 2.1 (the exact-anchor marked extension)

Let `L_d` be any bounded finite label on the exact anchor.  For every
`n>=2`, the law

```text
zeta_exact^[n](d gamma,dx,dy^1,...,dy^n)
 =delta_(L_d(x))(d gamma)dnu_d(x)
    product_(j=1)^n kappa_x(dy^j)                  (2.1)
```

is invariant under every permutation of the remote arms.  Conditional on
`sigma(x)`, the arms are iid and the label is previsible.  Its two-arm
remote marginal has operator

```text
M_exact=K_d^*K_d.                                   (2.2)
```

#### Proof

Permutation invariance and conditional iid are immediate from the product
in (2.1).  Integrating `x` in the two-arm bilinear form gives
`<K_df,K_dg>=<f,K_d^*K_dg>`.  QED.

Conditioning only on `gamma=L_d(x)` does not make the arms independent:
they still share the finer anchor `x`.  The relative de Finetti source of
(2.1) is `(gamma,x)`, not merely `gamma`.

### Proposition 2.2 (the coarsened-label marked extension)

For every `n>=2`, put

```text
zeta_L^[n](d gamma,dx_1,dy^1,...,dx_n,dy^n)
 =sum_gamma p_gamma delta_gamma(d gamma)
    product_(j=1)^n[
      nu_(d,gamma)(dx_j)kappa_(x_j)(dy^j)].         (2.3)
```

Then the marked complete pairs `(x_j,y^j)` are iid conditional on `gamma`.
After the anchors are deleted, the two-arm operator is

```text
M_L=K_d^*P_dK_d.                                    (2.4)
```

Relative to the unweighted independent anchor law `nu_d^(tensor n)`, the
anchor density in (2.3) is

```text
W_d^[n](x_1,...,x_n)
 =sum_gamma p_gamma^(1-n)
      product_(j=1)^n1_(A_gamma)(x_j).              (2.5)
```

In particular `W_d^[2]=W_d`.

#### Proof

Equation (2.3) is visibly a mixture of iid complete arms.  Its two-arm
remote marginal is (1.3), so (2.4) follows from (1.4).  Expanding
`p_gamma product_j nu_(d,gamma)` against `nu_d^(tensor n)` gives (2.5).
QED.

Both propositions prove marked infinite extendibility, but for different
laws.  Proposition 2.1 has the unweighted R-425 source and the bare response.
Proposition 2.2 has the desired grouped response and the matching weight.
Extendibility alone does not transport one law into the other.

### 2.1 Exact residual identity

For every `f,g`,

```text
<f,K_d^*K_dg>
 =<f,K_d^*P_dK_dg>
  +<f,K_d^*(I-P_d)K_dg>.                            (2.6)
```

On the persistent word family `F_w` of R-747, let

```text
b_d=N_d^(-1/2)sum_w F_w,
Phi_d(M)=<b_d,Mb_d>
 -N_d^(-1)sum_w<F_w,MF_w>.                         (2.7)
```

The exact completed identity is

```text
Phi_d(K_d^*K_d)=0.                                  (2.8)
```

When `P_d` is the response-retaining finite label projection,

```text
Phi_d(K_d^*P_dK_d)>=c_0-o(1)>0,                    (2.9)

Phi_d(K_d^*(I-P_d)K_d)
 =-Phi_d(K_d^*P_dK_d).                              (2.10)
```

Therefore putting the physically previsible label on the exact shared
anchor does not retain the R-749 deleted response.  It retains the residual
which cancels that response.

---

## 3. Where the anchors live relative to the protected plane

At the base R-425 stage the old row is normalized as

```text
p(m)=(0,p_1(m),...,p_t(m)).                         (3.1)
```

The ordinary two-star is realized at

```text
0, p_i(a_M),p_i(b_M),       1<=i<=t.               (3.2)
```

The time-zero coordinate in (3.2) is one common exact anchor.  Deleting it
leaves the two remote role families.  It does not leave two anchor copies
`x_0,x_1` on which (0.2) is evaluated.  To obtain two independent anchors
inside one label one must instead use (2.3), equivalently the weight (0.2).

At completed protected depth use the R-512 indexing

```text
rho_d^arm = protected two-arm marginal of eta_(d+1),
Y_d=Omega_d^t.                                      (3.3)
```

A point at the protected oldest-innermost split is

```text
z=(z_(epsilon,i))_(epsilon in {0,1},1<=i<=t),
z_(epsilon,i) in Omega_d.                           (3.4)
```

The physical arm sigma-fields are

```text
mathcal H_(d,epsilon)
 =sigma(z_(epsilon,1),...,z_(epsilon,t)).           (3.5)
```

R-757 gives a post-limit source `mathcal C_d=sigma(Theta_d)` on a
probability dilation such that the two `Y_d` arms are iid conditional on
`mathcal C_d`.  Neither the two external grouped anchor copies
`X_d^0,X_d^1 in Omega_d` nor their atom sigma-fields are registered
subfields of (3.5) or of `mathcal C_d`.

The chronology explains why.  The atom `A_gamma subset Omega_d` is chosen
from a finite orbit window of the already completed flat and may depend on
all `r^d` cells.  Its two grouped instances are formed after the histories

```text
(a_1,...,a_d);(b_1,...,b_d)                         (3.6)
```

have been completed.  The physical amplified hierarchy is built in the
order

```text
(a_1,b_1),...,(a_d,b_d).                            (3.7)
```

At a finite array, commutativity of integer addition identifies the scalar
times in (3.6)--(3.7).  After limits, identifying the atom sigma-fields
moves `b_1` past the future-dependent `a_2,...,a_d` label.  R-755 proves
finite rectangular identities but not one compatible all-depth hierarchy.

There is an additional base-space firewall.  In (3.2) the old anchor role
is deleted; the protected arms contain the remote roles `p_i`, `i>=1`.
A set-theoretic coherent remote history inside (3.4) does not reconstruct
the deleted time-zero anchor or turn `1_(A_gamma)(X_d^epsilon)` into a
function in `mathcal H_(d,epsilon)`.  Such a reconstruction would be a new
anchor sufficiency theorem.

Consequently the implication

```text
W_d is separable on Omega_d times Omega_d
 -> W_d is arm-local on Y_d times Y_d;               FALSE as a typing step.
                                                               (3.8)
```

No probabilistic inequality is needed for this literal verdict: the domains
and ordinary-limit orders differ.  The posterior scalar identity (1.14)
does not contradict it; that identity is formed on the independent
two-anchor law and produces global whole-depth arm features.  Transporting
those features to (3.3)--(3.5) is the missing origin operation.

---

## 4. A pair-specific matching mark is not one common mark

The following finite theorem isolates the exact distinction between
edge-marked exchangeability and R-757 marked extendibility.

### Theorem 4.1 (full matching fixed-mark obstruction)

Let `L_1,L_2` be iid labels on a finite alphabet of size `q>=2`, with every
atom mass `p_gamma>0`, and put

```text
m=W(L_1,L_2)
 =sum_gamma p_gamma^(-1)
    1_(L_1=gamma)1_(L_2=gamma).                    (4.1)
```

There is no law of one fixed mark `m` and `q+1` labels
`L_1,...,L_(q+1)` such that every `(m,L_i,L_j)`, `i!=j`, has the two-label
law in (4.1).  In particular there is no countably exchangeable fixed-mark
extension.

#### Proof

In every required pair, `m>0` holds exactly when the two labels are equal.
Because the same mark is used for all pairs, on `{m=0}` all `q+1` labels
would have to be pairwise different.  This is impossible on a `q`-point
alphabet.  But the prescribed two-label marginal has

```text
P(m=0)=1-sum_gamma p_gamma^2>0,                     (4.2)
```

a contradiction.  QED.

The conclusion concerns the unweighted iid label-pair law.  Under the
weighted coarsened law (2.3), all replica labels are already equal to one
common `gamma`; that different law does have a fixed common mark.

### Proposition 4.2 (every retained matching subkernel fails countably)

Let `L_1,L_2` be iid with a nontrivial finite label law and let
`Gamma_0` be any nonempty collection of retained atoms.  Put

```text
m=sum_(gamma in Gamma_0)p_gamma^(-1)
    1_(L_1=gamma)1_(L_2=gamma).                    (4.3)
```

There is no law of one fixed mark `m` and countably many exchangeable
labels `(L_j)_(j>=1)` such that every `(m,L_i,L_j)`, `i!=j`, has the law in
(4.3).

#### Proof

Every unmarked label pair must have the product law.  If

```text
Theta_gamma=P(L_1=gamma | directing source),        (4.4)
```

then de Finetti gives, for every atom,

```text
E Theta_gamma=p_gamma,
E Theta_gamma^2=p_gamma^2.                          (4.5)
```

Thus every `Theta_gamma=p_gamma` almost surely, and the entire label
sequence is iid with the original law.  On `{m>0}`, the prescribed marked
law for every pair forces all countably many labels to equal one common
atom of `Gamma_0`.  That event has probability zero under a nontrivial iid
finite-label sequence.  But the two-arm marginal requires

```text
P(m>0)=sum_(gamma in Gamma_0)p_gamma^2>0,            (4.6)
```

a contradiction.  QED.

For a binary fair label Theorem 4.1 already fails at three arms.  The full
matching mark

```text
W(L_1,L_2)=2 1_(L_1=L_2)                            (4.7)
```

cannot be fixed across three arms.  A fixed value `W=0` would require all
three binary labels to be pairwise
different, while its two-arm probability is `1/2`.

On the other hand, iid anchor replicas always give the exchangeable array

```text
m_(ij)=p^(-1)1_(L_i=gamma)1_(L_j=gamma),            (4.8)
```

or its finite sum `W_d(X_i,X_j)`.  Formula (4.8) is a mark attached to each
edge `{i,j}`.  R-757 Proposition 2.3 needs one mark fixed under every arm
permutation.  It does not apply to (4.8).

Theorem 4.1 and Proposition 4.2 are implication boundaries.  They do not
say that the actual nonproduct physical protected law has no marked
extension.  They say that the obvious unweighted two-anchor matching mark
does not provide one.

---

## 5. Exact majority conditional-square stress

Fix odd `N>=3`, `t>=2`, and `0<rho<=1`.  Let

```text
X_1,...,X_N
```

be iid fair signs.  Conditional on `X=(X_w)_w`, let one remote arm consist
of independent word columns

```text
Y_w=(Y_(1,w),...,Y_(t,w)) in {-1,1}^t
```

with law

```text
kappa_X(Y_w=y)
 =2^(-t)[1+rho X_w product_(i=1)^t y_i].            (5.1)
```

Put

```text
F_w(Y)=product_(i=1)^t Y_(i,w).                     (5.2)
```

Every proper subset of the `t` role signs in a word column is uniform and
independent of `X_w`, while

```text
K F_w=rho X_w.                                      (5.3)
```

Take two arms conditionally iid over the exact anchor `X`.  Their word
Gram is

```text
G_exact(u,v)=E[F_u(Y^0)F_v(Y^1)]
              =rho^2 1_(u=v).                      (5.4)
```

For `e_N=N^(-1/2)(1,...,1)`, define

```text
Phi(G)=<e_N,Ge_N>-N^(-1)Tr G.                       (5.5)
```

Then

```text
Phi(G_exact)=0.                                     (5.6)
```

Now put

```text
S=sum_w X_w,       L=sgn(S),
beta_N=E|S|/N=c_N/sqrt(N).                          (5.7)
```

The label is fair and

```text
E(X_w|L)=beta_N L.                                  (5.8)
```

In the coarsened law, choose one common `L` and then choose independent
anchors and remote arms conditional on `L`.  Its Gram is

```text
G_L(u,v)=rho^2 beta_N^2             for all u,v.    (5.9)
```

Consequently

```text
<e_N,G_Le_N>=rho^2 c_N^2,
N^(-1)Tr G_L=rho^2 c_N^2/N,                         (5.10)

Phi(G_L)=rho^2 c_N^2(1-1/N).                       (5.11)
```

Since `c_N->sqrt(2/pi)`, the coarsened deleted response stays bounded away
from zero.  The residual

```text
G_res=G_exact-G_L                                  (5.12)
```

obeys exactly

```text
Phi(G_res)=-Phi(G_L).                               (5.13)
```

This is the finite probability version of (2.8)--(2.10).  Both the exact
law and the coarsened law are marked infinitely extendible, but they are
different laws.  The matching density between two independent anchors is

```text
W(X^0,X^1)=2 1_(L(X^0)=L(X^1)).                    (5.14)
```

It changes the independent label masses from `1/4` to the common-label
mass `1/2`.

Place iid copies of the whole finite-site table over `Z` and let the shift
move the time coordinate.  The construction is stationary, and its
variables are fixed coloured coordinate payloads of one Bernoulli shift.
This does not make their same-site conditional-square law a
pairwise-separated graph cluster.  In fact that relative-square joining is
not such a cluster of the Bernoulli marginal, which mixes of all orders.
The model therefore tests only the proposed implication, not the graph
theorem.

---

## 6. The exact surviving gate

The marked-source route can now be stated without conflating the three
objects above.

Let `S_d^DER` be the positive normalized retained physical scalar after a
direct DER/fusion input, and let `(Y_d^0,Y_d^1)` be the protected R-519 arm
pair on the same physical row.  A sufficient response-only hypothesis is:

```text
G_match-plane:

(i) the external matching catalogue and the protected pair are jointly
    carried by the same unweighted interleaved row and the same ordinary
    limit order;

(ii) on one R-757 source dilation there is a uniformly bounded
     source-measurable mark m_d^src such that

     M_d^(-1/2)sum_e
       E[(m_d-m_d^src)X_(d,e)conjugate(Y_(d,e))]=o(1);          (6.1)

(iii) the finite phase/polarization selected from the transferred response
      lies in the protected all-equal payload catalogue used downstream.
```

Under (6.1), R-757 Proposition 2.3 supplies a positive normalized protected
Gram term.  Conditions (i) and (iii) prevent the estimate from being proved
on the weighted grouped law or in a global feature class which R-733 cannot
read.

There is a matching-feature alternative.  If bounded arm-local functions
`a_(d,gamma)^epsilon` exist on the protected arms and the actual response
equals, up to `o(1)`,

```text
M_d^(-1/2)sum_(e,gamma)c_(d,gamma)
 E[Q_d(a_(d,gamma)^0 X_(d,e))
   conjugate(Q_d(a_(d,gamma)^1 Y_(d,e)))],          (6.2)
```

then (1.12) removes covariance.  To feed the registered endpoint, (6.2)
must additionally admit a fixed protected-payload polarization.  Plain
arm localization of whole-depth atoms is not enough.

The exact full-label law (1.3) should not be demanded as a physical
shortcut.  Its operator `K_d^*P_dK_d` is finite rank.  If it were an
invariant unweighted graph cluster retaining the positive Rajchman flat
response, R-747's compact-commutant theorem would force that response to be
zero.  Thus only a response-level construction with an essential diffuse
noncompact residual can remain viable.

The final ledger is

```text
R-749 matching kernel -> exchangeable edge-marked replicas;       PROVED
R-749 matching kernel -> one unchanged common mark;               FALSE
                                                                  as a soft step
exact shared-anchor mark -> marked extendibility;                 PROVED
exact shared-anchor mark -> the positive deleted R-749 operator;  FALSE
                                                                  as an
                                                                  identity
coarsened weighted label law -> marked extendibility and PSD;     PROVED
coarsened weighted law -> unweighted physical graph origin;       CLOSED NO
                                                                  for exact compact law
actual physical DER scalar -> G_match-plane/source adaptation;    OPEN
G_match-plane -> covariance part of G_PSD-identification;         PROVED
                                                                  conditionally
diagonal spread and later origin gates;                           still OPEN.
```

`G_match-plane` is only a convenient sufficient gate for this protected
PSD route.  A direct DER/AFS argument or another entrance construction may
bypass it; no necessity claim is made.

No multiple-mixing theorem and no dynamical counterexample is obtained.
