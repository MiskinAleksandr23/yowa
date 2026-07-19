# R-094: Banach--Saks row ensembles and the autonomous soft core

## 0. Outcome

Assume that `r>=3` is a least failed mixing order, put `s=r-1`, and start
after the homogeneous sign reduction.  Thus `G` is one fixed fair sign,
`G^2=1`, and, after translating one time to zero, there are vectors

```text
d(m)=(d_1(m),...,d_s(m)) in Z^s,
min{|d_i(m)|,|d_i(m)-d_j(m)|:i!=j}->infinity,          (0.1)
```

such that

```text
q_m=product_(i=1)^s U^(d_i(m))G -> F weakly in L^2,
rho=<G,F>!=0.                                          (0.2)
```

Banach--Saks and Komlos can be imposed much more coherently than merely on
the one sequence `(q_m)`.  There is one subsequence, still denoted by `m_j`,
with all times in distinct rows pairwise escaping, for which the empirical
measure of the **whole `s`-track name process** of a row converges almost
surely.  If `nu` is the law of the `G`-name in `{+-1}^Z`, the limit is a
measurable probability kernel

```text
x |-> eta_x in Prob((({+-1}^Z)^s))                    (0.3)
```

with the exact properties

```text
eta_(Tx)=(S^s)_*eta_x,                                 (0.4)
(eta_x)_I=nu^I             for every proper I subsetneq {1,...,s},
integral eta_x dmu(x)=nu^s.                            (0.5)
```

For the time-zero parity `P_0(y)=product_i y_i(0)`,

```text
F(x)=integral P_0 d eta_x,
integral G F dmu=rho.                                  (0.6)
```

Consequently, at almost every `x`, the empirical one-time law of the row
signs is exactly

```text
eta_x{y_i(0)=a_i, 1<=i<=s}
 =2^(-s)(1+F(x) product_i a_i).                        (0.7)
```

The same identity holds simultaneously at every integer time `t`, with
the autonomous soft secret

```text
F_t(x)=U^tF(x).                                        (0.8)
```

Thus convexification really does manufacture a fixed common-core decoder:
the infinite row ensemble estimates `F_t` by its empirical parity.  It also
puts `F` in the tail sigma-algebra of the selected row products and in the
two-sided remote tail of the `G`-process.

This exact strengthening does not reduce the mixing order.  The kernel
defines a Markov intertwiner

```text
Q:L^2(nu^s)->L^2(mu),
Q phi(x)=integral phi d eta_x,
UQ=Q(S^s),                                              (0.9)
```

which is constant on every proper-coordinate subspace and nonzero only on
the full Hoeffding sector.  Since

```text
Q P_t=U^tF,                                             (0.10)
```

and `(P_t)` is weakly null whereas `||U^tF||_2=||F||_2>0`, `Q` is
necessarily noncompact.  Strong convergence of coupled row averages does
not make `Q` multiplicative: it gives `F^2` from a double-row average, while
`Q(P_0^2)=1`.

An exact stationary Bernoulli multi-track model realizes every assertion
in (0.3)--(0.10), the row-tail decoder, and the constant-angle Gram geometry.
It is mixing of all orders in the diagonal time variable.  Its row tracks
are independent coordinate tracks rather than powers of one fixed
observable.  Hence it is not a counterexample to the conjecture, but it
shows that autonomous noisy-parity transport, Komlos pointwise recovery,
proper-coordinate product marginals, and nonzero common angle do not imply
compactness or a correlation with fewer than `r` roles.  The remaining
input would have to use the single-observable power provenance itself.

## 1. Least-order sign setup and row separation

Write `Uf=f o T`.  We take as the input of this branch the standard
homogeneous least-order reduction:

```text
G:X->{+-1},        integral G dmu=0,                   (1.1)
q_m=product_(i=1)^s U^(d_i(m))G,
q_m ->F weakly in L^2,
rho=integral GF dmu!=0.                                (1.2)
```

The reduction from arbitrary witnesses is not reproved here; no later step
uses anything beyond (1.1)--(1.2) and mixing through order `s`.  Changing
`G` by a sign lets us take `rho>0` if desired.

### Lemma 1.1 (one subsequence with complete row separation)

There is a subsequence `(m_j)` such that

```text
|d_i(m_j)|>=j,
|d_i(m_j)-d_k(m_j)|>=j                    (i!=k),
|d_i(m_j)-d_k(m_l)|>=max(j,l)             (j!=l).      (1.3)
```

It may simultaneously be required to satisfy any finite list of weak
gliding-hump inequalities at stage `j`.

**Proof.**  Once the first `j-1` rows are fixed, their times form a finite
set.  Each `|d_i(m)|` escapes to infinity and every within-row difference
escapes to infinity by (0.1).  Choose the new `m_j` far enough that all new
times avoid that finite set by at least `j` and the new row satisfies the
first two bounds.  Every weak convergence condition against finitely many
previously fixed `L^2` tests can be imposed at the same stage.  QED.

Nothing in this selection orders the times or puts them in a positive cone.
All distances are absolute, so arbitrary signed configurations are retained.

## 2. Simultaneous weak limits for all process cylinders

Let

```text
pi(x)_n=G(T^n x),               n in Z,                (2.1)
```

and let `Y={+-1}^Z`, with shift `(Sy)_n=y_(n+1)`.  Then
`pi(Tx)=S pi(x)`; denote `nu=pi_*mu`.  For a row put

```text
R_m(x)=(S^(d_1(m))pi(x),...,S^(d_s(m))pi(x)) in Y^s.  (2.2)
```

Let `C` be the countable rational cylinder algebra in `C(Y^s)`.  It is
uniformly dense in `C(Y^s)`.

### Lemma 2.1 (simultaneous cylinder limits)

After a subsequence satisfying Lemma 1.1, there is a positive unital linear
map

```text
Q:C(Y^s)->L^2(mu)                                      (2.3)
```

such that, for every `phi in C(Y^s)`,

```text
phi(R_(m_j)(.)) ->Q phi weakly in L^2.                 (2.4)
```

It has the following exact values.

1. If `phi` depends on a proper role set `I subsetneq {1,...,s}`, then
   
   ```text
   Q phi=integral phi dnu^I                  a.e.      (2.5)
   ```

2. For every `phi`,

   ```text
   integral Q phi dmu=integral phi dnu^s.              (2.6)
   ```

3. For `P_0(y)=product_i y_i(0)`, `QP_0=F`.

**Proof.**  Enumerate the rational cylinder algebra and use weak compactness
of bounded sets in `L^2`, followed by the diagonal subsequence argument.
Lemma 1.1 can be interleaved with this extraction.  Linearity, positivity,
and preservation of `1` pass to weak limits.  Uniform density extends `Q`
from the rational algebra to continuous functions; alternatively the kernel
construction in Section 3 supplies this extension directly.

For (2.5), it is enough to take a tensor cylinder

```text
phi(y)=product_(i in I) h_i(y_i),                      (2.7)
```

where every `h_i o pi` is a bounded function of a fixed finite window of
the `G`-process.  Expanding each `h_i` into its mean and centered part, test
the resulting product against an arbitrary fixed bounded `b on X`.  A term
with centered active role set `J` has `|J|` mutually separated moving
blocks plus the fixed `b`-block.  Since

```text
|J|+1<=|I|+1<=s=r-1,                                  (2.8)
```

lower-order mixing applies and the term tends to zero.  The all-mean term
gives `(integral b) product_i integral h_i dnu`.  Hence (2.5) holds weakly.
Finite tensor sums and uniform approximation give every proper-coordinate
cylinder.

For (2.6), no fixed test is present.  There are at most `s` separated role
blocks, so mixing of order `s` evaluates their joint mean as the `nu^s`
mean.  Finally `P_0(R_m)=q_m`, so (1.2) gives `QP_0=F`.  QED.

The cluster count in (2.8) is exact.  When all `s` roles occur together
with a nonconstant fixed test, it becomes `s+1=r`; that is precisely the
uncontrolled case.

## 3. One Banach--Saks/Komlos subsequence and the random kernel

Weak convergence can be upgraded simultaneously for every cylinder, but
only after averaging **whole rows with one common selector**.

### Lemma 3.1 (simultaneous Banach--Saks and Komlos)

The subsequence in Lemma 2.1 can be thinned once more so that for every
`phi in C(Y^s)`

```text
A_N phi:=N^(-1)sum_(j=1)^N phi(R_(m_j)(.))
       ->Q phi strongly in L^2                         (3.1)
```

and almost surely.  The same almost-sure assertion can be made
simultaneously for every further subsequence of the chosen rows.

**Proof.**  First enumerate the cylinder algebra as `(phi_a)`.  The
residuals

```text
z_j^a=phi_a(R_(m_j))-Qphi_a                            (3.2)
```

are weakly null and uniformly bounded.  A gliding-hump recursion chooses
the `j`th row so that, for every `a<=j` and `l<j`,

```text
|<z_j^a,z_l^a>|<=epsilon_j,                            (3.3)
```

where `sum_j j epsilon_j<infinity`.  Expanding the squared norm of every
Cesaro mean proves (3.1), first for each `phi_a` and then uniformly for all
continuous `phi`.

Apply Komlos' subsequence theorem successively to the countably many bounded
sequences `(phi_a(R_(m_j)))`.  Take the diagonal of the nested subsequences.
For every fixed `a`, its tail is a further subsequence of the `a`th Komlos
sequence, so all of its further Cesaro means converge almost surely.  The
gliding-hump estimate (3.3) is hereditary under further subsequences and
forces the `L^2` limit to remain `Qphi_a`.  Boundedness then identifies the
Komlos almost-sure limit with the same function.  Intersecting the countably
many conull sets and using uniform density proves the claim.  The separation
conditions (1.3) are hereditary as well.  QED.

For almost every `x`, define empirical measures

```text
eta_(N,x)=N^(-1)sum_(j=1)^N delta_(R_(m_j)(x)).         (3.4)
```

Since `Y^s` is compact metrizable, convergence on the countable dense
cylinder algebra implies

```text
eta_(N,x) ->eta_x weakly in Prob(Y^s),                 (3.5)
```

where

```text
Qphi(x)=integral phi d eta_x.                          (3.6)
```

The map `x->eta_x` is measurable.  Lemma 2.1 gives

```text
(eta_x)_I=nu^I                         (I proper),      (3.7)
integral eta_x dmu(x)=nu^s.                            (3.8)
```

The exact identity `R_m(Tx)=S^sR_m(x)` gives, after making the conull set
invariant under the countable group,

```text
eta_(Tx)=(S^s)_*eta_x.                                 (3.9)
```

Thus the same selected rows work for every diagonal translate.  More
explicitly, for all `t in Z` and all continuous `phi`, simultaneously,

```text
N^(-1)sum_(j<=N) phi((S^(t+d_i(m_j))pi(x))_(i<=s))
 -> integral phi d((S^s)^t_*eta_x)
  =integral phi d eta_(T^t x).                         (3.10)
```

### Corollary 3.2 (exact pointwise noisy parity)

Put

```text
F(x)=integral product_i y_i(0) d eta_x(y).             (3.11)
```

For every `a=(a_1,...,a_s) in {+-1}^s`,

```text
eta_x{y_i(0)=a_i all i}
 =2^(-s)(1+F(x)product_i a_i).                         (3.12)
```

At time `t`, replace `F(x)` by `F(T^t x)`.

**Proof.**  Every nonempty proper Walsh moment of the time-zero role vector
is zero by (3.7), while its full Walsh moment is (3.11).  Fourier inversion
on `{+-1}^s` gives (3.12).  Equivariance (3.9) gives the translated identity.
QED.

The parameter automatically satisfies `|F|<=1`.  Equation (1.2) gives
`integral GF=rho`, so it is nonzero.  Formula (3.12) is only a one-time
classification.  Multitime characters which collectively use every role
can have further random coefficients; `eta_x` need not be determined by the
single process `(U^tF)`.

### Proposition 3.3 (all selector partitions)

Let `P={B_1,...,B_k}` be a partition of the role set `{1,...,s}`.  Give all
roles in `B_a` one common selector `j_a` and average the `k` selector labels
independently:

```text
Xi_(N,x)^P=N^(-k)sum_(j_1,...,j_k<=N)
 delta_((S^(d_i(m_(j_a)))pi(x))_(i in B_a,1<=a<=k)).   (3.13)
```

Then, almost surely,

```text
Xi_(N,x)^P -> eta_x              if k=1,
Xi_(N,x)^P -> nu^s               if k>=2.              (3.14)
```

**Proof.**  For a block `B`, put

```text
zeta_(B,N,x)=N^(-1)sum_(j<=N)
 delta_((S^(d_i(m_j))pi(x))_(i in B)).                 (3.15)
```

If `B` is proper, (3.7), proved on one countable determining process
algebra, says `zeta_(B,N,x)->nu^B` almost surely.  Formula (3.13), after a
fixed permutation of coordinates, is the tensor product
`tensor_(B in P) zeta_(B,N,x)`.  If `k>=2`, every block is proper, so its
limit is `tensor_B nu^B=nu^s`.  For `k=1`, (3.13) is (3.4).  QED.

This is the exact common-selector ledger.  Sharing one selector across all
roles retains the random top interaction `eta_x`; every nontrivial split of
the selector destroys it.  It is a process-level statement, not merely the
one-time Walsh calculation.

For `k` complete rows, independent selector averaging gives another exact
identity:

```text
N^(-k)sum_(j_1,...,j_k<=N)
 delta_(R_(m_(j_1))(x),...,R_(m_(j_k))(x))
 =eta_(N,x)^tensor k ->eta_x^tensor k.                 (3.16)
```

Restricting the sum to pairwise distinct labels changes its total variation
by at most `k(k-1)/(2N)`.  Hence distinct selected rows become conditionally
iid with directing kernel `eta_x` under **independent empirical sampling**.
This identity is algebraic; it does not assert independence for a prescribed
synchronized pairing of row labels.

There is also a literal graph-support remnant.  Put

```text
C_J(x)=closure{R_(m_j)(x):j>=J},
C_infinity(x)=intersection_(J>=1)C_J(x).               (3.17)
```

Discarding the first `J-1` empirical atoms changes total variation by
`O(J/N)`.  Since every tail empirical measure is supported on `C_J(x)`,

```text
eta_x(C_infinity(x))=1,
C_infinity(Tx)=S^s C_infinity(x).                      (3.18)
```

Thus `eta_x` is supported on the omega-limit set of the actual common-name
graph rows, not merely an arbitrary equivariant coupling.  This support
fact alone gives no fixed coordinate relation: the exponents in the graphs
vary with `j`, and the omega-limit set may be all of `Y^s`.

## 4. Tail localization of the decoded core

Let

```text
R_J=sigma(q_(m_j):j>=J),
R_infinity=intersection_(J>=1)R_J,                    (4.1)
D_G=intersection_(L>=1) sigma(U^nG:|n|>=L).            (4.2)
```

All sigma-algebras are completed.

### Lemma 4.1 (row tail and remote temporal tail)

```text
F in L^2(R_infinity) subset L^2(D_G).                  (4.3)
```

The same holds for every `U^tF` after translating the algebras.

**Proof.**  Removing finitely many terms does not change a Cesaro limit.
For every `J`, tail averages of the `q_(m_j)` converge strongly to `F` and
belong to `L^2(R_J)`, a closed subspace.  Hence `F` belongs to every
`R_J`.

By (1.3), for every fixed `L` all sufficiently late row products are
measurable with respect to `sigma(U^nG:|n|>=L)`.  The same closed-subspace
argument puts `F` in each such remote algebra, hence in `D_G`.  QED.

This is a genuine tail conclusion, but it is not a compactness conclusion.
For finite zero-entropy generating processes the two-sided remote tail can
be the whole factor.  Mixing alone does not make (4.2) trivial.  The
Banach--Saks average supplies a pointwise decoder but no uniform bound on
the number or span of rows queried by that decoder.

## 5. The Markov intertwiner and the arity barrier

Equation (3.8) and Jensen's inequality give

```text
||Qphi||_(L^2(mu))^2
 <=integral [integral |phi|^2 d eta_x]dmu(x)
 =||phi||_(L^2(nu^s))^2.                              (5.1)
```

Thus `Q` extends to a positive unital contraction
`L^2(nu^s)->L^2(mu)`.  Equivariance is

```text
Q(phi o S^s)=UQphi.                                    (5.2)
```

Let `P_t(y)=product_i y_i(t)`.  Then

```text
QP_t=U^tF.                                             (5.3)
```

### Lemma 5.1 (the witness channel is noncompact)

If `F!=0`, the restriction of `Q` to the centered subspace is not compact.

**Proof.**  Since `(Y,nu,S)` is a factor of a mixing system, it is mixing;
the diagonal product shift on `(Y^s,nu^s)` is mixing.  The centered unit
vectors `P_t` therefore converge weakly to zero as `|t|->infinity`.  A
compact operator sends a bounded weakly null sequence to a norm-null
sequence.  But (5.3) gives

```text
||QP_t||_2=||F||_2>0                                   (5.4)
```

for every `t`.  QED.

For every proper `I` and every centered `h in L^2(mu)`, (2.5) gives

```text
integral h Qphi dmu=0          (phi depending on I).   (5.5)
```

Equivalently, the measure

```text
lambda(dx,dy)=mu(dx)eta_x(dy)                          (5.6)
```

has product marginal on the anchor and every proper role coalition.  It
can detect dependence only when the anchor and all `s` roles occur, exactly
`r` role clusters.  Hence the kernel itself supplies no coefficient with
fewer than `r` clusters.

In fact, if

```text
lambda_m=(x,R_m(x))_*mu,                               (5.7)
```

then along the selected subsequence `lambda_m->lambda`: for bounded `h`
and a cylinder `phi`,

```text
integral h(x)phi(y)d lambda
 =integral h Qphi dmu
 =lim_j integral h(x)phi(R_(m_j)(x))dmu.               (5.8)
```

Thus `eta_x` is the disintegration of the original limiting off-diagonal
joining over the anchor.  Banach--Saks has made that disintegration a
pointwise empirical row limit, but it has not added a finite-rank or compact
identity to it.

## 6. Why strong convergence does not permit multiplication

For bounded `phi,psi`, strong convergence does imply

```text
(A_Nphi)(A_Npsi)->(Qphi)(Qpsi) in L^1.                 (6.1)
```

It does **not** imply `Q(phi psi)=(Qphi)(Qpsi)`, because

```text
A_N(phi psi)=N^(-1)sum_j phi(R_j)psi(R_j),             (6.2)
(A_Nphi)(A_Npsi)=N^(-2)sum_(j,k)phi(R_j)psi(R_k).      (6.3)
```

The synchronized diagonal has weight `1` in (6.2) and weight `1/N` in
(6.3).  For the parity sign,

```text
Q(P_0^2)=1,
(QP_0)^2=F^2,                                          (6.4)
```

and there is no reason for `F^2=1`.

Expanding `F^2` through (6.3) uses two complete rows.  By (1.3), every
off-diagonal term has `2s=2r-2` mutually separated orbit sites.  The
diagonal terms form only `1/N` of the average.  Therefore multiplication of
strong limits raises the uncontrolled arity rather than lowering it.  The
same ledger applies to every fixed higher power: diffuse selector averages
are supported on several full rows, while collisions of selector labels
have vanishing density.

### 6.1 Synchronized selector shifts retain a free coupling

Fix `ell>=1`.  The synchronized empirical pair law is

```text
K_(N,x)^ell=N^(-1)sum_(j=1)^N
 delta_(R_(m_j)(x),R_(m_(j+ell))(x)).                  (6.5)
```

The full sequence (6.5) need not converge.  Apply the simultaneous Komlos
selection once more to the countable pair-cylinder sequences
`phi(R_(m_j))psi(R_(m_(j+ell)))`.  Along one deterministic subsequence of
selector indices `j_k`, their empirical pair measures converge almost
surely to a measurable kernel `K_x^ell`.  Both marginals are `eta_x`: the
first uses the Komlos stability of `(R_(m_j))`, and the shifted labels
`j_k+ell` form another deterministic further subsequence with the same
one-row empirical limit.  Exact diagonal equivariance gives

```text
(K_x^ell)_1=(K_x^ell)_2=eta_x,
K_(Tx)^ell=(S^s times S^s)_*K_x^ell.                   (6.6)
```

There is no identity forcing `K_x^ell=eta_x tensor eta_x`.  Its test
functions contain two complete rows, hence `2s` moving orbit blocks; a fixed
anchor test would make `2s+1` clusters.  Mixing only through order `s` does
not evaluate them.  The index relation `j+ell` has no relation to the
dynamical difference `d(m_(j+ell))-d(m_j)`.

This also audits reindexing.  Replacing `j` by `j+ell` does not change a
one-row Cesaro limit, but it supplies no measure-preserving action on the
selector label: the uniform measures on `{1,...,N}` escape on the discrete
label space.  Tagging the labels in a compactification retains arbitrary
cluster couplings such as (6.6), not a fixed finite permutation or an
autonomous selector clock.

## 7. Exact stationary Bernoulli constant-angle model

This model tests every assertion obtained after the single-observable orbit
tag is forgotten.  Fix `0<|alpha|<1`.  At each time `t in Z`, sample
independently

```text
H_t                    a fair sign,
Z_(j,t)                signs of mean alpha,     j>=1,
R_(j,i,t)              fair signs,              j>=1, 1<=i<s.  (7.1)
```

All variables in (7.1) are mutually independent.  Define row tracks

```text
Y_(j,i,t)=R_(j,i,t)                         (i<s),
Y_(j,s,t)=H_t Z_(j,t) product_(i=1)^(s-1)R_(j,i,t).    (7.2)
```

The time shift on this countable-product alphabet is a Bernoulli
automorphism and hence mixing of all orders.

### Proposition 7.1 (all surviving properties are exact)

Let `Y_j=(Y_(j,i,t))_(i,t)` and

```text
q_(j,t)=product_(i=1)^sY_(j,i,t)=H_tZ_(j,t).           (7.3)
```

Then:

1. conditional on the whole secret process `H`, the row processes `Y_j`
   are iid with law

   ```text
   eta_H=product_(t in Z) kappa_(alpha H_t),
   kappa_f(a)=2^(-s)(1+f product_i a_i);                (7.4)
   ```

2. every proper role-process marginal of `eta_H` is the product fair
   Bernoulli law, and `integral eta_H dP(H)=nu^s`;
3. `eta_(SH)=(S^s)_*eta_H`;
4. almost surely,

   ```text
   N^(-1)sum_(j<=N)delta_(Y_j)->eta_H,
   N^(-1)sum_(j<=N)q_(j,t)->alpha H_t       all t;     (7.5)
   ```

5. at time zero,

   ```text
   q_(j,0)->alpha H_0 weakly in L^2,
   <q_(j,0),q_(k,0)>=alpha^2              (j!=k),      (7.6)
   ||q_(j,0)-alpha H_0||_2^2=1-alpha^2;                (7.7)
   ```

6. the associated Markov kernel is noncompact, since it sends the
   orthonormal time parities `P_t` to `alpha H_t`.

**Proof.**  Given `H_t`, the map from the independent fair `R` variables
and biased `Z` to one row has density (7.4); different rows and times use
disjoint independent variables.  Summing (7.4) over any omitted role makes
the parity term vanish, proving the proper-marginal statement.  Averaging
over the independent fair `H_t` kills every nonempty product of local parity
terms, yielding the full product barycenter.  Equivariance is immediate.

The conditional strong law (equivalently, the strong law on a countable
dense cylinder algebra of the compact process space) proves the first part
of (7.5); its parity coordinates give the second.  Equations (7.6)--(7.7)
follow from independence of the `Z_(j,0)`.  Finally the images
`alpha H_t` are mutually orthogonal with fixed nonzero norm.  QED.

This is simultaneously the noisy-parity common-core model and the bounded
constant-angle Hilbert model

```text
q_j=alpha H_0+H_0(Z_(j,0)-alpha),                      (7.8)
```

with orthogonal residuals.  It has an autonomous secret, exact pointwise
Komlos recovery, product proper marginals, and a mixing time action.  It
also realizes (3.14)--(3.16).  Indeed a proper set of roles from any one row
is product and independent of `H`, while rows are conditionally iid given
`H`.

It does not place the different `(j,i)` tracks at powers
`T^(d_i(m_j))` of one fixed observable.  Declaring track labels to be time
positions would destroy translation invariance; imposing all their
translates is precisely the stationary compatibility problem absent from
this model.  Therefore it is an adversary to the intermediate
functional-analytic lemmas, not a counterexample to multiple mixing.

The failure of the one-observable tag can be checked without invoking the
conjecture.  If `G_t` is the coordinate sign of an ordinary fair Bernoulli
shift and the sets

```text
d_i(m_j)+[-L,L]                                        (7.9)
```

are disjoint over all late `(i,j)`, then for every cylinder of window
`[-L,L]` the row samples are independent with the product `nu^s` law.
The strong law, followed by a countable intersection over `L` and cylinder
atoms, forces `eta_x=nu^s` and `F=0`.  More generally Bernoulli shifts are
mixing of all orders, so no centered fixed observable in one Bernoulli
system can realize (1.2) along separated powers.  The multi-track model
evades this conclusion only because changing `j` changes the observable
track rather than its time exponent.

If desired, the absence of a selector-index identity can be made literal by
replacing the conditionally iid rows by duplicated pairs
`Y_(2j)=Y_(2j+1)=W_j`, with `(W_j)` conditionally iid of law `eta_H`.  The
one-row empirical kernel, every proper process marginal, the autonomous
secret, and the Cesaro decoder are unchanged, but the lag-one empirical
coupling has a positive diagonal component.  Hence (6.6) is genuinely free
under all the untagged common-core properties.

## 8. Exact frontier and audits

### Strongest proved lemma

Every homogeneous least-order defect admits, along one completely
row-separated subsequence, the equivariant empirical kernel (3.5)--(3.9).
Its one-time conditional law is exactly noisy parity with an autonomous
nonzero parameter `F_t=U^tF`; the parameter is recoverable from tail
averages and belongs to the two-sided remote tail of the original sign
process.

### Unresolved bridge

One would need to prove that a kernel having the additional provenance

```text
eta_x=lim_N N^(-1)sum_(j<=N)
 delta_((S^(d_i(m_j))pi(x))_(i<=s))                    (8.1)
```

for powers of one fixed sign in one mixing `Z`-system must yield at least
one of:

```text
F=0;
a compact nonzero Markov subchannel;
a fixed finite orbit decoder for F;
a nonzero correlation involving the anchor and fewer than s remote roles.
                                                               (8.2)
```

Any alternative in (8.2) would contradict respectively the bad coefficient,
mixing/weak mixing, or minimality of `r`.  None follows from positivity,
equivariance, proper-coordinate products, tail recovery, Banach--Saks, or
Komlos: Proposition 7.1 has all of those features except the precise
single-orbit provenance (8.1).  Proving (8.1) itself forces one of (8.2)
would eliminate a least failed order and is theorem-strength, not a standard
compactness lemma.

The provenance package in (8.1) is more precise than merely saying that the
kernel is equivariant.  It requires simultaneously:

1. one deterministic schedule `d(m_j)`, independent of `x`;
2. one name `pi(x)` and the same shift action in every role;
3. the pointwise graph formula
   `R_j(x)=(S^(d_i(m_j))pi(x))_i` for every finite row before averaging;
4. all hybrid-selector measures (3.13) and all synchronized pair laws (6.5)
   to arise from that same schedule;
5. the omega-limit support identity (3.17)--(3.18) for those common-name
   graph points.

After the label is averaged out, the varying graph identities
`y_i=S^(d_i(m_j)-d_k(m_j))y_k` have no fixed exponent and leave no algebraic
identity on `eta_x` alone.  Proposition 7.1 realizes the complete selector
partition calculus but not items 1--3.  A proof must extract new information
from their simultaneous deterministic realization, not add independence to
the free synchronized couplings.

### Quantifier and convergence audit

* The same ordinary subsequence works for every cylinder and every integer
  diagonal translate.  Cesaro convergence is used only to construct the
  empirical decoder; it is never substituted for the ordinary correlation
  limit (1.2), which survives along the selected rows.
* All original row times, including times from distinct rows, can be made
  pairwise separated by (1.3).  Negative times are unchanged.
* Proper-coordinate constancy uses at most `r-1` separated clusters.  The
  first unavailable test has exactly `r` clusters.
* Strong convergence licenses multiplication of the averages, not
  interchange of a common selector with independent selectors.  Equations
  (6.2)--(6.4) record the distinction explicitly.
* The random kernel is the disintegration of the actual limiting joining,
  so no pairwise-independent joining has been assumed to be product.
* The Bernoulli model is explicitly multi-track and is not asserted to have
  one-observable off-diagonal origin.

### Indicator/set audit

For a fair sign `G=2 1_A-1`, every process cylinder in the proof is a finite
linear combination of indicators of finite joins of translates of `A`.
The empirical atom identity (3.12) is an identity of measurable set
frequencies.  Conversely, all `L^2` limits above can be tested on indicators;
uniform boundedness and density extend them to the displayed cylinder
functions.  Thus the functional notation does not weaken the set-level
content.  What remains missing is exactly the provenance implication
(8.1)--(8.2), not an approximation from an algebra to the completed
sigma-algebra.
