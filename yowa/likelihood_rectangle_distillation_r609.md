# R-609: finite likelihood, rectangle complexity, and the exact arity wall

## 0. Verdict

Let `r>=3`, let `T` mix through order `r-1`, and let

```text
Delta_m=(T^(n_1(m)),...,T^(n_r(m)))_*mu -> lambda,       (0.1)
min_(i!=j)|n_i(m)-n_j(m)|->infinity,                    (0.2)
```

where all `n_i(m)` are arbitrary signed integers.  Suppose only that
`lambda` is a nonproduct cluster point; a weak graph limit need not be
ergodic.  Every proper marginal of `lambda` is product.  With `pi=mu^r`,
the invariant Lebesgue decomposition is

```text
lambda=a pi+(1-a)eta,
0<=a<1,
eta perpendicular pi,
(p_I)_*eta=mu^I                 (I proper subset [r]).  (0.3)
```

If `lambda` is itself ergodic, then `a=0` and `eta=lambda`.  In general it
is invalid to select an ergodic component of `lambda`: its proper marginals
need not remain product.  The singular residual `eta` is canonical and
does retain them, but it is not known to be an unweighted graph-cluster
limit.

There is, however, an exact origin-preserving normalization which is
stronger than residual selection.  Replace the source by its countable
Cartesian power

```text
(Xhat,muhat,That)=(X^N,mu^N,T^(times N)).              (0.3a)
```

After regrouping copy and role coordinates, the same signed row has graph
laws `Delta_m^(tensor N)` converging cylinderwise to
`Lambdahat=lambda^(tensor N)`.  Since `lambda!=pi`, the strong law on the
copy axis gives

```text
Lambdahat perpendicular Pihat=(muhat)^r.              (0.3b)
```

Every proper role marginal is still product, and countable Cartesian
power preserves every known lower mixing order and preserves zero entropy.
Thus, for the main graph-origin argument, one may normalize first and then
drop the hats: the cluster is an **unweighted singular graph cluster** and
`a=0`.  The original-system split (0.3) remains useful as an audit of what
can be said without changing the source.

The exact finite-block consequences are strong but remain at arity `r`.

1. For every nested finite role algebra, the likelihood ratio `L_N` exists
   and

   ```text
   E_(mu^r)(L_N | roles I)=1       (I proper subset [r]). (0.4)
   ```

   Thus `K_N=L_N-1` is a pure top Hoeffding tensor.

2. On the original system, along any generating sequence of finite
   algebras, if `Z_N` is the likelihood of `eta` and `L_N` that of
   `lambda`, then

   ```text
   Z_N->0 pi-a.s.,             Z_N->infinity eta-a.s.,
   L_N=a+(1-a)Z_N,
   d_TV(lambda_N,mu_N^r)->1-a,
   D(lambda_N||mu_N^r)->infinity.                        (0.5)
   ```

   The fixed-threshold test `{L_N>=1}={Z_N>=1}` separates `eta` from
   `pi` with both errors tending to zero.  Against the original cluster
   `lambda` its limiting gap is only `1-a`.  After the countable-Cartesian
   normalization, `a=0`, `Z_N=L_N`, both testing errors vanish,
   `d_TV(lambda_N,pi_N)->1`, and the graph gap tends to one.  This full
   hardening retains literal unweighted graph provenance; it does not
   require ergodicity of the original cluster.

3. For a finite generating partition and an interval `W_N`,

   ```text
   D(lambda_N||mu_N^r)
     =r H_mu(P^(W_N))-H_lambda((P^r)^(W_N)),             (0.6)

   D_N/|W_N| -> r h_mu(T)-h_lambda(S),                   (0.7)

   (r-1)h_mu(T)<=h_lambda(S)<=r h_mu(T),                 (0.8)
   ```

   where `S=T^(times r)` is the diagonal product action.

   In the zero-entropy reduction both entropy rates in (0.7) vanish.
   Singularity--of the residual on the original source, or of the whole
   normalized cluster--still forces `D_N->infinity`, but only sublinearly.
   There is no positive testing exponent in the hypotheses.

4. If `sigma_N=lambda_N-mu_N^r` and

   ```text
   beta_N=sup_(|f_i|<=1)|int product_i f_i d sigma_N|,
   disc_N=sup_(A_i)|sigma_N(product_i A_i)|,             (0.9)
   ```

   then the pure-top condition gives the exact communication-rectangle
   identity

   ```text
   beta_N=2^r disc_N.                                   (0.10)
   ```

   A joint classifier with gap `g` and top rectangle projective weight
   `C` yields only one fixed full-role rectangle of bias at least `g/C`.
   Pure topness and singularity alone do not bound `C`.

5. Every graph joining `Delta_m` is invariantly isomorphic to `T`.  Fixing
   `N`, averaging its likelihood test over a finite common translation
   interval, and only then taking `m->infinity` preserves that literal
   origin.  If `h_mu(T)=0`, typical-block compression proves

   ```text
   R_top<=exp(o(N)),
   beta_N>=exp(-o(N)),             disc_N>=exp(-o(N)).  (0.10a)
   ```

   The quantifier order is `N`, finite translation length, then `m`.  The
   gap tends to `1-a` on the unnormalized source and to one on the
   normalized unweighted singular source.
   This is a genuine subexponential rectangle theorem, but it still gives
   only a moving full-role block rectangle.

6. There is no dimension-free implication from (0.5) to a positive
   rectangle bias.  Coordinatewise noisy parity keeps `beta_N=|rho|` while
   its joint likelihood hardens.  More sharply, hard multiplication
   joinings over `D`-quasirandom finite groups have perfect joint tests but

   ```text
   beta_N<=D^(-1/2)                                     (0.11)
   ```

   for arbitrary real or complex signed local functions, at every tensor
   depth.  Alternating groups give `D->infinity`.  Encoding one such group
   symbol into a length-`N` word with `log|G|=o(N)` gives an exact
   subexponential/zero-entropy-scale stress with `d_TV->1` and
   `beta_N->0`.

7. The quasirandom multiplication law has an invariant ergodic mixing
   realization as an iid process joining, with every proper **process**
   marginal product and with singular joint law.  Its Bernoulli marginal
   mixes of all orders, so it cannot be a separated graph cluster.  It
   therefore kills every proposed lemma which forgets off-diagonal
   provenance, but it is not a counterexample to multiple mixing.

The unconditional order-descent lemma is false.  The valid narrower
replacement is Theorem 8.1 below: a hardened test descends if, in addition,
it has bounded rectangle weight and its full-role rectangles admit a
uniform bounded **role-deleting orbit compiler** into fixed lower-order
words.  The contradiction is quantified by the weighted compiler error.
Neither likelihood hardening, relative entropy, zero entropy, nor proper
marginals supplies that compiler.

---

## 1. Least-order graph setup and the invariant Lebesgue split

Write `[r]={1,...,r}` and

```text
pi=mu^r.                                                (1.1)
```

Common translation does not change a graph joining:

```text
(T^(n_1+c),...,T^(n_r+c))_*mu
 =(T^(n_1),...,T^(n_r))_*mu.                            (1.2)
```

Thus one may anchor one signed time at zero without assuming that the
other times are positive or ordered.  At a least failed order, every
proper subrow has size at most `r-1`; (0.2) and the known lower mixing
orders give

```text
(p_I)_*lambda=mu^I                 (I proper subset [r]). (1.3)
```

Each `Delta_m` and its limit are invariant for the diagonal action

```text
S=T^(times r).                                          (1.4)
```

Mixing of `T` implies ergodicity of `pi`.  Take the Lebesgue decomposition

```text
lambda=f pi+lambda_s,
lambda_s perpendicular pi.                             (1.5)
```

Uniqueness of Lebesgue decomposition and invariance of `lambda,pi` make
both terms in (1.5) invariant.  Hence `f` is `S`-invariant.  Ergodicity of
`pi` forces

```text
f=a almost surely,             0<=a<=1.                (1.6)
```

If `a=1`, then `lambda=pi`; nonproductness therefore gives `a<1`.  Define

```text
eta=lambda_s/(1-a),
lambda=a pi+(1-a)eta.                                  (1.7)
```

Taking a proper marginal in (1.7) and using (1.3) gives

```text
mu^I=a mu^I+(1-a)(p_I)_*eta,
(p_I)_*eta=mu^I                    (I proper).          (1.8)
```

Thus the singular residual is invariant and retains every proper product
marginal.  If `lambda` is ergodic and distinct from the ergodic `pi`, the
usual mutual-singularity theorem gives `a=0`, so `eta=lambda`.

No ergodic-component selection is licensed in the general case.  From

```text
lambda=int lambda_z dtheta(z)                           (1.9)
```

one knows only that the **average** of `(p_I)_*lambda_z` is `mu^I`; an
individual component can have nonproduct or phase-conditioned proper
marginals.  In contrast, (1.8) is an exact algebraic consequence of the
Lebesgue split.  Its price is provenance: `eta` is obtained by the affine
subtraction

```text
eta=(lambda-a pi)/(1-a),                               (1.10)
```

not as an unweighted weak limit of the graph laws `Delta_m`.  Single finite
tests for `eta` transfer through `lambda` with the factor `1-a`; nonlinear
or multirow graph constructions cannot silently replace `lambda` by
`eta`.

### Theorem 1.1 (unweighted countable-Cartesian singularization)

The loss of provenance in (1.10) can be avoided without choosing any
component.  Regroup

```text
(X^r)^N congruent_to (X^N)^r                           (1.11)
```

for a countably infinite copy set `N`, and define

```text
Xhat=X^N,                  muhat=mu^N,
That=T^(times N),

Deltahat_m=Delta_m^(tensor N),
Lambdahat=lambda^(tensor N),
Pihat=pi^(tensor N)=(muhat)^r.                         (1.12)
```

Then:

```text
Deltahat_m
 =(That^(n_1(m)),...,That^(n_r(m)))_*muhat
 ->Lambdahat                                             (1.13)
```

cylinderwise, every proper role marginal of `Lambdahat` is the
corresponding product marginal of `muhat`, and

```text
Lambdahat perpendicular Pihat.                         (1.14)
```

Thus `Lambdahat` is a genuine **unweighted singular off-diagonal graph
cluster** of the one transformation `That`.

If `T` mixes through order `k`, then `That` mixes through order `k`.  If
`h_mu(T)=0`, then

```text
h_muhat(That)=0.                                       (1.15)
```

In particular the least-order and zero-entropy reductions survive this
normalization.

#### Proof

On a cylinder using only copy coordinates `1,...,d`, the graph law in
(1.13) is exactly `Delta_m^(tensor d)`.  Joining convergence gives

```text
Delta_m^(tensor d)->lambda^(tensor d)                  (1.16)
```

for every fixed `d`, proving cylinder convergence and retaining the same
arbitrary signed row.  Projection to a proper role set gives

```text
((p_I)_*lambda)^(tensor N)
  =(mu^I)^(tensor N)=(muhat)^I.                        (1.17)
```

To prove (1.14), choose one bounded measurable `0<=H<=1` on `X^r` with

```text
p=int H dlambda != q=int H dpi.                        (1.18)
```

Under `Lambdahat`, the variables `H(z_c)` on the copy axis are iid of mean
`p`; under `Pihat` they are iid of mean `q`.  The strong-law event

```text
lim_(d->infinity)(1/d)sum_(c=1)^d H(z_c)=p             (1.19)
```

has probabilities one and zero, respectively.  This proves singularity
without ergodicity or component selection.

For mixing, first take cylinder functions on finitely many copy
coordinates.  Their order-`k` correlation is a finite linear combination
of products of order-at-most-`k` correlations of `T`, and therefore
factors along every signed separated row.  Cylinder density gives the
countable product result.  Entropy of a countable product is the supremum
of the entropies of its finite-coordinate factors; each is a finite sum of
zeros, proving (1.15).  QED.

### Corollary 1.2 (finite-copy tests and the legal graph limit)

After replacing `(T,mu,lambda,pi)` by the hatted objects and then dropping
the hats, one may assume

```text
lambda perpendicular pi                               (1.20)
```

with literal unweighted graph provenance.  More quantitatively, assume
`p>q` in (1.18), replacing `H` by `1-H` if necessary, put `delta=p-q`,
and on the first `d` copy coordinates use

```text
A_d={d^(-1)sum_(c=1)^d H(z_c)>=(p+q)/2}.               (1.21)
```

Hoeffding gives

```text
lambda^(tensor d)(A_d^c)<=exp(-d delta^2/2),
pi^(tensor d)(A_d)<=exp(-d delta^2/2).                 (1.22)
```

For every fixed `d`, (1.16) transfers this test to all sufficiently late
graph rows.  The legal order is

```text
choose finite copy depth d; then choose m>=M(d,epsilon). (1.23)
```

Choosing `d=d(m)` before the graph limit is not licensed.  The classifier
in (1.21) is still a centralized all-role test; noisy parity shows that its
rolewise injective norm need not grow with `d`.

---

## 2. Fully quantified finite likelihood theorem

Let

```text
C_1 subset C_2 subset ... subset B(X)                  (2.1)
```

be finite algebras whose union generates `B(X)` modulo `mu`.  On `X^r`
put

```text
F_N=join_(i=1)^r p_i^(-1)C_N,                           (2.2)
lambda_N=lambda|F_N,       pi_N=pi|F_N.                 (2.3)
```

The same statements hold for a diagonal schedule of increasing partition
resolution and increasing time windows.  In a finite-alphabet process one
may simply take the block algebra on `[-N,N]`.

There are two distinct bookkeeping tracks in this section.

```text
original-source track:
    lambda=a pi+(1-a)eta, with limiting graph gap 1-a;

origin-preserving normalized track (Theorem 1.1):
    lambda perpendicular pi, eta=lambda, a=0,
    with limiting graph gap 1.                           (2.3a)
```

All formulas are written in the more general original-source notation.
Setting `a=0` gives the normalized track, which is the stronger route when
literal graph provenance and full likelihood hardening are both needed.

### Theorem 2.1 (Lebesgue-split likelihood and pure top channel)

Let `eta_N=eta|F_N`.  Under (1.7)--(1.8), for every `N`:

```text
eta_N << pi_N,                 Z_N=d eta_N/d pi_N,
lambda_N << pi_N,              L_N=d lambda_N/d pi_N,
L_N=a+(1-a)Z_N,                                        (2.4)

E_pi(Z_N|F_(N,I))=E_pi(L_N|F_(N,I))=1
                                  (I proper subset [r]), (2.5)

F_(N,I)=join_(i in I)p_i^(-1)C_N.                       (2.6)
```

With

```text
A_N={L_N>=1}={Z_N>=1},
e_N=eta_N(A_N),       b_N=pi_N(A_N),
u_N=lambda_N(A_N)=a b_N+(1-a)e_N,
g_N=u_N-b_N=(1-a)(e_N-b_N),                            (2.7)
```

one has

```text
e_N->1,                 b_N->0,
u_N->1-a,                g_N->1-a,                     (2.8)

d_TV(eta_N,pi_N)->1,
d_TV(lambda_N,pi_N)->1-a,                              (2.9)

D_N:=D(lambda_N||pi_N)->infinity.                       (2.10)
```

Thus `A_N` hardens with two vanishing errors for the singular experiment
`eta` versus `pi`.  It hardens for the original cluster `lambda` versus
`pi` only when `a=0`; otherwise the unavoidable common product component
has mass `a`.

In particular, after Theorem 1.1 one has the unweighted identities

```text
eta=lambda,       Z_N=L_N,
lambda_N(A_N)->1,       pi_N(A_N)->0,
g_N->1,                 d_TV(lambda_N,pi_N)->1.         (2.10a)
```

These are statements about a graph cluster of the normalized single
transformation `That`, not about an affinely extracted component.

Finally, on the finite Hilbert product

```text
L2(pi_N)=direct_sum_(I subset [r])
          tensor_(i in I)L2_0(mu|C_N),                 (2.11)
```

with constants on the omitted legs,

```text
K_N:=L_N-1=(1-a)(Z_N-1),
K_N,Z_N-1 lie in tensor_(i=1)^r L2_0(mu|C_N).           (2.12)
```

#### Proof

If a product atom has zero `pi_N` mass, one of its coordinate atoms has
zero `mu` mass.  The same coordinate is a marginal of both `lambda` and
`eta`, so the joint atom has zero mass under both measures.  Restricting
(1.7) to `F_N` gives the likelihood identity in (2.4).

For `I` proper and every `B in F_(N,I)`, (1.3) and (1.8) give

```text
int_B L_N d pi_N=lambda_N(B)=pi_N(B),
int_B Z_N d pi_N=eta_N(B)=pi_N(B),                     (2.13)
```

which is exactly (2.5).

The nonnegative `pi`-martingale `Z_N` converges to the density of the
absolutely continuous part of `eta` with respect to `pi`, which is zero.
Hence

```text
Z_N->0,       L_N->a                         pi-a.s.    (2.14)
```

On the `eta`-support of every finite restriction, `Z_N>0`.  The atomwise
reciprocal `Z_N^(-1)` is a nonnegative `eta`-supermartingale.  Its limit is
zero; a positive limiting part would define a nonzero measure dominated by
both `pi` and `eta`, contradicting (1.7).  Hence

```text
Z_N->infinity,       L_N->infinity             eta-a.s. (2.15)
```

The equality of the two threshold events in (2.7) follows from `a<1` and
(2.4).  Dominated convergence proves (2.8).  Also

```text
lambda_N-pi_N=(1-a)(eta_N-pi_N),                       (2.15a)
```

so (2.9) follows from singularity of `eta,pi`.
Relative entropy increases under refinement, and its supremum over a
generating family of finite algebras is `D(lambda||pi)=infinity`; this is
(2.10).  Finally (2.5) says that every Hoeffding projection of `K_N` on a
proper role sector is zero, proving (2.12).  QED.

### 2.1 Transfer back to the signed graph row

Let `q_N:X->Omega_N` list the atoms of `C_N`, and write

```text
tau_(m,N)=d_TV((q_N^r)_*Delta_m,(q_N^r)_*lambda).       (2.16)
```

Joining convergence on the finitely many atom rectangles gives

```text
tau_(m,N)->0                    (m->infinity, N fixed). (2.17)
```

For any test `Phi_N:Omega_N^r->[0,1]`, put

```text
Phi_(m,N)(x)=Phi_N(q_N(T^(n_1(m))x),...,
                         q_N(T^(n_r(m))x)).             (2.18)
```

Then the exact finite-table bound is

```text
|int Phi_(m,N)dmu-int Phi_N d lambda_N|<=tau_(m,N).     (2.19)
```

In particular, for the likelihood test in (2.7), given `epsilon,eta>0`
there is first an `N(epsilon)` and then an `M(N,eta)` such that

```text
int Phi_(m,N)dmu
 >=(1-a)(1-epsilon)-eta                  (m>=M),         (2.20)
int Phi_N d pi_N<=epsilon.                              (2.21)
```

On the origin-preserving normalized track, (2.20) reads

```text
int Phi_(m,N)dmu>=1-epsilon-eta,                        (2.21')
```

so the finite graph tests have asymptotically full gap.

The order of quantifiers is essential.  Formula (2.20) is a joint test on
`r` moving packets.  Formula (2.21) does not turn it into a test on a
proper subrow.  When `a=0`, (2.20) is the fully hardened singular branch.
Theorem 1.1 reaches that branch with an unweighted graph cluster after a
countable-Cartesian source normalization.  If one insists on the original
source and `a>0`, the same fixed residual test transfers only through its
weighted appearance inside `lambda`; it does not make `eta` an unweighted
graph cluster there.

### Theorem box 2.2 (graph isomorphism, translated likelihood, and `N` then `m`)

Let `P` be a finite generator, let

```text
B_N(x)=(P(T^t x))_(0<=t<N),                            (2.21a)
```

and let `Phi_N=1_{L_N>=1}` be the positive likelihood test for the two
`r`-role `N`-block laws.  For every finite graph law `Delta_m` (often
written `lambda_m` before taking the cluster limit) define

```text
J_m:X->X^r,
J_m x=(T^(n_1(m))x,...,T^(n_r(m))x).                   (2.21b)
```

Then:

```text
(J_m)_*mu=Delta_m,
J_m T=(T^(times r))J_m,                                (2.21c)
```

and `J_m` is an isomorphism modulo null sets from `(X,mu,T)` to the graph
system `(J_mX,Delta_m,T^(times r))`.  One coordinate recovers the source:

```text
x=T^(-n_i(m))(p_i J_mx).                               (2.21d)
```

Consequently every `Delta_m` is invariant, is ergodic whenever `T` is,
and has exactly entropy `h_mu(T)`.  These facts do not pass continuously to
the weak limit `lambda`.

For a finite translation interval `I_L={0,...,L-1}`, put

```text
Av_L Phi_N(x_1,...,x_r)
 =(1/L)sum_(t=0)^(L-1)
   Phi_N(B_N(T^t x_1),...,B_N(T^t x_r)).               (2.21e)
```

This is a `[0,N+L-1)`-block function in each role.  For every diagonally
invariant joining `nu`,

```text
int Av_L Phi_N dnu=int Phi_N dnu.                      (2.21f)
```

On the graph copy it is literally one Birkhoff average in the original
source:

```text
(Av_L Phi_N)oJ_m
 =(1/L)sum_(t=0)^(L-1)U_T^t(Phi_N oJ_m).               (2.21g)
```

For each fixed `N,L`, joining convergence gives

```text
int (Av_L Phi_N)oJ_m dmu
 ->int Av_L Phi_N dlambda=int Phi_N dlambda.            (2.21h)
```

The legal quantifier order is therefore

```text
choose N; choose a finite L=L(N); then choose
m>=M(N,L,eta).                                         (2.21i)
```

Nothing in weak joining convergence permits `N=N(m)` or `L=L(m)` before
the `m`-limit.  Although every graph system in (2.21c) is the same abstract
system `T`, the pulled-back observable `Phi_N oJ_m` changes with `m`, so the
mean ergodic theorem is not uniform in this family.

#### Zero entropy gives a subexponential projective weight

Put `K=N+L-1` and

```text
H_K=H_mu(P^[0,K)).                                     (2.21j)
```

For any `0<eta<1`, the information cutoff gives a set `C_K` of role
`K`-blocks such that

```text
mu_K(C_K)>=1-eta,
M_K:=|C_K|<=exp(H_K/eta).                              (2.21k)
```

Set

```text
Psi_(N,L,eta)=Av_L Phi_N product_(i=1)^r 1_(C_K)(B_K(x_i)), (2.21l)
```

and send every block outside `C_K` to one overflow symbol.  Since both
`lambda` and `pi` have one-role marginal `mu`, if

```text
g_N=int Phi_N dlambda-int Phi_N dpi,                   (2.21m)
```

then

```text
int Psi_(N,L,eta)d(lambda-pi)>=g_N-r eta.              (2.21n)
```

Every `[0,1]`-valued function `F` on an `M^r` table has the fiber
decomposition

```text
F(a_1,...,a_r)
 =sum_((b_1,...,b_(r-1)) in [M]^(r-1))
    product_(i<r)1_(b_i)(a_i)
    F(b_1,...,b_(r-1),a_r).                            (2.21o)
```

Therefore the top rectangle projective weight from (3.8)--(3.9) obeys

```text
R_top(Psi_(N,L,eta))
 <=(M_K+1)^(r-1)
 <=(exp(H_K/eta)+1)^(r-1).                             (2.21p)
```

Combining (2.21n), (2.21p), and Proposition 3.1 yields fixed rolewise
`K`-block functions with

```text
beta_K^infinity
 >=(g_N-r eta)/(M_K+1)^(r-1),

disc_K
 >=2^(-r)(g_N-r eta)/(M_K+1)^(r-1).                   (2.21q)
```

For fixed `N,L,eta`, the truncated test and every rectangle in (2.21o) are
fixed finite-block observables.  Hence

```text
int Psi_(N,L,eta)dDelta_m
 ->int Psi_(N,L,eta)dlambda,                            (2.21q')
```

and the rectangle extracted from (2.21q) transfers back to all sufficiently
late graph rows.  The threshold for `m` depends on `K`, on the typical code,
and on the extracted local functions; there is no uniform bound in `N`.

If `h_mu(T)=0`, take for example `L=N`, `K=2N-1`, and

```text
eta_K=sqrt(H_K/K)+K^(-1/2).                            (2.21r)
```

Then `eta_K->0`, `H_K/eta_K=o(K)=o(N)`.  On the original-source
track `g_N->1-a>0`; on the origin-preserving normalized track of Theorem
1.1,

```text
g_N->1.                                                (2.21r')
```

Consequently

```text
R_top(Psi_(N,N,eta_K))<=exp(o(N)),
beta_K^infinity>=exp(-o(N)),
disc_K>=exp(-o(N)).                                    (2.21s)
```

Thus the answer to the subexponential rectangle question is **yes**, in
the precise reciprocal sense (2.21s): zero block entropy gives a
subexponential projective rectangle weight and a subexponentially small
lower bound on one full-role rectangle.  The normalized route supplies
the full constant classifier gap while retaining a literal unweighted
graph cluster; the exponent and the arity conclusion are unchanged.
Common translate averaging provides no guaranteed improvement of the
exponent and does not delete a role.  Its projective norm is convex:

```text
R_top(Av_L Phi_N)<=R_top(Phi_N),                        (2.21t)
```

before typical truncation.  The new origin-specific content is exactly
(2.21c),(2.21g),(2.21i): the translated table lives on one literal copy of
`T`, but with an `m`-dependent source observable.  No lower-order mixing
estimate is uniform over that family.

Products, majorities, or likelihood thresholds of the translated tests do
not improve this conclusion without a decorrelation theorem for the common
translates.  Invariance fixes each one-translate mean but supplies no
independence among them.  If `L=O(N)`, any such bounded predicate is still
a function of one `K=O(N)` block per role, so the same typical-table fiber
expansion gives projective weight `exp(o(N))`; it gives neither an `O(1)`
weight nor a proper-role representation.

#### Why hard iid multiplication has no such graph provenance

For the multiplication stress of Section 6.1, the one-role system is the
Bernoulli shift `(G^Z,nu,S)`.  It mixes of every order, so for every
arbitrary signed pairwise-separated row,

```text
(S^(n_1(m)),...,S^(n_r(m)))_*nu->nu^r.                 (2.21u)
```

Hence its invariant hard multiplication joining `Lambda_G^Z!=nu^r` is not
the limit of any sequence of the graph systems (2.21c).  Invariance,
ergodicity, singularity, and even mixing of the joining do not supply the
one-source maps `J_m` converging to it.

### 2.3 Entropy rate and the zero-entropy endpoint

Let `P` be a finite generating partition and `W_N={0,...,N-1}`.  The
one-role block law is `mu_N`; the joint block law is `lambda_N`.  Direct
expansion of relative entropy gives

```text
D_N=sum lambda_N log(lambda_N/product_i mu_N)
   =r H_mu(P^(W_N))-H_lambda((P^r)^(W_N)).              (2.22)
```

Stationarity and the entropy-rate theorem give

```text
lim_N D_N/N=r h_mu(T,P)-h_lambda(S,P^r).                (2.23)
```

Because any `(r-1)`-role process marginal is `mu^(r-1)`, entropy cannot
decrease on passing from the full joint process to that factor:

```text
(r-1)h_mu(T)<=h_lambda(S)<=r h_mu(T).                   (2.24)
```

If `h_mu(T)=0`, then `h_lambda(S)=0` and

```text
D_N=o(N) but D_N->infinity.                             (2.25)
```

Thus qualitative singularity is compatible with arbitrarily slow
likelihood hardening.  A Chernoff/Stein exponent cannot be inserted into
the graph-row argument without an additional rate theorem.

---

## 3. Rectangle, injective, and protocol norms

On the finite block space write

```text
sigma_N=lambda_N-pi_N=(1-a)(eta_N-pi_N).                (3.1)
```

Every proper marginal of `sigma_N` is zero.  Define the bounded injective
and communication rectangle norms

```text
beta_N^infty
 =sup{|int product_i f_i d sigma_N|: f_i real, |f_i|<=1}, (3.2)

disc_N
 =sup{|sigma_N(A_1 times ... times A_r)|:A_i in C_N}.   (3.3)
```

Both norms, and every fixed-test gap, are exactly `1-a` times their
counterparts for the residual experiment `eta-pi`.  This scalar transfer
is all the original graph limit inherits from the residual automatically.
After Theorem 1.1, instead, `a=0` and the signed defect itself has
unweighted graph provenance.

### Proposition 3.1 (exact pure-top rectangle identity)

```text
beta_N^infty=2^r disc_N.                                (3.4)
```

#### Proof

The multilinear form in (3.2) attains its finite-dimensional maximum at
vertices of each local unit ball, hence at sign functions.  Write
`f_i=2 1_(A_i)-1`.  On expanding their product, every term missing a role
integrates to zero against `sigma_N`.  Therefore

```text
int product_i f_i d sigma_N
   =2^r sigma_N(product_i A_i).                         (3.5)
```

Taking suprema in both directions proves (3.4).  QED.

Because the algebras `C_N` generate, `disc_N` and `beta_N^infinity` are
nondecreasing and

```text
sup_N beta_N^infinity>0             whenever lambda!=pi. (3.5a)
```

Indeed a finite signed measure which vanishes on every measurable product
rectangle is zero.  Thus distinctness alone, without singularity, produces
one fixed block level and fixed rolewise local observables with a nonzero
**full `r`-role** coefficient.  Likelihood hardening gives no reason for
that coefficient to be lower-order or quantitatively large.

The Hilbert injective norm is

```text
beta_N^2
 =sup{|int product_i f_i d lambda_N|:
          E_mu f_i=0, ||f_i||_2<=1}.                   (3.6)
```

For bounded local functions, centering and the vanishing proper marginals
give

```text
beta_N^infty<=beta_N^2.                                (3.7)
```

Neither norm is controlled below by total variation independently of the
local alphabet dimensions.

### 3.1 Top rectangle projective weight

For a finite joint test `Phi`, define `R_top(Phi)` to be the infimum of

```text
C=sum_(a=1)^J |c_a|                                    (3.8)
```

over decompositions

```text
Phi=H_<r+sum_(a=1)^J c_a product_(i=1)^r f_(i,a),
|f_(i,a)|<=1,                                          (3.9)
```

where `H_<r` is a finite sum of functions each depending on a proper role
set.  Every finite table has such a decomposition, but `C` can grow with
the alphabet and block length.

Since `sigma_N` annihilates `H_<r`,

```text
|E_lambda Phi-E_pi Phi|
 <=beta_N^infty R_top(Phi).                            (3.10)
```

Consequently a classifier of gap `g>0` and rectangle weight `C<infinity`
contains fixed local functions with

```text
|int product_i f_i d(lambda_N-pi_N)|>=g/C.             (3.11)
```

This is the exact positive rectangle-distillation theorem.  It produces a
full `r`-role coefficient, already allowed at a least failed order.  It
does not delete a role.

### 3.2 Communication-complexity form

A deterministic number-in-hand protocol using at most `c` bits partitions
the input space into at most `2^c` transcript rectangles.  Its accepting
set is a disjoint union of at most `2^c` such rectangles.  Therefore

```text
|P_lambda(accept)-P_pi(accept)|<=2^c disc_N.            (3.12)
```

The same bound holds for randomized protocols by conditioning on all
coins and averaging.  If both testing errors are at most `epsilon<1/2`,
then

```text
c>=log_2((1-2epsilon)/disc_N).                          (3.13)
```

Thus hard centralized likelihood tests may coexist with diverging
communication cost and vanishing rectangle discrepancy.

### 3.3 The sharp dimension-dependent extraction

There is a useful finite bound, but it pays the local alphabet size.  Let
`L` and `P=product_i p_i` be laws on `product_i A_i`, let every proper
marginal agree, and put

```text
delta=d_TV(L,P),                 M_i=|A_i|.             (3.14)
```

After permuting roles, there are centered `f_i:A_i->[-1,1]` such that

```text
|E_L product_i f_i|>=delta/product_(i=1)^(r-1)M_i.     (3.15)
```

To prove this, write `d=L-P`.  Since `sum|d|=2delta`, one last-role slice
`(a_1,...,a_(r-1),*)` has `l1` mass at least

```text
2delta/product_(i<r)M_i.                              (3.16)
```

For `i<r` take `f_i=1_(a_i)-p_i(a_i)` and take

```text
f_r=(sgn d(a_1,...,a_(r-1),*)
                  -E_(p_r)sgn d(a_1,...,a_(r-1),*))/2. (3.17)
```

All expansion terms missing a role vanish against `d`; the surviving term
is half the slice `l1` mass.  This proves (3.15).

For a zero-entropy finite-alphabet process, let the one-role `N`-block
entropy be `H_N=o(N)`.  Choose `epsilon_N->0` with

```text
H_N/(epsilon_N N)->0.                                  (3.18)
```

The information cutoff retains probability at least `1-epsilon_N` on at
most

```text
M_N<=exp(H_N/epsilon_N)=exp(o(N))                       (3.19)
```

block names.  Coordinatewise compression to these names plus one overflow
symbol keeps total variation at least

```text
delta_N-r epsilon_N->1-a,
delta_N=d_TV(lambda_N,pi_N).                           (3.20)
```

On the normalized graph-origin track the right side is one.

Applying (3.15) gives moving centered block functions with

```text
|E_lambda product_i f_(i,N)|
 >=(delta_N-r epsilon_N)M_N^(-(r-1))=exp(-o(N)).        (3.21)
```

The last equality uses the fixed positive constant `1-a` on the original
source; after countable-Cartesian normalization that constant is one.

This is the canonical bounded support-count extraction.  It does not give
a positive limiting coefficient, fixed observables, or a lower-order word.
Section 6.2 gives hard subexponential codes for which even the normalized
Hilbert and bounded injective norms tend to zero.

---

## 4. Exact impossibility of a static lower-order extraction

Let `V_<r` be the algebraic sum of integrable functions depending on
proper role sets.  From (1.3),

```text
int H d lambda=int H d pi                  (H in V_<r). (4.1)
```

### Proposition 4.1 (quantified arity barrier)

If `0<=Phi<=1` and

```text
g=|int Phi d lambda-int Phi d pi|,                     (4.2)
```

then for every `H in V_<r`,

```text
||Phi-H||_(L1(lambda))+||Phi-H||_(L1(pi))>=g,           (4.3)

||Phi-H||_(L1((lambda+pi)/2))>=g/2.                    (4.4)
```

#### Proof

Subtract (4.1) from (4.2) and use the triangle inequality under the two
measures.  QED.

The same obstruction survives arbitrary separate deterministic maps or
Markov kernels `K_i` on the roles:

```text
((tensor_i K_i)_*lambda)_I
 =tensor_(i in I)(K_i)_*mu                 (I proper). (4.5)
```

Thus local thresholding, local randomization, rolewise coding, and any
fixed tensor power cannot create a nonproduct proper marginal.  Static
grouping into `I|I^c` can create a dependent two-block law, but the first
block is a joint function of `|I|` roles.  At finite graph stage it is a
moving multi-time observable, not one fixed observable of a product
system.

---

## 5. Noisy parity: likelihood hardens, rectangles do not

For fair signs on `r` roles and `0<|rho|<1`, let one sample have density

```text
l_rho(x_1,...,x_r)=1+rho product_i x_i                  (5.1)
```

relative to fair product measure.  For `k` iid samples,

```text
L_k=product_(j=1)^k(1+rho H_j),
H_j=product_i x_(i,j).                                  (5.2)
```

All proper role marginals are product.  Walsh expansion gives, for
centered local functions on the full `k`-sample blocks,

```text
E product_i F_i
 =sum_(emptyset!=S subset [k])rho^|S| product_i Fhat_i(S). (5.3)
```

Generalized Holder and Parseval imply

```text
|E product_i F_i|<=|rho| product_i||F_i||_2.           (5.4)
```

Common one-coordinate dictators attain equality.  Hence, for every `k`,

```text
beta_k^2=beta_k^infinity=|rho|,
disc_k=|rho|/2^r.                                      (5.5)
```

On the other hand, under the joining the `H_j` are iid signs of mean
`rho`, while under product they are fair.  The test

```text
{k^(-1)sum_j H_j>=rho/2}                               (5.6)
```

has each error at most

```text
exp(-k rho^2/8),                                       (5.7)
```

and

```text
D(lambda_rho^k||pi^k)
 =k d(rho),
d(rho)=((1+rho)/2)log(1+rho)+((1-rho)/2)log(1-rho).    (5.8)
```

The exact likelihood defect has Hilbert projective tensor norm

```text
||L_k-1||_pi=(1+|rho|)^k-1,                            (5.9)
```

whereas its injective norm is `|rho|`.  Central hardening aggregates an
expanding catalogue of full-role Fourier rectangles; it does not amplify
one rolewise rectangle.

The triangular choice

```text
rho_k->0,                 k rho_k^2->infinity           (5.10)
```

has testing error tending to zero while

```text
beta_k^infinity=|rho_k|->0.                            (5.11)
```

For fixed `rho`, the coordinatewise construction on `Z` is an iid,
ergodic, mixing invariant joining of `r` fair Bernoulli processes.  It is
singular to process product by the law of large numbers, all proper
process marginals are product, and (5.5) persists for arbitrary measurable
trajectory functions by cylinder approximation.  It is not an
off-diagonal cluster of the all-orders-mixing Bernoulli marginal.

---

## 6. Hard quasirandom multiplication: a sharper invariant stress

For a finite group `G`, let

```text
D(G)=min{dim rho:rho a nontrivial complex irreducible representation of G}.
                                                               (6.1)
```

Call `G` `D`-quasirandom when `D(G)>=D`.  Let
`X_1,...,X_(r-1)` be independent uniform elements of `G` and put

```text
X_r=X_1 X_2 ... X_(r-1).                                (6.2)
```

Denote this law by `Lambda_G` and uniform product by `Pi_G`.

### Proposition 6.1 (hard test and small rolewise norm)

Every proper marginal of `Lambda_G` is uniform product, and

```text
d Lambda_G/d Pi_G=|G| 1_S,
S={x_r=x_1...x_(r-1)},                                 (6.3)

d_TV(Lambda_G,Pi_G)=1-|G|^(-1),                        (6.4)
D(Lambda_G||Pi_G)=log|G|.                              (6.5)
```

For arbitrary centered complex functions `f_i` on `G`,

```text
|E_(Lambda_G) product_i f_i(X_i)|
 <=D(G)^(-1/2) product_i||f_i||_2.                     (6.6)
```

The same bound holds when every role holds a block in `G^k`, with a
constant independent of `k`.  Consequently

```text
beta_k^2<=D(G)^(-1/2),
beta_k^infinity<=D(G)^(-1/2),
disc_k<=2^(-r)D(G)^(-1/2).                             (6.7)
```

#### Proof

If `X_r` is omitted, the retained inputs are independent.  If an input
`X_j` is omitted but `X_r` is retained, then conditional on all retained
inputs the map

```text
X_j |-> A X_j B                                        (6.8)
```

is a Haar-preserving bijection of `G`; hence `X_r` is a fresh uniform
variable independent of the retained inputs.  This proves every proper
marginal claim.  Equations (6.3)--(6.5) are immediate from the support,
which has `|G|^(r-1)` points.

For normalized convolution

```text
(f*g)(z)=E_x f(x)g(x^(-1)z),                            (6.9)
```

Schur orthogonality and Plancherel give, when `E f=0`,

```text
||f*g||_2<=D(G)^(-1/2)||f||_2||g||_2.                 (6.10)
```

Indeed every nontrivial Fourier block has dimension at least `D(G)`, and

```text
||fhat(rho)||_op<=||f||_2/sqrt(dim rho).               (6.11)
```

Apply (6.10) to the first two factors, ordinary normalized Young
contraction to the remaining input factors, and Cauchy--Schwarz against
`f_r`.  This proves (6.6).  Irreducible representations of `G^k` are
tensor products of irreducibles of `G`, so

```text
D(G^k)=D(G),                                           (6.12)
```

and the block assertion follows.  Centering arbitrary bounded functions
does not increase their `L2` norms, while the signed defect ignores every
proper-role term.  Equations (3.4) and (3.7) now give (6.7).  QED.

For the exact support classifier on a `k`-block,

```text
Lambda_G^k(S^k)=1,             Pi_G^k(S^k)=|G|^(-k).   (6.13)
```

Thus (3.13) forces every randomized rectangle protocol with these two
errors and communication `c` to obey

```text
c>=log_2((1-|G|^(-k)) 2^r sqrt(D(G))).                 (6.14)
```

Likewise every rectangle decomposition of the classifier has top weight

```text
R_top(1_(S^k))>=(1-|G|^(-k))sqrt(D(G)).                (6.15)
```

Sequences of finite quasirandom groups with `D(G)->infinity` exist; the
alternating groups are a standard example; see Gowers,
[Quasirandom groups](https://arxiv.org/abs/0710.3877).  The normalized
convolution estimate is also the functional form of the main bound in
Babai--Nikolov--Pyber,
[Product Growth and Mixing in Finite Groups](https://people.cs.uchicago.edu/~laci/papers/bnp-soda08.pdf),
although (6.10)--(6.11) give the complete proof needed here.  Thus even a
hard deterministic coalition relation need not contain a uniformly visible
scalar rectangle.

### 6.1 Invariant compact-group/Bernoulli realization

On the compact group `G^Z` with Haar product measure, let `S` be the
bilateral shift.  Draw independent Haar trajectories
`X_1,...,X_(r-1)` and define (6.2) pointwise at every time.  Then:

```text
Lambda_G^Z is S^r-invariant, ergodic, and mixing;
every proper process marginal is product;
Lambda_G^Z perpendicular (Haar^Z)^r;
sup over all trajectory local functions <=D(G)^(-1/2). (6.16)
```

The first line follows because the joining is isomorphic to the product of
`r-1` Bernoulli shifts.  Singularity follows from the invariant event that
(6.2) holds at every time; its product probability is zero.  The last line
follows from (6.7) on cylinders and `L2` approximation.

Across the coalition cut `(X_1,...,X_(r-1))|X_r`, maximal correlation is
one: the coalition can multiply its inputs and recover `X_r`.  This does
not contradict (6.7), which permits only one separate scalar function per
original role.  In a graph row the coalition multiplier is a function of
`r-1` moving time packets, not a fixed one-time observable.

If `G` is abelian, a nontrivial character gives

```text
product_(i<r)chi(X_i) conjugate(chi(X_r))=1,            (6.17)
```

so the full-role Hilbert injective norm is one.  This is still only a top
coefficient; every proper marginal is product.  Compact-group examples
therefore range from character-visible hard parity to arbitrarily
quasirandom hard multiplication, and neither endpoint supplies a
two-point graph descent.

### 6.2 Zero-entropy-scale subexponential codes

Choose finite groups `G_j` with

```text
D(G_j)->infinity                                      (6.18)
```

and choose physical block lengths `N_j` so that

```text
log|G_j|=o(N_j).                                      (6.19)
```

Injectively encode each group element as a word of length `N_j`, and use
the hard law (6.2) on the codewords.  Then exactly

```text
H(one role)=log|G_j|=o(N_j),
H(joint)=(r-1)log|G_j|=o(N_j),                         (6.20)

d_TV=1-|G_j|^(-1)->1,
beta_j^infinity<=D(G_j)^(-1/2)->0.                    (6.21)
```

This is a finite-block, subexponential-code stress.  It is not asserted to
be a compatible sequence of overlapping blocks of one zero-entropy mixing
process.  It proves that entropy/support size plus singularity cannot be
the missing compactness theorem; any use of stationary overlap must be
stated separately.

### 6.3 Stationary zero-entropy compact stress, with its exact defect

For completeness, stationarity and zero entropy can be imposed together if
mixing/ergodicity of the diagonal joining is dropped.  Let `K=Z_3` be the
3-adic integers with Haar law `m` and odometer `R x=x+1`.  Choose 3-adic
units `a_1,...,a_(r-1)` with

```text
sum_(i<r)a_i=1.                                        (6.22)
```

Let `X_1,...,X_(r-1)` be independent Haar variables, let `N` have the
3-adic iid digit law `kappa` for a nonuniform full-support vector
`p=(p_0,p_1,p_2)`, and put

```text
X_r=sum_(i<r)a_iX_i+N.                                 (6.23)
```

Omitting an input convolves (6.23) with Haar through a unit coefficient;
therefore every proper marginal is product.  Equation (6.22) makes the law
invariant under the common odometer step.  The coordinate change extracting

```text
N=X_r-sum_(i<r)a_iX_i                                  (6.24)
```

sends the joining to `m^(r-1) tensor kappa` and product to
`m^(r-1) tensor m`.  The digit strong law gives `kappa perpendicular m`,
so the two invariant laws are singular.  Fourier expansion gives the exact
rolewise Hilbert norm

```text
beta^2=sup_(gamma!=1)|kappahat(gamma)|
      =|p_0+p_1 omega+p_2 omega^2| in (0,1),
omega=exp(2 pi i/3).                                   (6.25)
```

This compact joining has zero entropy and exact overlap consistency, but
the noise coordinate (6.24) is invariant; hence the diagonal joining is
not ergodic or mixing.  It is a stress for entropy/stationarity-only
claims, not for a least-order cluster of one mixing transformation.

---

## 7. What the off-diagonal tag adds, and what it does not

The noisy-parity and multiplication process joinings satisfy all of the
following:

```text
invariance;
ergodicity and even mixing of the diagonal joining action;
all proper process marginals product;
joint-versus-product singularity;
finite-block likelihood hardening;
arbitrary signed local-function norm bounds.           (7.1)
```

They do not satisfy graph provenance.  Their one-role marginal is a
Bernoulli shift, hence mixes of all orders.  For every arbitrary signed row
with pairwise differences tending to infinity,

```text
(S^(n_1(m)),...,S^(n_r(m)))_*nu ->nu^r.                (7.2)
```

For cylinders this is eventual disjointness of shifted coordinate
supports; the general statement follows by uniform cylinder approximation.
Common translation, negative times, and changing order cause no issue.
Thus neither invariant stress can be a nonproduct graph cluster.

Conversely, graph provenance gives (2.18)--(2.20) for each one fixed
likelihood test.  It gives no bounded decomposition of that test into
proper subrows, no simultaneous law for an unbounded network of translated
bad rows, and no uniform mixing modulus for block functions whose width
grows with `N`.  Those are precisely the operations required to turn a
central classifier into a forbidden coefficient.

---

## 8. The valid narrower replacement: a bounded role-deleting compiler

The next statement isolates a sufficient mechanism without hiding a
moving-observable step.

### Theorem 8.1 (quantified rectangle-to-lower-order descent)

Assume `T` mixes through order `r-1`, (0.1)--(0.2), and fix one finite
block level `N`.  Let `Phi_N` have a decomposition

```text
Phi_N=H_<r+sum_(a=1)^J c_a product_(i=1)^r f_(i,a),
|f_(i,a)|<=1,                                          (8.1)
```

where all functions are fixed `C_N`-measurable local observables.  Center
the `f_(i,a)`; proper marginal cancellation changes only `H_<r`.  Put

```text
b_a=lim_m int product_i f_(i,a)(T^(n_i(m))x)dmu,
g=int Phi_N d lambda-int Phi_N d pi
  =sum_a c_a b_a.                                      (8.2)
```

For every `a`, suppose there is a finite lower-order orbit polynomial

```text
Q_(a,m)=sum_(v=1)^(V_a) d_(a,v)
          product_(j=1)^(s_(a,v))
             g_(a,v,j)(T^(q_(a,v,j)(m))x),             (8.3)
```

such that:

```text
1<=s_(a,v)<=r-1;                                      (8.4)

g_(a,v,j) are fixed bounded observables;               (8.5)

min_(j!=k)|q_(a,v,j)(m)-q_(a,v,k)(m)|->infinity        (8.6)
for each v, with arbitrary signed q's;

limsup_m ||product_i f_(i,a)oT^(n_i(m))-Q_(a,m)||_1
 <=eta_a;                                              (8.7)

sum_v d_(a,v) product_j int g_(a,v,j)dmu=0.            (8.8)
```

Then

```text
|b_a|<=eta_a,
|g|<=sum_a |c_a|eta_a.                                (8.9)
```

In particular, if

```text
sum_a |c_a|eta_a<|g|,                                 (8.10)
```

the proposed compiler cannot exist.  Conversely, proving (8.7)--(8.8)
with the strict reverse of (8.10) for a hardened test gives an immediate
order-descent contradiction.  For `s_(a,v)<=2`, only twofold mixing is
used and the output is a literal two-point coefficient.

#### Proof

For each fixed `a,v`, order-`s_(a,v)` mixing along (8.6) gives

```text
int product_j g_(a,v,j)oT^(q_(a,v,j)(m))dmu
 ->product_j int g_(a,v,j)dmu.                         (8.11)
```

This is valid for signed rows: pass to one of finitely many ordering
subsequences, subtract a common time, and use the adjacent gaps; failure on
the full sequence would fail on one such subsequence.  Equations
(8.3),(8.8),(8.11) give `int Q_(a,m)->0`.  Taking expectations in (8.7)
therefore gives `|b_a|<=eta_a`.  Sum with (8.2).  QED.

### Corollary 8.2 (one extracted rectangle)

If a likelihood classifier has gap `g>0` and top rectangle weight
`C=sum_a|c_a|`, then some fixed rectangle has

```text
|b_a|>=g/C.                                            (8.12)
```

A compiler for that rectangle with calibrated lower-order limit zero and
`L1` error `<g/C` is impossible; equivalently, if graph geometry forces
such a compiler, order descent follows.

The theorem cleanly separates the two necessary inputs:

```text
likelihood/communication input:
    control C and extract a fixed full-role rectangle;

off-diagonal geometric input:
    prove a role-deleting identity (8.7) with small weighted error. (8.13)
```

The first input alone never gives the second.  Noisy parity keeps one soft
top direction under every tensor power.  Quasirandom multiplication forces
`C>=sqrt(D)(1-o(1))` even for a hard classifier.  Subexponential codes let
`D->infinity` while every entropy rate vanishes.  Qualitative mixing gives
no rate with which to pay the growing rectangle weight.

---

## 9. Compact-channel boundary

There is one genuine compactness replacement, but singular likelihood does
not provide it.  Across the cut `0|{1,...,r-1}`, let

```text
C:L2(mu^(r-1))->L2(mu),
CF=E_lambda(F(X_1,...,X_(r-1))|X_0).                   (9.1)
```

Invariance makes `C` an intertwiner between `T^(r-1)` and `T`.  If `T` is
weakly mixing and the restriction of `C` to centered spaces is compact,
then it is zero.  Indeed `C^*C` is a compact positive operator commuting
with the weakly mixing product Koopman representation.  A nonzero
eigenvalue would give a nontrivial finite-dimensional invariant subspace.
Therefore

```text
C compact on centered spaces =>lambda=mu^r.            (9.2)
```

Every nonproduct invariant proper-product joining has a noncompact top
channel.  Finite-block likelihood matrices may converge strongly to it,
but not in the operator-norm/finite-rank fashion needed for a fixed compact
extractor.  The iid noisy-parity and multiplication stresses make this
noncompactness explicit.

---

## 10. Exact frontier

What is proved:

```text
general nonproduct graph cluster
 =>lambda=a pi+(1-a)eta with singular invariant proper-product eta
   on the original source, with graph gap 1-a;

the same signed row on the countable Cartesian power
 =>Delta_m^(tensor N)->lambda^(tensor N) cylinderwise
 =>an unweighted singular proper-product graph cluster, while preserving
   all lower mixing orders and zero entropy
 =>full likelihood hardening, graph gap and finite-block TV tending to 1,
   and D(lambda_N||pi_N)->infinity
 =>pure top finite likelihood tensors
 =>a fixed r-role rectangle only after paying its projective weight;

on the original source, ergodic lambda!=pi is the special case a=0;

zero entropy + one translated graph block with legal N-then-m order
 =>projective weight exp(o(N)) and full-role discrepancy exp(-o(N)),
   with full classifier gap on the normalized source.               (10.1)
```

What is false:

```text
asymptotically perfect joint test
 =>uniform positive rectangle discrepancy;

zero entropy or exp(o(N)) support
 =>uniform positive rectangle discrepancy;

invariance + ergodicity + proper-product marginals
 =>a lower-order or two-point statistic;

hard deterministic coalition relation
 =>a hard scalar rolewise rectangle.                  (10.2)
```

What remains a theorem-strength graph-origin statement:

```text
one genuine least-order off-diagonal cluster, even after the
countable-Cartesian singular normalization,
 =>a bounded-weight rectangle catalogue plus a uniformly accurate
   role-deleting orbit compiler as in (8.7)--(8.10).   (10.3)
```

No general rectangle, entropy, likelihood, or tensorization argument proves
(10.3).  Any future positive use of this branch must exhibit the compiler
and retain its fixed-observable and arbitrary-signed-row quantifiers.

The finite checks in `verify_r609_likelihood_rectangles.py` verify the
noisy-parity likelihood/norm formulas, exact proper marginals and likelihood
for the `A_5` multiplication law, the `A_5` character-dimension ledger, and
a deterministic numerical audit of the normalized convolution bound.  They
also check the graph-source intertwining/recovery identities and the exact
`M^(r-1)` fiber rectangle expansion used in Theorem 2.2.
