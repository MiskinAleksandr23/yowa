# R-556: planted hypermatching decoding and the address-split boundary

## 0. Scope and outcome

Let `r=s+1>=3` and let

```text
lambda(dx,dy)=nu_0(dx) kappa_x(dy),       y=(y_1,...,y_s),       (0.1)
```

be a nonproduct finite-factor law whose every proper coordinate marginal
is product.  The purpose of this note is to test a specific proposed
repair of the common-address loss: hide the matching among many coherent
complete arms, recover it globally from their contents, and then use the
recovered address structure to pass positively to the `N^s` rolewise
rematched tuples.

The statistical part is real, but it does not produce the proposed
address split.

1. There are three different planted experiments.  They must not be
   interchanged:

   ```text
   Cartesian:       N independent copies of lambda;
   one-anchor star: one x and N iid kappa_x-arms;
   replicated:      N independent x_b, each with K iid kappa_(x_b)-arms.
                                                                  (0.2)
   ```

   Their likelihoods are respectively an edge product, one global latent
   mixture, and a product of edgewise latent mixtures.  A fourth object,
   an iterated literal R-425 grid, is an interleaved ordered-limit object
   and is not any of the three merely by reblocking its cells.

2. For a uniform hidden perfect hypermatching `H`, every experiment has an
   exact posterior

   ```text
   P(H|z)=p_H(z)/sum_G p_G(z),                         (0.3)
   ```

   an exact MAP success formula, and the information identity

   ```text
   E_H D(P_H||Q)=I(H;Z)+D(Pbar||Q).                   (0.4)
   ```

   Exact chi-square formulas are given below, including a component/orbit
   formula for hard/noisy XOR.

3. A single remote Cartesian layer carries **zero** matching information:
   deleting the anchors turns every complete remote arm into product law.
   A fixed finite full Cartesian observation or a fixed finite one-anchor
   star carries only `O(N)` information, while a matching contains
   `Theta(N log N)` nats.  Fano therefore forbids exact recovery.

4. Persistent replicas change the answer.  In hard/noisy XOR, `K=O(log N)`
   recovers the unlabelled `s`-partite matching with probability tending to
   one.  More generally a bounded top score with
   `ess inf |q(X)|>0` gives the same logarithmic decoder.  Mere nonzero
   response does not imply this uniform separation: anchors for which
   `kappa_x` is product are informationless and can leave a factorial
   unresolved submatching.

5. Even exact recovery gives only a **relative content matching**.  The
   assignment of its `N` edges to `N` labelled anchors is uniform over an
   `N!` fiber from remote data.  With repeated/identical channel classes,
   the residual ambiguity is `product_t n_t!`.  This is the exact
   content-versus-address distinction.

6. The posterior Gibbs update `H -> H'|Z` is a genuine state-preserving
   Markov kernel on the enlarged finite experiment.  It changes only the
   hidden label.  Simultaneously relabelling `(H,Z)` is also lawful and
   preserves coherent arms.  Relabelling the roles independently while
   holding `H` fixed destroys the likelihood and is not state preserving.
   Thus every lawful symmetry either leaves the data untouched or carries
   the matching along with it.

7. On the bounded first-layer statistic

   ```text
   B_H=N^(-1/2)sum_(e in H) product_i f_i(Z_(i,e_i)),
   D_N=product_i[N^(-1/2)sum_a f_i(Z_(i,a))],         (0.5)
   ```

   every positive unital map satisfying `PB_H=cD_N` obeys

   ```text
   |c|<=N^((1-s)/2).                                  (0.6)
   ```

   The independent permutation selector attains (0.6) on the product
   layer.  Posterior recovery, an oracle revealing `H`, asymmetric finite
   alphabets, hard XOR, and identical address channels do not improve it.
   For `N=r^d`, its logarithm is exactly
   `-(r-2)d log r/2`, the old per-arity exponential address loss.

8. The finite stars in (0.2) have ordinary one-`T` provenance for every
   fixed size: form rows successively, freeze each finite star, and then
   use twofold mixing to translate finitely many stars apart.  The hidden
   permutations, posterior randomization, and selector are external finite
   kernels.  Their mixtures are not thereby unweighted graph joinings of
   `T`.  No decoder below is transferred to an interleaved R-425 hierarchy.

The strongest positive conclusion is therefore exact matching recovery in
the persistent experiment.  It restores coherence which was deliberately
hidden; it does not create a lawful operation that splits one coherent
physical address into independently chosen role addresses.

R-472 already proved the persistent hard/noisy-parity decoder and its
bounded positive ceiling.  The new content here is the master posterior
and chi-square calculus, the exact separation of all three experiments,
the one-anchor orbit formula, the general/asymmetric finite-factor audit,
and the kernel-by-kernel provenance classification.  In particular this
report does not rebrand R-472's external hiding experiment as a new
physical symmetry.

---

## 1. Finite top density and the three experiments

All statistical calculations can be made on a finite factor.  Write

```text
nu=nu_1 tensor ... tensor nu_s,
k_x(y)=d kappa_x/dnu(y),
L(x,y)=k_x(y)=d lambda/d(nu_0 tensor nu)(x,y).         (1.1)
```

Proper productness gives, on one common conull set,

```text
int k_x(y) dnu_(I^c)(y_(I^c))=1
                         for every proper I subsetneq [s],
int k_x(y)dnu_0(x)=1.                                 (1.2)
```

Thus `L-1` and `k_x-1` live in the full Hoeffding sector.  Choose bounded
centered scores `f_i` such that

```text
F(y)=product_(i=1)^s f_i(y_i),
q(x)=int F(y)k_x(y)dnu(y),
||q||_2>0.                                            (1.3)
```

### 1.1 Hypermatching notation

Let `H_(N,m)` be the set of `m`-partite perfect hypermatchings on `m`
labelled copies of `[N]`.  Gauge the first role to the identity.  Then

```text
|H_(N,m)|=(N!)^(m-1),                                 (1.4)
```

and a matching is represented by permutations
`(id,pi_2,...,pi_m)` with edges

```text
e_b=(b,pi_2(b),...,pi_m(b)),       1<=b<=N.           (1.5)
```

The remote-only experiments use `m=s`.  If `N` separately labelled
anchors are retained as a zeroth part, the full matching has `m=r` and
cardinality `(N!)^s`.

### 1.2 Cartesian full copies

Take `N` iid copies of `lambda`, retain the labelled anchor array, and hide
the remote role arrays by permutations.  Relative to

```text
Q_C=product_(a=1)^N product_(i=0)^s nu_i(dz_(i,a)),
```

the likelihood is

```text
p_H^C(z)=product_(e in H)L(z_e),       H in H_(N,r).   (1.6)
```

If the anchors are deleted before hiding, every remote complete arm has
law `nu`, the `N` arms are independent, and

```text
p_H^(C,remote)=1.                                     (1.7)
```

Thus a one-layer remote Cartesian experiment contains exactly zero
matching information.

### 1.3 One-anchor conditional star

Take one anchor and `N` conditionally iid complete arms:

```text
Lambda_N(dx,dy^1,...,dy^N)
 =nu_0(dx) product_(b=1)^N kappa_x(dy^b).             (1.8)
```

After hiding the matching among the remote role arrays, its likelihood
conditional on an observed `x` is

```text
p_(H,x)^S(z)=product_(e in H)k_x(z_e).                (1.9)
```

If the one common anchor is hidden, the likelihood is the **single global
mixture**

```text
p_H^S(z)=int product_(e in H)k_x(z_e)dnu_0(x).        (1.10)
```

It does not factor over matching edges.  Although every individual remote
arm is product after `x` is integrated, the `N` arms share the same latent
kernel class, so (1.10) can contain cross-arm matching information.

### 1.4 Independent anchors with persistent replicas

Take `N` independent anchors and `K` conditionally iid arms over each:

```text
Gamma_(N,K)
 =product_(b=1)^N[nu_0(dx_b) product_(k=1)^K kappa_(x_b)(dy^(b,k))].
                                                               (1.11)
```

Use the same hidden role permutations in all `K` replicas.  Define the
one-edge replicated density

```text
L_K((z_i^k)_(i,k))
 =int product_(k=1)^K k_x(z_1^k,...,z_s^k)dnu_0(x).  (1.12)
```

Relative to the all-product remote array, the likelihood is the **product
of edgewise mixtures**

```text
p_H^R(z)=product_(e in H)L_K(z_e^1,...,z_e^K),
                                      H in H_(N,s).   (1.13)
```

Equation (1.2) gives

```text
L_1=1.                                                (1.14)
```

This recovers (1.7).  Matching information in (1.13) is entirely a
cross-replica effect from persistence of one latent anchor on each edge.

The transpose between (1.10) and (1.13) matters: (1.10) has one latent
variable shared by `N` edges, while (1.13) has `N` independent latent
variables, each shared by `K` replicas.

---

## 2. Posterior, Bayes risk, information, and chi-square: a master ledger

Let `mathcal H` be any finite matching space with uniform prior, let `Q`
be a reference law, and let `p_H=dP_H/dQ`.  Put

```text
pbar=|mathcal H|^(-1)sum_H p_H.                       (2.1)
```

### Proposition 2.1 (exact Bayesian formulas)

One has

```text
P(H=h|Z=z)=p_h(z)/sum_Gp_G(z),                        (2.2)

Succ_MAP
 =|mathcal H|^(-1)int max_H p_H(z)dQ(z),              (2.3)

I(H;Z)
 =|mathcal H|^(-1)sum_H int p_H log(p_H/pbar)dQ,      (2.4)

|mathcal H|^(-1)sum_H D(P_H||Q)
 =I(H;Z)+D(Pbar||Q),                                  (2.5)

1+chi^2(Pbar||Q)
 =|mathcal H|^(-2)sum_(H,G)int p_Hp_GdQ.              (2.6)
```

These remain true with zero likelihoods, using the usual conventions.

#### Proof

Equation (2.2) is Bayes' formula.  Integrating its largest posterior mass
under `Pbar` gives (2.3).  Expanding the definitions gives (2.4)--(2.6);
(2.5) is the relative-entropy chain rule.  QED.

If `H` is uniform, Fano gives

```text
P(Hhat!=H)>=1-[I(H;Z)+log 2]/log|mathcal H|.          (2.7)
```

### 2.1 Information in the three experiments

Put

```text
d_lambda=D(lambda||nu_0 tensor nu),
a=integral D(kappa_x||nu)dnu_0(x),
d_K=D(L_K nu^(tensor K)||nu^(tensor K)).              (2.8)
```

The Cartesian, one-anchor, and replicated experiments satisfy

```text
I(H;Z_C)<=N d_lambda,                                 (2.9)

I(H;Z_S,X)<=N a,                                     (2.10)

I(H;Z_R)<=N d_K<=NK a.                               (2.11)
```

The last divergence has the exact latent-information decomposition

```text
d_K=K a-I(X;Y^1,...,Y^K).                            (2.12)
```

Indeed, compute the divergence of the joint law of `(X,Y^1,...,Y^K)`
from `nu_0 tensor nu^(tensor K)` in two ways.  In particular

```text
max(0,Ka-H(X))<=d_K<=Ka                              (2.13)
```

when the finite anchor entropy is used.

Since

```text
log|H_(N,m)|=(m-1)log(N!)=(m-1+o(1))Nlog N,          (2.14)
```

(2.7)--(2.11) imply:

* fixed finite Cartesian observations cannot recover the full matching;
* a fixed finite one-anchor star cannot recover it;
* persistent replication requires `K a=Omega(log N)`.

This is an exact information distinction.  A one-anchor star may reveal a
global kernel class or many matching constraints, but that is only `O(N)`
information at fixed channel strength.

### 2.2 General chi-square formulas

For the edge-product experiments (1.6) and (1.13),

```text
1+chi^2(P_H^C||Q_C)
 =[integral L^2d(nu_0 tensor nu)]^N,                 (2.15)

1+chi^2(P_H^R||Q_R)
 =[integral L_K^2dnu^(tensor K)]^N.                  (2.16)
```

For two matchings `H,G`, their union is a finite incidence hypergraph in
which every vertex has degree two, counting a common edge twice.  If
`mathcal C(H,G)` is its component set, then

```text
int p_Hp_GdQ=product_(C in mathcal C) Z_C,            (2.17)
```

where `Z_C` is the finite partition function obtained by integrating the
product of the edge likelihoods in that component.  Thus (2.6) is an exact
finite component expansion for every finite alphabet; no independence of
overlapping candidate edges is assumed.

For the one-anchor experiment,

```text
1+chi^2(P_H^S||Q_S)
 =int int [int k_x(y)k_(x')(y)dnu(y)]^N
                         dnu_0(x)dnu_0(x').           (2.18)
```

Equations (2.15)--(2.18) are useful warnings.  A fixed-H chi-square can be
exponential while exact recovery among `exp[Theta(NlogN)]` matchings is
still information-theoretically impossible.

---

## 3. Exact hard/noisy XOR experiment

Let all variables be fair signs and put

```text
lambda_rho(x,y)=2^(-r)[1+rho x product_i y_i],
0<|rho|<=1.                                           (3.1)
```

For a candidate remote edge `e`, define its replica fingerprint

```text
C_(e,k)=product_(i=1)^s Z_(i,e_i,k).                 (3.2)
```

### 3.0 Cartesian XOR baseline

If the labelled anchor array is retained, put
`C_e=product_(i=0)^sZ_(i,e_i)`.  The full Cartesian likelihood and
posterior weight are

```text
p_H^C=product_(e in H)(1+rho C_e).                   (3.2a)
```

For two matchings whose union components have `ell_O` edges from each
matching,

```text
int p_H^Cp_G^CdQ_C=product_O(1+rho^(2ell_O)),
1+chi^2(P_H^C||Q_C)=(1+rho^2)^N.                    (3.2b)
```

Indeed, sign integration forces the likelihood expansion to select either
all or none of the edge occurrences in each component.  Its information is
at most `N d_rho`.  If the anchors are deleted, (3.2a) integrates to one
edge by edge and every one of these matching quantities becomes zero, as
in (1.7).

### 3.1 Replicated likelihood and posterior

The edge likelihood in (1.12) is

```text
L_(rho,K)(c_1,...,c_K)
 =1/2 product_k(1+rho c_k)+1/2 product_k(1-rho c_k)
 =sum_(A subset [K], |A| even)rho^|A| product_(k in A)c_k.      (3.3)
```

Therefore

```text
P(H|Z)
 = product_(e in H)L_(rho,K)(C_e)
   /sum_G product_(e in G)L_(rho,K)(C_e).             (3.4)
```

At `rho=1`, an edge likelihood is `2^(K-1)` when its fingerprint is
constant and zero otherwise.  Hence the hard posterior is **uniform over
all hypermatchings whose edge fingerprints are constant**.  If `A(Z)` is
their number,

```text
max_H P(H|Z)=1/A(Z),
Succ_MAP=E[1/A(Z)].                                   (3.5)
```

This is the exact posterior statement behind the union-bound decoder.

### 3.2 Relative entropy and Fano

Put

```text
d_rho=log 2-h((1+rho)/2),                             (3.6)
```

with natural logarithms.  If `X` is the latent edge sign and `C^K` its
fingerprint, then

```text
D_K:=D(L_(rho,K)U_K||U_K)
 =K d_rho-I(X;C^K),                                  (3.7)

max(0,Kd_rho-log2)<=D_K<=Kd_rho.                     (3.8)
```

For hard XOR,

```text
D_K=(K-1)log2.                                       (3.9)
```

Consequently

```text
I(H;Z)<=N D_K,                                       (3.10)

P(Hhat!=H)
 >=1-[ND_K+log2]/[(s-1)log(N!)].                     (3.11)
```

In particular `Kd_rho=o(log N)` forces recovery error to one.

### 3.3 Exact chi-square orbit formula

Define

```text
J_(m,K)(rho)
 =1/2[(1+rho^m)^K+(1-rho^m)^K].                     (3.12)
```

For a fixed matching,

```text
1+chi^2(P_H^R||Q_R)
 =J_(2,K)(rho)^N.                                    (3.13)
```

For a pair `H,G`, gauge `H` to the identity.  The components of `H union G`
correspond to the orbits `O` of the group generated by the `s-1` relative
permutations of `G`; a size-`ell` orbit contains `2ell` edge occurrences.
Then

```text
int p_H^Rp_G^RdQ_R
 =product_O J_(2|O|,K)(rho),                         (3.14)

1+chi^2(Pbar_R||Q_R)
 =E_(sigma_2,...,sigma_s)
    product_(O orbit of <sigma_2,...,sigma_s>)
       J_(2|O|,K)(rho).                              (3.15)
```

#### Proof

Expand every edge likelihood by the even-subset formula (3.3).  At each
role-address-replica vertex, sign integration forces the two incident edge
occurrences to choose the same replica subset.  Connectivity makes that
subset common throughout a component.  Summing its even cardinalities
gives (3.12).  QED.

At hard parity, every component contributes `2^(K-1)`.  For `s=2`, one
relative permutation is uniform and

```text
E t^(#cycles)=t(t+1)...(t+N-1)/N!,
t=2^(K-1).                                           (3.16)
```

This gives a closed exact mixture chi-square.  For `s>=3`, the components
are the common orbits of at least two random permutations; transitivity is
typical, which is another illustration that chi-square size and exact
matching entropy measure different tasks.

### 3.4 The one-anchor XOR likelihood is different

For the one-anchor star with the anchor hidden,

```text
p_H^S(z)
 =1/2 product_(e in H)(1+rho C_e)
  +1/2 product_(e in H)(1-rho C_e).                  (3.17)
```

If the component orbits of `H union G` have sizes `ell_O`, then

```text
int p_H^Sp_G^SdQ_S
 =1/2{product_O(1+rho^(2ell_O))
      +product_O[1+(-1)^ell_O rho^(2ell_O)]}.         (3.18)
```

In particular

```text
1+chi^2(P_H^S||Q_S)
 =1/2[(1+rho^2)^N+(1-rho^2)^N].                     (3.19)
```

At hard parity the posterior is uniform over matchings for which all
planted edge parities equal one common sign.  For `s=2`, if the observed
sign classes have sizes `n_+,n_-`, even knowing the common sign leaves at
least

```text
n_+! n_-!                                             (3.20)
```

admissible matchings.  With high probability both class sizes are linear
in `N`; exact recovery is overwhelmingly impossible.  The star learns the
global content sign and a coarse content partition, not the physical arm
addresses.

### 3.5 Logarithmic positive decoder in the replicated experiment

For hard XOR, declare an edge admissible if its `K` fingerprint signs are
all equal.  Every planted edge passes, while a fixed nonedge passes with
probability `2^(1-K)`.  Hence

```text
P(Hhat!=H)<=(N^s-N)2^(1-K)<=N^s2^(1-K).              (3.21)
```

For noisy XOR, declare an edge admissible when

```text
|K^(-1)sum_k C_(e,k)|>=|rho|/2.                      (3.22)
```

Hoeffding and a union bound give

```text
P(Hhat!=H)<=2N^s exp(-Krho^2/8).                     (3.23)
```

No independence among the different nonedge tests is used.  Persistence
of the same matching in all replicas is essential.

---

## 4. General bounded recovery and its exact gap

Use the score `F=product_i f_i` from (1.3), put

```text
B_F=product_i||f_i||_infinity,                       (4.1)
```

and for a candidate edge define

```text
V_(e,k)=product_i f_i(Z_(i,e_i,k)).                  (4.2)
```

For a planted edge, conditional on its anchor,

```text
E(V_(e,k)|X_e)=q(X_e).                               (4.3)
```

For a nonedge, group its roles according to their distinct source anchors.
Every group is a proper role subset, so (1.2) makes its selected vector
product and anchor-independent.  Thus

```text
(V_(e,k))_(k<=K) are iid, mean zero                 (4.4)
```

for each fixed nonedge.

### Proposition 4.1 (uniform-score recovery)

If

```text
|q(X)|>=delta>0                 almost surely,        (4.5)
```

then thresholding `|K^(-1)sum_kV_(e,k)|` at `delta/2` gives

```text
P(Hhat!=H)
 <=2N^s exp[-Kdelta^2/(8B_F^2)].                     (4.6)
```

Hence `K=O(log N)` suffices.

Nonzero response alone says only `||q||_2>0`; it does not give (4.5).  If

```text
A_0={x:kappa_x=nu}
```

has positive measure, then every planted edge with anchor in `A_0` has
exactly the null replicated law for every `K`.  Conditional on the number
`M_0` of such edges, their matching is exchangeable and retains at least a
factorial ambiguity.  A decoder can recover the informative submatching
while the full address matching remains impossible.  This is an exact gap
between a least-order response and uniform planted recovery.

---

## 5. Asymmetric finite alphabets

The parity conclusions are not artifacts of fair signs.  Let `nu_i` be
arbitrary nondegenerate laws on finite alphabets and choose real centered
unit-variance functions `phi_i`.  For sufficiently small nonzero `theta`,

```text
L_theta(x_0,...,x_s)
 =1+theta product_(i=0)^s phi_i(x_i)                 (5.1)
```

is nonnegative and defines a proper-product nonproduct law.  Its
conditional remote density is

```text
k_x(y)=1+theta phi_0(x) product_(i=1)^sphi_i(y_i),   (5.2)
```

and its normalized top response is

```text
q(x)=theta phi_0(x).                                 (5.3)
```

The replicated edge likelihood and chi-square are exactly

```text
L_K(z)=E_X product_(k=1)^K
 [1+theta phi_0(X) product_i phi_i(z_i^k)],           (5.4)

1+chi^2(L_Knu^(tensor K)||nu^(tensor K))
 =E_(X,X')[1+theta^2phi_0(X)phi_0(X')]^K.            (5.5)
```

For a biased binary coordinate with success probability `p`, one may take

```text
phi(1)=sqrt((1-p)/p),
phi(0)=-sqrt(p/(1-p)).                                (5.6)
```

Both values are nonzero, so (4.5) holds with
`delta=|theta|min|phi_0|`.  The logarithmic decoder applies, while the
positive coefficient ceiling in the next section remains unchanged.  Thus
asymmetry changes constants and posterior weights, not the address
boundary.

---

## 6. What the positive kernels actually do

There are three natural finite kernels.  Only one changes role addresses,
and it pays the full selector loss.

### 6.1 Posterior Gibbs kernel

On the joint law

```text
Pi(dH,dz)=|mathcal H|^(-1)p_H(z)Q(dz),               (6.1)
```

define

```text
G((H,z),dH'dz')=P(dH'|z) delta_z(dz').               (6.2)
```

This is a positive unital state-preserving Markov kernel; it is the Gibbs
resampling of the hidden matching conditional on the complete data.  It
does not move one observed cell.  Applied to a matching-dependent statistic
it gives its posterior conditional expectation.  Thus it estimates
coherence but performs no address split.

### 6.2 Lawful group relabelling

For a deterministic tuple of role permutations `g`, the simultaneous map

```text
(H,Z)->(gH,gZ)                                        (6.3)
```

preserves (6.1) when the prior on `H` is uniform.  It sends planted edges
to planted edges and leaves every matched statistic invariant up to the
same relabelling.  If one instead maps `Z->gZ` while holding `H` fixed,
then `p_H(gZ)` is generally `p_(g^(-1)H)(Z)`, not `p_H(Z)`.  The operation
is not state preserving on a one-anchor or replicated experiment.

This is the key symmetry fact: carrying the hidden address along is lawful
but preserves coherence; splitting the data away from that address changes
the experiment.

### 6.3 Independent role selector and the exact ceiling

On one remote layer define

```text
B_H=N^(-1/2)sum_(e in H) product_(i=1)^s f_i(Z_(i,e_i)),

D_N=product_(i=1)^s[N^(-1/2)sum_(a=1)^N f_i(Z_(i,a))].           (6.4)
```

Put `A_i=||f_i||_infinity`.  For every bounded full-support product layer,

```text
||B_H||_infinity=sqrt(N) product_iA_i,
||D_N||_infinity=N^(s/2)product_iA_i.                (6.5)
```

The equality remains valid for asymmetric two-point scores; choose all
coordinates near one absolute endpoint in each role.  Hard/noisy XOR also
attains the displayed extrema.

### Theorem 6.1 (posterior-oracle positive ceiling)

Let `P` be any positive unital map, allowed to use all replicas, the exact
matching, a MAP estimate, or the full posterior.  If

```text
PB_H=cD_N,                                            (6.6)
```

then

```text
|c|<=N^((1-s)/2).                                    (6.7)
```

More generally,

```text
||PB_H-cD_N||_infinity
 >=|c|N^(s/2)product_iA_i-sqrt(N)product_iA_i.        (6.8)
```

The same conclusion holds for every decoded statistic `Bhat` with
`||Bhat||_infinity<=sqrt(N)product_iA_i`.

#### Proof

Positive unital maps contract `L-infinity`:
`|Pf|<=P|f|<=||f||_infinity`.  Apply this to (6.5), then use the reverse
triangle inequality for (6.8).  QED.

Independently average coordinate permutations in the `s` roles.  On the
product first layer, direct counting gives the positive state-preserving
identity

```text
P_sel B_H=N^((1-s)/2)D_N.                            (6.9)
```

Thus (6.7) is sharp as an abstract bounded Markov comparison.  It remains
sharp even if an oracle supplies `H`: recovery affects which `N` summands
are coherent, not the ratio between `N` coherent and `N^s` flat tuples.

On the full `K`-replica experiment, applying independent role permutations
persistently and updating `H` is the lawful symmetry (6.3), which preserves
`B_H`.  Applying them without updating `H` produces a different scrambled
state.  Hence (6.9) is a state-preserving operation only on the product
one-layer marginal (or between a law and its explicitly defined scrambled
pushforward), not a state-preserving split of the full planted experiment.

If `N=r^d` and `s=r-1`, the optimal bounded coefficient is

```text
N^((1-s)/2)=r^(-d(r-2)/2).                            (6.10)
```

Global matching recovery therefore does not improve even the exponential
scale which motivated it.

---

## 7. Edge labels, identical channels, and the uniform fiber

In the replicated remote experiment, start before quotienting with
independent permutations

```text
Pi=(pi_1,...,pi_s) in (S_N)^s.                       (7.1)
```

The displayed matching forgets their common right composition:

```text
(pi_1,...,pi_s) and (pi_1 o sigma,...,pi_s o sigma)
give the same H.                                      (7.2)
```

The iid latent blocks are exchangeable in their source label.  Therefore

```text
Law(Z|Pi)=Law(Z|H(Pi)),                               (7.3)

Pi|(H,Z) is uniform on the N! elements of the fiber, (7.4)

P(any remote-only full assignment is correct)<=1/N!. (7.5)
```

This remains true after exact recovery of `H`.

More generally suppose the latent anchors fall into observable channel
classes `t`, and `n_t` anchors use each identical data channel.  Conditional
on the recovered edge contents and the class counts, every permutation
within each class has the same likelihood.  Hence

```text
P(correct edge-to-anchor assignment)
 <=1/product_t n_t!.                                  (7.6)
```

At the extreme of one identical channel, (7.6) is (7.5).  Observing the
labelled anchor data can break this ambiguity, but that is target-assisted,
not remote-only decoding.

There is a second nonidentifiability stress.  Adjoin a finite address
`A` and pass it through any bistochastic channel with retention parameter
`tau`, independently of the original data.  Varying `tau` from zero to one
changes address recovery from none to perfect while leaving `lambda`,
`kappa_x`, every likelihood above on the original data, the top response,
and all data posterior operators unchanged.  Thus the response package
does not determine an address channel.

If random address fingerprints are added identically to every role, they
can make the **relative** hypermatching recoverable once their length is
`Theta(log N)`.  They still obey the common-permutation gauge (7.2).
Moreover the shared fingerprint is an external common latent variable.  A
Bernoulli extension evaluated at separated physical times supplies
independent fingerprints, not one fingerprint shared across the matched
roles.  Supplying that sharing therefore requires an additional coupling
or incidence theorem; it is not inherited from the original one-`T` row.

---

## 8. Provenance ledger

The provenance statements used here are finite and exact.

### Proposition 8.1 (fixed finite stars and Cartesian blocks)

Suppose `lambda` is an ordinary separated off-diagonal cluster of one
twofold-mixing automorphism `T`.  Then, for every fixed finite `N,K`:

1. `nu_0(dx)kappa_x^(tensor K)` is an ordinary separated graph cluster of
   `T`;
2. `Gamma_(N,K)` in (1.11), including its anchors, is an ordinary fully
   separated graph cluster of `T`;
3. `lambda^(tensor N)` is likewise realizable as `N` independently
   translated finite row blocks of the same `T`.

#### Proof

For one star, send its `K` row indices to infinity successively.  At each
step all earlier row pullbacks are frozen bounded anchor tests, so weak
graph convergence inserts one factor `kappa_x`.  A countable determining
algebra and a diagonal choice impose all internal and cross-row gaps.

For finitely many independent blocks, first freeze every finite star or
row approximation.  Translate the next whole block by an integer `a`.
Its rectangle test is then one fixed bounded function, and twofold mixing
factors it from the product of the previously frozen block tests as
`|a|->infinity`.  Choose `a` outside finitely many forbidden intervals to
make all times separated.  Induct over the blocks and diagonalize.  QED.

This proposition does not authorize any of the following identifications.

* A uniform mixture over hidden permutations is a convex mixture of graph
  clusters, not necessarily one unweighted graph joining.
* The MAP rule, posterior Gibbs kernel, and random role selector are finite
  postprocessings; they are not Koopman graph maps of `T`.
* A grouped finite star of `N` completed rows is not the literal depth-`d`
  Hamming grid with `N=r^d` cells.  The former groups whole rows; the latter
  interleaves the ordered row limits digit by digit.
* One application of R-425 is the deleted two-arm one-anchor star and has
  literal one-`T` origin.  Iterating R-425 changes the arity and the latent
  grouping.  It does not create the replicated independent-anchor model
  (1.11) with one persistent hidden matching.

Consequently (3.21)--(4.6) are lawful statistical statements on finite
clusters.  To use their decoder on a literal R-425 hierarchy one would
first need a new theorem identifying the hierarchy with the grouped
persistent experiment while preserving its hidden labels.  That theorem
would exchange moving nested weak limits and is not proved here.

---

## 9. Exact finite verification

`verify_r556_planted_matching.py` exhausts signs for `N<=3`, `s<=3`, and
the listed `K<=3`.  It checks:

```text
L_1=1;
normalization of every p_H;
fixed-H chi-square (3.13);
the orbit mixture formula (3.15);
the one-anchor formula (3.19);
uniform hard-XOR posterior weights;
|H_(3,3)|=(3!)^2;
||B_H||_infinity^2=N, ||D_N||_infinity^2=N^s.
```

For example at `rho=1/2` the exhaustive values include

```text
(N,s,K)=(2,2,2):
 chi^2(P_H^R||Q)=33/256,
 chi^2(Pbar_R||Q)=17/256;

(N,s,K)=(2,3,2):
 chi^2(P_H^R||Q)=33/256,
 chi^2(Pbar_R||Q)=9/256;

(N,s,K)=(3,2,2):
 chi^2(P_H^R||Q)=817/4096,
 chi^2(Pbar_R||Q)=273/4096.                          (9.1)
```

The strict drop from fixed to mixture chi-square is the finite cost of
not knowing the matching; it is not itself an address-splitting channel.

---

## 10. Final classification

```text
exact posterior and MAP formula:                     proved;
general information/Fano scale:                      proved;
exact XOR fixed/mixture chi-square:                   proved;
hard/noisy XOR K=O(log N) recovery:                  proved;
general recovery from nonzero response alone:        false without
                                                     uniform separation;
edge-to-labelled-anchor recovery from remote data:   impossible, N! fiber;
posterior Gibbs positivity/state preservation:       proved;
positive common-to-rematched coefficient:            exactly at most
                                                     N^((1-s)/2) bounded;
improvement from global matching recovery:           none;
fixed grouped-star one-T provenance:                  proved;
hidden/permutation/decoder graph provenance:          external only;
transfer to literal iterated R-425 grid:              not licensed.
```

Global matching recovery has genuine **content**: with persistent
fingerprints it determines which displayed role values share a latent
kernel instance.  A true address split would require the opposite
operation—assigning the roles independent physical word labels—while
remaining inside the same one-`T` graph law.  The likelihood symmetries and
the positive ceiling show that decoding the first relation supplies no
such operation.  The exact remaining gap is an origin-sensitive incidence
theorem, not a stronger Bayesian decoder.
