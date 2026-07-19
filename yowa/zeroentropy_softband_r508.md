# R-508: zero entropy, the essential soft band, and the conditional-information boundary

## 0. Scope and outcome

Fix a least-failed-order hierarchy, with

```text
r>=5,                    s=r-1,
eta_d on X^([r]^d),      S_d=T^(times r^d),
H_d=L2_0(eta_d),         C_d:H_d->H_d^(tensor s),
A=C_infinity^*C_infinity.                              (0.1)
```

Assume throughout this note that

```text
T is mixing,             h_mu(T)=0.                   (0.2)
```

Assume also the persistent physical quadratic coefficient required by
R-504:

```text
kappa=limsup_d|K_d|>0.                                (0.3)
```

Thus the R-504 essential band and the R-493 fixed bounded core are both
available.  The abstract finite-alphabet Theorem 3.1 remains valid for
every `r>=2` whenever its displayed hypothesis (3.1) is given.

The physical hierarchy is the ordered hierarchy of R-109/R-151: every
proper family of innermost slabs of `eta_(d+1)` is product, both R-151
face intertwiners hold, and every next law is obtained by an ordinary
same-row graph limit after all older scales have been frozen.

The question is whether the infinite-rank spectral projections furnished
by R-504 force positive entropy.  The exact answer obtainable from the
present entropy package is negative.

1. Every finite hierarchy system and its selected-face inverse limit have
   zero Kolmogorov--Sinai entropy.  The posterior `A` commutes with the
   inverse-limit Koopman operator.  Hence an infinite-dimensional reducing
   band for `A` is an infinite-dimensional invariant subspace inside a
   zero-entropy system; this is not an entropy contradiction.
2. One band vector can always be detected by finite partitions, but no
   one finite partition can detect an orthonormal band sequence uniformly.
   If `alpha` has `L` atoms and `(u_j)` is orthonormal, then

   ```text
   sum_j ||E(u_j|alpha)||_2^2 <= L-1.                 (0.3)
   ```

3. R-493's fixed clipping gives a stronger, physical statement.  Along
   an infinite set of depths there are partitions `alpha_d`, all with the
   same finite alphabet size, and a number `i_0>0` such that

   ```text
   I(alpha_d(root slab); alpha_d(remote s slabs))
      >=i_0.                                          (0.4)
   ```

   An explicit Pinsker constant is proved in Theorem 3.1 below.  Thus the
   obstruction is not the absence of finite-alphabet information.
4. The information in (0.4) is unconditional.  For every fixed `d`, if
   `(A_t^d,B_t^d)` is the corresponding stationary target/remote finite
   process, then

   ```text
   sum_(t=0)^(N-1)
     I(A_t^d;B_t^d | A_[0,t)^d,B_[0,t)^d)=o_d(N),     (0.5)
   ```

   even though every unconditional summand
   `I(A_t^d;B_t^d)` is at least `i_0`.  This is the exact R-460
   conditional-secret packing boundary.
5. R-372 amplifies (0.4) in the spatial cube, but its independent core has
   size `s^ell` inside an ambient array of size `r^ell`.  The surviving
   private entropy capacity is `r^ell(h_d-i_d)`.  For every fixed spatial
   depth the resulting time process still has entropy zero.
6. Two complementary zero-entropy stresses are given.  A genuine positive
   stationary diagonal/product-mixture joining has

   ```text
   A=rho^2 I
   ```

   and positive fixed-partition mutual information over every time, but
   zero information rate.  It fails proper-role privacy.  Separately, a
   pure-top stationary Hilbert hierarchy over a mixing zero-entropy system
   has `A=aI` and satisfies both R-151 identities at every depth.  It is
   not a positive conditional-expectation cochannel.  These stresses show
   that entropy, stationarity, the band, and the two Hilbert intertwiners
   do not supply the missing implication in any proper subcollection.

The exact missing conjunction is origin-sensitive: `C_d` must be the
positive pure-top cochannel of the actual law `eta_(d+1)`, and that law
must be the same-sequence off-diagonal graph cluster of `(eta_d,S_d)` with
the physical flat address statistic.  To turn that conjunction into an
entropy contradiction one still needs a new **conditional innovation**
consequence on a positive-density temporal family.  Qualitative mixing
and zero entropy give the opposite quantifier order and do not prove it.

No inference from infinitely many orthogonal `L2` vectors to positive
entropy is made anywhere below.  All logarithms are natural.

---

## 1. Entropy of the finite and inverse-limit hierarchy

At depth `d`, every coordinate marginal of `eta_d` is `mu`.  The standard
entropy inequality for a finite joining gives

```text
h_(eta_d)(S_d)
 <=sum_(w in [r]^d) h_mu(T)=0.                        (1.1)
```

Thus

```text
h_(eta_d)(S_d)=0                                      (1.2)
```

for every finite `d`.  This uses no mixing and no proper-product property.

Choose the literal outer zero-face maps as the bonding maps.  Projective
consistency gives an inverse-limit probability system

```text
(Omega_infinity,eta_infinity,S_infinity),             (1.3)
```

whose pullback `L2` spaces contain the direct system

```text
H_0 -> H_1 -> H_2 -> ... .                            (1.4)
```

Every finite measurable partition of the inverse limit can be
approximated in Rokhlin distance by one measurable at a finite level.
Consequently entropy of an inverse limit is the supremum of the entropies
of its finite factors, and (1.2) gives

```text
h_(eta_infinity)(S_infinity)=0.                       (1.5)
```

The invariant joining which defines `C_d` gives the equivariance identity

```text
C_d U_d=U_d^(tensor s) C_d.                           (1.6)
```

R-151 makes these operators compatible with the face inclusions, so on
the direct limit

```text
C U=U^(tensor s)C,
A=C^*C,                 AU=UA.                        (1.7)
```

Therefore every spectral projection

```text
E_tau=1_([tau,1])(A)                                  (1.8)
```

reduces the Koopman operator `U`.  R-504 says that certain `E_tau` have
infinite rank.  Formula (1.5) shows why this is not by itself an entropy
statement: a zero-entropy mixing Koopman operator can have infinite
spectral multiplicity and infinitely many orthogonal bounded vectors.
Kolmogorov--Sinai entropy is a growth rate of finite names, not Hilbert
dimension.

The same warning applies after a Pinsker reduction.  If the failed
joining has been localized over a zero-entropy Pinsker factor, (1.8) is
simply a reducing subspace of that factor.  Infinite-dimensionality does
not move it out of the Pinsker algebra.

---

## 2. What a soft band gives to finite partitions

We first separate detection of one mode from uniform detection of an
infinite band.

### Lemma 2.1 (one mode has a finite witness)

Let `lambda` be a joining, let

```text
C:L2_0(Y)->L2_0(Z)
```

be its conditional-expectation operator, and suppose a unit vector `u`
satisfies

```text
||Cu||_2>=sqrt(tau)>0.                                (2.1)
```

Then there are finite partitions `alpha` of `Y` and `beta` of `Z` for
which

```text
I_lambda(alpha;beta)>0.                               (2.2)
```

#### Proof

Put `v=Cu/||Cu||_2`.  Bounded simple centered functions are dense in the
two centered `L2` spaces.  Choose centered simple `f,g` close enough to
`u,v` that

```text
|<Cf,g>|>sqrt(tau)/2.                                 (2.3)
```

Let `alpha,beta` be their level-set partitions.  If their finite joint law
were the product of its marginals, the left side of (2.3) would be zero.
Thus the finite joint law is nonproduct, and its relative entropy from the
product law, which is `I_lambda(alpha;beta)`, is positive.  QED.

The partitions in Lemma 2.1 depend on the selected vector.  Infinite rank
does not remove that dependence.

### Lemma 2.2 (finite partitions have a finite Hilbert budget)

Let `(u_j)` be an orthonormal sequence in `L2_0(Y)` and let `alpha` be a
finite partition with `L` atoms of positive measure.  Then

```text
sum_j ||E(u_j|alpha)||_2^2<=L-1.                      (2.4)
```

In particular

```text
||E(u_j|alpha)||_2->0.                                (2.5)
```

#### Proof

The centered subspace `L2_0(alpha)` has dimension `L-1`.  If
`e_1,...,e_(L-1)` is an orthonormal basis, Bessel's inequality gives

```text
sum_j||E(u_j|alpha)||_2^2
 =sum_(k=1)^(L-1)sum_j|<u_j,e_k>|^2
 <=L-1.                                               (2.6)
```

This proves both statements.  QED.

Consequently a claim of the form

```text
there is one finite alpha and c>0 such that
||E(u_j|alpha)||_2>=c for infinitely many j           (2.7)
```

cannot follow from the R-504 orthonormal band sequence.  It is actually
false.  A generating sequence of finite partitions converges strongly on
each fixed vector, but not uniformly on the moving sequence `(u_j)`.

---

## 3. Fixed clipping gives uniform finite-alphabet unconditional information

The physical bounded core gives more than Lemma 2.1.  We record the exact
quantitative statement.

Let `lambda_d` denote `eta_(d+1)` viewed as a joining of its `r`
innermost slabs, each with law `eta_d`.  Every proper role marginal is the
corresponding product.  Suppose that for infinitely many `d` there is a
centered function `x_d in L2_0(eta_d)` such that

```text
||x_d||_infinity<=M,
|E_(lambda_d) product_(i=0)^(r-1)x_d(Z_i)|>=kappa_0>0. (3.1)
```

R-504 and R-493 supply exactly (3.1): choose one clipping level `B`, put

```text
x_d=c_B(q_d)-E c_B(q_d),       M=2B,                  (3.2)
```

and thin the nonzero-limsup depth sequence once.

### Theorem 3.1 (uniform finite-alphabet Pinsker witness)

Under (3.1), put

```text
epsilon=min(1,kappa_0/[4r(M+2)^(r-1)]),
L=2+ceil(2M/epsilon),
i_0=kappa_0^2/[8(M+2)^(2r)].                          (3.3)
```

For every depth in the selected infinite set there is a partition
`alpha_d` of `eta_d` with at most `L` atoms such that, under `lambda_d`,

```text
I(alpha_d(Z_0);
  alpha_d(Z_1),...,alpha_d(Z_(r-1)))>=i_0.            (3.4)
```

#### Proof

Quantize `x_d` on a fixed mesh of width at most `epsilon`, and denote the
quantized function by `Q_dx_d`.  Let

```text
g_d=Q_dx_d-E_(eta_d)(Q_dx_d).                         (3.5)
```

Then `g_d` is measurable with respect to a partition with at most `L`
atoms, and

```text
||g_d-x_d||_infinity<=2epsilon,
||g_d||_infinity<=M+2.                                (3.6)
```

Telescoping the `r` factors gives

```text
|E_(lambda_d)product_i x_d(Z_i)
 -E_(lambda_d)product_i g_d(Z_i)|
 <=2r epsilon(M+2)^(r-1)
 <=kappa_0/2.                                         (3.7)
```

Hence

```text
|E_(lambda_d)product_i g_d(Z_i)|>=kappa_0/2.          (3.8)
```

Let `P_d` be the finite law of all `r` quantized labels.  Proper-role
productness says that the target label has its one-role marginal and the
remote `s` labels have their product marginal.  Thus the product of the
two sides of the cut is exactly the full role-product law `Q_d`.
Under `Q_d`, the expectation of the centered product in (3.8) is zero.
With total variation normalized as one half of `L1`,

```text
d_TV(P_d,Q_d)
 >=kappa_0/[4(M+2)^r].                                (3.9)
```

Pinsker's inequality in natural logarithms now gives

```text
I(P_d)=D(P_d||Q_d)
 >=2d_TV(P_d,Q_d)^2
 >=kappa_0^2/[8(M+2)^(2r)]=i_0.                      (3.10)
```

This is (3.4).  QED.

The alphabet size and lower bound in Theorem 3.1 are independent of `d`.
The **partition itself is not**.  It is a quantization of a different
whole-slab statistic `x_d` on each space `eta_d`.  Formula (0.3) explains
why one must not replace this moving family by a single finite partition
of the inverse limit.

---

## 4. Why uniform one-time information has zero conditional rate

Fix one depth `d` from Theorem 3.1.  On the invariant joining
`lambda_d=eta_(d+1)`, define the stationary finite processes

```text
A_t^d=alpha_d(S_d^t Z_0),
B_t^d=(alpha_d(S_d^t Z_1),...,
       alpha_d(S_d^t Z_(r-1))).                       (4.1)
```

Stationarity and (3.4) give

```text
I(A_t^d;B_t^d)>=i_0          for every t in Z.        (4.2)
```

Both sides are factors of finite joinings of copies of `(X,mu,T)`, and of
finite products of such joinings.  The joining entropy inequality and
(0.2) therefore make their entropy rates zero.  For
`F_N={0,...,N-1}`, R-460's exact conditional-secret packing inequality
gives

```text
sum_(t=0)^(N-1)
 I(A_t^d;B_t^d | A_[0,t)^d,B_[0,t)^d)
 <=I((A^d)^F_N;(B^d)^F_N)
 <=H((A^d)^F_N)
 =o_d(N).                                             (4.3)
```

Therefore

```text
N^(-1)sum_(t=0)^(N-1)
 I(A_t^d;B_t^d | A_[0,t)^d,B_[0,t)^d)->0.            (4.4)
```

Equations (4.2) and (4.4) coexist.  The same unconditional secret can be
repeated at every translate while almost all copies are conditionally
redundant given the earlier copies.

The decoder form makes the quantifiers explicit.  For every fixed `d`
and every `varepsilon>0`, zero entropy supplies a finite number

```text
K_d=K(alpha_d,varepsilon)                             (4.5)
```

such that for every finite `F subset Z`,

```text
H((A^d)^F)
 <=varepsilon|F|+log(L)|partial_(K_d)^+F|.            (4.6)
```

What is proved is

```text
forall d, forall varepsilon>0, exists K_d,
forall finite F: (4.6).                               (4.7)
```

Neither Theorem 3.1 nor qualitative mixing proves

```text
forall varepsilon>0, exists K,
forall selected d, forall finite F: (4.6) with K.     (4.8)
```

Uniform alphabet cardinality does not imply a uniform prediction length.
The partitions can depend on increasingly long and increasingly separated
address configurations.  Even (4.8), by itself, would be only an upper
entropy estimate; a contradiction would additionally require a uniform
positive lower bound for the conditional summands in (4.3).

---

## 5. R-372 amplifies space, not temporal innovation

Keep a selected `d`, and write

```text
h_d=H_(eta_d)(alpha_d),
i_d=I_(lambda_d)(alpha_d(Z_0);
                         alpha_d(Z_1),...,alpha_d(Z_s)). (5.1)
```

Thus

```text
0<i_0<=i_d<=h_d<=log L.                               (5.2)
```

Apply the R-372 independent-open-core theorem to the continuation of the
physical hierarchy above level `d`.  Let `H_(d,ell)` be the entropy of all
`r^ell` pulled-back `alpha_d` labels on the depth-`ell` array of
depth-`d` cells inside `eta_(d+ell)`.  Then

```text
s^ell h_d
 <=H_(d,ell)
 <=r^ell(h_d-i_d)+s^ell i_d,                          (5.3)
```

Define `I_(d,ell)` to be the relative entropy, under `eta_(d+ell+1)`,
between the joint law of the `r` outer slab arrays of `alpha_d` labels on
their depth-`ell` subcubes and the product of their common
`eta_(d+ell)` array marginals.  Then R-372 gives

```text
I_(d,ell)>=s^ell i_d>=s^ell i_0.                     (5.4)
```

There is no contradiction in (5.3).  At a strict soft endpoint the term

```text
r^ell(h_d-i_d)                                        (5.5)
```

is the private alphabet capacity of the ambient `r^ell` cells.  At the
hard endpoint `i_d=h_d`, the two bounds meet at `s^ell h_d`, which is
still a spatial finite-name entropy, not a positive time rate.

For every fixed pair `(d,ell)`, the complete partition in (5.3) is a
finite partition of the zero-entropy system `(eta_(d+ell),S_(d+ell))`.
Therefore

```text
lim_(N->infinity)N^(-1)
 H(join_(t=0)^(N-1)S_(d+ell)^(-t) alpha_d^([r]^ell))=0. (5.6)
```

Passing `ell=ell(N)->infinity` before the limit in (5.6) would require a
decoder estimate uniform in the moving array partition.  Zero entropy
does not supply that estimate.

The chi-square amplification from R-372 has the same boundary.  It forces
large `L2` density and increasingly high positive spikes on finite array
factors.  Relative entropy can remain within the capacity (5.5), and no
temporal entropy lower bound follows from chi-square growth without a
uniform density or likelihood-ratio bound.

---

## 6. Sparse-time and off-diagonal quantifier ledger

For a fixed finite partition `beta`, mixing permits an adaptive sequence
of translates whose names are arbitrarily close to independent.  R-460
shows that in a zero-entropy system every such sequence has zero density
in its interval hull.  There is no quantitative upper bound on the gaps.

For the moving partitions in Theorem 3.1, the legitimate order of choices
in one physical graph-row argument is

```text
B and kappa_0 fixed;
d fixed and all its older scale limits completed;
alpha_d and a finite orbit window fixed;
a finite translate/packing family fixed;
the next separated graph-row index m tends to infinity;
only afterwards may the finite parameters be enlarged.               (6.1)
```

At row `m`, the source times occurring in the tests have the form

```text
p_i(m)+G+E+A,                                         (6.2)
```

with every set on the right fixed before `m->infinity`.  Ordinary weak
convergence transfers the finite laws and their entropies in this order.
It gives no convergence uniform in `d`, the orbit-window length, the
number of adaptive translates, or the packing diameter.

Choosing the number of translates as a function of `m` would replace
qualitative mixing by an unproved rate.  Choosing a dense translate set
after the graph limit invokes (4.3), which says that its conditional
secret density is zero.  Choosing adaptive near-independent translates
instead forces zero hull density.  These are the two sides of the same
quantifier boundary.

There is a further stationary-joining issue.  The marginals of
`lambda_d` are mixing, but `lambda_d` itself need not be ergodic or
mixing under the diagonal action.  Marginal mixing therefore does not
decorrelate the hidden top interaction at different translates.  Any
argument which uses mixing of the joined pair process must prove it from
the one-`T` graph origin; it is not inherited from the role marginals.

---

## 7. Two exact zero-entropy stresses

The following stresses isolate the two implications which an entropy
argument might otherwise silently use.

### 7.1 A positive stationary Markov soft band with zero information rate

Let `(Y,nu,R)` be any nontrivial mixing zero-entropy system and let
`0<rho<1`.  On `Y times Y` put

```text
kappa_rho=(1-rho)(nu times nu)+rho Delta_nu,          (7.1)
```

where `Delta_nu` is the diagonal joining.  This is an invariant joining
of two copies of `R`.  For every centered `f in L2_0(nu)`, its
conditional-expectation channel satisfies

```text
C_rho f=rho f,
A_rho=C_rho^*C_rho=rho^2 I.                           (7.2)
```

Hence, for every `0<tau<=rho^2`,

```text
1_([tau,1])(A_rho)=I                                  (7.3)
```

has infinite rank.

If `alpha` is any nontrivial finite partition, its joint label law under
`kappa_rho` is

```text
(1-rho)(p times p)+rho diag(p),                       (7.4)
```

which is nonproduct.  Thus

```text
I_(kappa_rho)(alpha(Y_0);alpha(Y_1))>0                (7.5)
```

at every time translate.  Nevertheless the joined system has entropy
zero.  Indeed, condition on the invariant component selector in (7.1).
For every finite block partition its entropy is bounded by one selector
entropy plus the convex combination of the corresponding product and
diagonal block entropies.  Both component rates are zero.  Therefore

```text
h_(kappa_rho)(R times R)=0.                            (7.6)
```

and (4.3) applies.

The construction is projective over nested product powers.  If
`Y_d=Y^(m_d)` and coordinate deletion gives `J_d`, use (7.1) with
`nu_d=nu^(m_d)`.  Then the channels and their adjoints commute exactly
with every `J_d`, and (7.2) holds at every level.

For `r=1+s>2`, one may add `s-1` independent remote roles.  The resulting
positive invariant joining still has (7.2), with

```text
C_rho f(y_1,...,y_s)=rho f(y_1).                     (7.7)
```

This exposes its precise failure: the `(0,1)` marginal is nonproduct, so
proper-role privacy fails, and (7.7) lies in a one-body remote sector
rather than the pure top space `H^(tensor s)`.  Thus the stress disproves
an entropy inference from a stationary Markov soft band, but it is not a
failed-order joining.

### 7.2 A pure-top zero-entropy Hilbert hierarchy with exact R-151

We next preserve the pure-top typing and both R-151 identities, at the
cost of Markov positivity.

Choose a mixing zero-entropy transformation `R` whose centered Koopman
operator has homogeneous countably infinite Lebesgue spectrum.  The
time-one map of the classical horocycle flow on a compact finite-volume
quotient is a standard example: restricting its countable regular flow
representation to integer time gives homogeneous countably infinite
Lebesgue spectrum.  Put

```text
Y_d=Y^(r^d),          nu_d=nu^(r^d),
S_d=R^(times r^d),    H_d=L2_0(nu_d),                 (7.8)
```

and let `J_d:H_(d-1)->H_d` be pullback by one fixed coordinate face.
Every system in (7.8) is mixing and has entropy zero.

The representations on `H_d`, on the new-face complement

```text
K_d=H_d minus J_dH_(d-1),                             (7.9)
```

and on every nonzero tensor sector are homogeneous countably infinite
Lebesgue representations.  In particular `H_d` is unitarily equivalent,
equivariantly, to `H_d^(tensor s)`.

Choose an equivariant unitary

```text
W_0:H_0->H_0^(tensor s).                              (7.10)
```

Inductively suppose `W_(d-1)` is chosen.  Decompose

```text
H_d=J_dH_(d-1) direct_sum K_d,
H_d^(tensor s)=J_d^(tensor s)H_(d-1)^(tensor s)
                 direct_sum L_d.                     (7.11)
```

Both `K_d` and `L_d` are homogeneous countably infinite Lebesgue
representations, so choose an equivariant unitary `V_d:K_d->L_d` and set

```text
W_d(J_df+k)=J_d^(tensor s)W_(d-1)f+V_dk.              (7.12)
```

Then `W_d` is an equivariant unitary and

```text
W_dJ_d=J_d^(tensor s)W_(d-1),
W_d^*J_d^(tensor s)=J_dW_(d-1)^*.                    (7.13)
```

Fix `0<a<1` and define

```text
C_d=sqrt(a)W_d.                                       (7.14)
```

Equations (7.13) are exactly the forward and adjoint R-151 Hilbert
intertwiners for the selected literal face, while

```text
C_d^*C_d=aI_(H_d).                                    (7.15)
```

They pass to the direct limit.  Hence the limit posterior has a standard
essential band of infinite multiplicity, bounded away from both zero and
one, inside a mixing zero-entropy hierarchy.

The construction is deliberately only a Hilbert hierarchy.  The map
`1+f |->1+C_df` is not supplied as a positive Markov operator, and `C_d`
is not the conditional expectation associated to the next product law
`nu_(d+1)`; that genuine cochannel would be zero.  Thus (7.8)--(7.15)
show that stationary equivariance, pure-top typing, zero entropy, the
essential band, and both R-151 equations still do not imply a probability
or entropy contradiction without cochannel origin.

### 7.3 Why the two stresses cannot simply be merged

The Markov stress has positivity but not pure-top privacy.  The Hilbert
stress has pure-top typing but not positivity.  R-504's stationary
noisy-parity filtration has positivity, proper-role privacy, clipping,
and both intertwiners, but its marginal time shift is Bernoulli and has
positive entropy.  Making its time action trivial gives entropy zero but
destroys mixing.  R-372's rectangular noisy-parity arrays preserve
positivity and privacy at every finite size but do not recycle the slab
law as the next state law.

This is not an invitation to assert that the conjunction is impossible.
Constructing even a depth-one nonproduct invariant proper-product joining
over a mixing zero-entropy system reaches the known PID frontier.  Indeed,
from any such `r`-fold law, take `r` independent rows and cyclically
reassemble their roles into `r` columns.  Every proper set of columns is
product, while the full column law is nonproduct.  The columns form a
proper-product self-joining of the finite product system, which remains
mixing and zero entropy.  This is the cyclicization argument recorded in
R-487.  Therefore no zero-entropy positive pure-top stress may be inserted
without a complete verification of this genuinely nontrivial joining
property.

---

## 8. The exact graph-origin clause still needed by entropy

The physical hierarchy has more structure than either stress:

```text
eta_(d+1)=lim_m (Gamma_m^(d))_*eta_d,
Gamma_m^(d)z=(S_d^(p_i(m))z)_(i<r),                  (8.1)
```

where the same separated row is used in every cell, all earlier scale
limits have already been completed, `C_d` is the positive pure-top
conditional expectation for this actual law, and `q_d` is the flat
quadratic statistic of its `r^d` physical addresses.

The known stresses fail at least one clause in the following conjunction.

```text
(G1) positive Markov cochannel of eta_(d+1);
(G2) product law on every proper innermost-slab family;
(G3) both forward and adjoint R-151 face reductions;
(G4) ordinary same-sequence graph origin (8.1);
(G5) flat one-source address provenance of the bounded core.           (8.2)
```

R-504 proves that (G1)--(G3), without (G4)--(G5), allow a strict soft
endpoint.  Sections 7.1--7.2 show independently that zero entropy does not
replace the missing clauses.

For an entropy proof, the required new consequence of (8.2) can be stated
without ambiguity.  It must produce constants `c,theta,delta>0` and finite
target/remote observations from the bounded core such that, on arbitrarily
large temporal families with at least `delta|F_N|` incidences, at least a
`theta` fraction of the translated copies satisfy

```text
I(U_j;V_j | U_<j,V_<j)>=c.                            (8.3)
```

The family must be chosen with the graph-row limit order (6.1), and its
union must be a Foelner set or have a Foelner completion with bounded
incidence loss.  Then R-460 would give

```text
c theta delta |F_N|
 <=sum_j I(U_j;V_j|U_<j,V_<j)
 <=H(A^F_N)=o(|F_N|),                                 (8.4)
```

a contradiction.

Formula (8.3) is not a reformulation of the unconditional bound (3.4).
The diagonal/product stress has (3.4) for one fixed partition at every
time and violates (8.3) on density one.  Nor does qualitative mixing prove
(8.3): adaptive decorrelation gives only zero-density times, and the full
joined process need not be mixing.

Equivalently, one could seek a graph-origin decoder theorem uniform over
the moving partitions `alpha_d` together with a theorem preventing their
top information from being measurable from earlier translated copies.
Both parts are necessary.  A uniform decoder upper bound alone strengthens
(4.6) but does not lower-bound conditional information; a lower bound
along a sparse family alone has zero time density.

This locates the exact frontier.  The R-504 band plus zero entropy supplies
a uniform finite-alphabet **one-time** defect.  The missing theorem is a
same-source graph/address mechanism which turns a positive fraction of
those one-time defects into conditionally new temporal information, with
all scale and row limits in their legal order.

---

## 9. Registered verdict

The strongest new positive statement is Theorem 3.1: persistent physical
bounded-core correlation gives a depth-uniform alphabet size and an
explicit depth-uniform unconditional mutual-information lower bound.  The
strongest negative statement is (4.3): at every fixed depth, zero entropy
forces the average conditional contribution of those repeated secrets to
vanish.

R-372's replicated spectrum, chi-square growth, and independent open core
are fully consistent with this conclusion.  They amplify spatial
multiplicity while retaining an ambient private entropy term, and every
fixed resulting array partition has zero temporal entropy rate.

The zero-entropy Markov and pure-top Hilbert stresses show why neither the
soft spectral band nor exact R-151 reduction is an entropy mechanism.  A
valid closing argument must use the literal cochannel/graph/address origin
to prove the positive-density conditional innovation statement (8.3), or
an equally strong origin-sensitive replacement.  No such implication is
claimed here.

**Status.** Completed exact soft-band/zero-entropy compatibility audit.
The route is blocked precisely at the graph-origin-to-conditional-
innovation implication, not at finite-alphabet detection.
