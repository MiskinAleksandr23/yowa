# R-452: posterior hardening versus finite Latin/XOR returns

## 0. Outcome

Let `r=s+1>=3` and let `lambda` be a nonproduct proper-product
off-diagonal cluster of one invertible transformation `T`.  Disintegrate
over an anchor,

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s.                (0.1)
```

This note combines the conditional-replica construction with finite
Latin/XOR return certificates.  The exact conclusions are the following.

1. There are centered bounded one-role functions `g_i` for which

   ```text
   h(y)=product_(i=1)^s g_i(y_i),
   q(x)=int h(y)kappa_x(dy)                                  (0.2)
   ```

   is nonconstant.  One can choose a fixed threshold `t` such that the
   nontrivial secret `Z=1_(q>t)` is decoded from `K` conditionally iid
   complete arms by

   ```text
   D_K=1_{K^(-1)sum_(a<=K)h(Y^a)>t}                           (0.3)
   ```

   with the explicit bound

   ```text
   P(D_K!=Z)<=C sqrt(log K/K)+2K^(-2).                        (0.4)
   ```

   Every fixed `K` star, and hence every decoder in (0.3), has an ordinary
   unweighted realization by pairwise-separated signed powers of the same
   `T`.  A diagonal choice gives physical decoders converging strongly to
   the one fixed anchor observable `Z`.

2. If the R-117 canonical split is

   ```text
   kappa_x=c nu+(1-c)zeta_x,       nu=mu^s,                    (0.5)
   ```

   then for every finite secret `Z=zeta(kappa_x)` and every `K`-arm
   decoder,

   ```text
   P(D(Y^1,...,Y^K)!=Z)>=c^K(1-max_z P(Z=z)).                 (0.6)
   ```

   Moreover an input-only identity of error `epsilon` under the actual
   common-anchor law transfers to the independent-role law only with error
   at most `c^(-K)epsilon`.  Thus the common component gives an exact
   product-space cost, not a rate-free descent.

3. A finite XOR certificate returning a fair sign at gap `d` obeys

   ```text
   sum_j C_j epsilon_j+delta_d>=1/2,                           (0.7)
   ```

   where `C_j` is the number of uses of constraint type `j`, `epsilon_j`
   its error, and `delta_d` the total-variation distance of the returned
   pair from product.  A finite Latin recurrence on an alphabet of size
   `b`, with state-return order `D`, obeys

   ```text
   nD epsilon+delta_(nD)>=1-1/b                               (0.8)
   ```

   for every `n>=1`.  Its shift-register order satisfies the new elementary
   lower bound

   ```text
   D>=L,                                                       (0.9)
   ```

   where `L` is the recurrence span.  A physical `K`-arm star contains
   `1+Ks` distinct integer sites, so any one-alphabet Latin completion on
   those sites has

   ```text
   D>=L>=Ks.                                                  (0.10)
   ```

   Consequently the return route needs `D_K epsilon_K->0`, not merely
   `epsilon_K->0`.  Choosing a more accurate decoder after seeing the old
   certificate does not help: the new decoder has a new support, operation,
   state map, and certificate.

4. The loss is real in a fully explicit mixing abstract replica model.
   Let the anchor coefficient be uniform on `[-a,a]` and, conditionally on
   it, let every complete arm have the soft parity law of that coefficient.
   The Bayes-optimal decoder of its sign is majority and, for odd `K`,

   ```text
   1/(16a sqrt K)<=e_K<=sqrt(pi/2)/(a sqrt K)                  (0.11)
   ```

   for all sufficiently large `K`.  Under the independent-role law the
   same majority is an exact private orthogonal-array secret, but its
   flattening across one role versus the others has exact Schmidt rank

   ```text
   2^(K-1).                                                    (0.12)
   ```

   Therefore every exact rolewise finite quotient, in particular every
   Latin refinement from which majority is read, needs at least `2^(K-1)`
   states in one role.  The natural `2^K`-state Latin refinement is the
   whole syndrome vector.  It remains soft: its probability of agreeing
   with any codeword determined by the anchor sign is at most

   ```text
   ((1+a)/2)^K.                                               (0.13)
   ```

   Hardening occurs only after the many-to-one majority quotient, exactly
   where Latin invertibility is lost.  In this model (0.10)--(0.11) give
   `D_Ke_K>=c_a sqrt K` for every Latinized return whose local relation is
   a `K`-arm decoder of the anchor sign; hence that return cannot be closed
   by choosing decoder accuracy after circuit size.

5. Globally Sidon separated time supports make the geometric issue exact:
   two distinct common translates of the entire `K`-arm decoder support
   meet in at most one site.  Rolewise translations can align shares, but
   they are not one power of the source transformation.

The model in item 4 is Bernoulli and satisfies equivariance, conditional
iid replication, product barycenter, and every proper-role privacy
identity.  It is not asserted to be an off-diagonal cluster of one `T`.
Items 1--3, by contrast, keep genuine one-`T` provenance.  The surviving
gap is therefore precise: cyclic origin would have to force a bounded-load
rolewise return, or a decoder error small relative to its *new* physical
return order.  Posterior reconstruction alone supplies neither statement.

---

## 1. Fixed conditional stars retain one-generator provenance

Normalize a row witnessing `lambda` as

```text
p(m)=(0,p_1(m),...,p_s(m)),
min_(i!=j)|p_i(m)-p_j(m)|->infinity.                         (1.1)
```

Negative values are allowed.  Common translation gives the zero anchor
without changing the graph joining.  Put

```text
Q_mh(x)=h(T^(p_1(m))x,...,T^(p_s(m))x),
Qh(x)=int h(y)kappa_x(dy).                                  (1.2)
```

### Proposition 1.1 (every fixed finite star is physical)

For every fixed `K>=1`,

```text
Lambda_K(dx,dy^1,...,dy^K)
 =mu(dx)product_(a=1)^K kappa_x(dy^a)                        (1.3)
```

is an ordinary off-diagonal cluster of `T`.  It has a realization at

```text
0, p_i(m_a(M)),          1<=i<=s, 1<=a<=K,                   (1.4)
```

whose `1+Ks` times are pairwise separated in absolute value as
`M->infinity`.

#### Proof

For bounded `a` and bounded `h_1,...,h_K`, successive use of the row limit
gives the ordered limit

```text
lim_(m_1) ... lim_(m_K)
 int a product_(j=1)^K Q_(m_j)h_j dmu
 =int a product_(j=1)^K Qh_j dmu.                            (1.5)
```

The innermost limit is licensed because all preceding factors are fixed
bounded anchor tests; after it is taken, `Qh_K` is again a fixed bounded
anchor test.  Continue backwards through the finite list.

Choose a countable determining algebra.  Diagonalize (1.5), and when
choosing `m_a(M)` require in addition that its row be internally
`M`-separated and that every `p_i(m_a(M))` be at distance greater than `M`
from all times chosen earlier.  For each fixed finite earlier set this is
possible because `|p_i(m)|->infinity` and all internal row gaps diverge.
The resulting graph measures converge on the determining algebra to
(1.3), and their times satisfy the asserted separation.  QED.

This is a finite ordered-limit argument followed by one ordinary diagonal.
It does not assert weak continuity of relative products and it does not
form an infinite-arity joining.

## 2. A rate-controlled posterior secret

Every proper marginal of `lambda` is product.  Consequently, for every
proper `I subsetneq[s]`,

```text
(kappa_x)_I=mu^I                       for mu-a.e. x,          (2.1)
```

and `int kappa_xdmu=mu^s`.

### Lemma 2.1 (one product arm statistic detects the kernel)

There are real centered contractions `g_i in L-infinity(mu)` such that

```text
q(x)=int product_i g_i(y_i)kappa_x(dy)                       (2.2)
```

is nonzero and nonconstant, with `int qdmu=0`.

#### Proof

If all functions in (2.2) vanished almost surely, first for centered
indicators from a countable generating algebra and then by a monotone-class
argument, every rectangle probability of `kappa_x` would equal that of
`mu^s` almost surely.  This would give `kappa_x=mu^s` almost everywhere and
`lambda=mu^(s+1)`, a contradiction.

Equivalently, start with a rectangle on which `kappa_x` varies and expand
each indicator into its mean plus a centered indicator.  By (2.1), every
proper term is constant in `x`; all variation is in the full centered
product.  The barycenter identity gives `int qdmu=0`.  QED.

Put

```text
h(y)=product_i g_i(y_i),       |h|<=1.                         (2.3)
```

Let `zeta=q_*mu`.  Since `q` is nonconstant, there is an open interval
`I` such that every `t in I` has positive `zeta`-mass on both sides.  By
the differentiation theorem for finite Borel measures, for Lebesgue-a.e.
`t in I`,

```text
zeta([t-delta,t+delta])<=C_t delta        (0<delta<delta_t).   (2.4)
```

Indeed the symmetric derivative is the finite density of the absolutely
continuous part and is zero for the singular part at Lebesgue-a.e. point.
Choose such a `t` which is also not an atom of `q` or of any of the
countably many laws of

```text
A_K=K^(-1)sum_(a=1)^K h(Y^a),       K>=1.                     (2.5)
```

This deletes only a countable set of thresholds.  Define

```text
Z=1_(q(X)>t),       D_K=1_(A_K>t).                            (2.6)
```

### Theorem 2.2 (explicit threshold reconstruction)

The secret `Z` is nonconstant and

```text
P_(Lambda_K)(D_K!=Z)
 <=2C_t sqrt(log K/K)+2K^(-2)                                (2.7)
```

for all sufficiently large `K`.

#### Proof

Conditionally on `X=x`, the variables `h(Y^a)` are iid, lie in `[-1,1]`,
and have mean `q(x)`.  For every `delta>0`, Hoeffding gives

```text
P(|A_K-q(X)|>delta | X)<=2exp(-K delta^2/2).                   (2.8)
```

A classification error implies either `|q(X)-t|<=delta` or the event in
(2.8).  Use (2.4) and set

```text
delta=2sqrt(log K/K).                                         (2.9)
```

This proves (2.7).  Both sides of `t` have positive mass by the choice of
`I`, so `Z` is nonconstant.  QED.

### Corollary 2.3 (physical strong decoders)

For every fixed `K`, choose the realization in Proposition 1.1 and put

```text
A_(K,M)(x)=K^(-1)sum_(a=1)^K
 product_(i=1)^s g_i(T^(p_i(m_a(M)))x),                       (2.10)
D_(K,M)=1_(A_(K,M)>t).                                        (2.11)
```

Then

```text
P(D_(K,M)!=Z)->P_(Lambda_K)(D_K!=Z)       as M->infinity.     (2.12)
```

Consequently one can choose `M=M(K)` so that

```text
||D_(K,M(K))-Z||_2->0.                                       (2.13)
```

The minimum absolute gap among all physical times can simultaneously be
required to tend to infinity.

#### Proof

Polynomials in `A_(K,M)` are finite sums of rectangle tests, so the joint
law of `(Z,A_(K,M))` converges to that of `(Z,A_K)`.  Polynomial
approximation on `[-1,1]` gives weak convergence of these real random
vectors.  The boundary `A_K=t` has probability zero by the choice of `t`,
so (2.12) follows.  Choose `M(K)` so that its error relative to (2.12) is
at most `1/K` and its minimum time gap is at least `K`.  For indicators,
the square of the `L2` distance is their mismatch probability; now use
(2.7).  QED.

The decoder in (2.11) is a joint function of all `sK` remote cells.  The
elementary statistic in each arm factors rolewise, but the threshold of
their sum is not a product of one observable from each role.

## 3. The exact common-component price

Assume the canonical R-117 decomposition (0.5).  Let `Z=zeta(kappa_X)` be
any finite secret, with law `(p_z)`, and let

```text
P_K=Law(Y^1,...,Y^K),       Q_K=nu^(tensor K).                 (3.1)
```

Expanding the positive product in (0.5) gives the measure inequalities

```text
Law(Z,Y^1,...,Y^K)>=c^K Law(Z) tensor Q_K,
P_K>=c^K Q_K.                                                 (3.2)
```

### Proposition 3.1 (decoder floor and product-transfer cost)

For every measurable decoder `D`,

```text
P(D(Y^1,...,Y^K)!=Z)>=c^K(1-p_*),
p_*=max_z p_z.                                                (3.3)
```

For every input event `E`,

```text
Q_K(E)<=c^(-K)P_K(E)                         if c>0.          (3.4)
```

#### Proof

Integrate the error indicator against the first inequality in (3.2).  In
the product component, `Z` and `D(Y)` are independent, and

```text
P(Z=D(Y))=sum_z p_z Q_K(D=z)<=p_*.                            (3.5)
```

This proves (3.3).  The second measure inequality in (3.2) gives (3.4).
QED.

At `c=0` there is no domination bridge at all.  At `0<c<1`, an identity
proved with error `epsilon_K` on the actual common-anchor carrier has
product-space content only when `epsilon_K/c^K` is controlled.  In
particular the relation `D=Z` itself cannot beat the chance-error floor in
(3.3).  This is the finite-row counterpart of the product singularity of
the infinite replica carrier.

## 4. What a finite return certificate would have to beat

### Proposition 4.1 (XOR return inequality)

Let `(G_n)_(n in Z)` be a stationary fair sign process.  Suppose signs
`E_(j,n)` are stationary constraint residuals with

```text
P(E_(j,0)=-1)<=epsilon_j.                                  (4.1)
```

If a finite pointwise certificate has the form

```text
G_0G_d=product_(j) product_(ell=1)^(C_j) E_(j,n_(j,ell)),   (4.2)
```

then, writing

```text
delta_d=d_TV(Law(G_0,G_d),Unif({+-1}^2)),                    (4.3)
```

one has

```text
sum_j C_j epsilon_j+delta_d>=1/2.                            (4.4)
```

#### Proof

If the product in (4.2) is negative, at least one residual is negative.
The union bound and stationarity give

```text
P(G_0!=G_d)<=sum_j C_jepsilon_j.                             (4.5)
```

Under the fair product law the mismatch event has probability `1/2`, and
total variation changes it by at most `delta_d`.  Combine the two bounds.
QED.

The displacement `d` may have either sign.  In a mixing process,
`delta_d->0` as `|d|->infinity`.  Hence a moving XOR certificate is useful
only when its total error load tends to zero.

### Proposition 4.2 (Latin return inequality and the span lower bound)

Let `B` have `b>=2` symbols and let a hard Latin recurrence of span `L`
induce the invertible shift-register map

```text
Phi(x_0,...,x_(L-1))=(x_1,...,x_(L-1),phi(x_0,...,x_(L-1))). (4.6)
```

Unused coordinates are simply ignored by `phi`.  If `D` is the least
positive integer with `Phi^D=Id`, then

```text
D>=L.                                                        (4.7)
```

If a stationary process with uniform one-site marginal violates the local
recurrence with probability at most `epsilon`, then for every `n>=1`,

```text
nD epsilon+delta_(nD)>=1-1/b,                                (4.8)
```

where `delta_m` is the total-variation distance of `(X_0,X_m)` from the
uniform product law.

#### Proof

For `0<d<L`, the first coordinate of `Phi^d(x)` is the unrestricted state
coordinate `x_d`.  It cannot equal `x_0` for every state.  Thus no positive
order of `Phi` is below `L`, proving (4.7).

If the recurrence succeeds at anchors `0,...,nD-1`, the state follows
`Phi` for `nD` steps and returns, so `X_(nD)=X_0`.  The union bound gives
`P(X_(nD)!=X_0)<=nD epsilon`.  Under the uniform product pair the mismatch
probability is `1-1/b`; total variation gives the opposite lower bound and
proves (4.8).  QED.

All signed recurrence shapes are first translated so that their minimum is
zero; this changes neither stationarity nor any empirical law.  If a local
Latin relation uses `N` distinct integer sites, its span satisfies

```text
L>=N-1.                                                      (4.9)
```

For a complete `K`-star, `N=1+Ks`, hence (0.10).

### Corollary 4.3 (the exact rate required by the Latin route)

For a sequence of moving Latin recurrences in a mixing process, the
multiple-return argument can close only if

```text
D_K epsilon_K->0.                                           (4.10)
```

Indeed, if (4.10) holds, choose integers `n_K->infinity` so slowly that
`n_KD_Kepsilon_K->0`; then (4.8) contradicts mixing at the escaping signed
gaps `n_KD_K`.  Conversely, `epsilon_K->0` alone supplies no such choice.

The posterior and certificate quantifiers are therefore

```text
posterior:   for every epsilon there is a new K and a new D_K;
certificate: for that D_K there is a new load/order C_K or D_K.           (4.11)
```

After `C_K` or `D_K` is known, passing to a more accurate posterior changes
the decoder and invalidates the old certificate.  The required diagonal is
`C_Ke_K->0` or `D_Ke_K->0`; it is not implied by `e_K->0`.

## 5. A mixing continuous-parity stress model

Fix `s>=2` and `0<a<=1/2`.  Let `Theta` be uniform on `[-a,a]`.
Conditionally on `Theta=theta`, let the complete arms `Y^j`, `j>=1`, be
iid on `{+-1}^s` with

```text
P(Y^j=y|theta)=2^(-s)(1+theta product_(i=1)^s y_i).           (5.1)
```

All proper arm marginals are fair product and independent of `Theta`; the
barycenter of (5.1) is fair product.  Taking iid copies of the whole
construction over ordinary time produces an equivariant Bernoulli kernel.
Thus the anchor, every role process, and the full joined process are mixing
of all orders.

Put

```text
C_j=product_i Y_i^j,       Z=sign(Theta),                       (5.2)
```

where the zero event is null.  Given `Theta=theta`, the `C_j` are iid signs
of mean `theta`.

### Proposition 5.1 (the exact decoder scale is polynomial)

For odd `K`, the Bayes decoder of `Z` is

```text
D_K=Maj_K(C_1,...,C_K).                                      (5.3)
```

Its error `e_K` satisfies, for all sufficiently large odd `K`,

```text
1/(16a sqrt K)<=e_K<=sqrt(pi/2)/(a sqrt K).                   (5.4)
```

#### Proof

For an observed vector with more plus than minus signs, the likelihood at
every `theta>0` is larger than the likelihood at `-theta`; the reverse
holds for a negative majority.  Symmetry of the prior proves Bayes
optimality.  Therefore

```text
e_K=a^(-1)int_0^a P_theta(sum_(j<=K)C_j<0)dtheta.              (5.5)
```

Hoeffding bounds the integrand by `exp(-Ktheta^2/2)`.  Extending the
integral to infinity proves the upper bound.

For the lower bound compare the `K`-fold sign law of mean `theta` with the
fair product law.  For `0<=theta<=1/2`, its one-coordinate relative entropy
to fair is at most `theta^2`; Pinsker therefore gives total variation at
most `theta sqrt(K/2)`.  When `theta<=1/(4sqrt K)`, this is below `1/4`.
Under the fair law a negative majority has probability `1/2`, so throughout
that interval its probability under mean `theta` is at least `1/4`.
Integrating an interval of length `1/(4sqrt K)` in (5.5) gives the lower
bound.  QED.

This stress model supplies a special finite secret for which no alternative
decoder can beat the lower bound, since (5.3) is Bayes optimal.

## 6. Coalition decoding is not a bounded rolewise operation

Under the independent-role law let

```text
U_i=(Y_i^1,...,Y_i^K) in G={+-1}^K,        1<=i<=s,            (6.1)
```

be independent uniform vectors.  Then

```text
F_K(U_1,...,U_s)
 =Maj_K(U_1 times ... times U_s),                            (6.2)
```

where multiplication is componentwise.  Given any proper role coalition,
one missing uniform vector makes the componentwise product uniform.
Consequently `F_K` is a fair exact secret independent of every proper role
coalition: it is an orthogonal-array decoder on the product space.

This positive statement still does not make it Latin.

### Proposition 6.1 (exact exponential Schmidt rank)

For odd `K`, the flattening of `F_K` across the cut

```text
U_1 | (U_2,...,U_s)                                         (6.3)
```

has rank exactly

```text
2^(K-1).                                                     (6.4)
```

Hence every exact representation

```text
F_K=sum_(ell=1)^R a_ell(U_1)b_ell(U_2,...,U_s)                (6.5)
```

has `R>=2^(K-1)`.  In particular, if `F_K` factors through a finite
role-one quotient `alpha_1:G->A_1`, then

```text
|A_1|>=2^(K-1).                                               (6.6)
```

The same lower bound applies to a rolewise Latin refinement followed by a
coarse output map.

#### Proof

The product of roles `2,...,s` is a uniform vector `V in G`.  The flattened
kernel is

```text
M_K(u,v)=Maj_K(uv).                                          (6.7)
```

On the Walsh characters of `G`, convolution by this kernel has eigenvalues
the Fourier coefficients of majority.  Write `K=2n+1`.  For
`|S|=2j+1`,

```text
hat(Maj_K)(S)
 =(-1)^j [binom(2n,n)/2^(2n)]
          [binom(n,j)/binom(2n,2j)],                          (6.8)
```

and every even-level coefficient is zero.  Formula (6.8), obtained by
grouping the Walsh sum by Hamming weight (or one finite-difference
calculation), is nonzero for every odd `S`.  There are `2^(K-1)` odd
subsets, proving (6.4).  Rank subadditivity gives (6.5).

If a kernel factors through `alpha_1`, its rows assume at most `|A_1|`
different values and its matrix rank is at most `|A_1|`; this proves
(6.6).  Any rolewise Latin refinement followed by a coarse map is such a
factorization.  QED.

There is a canonical Latin refinement, but it displays the opposite
problem.  Define

```text
L_K(U_1,...,U_s)=U_1 times ... times U_s in G.                (6.9)
```

This is an `s`-ary group quasigroup on `2^K` symbols and

```text
F_K=Maj_K o L_K.                                             (6.10)
```

Under the actual common-anchor law of Section 5, `L_K` is the complete
syndrome vector `(C_1,...,C_K)`.  For either anchor sign and every chosen
codeword `w_Z in G`,

```text
P(L_K=w_Z|Z)<=((1+a)/2)^K.                                  (6.11)
```

Indeed each conditional coordinate probability is at most `(1+a)/2`,
even before averaging over `Theta` of the specified sign.  Thus the exact
Latin output becomes less, not more, like a fixed anchor output as `K`
grows.  The majority quotient has the small error (5.4), but its coordinate
sections have fibers of size `2^(K-1)` and are not invertible.

Combining (5.4) with the physical lower bound (0.10), every Latinized
return whose local relation predicts the anchor sign from the `K` complete
arms, and which retains that physical support, satisfies

```text
D_Ke_K>=(Ks)/(16a sqrt K)=(s/(16a))sqrt K.                    (6.12)
```

This is an exact moving-circuit obstruction to the limit exchange in
(4.11).  It is independent of the still larger exponential quotient lower
bound (6.6).

## 7. Common shifts and Sidon support

The return obstruction is also visible before any information estimate.
A finite set `S subset Z` is oriented Sidon if every nonzero oriented
difference `x-y`, `x,y in S`, determines the ordered pair `(x,y)`.

### Proposition 7.1 (a common translate has at most one collision)

If `S` is oriented Sidon and `t!=u`, then

```text
|(S+t) intersection (S+u)|<=1,                               (7.1)
```

and hence

```text
|(S+t) triangle (S+u)|>=2|S|-2.                              (7.2)
```

There are arbitrarily separated sets of every prescribed finite size with
this property.

#### Proof

Two distinct intersection points would give two different ordered pairs in
`S` with the same nonzero difference `u-t`, contradicting the Sidon
property.  This proves (7.1)--(7.2).

For existence take zero together with distinct powers of four.  Equality

```text
4^a-4^b=4^c-4^d,       a>b, c>d,                             (7.3)
```

first gives `b=d` by the 2-adic valuation and then `a=c`.  A difference
from zero cannot equal a difference of two positive powers: after removing
the common power of four it would assert that `4^k-1` is a power of four.
A common large integer dilation makes the minimum gap arbitrarily large.
QED.

Group `Ks` nonzero Sidon sites into `K` typed rows and adjoin the common
anchor zero.  This gives fully pairwise-separated signed time diagrams in
which no two distinct common translates align more than one physical cell.
Independent rolewise translations could align several typed shares, but a
single `Z`-action supplies only one common translation.

Proposition 7.1 is a geometry stress, not a claim that a hypothetical bad
row sequence must have Sidon differences.  It proves that pairwise
separation and one-generator notation alone do not force the overlap needed
by a bounded return certificate.

## 8. Quantifier, provenance, and status audit

1. Proposition 1.1 uses only finitely many ordered row limits and then one
   ordinary diagonal.  All displayed physical times are powers of the same
   `T`, and their absolute pairwise gaps diverge.  Negative times require
   only invertibility.
2. The threshold `t` is fixed before `K` grows.  It is not selected from a
   moving empirical law.  Avoiding the countable finite-sample atom set is
   used only to pass (2.6) through the physical graph approximation.
3. The rate (2.7) belongs to one specially chosen nontrivial factor of the
   directing kernel.  It is not claimed for every preassigned finite
   secret, whose Bayes rate may be arbitrarily slow.
4. The R-117 coefficient `c^K` is used as a positive measure component,
   not as a Hellinger-to-composite testing shortcut.  Equation (3.3) is a
   lower bound, while (3.4) is the exact price of product-space transfer.
5. A joint coalition decoder is never replaced by a product of one
   observable per role.  Proposition 6.1 quantifies that replacement by an
   exact rank lower bound.
6. The Latin order `D` and the XOR load `C` are computed only after a finite
   decoder and its physical support are fixed.  Improving the decoder
   changes those data; no invalid diagonal freezes the old certificate.
7. The Bernoulli model in Sections 5--6 is a countermodel only to an
   abstract replica-to-return inference.  It is not offered as a
   one-generator off-diagonal counterexample.  The genuine provenance in
   Sections 1--2 remains an additional constraint which a future positive
   theorem may exploit.
8. The return inequalities concern ordinary correlations at signed gaps.
   They would contradict twofold mixing only after producing gaps whose
   absolute values diverge and certificate-weighted errors tending to zero.

**Status.**  Completed a rate-controlled same-`T` posterior decoder, the
canonical common-component price, exact XOR/Latin return inequalities, the
span/order lower bound, and an explicit mixing orthogonal-array stress with
Bayes error `Theta(K^(-1/2))` and Schmidt rank `2^(K-1)`.  The proposed
posterior-return route remains blocked at a sharply stated origin-sensitive
condition: prove a rolewise return whose load is small compared with the
new decoder error, uniformly despite the growing physical support.  Merely
choosing decoder accuracy after a previously computed certificate is not a
legal quantifier order.
