# R-241: IP localization of replica clouds and the finite-sum/duplication gap

## 0. Outcome

Let `r>=3` be a least failed mixing order, put `s=r-1`, and normalize a
bad row as

```text
v_n=(t_1(n),...,t_s(n)) in Z^s,       t_0(n)=0,
delta(v_n):=min_(0<=i<j<=s)|t_i(n)-t_j(n)| -> infinity.       (0.1)
```

After ordinary subsequence selection, its graph joinings converge to a
nonproduct joining `lambda` whose proper marginals are product.  R-235 and
R-237 show that every finite number `q` of conditional replicas of
`lambda` is an honest, fully separated off-diagonal cluster and that their
empirical cloud strongly decodes one fixed nonzero response `g`.

This note tests whether IP, idempotent, or Milliken selection can turn that
growing cloud into a fixed two-point obstruction.  The answer from the
available identities is negative, for a precise algebraic reason:

```text
replication:  duplicate q remote role blocks over one common anchor;
finite sum:   compose q graph actions on the same r coordinates.          (0.2)
```

These operations have opposite asymptotics.  If

```text
H_v(x)=product_(i=1)^s f_i(T^(v_i)x),
c_g(v)=int conjugate(g) H_v dmu,                               (0.3)
```

where the `f_i` are the full-coalition tensor supplied by R-235, then

```text
c_g(v_n) -> ||g||_2^2>0.                                      (0.4)
```

Nevertheless, for every fixed `q` and every `epsilon>0`, one can choose an
ordinary fully separated `q`-replica cloud which has the R-235 decoder law
to accuracy `epsilon` and simultaneously satisfies

```text
|c_g(sum_(j in F)v_(n_j))|<epsilon
             for every F subset [q] with |F|>=2.               (0.5)
```

Thus no fixed finite block-sum relation is forced by the exact replica
decoder.  Formula (0.5) is not a coloring counterexample: it follows from
the actual cyclic graph action.  In nested ordinary limits,

```text
R_(v_i+v_j)Delta_r = R_(v_i)R_(v_j)Delta_r -> mu^r,             (0.6)
```

whereas the replica joining retains the common anchor and converges to
`mu(dx) product_j kappa_x(dy^j)`.

The Stone--Cech statement is equally sharp.  A bad finite-sums tree
survives at a fixed threshold exactly when the bad level set belongs to an
off-diagonal idempotent, equivalently when it contains a root-proper IP
set.  At a least failed order every such idempotent is annihilated after a
second graph action.  Hindman and Milliken can homogenize a block tree but
cannot prescribe its bad color; here their height-one refinement is forced
to be good.

Soft channels quantify the loss.  On a common one-dimensional mode with
multiplier `rho_j`, a sum over `F` has multiplier
`product_(j in F)rho_j`.  A fixed threshold survives all finite sums only
when the infinite product has a positive lower bound.  Constant soft noise
`0<|rho|<1` gives `|rho|^|F|`.  Parallel majority can overcome this only by
using growing joint arity.  In the binary star its error is
`exp(-q rho^2/2)`, but every role-local two-factor statistic still has norm
at most `|rho|`, and the exact joint-majority matrix has separation rank
`2^(q-1)`.

Finally, every ultrafilter statement which really yields a nonzero
coefficient of two **fixed** observables along an escaping additive root
does give an ordinary bad sequence, by a one-line neighborhood
diagonalization.  None of the present constructions meets that hypothesis:
before decoding the observables have growing support, while after strong
decoding the fixed target `g` is killed by ordinary twofold mixing.

No counterexample to multiple mixing is claimed.  The conclusion is that
IP localization, finite-replica majority, and ordered-sum identities do not
perform the missing arity descent without a new origin-sensitive
localization or congruence theorem.

---

## 1. Setup from the least failed row

Pass to a subsequence for which

```text
Delta_(v_n):=(Id,T^(t_1(n)),...,T^(t_s(n)))_*mu -> lambda      (1.1)
```

ordinarily on a countable determining algebra.  Minimality of `r` gives

```text
(pi_J)_*lambda=mu^J             for every proper J subset [r]. (1.2)
```

Disintegrate over role zero,

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s.                (1.3)
```

R-235 supplies bounded centered real `f_1,...,f_s` such that, with

```text
psi(y)=product_(i=1)^s f_i(y_i),
g(x)=int psi(y)dkappa_x(y),                                    (1.4)
```

the function `g` is bounded, centered, and nonzero.  Equations (1.1) and
(1.4) give (0.4).

For `v=(v_1,...,v_s)` and an `r`-fold self-joining `nu`, set

```text
R_v nu=(Id,T^(v_1),...,T^(v_s))_*nu.                            (1.5)
```

Then

```text
R_uR_v=R_(u+v)                                                  (1.6)
```

exactly.  This is the semigroup law relevant to coordinatewise sums.

There is a different operation in the replica theorem.  For fixed `q`, it
keeps one copy of `x` and creates `q` distinct remote blocks:

```text
lambda^[q](dx,dy^1,...,dy^q)
 =mu(dx) product_(j=1)^q kappa_x(dy^j).                         (1.7)
```

It is an honest ordinary off-diagonal cluster on `1+qs` pairwise separated
times.  If

```text
A_q=q^(-1)sum_(j=1)^q psi(Y^j),                                (1.8)
```

then

```text
||A_q-g(X)||_2^2
 =q^(-1)(||psi||_2^2-||g||_2^2).                               (1.9)
```

The dimension of (1.7) grows with `q`; (1.5) always acts on the same `r`
coordinates.  Confusing these two operations is the proposed IP descent.

### 1.1 Off-diagonal closure

The root forms on `Z^s` are

```text
ell_(ij)(v)=v_j-v_i,       v_0=0,       0<=i<j<=s.              (1.10)
```

There are `r!` open Weyl chambers, according to the order of
`0,v_1,...,v_s`.  Thin `(v_n)` to one chamber.  Every root then has a fixed
sign, and for every nonempty finite `F`,

```text
|ell_(ij)(sum_(n in F)v_n)|
 =sum_(n in F)|ell_(ij)(v_n)|.                                 (1.11)
```

Consequently all finite-sums tails are uniformly off diagonal.  Every IP
or block argument below is made only after this check.  An arbitrary IP set
in `Z^s` may lie on a collision hyperplane and is irrelevant.

---

## 2. Ordered sums of a pure joining

The next lemma is the exact reason finite sums lose the response.

> **Lemma 2.1 (ordinary second-action annihilation).**  Suppose `nu` is an
> `r`-fold self-joining all of whose proper marginals are product, and
> `(u_n)` satisfies `|u_(n,i)|->infinity` for `1<=i<=s`.  Then
> ```text
> R_(u_n)nu -> mu^r                                                   (2.1)
> ```
> ordinarily.

**Proof.**  Let `V_nu:L^2(mu^s)->L^2(mu)` be conditional expectation from
roles `1,...,s` to role zero.  The remote marginal of `nu` is `mu^s`, so
this is a contraction.  On product tests the required integral is

```text
<conjugate(f_0),
 V_nu(U^(u_(n,1))f_1 tensor ... tensor U^(u_(n,s))f_s)>.        (2.2)
```

The tensor in (2.2) converges weakly in `L^2(mu^s)` to
`product_i(int f_i)dmu` times the constant tensor.  Indeed, testing on an
elementary tensor separates into `s` ordinary two-point correlations, and
mixing applies to each because every `|u_(n,i)|` escapes.  Since
`V_nu 1=1`, (2.2) converges to the product of all means.  Product tests
determine the joining.  QED.

Apply the lemma to `nu=lambda`.  For each fixed `i`, continuity of the
fixed graph action and (1.1) give

```text
lim_(j->infinity) R_(v_i+v_j)Delta_r=R_(v_i)lambda.             (2.3)
```

Then Lemma 2.1 gives the **ordinary iterated** limit

```text
lim_(i->infinity)lim_(j->infinity)
 R_(v_i+v_j)Delta_r=mu^r.                                     (2.4)
```

More generally, every nested sum of `k>=2` independent row indices has
product limit: the innermost action creates `lambda`, the next kills it,
and every remaining `R_v` fixes `mu^r`.  In particular,

```text
lim_i lim_j c_g(v_i+v_j)=0.                                   (2.5)
```

Equation (2.5) does not assert anything about `c_g(2v_i)`, an arbitrary
coupled diagonal `j=j(i)`, or a uniform mixing rate over all pairs.  It is
an ordered-limit statement, and that is exactly the order licensed by the
replica construction.

### 2.1 Replica clouds with every nonsingleton sum small

> **Theorem 2.2 (finite cloud/sum separation).**  Fix `q`, a finite family
> of bounded tests of the `q`-replica law, `epsilon>0`, and a requested
> physical gap `D`.  There are late indices `n_1<...<n_q` such that:
>
> 1. the `1+qs` physical times of the cloud are pairwise more than `D`
>    apart;
> 2. all chosen tests differ from their values under (1.7) by less than
>    `epsilon`;
> 3. `|c_g(v_(n_j))-||g||_2^2|<epsilon` for all `j`;
> 4. for every `F subset [q]` with `|F|>=2`,
>    ```text
>    |c_g(sum_(j in F)v_(n_j))|<epsilon.                        (2.6)
>    ```

**Proof.**  Evaluate the nested limits in the same order as in R-235/R-237.
The cloud tests converge to (1.7).  A singleton test in (3) converges by
(1.1).  For every one of the finitely many nonsingleton sets `F`, the
corresponding sum test has limit zero by (2.3)--(2.5), with variables not
in `F` simply absent.  Choose the indices successively far enough that all
finitely many requirements hold.  At each step only finitely many physical
times have been chosen, while every new root escapes; impose the gap `D`
as one more requirement.  No limits are interchanged.  QED.

Taking the decoder-error test in (2) and then choosing `q->infinity`,
`epsilon_q->0`, gives honest physical functions `B_q` with

```text
B_q -> g strongly in L^2,                                    (2.7)
```

while every nonsingleton coordinatewise sum within the `q`-th cloud has
vanishing `c_g`-correlation.  Thus even a fixed genuinely additive rule
allowed to inspect all `2^q-q-1` nonsingleton subsets cannot infer a bad
sum from that finite cloud.

---

## 3. Stone--Cech and the exact survival hypothesis

Let `C` be the Weyl chamber selected in Section 1 and let `S=C intersection
Z^s`, with coordinatewise addition.  An ultrafilter `p in beta S` is
**off diagonal** if

```text
{v:delta(v)>R} in p                    for every R.             (3.1)
```

For `A subset S`, the following are equivalent.

1. `A` contains `FS(w_n)` for a root-proper sequence `(w_n)`.
2. There is an off-diagonal idempotent `p+p=p` with `A in p`.

The forward implication takes an idempotent in

```text
intersection_N closure(FS(w_n:n>=N)) subset beta S.            (3.2)
```

For the converse, the usual `A^*` recursion is performed inside the
members (3.1); the fixed chamber prevents root cancellation.  This is the
R-236 IP/idempotent lemma with all `r choose 2` roots included.

For `B_eta={v:|c_g(v)|>=eta}`, therefore,

```text
fixed-threshold finite-sums survival
  <=> B_eta belongs to an off-diagonal idempotent
  <=> B_eta contains a root-proper IP set.                      (3.3)
```

At a least failed order, (3.3) cannot occur.  Indeed, extend (1.5) to
`beta S`.  If `p` were such an idempotent, then

```text
nu=R_pDelta_r                                                     (3.4)
```

would have every proper marginal product by minimality and (3.1).
Lemma 2.1 gives `R_pnu=mu^r`, whereas idempotency gives
`R_pnu=R_(p+p)Delta_r=nu`.  Hence `nu=mu^r`, and the `p`-limit of the
centered coefficient is zero, contradicting `B_eta in p`.

This is stronger than saying that an arbitrary sparse bad set happens not
to contain an IP set: both the idempotent and its entire finite-sums hull
remain in the off-diagonal chamber.

### 3.1 When an ultrafilter conclusion becomes an ordinary contradiction

> **Lemma 3.1 (ordinary extraction).**  Let `h:S->Z` be additive, let
> `{v:|h(v)|>N} in p` for every `N`, and let `F,G in L^2_0(mu)` be fixed.
> If
> ```text
> p-lim_v <F,U^(h(v))G>=L !=0,                                  (3.5)
> ```
> then there is an ordinary sequence `v_n` with `|h(v_n)|->infinity` and
> `<F,U^(h(v_n))G>->L`, contradicting mixing.

**Proof.**  Choose `v_n` in the intersection of
`{|h|>n}` and `{|<F,U^hG>-L|<1/n}`, both members of `p`.  QED.

The same diagonal selection works for a joining on a standard probability
space by using a countable determining algebra.  Thus Stone--Cech notation
is not the obstruction.  What is missing is (3.5) for two fixed observables
and one escaping root.  A `p`-limit of moving cloud statistics, changing
tensor powers, or changing majority functions does not meet the lemma.

---

## 4. Hindman--Milliken trees do not identify replication with addition

Write `FIN` for the nonempty finite subsets of `N`, ordered by
`E<F` when `max E<min F`.  The row map

```text
sigma(F)=sum_(n in F)v_n                                      (4.1)
```

takes ordered union to coordinatewise addition.  A block sequence
`F_1<F_2<...` generates the strong finite-unions tree

```text
{sigma(union_(k in K)F_k): empty != K finite}.                 (4.2)
```

Hindman's theorem homogenizes the nodes of (4.2).  The
Milliken--Taylor refinement says that for each fixed height `d`, a finite
coloring of ordered `d`-tuples of nodes admits a block subtree on which all
height-`d` patterns have one color.  A fusion can stabilize any prescribed
countable list of finite tests, one height at a time.

There are two decisive limitations.

* Neither theorem prescribes the color.  By (3.3), a height-one subtree at
  a nonzero threshold cannot be bad; the homogeneous block subtree is good.
* A replica test colors ordered nodes `(E_1,...,E_q)` by a moment on `q`
  separate role blocks.  A sum test colors their union by
  `c_g(sigma(E_1 union ... union E_q))`.  Milliken makes each coloring
  regular but supplies no identity between the two colors.

Concretely, the two functions are of the forms

```text
int h(x) product_(j=1)^q
  Psi_j((T^(sigma(E_j)_i)x)_(i<=s)) dmu(x),                    (4.3)

int conjugate(g(x)) product_(i=1)^s
  f_i(T^(sum_j sigma(E_j)_i)x)dmu(x).                          (4.4)
```

Expression (4.3) duplicates remote coordinates and preserves one anchor;
(4.4) composes powers on each role.  Even for sign observables,
`H_uH_v` is generally not `H_(u+v)`.  Theorem 2.2 shows that the replica
color in (4.3) can be arbitrarily close to its bad limit while every
nonsingleton union color in (4.4) is arbitrarily close to zero.

For completeness, repeated block refinement at thresholds `2^(-n)` gives
a block sequence `(w_n)` with

```text
sup_{empty != F subset {n,n+1,...} finite}
 |c_g(sum_(k in F)w_k)| ->0.                                  (4.5)
```

This is a standard fusion of the R-236 good-IP theorem: at stage `n`
refine the remaining block tail so its full finite-sums set is below
`2^(-n)`, choose the next first block, and continue.  It has no quantitative
rate and no bound on the arities of the new blocks.

---

## 5. Exact soft attenuation under finite sums

There is one setting in which finite-sum survival can be computed rather
than guessed.  Suppose graph composition induces contractions `Q_v` on one
fixed Hilbert space,

```text
Q_(u+v)=Q_uQ_v,                                                (5.1)
```

and a common unit vector `e` obeys

```text
Q_(v_j)e=rho_j e,             0<|rho_j|<=1.                    (5.2)
```

Then exactly

```text
Q_(sum_(j in F)v_j)e=(product_(j in F)rho_j)e.                 (5.3)
```

In modulus, a fixed positive floor survives every finite sum precisely when

```text
inf_(F finite) product_(j in F)|rho_j|>0
 <=> product_(j=1)^infinity |rho_j|>0
 <=> sum_j -log|rho_j|<infinity.                              (5.4)
```

When the multipliers approach one, the last condition is equivalent to
summable total attenuation `sum_j(1-|rho_j|)<infinity`.  A constant soft
mode `rho_j=rho`, `0<|rho|<1`, instead gives

```text
|rho|^|F| ->0.                                                (5.5)
```

Thus a common hard/idempotent mode, or asymptotically summable noise, is an
exact sufficient hypothesis for finite-sums survival.  It is extra
structure, not a consequence of conditional replicas.  In the stationary
same-cluster situation, (5.5) is the generic soft alternative; a surviving
idempotent component would be the new hard factor which Section 3 rules out
for the pure off-diagonal joining.

The R-236 dissociated Riesz product makes (5.5) literal.  For
superlacunary frequencies `v_j` it has

```text
phi(sum_(j in F)v_j)=alpha^|F|.                                (5.6)
```

If `w_k=sum_(j in E_k)v_j` are disjoint block sums, then

```text
phi(sum_(k in K)w_k)=alpha^(sum_(k in K)|E_k|).                (5.7)
```

Block formation worsens rather than repairs attenuation.  The example is a
positive-definite/WAP stress, not a mixing triple correlation; its purpose
is to show that positivity supplies no missing lower bound in (5.4).

---

## 6. Majority and information amplification

The sharp binary audit uses a fair sign `X` and, conditional on `X`, iid
pairs

```text
Z_j=XY_jE_j,       E E_j=rho,       0<|rho|<1.                 (6.1)
```

The joint empirical statistic satisfies

```text
S_q=q^(-1)sum_jY_jZ_j,
||S_q-rho X||_2^2=(1-rho^2)/q.                                (6.2)
```

For odd `q`, joint majority `D_q=sgn(rho)sgn(sum_jY_jZ_j)` has

```text
P(D_q!=X)<=exp(-q rho^2/2).                                   (6.3)
```

So amplification is genuine.  It consumes both role bundles and `2q`
coordinates.

### 6.1 Role-local noise stability does not amplify

For arbitrary `F(Y_1,...,Y_q)` and `G(Z_1,...,Z_q)`, Walsh expansion gives

```text
E[XFG]=sum_(|A| odd)rho^|A| Fhat(A)Ghat(A),                    (6.4)
```

and hence

```text
|E[XFG]|<=|rho| ||F||_2||G||_2.                               (6.5)
```

The constant is exact at level one and is independent of `q`.  Separate
majorities converge to the Gaussian noise stability

```text
(2/pi)arcsin(rho),                                            (6.6)
```

whose modulus is strictly below `|rho|` for `0<|rho|<1`.  Thus no pair of
role-local functions, even functions of arbitrarily large bundles,
amplifies the top channel.

There is also an exact tensor-rank obstruction.  Put

```text
M_q(y,z)=Maj_q(y_1z_1,...,y_qz_q),       q odd.                 (6.7)
```

As a `2^q by 2^q` matrix, this is a group-circulant matrix on
`{+-1}^q`.  Its character eigenvalues are `2^q` times the Fourier
coefficients of majority.  For `k=|A|` odd,

```text
Majhat_q(A)=(-1)^((k-1)/2)
 [C((q-1)/2,(k-1)/2)/C(q-1,k-1)]
 [C(q-1,(q-1)/2)/2^(q-1)],                                   (6.8)
```

and the even coefficients vanish.  Hence exactly `2^(q-1)` eigenvalues are
nonzero:

```text
rank M_q=2^(q-1).                                              (6.9)
```

Any exact representation `M_q=sum_(l<=L)F_l(y)G_l(z)` therefore needs
`L>=2^(q-1)`.  The successful majority decoder is not a hidden fixed-rank,
two-role statistic.

### 6.2 Serial attenuation costs exponential arity

After `k` serial BSC layers with multiplier `alpha`, one observation has
effective correlation

```text
theta_k=alpha^k.                                               (6.10)
```

For `q_k` conditionally independent observations, majority gives error at
most `exp(-q_k theta_k^2/2)`.  Conversely, the relative entropy between one
observation under `X=1` and `X=-1` is

```text
theta_k log((1+theta_k)/(1-theta_k))=2theta_k^2+O(theta_k^4).  (6.11)
```

For `q_k` replicas it multiplies by `q_k`; Pinsker's inequality then shows
that if `q_k theta_k^2->0`, the optimal error tends to `1/2`.  Reliable
amplification therefore requires arity on the scale

```text
q_k >> |alpha|^(-2k).                                         (6.12)
```

Parallel branching can defeat soft attenuation only by retaining
exponentially many leaves.  Collapsing the tree to one coordinatewise sum
selects one serial path and restores (5.5).

---

## 7. Two adversarial Bernoulli tests

### 7.1 Genuine superlacunary scalar spikes

Let the Bernoulli shift have two independent fair sign tracks
`(xi_n,zeta_n)`.  Choose positive integers

```text
h_(n+1)>10 sum_(i<=n)h_i,
A_j=h_(2j),       B_j=h_(2j+1),       v_j=(A_j,B_j),            (7.1)
```

and an `l^1` sequence `(w_j)`.  Put

```text
f_0=sum_j w_j xi_(A_j)zeta_(B_j),
f_1=xi_0,       f_2=zeta_0.                                  (7.2)
```

These are centered and bounded, and Walsh orthogonality gives exactly

```text
c(a,b)=int f_0(T^a f_1)(T^b f_2)dmu
      =sum_j w_j 1_((a,b)=v_j).                               (7.3)
```

Unique superlacunary supports imply

```text
c(sum_(j in F)v_j)=0                    whenever |F|>=2.        (7.4)
```

This test does not evade off-diagonal geometry: all rows lie in
`0<A_j<B_j`, and (1.11) shows their complete FS hull is root proper.

Necessarily `w_j->0`; (7.3) is not a fixed-height bad sequence.  A
fixed-height escaping Bernoulli spike family would contradict Bernoulli
mixing of all orders.  The example proves the narrower point required here:
actual scalar stationarity and one-generator origin give no algebraic
identity carrying a generator coefficient to even one two-generator sum.

### 7.2 Moving Bernoulli majority

On the fair one-track Bernoulli shift, for odd `L` define

```text
M_L(t)=sgn(sum_(u=0)^(L-1)xi_(t+u)).                           (7.5)
```

If `d_L/L->delta in [0,1)`, the two normalized window sums have a
bivariate Gaussian limit with correlation `1-delta`.  Therefore

```text
E[M_L(0)M_L(d_L)] -> (2/pi)arcsin(1-delta).                    (7.6)
```

For `d_L>=L` the windows are disjoint and the correlation is exactly zero.
Choose superlacunary `q_m` and odd `L_m` with
`L_m/q_m->lambda in (1,2)`.  Then the moving observables
`F_m=M_(L_m)(0)` satisfy

```text
<F_m,U^(q_m)F_m> -> (2/pi)arcsin(1-1/lambda)>0,
<F_m,U^(2q_m)F_m>=0 eventually.                               (7.7)
```

Thus even ordinary correlations can look bad at a generator and good at
its double in a mixing Bernoulli system when the observable moves with the
scale.  This is not a fixed correlation function and hence not a
counterexample to mixing.  It is the exact warning against applying
ordinary mixing uniformly to growing majority windows.

---

## 8. Strong decoding still gives zero after an escaping translation

The physical decoders from Theorem 2.2 satisfy `B_q->g` strongly.  This
actually makes any proposed congruent-block alignment easy to audit.

> **Lemma 8.1.**  If `B_n->g` in `L^2`, `g` is centered, and
> `|a_n|->infinity`, then
> ```text
> <B_n,U^(a_n)B_n> ->0.                                       (8.1)
> ```

**Proof.**  Unitarity gives

```text
|<B_n,U^(a_n)B_n>-<g,U^(a_n)g>|
 <=(||B_n||_2+||g||_2)||B_n-g||_2.                            (8.2)
```

The right side tends to zero, and ordinary mixing kills the fixed centered
coefficient of `g`.  QED.

Before replacement by `g`, a decoder is a moving `sq`-site cloud.  Its two
role bundles are generally noncongruent.  Superlacunary row times exclude
a common translation between them.  Literal sum-grid alignment does make
two copies congruent, but also moves the common anchor; after freezing the
inner shape, the resulting expression is precisely a coefficient covered
by Lemma 8.1 or ordinary mixing.  Aligning the centers as well is a
tautological translate, not rigidity.

Weighted empirical hardening has conditional variance equal to the
one-arm variance times `sum_j|a_j|^2`.  When that one-arm variance is
positive, convergence to the response forces this sum to zero, so any
bounded number of unshifted shared arms has vanishing total influence.  If
the variance is zero, one arm already equals the response and this is the
separate deterministic hard case.  A positive fraction of aligned noisy
arms can be retained only by translating the centers together, which again
does not produce an escaping two-point coefficient.

---

## 9. Exact sufficient localization theorem and missing hypothesis

The route would close if one could prove the following genuinely new
statement from cyclic origin.

> **Fixed localization hypothesis.**  There are fixed centered
> `F,G in L^2(mu)`, a nonzero `eta`, an additive root
> `h:Z^s->Z`, and an off-diagonal idempotent `p` such that the bad cloud or
> one of its uniformly bounded block-sum compressions implies
> ```text
> {v:|<F,U^(h(v))G>|>=eta} in p.                               (9.1)
> ```

Then Lemma 3.1 extracts an ordinary sequence `|h(v_n)|->infinity` with a
nonzero fixed two-point coefficient, contradicting mixing.  Thus (9.1) is
an exact sufficient condition, and it automatically meets the requirement
that the ultimate limit be ordinary rather than Cesaro or IP.

The present identities supply none of its three essential features:

1. finite-sum badness is not retained; Theorem 2.2 makes every
   nonsingleton sum small inside an arbitrarily accurate decoder cloud;
2. the successful decoder has growing joint tensor rank and support;
3. after strong replacement by the fixed target, every escaping translate
   is zero by Lemma 8.1.

A weaker assertion about a nonzero IP average, an idempotent in an ambient
compact semigroup, mutual information in a growing cloud, or a moving
majority observable is insufficient until it is converted into (9.1).

---

## 10. Status and claims not made

The rigorous implication ledger is

```text
exact q-replica realization + strong cloud decoder
  => nonzero growing-arity common-anchor correlations;

ordered coordinatewise sums of two or more bad rows
  => product in the licensed nested ordinary limit;

Hindman/Milliken refinement
  => a homogeneous block tree whose base correlation is good;

soft serial channel
  => multiplicative attenuation;

parallel majority
  => recovery only with growing joint arity/tensor rank;

fixed off-diagonal two-point ultrafilter coefficient
  => ordinary bad sequence and contradiction.                         (10.1)
```

The first four lines do not imply the fifth.  In particular:

* no claim is made about the coupled diagonal `c_g(2v_n)`;
* no IP set is used without verifying all root forms on its FS hull;
* no Milliken theorem is used to prescribe a color;
* no moving Bernoulli majority is called a fixed-observable obstruction;
* the Riesz product is not called a mixing correlation counterexample;
* the exact replica decoder is not weakened: it really hardens the response,
  but on a support whose arity grows.

The route should be reopened only with a uniform cyclic-origin theorem
which identifies replication with a bounded-complexity additive
compression, or which produces the fixed localization property (9.1).
Absent such a theorem, IP/idempotent selection actively sends the bad
generators to good block sums rather than reducing them to two points.

### Reference for the tree input

Keith R. Milliken, *A Ramsey theorem for trees*, Journal of Combinatorial
Theory, Series A (1979), for the finite-height strong-subtree theorem
underlying the higher-dimensional refinement in Section 4; the height-one
FIN statement used there is Hindman's finite-unions theorem.
