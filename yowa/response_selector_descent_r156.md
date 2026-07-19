# R-156: response selectors, spectral escape, and the synchronized-scale barrier

## 0. Scope and conclusion

Assume that `r>=3` is a least failed order and use the homogeneous reduction
of R-141.  Thus one has a mixing stationary fair-sign process `mu`, one
fixed coordinate sign `G`, and Laurent polynomials

```text
p_m=sum_(a in A_m)u^a,       |A_m|=r,
gap(A_m):=min_(a!=b)|a-b| -> infinity,
muhat(p_m)->rho!=0.                                      (0.1)
```

For a Laurent polynomial `q`, write

```text
chi_q=product_(j in supp(q)) G o T^j,
muhat(q)=int chi_q dmu,
Phi_p(x)_n=chi_(u^n p)(x).                              (0.2)
```

After a subsequence the response factors

```text
nu_m=(Phi_(p_m))_*mu
```

converge locally to the response state `nu` of R-148.  This note determines
exactly what can be extracted if `nu` is nonmixing, has an invariant
selector, or has a compact spectral component.

The positive conclusions are as follows.

1.  In every joint graph limit

    ```text
    eta=lim_m (Id,Phi_(p_m))_*mu,                       (0.3)
    ```

    every centered compact or invariant response variable is killed by
    conditional expectation to the fixed source.  Cylinder pullbacks of
    such a variable are weakly null approximate eigenvectors supported on
    `r` remote source blocks.
2.  A nontrivial invariant response factor supplies one **fixed** Laurent
    character `chi_q` and a number `beta>0` whose complete-row covariance
    is retained on a syndetic set of response shifts.  There are ordinary
    integers `k_j->infinity` and stages `m_j` with

    ```text
    k_j=o(gap(A_(m_j)))
    ```

    such that the two complete rows made from the same fixed source
    cylinder `chi_q` have covariance at least `beta/3`.  Their `2r` block
    anchors are pairwise separated.  General nonmixing of `nu` gives the
    analogous statement for a fixed pair `chi_q,chi_s`, without
    syndeticity.
3.  A finite response character cannot itself be invariant or an
    eigenfunction.  Such a character would turn a fixed source character
    into a unit-modulus least-order row, which is excluded by the audited
    norm-one theorem R-105.  Consequently every surviving invariant
    selector is genuinely soft:

    ```text
    ||E_nu(chi_q | I_nu)||_2<1       for every q!=0.     (0.4)
    ```
4.  The invariant factor is a perfect full-coalition secret in the
    limiting `r`-row joining.  Conditioning on it preserves every proper
    product marginal exactly.  There is an explicit full-support soft
    model, and a sequence of mixing Bernoulli block-factor models converging
    to it, in which all of these conclusions hold and no finite character
    determines the selector.

The exact unresolved operation is therefore visible.  Response convergence
controls

```text
lim_(m->infinity) Cov(F_(m,q),T^k F_(m,q))             (0.5)
```

for each **fixed** `k`, whereas Laurent cancellation needs `k` to be a
difference of two sites of that same `p_m`.  The latter is a synchronized
limit.  Neither the joint graph coupling, the invariant sigma algebra, a
spectral atom, martingale approximation, finite-to-one/equal-entropy graph
origin, nor all fixed-`q` response states supplies this exchange.  The
ordinary descent obtained here doubles the block arity from `r` to `2r`;
it does not produce a binomial or a lower-order correlation.

All exponents below are signed integers.  Multiplying a polynomial by a
monomial only translates its character, so no positivity or ordering of
the original times is used.

---

## 1. The joint graph limit and its Markov operator

Let `Omega={-1,1}^Z`, with shift `S`.  Pass to a further subsequence so that
the joint graph laws

```text
eta_m=(Id,Phi_(p_m))_*mu                              (1.1)
```

converge locally to a stationary coupling `eta` of `mu` and `nu`.  Define
the joining Markov operator

```text
J:L2(nu)->L2(mu),
Jf(x)=E_eta(f(Y)|X=x).                                 (1.2)
```

It intertwines the two shifts.  At the finite stages put

```text
V_m f=f o Phi_(p_m).                                  (1.3)
```

For cylinder functions `a` on the source and `f` on the response,

```text
<a,V_m f>_mu -> <a,Jf>_mu,
||V_m f||_(L2(mu)) -> ||f||_(L2(nu)),
U V_m f=V_m Sf.                                       (1.4)
```

The first two statements are simply convergence of the joint cylinder
law; the last is exact cellular equivariance.

### Proposition 1.1 (compact response variables have zero source shadow)

If `h in L2_0(nu)` satisfies `Sh=lambda h`, `|lambda|=1`, then

```text
Jh=0.                                                  (1.5)
```

In particular `J` kills the centered Kronecker subspace of `nu`.  If
`H` is bounded and `I_nu`-measurable, then

```text
E_eta(H(Y)|X)=int H dnu.                               (1.6)
```

#### Proof

Intertwining gives `U(Jh)=lambda Jh`.  A mixing transformation has no
nonconstant eigenfunctions, including at eigenvalue one, so (1.5) follows.
The Kronecker assertion follows by closed linear span.  For (1.6), subtract
the mean and use (1.5) at `lambda=1`.  QED.

Thus an invariant response selector is independent of the whole fixed
source in the limiting coupling, even though at every finite stage it is a
function of that source.

### Proposition 1.2 (weak-null approximate eigenvectors on `r` blocks)

Let `h in L2_0(nu)` be a unit eigenvector with eigenvalue `lambda`.  There
are response cylinder functions `h_j` and indices `m_j->infinity` such
that

```text
||V_(m_j)h_j||_2 ->1,
V_(m_j)h_j ->0 weakly in L2(mu),
||U V_(m_j)h_j-lambda V_(m_j)h_j||_2 ->0.              (1.7)
```

Moreover `h_j` may be supported on `[-L_j,L_j]` and the indices can be
chosen with

```text
gap(A_(m_j))>j(2L_j+1).                                (1.8)
```

Hence every pullback in (1.7) is a function of exactly `r` mutually remote
source blocks of radius `L_j`.

#### Proof

Choose cylinders `h_j` with `||h_j-h||_(L2(nu))<1/j`.
Then

```text
||Sh_j-lambda h_j||_2<2/j,
||Jh_j||_2<=1/j.                                       (1.9)
```

Fix a countable dense family `(a_l)` in `L2(mu)`.  By (1.4), choose `m_j`
so far out that (1.8) holds, the norm and eigen-defect in (1.7) differ from
their `nu` values by less than `1/j`, and

```text
|<a_l,V_(m_j)h_j>-<a_l,Jh_j>|<1/j,       l<=j.         (1.10)
```

Equations (1.9)--(1.10), density, and uniform boundedness prove (1.7).
The identity

```text
h_j o Phi_(p_m)
```

uses only the sets `a+[-L_j,L_j]`, `a in A_m`; (1.8) makes them disjoint.
QED.

This is a response-specific form of slow spectral escape.  Mixing controls
every one fixed vector, not the moving vectors in (1.7).

---

## 2. An invariant selector gives a syndetic complete-row covariance

Assume that `I_nu` is nontrivial.  Since Laurent characters span
`L2(nu)`, there is a finite Laurent polynomial `q` for which

```text
b=nuhat(q),
g=E_nu(chi_q|I_nu)-b,
beta=||g||_2^2>0.                                      (2.1)
```

Put

```text
c(k)=<chi_q-b,S^k(chi_q-b)>_nu
    =nuhat(q+u^kq)-b^2.                                (2.2)
```

### Lemma 2.1 (uniform interval averages)

One has

```text
lim_(N->infinity) sup_(K in Z)
 |N^(-1)sum_(j=0)^(N-1)c(K+j)-beta|=0.                 (2.3)
```

Consequently, for some `N_0`, every integer interval of length `N_0`
contains a `k` with

```text
c(k)>=beta/2.                                          (2.4)
```

#### Proof

Let `f=chi_q-b`, let `P` be projection onto the invariant subspace, and
put `A_N=N^(-1)sum_(j<N)S^j`.  The mean ergodic theorem gives
`A_Nf->Pf=g` in norm.  For every `K`,

```text
N^(-1)sum_(j<N)c(K+j)=<f,S^K A_Nf>.
```

Since `S^K Pf=Pf`, its distance from `<f,Pf>=beta` is bounded by
`||f||_2 ||A_Nf-Pf||_2`, independently of `K`.  This proves (2.3), and
(2.4) follows.  QED.

The same proof at an eigenvalue `lambda` gives

```text
N^(-1)sum_(j<N) conjugate(lambda)^(K+j)c(K+j)->beta     (2.5)
```

uniformly in `K`, where now `beta=||P_lambda f||_2^2`.

### Theorem 2.2 (ordinary `2r`-block pullback)

There are `k_j->+infinity` and `m_j->infinity` such that

```text
k_j/gap(A_(m_j))->0                                   (2.6)
```

and, with

```text
F_j=chi_(q p_(m_j))
   =product_(a in A_(m_j)) U^a chi_q,                  (2.7)
```

one has

```text
int F_j U^(k_j)F_j dmu-(int F_j dmu)^2 >=beta/3.       (2.8)
```

The `2r` anchors

```text
{a:a in A_(m_j)} union {a+k_j:a in A_(m_j)}           (2.9)
```

are pairwise separated as `j->infinity`; every factor attached to an
anchor is the one fixed cylinder `chi_q`.

#### Proof

Use (2.4) to choose increasing `k_j` with `c(k_j)>=beta/2`.
For this fixed integer `k_j`, response convergence says

```text
muhat(qp_m)->b,
muhat((q+u^(k_j)q)p_m)->nuhat(q+u^(k_j)q).             (2.10)
```

Choose `m_j` so far out that both errors in (2.10) are small enough to
lose at most `beta/6` in the covariance, and also

```text
gap(A_(m_j))>j(k_j+2 diam(supp(q))+1).                 (2.11)
```

Equations (2.2), (2.10), and the character identity give (2.8).
Condition (2.11), together with `k_j->infinity`, proves pairwise block
separation in (2.9).  It also prevents cancellations between distinct
translates of `q`, proving the factorization (2.7).  No relation among the
signs or ordering of the elements of `A_m` was used.  QED.

The theorem is an ordinary diagonal statement, not a density-one or
subsequence-in-`k` conclusion.  Its limitation is arity: it retains two
complete `r`-rows.

### 2.3 Wiener--Fejer averaging does not create a standard detector

The invariant projection in (2.1) can of course be obtained by an honest
Fejer average inside the response system.  Put `f=chi_q-b` and

```text
h_N=N^(-1)sum_(k=0)^(N-1)S^k f.                        (2.15)
```

Then

```text
h_N ->g in L2(nu),
||h_N||_2^2->beta,
||Sh_N-h_N||_2<=2||f||_2/N.                            (2.16)
```

This does not yield one fixed source function.  For each fixed `N`, (1.4)
gives

```text
V_mh_N ->Jh_N weakly as m->infinity,                   (2.17)
```

and Proposition 1.1 gives

```text
Jh_N ->Jg=0 in L2(mu).                                 (2.18)
```

Thus the iterated standard shadow vanishes while the iterated squared norm
tends to `beta`:

```text
lim_N lim_m <a,V_mh_N>=0             for every fixed a,
lim_N lim_m ||V_mh_N||_2^2=beta.                       (2.19)
```

Choosing `m_N` diagonally after the first `N` source tests produces a
weakly null approximate-invariant sequence of norm tending to
`sqrt(beta)`.  It has no strongly convergent nonzero subsequence.  Indeed a
strong limit would be invariant by (2.16), hence constant by ergodicity of
`mu`; centering makes it zero, contradicting the norm limit.

There is also an exact multiplicative ledger.  Before subtracting `b`,

```text
V_m[N^(-1)sum_(k<N)S^k chi_q]
 =N^(-1)sum_(k<N) product_(a in A_m)U^(a+k)chi_q.       (2.20)
```

It averages one **common** shift label across all `r` roles.  Replacing it
by a product of rolewise averages gives

```text
product_(a in A_m) U^a[N^(-1)sum_(k<N)U^k chi_q],      (2.21)
```

which contains `N^r` independently labelled terms.  Only `N` of them have
all labels equal, so the synchronized diagonal has relative mass
`N^(1-r)`.  Wiener--Fejer convergence takes place before this noncontinuous
rolewise factorization; it cannot be passed through (2.21).

This is the precise distinction between an invariant response variable
`H(Y)` and a fixed response character `chi_q(Y)`.  Some fixed character has
a nonzero **projection** onto `H`, which yields (2.2); no fixed character is
equal to `H`, by Proposition 3.1, and a linear combination approximating
`H` is not a product of one function from each remote source role.

### General nonmixing response

If `nu` is merely nonmixing, choose fixed centered cylinder functions
`f,g` and `k_j->infinity` with

```text
|<f,S^(k_j)g>_nu|>=epsilon.                            (2.22)
```

Write their finite Walsh expansions.  After a subsequence, one fixed pair
`q,s` satisfies

```text
|nuhat(q+u^(k_j)s)-nuhat(q)nuhat(s)|>=delta>0.         (2.23)
```

Indeed the left side of (2.22) is a finite linear combination of the
expressions in (2.23), so one term has modulus at least `epsilon/L`, where
`L` is the sum of the absolute expansion coefficients.  Choosing `m_j`
after `k_j` exactly as above gives a retained covariance between

```text
chi_(q p_(m_j))   and   U^(k_j)chi_(s p_(m_j)),        (2.24)
```

whose `2r` anchors are pairwise separated and whose source observables
`chi_q,chi_s` are fixed.  There is no syndetic conclusion without an atom.

---

## 3. Hard finite-character selectors are impossible

The preceding descent is soft.  There is, however, a complete exclusion at
the exact endpoint.

### Proposition 3.1 (no invariant/eigen response character)

For no nonzero finite Laurent polynomial `q` and no `k!=0` can one have

```text
S^k chi_q=zeta chi_q             nu-a.s.,              (3.1)
```

with `|zeta|=1`.  In particular no nonconstant Laurent character is
`I_nu`-measurable, and (0.4) holds.

#### Proof

Both sides of (3.1) are real signs, so `zeta in {+1,-1}`.  Put

```text
s=(1+u^k)q.                                             (3.2)
```

The Laurent ring is an integral domain, so `s!=0`, and (3.1) gives

```text
nuhat(s)=zeta.                                          (3.3)
```

By the response identity,

```text
int product_(a in A_m) U^a chi_s dmu
   =muhat(sp_m)->zeta.                                  (3.4)
```

This is a unit-modulus row correlation of one fixed unit phase at the least
failed order.  Every proper role marginal of its limiting joining is the
product marginal.  The norm-one phase theorem R-105 applies and excludes
(3.4) for a mixing one-generator system.  Hence (3.1) is impossible.

If `chi_q` were `I_nu`-measurable, it would satisfy (3.1) with `k=1` and
`zeta=1`.  Finally equality

```text
||E(chi_q|I_nu)||_2=||chi_q||_2=1
```

would put `chi_q` in `I_nu`; therefore the inequality in (0.4) is strict.
QED.

There is no uniform gap below one in (0.4), and a nontrivial invariant
factor need not contain any finite character.  Replacing strict inequality
by a uniform one, or replacing a soft projection by an invariant character,
would be an unjustified norm-one amplification.

---

## 4. The selector is a perfect full-coalition secret

Let `lambda` be the limiting `r`-row process joining along `A_m`; all of its
proper row marginals are products.  Under `lambda` put

```text
Z_n=product_(i=0)^(r-1)G_n^(i).                        (4.1)
```

Then `Law_lambda(Z)=nu`.  Let `S` denote the invariant-factor coordinate of
`nu`, pulled back through (4.1).

### Proposition 4.1 (conditioning preserves every proper marginal)

For every proper `J subsetneq {0,...,r-1}`, the selector `S` is independent
of the complete role process `(X_i)_(i in J)`.  Consequently, in a regular
disintegration

```text
lambda=int lambda_s dtheta(s),                         (4.2)
```

over `S`, one has, for almost every `s`,

```text
(pi_J)_*lambda_s=mu^J             for every proper J. (4.3)
```

#### Proof

For bounded centered `H(S)`, the conditional expectation

```text
E_lambda(H(S)|(X_i)_(i in J))                          (4.4)
```

is invariant under the diagonal shift on the proper marginal `mu^J`.
That marginal is mixing and hence ergodic, so (4.4) is constant, necessarily
zero.  Thus `S` is independent of every proper coalition.  Apply this to a
countable determining algebra for `S` and for every proper marginal, then
disintegrate, to obtain (4.3) simultaneously.  QED.

For each fixed Laurent character `q`, conditional response coefficients

```text
b_s(q)=int product_i chi_q(x_i) d lambda_s             (4.5)
```

therefore satisfy the same probability interval of R-148, with every
proper moment fixed by `mu`.  The invariant decomposition creates a family
of proper-product joinings; it does not create an unweighted off-diagonal
subsequence realizing any one component.  The slow conditioning weights of
R-121 are exactly what is needed to select a component.

---

## 5. A full-support soft-selector stress model

The following model shows why Proposition 3.1 does not dispose of an
invariant response factor.

Choose a random variable `Theta` with two values, positive weights, and
numbers

```text
-1<t_0!=t_1<1,
rho=E t_Theta !=0.                                     (5.1)
```

Conditional on `Theta=theta`, independently at every `n in Z`, put the
law on `r` fair signs `(X_(0,n),...,X_(r-1,n))` equal to

```text
P_theta(x_0,...,x_(r-1))
 =2^(-r)(1+t_theta product_i x_i).                     (5.2)
```

Let `lambda_soft` be the resulting stationary process joining.

### Proposition 5.1 (soft perfect-secret model)

The model has the following exact properties.

1. Every proper collection of role processes is an iid fair Bernoulli
   product and is independent of `Theta`.
2. For `Z_n=product_i X_(i,n)`, conditional on `Theta=theta`, the process
   `Z` is iid with mean `t_theta`.  Hence

   ```text
   nu_soft=Law(Z)=int Bernoulli(t_theta)^Z dtheta       (5.3)
   ```

   is nonergodic and `E Z_0=rho`.
3. `Theta` is recovered from `Z` by its empirical mean, but for every
   nonzero finite `q`, with `d=|supp(q)|`,

   ```text
   E(chi_q(Z)|Theta)=t_Theta^d,
   ||E(chi_q|I)||_2^2=E t_Theta^(2d)<1.                (5.4)
   ```

   Thus no finite character is a hard selector.
4. For `q=1`, the invariant spectral atom has mass

   ```text
   beta=Var(t_Theta)>0,                                 (5.5)
   ```

   and `Cov(Z_0,Z_k)=beta` for every `k!=0`.

#### Proof

Summing (5.2) over any omitted role kills the parity term and leaves the
uniform law.  Since this law is independent of `theta` and the sites are
conditionally independent, assertion 1 follows.  Summing over the
`2^(r-1)` vectors of a prescribed parity gives
`P(Z_n=z|theta)=(1+t_theta z)/2`, proving 2.  The two Bernoulli component
measures have distinct ergodic means, so the invariant sigma algebra
recovers `Theta`.  Conditional independence gives (5.4), and strictness
uses `|t_theta|<1`.  Finally

```text
E(Z_0Z_k)=E(t_Theta^2),
E Z_0 E Z_k=(E t_Theta)^2,
```

which proves (5.5).  QED.

This model satisfies every static proper-marginal, invariant-secret,
response-interval, and spectral-atom conclusion above.  It deliberately
does not assert cyclic off-diagonal origin.

### Lemma 5.2 (exact noninteractive bound)

Put `tau=max(|t_0|,|t_1|)<1`.  For every block length `N`, every functions

```text
f_i:{-1,1}^N->[-1,1],             0<=i<r,              (5.6)
```

and every centered selector test `psi(Theta)` with `|psi|<=1`,

```text
|E[psi(Theta) product_i f_i(X_i^[N])]|<=tau.            (5.7)
```

Thus `Theta` is recoverable with error tending to zero from the joint
response block `(Z_1,...,Z_N)`, but no product of one local function from
each separate role can recover it with correlation tending to one.

#### Proof

Use Walsh coefficients with respect to the uniform measure on
`{-1,1}^N`.  Conditional on `Theta=theta`, the density of the `r` role
blocks is

```text
product_(n=1)^N(1+t_theta product_i x_(i,n))
 =sum_(A subset [N])t_theta^|A| product_i chi_A(x_i).  (5.8)
```

Therefore

```text
E[psi product_i f_i]
 =sum_(nonempty A)E[psi t_Theta^|A|]
                         product_i hat(f_i)(A).         (5.9)
```

The empty term vanishes because `E psi=0`, and every other coefficient has
modulus at most `tau`.  Holder on the counting measure of subsets gives

```text
sum_A product_i |hat(f_i)(A)|
 <=product_i (sum_A |hat(f_i)(A)|^r)^(1/r)
 <=product_i (sum_A |hat(f_i)(A)|^2)^(1/2)
 <=1.                                                   (5.10)
```

Here `r>=3` (the same estimate works for `r=2`) and the last inequality is
Parseval.  Equations (5.9)--(5.10) prove (5.7).  QED.

This supplies a sharp obstruction to the hoped-for Fejer maneuver.  A
nonlinear likelihood test of the **products** `Z_n` sees the invariant
parameter, while a separated source correlation permits only a product of
rolewise tests.  The latter is an injective-tensor norm, and it stays
strictly below one at every block length.

### Proposition 5.3 (mixing local approximants on one fixed source)

There is one Bernoulli shift and shift-commuting finite-window factor maps
whose mixing output laws converge locally to `lambda_soft`.  All proper
role marginals of every approximant are exactly iid products.

#### Construction and proof

On an independent Bernoulli track let `(B_n)` be iid fair signs.  For a
window radius `L`, form the normalized moving sum

```text
R_(L,n)=(2L+1)^(-1/2)sum_(j=-L)^L B_(n+j)              (5.11)
```

and put `Theta_(L,n)=1_(R_(L,n)>=c)`, where `c` is chosen so that the
Gaussian tail has the desired weight of the second selector value.
For every fixed finite set of `n`'s,

```text
(Theta_(L,n))_n -> (Theta,Theta,...) in law.            (5.12)
```

Indeed the normalized sums at two fixed sites have `L2` difference
`O(L^(-1/2))`, the central limit theorem gives the common Gaussian limit,
and the threshold has zero limiting boundary mass.

At each site use an independent innovation to sample (5.2) with parameter
`t_(Theta_(L,n))`.  The resulting `r`-role process is a finite-window
factor of a Bernoulli shift, hence mixing of all orders.  Summing out a
proper role makes its innovation law uniform independently of the whole
selector field, so every proper role family is exactly iid at every `L`.
Equation (5.12) proves local convergence to `lambda_soft`.

The same construction with only the response coordinate gives mixing
processes converging to (5.3).  If finite-to-one/equal-entropy graph origin
is desired, append the entire source name to the output.  The map

```text
x |-> (x,response_L(x))                                (5.13)
```

is injective and shift equivariant, every output is isomorphic to the one
fixed Bernoulli source, while the limit still contains the new invariant
selector.  Thus graph origin, a fixed mixing source, finite-to-one origin,
and entropy equality do not prevent selector escape.  What (5.13) does not
have is the special homogeneous map `Phi_(p_m)` made from `r` separated
translates of one fixed sign.

For each fixed `L`, source windows at sufficiently distant sites are
disjoint, so the response is strongly mixing.  For every fixed `k`, as
`L->infinity` the two selector windows almost coincide and their response
covariance tends to (5.5).  This is an explicit realization of the
noncommuting limits

```text
lim_L lim_(k->infinity) Cov=0,
lim_(k->infinity) lim_L Cov=beta.                      (5.14)
```

---

## 6. Exact gap classification

For a fixed character `q`, define the complete source row

```text
F_(m,q)=chi_(q p_m).                                   (6.1)
```

The response atom controls the iterated quantities

```text
c(k)=lim_(m->infinity)
 [<F_(m,q),U^kF_(m,q)>-<F_(m,q),1>^2]                 (6.2)
```

for each fixed `k`.  On the other hand, for every fixed `m`, ordinary
mixing of `mu` gives

```text
lim_(|k|->infinity)
 [<F_(m,q),U^kF_(m,q)>-<F_(m,q),1>^2]=0.              (6.3)
```

Laurent cancellation lowers the support only when `k` is an internal
difference of `A_m`, so it needs a diagonal value

```text
k=k_m=a_j(m)-a_i(m).                                   (6.4)
```

Neither (6.2) nor (6.3) estimates (6.4).  Theorem 2.2 is able to choose
`m` only **after** fixing a good `k`; this makes `k=o(gap(A_m))`, prevents
cancellation, and leaves two complete rows.  Choosing (6.4) first loses
response convergence at the moving separation.  Proposition 5.3 shows
that no abstract compactness or mixing-modulus exchange can repair this.

Therefore an actual order-lowering theorem must use a new identity that
couples the selector covariance to same-stage differences of the literal
polynomial `p_m`, or must derive a uniform estimate peculiar to the
simultaneous fixed-`T`, fixed-`G`, sparse-character origin.  Merely
restating that synchronized covariance is nonzero is equivalent in
strength to the missing homogeneous multiple-mixing step.
