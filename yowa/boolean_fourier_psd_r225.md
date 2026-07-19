# R-225: Boolean Fourier PSD, the exact binomial SOS, and the one-law boundary

## 0. Verdict

Let `X=(X_n)_(n in Z)` be a stationary centered sign process and write

```text
R=F_2[u,u^(-1)],
chi_f(X)=product_(a in supp f) X_a,
muhat(f)=E chi_f.
```

Suppose that `p_m` has `r>=3` separated monomials,
`muhat(p_m)->rho`, and every separated proper moment of order below `r`
tends to zero.  If

```text
p_m q_m=1+u^(N_m),          K_m=wt(q_m),
```

after a harmless monomial normalization, then positive definiteness gives
the following exact inequality for either `sigma in {+1,-1}`:

```text
K_m(1-sigma muhat(p_m))
   >=1-sigma^(K_m) muhat(1+u^(N_m)).                  (0.1)
```

This is not an invocation of a general probability-inequality lemma.  It is
the expansion of an explicit sum of squares in the Boolean Fourier moment
matrix.  All intermediate coefficients cancel algebraically.  The only
surviving entries are the diagonal, the translated `p_m` coefficient, and
the binomial endpoint coefficient.

Since `N_m>=span(p_m)->infinity`, twofold mixing makes the last coefficient
tend to zero.  Taking `sigma=sign(muhat(p_m))` gives the fully quantified
bound

```text
1-|muhat(p_m)|
   >=(1-|muhat(1+u^(N_m))|)/K_m.                     (0.2)
```

Thus a certificate weight bounded by `C` gives only

```text
|rho|<=1-1/C.                                        (0.3)
```

If `K_m->infinity`, (0.2) is compatible with every fixed soft
`0<|rho|<1`, and even with `|muhat(p_m)|->1` provided
`K_m(1-|muhat(p_m)|)` does not tend to zero.  Taking many quotient or
translation variants merely gives the corresponding weighted average of
(0.1); without an additional relation among their error sets it does not
remove the quotient weight.

The inequality is sharp for finite probability laws.  More decisively, for
every one fixed filter `p` and every `|b|<1` there is a centered stationary
mixing finite-state sign process with

```text
muhat(f)=0                 if f notin (p),
muhat(pq)=b^(wt(q)).                                      (0.4)
```

It has `muhat(p)=b`, every proper `p`-submoment is exactly zero, and all
translated sums and all binomial certificates hold in one genuine positive
definite table.  For arbitrarily remote binomial multiples their endpoint
moments tend to zero while `b` stays fixed.  A local Fourier--Gibbs
interpolation strengthens this: any prescribed finite list of proper or
endpoint coefficients can be made **exactly** zero in a centered stationary
mixing process while `muhat(p)=b!=0`, for all sufficiently small `b`.

Consequently no finite PSD matrix whose entries reduce only to those known
moments can force `rho=0`.  The missing origin input is the conjunction of

```text
one fixed law + infinitely many escaping filters + mixing at all those
moving certificate scales.                              (0.5)
```

The fixed-filter stresses change their Markov memory with `p`; their weak
compactness limits need not be mixing.  Conversely, an infinite common
stationary flat-ideal stress exists but keeps a nonzero binomial phase and
is nonmixing.  A successful PSD argument must therefore expose a genuinely
cross-filter coefficient, uniformly in `m`, rather than repeat any finite
one-filter certificate.

## 1. Positive-definite Fourier ledger

For finite Laurent polynomials `a_1,...,a_s`, the matrix

```text
M_(ij)=muhat(a_i+a_j)                                   (1.1)
```

is positive semidefinite, because for arbitrary complex `z_i`,

```text
sum_(i,j) z_i conjugate(z_j) M_(ij)
 =E |sum_i z_i chi_(a_i)|^2>=0.                        (1.2)
```

Stationarity says

```text
muhat(u^t f)=muhat(f).                                 (1.3)
```

Normalize a nonzero row polynomial `p` and a binomial multiple so that

```text
p q=1+u^N,
q=sum_(j=1)^K u^(t_j),                                 (1.4)
```

where the `t_j` are distinct.  Put

```text
Y_j=chi_(u^(t_j)p),             E Y_j=b:=muhat(p).
```

Then the Laurent identity is the pointwise sign identity

```text
product_(j=1)^K Y_j=chi_(1+u^N).                      (1.5)
```

No independence of the `Y_j` is asserted.

If `p` is normalized to have nonzero constant and leading terms, spans add
under multiplication:

```text
span(pq)=span(p)+span(q).                              (1.6)
```

Hence `N>=span(p)`.  Along separated `r`-rows the latter span tends to
infinity, so a centered mixing process satisfies

```text
c_m:=muhat(1+u^(N_m))=<X_0,X_(N_m)> ->0.              (1.7)
```

The same argument applies when the right side of (1.4) is any already
controlled proper separated character: simply replace `c_m` by its known
coefficient.

## 2. The exact Boolean PSD/SOS certificate

Fix `sigma in {+1,-1}` and orient the row signs by

```text
Z_j=sigma Y_j,
P_1=1,
P_j=product_(i<j) Z_i             (2<=j<=K+1).        (2.1)
```

For each `j` consider the Boolean trigonometric polynomial

```text
H_j=(1/2)(1-Z_j)(1-P_j).                              (2.2)
```

Since `Z_j^2=P_j^2=1`,

```text
H_j^2=(1-Z_j)(1-P_j)
     =1-Z_j-P_j+P_(j+1).                              (2.3)
```

Summing (2.3) telescopes before any expectation is taken:

```text
sum_(j=1)^K H_j^2
 =K-1-sum_(j=1)^K Z_j+product_(j=1)^K Z_j.            (2.4)
```

Every term on the left is a quadratic form in a finite principal submatrix
of (1.1).  More explicitly, `H_j` is supported on the four characters

```text
0,  u^(t_j)p,  p sum_(i<j)u^(t_i),
                 p sum_(i<=j)u^(t_i),                 (2.5)
```

with scalar coefficients determined by `sigma`.  Thus (1.2), summed over
these explicit coefficient vectors, gives

```text
0<=E sum_j H_j^2
  =K-1-K sigma b+sigma^K c,                            (2.6)
```

where `c=muhat(pq)`.  Rearrangement proves

```text
K(1-sigma b)>=1-sigma^K c.                            (2.7)
```

This is the promised PSD proof of (0.1).  In particular, none of the
prefix moments `E P_j` has been estimated or declared independent; they
cancel with their two neighboring occurrences in (2.4).

Taking `sigma=sign(b)` in (2.7) gives

```text
K(1-|b|)>=1-sigma^K c>=1-|c|,                         (2.8)
```

which is (0.2).  With an explicit endpoint error `|c|<=epsilon`,

```text
|b|<=1-(1-epsilon)/K.                                 (2.9)
```

### 2.1 What the raw prefix Gram matrix gives

The unit vectors `P_1,...,P_(K+1)` themselves have adjacent inner product
`sigma b` and endpoint inner product `sigma^K c`.  The angular metric on
unit vectors, applied successively along this Gram chain, gives

```text
arccos(sigma^K c)<=K arccos(sigma b),                 (2.10)
```

and hence

```text
sigma b<=cos((1/K)arccos(sigma^K c)).                 (2.11)
```

For `c=0` this is `sigma b<=cos(pi/(2K))`.  It is weaker than the linear
bound `sigma b<=1-1/K` from the Boolean SOS.  The distinction is useful:
ordinary vector Gram positivity forgets that all the vectors are sign
characters, while (2.2)--(2.4) uses that exact Boolean multiplication.

### 2.2 Many certificate variants

Suppose `q^(a)` are finitely many selectors, with weights `K_a`, and let

```text
p q^(a)=h_a,                c_a=muhat(h_a).            (2.12)
```

Applying (2.7) separately and summing with arbitrary weights
`lambda_a>=0` gives the exact family inequality

```text
(sum_a lambda_a K_a)(1-sigma b)
 >=sum_a lambda_a(1-sigma^(K_a)c_a).                  (2.13)
```

If every `c_a=o(1)`, its right-to-left ratio is a weighted average of
`1/K_a`; it is at most `1/min_a K_a`.  Thus mere replication, translation,
or use of longer binomial multiples does not improve the best individual
certificate.  An improvement would have to use additional cross-products
between different certificates and prove that those cross-products are
proper separated moments.  Sections 4 and 5 give exact stresses for every
finite attempt of that kind.

## 3. Sharpness of the surviving coefficient-only inequality

The linear inequality (2.7) is optimal if the only specified data are the
`K` equal one-coordinate means and the product mean.

Let `d in [-1,1]`.  On `{+1,-1}^K` put mass

```text
(1+d)/2       on the all-plus vector,
(1-d)/(2K)    on each of the K vectors with exactly one minus.  (3.1)
```

Then for every coordinate `Z_j`,

```text
E Z_j=1-(1-d)/K,
E product_j Z_j=d.                                   (3.2)
```

Therefore equality holds in

```text
K(1-E Z_j)=1-E product_j Z_j.                         (3.3)
```

This is an actual probability law, so its complete Fourier moment matrix is
positive semidefinite, not merely the displayed minor.  Replacing
`Y_j=sigma Z_j` handles either orientation.  Hence no PSD manipulation that
uses only the diagonal, the `K` row means, and the endpoint mean can improve
(2.7).

## 4. One fixed filter: an exact stationary mixing stress

The preceding finite sharpness could conceivably be blamed on lack of
stationarity or on omission of other translated sums.  The following
standard noisy-recurrence construction removes both objections.

### Theorem 4.1 (complete one-filter Fourier table)

Let

```text
p=sum_(a in F)u^a,        min F=0, max F=D>0,
```

and let `b in (-1,1)`.  There is a centered stationary finite-state Markov
sign process `mu_(p,b)`, mixing of all orders, such that for every Laurent
polynomial `f`,

```text
muhat_(p,b)(f)=
  b^(wt(q)),   if f=pq,
  0,           if f notin (p).                       (4.1)
```

The quotient in the first line is unique.

#### Proof

Take iid signs `(W_t)` with `E W_t=b`.  Choose
`X_0,...,X_(D-1)` uniformly and impose, forward and backward,

```text
product_(a in F) X_(t+a)=W_t.                         (4.2)
```

The two endpoint coefficients of `p` are one, so (4.2) determines one new
sign in either direction.  Equivalently, the `D`-block state appends `z`
with probability

```text
P(z|x_0,...,x_(D-1))
 =(1/2)(1+b z product_(a in F\{D})x_a).               (4.3)
```

Both appended signs have positive probability.  The uniform law on the
`2^D` states is stationary: for a fixed successor, summing (4.3) over the
two predecessor values of `x_0` cancels the interaction term.  The full
de Bruijn graph with both edges present is primitive.  Hence the resulting
two-sided chain is stationary, centered, and mixing of all orders.

Conditioned on `W`, the `2^D` solutions of (4.2) are equiprobable.  A
character is constant on these fibers exactly when its Laurent polynomial
belongs to `(p)`.  This can also be seen by Euclidean division: a nonzero
remainder of degree below `D` is a nontrivial character of the uniform
initial block and averages to zero.  If `f=pq`, then pointwise

```text
chi_f(X)=chi_q(W),                                    (4.4)
```

whose expectation is `b^(wt(q))` by iid independence.  This proves (4.1).
QED.

Every nonempty proper subpolynomial `v` of `p` lies outside `(p)`: after
the above normalization, divisibility and the span bound would force the
quotient to be a monomial and then `v=p`.  Consequently

```text
muhat_(p,b)(p)=b,
muhat_(p,b)(v)=0        for every proper v subset p.  (4.5)
```

All translated rows, all sums of translated rows, and every PSD matrix
built from them are simultaneously governed by the single formula (4.1).

Now suppose `p q_1=1+u^N`.  For every `L>=1`,

```text
q_L=q_1(1+u^N+...+u^((L-1)N)),
p q_L=1+u^(LN).                                      (4.6)
```

Hence

```text
muhat_(p,b)(1+u^(LN))=b^(wt(q_L))->0                 (4.7)
```

as `L->infinity`; the convergence also follows directly from mixing of the
centered coordinate sign.  In particular `wt(q_L)->infinity` whenever
`0<|b|<1`.

For any fixed number of variants one may choose the `L`'s successively so
that all their endpoints and all differences of endpoints escape.  Mixing
of all orders then makes every prescribed nontrivial joint endpoint moment
arbitrarily small, while (4.5) keeps the row coefficient exactly `b`.
Thus arbitrary finite collections of distant quotient/translation variants
do not create a PSD contradiction at one filter.

## 5. Exact stationary interpolation of every finite PSD pattern

There is also an exact, rather than arbitrarily small, stress for every
finite PSD proposal, including proposals that mix finitely many different
row filters.  The construction is a direct local calculation around fair
iid and does not require a general positive-intersection principle.

### Theorem 5.1 (finite Fourier-pattern stress)

Let

```text
f_0,f_1,...,f_s in R\{0}                              (5.1)
```

represent distinct orbits under monomial translation.  There is an open
neighborhood `U` of zero in `R^(s+1)` such that for every
`alpha=(alpha_0,...,alpha_s) in U` there is a stationary full-support
mixing finite-state sign process `mu_alpha` satisfying

```text
muhat_mu(f_i)=alpha_i             (0<=i<=s).           (5.2)
```

If the monomial orbit is included as, say, `f_0=1`, prescribing
`alpha_0=0` makes the coordinate sign centered.

#### Proof

For a parameter vector `theta=(theta_0,...,theta_s)`, use the
translation-invariant finite-range interaction whose local observables are

```text
chi_(f_0),...,chi_(f_s).                              (5.3)
```

Equivalently, its pressure is obtained from finite-volume weights

```text
exp(sum_t sum_i theta_i chi_(u^t f_i)).               (5.4)
```

After a finite block recoding the transfer matrix is primitive.  Its Perron
eigenvalue is simple, so the pressure `P(theta)` is analytic near zero, its
equilibrium law is a full-support mixing finite-step Markov chain, and

```text
partial_i P(theta)=E_theta chi_(f_i).                 (5.5)
```

At `theta=0` the law is fair iid.  The pressure Hessian is the summed
covariance matrix of translates.  Walsh orthogonality computes it without
an estimate:

```text
partial_i partial_j P(0)
 =sum_(n in Z) E_0 chi_(f_i)chi_(u^n f_j)
 =1_(i=j).                                            (5.6)
```

Indeed, a fair Walsh expectation is nonzero only when
`f_i=u^n f_j`; the chosen representatives make this possible only for
`i=j,n=0`.  Thus the Jacobian at zero of the moment map
`theta |->grad P(theta)` is the identity.  The ordinary
finite-dimensional analytic inverse theorem maps a neighborhood of zero in
parameter space onto a neighborhood `U` of the zero moment vector.  This
proves (5.2).  QED.

To stress a proposed finite PSD matrix, list every nonzero Laurent
polynomial whose coefficient the proposal uses, remove translation
duplicates, and prescribe consistent targets as follows:

```text
monomial orbit                    ->0,
each displayed top-row orbit     ->b,
every claimed proper/endpoint    ->0.                 (5.7)
```

For all sufficiently small `b!=0`, Theorem 5.1 realizes this list exactly
in one centered stationary mixing process.  One may include every proper
subpolynomial of each of finitely many rows, every finite sum of binomial
endpoints, and every cross-filter lamp which the proposed argument claims
is a known lower-order zero.  Algebraically identical translation orbits
must of course receive the same target; a conflict there would already be
an explicit Laurent identity, not a PSD consequence.

Since the resulting table is the Fourier transform of an actual
probability measure, **every** principal moment matrix is PSD.  Therefore no
fixed finite matrix or trigonometric sum of squares with exactly these
entries can force `b=0`.

The neighborhood `U`, and hence the allowed size of `b`, is not asserted
uniform as the finite pattern grows.  This is exactly the distinction
between a finite PSD obstruction and a possible infinite,
coefficient-uniform theorem.  The fixed-`b` construction of Section 4
complements it by handling arbitrarily large finite remote one-filter
patterns with errors tending to zero.

## 6. The common-law and mixing boundary

The stresses above are not counterexamples to the original multiple-mixing
problem.  In the original hypothesis the same measure `mu` must carry an
infinite sequence `p_m` whose internal gaps escape.  In Theorems 4.1 and
5.1 the measure, its Markov memory, and its mixing modulus are allowed to
depend on `p` and on the finite zero list.  A weak limit preserves
stationarity and positive definiteness but not mixing.

There is a complementary one-measure stress showing that stationarity and
infinite PSD compatibility alone are also insufficient.  Put

```text
d=1+u+u^2,
p_m=d^(2^m)=1+u^(2^m)+u^(2^(m+1)).                    (6.1)
```

Let `lambda` be fair Bernoulli measure and `kappa_d` Haar measure on
`ker Phi_d`.  For `0<a<1`,

```text
mu_a=(1-a)lambda+a kappa_d                            (6.2)
```

is one stationary probability measure with

```text
muhat_a(f)=a   for nonzero f in (d),
muhat_a(f)=0   for f notin (d).                       (6.3)
```

Every `p_m` coefficient is `a`, while every nonempty proper subrow lies
outside `(d)` and has coefficient zero.  All translations, cross-scale
sums, PSD matrices, and binomial identities coexist exactly.  But `(d)`
contains a binomial, so (6.3) retains a nonzero two-point phase; `mu_a` is
nonergodic and nonmixing.

The two stress directions isolate the missing axiom sharply:

```text
finite family + genuine mixing        is feasible;
infinite common stationary PSD table  is feasible;
infinite common table + mixing         is the unresolved conjunction. (6.4)
```

A proof of `rho=0` must use this conjunction in a way that survives the
unbounded quotient weights.  Concretely, it must produce cross-filter lamps
whose coefficients are controlled uniformly by lower-order mixing, or a
uniform estimate on the moving syndrome laws.  Positive definiteness,
stationarity, arbitrary translates, and the bare identities
`p_m q_m=1+u^(N_m)` yield exactly (0.1), not such a uniform estimate.

## 7. Quantifier audit

1. `r>=3` is used only to make a binomial endpoint a known proper moment.
   The SOS identity itself holds for every finite sign family and every
   `K>=1`.
2. The certificate is formed exactly at each `m` before mixing is used.
   Only the two fixed coordinate observables at the endpoints are submitted
   to twofold mixing.
3. No prefix moment, no product of moving row observables, and no
   independence assertion enters (2.6).
4. Negative row coefficients are handled by the explicit scalar orientation
   `sigma`; the parity `sigma^K` is retained in every formula.
5. Several certificate variants may be chosen after the row.  Formula
   (2.13) is valid for every such finite choice, with no uniform mixing rate.
6. The stationary stresses are genuine probability laws, so they satisfy
   the whole positive-definite Fourier table, not only a selected minor.
7. The finite stresses do not share one mixing modulus as `p` or the zero
   list changes.  Treating their compactness limit as mixing would insert
   precisely the missing origin/uniformity axiom.

## 8. Status

The Boolean Fourier PSD route produces a clean and sharp quantitative
certificate, (0.1)--(0.3).  It closes hard or near-hard regimes when the
row error beats the quotient weight, and gives the familiar bounded-cost
threshold.  It does not force a general soft coefficient to vanish.

The exact finite law, the complete stationary one-filter Fourier table, the
finite zero-pattern interpolation, and the infinite nonmixing common-law
stress rule out every proof based only on a finite PSD pattern of known
proper moments.  What remains is an infinite common-origin statement with
uniform cross-filter content; no such statement is supplied by the bare
Laurent binomial certificate.
