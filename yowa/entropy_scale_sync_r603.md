# R-603: entropy-scale synchronization and the pressure-cusp boundary

**Status:** completed/registered conditional order-reduction theorem and
quantifier audit; R-608 pressure-cusp and zero-entropy rounding correction
incorporated (2026-07-15 UTC).

## 0. Verdict

There is a genuine entropy-scale order-reduction lemma, but its extra
hypothesis is not a consequence of zero entropy and mixing without a rate.
R-608 now gives an all-orders-mixing zero-entropy fair sign, with every
finite Walsh coefficient nonnegative, whose right pressure is exactly
linear.  The clean formulation below uses the exact zero-entropy
finite-alphabet reduction.  Its original iid Bernoulli threshold
implementation does add entropy, but Section 6.1 now records R-608's
zero-entropy all-orders-mixing threshold replacement.

Let `nu` be the law of a stationary mixing zero-entropy process on a finite
alphabet, let `f_0,...,f_(r-1)` be fixed centered one-site functions with
absolute value at most one, and suppose there are ordered rows

```text
a_(0,j)<...<a_(r-1,j),
s_j=min_i(a_(i+1,j)-a_(i,j))->infinity,
D_j=a_(r-1,j)-a_(0,j),                                (0.1)
```

such that

```text
E product_i f_i(X_(a_(i,j)))>=rho>0.                  (0.2)
```

All proper row laws tend to product.  On `r` independent copies of `nu`
put

```text
V_t=product_i f_i(X_t^i),
Z_N(theta)=E exp(theta sum_(t=0)^(N-1)V_t),
H_N=H_nu(X_[0,N)).                                    (0.3)
```

The exact entropy-pressure obstruction proved below is

```text
log Z_N(theta)>=theta rho N-H_N             (N>=1, theta>0). (0.4)
```

Consequently a bad row forces, for every `theta>0`,

```text
liminf_(N->infinity) N^(-1)log Z_N(theta)>=theta rho. (0.5)
```

Thus the following is an actual order-reduction criterion:

> If the independent-product Birkhoff sum in (0.3) has lower pressure
> differentiable at zero with derivative zero, or merely
>
> ```text
> inf_(theta>0) theta^(-1)
>   liminf_N N^(-1)log Z_N(theta)=0,                  (0.6)
> ```
>
> then the uniformly biased separated rows (0.2) do not exist.

There is a companion, weaker large-deviation ledger.  Set

```text
q_N=nu^r{N^(-1)sum_(t<N)V_t>=rho/2},
p_rho=rho/(2-rho).                                    (0.7)
```

Then every bad row forces

```text
q_N>=exp(-(H_N+log 2)/p_rho).                         (0.8)
```

The product process is mixing, so `q_N->0`, but (0.8) allows arbitrarily
slow convergence because `H_N=o(N)` may grow arbitrarily slowly or quickly
subject only to sublinearity.  Failure therefore requires coherent
large-deviation islands of subexponential probability at every scale.  It
does not contradict zero entropy.

The legal finite-stage diagonal has the order

```text
choose N and an accuracy epsilon;
then choose j so large that every proper N-block role law is product
to accuracy epsilon.                                  (0.9)
```

This forces `N<<s_j<=D_j`.  The opposite order—fix `j` and then take
`N>>D_j`—amortizes the filter or Bezout boundary, but the role blocks then
overlap and lower-order mixing supplies no product comparison.  No diagonal
has both properties.  This is the precise scale collision.

Zero entropy does give finite remote decoders.  If

```text
h_n=H_n-H_(n-1) downarrow 0,
R(g,eta)=min{R:H_(R+g+1)-H_(R+1)<=eta},               (0.10)
```

then a word of length `g` can be decoded from the preceding `R+1` symbols
with error at most `eta`, and

```text
H_(R+g+1)-H_(R+1)<=g h_(R+2).                        (0.11)
```

But mixing itself forces `R(g,eta)->infinity` for every nontrivial symbol
and small fixed `eta`.  Sublinearity of `H_N` does not imply
`g h_(Cg)->0`; hence it gives no boundary-safe radius.  Moreover accurate
decoders of a remote nonconstant symbol approximate a weakly-null orbit of
constant norm, so they cannot be strongly precompact.  A theorem asserting
a bounded or precompact individual decoder is not merely unproved: it is
incompatible with mixing.

For Laurent sign filters, finite-catalogue Bezout radii have the same
quantifier problem.  Even

```text
p=1+u,                 q_(a,b)=1+u^a+u^b
```

obey

```text
1=q_(a,b)+(1+u)u^a(1+u+...+u^(b-a-1)),               (0.12)
```

whose canonical inverse coefficient has degree `b-1`.  Taking
`a->infinity` and `b-a->infinity` makes the check internally separated
while its decoder radius tracks its diameter.  Coprime pairs in which both
filters are internally separated exhibit the same escape in the checker.

A finite-dilation catalogue suggested after the first audit is type-correct
and can be proved without leaving zero entropy.  For every fixed `M`, a
finite product of squared copies and one simultaneous polarization produces
one centered bounded zero-entropy name `H` and internally separated filters
`Q_j` such that

```text
E product_i H o S^(s q_(i,j))>=rho_M>0
                                      (1<=s<=M).       (0.13)
```

Zero-entropy threshold rounding with an independent all-orders-mixing
rank-one auxiliary, followed by one convolution square, gives the analogous
fair sign name with globally nonnegative Fourier coefficients.  If `Q` has
odd weight `r`, Newton's identity proves

```text
gcd(Q(u),Q(u^2),...,Q(u^r))=1.                        (0.14)
```

This strengthens the finite algebraic catalogue, but does not amplify the
entropy-pressure ledger.  All `r` rows in (0.13) yield the same product
Birkhoff observable `V_t=product_i H(X_t^i)` and hence repeat (0.4), rather
than summing it.  At a fixed filter stage the unit-gcd outputs share one
finite inverse boundary and one entropy stream.  To amortize that boundary
still requires choosing the filter first and then a much longer window.
For `Q_n=1+u^n+u^(10n)`, the three-dilate catalogue has unit gcd but every
causal Bezout family has radius at least `n`.  Thus the new catalogue makes
the shared-boundary statement exact and leaves the same quantifier wall.

The once-candidate universal assertion (0.6) would, through (0.4), prove the
desired order reduction, but R-608 shows that it is false.  A fixed fair
sign factor of an explicit mixing rank-one zero-entropy automorphism can
contain polynomial-mass solid runs at every length; its independent
Fourier square has globally nonnegative Walsh coefficients and pressure
`Lambda(theta)=theta` for every `theta>0`.  The example itself mixes of all
orders, so it is not a Rokhlin counterexample.  The conditional implication
(0.4)--(0.6) remains valid for any particular name satisfying (0.6), but no
unconditional order descent follows.

All logarithms are natural.

---

## 1. Exact reduction and the meaning of top bias

### 1.1 The zero-entropy finite name

Suppose a mixing automorphism first fails to mix at order `r>=3`.  The
relative-Pinsker multiple-mixing theorem used in R-597 localizes the defect
to the Pinsker factor.  This factor is mixing, has entropy zero, mixes
through order `r-1`, and still fails at order `r`.  Krieger's finite
generator theorem gives it a finite generating partition.  Approximate the
fixed role functions once by functions of one fixed finite cylinder and
join that cylinder into the alphabet.  After centering and rescaling one
gets a stationary process on a finite alphabet `A`, fixed functions

```text
f_i:A->[ -1,1 ],              E f_i(X_0)=0,           (1.1)
```

and rows satisfying (0.1)--(0.2).  The approximation is made before the
row is chosen, so the functions do not move with `j`.

This reduction does not invoke R-566's iid Bernoulli randomization.  That
particular implementation adds Bernoulli entropy, so applying `H_N=o(N)`
to it would be invalid.  R-608 supplies a replacement: threshold against a
uniform coordinate of an independent zero-entropy rank-one system mixing
of all orders, then square two independent copies.  Section 6.1 proves the
needed uniform-threshold limit.  Thus the fair globally nonnegative-Walsh
specialization can also remain at zero entropy; the general argument still
uses the finite-alphabet reduction above and needs no sign normalization.

### 1.2 Raw top moment versus connected defect

For a finite row define

```text
c_j=E product_i f_i(X_(a_(i,j))).                     (1.2)
```

Because the `f_i` are centered, this is already the centered full product.
The joint cumulant is

```text
kappa_j=sum_(pi partition [r])
  (|pi|-1)!(-1)^(|pi|-1)
  product_(B in pi) E product_(i in B)f_i(X_(a_(i,j))). (1.3)
```

Every term other than the one-block partition contains a proper separated
moment.  Lower-order mixing makes all of them tend to zero.  Hence

```text
kappa_j-c_j->0.                                       (1.4)
```

After discarding a finite prefix, (0.2) can equivalently be stated as a
uniform connected/top bias, with (say) `kappa_j>=rho/2`.

This must not be confused with temporal centering of the translated check

```text
C_(j,t)=product_i f_i(X_(t+a_(i,j))).                 (1.5)
```

It has raw mean `c_j`, but for fixed `j` its centered temporal covariance
tends to zero by ordinary mixing.  Marginal entropy deficits of the
`C_(j,t)` count the raw bias; they do not make the translated checks
independent carriers of the connected defect.  The primitive recurrence in
Section 7.2 makes this distinction exact: the checks are iid biased noises,
so their raw means persist while every nonzero-lag centered defect is zero.

### 1.3 Filter scales

After ordering and translating a row, define `s_j,D_j` by (0.1).  Then

```text
D_j=sum_(i=0)^(r-2)(a_(i+1,j)-a_(i,j))
   >=(r-1)s_j.                                        (1.6)
```

Internal separation means `s_j->infinity`.  No upper bound on `D_j` in
terms of `s_j`, on either scale in terms of a mixing modulus, or on either
scale in terms of an entropy-convergence modulus is available.

## 2. The exact finite-block relative-entropy budget

Write

```text
nu_N=Law_nu(X_[0,N)),        H_N=H(nu_N).             (2.1)
```

Pass along the bad rows to a complete-process cluster joining `lambda` of
`r` copies of `nu`.  Lower-order mixing gives the exact proper-face laws

```text
lambda_J=nu^J                    (J proper subset [r]). (2.2)
```

Let `lambda_N` be its `N`-block law and `Q_N=nu_N^r`.

### Lemma 2.1 (one-block information budget)

For every `N>=1`,

```text
0<=D(lambda_N || Q_N)
  =rH_N-H(lambda_N)
  <=H_N.                                              (2.3)
```

#### Proof

All one-role marginals of `lambda_N` equal `nu_N`, giving the equality in
(2.3).  Project to any `r-1` roles.  By (2.2) that marginal is
`nu_N^(r-1)`, so

```text
H(lambda_N)>=H(nu_N^(r-1))=(r-1)H_N.                 (2.4)
```

Substitution proves the upper bound.  QED.

At zero entropy, (2.3) says only

```text
D(lambda_N || Q_N)=o(N).                             (2.5)
```

It does not say that the divergence is bounded or that its one-time uses
tensorize.  One sublinear temporal secret can be reused at all `N` times.

### Lemma 2.2 (the strongest legal physical diagonal)

Let `N_k` be arbitrary positive integers, let `epsilon_k>0`, and let `B_k`
be any predetermined finite scales.  There are increasing row indices
`j_k` such that

```text
s_(j_k)>B_k,
||Law((X_(a_(i,j_k)+t))_(i in J,0<=t<N_k))
       -nu_(N_k)^J||_TV<=epsilon_k                    (2.6)
```

for every proper `J subset [r]`.  If `mu_(j,N)` denotes the full physical
role-block law, then

```text
D(mu_(j_k,N_k)||Q_(N_k))
 <=H_(N_k)+(r-1)epsilon_k N_k log|A|+h_2(epsilon_k). (2.7)
```

#### Proof

Fix `k`.  The block length, the finite list of proper faces, the accuracy,
and `B_k` are now fixed.  Lower-order mixing gives (2.6) for all sufficiently
large `j`, while internal separation gives `s_j>B_k`.  Choose such a `j`
after the previous index.

Every one-role marginal of `mu_(j,N)` is exactly `nu_N`, hence

```text
D(mu_(j,N)||Q_N)=rH_N-H(mu_(j,N)).                   (2.8)
```

Entropy cannot decrease under forgetting the last role.  Apply the
finite-alphabet Fannes--Audenaert bound to the resulting proper marginal,
whose alphabet has size at most `|A|^((r-1)N)`.  This gives (2.7).  QED.

The order is essential: `N_k,epsilon_k,B_k` are chosen before `j_k`.
Taking, for example,

```text
epsilon_k N_k->0,              B_k>=2N_k             (2.9)
```

makes the error in (2.7) vanish, but then (1.6) gives `D_(j_k)>>N_k`.
Nothing licenses choosing `B_k` as a function of the not-yet-chosen
`D_(j_k)`.

## 3. Entropy-pressure synchronization

On the product block law `Q_N`, define

```text
S_N=sum_(t=0)^(N-1) product_i f_i(X_t^i),
Z_N(theta)=E_(Q_N) exp(theta S_N).                    (3.1)
```

### Theorem 3.1 (entropy-pressure order-reduction lemma)

Under (0.1)--(0.2), for every `N>=1` and `theta>0`,

```text
log Z_N(theta)>=theta rho N-H_N.                     (3.2)
```

Therefore, if

```text
Lambda_-(theta)=liminf_(N->infinity)N^(-1)log Z_N(theta), (3.3)
```

then

```text
Lambda_-(theta)>=theta rho                (theta>0). (3.4)
```

In particular, (0.6) excludes the bad rows and lowers the order.

#### Proof

For a physical row, stationarity gives

```text
E_(mu_(j,N))S_N=Nc_j>=Nrho.                          (3.5)
```

The Gibbs variational inequality, equivalently nonnegativity of relative
entropy after exponential tilting, says

```text
D(mu_(j,N)||Q_N)>=theta E_mu S_N-log Z_N(theta).     (3.6)
```

Fix `N` and use Lemma 2.2 with `epsilon->0`, choosing `j` only afterward.
Equations (2.7), (3.5), and (3.6) give (3.2).  Since `H_N/N->0`, (3.4)
follows.  If (0.6) holds, choose `theta` with
`Lambda_-(theta)/theta<rho`, contradicting (3.4).  QED.

The same proof can be run directly on `lambda_N` using Lemma 2.1.  The
physical proof above displays the legal `N`-then-`j` order and does not hide
a diagonal continuity claim.

### Corollary 3.2 (large-deviation and variance necessities)

Let `q_N,p_rho` be as in (0.7).  Then (0.8) holds.  Moreover, if

```text
A_N=N^(-1)S_N,
gamma_i(k)=E_nu[f_i(X_0)f_i(X_k)],                    (3.7)
```

then

```text
Var_(nu^r)(A_N)
 =N^(-2)[N product_i ||f_i||_2^2
   +2 sum_(k=1)^(N-1)(N-k)product_i gamma_i(k)]       (3.8)
```

and every bad row forces

```text
Var_(nu^r)(A_N)
 >=(rho^2/4)exp(-(H_N+log 2)/p_rho).                  (3.9)
```

#### Proof

Under the physical law, `A_N` lies in `[-1,1]` and has mean at least `rho`.
Therefore

```text
mu{A_N>=rho/2}>=rho/(2-rho)=p_rho.                  (3.10)
```

Data processing of relative entropy through this event and the binary
bound

```text
d(p||q)>=p log(1/q)-log 2                            (3.11)
```

combine with (2.7); let its error tend to zero.  This proves (0.8).
Independence of the roles gives (3.8).  Chebyshev gives
`q_N<=4 Var(A_N)/rho^2`, which together with (0.8) gives (3.9).  QED.

Mixing implies every `gamma_i(k)->0`, so (3.8) tends to zero by Cesaro
averaging.  Estimate (3.9) permits this because its right side also tends
to zero whenever `H_N->infinity`.  No rate comparison is automatic.

In a fair nonnegative-Fourier sign specialization with homogeneous roles,

```text
gamma(k)=phi(1+u^k)>=0,
Var(A_N)=N^(-2)[N+2sum_(k<N)(N-k)gamma(k)^r].         (3.12)
```

Positivity removes cancellation from the variance ledger, but supplies no
decay rate and hence does not improve (3.9).

## 4. Why the two legal scale orders cannot be merged

There are two useful limiting procedures.

### 4.1 Proper-face order: `N` before `j`

To compare `r-1` role blocks of length `N` with independent copies, first
fix `N`; then take `j` so large that

```text
N<<s_j.                                               (4.1)
```

This is Lemma 2.2.  But (1.6) then forces `N<<D_j`.  A filter boundary of
size `D_j` or a decoder radius comparable with it dominates the window.

### 4.2 Boundary-amortization order: `j` before `N`

For one fixed filter of diameter `D_j`, zero entropy allows

```text
N>>D_j,             H_(N+D_j)=o(N).                 (4.2)
```

This amortizes its input boundary.  It also makes the `r` role intervals
overlap: at least one adjacent role gap is at most `D_j/(r-1)<<N`.
Lower-order mixing says nothing about those moving overlapping blocks.
The translated check process is just one zero-entropy factor and may reuse
the same temporal information at every coordinate.

Thus

```text
proper role independence:       N<<s_j<=D_j,
boundary amortization:          D_j<<N.              (4.3)
```

No choice of `N=N(j)` satisfies both.  A diagonal which alternates the two
orders proves two different statements about two different windows.

## 5. Remote decoding: exact identities and unavoidable escape

Let

```text
H_n=H(X_[0,n)),       h_n=H_n-H_(n-1).               (5.1)
```

For a stationary finite-alphabet process, `h_n` decreases to the entropy
rate.  At zero entropy, `h_n downarrow 0` and

```text
H(X_[1,g] | X_[-R,0])
 =H_(R+g+1)-H_(R+1)
 =sum_(n=R+2)^(R+g+1)h_n
 <=g h_(R+2).                                        (5.2)
```

### Lemma 5.1 (finite remote decoder)

For every fixed `g` and `eta>0`, the radius `R(g,eta)` in (0.10) is finite.
There is a deterministic map

```text
d_(g,eta):A^(R+1)->A^g                              (5.3)
```

whose probability of decoding `X_[1,g]` incorrectly from `X_[-R,0]` is
at most `eta`.

#### Proof

Finiteness follows from (5.2).  For each observed past choose a most likely
future word.  If a conditional law has largest atom `p_*`, then

```text
H(p)>=-log p_*,       1-p_*<=1-exp(-H(p))<=H(p).     (5.4)
```

Average (5.4) over the past.  QED.

This is the exact zero-entropy decoder.  Its quantifiers are

```text
fix g and eta; then choose R.                         (5.5)
```

For a moving filter gap `g_j`, the radius is chosen after `j` and may grow
faster than `D_j`, any neighboring gap, or any prescribed catalogue scale.

### Proposition 5.2 (mixing forces every fixed boundary to escape)

Assume `H(X_0)>0`.  For every fixed `R`,

```text
H(X_g | X_[-R,0])->H(X_0)                 (g->infinity). (5.6)
```

Consequently, if `eta<H(X_0)`, then

```text
R(g,eta)->infinity.                                   (5.7)
```

#### Proof

Mixing makes the joint law of the fixed past block and `X_g` tend in total
variation to their product law.  Entropy is continuous on this fixed finite
alphabet, proving (5.6).  The vector conditional entropy in (5.2) is at
least its terminal-symbol conditional entropy, giving (5.7).  QED.

Even a boundary-safe comparison such as `R(g,eta)<=Cg` would require a
statement like

```text
g h_(Cg)->0,                                          (5.8)
```

which does not follow from `h_n downarrow0` or `H_n=o(n)`.  The admissible
numerical profile `h_n=n^(-1/2)` already has
`H_n/n->0` and `n h_n->infinity`.  This is only a stress on the Shannon
implications, not a claim that every concave numerical profile is realized
by a process.

There is also no hidden compactness.  Let `F(X_g)` be a nonconstant centered
finite-alphabet observable and let `G_g(X_[-R_g,0])` decode it with error
tending to zero.  Then

```text
||G_g-F(X_g)||_2->0.                                  (5.9)
```

Mixing makes `F(X_g)` weakly null while its norm stays fixed.  Hence the
accurate `G_g` cannot have a strongly convergent subsequence.  Weak
compactness is automatic but is exactly too weak to multiply by the other
moving role blocks.  Any successful synchronization theorem must concern a
special collective top predictor, not an individual zero-entropy decoder.

## 6. Finite dilation catalogues and Bezout radii

### 6.1 A type-correct simultaneous finite-dilation lemma

The following construction starts directly from the zero-entropy typed
reduction in Section 1.  It also audits the corresponding construction in
the R-566 sign normal form.

### Theorem 6.1 (one homogeneous name for finitely many dilates)

Assume (0.1)--(0.2) and mixing through order `r-1`.  Fix `M>=1` and put

```text
L=lcm(1,...,M).                                      (6A.1)
```

After one subsequence there are fixed residues `0<=a_i<L` and integers
`q_(i,j)` such that

```text
a_(i,j)=Lq_(i,j)+a_i.                                (6A.2)
```

There is a finite Cartesian product zero-entropy system `(Y,S)`, still
mixing through order `r-1`, and one fixed centered bounded real observable
`H` such that, along one common subsequence,

```text
c_s=lim_j E product_i H o S^(s q_(i,j)) >0
                                               (1<=s<=M). (6A.3)
```

Consequently, after a zero-entropy threshold extension by an independent
all-orders-mixing rank-one system followed by one independent convolution
square, there is a zero-entropy extension `(Y~,S~)` and one fair sign `G`
with globally nonnegative Fourier coefficients and

```text
E product_i G o S~^(s q_(i,j))->c_s^2>=rho_M>0
                                               (1<=s<=M), (6A.4)
```

where `rho_M=min_s c_s^2>0`.  Both the real observable in (6A.3) and the
sign extension in (6A.4) have zero entropy.

#### Proof

There are finitely many residue vectors modulo `L`, so (6A.2) follows after
a subsequence.  Pairwise separation of the original row implies pairwise
separation of the `q_(i,j)`.

For every `1<=k<=M`, take two independent copies of the original
zero-entropy system and let the `k`th paired coordinate evolve by

```text
T^(L/k) times T^(L/k).                               (6A.5)
```

Let `S` be the product of these `M` paired transformations and define the
typed observables

```text
F_i=sum_(k=1)^M
 [f_i o T^a_i](x_k)[f_i o T^a_i](x'_k).              (6A.6)
```

Finite products and nonzero powers preserve zero entropy and all already
known mixing orders.  Each `F_i` is centered.

Evaluate the typed correlation at the row `(s q_(i,j))_i` and expand the
sum in (6A.6).  A term is indexed by a coordinate assignment
`kappa:[r]->[M]`.  Independence of the product coordinates gives the exact
factorization

```text
product_(k=1)^M
 [E product_(i:kappa(i)=k)
   f_i o T^(a_i+(Ls/k)q_(i,j))]^2.                   (6A.7)
```

If `kappa` is not constant, every nonempty fiber is a proper set of roles.
Its times separate, so lower-order mixing makes its bracket tend to the
product of the centered means, hence to zero.  If `kappa` is constantly
`k`, (6A.7) is a square and is nonnegative.  For `k=s`, its time exponents
are

```text
a_i+(Ls/s)q_(i,j)=a_(i,j),                           (6A.8)
```

so this one term is at least `rho^2`.  Therefore, for every `s<=M`,

```text
liminf_j E product_i F_i o S^(s q_(i,j))>=rho^2.     (6A.9)
```

The same calculation remains valid after any permutation of the typed
functions among the role slots: every surviving pure-coordinate term is
still a square.  Extract graph-cluster joinings simultaneously for the
finitely many `s`.  For each `s`, symmetrize its top `r`-linear defect form
in the role arguments.  Its value on `(F_0,...,F_(r-1))` is an average of
nonnegative squares and contains the positive identity term from (6A.9),
so the symmetric form is nonzero.

On the finite-dimensional span of the `F_i`, the diagonal of each of these
`M` symmetric forms is a nonzero real homogeneous polynomial.  A finite
union of proper polynomial zero sets cannot cover that vector space.
Choose one `H_0` outside their union, subtract its mean (proper-face laws make
the top forms vanish on constants), and rescale it into `[-1,1]`.  The
diagonal integrand is permutation invariant, so analytic symmetrization
does not change its value on the original graph clusters.  Write the
resulting nonzero limits as `d_s`.  On two independent copies of this
zero-entropy product system, put

```text
H(y,y')=H_0(y)H_0(y').                               (6A.9a)
```

It is centered, and its scale-`s` coefficient is `c_s=d_s^2>0`.  The
minimum of these finitely many numbers is positive, proving (6A.3) while
staying in zero entropy.

Finally take an independent nonatomic zero-entropy rank-one probability
system `(Z,R,zeta)` which is mixing of all orders.  One exact choice is the
restricted-growth staircase with cuts `r_n=n+2` and spacers
`s_(n,k)=k`, `0<=k<r_n`: the polynomial-staircase theorem gives mixing,
and Ryzhikov's rank-one theorem upgrades it to mixing of all orders.  Choose
a measurable `U:Z->[0,1]` with uniform law and set

```text
B(y,z)=2 1_{U(z)<=(1+H(y))/2}-1.                     (6A.10)
```

For fixed thresholds `q_0,...,q_(r-1)`, all-orders mixing makes the joint
threshold-sign moment tend to `product_i(2q_i-1)` along every separating
row.  This convergence is uniform over the threshold vector: changing
`q_i` changes the moment by at most `2 sum_i|Delta q_i|`, so a finite grid
and pointwise all-orders mixing suffice.  Conditional on `y`, use
`q_i=(1+H(S^(s q_(i,j))y))/2` and integrate.  It follows that the `B`
correlation tends to the corresponding `H` correlation `c_s`.  For two
independent copies put `G=BB'`.  Every Walsh coefficient of `G` is exactly
the square of the corresponding coefficient of `B`, so it is nonnegative,
and the finitely many limits are `c_s^2`.  The auxiliary and both squares
are finite Cartesian products of zero-entropy systems.  QED.

The three squarings in this proof have different jobs.  The paired
coordinates in (6A.6) stay inside zero entropy and make every
pure-coordinate typed term nonnegative.  The common-observable square
(6A.9a), also zero entropy, makes all finitely many diagonal coefficients
positive at once.  The final convolution square in (6A.4) is applied after
zero-entropy threshold rounding and makes the entire Walsh table
nonnegative.  The imported facts are the polynomial-staircase mixing
theorem of [Creutz--Silva](https://arxiv.org/abs/math/0603553) and
[Ryzhikov's theorem](https://doi.org/10.1070/SM1993v075n02ABEH003391)
that mixing rank one is mixing of all orders; no Bernoulli coordinate is
used.

In the R-566 fair sign normal form the first pairing may be omitted.  On
`S=product_(k<=M)T^(L/k)` one can take

```text
F_i=sum_(k=1)^M X_(a_i)^(k).                         (6A.10a)
```

Every mixed coordinate assignment vanishes by lower-order mixing, every
pure-coordinate term is a Walsh coefficient and hence nonnegative, and the
coordinate `k=s` is the original coefficient.  The paired version above is
needed only to keep the construction inside the general zero-entropy typed
reduction, where global Fourier positivity is unavailable.

### 6.2 The exact odd-weight gcd theorem

Let

```text
Q(u)=sum_(i=1)^r u^e_i in F_2[u,u^(-1)]             (6A.11)
```

have distinct exponents.  A common monomial normalization makes its
constant term one.

### Proposition 6.2 (finite dilates have unit gcd at odd weight)

If `r` is odd, then

```text
gcd(Q(u),Q(u^2),...,Q(u^r))=1.                       (6A.12)
```

If `r` is even, `1+u` divides every polynomial in the displayed catalogue.

#### Proof

Suppose first that `r` is odd and a nonzero algebraic number `alpha` is a
common root.  Put `z_i=alpha^e_i`.  All `z_i` are nonzero and the first `r`
power sums satisfy

```text
p_s=sum_i z_i^s=Q(alpha^s)=0             (1<=s<=r). (6A.13)
```

Newton's `r`th identity says

```text
p_r-e_1p_(r-1)+...+(-1)^(r-1)e_(r-1)p_1
       +(-1)^r r e_r=0.                              (6A.14)
```

All power-sum terms vanish.  In characteristic two, odd `r` equals one,
so (6A.14) gives

```text
e_r=product_i z_i=0,                                 (6A.15)
```

a contradiction.  The normalized polynomials have no zero root, so the
gcd has no root and is one.  When `r` is even, `Q(1)=r=0` in `F_2`, hence
`1+u` divides `Q(u^s)` for every `s`.  QED.

Every nonzero algebraic element over a finite field is a root of unity, so
the possible common factors before the odd-weight exclusion are
cyclotomic.  The Newton argument handles multiplicities automatically by
excluding even a common root.

### 6.3 What the simultaneous catalogue does to entropy

Apply Theorem 6.1 with `M=r` and write

```text
Q_j(u)=sum_i u^q_(i,j).                               (6A.16)
```

At odd `r`, Proposition 6.2 says that the `r` syndrome processes

```text
Phi_(Q_j(u^s))G,                 1<=s<=r,             (6A.17)
```

jointly recover `G` through one finite Bezout decoder at every fixed `j`.
Thus they share one entropy stream and one finite inverse boundary.  This
does not give a boundary uniform in `j`.

Indeed, take

```text
Q_n(u)=1+u^n+u^(10n).                                (6A.18)
```

The three dilates have unit gcd.  If polynomial Bezout coefficients all
had degree less than `n`, then in

```text
b_1Q_n(u)+b_2Q_n(u^2)+b_3Q_n(u^3)=1                 (6A.19)
```

the shifted coefficient bands centered at

```text
n,2n,3n,10n,20n,30n                                 (6A.20)
```

would be pairwise disjoint.  The band at `30n` forces `b_3=0`, the one at
`20n` forces `b_2=0`, and the one at `10n` forces `b_1=0`, contradicting
(6A.19).  Hence

```text
B_+(Q_n(u),Q_n(u^2),Q_n(u^3))>=n.                   (6A.21)
```

At fixed `j`, taking `N>>B_+(j)` amortizes this one shared boundary and the
joint catalogue has the entropy rate of one source, exactly as in R-592.
In the proper-face diagonal, `N` is fixed first and `j` is then sent far;
(6A.21) allows `B_+(j)>>N`.  Thus the finite dilation proves *one shared
boundary*, not a uniform or already-amortized boundary.

Nor do the `r` dilates add in Theorem 3.1.  For every `s`, translation of
the corresponding bad row by `t` gives the same independent-product
observable

```text
V_t=product_i H(X_t^i).                              (6A.22)
```

Consequently every dilate repeats the identical inequality (3.2).  The
physical `r`-role graph joining for scale `s` depends on `s`; the existence
of finitely many alternative measures, each with relative entropy at most
`H_N`, does not produce one alternative measure on which the `r` tilted
means can be summed.  A joint array of all scale-role tracks has up to
`r^2` moving time clusters, beyond the available lower-order product law.
Any additive use of the catalogue would need precisely such a new
cross-scale compatibility theorem.

The fair sign in (6A.4) has the useful Laurent catalogue and, with the
all-orders-mixing rank-one threshold replacement above, remains at zero
entropy.  The pressure theorem may therefore be applied either to the real
`H` in (6A.3) or to this rounded sign.  In both cases every dilate still
repeats the one-copy ledger (6A.22); zero-entropy rounding does not make the
ledgers additive.  R-608 further shows that global nonnegative Walsh
coefficients do not force zero pressure slope.

### 6.4 General Laurent catalogue conventions

This subsection uses additive binary notation.  For a Laurent filter `P`, let
`Phi_P` be the corresponding cellular map.  For a finite catalogue
`P_1,...,P_M`, normalize it one-sided and write

```text
g=gcd(P_1,...,P_M),        P_i=gq_i,
sum_i b_iq_i=1.                                       (6.1)
```

Then the common syndrome `W=Phi_gX` is recovered from the outputs by

```text
W=sum_i Phi_(b_i)(Phi_(P_i)X).                       (6.2)
```

After making the filters one-sided, define the causal Bezout radius
`B_+(P_1,...,P_M)` as the least maximum polynomial degree of a coefficient
family in (6.1).  Fixing the catalogue makes `B_+` finite.  It does not make
it uniform as the catalogue moves.  A centered Laurent radius can improve
constants by translating the decoding window, but the examples below still
force it to diverge.

For a coprime normalized pair `q_1,q_2`, put

```text
D=max(deg q_1,deg q_2).                               (6.3)
```

The exact translated-check rank from R-592 is

```text
rank{u^tq_i:i=1,2, 0<=t<N}
 =2N-max(0,N-D).                                     (6.4)
```

Thus it is `N+D` only after `N>=D`.  The boundary is not an entropy rate
when `D=D_j` moves with the window.

The elementary family in (0.12) gives a sharp escape.  The coefficient of
`1+u` has degree `b-1<deg q_(a,b)=b` and is the canonical Euclidean
coefficient.  Every other solution adds a nonzero multiple of `q_(a,b)`
and has degree at least `b`.  Hence

```text
B_+(1+u,q_(a,b))=b-1,                                (6.5)
sep(q_(a,b))=min(a,b-a).                              (6.6)
```

Both can diverge arbitrarily fast.  The checker also audits the coprime
internally separated pairs

```text
p_A=1+u^A+u^(3A),
q_A=1+u^(2A+1)+u^(5A+3)                              (6.7)
```

at `A=16,32`; their canonical coefficient-degree pairs are respectively
`(82,47)` and `(160,93)`.  These are finite arithmetic audits, not a claim
about a biased infinite family in one mixing source.

The catalogue quantifiers are therefore

```text
fix M and P_1,...,P_M; choose B_+; then let N/B_+->infinity. (6.8)
```

Ramsey or label compactness uses the reverse order: fix a local window and
send the labels out.  The operations in (6.2) then leave the window.  Zero
entropy concerns the law of `X`; it cannot bound the Euclidean coefficients
of arbitrarily chosen filters.  Bias could in principle constrain which
filters occur in one source, but proving that it prevents (6.5) or (6.7)
would itself be a new origin-sensitive theorem.  Finite tower and positive
Gibbs constructions realize every fixed catalogue while changing the name
or law, so no finite-catalogue entropy inequality can provide that theorem.

## 7. Stress tests

### 7.1 Sparse zero-entropy mixing names

A nontrivial mixing zero-entropy rank-one system with a finite generator is
a genuine test of Sections 4--5.  It has `H_N=o(N)`, every fixed remote
decoder exists, and Proposition 5.2 forces every such radius to escape.  A
fixed centered orbit is weakly null with constant norm, so decoder
precompactness fails exactly.

Neither mixing nor zero entropy supplies a rate for `h_n->0`, for the
mixing in (5.6), or for the ergodic averages in (0.7).  Sparse tower names
can retain very long coherent finite blocks.  R-608 makes this literal in
one fixed name: paint, for every `N`, a height-`2N` Rokhlin subtower of mass
`1/[4N(N+1)]`, take their one countable union, extend it to a half-set, and
square two independent copies of its fair sign.  The resulting factor of a
fixed mixing rank-one zero-entropy map has globally nonnegative Walsh
coefficients and pressure `Lambda(theta)=theta` for `theta>0`.

Thus genuine sparse mixing names refute (0.6), not only every claimed
uniform radius or concentration modulus.  The painted name mixes of all
orders and supplies no infinite biased separated-row family; the cusp is
therefore not sufficient evidence for a Rokhlin defect.

### 7.2 Primitive noisy recurrences and all-orders mixing finite-state factors

Fix

```text
S={0=s_0<...<s_(r-1)=D}
```

and iid bits `epsilon_n` with

```text
P(epsilon_n=0)=(1+rho)/2,          |rho|<1.           (7.1)
```

Define the additive recurrence

```text
xi_(n+D)=epsilon_n+sum_(s in S\{D})xi_(n+s) mod 2.   (7.2)
```

The uniform law on the `D`-bit register is stationary.  Both noise values
have positive probability, and in `D` steps any desired next register is
reached by a unique noise word.  The state chain is primitive, hence its
shift and every finite-state factor mix of all orders.  The `S`-law is
exactly

```text
P((xi_s)_(s in S)=x)=2^(-r)[1+rho(-1)^(sum_s x_s)].  (7.3)
```

Every proper face is fair product and the top sign bias is `rho`.
Moreover

```text
H(X_[0,N))
 =min(N,D)log 2
  +max(0,N-D)H_2((1+rho)/2).                         (7.4)
```

The translated check is literally

```text
product_(s in S)(-1)^(xi_(n+s))=(-1)^(epsilon_n).    (7.5)
```

Thus its raw bias is `rho`, while its centered temporal covariance is zero
at every nonzero lag.  This refutes any finite inequality which silently
turns raw top bias into repeated connected information.

At `rho=1`, (7.2) is an invertible finite linear recurrence and (7.4) is
bounded, but the system is finite deterministic and not mixing.  At
`|rho|<1`, it is mixing of all orders but has positive entropy rate.  Making
`D` superlacunary changes the process.  The examples therefore stress every
finite shape without supplying a zero-entropy mixing bad family.

### 7.3 Cyclic affine linear names: sublinear information reused at all sites

Let `v_0,...,v_(N-1)` be the nonzero vectors of `F_2^m` in one primitive
companion orbit, so `N=2^m-1`.  The cyclic affine code

```text
C_m={w_t=<a,v_t>+b:a in F_2^m, b in F_2}             (7.6)
```

has dimension `m+1`, contains the all-one word, and is invariant under the
cyclic shift.  Uniform `W in C_m` has

```text
H(W)=(m+1)log 2=o(N),                                (7.7)
```

while every two distinct temporal coordinates are independent.

Choose `r-1` iid uniform codewords, an independent bit `Z` with
`E(-1)^Z=rho`, and put

```text
W_r=W_1+...+W_(r-1)+Z 1.                             (7.8)
```

Every proper collection of role words is independent uniform, yet

```text
product_i(-1)^((W_i)_t)=(-1)^Z                      (all t). (7.9)
```

The exact block ledger is

```text
H(W_i)=(m+1)log 2,
H(W_1,...,W_r)=(r-1)(m+1)log 2+H_2((1+rho)/2),
D(Law(W_[r]) || Unif(C_m)^r)
 =(m+1)log 2-H_2((1+rho)/2)<=H(W_i).                 (7.10)
```

For fixed positive threshold and large `m`, under the product law only the
all-plus parity codeword has a positive macroscopic average.  Its
probability is

```text
2^(-(m+1))=exp(-H(W_i)),                              (7.11)
```

and

```text
log E exp(theta sum_t(-1)^(W_t))>=theta N-H(W).      (7.12)
```

Thus sublinear entropy, pairwise temporal independence, and exact proper
role independence coexist with a linear pressure cusp and a top secret
reused at every site.

The cyclic process is periodic/nonmixing.  Nesting the same mechanism in
an odometer retains zero entropy and produces superlacunary carry/decoder
radii, but the odometer has discrete spectrum and is not mixing.  Adding a
primitive refresh makes a finite-state all-orders-mixing chain and restores
positive entropy.  These scope distinctions are essential.

### 7.4 Superlacunary filters

Equations (6.5)--(6.7) show that internal separation can make the Euclidean
decoder worse rather than better.  If `N` is fixed first, these filters
eventually disappear beyond the local window and proper faces decouple.  If
the filter is fixed first and `N` exceeds its Bezout radius, the whole
catalogue is one recoded entropy stream.  Taking the two conclusions on one
diagonal is exactly the illegal swap in (4.3).

## 8. The proposed universal assertion is false

The strongest legal universal conclusion from a bad row is (0.4); (0.8) is
its useful event-level consequence.  The following assertion would turn
(0.4) into unconditional order descent.

> **Entropy-scale synchronization assertion (ESS).**  For every
> finite-alphabet stationary mixing zero-entropy process `nu` and every
> finite list of centered bounded one-site functions, the product observable
> `V` in (0.3) satisfies
>
> ```text
> inf_(theta>0) theta^(-1)
>   liminf_N N^(-1)log E exp(theta sum_(t<N)V_t)=0.   (8.1)
> ```

R-608 disproves ESS.  Inside the explicit staircase with cuts `r_n=n+2`
and spacers `0,1,...,r_n-1`, paint one height-`2N` Rokhlin subtower of mass
`1/[4N(N+1)]` for every `N`.  One fixed fair sign name then has an all-plus
`N`-run of probability at least `1/[8N(N+1)]`.  Squaring two independent
copies makes every finite Walsh coefficient nonnegative while keeping zero
entropy and mixing of all orders.  On `r` independent copies, the product
potential in (0.3) has

```text
lim_N N^(-1)log E exp(theta sum_(t<N)V_t)=theta
                                                (theta>0).       (8.2)
```

Thus even all-orders mixing permits coherent islands of probability
`exp(-o(N))` at every scale.  ESS was target-strength as a hypothetical
criterion, but it is not a theorem available from these hypotheses.

The alternative synchronization mechanisms stop earlier:

1. **Uniform remote radius.**  False for every nontrivial mixing name by
   Proposition 5.2.
2. **Strong compactness of individual decoders.**  False by the weakly-null,
   constant-norm orbit calculation (5.9).
3. **Radius merely smaller than the neighboring gap.**  Insufficient: the
   decoder still moves, and mixing has no uniform modulus for its growing
   cylinder.
4. **Uniform Bezout radius.**  False for unrestricted separated filters by
   (6.5).  Showing that one fixed biased source forbids this arithmetic
   escape is itself an origin-sensitive theorem.
5. **`j`--`N` diagonal compactness.**  The legal order is Lemma 2.2 and
   forces `N<<D_j`; the boundary order forces `D_j<<N`.  Compactness does not
   reverse either inequality.
6. **Entropy additivity over translated checks.**  False.  The affine code
   and recurrence show exact reuse, while R-592's syndrome rank has slope
   one after a fixed catalogue.
7. **Entropy saturation of a fixed gcd syndrome.**  This is valid and gives
   iid quotient attenuation as in R-592, but exact saturation is an extra
   hypothesis and does not synchronize a moving superlacunary catalogue.
8. **Finite dilation catalogues.**  Theorem 6.1 is type-correct and, at odd
   order, its first `r` filters have unit gcd.  They share one moving inverse
   boundary and repeat the same pressure inequality; adding their ledgers
   would require an unproved cross-scale proper-product joining.

Hence R-603 produces a sharp conditional order-reduction theorem and an
unconditional necessary pressure/large-deviation signature of failure.
R-608 proves that this signature is not sufficient and that the proposed
universal ESS is false.  Neither report proves Rokhlin multiple mixing.

## 9. Executable audit

`verify_r603_entropy_scale_sync.py` checks:

1. the odd/even finite-dilate gcd dichotomy, a three-dilate unit-gcd family
   with escaping common Bezout radius, and the pure-top coordinate expansion;
2. exact Euclidean identities, minimal canonical degrees, escaping
   internally separated coprime pairs, and the two-filter rank boundary;
3. cyclic affine codes, pairwise temporal independence, exact proper-role
   marginals, top-secret reuse, entropy/KL identities, event scale, and the
   Gibbs variational inequality;
4. stationarity and `D`-step primitivity of the noisy recurrence, its pure
   top shape law, exact block entropy, and the hard nonmixing endpoint;
5. a decreasing sublinear Shannon profile for which the radius estimate at
   a comparable boundary diverges.

The checker labels the cyclic and hard models nonmixing and the soft
primitive model positive-entropy.  It makes no counterexample claim.
