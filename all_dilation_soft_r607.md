# R-607 — All-dilation soft Fourier catalogues

**Status:** completed/registered audit (2026-07-15 UTC).  No order descent is
claimed.

## 0. Verdict

Let

```text
phi(Q)=E product_(n in supp Q) X_n,
```

where `X_n` is one stationary fair sign process and finite Laurent
polynomials are read over `F_2`.  The all-root lift is valid in the following
strong form.  From a least-order defect one obtains one fixed mixing fair
sign process, one fixed pairwise-separated fixed-weight sequence `P_m`, and

```text
phi(P_m(u^s)) >= delta_s > 0       (every m, every fixed s>=1),       (0.1)
```

with all Walsh coefficients nonnegative.  The process and the sequence do
not depend on `s`.  The constants may decay arbitrarily fast.  Section 1
gives a direct quantifier audit.

The exact algebraic catalogue is also strong but does not close the soft
problem.

1. For odd weight `r`, the first `r` dilates have unit gcd.  Common roots,
   resultants, and the power-sum generating function therefore give exact
   annihilator information.  They do not turn positive Fourier coefficients
   into approximate annihilators.
2. The dilation means `a_s=phi(P(u^s))` are not a Hankel or Toeplitz
   positive-definite sequence.  The correct positive object is the Gram
   kernel `phi(Q_i+Q_j)`.  Even literal orthogonality of an infinite
   catalogue gives only an `ell^2` bound on its means, fully compatible with
   all `delta_s>0`.
3. For a trinomial and `k=2^t+1` there is an exact certificate

   ```text
   P(u^k)+Q_tP = binomial,          wt(Q_t)<=3^t+2.                  (0.2)
   ```

   For each fixed `t` its load is uniform in the moving exponents, but the
   load grows with `t`.  A Fourier-positive law can give every input of a
   certificate the same bias `beta<=1/2` and give its exact product mean
   zero.  Thus bounded load at each fixed `t` supplies no soft lower bound.
4. A stationary hard-phase mixture realizes (0.1), with any positive
   summable phase weights, on the separated trinomials

   ```text
   P_m=1+u^(N_m)+u^(2N_m),          N_m=1 (mod 3),                  (0.3)
   ```

   while remaining fair and globally Fourier-nonnegative.  Its proper faces
   along the displayed rows tend to product.  It is not mixing, and the
   failure is explicit at two points.
5. At the opposite boundary, for every one fixed polynomial `P` there is one
   fair all-orders-mixing process with nonnegative Walsh table and a positive
   coefficient at `P(u^s)` for every `s`.  It is a countable product of
   primitive noisy recurrences.  What it does not provide is one source
   uniform over a moving separated sequence `P_m`.

Consequently no power-sum, PSD, gcd/resultant, or bounded-certificate
inequality audited here rules out an arbitrarily decaying positive profile.
Constructing the last missing stress—one fixed mixing process uniform over
moving `P_m`—would already be a counterexample to Rokhlin multiple mixing,
because its `s=1` row is the original failure.  Conversely, the audited
all-root lift constructs exactly such a catalogue from any least-order
counterexample.  The remaining assertion is therefore genuinely
one-source/moving-row rigidity, not another finite algebra lemma.

Throughout, `wt(Q)` is Hamming weight after cancellation over `F_2`, and a
monomial translation is a unit and is suppressed when harmless.

## 1. Direct audit of the all-root lift

Assume that `T` mixes through order `r-1`, `Z` is one fair sign, and

```text
phi_Z(A)>=0                         for every finite A,              (1.1)
P_m=sum_(i<r)u^(n_(i,m)),           sep(P_m)->infinity,             (1.2)
phi_Z(P_m)>=rho>0                    for every m.                    (1.3)
```

The harmless deletion of a finite prefix is included in (1.3).

For `k>=1`, on `X^k` define the cyclic root

```text
R_k(x_0,...,x_(k-1))=(x_1,...,x_(k-1),T x_0).                       (1.4)
```

Then `R_k^k=T^(times k)`.  For the Euclidean division

```text
t=qk+j,                 0<=j<k,                                    (1.5)
```

valid also for negative `t`, the coordinate-zero sign satisfies

```text
Z^(k) o R_k^t = Z o T^q on internal coordinate j.                  (1.6)
```

Let

```text
S=product_(k>=1) R_k,
w_k>0,                  C=sum_k w_k<infinity,
H=C^(-1)sum_k w_k Z^(k).                                             (1.7)
```

The series is absolutely convergent, `|H|<=1`, and `E H=0`.

### Theorem 1.1 (one process and every positive dilation)

For every `s>=1` and every `m`,

```text
E product_(i<r) H o S^(s n_(i,m))
   >= C^(-r)w_s^r rho.                                               (1.8)
```

Moreover every finite correlation of the stationary real process
`H o S^n` is nonnegative.

#### Proof

Expand the left side absolutely over lane assignments
`kappa:{0,...,r-1}->N`.  In lane `k`, split the selected roles further by
the residue

```text
j congruent s n_(i,m) (mod k).
```

Independence of the lanes and of their `k` internal source coordinates
gives the exact summand

```text
C^(-r) product_i w_(kappa(i))
 product_k product_(0<=j<k)
 phi_Z(sum_(i:kappa(i)=k, s n_(i,m)=j mod k)
             u^(floor(s n_(i,m)/k))).                                (1.9)
```

Every factor is nonnegative by (1.1).  For the constant assignment
`kappa(i)=s`, every residue is zero and every quotient is `n_(i,m)`, so
that summand is exactly `C^(-r)w_s^r phi_Z(P_m)`.  This proves (1.8).
The identical expansion for an arbitrary finite time set proves the last
claim.  Notice that no subsequence, residue selection, mixing rate, or
limit in `s` has entered the calculation.  QED.

Each `R_k` preserves every mixing order already known for `T`: take residues
modulo `k` and use `R_k^k=T^(times k)`.  A countable product preserves each
fixed mixing order first on cylinder functions and then by density.  Thus
`S` is mixing and still mixes through order `r-1`.

Use an independent iid uniform coordinate and threshold `H` to a sign `Y`
with

```text
E(Y_0 | H)=H.                                                        (1.10)
```

At distinct physical times the auxiliary coordinates are conditionally
independent, hence every Walsh coefficient of `Y` equals the corresponding
correlation of `H`.  Finally take two independent copies and put `G=YY'`.
Then `G` is fair and mixing, and

```text
phi_G(A)=phi_Y(A)^2>=0,
phi_G(P_m(u^s))
 >= delta_s:=C^(-2r)w_s^(2r)rho^2>0.                                (1.11)
```

This verifies the exact input of R-607, including one source, one sequence,
all `m`, and all positive integer `s`.

The iid threshold in (1.10) is convenient because it gives an exact
finite-stage identity, but it adds entropy.  R-608 Theorem 5.1 supplies a
zero-entropy replacement.  Take an independent nonatomic zero-entropy
rank-one system which mixes of all orders, choose a uniform measurable
coordinate `U`, and threshold by

```text
B(y,z)=2 1_[U(z)<=(1+H(y))/2]-1.                                    (1.12)
```

For every fixed separating row, all-orders mixing of the auxiliary makes
the `B` correlation converge to the `H` correlation.  The convergence is
uniform in the random threshold vector: both sides change by at most twice
the `ell^1` change of the thresholds, so a fixed finite grid reduces the
claim to finitely many applications of mixing.  Squaring two independent
copies gives a fair sign with every Walsh coefficient exactly nonnegative.
Finite and countable products of zero-entropy systems still have zero
entropy.  Thus, starting from the zero-entropy least-order reduction, the
all-root normal form can remain zero entropy with

```text
liminf_m phi_G(P_m(u^s))>0                   for every fixed s.       (1.13)
```

The scope distinction is worth recording.  Bernoulli thresholding gives
the literal lower bound for every finite `m` in (1.11).  Zero-entropy
thresholding gives the asymptotic statement (1.13) on one countable
diagonal subsequence; a threshold depending on an iid time coordinate is
not smuggled into the zero-entropy claim.  All arguments below use only the
fixed-`s` liminf statement.

The profile has no useful uniform lower bound.  More precisely, this lane
construction realizes any prescribed positive profile of the form
`const*w_s^(2r)` with `sum w_s<infinity`.  Equivalently, up to a common
factor it realizes every profile satisfying

```text
sum_s delta_s^(1/(2r))<infinity.                                    (1.14)
```

Multiplying `H` by any `0<lambda<1` before thresholding attenuates all
coefficients by `lambda^(2r)`.  It would be incorrect to claim from (1.11)
that every merely summable prescribed profile is obtainable: (1.14) is the
actual load condition of this linear lane construction.

## 2. What stationarity and Hilbert positivity really say

For finite Laurent polynomials `Q_i`, the only automatic PSD matrix is

```text
K_(ij)=phi(Q_i+Q_j)
      =<chi_(Q_i),chi_(Q_j)>_(L2).                                  (2.1)
```

Including `Q_0=0` shows that

```text
[ 1       a^T ]
[ a        K  ] >=0,                 a_i=phi(Q_i),                  (2.2)
```

or equivalently `K-aa^T>=0` on the nonconstant indices.  This is a Gram
constraint on pairs of characters, not a Hankel constraint on the list of
their means.

### Lemma 2.1 (the strongest two-character zero-product bound)

If `phi(A+B)=0`, then

```text
phi(A)^2+phi(B)^2<=1.                                                (2.3)
```

Indeed, take the determinant of the Gram matrix of
`1,chi_A,chi_B`.  The bound is sharp.  It is useless for a certificate
unless one has a positive lower bound for the *whole multiplier character*
`chi_B`, not merely for each factor used to build it.

More generally, if characters `chi_(Q_j)` are orthonormal, Bessel gives

```text
sum_j phi(Q_j)^2<=1.                                                 (2.4)
```

Thus even an idealized argument which turned all distinct dilates into
orthogonal characters would allow every coefficient to be positive; it
would prove at most square summability.

There is a genuine Toeplitz statement, but its variable is translation.
For fixed blocks `A_1,...,A_M`, every block matrix

```text
[phi(u^(n_i)A_i+u^(n_j)A_j)]_(ij)                                  (2.5)
```

is PSD.  If the source is mixing, then for each *fixed* pair `A_i,A_j`,

```text
phi(A_i+u^nA_j)-phi(A_i)phi(A_j) -> 0       as |n|->infinity.        (2.6)
```

In R-607, `A_i=P_m(u^s)` and all useful certificate translations move with
`m`.  Qualitative mixing supplies no estimate uniform in this moving block.
Equation (2.6) is the exact one-source contribution; replacing it by a
uniform mixing rate would assume the missing theorem.

## 3. Power sums, common roots, and resultants

Normalize

```text
P(u)=sum_(i=1)^r u^(a_i),              a_i distinct.                 (3.1)
```

If `alpha!=0` is a common root of `P(u),...,P(u^r)` and
`z_i=alpha^(a_i)`, then

```text
p_s=sum_i z_i^s=0,                     1<=s<=r.                      (3.2)
```

The formal power-sum generating function is

```text
sum_(s>=1)p_s z^s=sum_i z_i z/(1-z_i z).                            (3.3)
```

Newton's `r`th identity makes (3.2) impossible when `r` is odd, because it
would give `product_i z_i=0`.  Hence

```text
gcd(P(u),P(u^2),...,P(u^r))=1             (r odd).                  (3.4)
```

When `r` is even, `1+u` divides every displayed dilate.  Every other common
irreducible factor is cyclotomic: a nonzero algebraic element over a finite
field has finite multiplicative order, and a Frobenius power handles root
multiplicity.  These statements also characterize vanishing resultants.

Pairwise resultants are much weaker than (3.4).  In characteristic two,

```text
P(u^(2^t))=P(u)^(2^t),                                               (3.5)
```

so many pairs have a large common factor even though the collective first
`r` dilates have unit gcd.  Conversely, a unit gcd gives fixed-stage Bezout
coefficients `B_s` with

```text
sum_s B_sP(u^s)=1.                                                   (3.6)
```

On signs this says that a finite product of translated syndrome signs is
the fair source sign `X_0`.  Its expectation is therefore zero.  Nothing in
(3.6) lower-bounds that joint product from the positive means of its
factors.

The category distinction is important: (3.3) concerns the algebraic values
`P(alpha^s)`.  The soft numbers

```text
a_s=phi(P(u^s))                                                      (3.7)
```

are expectations of different characters and do not satisfy (3.3),
Newton's recurrence, or any resultant identity.

## 4. The full trinomial certificate family

After translation write a trinomial as

```text
P=1+x+y,                    x=u^a, y=u^b.                            (4.1)
```

Fix `t>=1`, put `q=2^t`, `k=q+1`, and define in `F_2[x,y]`

```text
Q_t=sum_(j=0)^q y^(q-j)(1+x)^j.                                    (4.2)
```

### Proposition 4.1 (exact load and endpoint)

One has

```text
P(u^k)+Q_tP=x+x^q,                                                   (4.3)
wt_(x,y)(Q_t)=3^t+2.                                                 (4.4)
```

After substituting `x=u^a,y=u^b`, collisions can only reduce the weight, so
the one-variable multiplier has weight at most `3^t+2`, uniformly in
`a,b`.

#### Proof

Since `q` is a power of two,

```text
Q_t(y+1+x)=y^(q+1)+(1+x)^(q+1).
```

Adding `1+x^(q+1)+y^(q+1)` leaves
`1+x^(q+1)+(1+x)^(q+1)=x+x^q`, proving (4.3).  Terms with different
`y`-degree cannot cancel in (4.2), and

```text
sum_(j=0)^q 2^(popcount(j))=3^t+2,                                  (4.5)
```

which proves (4.4).  QED.

For a separated moving trinomial, the endpoint in (4.3) is a two-point
character whose gap tends to infinity.  Mixing therefore sends its mean to
zero.  But the certificate uses one `P(u^k)` syndrome and up to `3^t+2`
translated `P` syndromes.  The following exact law shows why their marginal
biases do not survive multiplication.

### Lemma 4.2 (sharp soft certificate killer)

Let `N>=2`.  The sharp common-bias threshold at which the mean of a product
of `N` signs is forced positive is `(N-1)/N`.

More precisely, if `E D_j>=beta`, then the pointwise Frechet inequality

```text
product_(j=1)^N D_j >=sum_(j=1)^N D_j-(N-1)                          (4.6)
```

gives

```text
E product_jD_j>=N beta-(N-1).                                       (4.7)
```

Conversely, for every `0<=beta<=(N-1)/N`, there is a law of
`D_1,...,D_N` whose every Walsh moment is nonnegative, for which

```text
E D_j=beta,                   E product_jD_j=0.                       (4.8)
```

At the endpoint, put mass `1/2` on the all-plus word and mass `1/(2N)` on
each word having exactly one negative coordinate.  For every subset `A`,

```text
E product_(j in A)D_j=1-|A|/N>=0.                                   (4.9)
```

Mixing this law with Haar realizes every smaller `beta`.  If an endpoint
sign `B=product_jD_j` is adjoined, every Walsh moment of the enlarged law
is still nonnegative, `E B=0`, and the exact certificate relation holds
almost surely.

For the generic certificate (4.3), `N=1+wt(Q_t)<=3^t+3`; at `t=1` the
generic threshold is `5/6`, while the AP collision has four occurrences
and threshold `3/4`.  This is an abstract certificate law, not a claimed
graph cluster.  It proves sharply that bounded load at a fixed dilation
does not harden an arbitrary soft bias.  The all-root lift can in any event
be attenuated far below these thresholds.

Combining (4.3) with Lemma 2.1 yields only

```text
limsup_m [phi(P_m(u^k))^2+phi(Q_tP_m)^2] <=1.                        (4.10)
```

Lemma 4.2 permits the second term to be zero despite all the input biases.

## 5. Arbitrary summable soft marginals and false moment matrices

The simplest abstract stress is a Fourier perturbation of Haar measure.

### Lemma 5.1 (countable nonnegative-Walsh perturbation)

Let `V` be a countable `F_2` vector space, let `q_j` be distinct nonzero
elements, and let `b_j>=0` with `sum_j b_j<=1`.  On the compact dual
`widehat V` define

```text
dnu/dm=1+sum_j b_j chi_(q_j),                                       (5.1)
```

where `m` is Haar measure.  The series converges uniformly, the density is
nonnegative, and

```text
hat nu(0)=1,
hat nu(q_j)=b_j,
hat nu(q)=0                   otherwise.                            (5.2)
```

Thus every Walsh coefficient is nonnegative, every selected singleton
syndrome has its prescribed summable bias, and every unselected joint
certificate has mean zero.

For a normalized nonconstant polynomial `P`, the additive vectors
`P(u^s)`, `s>=1`, are linearly independent: in a nontrivial finite sum the
largest dilation has a unique largest degree.  Lemma 5.1 therefore makes

```text
phi(P(u^s))=b_s                                                     (5.3)
```

with an arbitrary summable positive sequence.  If every `P(u^s)` has
weight at least two, coordinate singletons remain fair.  This law lives on
the actual sign configuration dual, but it is not stationary; its purpose
is to exclude any purported purely PSD/power-series restriction on the
numbers `(a_s)`.

There is also a stationary counterexample to the guessed Hankel or dilation
Toeplitz property.  Put

```text
h_d=1+u^d+u^(2d),
K_d={x: chi_(u^t h_d)(x)=1 for every t in Z},                         (5.4)
```

and let `mu_d` be Haar measure on `K_d`.  Its Fourier table is

```text
hat mu_d(Q)=1_[h_d divides Q].                                      (5.5)
```

Take `P_N=h_N` with `N=1 (mod 3)` and use `mu_1`.  Reduction modulo
`h_1` gives

```text
a_s=hat mu_1(P_N(u^s))=1_[3 does not divide s].                      (5.6)
```

Consequently

```text
sum_(s>=1)a_s z^s=(z+z^2)/(1-z^3),                                 (5.7)
```

but the Hankel matrix indexed by `1,2,3` is

```text
[1 0 1]
[0 1 1]
[1 1 0],                    determinant=-2.                         (5.8)
```

It is not PSD.  Even inserting the conventional value `b_0=1`, the
Toeplitz minor on positions `{0,1,3}` is

```text
[1 1 0]
[1 1 1]
[0 1 1],                    determinant=-1.                         (5.9)
```

Thus neither moment-matrix route applies to dilation means.  The law
`mu_1` is stationary and fair but periodic/nonmixing, which is irrelevant
to the purely probabilistic PSD claim being refuted.

## 6. One stationary all-dilation hard-phase stress

The preceding cyclotomic phases can be combined without losing global
Fourier nonnegativity.

Choose `w_d>0` with `W=sum_d w_d<=1` and put

```text
nu=(1-W)m+sum_(d>=1)w_d mu_d,                                      (6.1)
```

where `m` is full Haar measure on the sign shift.  This is one stationary
fair law and

```text
hat nu(Q)=sum_(d:h_d divides Q) w_d>=0               (Q!=0).        (6.2)
```

Let

```text
L_m=lcm(1,...,m),              N_m=1+3L_m,
P_m=h_(N_m).                                                         (6.3)
```

The three exponents of `P_m` separate.  Since, for `N=1 (mod 3)`,

```text
1+z+z^2 divides 1+z^N+z^(2N),                                     (6.4)
```

substitution `z=u^s` gives

```text
h_s divides P_m(u^s),
hat nu(P_m(u^s))>=w_s                 (every m,s>=1).                (6.5)
```

This is the full all-dilation lower-bound ledger on one stationary source.
It even has asymptotically correct proper faces along the selected rows.
For `d<=m`, every root `alpha` of `h_d` obeys `alpha^(3d)=1` and
`alpha!=1`, while `N_m=1 (mod 3d)`.  Hence

```text
h_d does not divide 1+u^(N_m).                                    (6.6)
```

The only two-point contributions come from the tail phases, so

```text
0<=hat nu(1+u^(N_m))<=sum_(d>m)w_d ->0.                            (6.7)
```

The other proper face is a translate of the same binomial; singletons are
exactly fair.  Thus the raw top coefficient in (6.5) is asymptotically a
connected triple coefficient along these rows.

The missing hypothesis is exposed without ambiguity.  Since
`h_1` divides `1+u^(3n)`,

```text
E_nu X_0X_(3n)>=w_1                  for every n.                    (6.8)
```

The source is not mixing.  Replacing the invariant phase selector in
(6.1) by an unproved mixing selector while retaining (6.5) uniformly over
the growing rows is precisely the hard part; ordinary ergodicization does
not do it.

## 7. Primitive noisy recurrences: a mixing infinite catalogue for one P

There is a complementary exact stress in which mixing is retained and the
polynomial is fixed.

Let `R in F_2[u]` have constant and leading coefficient one and degree `D`.
For `0<eta<1`, define the binary recurrence

```text
xi_(n+D)=epsilon_n+
 sum_(0<=j<D, u^j in supp R) xi_(n+j)             (mod 2),          (7.1)
E(-1)^(epsilon_n)=eta.                                                (7.2)
```

The stationary register law is uniform on `F_2^D`.  In `D` steps every
register reaches every other register with positive probability, so the
finite-state chain is primitive and its two-sided shift mixes of all
orders.  Polynomial division gives its exact Fourier table:

```text
phi_(R,eta)(Q)=
  eta^(wt B),          if Q=BR,
  0,                   if R does not divide Q.                         (7.3)
```

All coefficients are nonnegative and coordinate singletons are fair.

### Theorem 7.1 (one mixing source, every dilation of one fixed P)

Fix a polynomial `P` of weight `r>=2`.  Choose `c_s>0` with
`sum_s c_s<=1` and `0<eta_s<1`.  For every `s`, take an independent
primitive recurrence (7.1) with generator

```text
R_s=P(u^s)
```

and parameter `eta_s`.  On their countable product put

```text
H_n=sum_(s>=1)c_s X_n^(s).                                          (7.4)
```

Threshold `H` with independent iid uniforms to a fair sign process `G`.
Then `G` mixes of all orders,

```text
phi_G(A)>=0                              for every finite A,          (7.5)
phi_G(P(u^s))>=c_s^r eta_s>0             for every s>=1.             (7.6)
```

#### Proof

For a finite `A`, expand its `H` correlation over maps
`kappa:A->N`.  Independence gives

```text
E product_(a in A)H_a
=sum_kappa product_(a in A)c_(kappa(a))
  product_s phi_(R_s,eta_s)(sum_(a:kappa(a)=s)u^a).                  (7.7)
```

The series is absolutely convergent and every term is nonnegative by
(7.3), proving (7.5) after thresholding.  For `A=supp P(u^s)`, the constant
assignment `kappa(a)=s` contributes exactly `c_s^r eta_s`, proving (7.6).
Countable products of all-orders-mixing systems mix at each fixed order by
cylinder approximation, and thresholding is a factor construction.  QED.

For example, `c_s=2^(-s)` and `eta_s=1/2` give the explicit profile
`2^(-rs-1)`.  There is no conflict with all-orders mixing: as the dilation
itself tends to infinity, this profile tends to zero.

The theorem shows that a power-sum or generating-function inequality cannot
use merely “one stationary mixing process and all dilations of a
polynomial.”  R-607 additionally has infinitely many moving `P_m` and a
lower bound uniform in `m`.  If one repeats (7.4) with coordinates indexed
by `(m,s)`, its direct positive lower bound is
`c_(m,s)^r eta_(m,s)`.  A uniform positive bound in infinitely many `m`
would force the `ell^1` load `sum_(m,s)c_(m,s)` to diverge.  This is a
quantified failure of this construction, not a universal impossibility
theorem.

There is a sharper fixed-catalogue stress for the trinomial certificate.

### Proposition 7.2 (literal mixing certificate stress below `1/2`)

Fix `P=1+u^a+u^b`, `0<a<b`, and any `rho<1/2`.  There is one stationary
fair finite-state process `Z`, mixing of all orders and with every Walsh
coefficient nonnegative, such that

```text
phi_Z(P), phi_Z(P(u^2)), phi_Z(P(u^3)) >=rho,
phi_Z(u^a+u^(2a))=0.                                                (7.8)
```

Take independent primitive recurrence processes `X^(P)` and `Y^(P(u^3))`
with common noise bias `theta`.  Let `K_n` be an independent symmetric
two-state Markov chain with flip probability `epsilon`, and set

```text
Z_n=X_n if K_n=0,             Z_n=Y_n if K_n=1.                     (7.9)
```

Conditional on the selector pattern, every Walsh moment factors into
nonnegative recurrence moments, proving global nonnegativity.  Retaining
only the two constant-selector patterns gives

```text
phi_Z(P)      >=(1/2)(1-epsilon)^b theta,
phi_Z(P(u^2)) >=(1/2)(1-epsilon)^(2b) theta^3,
phi_Z(P(u^3)) >=(1/2)(1-epsilon)^(3b) theta.                         (7.10)
```

Here `P(u^2)=P^2`, whose quotient by `P` has weight three.  Choose `theta`
near one and then `epsilon*b` small to make all three bounds exceed `rho`.
For the endpoint `B=u^a+u^(2a)`, neither `P` nor `P(u^3)` divides `B`;
if its two sites choose different recurrences, independence and fairness
also give zero.  Hence its coefficient is exactly zero.  The product of the
three primitive finite-state chains is primitive, so `Z` mixes of all
orders.

The law depends on the exponents of `P`, especially through the selector
mixing time.  Thus even stationarity, all translations, literal mixing, and
the whole first-three-dilate catalogue do not give a uniform certificate
inequality one polynomial at a time.  Only uniformity over the moving
`P_m` in one fixed source remains unavailable.

## 8. Fixed common recurrences attenuate sparse moving rows

The hard mixture in Section 6 might suggest replacing each hard phase by a
primitive recurrence with parameter `eta<1`.  A general sparse-quotient
lemma shows why this loses the uniform defect.

### Lemma 8.1 (bounded quotient load is incompatible with separation)

Let `H` be a fixed nonunit Laurent polynomial.  Suppose

```text
P_m=H B_m,                    sup_m wt(P_m)<infinity,
sep(P_m)->infinity.                                                  (8.1)
```

Then

```text
wt(B_m)->infinity.                                                    (8.2)
```

#### Proof

If a subsequence had `wt(B_m)<=K`, normalize one exponent and pass to a
further subsequence.  Partition the at most `K` exponents into classes whose
mutual differences stay bounded.  Integer compactness makes the relative
pattern inside each class fixed, while different classes move apart.  Thus

```text
B_m=sum_(j=1)^J u^(t_(j,m)) C_j                                    (8.3)
```

with fixed nonzero `C_j` and pairwise-diverging `t_(j,m)`.  For large `m`,
the supports of the fixed nonzero polynomials `HC_j` in

```text
P_m=sum_j u^(t_(j,m))HC_j                                          (8.4)
```

are disjoint.  Separation of `P_m` forces every `HC_j` to be a monomial.
But a nonunit cannot divide a monomial in the Laurent UFD, a contradiction.
QED.

By (7.3), a fixed noisy recurrence based on `H` therefore gives

```text
phi(P_m)=eta^(wt B_m)->0                    (0<eta<1).                (8.5)
```

At `eta=1` the coefficient is hard, but the recurrence is finite
deterministic and nonmixing.  For the explicit cyclotomic family,

```text
wt((1+u^N+u^(2N))/(1+u+u^2))=(4N-1)/3
                         when N=1 (mod 3),                           (8.6)
```

Indeed, for `N=3k+1` the quotient support is

```text
union_(j=0)^(k-1){3j,3j+1}
 union {3k}
 union_(j=0)^(k-1){N+1+3j,N+2+3j};                                  (8.7)
```

multiplication by `1+u+u^2` leaves exactly the three exponents
`0,N,2N`.  Its cardinality is `4k+1=(4N-1)/3`.  Thus attenuation is
exponential in `N`.  This is the precise boundary
between a raw hard annihilator and a primitive soft recurrence.

## 9. Weighted infinite certificates and compactness over `s`

The all-root construction leaves a particularly small profile.  With
`p_s=w_s/C`,

```text
delta_s=rho^2 p_s^(2r),                 sum_s p_s=1,                 (9.1)
```

and an extra scalar attenuation is available.  In particular `delta` lies
in `ell^q` for every `q>=1/(2r)`.  This defeats each of the natural
infinite-certificate completions.

### 9.1 Hilbert sums give only dual-norm bounds

Suppose optimistically that certificate manipulations produced
orthonormal characters `F_s` with `<1,F_s>=delta_s`.  For every finitely
supported scalar vector `lambda`,

```text
|sum_s lambda_s delta_s|
 <=(sum_s|lambda_s|^2)^(1/2).                                       (9.2)
```

This is just Bessel/Cauchy--Schwarz, and (9.1) easily satisfies it.  A
bounded `L2` family of weighted sums has bounded `ell^2` coefficient load;
such sums cannot make the pairing with an arbitrarily attenuated `ell^2`
profile diverge.  Coefficients outside `ell^2` require a new cancellation
or norm estimate not supplied by PSD.

The conclusion remains the same for the true Gram kernel (2.1), whose
off-diagonal entries are merely nonnegative rather than zero.  Entrywise
positivity is not an upper frame bound and does not create a compact
component.

### 9.2 Infinite products are not Laurent characters

Every Bezout or resultant identity in `F_2[u,u^(-1)]` is finite.  A formal
infinite product of syndrome signs would correspond to an infinite-support
binary polynomial and is not a measurable finite Walsh character.  For
partial products to converge in `L2`, their tails must satisfy

```text
E product_(j=M+1)^N D_j ->1.                                        (9.3)
```

Soft singleton means do not imply (9.3).  In the independent stress with
`E D_j=delta_j`, the left side is `product_(j=M+1)^N delta_j`, which goes
the opposite way.  Lemma 4.2 can make a tail product exactly zero after two
factors while keeping every singleton mean positive.

Near-hard union bounds also become worse: a syndrome of mean `delta_s` has
error `(1-delta_s)/2`, asymptotic to `1/2` when `delta_s` is small.  An
infinite certificate has divergent error load, not a summable one.  The
summability of the *biases* in (9.1) is unrelated to summability of
near-hard errors.

An `L2`-bounded Riesz-product tilt does not repair this.  In the independent
stress, factors `1+lambda_sD_s` have squared-norm cost comparable to
`sum_s lambda_s^2`; bounded cost forces `lambda in ell^2`, while the linear
response `sum_s lambda_s delta_s` is finite by (9.2).  Leaving `ell^2`
loses bounded density/uniform integrability before it creates an exact
character.

### 9.3 There is no dilation Koopman operator

Stationarity implements translations by one unitary `U`, which is why
(2.5) is Toeplitz in translation.  It does not implement the decimation

```text
P(u^s) |-> P(u^(ts)).                                                 (9.4)
```

For a general stationary law, the coordinate map `X_n |-> X_(tn)` is not
measure preserving and need not even preserve the process law.  Hence the
characters indexed by `s` are not an orbit of a contraction or semigroup
on one Hilbert space.  Banach--Alaoglu may send a subsequence with
`delta_s->0` weakly to zero; it supplies no nonzero compact vector.

Finally, Lemma 5.1 applies simultaneously to any countable list of selected
certificate characters with summable assigned biases and sets every
unselected endpoint coefficient to zero.  This is an exact projective
stress for weighted algebraic catalogues.  It is not stationary, while
Section 6 supplies stationarity but not mixing.  The gap between those two
models is precisely the one-source moving-row input, not a missing choice
of infinite weights.

## 10. Raw bias, connected bias, and exact annihilators

These three notions must not be merged.

* A raw syndrome bias is `E chi_Q`.  In the recurrence (7.1), the defining
  check has raw bias `eta`, and its translated check process is literally
  iid noise.  This says nothing about a persistent moving connected defect
  in one fixed process.
* For fair coordinate signs, the raw full product on a separated `r`-row is
  centered.  At a least failed order, every proper partition moment tends
  to zero, so its limit agrees with the connected cumulant.  The hard-phase
  stress (6.1) arranges this along the displayed rows but fails mixing at
  other two-point rows.
* An exact annihilator is `phi(Q)=1`, equivalently `chi_Q=1` almost surely.
  Polynomial multiplication and Bezout identities can then be followed
  pointwise.  A soft coefficient `0<phi(Q)<1` only gives a marginal bias.
  Lemma 4.2 shows that even global Fourier nonnegativity supplies no
  positive joint-product bound.

The primitive examples in Sections 7--8 and the hard example in Section 6
sit on opposite sides of exactly this distinction.

## 11. What a successful inequality would still have to use

The all-root lift can be attenuated while keeping every `delta_s` positive.
Therefore an inequality of the forms

```text
sum_s c_s delta_s<=C,
sum_s delta_s^2<=C,
delta_s delta_t<=C_(s,t),                                            (11.1)
```

cannot close the problem: arbitrarily fast positive profiles satisfy all
such bounds.  A successful argument must force an *exact zero* at some
fixed dilation or amplify a soft marginal using graph provenance that is
absent from the abstract laws above.

The exact remaining assertion can be stated without mentioning multiple
mixing terminology:

> **One-source all-dilation zero assertion.**  Let one stationary fair
> mixing sign process have `phi(A)>=0` for all finite `A`.  Let `P_m` have
> fixed weight, pairwise-diverging support, and arise from one literal orbit
> sequence.  If for every fixed `s>=1`,
> `inf_m phi(P_m(u^s))>0`, then this configuration is impossible.

None of Sections 2--9 proves the assertion.  Dropping mixing gives the
construction (6.5); dropping the moving `m` gives Theorem 7.1; dropping
graph origin gives Lemmas 4.2 and 5.1.  These are exact boundary models, not
a restatement of the desired conclusion.

## 12. Executable audit

`verify_r607_all_dilation_soft.py` checks with exact integer and rational
arithmetic:

1. the cyclic-root lane expansion and its `w_s^r rho` distinguished term;
2. the trinomial identities (4.3), the exact formal load `3^t+2`, and
   one-variable substitutions through `t=6`;
3. the odd/even power-sum gcd dichotomy for every normalized polynomial of
   degree at most nine;
4. the countable-perturbation finite marginals and the complete Walsh table
   of both the elementary and sharp soft certificate killers;
5. the cyclotomic divisibilities, hard-phase all-dilation bounds, vanishing
   proper faces, and the negative Hankel/Toeplitz determinants;
6. primitivity of a noisy recurrence, its defining Fourier coefficient,
   the positive product-catalogue expansion, the fixed-trinomial Markov
   selector with bias above `0.49` and exact zero endpoint, and the exact
   quotient load `(4N-1)/3`.

The checker labels no construction in Sections 5--6 as mixing and makes no
moving-row one-transformation counterexample claim.  The zero-entropy
threshold uniformity is independently checked in
`verify_r608_pressure_cusp.py`.
