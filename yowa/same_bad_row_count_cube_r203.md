# R-203: repeated bad rows, count-vector collisions, and the fixed-observable smoothing boundary

## 0. Question and verdict

Let `G` be a centered sign in one mixing `Z`-system and let

```text
p=(p_0,...,p_(r-1))
```

be one row of distinct integer times.  Repeat this *same* row on every axis
at every cube depth.  An ordered word `(i_1,...,i_d)` no longer labels a
free cell: its observable is

```text
U^(p_(i_1)+...+p_(i_d))G,
```

so words collapse to count vectors, the depth axes are exactly
permutation-invariant, and further arithmetic collisions may occur after
evaluation on the one cyclic time axis.

This note combines those exact facts with Frobenius, the uniform
fixed-observable smoothing theorem R-177, and all translated copies of the
same bad line.  It obtains two fully quantified inequalities and an exact
binomial-certificate theorem.  They do not force a soft nonzero top
coefficient to vanish.

The strongest conclusions are as follows.

1. There is no depth/row interchange problem for the fixed observable
   `G`: for every sequence of rows and every `d_m->infinity`,
   `||A_(p(m))^(d_m)G||_q->0`.  This remains true when `d_m` is chosen after
   the row to force count-vector collisions.
2. The fixed-observable multilinear expansion isolates the matched-row
   coefficient with a positive collision weight `kappa_(p,d)`, but it also
   contains uncontrolled hybrid `r`-point correlations.  Even if those
   hybrids were zero, the matched weight tends to zero and R-177 gives no
   rate strong enough to divide by it.
3. Every fixed integer row polynomial divides a binomial.  The quotient can
   be lifted to one finite same-depth count-vector line network whose
   physical odd boundary consists of two cells.  Along separated rows the
   endpoint correlation tends to zero by ordinary twofold mixing of the
   fixed `G`.
4. If that network uses `K_p` lines, the exact universal estimate is

   ```text
   1-|<G,U^(N_p)G>| <= K_p(1-sigma rho_p),              (0.1)
   ```

   after choosing a target hard sign `sigma`.  Hence hard defects, or
   near-hard defects satisfying `K_p(1-sigma rho_p)->0`, are impossible.
   The certificate weights are unbounded, so (0.1) gives no information for
   a fixed soft `|rho|<1`.
5. For every fixed row and every `|rho|<1` there is an explicit finite-state
   mixing Markov sign process whose row law is exactly
   `2^(-r)(1+rho product_i x_i)`.  It has all the same-row cube,
   count-collision, Frobenius, endpoint-certificate, and R-177 properties,
   while its selected row coefficient is `rho!=0`.  The system changes when
   the row changes, so this is not a counterexample to multiple mixing; it
   proves that a successful inequality must use the escape of rows inside
   one fixed system with a quantitative cross-scale input.

No smoothing estimate below is applied to the moving line secret
`H_p=product_i U^(p_i)G`.

## 1. Exact same-row count cube

After a common translation and a permutation of roles, write

```text
0=p_0<p_1<...<p_(r-1).
```

This does not change a homogeneous correlation.  For a count vector

```text
a=(a_0,...,a_(r-1)) in N^r,       |a|=d,
tau_p(a)=sum_i a_i p_i,                                      (1.1)
```

put

```text
X_a=U^(tau_p(a))G.                                           (1.2)
```

If an ordered word has count vector `a`, its cube cell is literally `X_a`.
Thus the action of the whole symmetric group on the `d` depth axes fixes
every cell pointwise, rather than merely preserving its distribution.

Let

```text
H_p=product_(i<r) U^(p_i)G,
rho_p=int H_p dmu.                                           (1.3)
```

The line above a degree-`d` base `a` has top sign

```text
Y_a=product_(i<r) X_(a+e_i)
   =U^(tau_p(a))H_p,               E Y_a=rho_p.              (1.4)
```

The last equality is stationarity.  It is the exact content of “every
translated line has the same correlation”; it says nothing about the joint
law of several line signs `(Y_a)`.

### 1.1 Physical count collisions

Two abstract cells become the same orbit event precisely when

```text
a equivalent_p b  iff  (a-b) dot p=0.                        (1.5)
```

There are necessarily collisions at a row-dependent depth.

### Lemma 1.1 (quantified collision threshold)

Let `D=p_(r-1)-p_0`.  If

```text
binom(d+r-1,r-1)>dD+1,                                      (1.6)
```

then two different degree-`d` count vectors have the same physical time.
In particular it is enough that

```text
d^(r-2)>2(r-1)!(D+1).                                       (1.7)
```

#### Proof

There are `binom(d+r-1,r-1)` count vectors and all their sums lie among the
`dD+1` integers from zero to `dD`.  This proves (1.6).  Also

```text
binom(d+r-1,r-1)>=d^(r-1)/(r-1)!,
```

and (1.7) makes this larger than `dD+1`.  QED.

The collision by itself is tautological: it makes two cells, and the two
corresponding translated line secrets, literally identical.  Multiplying
the duplicate signs gives one and does not turn `E Y_a=rho_p` into
`rho_p^2`.

Rows can postpone (1.6) arbitrarily far.  For every fixed `d`, taking
`p_0=0` and `p_i=B^i` for `1<=i<r`, with `B>2d+1`, makes all
degree-at-most-`d` count sums distinct.  Thus collision depth cannot be
chosen before an arbitrary row.

### 1.2 Pascal local field versus the rank-one cyclic quotient

Because `p_0=0`, zero-face padding removes the coordinate `a_0`.  Across
all depths the abstract cells are therefore indexed by

```text
n=(a_1,...,a_(r-1)) in N^(r-1),
tau_p(n)=n dot p',       p'=(p_1,...,p_(r-1)).                (1.8)
```

The free local object is the Pascal field on `N^(r-1)` (or its stationary
two-sided extension on `Z^(r-1)`).  The finite-stage one-orbit array is its
rank-one quotient by

```text
Lambda_p={z in Z^(r-1):z dot p'=0}.                          (1.9)
```

This lattice has rank `r-2`.  Put

```text
lambda(p)=min{||z||_1:0!=z in Lambda_p}.                    (1.10)
```

The evaluation is injective on every `l1` ball of radius `<lambda(p)/2`.
Hence if `lambda(p(m))->infinity`, every fixed-depth local limit is the free
Pascal field and cannot see that the finite-stage action was rank one.

For the superlacunary row `p_0=0`, `p_i=B^i` for `i>=1`, base-`B`
uniqueness gives
`lambda(p)>=B` up to an inessential endpoint constant, while the visible
relations `B e_i-e_(i+1)` show the same linear scale is sufficient.  Thus
the integer relation is always present at each finite stage, but its
coefficients escape with the row.

The hard Pascal/Ledrappier stress is the Haar field of additive bits
`K_n in F_2` satisfying

```text
K_n+sum_(i=1)^(r-1)K_(n+e_i)=0.                             (1.11)
```

In signs `Z_n=(-1)^(K_n)`, every translated Pascal line obeys

```text
Z_n product_(i=1)^(r-1)Z_(n+e_i)=1.                         (1.12)
```

For `r=3` this is the classical three-dot Ledrappier relation.  Proper
subsets of a defining line are iid fair.  Independent full-support site
noise changes the hard value one to any prescribed soft line parameter
while retaining every fixed local Pascal symmetry.

If `lambda(p(m))` stays bounded instead, a fixed integer relation survives
after a subsequence and produces a bounded-depth quotient collision.  Such
resonant rows belong to the fixed-depth collision ledger.  A universal
argument must still handle the locally free branch
`lambda(p(m))->infinity`, on which (1.11)-(1.12) are the exact local stress
model.

## 2. Random-walk averages and the safe uniform quantifiers

Let

```text
A_p=(1/r)sum_(i<r) U^(p_i),
w_d(a)=d!/(a_0!...a_(r-1)!) r^(-d).                          (2.1)
```

Then the exact count collapse gives

```text
A_p^dG=sum_(|a|=d) w_d(a)X_a
      =sum_t mu_(p,d)(t) U^tG,                              (2.2)
```

where `mu_(p,d)` is the law of the sum of `d` iid uniform steps from the
row.

R-177 says that for every one fixed mixing system, fixed centered bounded
`G`, and finite `q>=2`,

```text
epsilon_q(d):=sup_(p_i distinct)||A_p^dG||_q ->0.            (2.3)
```

The quantifiers are

```text
forall epsilon>0 exists d_0(T,G,q,epsilon)
forall d>=d_0 forall distinct integer rows p:
       ||A_p^dG||_q<epsilon.                                (2.4)
```

Consequently, for arbitrary rows `p(m)` and arbitrary depths `d_m->infinity`,

```text
||A_(p(m))^(d_m)G||_q ->0.                                  (2.5)
```

In particular one may choose `d_m` after `p(m)` so that (1.6) holds and
still obtain (2.5).  This is a legitimate diagonal use of R-177.

The corresponding statement for the line secret is different.  For each
fixed `p`, ordinary spectral smoothing gives

```text
A_p^d(H_p-rho_p)->0 in L2             as d->infinity,         (2.6)
```

but its quantifiers are only

```text
forall p forall epsilon exists d_0(p,H_p,epsilon) ... .      (2.7)
```

The vector `H_p` and its spectral measure move with the row.  Neither

```text
sup_p||A_p^d(H_p-rho_p)||_2->0                              (2.8)
```

nor (2.8) along a bad row sequence follows from R-177.

It is important that (2.3) really is uniform in the coefficients of the
primitive rank-one relation (1.9): it uses only the maximal atom of the
random-walk increment.  What is not uniform in those coefficients is any
operation which *uses* `Lambda_p`: the first collision depth, the support
and depth of a binomial quotient, and the joint law of the resulting line
secrets.  Uniform smoothing of the quotient walk does not give uniform
control of its escaping kernel relation.

## 3. The strongest fixed-observable coefficient inequality

There is a natural way to make the matched row occur in a product of
smoothed copies of the fixed `G`.  The exact ledger shows both why it is
tempting and why it is insufficient.

Put `F_(p,d)=A_p^dG` and

```text
J_(p,d)=int product_(i<r) U^(p_i)F_(p,d) dmu.                (3.1)
```

Hölder and (2.3) give the uniform bound

```text
|J_(p,d)|<=||F_(p,d)||_r^r<=epsilon_r(d)^r.                 (3.2)
```

Expanding (2.2) independently in all roles gives

```text
J_(p,d)
 =sum_(t_0,...,t_(r-1)) product_i mu_(p,d)(t_i)
    int product_i U^(p_i+t_i)G dmu.                         (3.3)
```

The terms with all `t_i=t` are common translates of the original line.
Define

```text
kappa_(p,d)=sum_t mu_(p,d)(t)^r,                             (3.4)

R_(p,d)=sum_(not all t_i equal) product_i mu_(p,d)(t_i)
          int product_i U^(p_i+t_i)G dmu.                   (3.5)
```

Then

```text
J_(p,d)=kappa_(p,d)rho_p+R_(p,d),                            (3.6)

kappa_(p,d)|rho_p|
 <=epsilon_r(d)^r+|R_(p,d)|.                                (3.7)
```

This is a fully uniform fixed-observable inequality.  It does not contain
`H_p` inside a smoothing norm.

### Lemma 3.1 (exact size range of the matched weight)

Let

```text
alpha_(r,d)=sum_(|a|=d) w_d(a)^r.
```

There is a constant `C_r` such that, for every distinct integer row,

```text
alpha_(r,d)<=kappa_(p,d)<=C_r d^(-(r-1)/2),                 (3.8)

alpha_(r,d)=Theta_r(d^(-(r-1)^2/2)).                         (3.9)
```

#### Proof

The time-sum law is the pushforward of the multinomial count law.  Merging
atoms increases the `l^r` power sum, proving the lower bound.  The
multivariate local central limit theorem for the fixed uniform multinomial
law gives (3.9).  For the upper bound,

```text
sum_t mu(t)^r<=||mu||_infinity^(r-1).
```

Kolmogorov--Rogozin gives `||mu_(p,d)||_infinity<=C/sqrt(d)` uniformly over
all distinct integer supports, because every one-step atom has mass
`1/r<=1/2`.  QED.

The rank-one relation has a precise crossover which the uniform bound
deliberately ignores.  If

```text
2d<lambda(p),
```

then no two degree-`d` count vectors merge, and therefore

```text
kappa_(p,d)=alpha_(r,d).                                    (3.10)
```

For one fixed `p`, the one-dimensional lattice local central limit theorem
instead gives

```text
kappa_(p,d)=Theta_(p,r)(d^(-(r-1)/2))
```

after `d->infinity`.  The transition from the `(r-1)`-dimensional Pascal
power in (3.9) to this rank-one power can occur only when the walk resolves
a vector of `Lambda_p`.  Its threshold is not uniform when
`lambda(p)->infinity`.  R-177's coefficient-uniform concentration estimate
does not locate this crossover and supplies no coefficient-uniform gain
from it.

There are two independent gaps in trying to send `d` to infinity in (3.7).

1. A nonmatched tuple in (3.5) can still consist of `r` distinct separated
   physical times.  Mixing through order `r-1` gives no estimate for it.
   Count-vector symmetry does not change that arity.
2. Even under the extra hypothesis that the hybrid remainder vanishes, one
   would obtain only

   ```text
   alpha_(r,d)|rho|<=epsilon_r(d)^r.                         (3.11)
   ```

   Both sides' prefactors tend to zero.  R-177 is qualitative and does not
   imply `epsilon_r(d)^r=o(alpha_(r,d))`; Rajchman decay may be arbitrarily
   slow.

More precisely, for a row sequence with `rho_(p(m))->rho`, (3.7) forces
`rho=0` if there are depths `d_j->infinity` such that

```text
limsup_j [epsilon_r(d_j)^r
          +limsup_m |R_(p(m),d_j)|]/alpha_(r,d_j)=0.         (3.12)
```

Neither term in (3.12) is controlled by the present hypotheses.  Equation
(3.12), rather than the unquantified phrase “smooth and take a diagonal,”
is the exact missing estimate.

## 4. Frobenius returns the same arity

Use the multivariate binary polynomial

```text
L=x_0+...+x_(r-1).
```

Line multiplication is multiplication by `L`.  In characteristic two,

```text
L^(2^k)=sum_i x_i^(2^k),                                   (4.1)

L^(2^k-1)=product_(j=0)^(k-1)
              (sum_i x_i^(2^j)).                           (4.2)
```

Before physical evaluation, (4.2) has exactly `r^k` distinct monomials:
each binary digit `2^j` is assigned to one of the `r` coordinates.  For
signs, multiplication is addition of supports modulo two, so (4.1) gives
the exact line-network identity

```text
product_(a in supp L^(2^k-1)) U^(a dot p)H_p
   =product_(i<r) U^(2^k p_i)G
   =H_(2^k p).                                               (4.3)
```

After the evaluation `x_i |-> u^(p_i)`, equal line translations cancel in
pairs on the left.  This is the complete effect of exact count-vector
collisions; (4.3) remains true.

Taking expectations in (4.3) does **not** give
`rho_(2^k p)=rho_p^(r^k)`.  The `r^k` line signs need not be independent.
The right side still exposes exactly `r` cells, at a Frobenius dilation of
the original row.  If `p=p(m)` is separated, then `2^k p(m)` is separated
for every fixed `k`, but its `r`-point coefficient is another instance of
the unknown top order.

The limit choices are therefore:

```text
fix k, then m->infinity:     still an r-point limit;
fix m, then k->infinity:     a separated r-row in one fixed system;
k=k(m)->infinity:            no uniform r-mixing estimate.   (4.4)
```

None is licensed by mixing through order `r-1`.

## 5. Every fixed row has a two-cell count-cube certificate

Frobenius gives the minimum `r`-cell boundary at a controlled special
depth.  General arithmetic collisions eventually give a two-cell physical
boundary, but at a row-dependent and potentially enormous cost.

Let

```text
g=gcd(p_1,...,p_(r-1)),       s_i=p_i/g,
D=s_(r-1),
P(v)=sum_(i<r) v^(s_i) in F_2[v].                            (5.1)
```

Thus `P` has degree `D` and constant term one.

### Theorem 5.1 (binomial certificate lifted to one count depth)

There is an integer `N_p` with

```text
D<=N_p<=2^D-1,
P(v) divides 1+v^(N_p).                                     (5.2)
```

For every `ell>=1`, put

```text
Q_(p,ell)(v)=(1+v^(ell N_p))/P(v),
K_(p,ell)=wt(Q_(p,ell)).                                    (5.3)
```

There are a shift `M_(p,ell)`, one depth `h_(p,ell)`, and degree-`h`
count vectors `a(t)`, one for every `t in supp Q_(p,ell)`, such that

```text
tau_p(a(t))=g(M_(p,ell)+t),                                 (5.4)
```

and the corresponding product of exactly `K_(p,ell)` translated line
secrets has the two-cell boundary

```text
product_(t in supp Q_(p,ell)) Y_(a(t))
 =U^(gM_(p,ell))G U^(g(M_(p,ell)+ell N_p))G.                (5.5)
```

Moreover

```text
K_(p,ell)<=ell N_p-D+1.                                    (5.6)
```

#### Proof

In the finite ring `F_2[v]/(P)`, the class of `v` is a unit because
`P(0)=1`.  Its multiplicative order is at most the size of the nonzero
ring, hence at most `2^D-1`.  Calling that order `N_p` proves divisibility
in (5.2); degree comparison gives `N_p>=D`.  The same divisibility holds
for every multiple `ell N_p`, proving that (5.3) is a polynomial and giving
(5.6).

The numerical semigroup generated by the positive `s_i` is cofinite because
their gcd is one.  Choose `M` so large that every
`M+t`, `t in supp Q`, belongs to that semigroup.  Choose a nonnegative
representation

```text
M+t=sum_i a_i(t)s_i.
```

The representations may have different lengths.  Pad them with the zero
role `s_0=0` until all count vectors have one common degree `h`; this proves
(5.4).  Evaluating the multivariate line boundary gives

```text
P(v) v^M Q_(p,ell)(v)=v^M(1+v^(ell N_p)).                   (5.7)
```

For signs, (5.7) is exactly (5.5).  QED.

Theorem 5.1 makes all depth and collision dependence explicit.  The
certificate depth `h_(p,ell)` and weight `K_(p,ell)` depend on the row;
there is no bound in terms of `r` alone.

### Corollary 5.2 (fixed-observable endpoint descent)

Let `p(m)` be pairwise-separated rows in one mixing system.  Take `ell=1`
in Theorem 5.1.  Since

```text
g_m N_(p(m))>=g_m D_m=span(p(m))->infinity,                 (5.8)
```

the expectation of (5.5) satisfies

```text
E product_(t in supp Q_(p(m),1)) Y_(a_m(t))
 =<G,U^(g_m N_(p(m)))G> ->0.                                (5.9)
```

This use of mixing is valid: the algebraic identity is reduced first, and
then two fixed observables `G,G` are placed at an escaping gap.  No moving
line secret is submitted to a mixing theorem.

For one fixed row in one mixing system, taking `ell->infinity` gives the
same conclusion because the endpoint gap is `g ell N_p->infinity`.

## 6. The sharp universal soft-certificate inequality

All factors on the left of (5.5) have the same mean `rho_p`.  Equal means
alone do not make their product close to `rho_p^K`.

### Proposition 6.1 (hard-sign union bound)

Let `sigma in {-1,+1}`.  For the certificate in Theorem 5.1,

```text
1-
 |<G,U^(g ell N_p)G>|
 <=K_(p,ell)(1-sigma rho_p).                                (6.1)
```

#### Proof

Each line sign `Y` satisfies

```text
P(Y!=sigma)=(1-sigma rho_p)/2.
```

Outside the union of these `K` error events, their product is `sigma^K`.
Hence, using (5.5),

```text
|<G,U^(g ell N_p)G>-sigma^K|
 <=2K P(Y!=sigma)
 =K(1-sigma rho_p).                                        (6.2)
```

The reverse triangle inequality gives (6.1).  QED.

Consequences:

* If `rho_p=sigma`, then `H_p=sigma` almost surely.  Sending
  `ell->infinity` in (6.1) contradicts mixing of a centered nontrivial `G`.
  Thus a fixed exact hard finite row relation cannot occur in a mixing
  sign process.
* Along separated rows, if for some fixed `sigma`

  ```text
  K_(p(m),1)(1-sigma rho_(p(m)))->0,                         (6.3)
  ```

  then (5.9) and (6.1) contradict one another.
* If `rho_(p(m))->rho` with `|rho|<1`, the right side of (6.1) is allowed to
  diverge because `K_(p(m),1)` can diverge.  There is no soft conclusion.

The dependence on `K` cannot be deleted from a purely probabilistic
argument.  For `K` signs having common mean `rho`, a product of mean zero is
feasible whenever `K(1-rho)>=1`; one can distribute the negative signs so
that the parity is balanced while preserving the one-coordinate means.
Thus the union-bound scale in (6.1) is the correct universal scale near the
hard endpoint.

## 7. Exact mixing countermodel for every fixed soft row

The preceding failure is not caused by nonmixing static models.  Every one
fixed row admits a full-support mixing process with an exact soft parity on
that row.

### Theorem 7.1 (row-adapted noisy-parity Markov chain)

Fix

```text
0=p_0<p_1<...<p_(r-1)=D
```

and `|rho|<1`.  There is a stationary finite-state Markov sign process
`(X_t)_(t in Z)` such that:

1. its shift is mixing of all orders;
2. every `D` consecutive signs are iid fair;
3. every translated selected row has law

   ```text
   P((X_(t+p_i))_i=x)=2^(-r)(1+rho product_i x_i);            (7.1)
   ```

4. consequently all proper selected-row marginals are product and the top
   coefficient is exactly `rho`.

#### Proof

Use the `D`-block state `(x_0,...,x_(D-1))` and append `z` with transition

```text
P(z|x_0,...,x_(D-1))
 =(1/2)(1+rho z product_(i=0)^(r-2) x_(p_i)).                (7.2)
```

Both appended signs have positive probability.  The uniform measure on the
`2^D` states is stationary: for a fixed successor state, sum (7.2) over
the two possible predecessor values `x_0`; the interaction term cancels
because `p_0=0`, and the incoming mass is exactly `2^(-D)`.

The de Bruijn transition graph with both appended signs allowed is
irreducible and aperiodic, so its stationary two-sided chain is mixing of
all orders.  Finally its `(D+1)`-block law is

```text
2^(-(D+1))
(1+rho product_(i<r) x_(p_i)).                              (7.3)
```

Marginalizing the unused coordinates gives (7.1); marginalizing any one
selected role kills the interaction term.  QED.

Let `T` be this Markov shift and `G=X_0`.  Then all of the following hold
simultaneously with `rho!=0`:

* the same row is repeated at every count-cube depth with literal axis
  symmetry and every physical count collision;
* every translated line has coefficient `rho` and every proper row law is
  product;
* all Frobenius identities (4.1)-(4.3) hold pointwise;
* all binomial certificates (5.5) hold, and their endpoint correlations
  tend to zero as `ell->infinity`;
* R-177 gives `||A_p^dG||_q->0` for every finite `q`.

Therefore no inequality built only from this fixed-row package can force a
soft row coefficient to zero.  In Theorem 7.1 the row is fixed.  To make
its gaps tend to infinity while keeping `rho` fixed one must change the
Markov chain (its memory `D` and its mixing modulus).  This is why the
example does not contradict multiple mixing and why a successful theorem
must use one fixed system across the escaping row sequence.

## 8. Adversarial model ledger

### 8.1 Iid baseline

For the fair Bernoulli shift and its coordinate sign `G`, every distinct
row has `rho_p=0`.  Moreover

```text
||A_p^dG||_2^2=sum_t mu_(p,d)(t)^2<=C/sqrt(d)                (8.1)
```

uniformly in `p`.  Count collisions only merge equal Bernoulli coordinates
and are already included in `mu_(p,d)`.  Frobenius and binomial identities
hold, but every exposed set of distinct cells has zero moment.  This is the
expected zero case and does not test a soft defect.

### 8.2 Hard and soft cyclic algebraic model

Let `K=F_(2^h)` with `h>=r-1`.  Choose

```text
v_0,...,v_(r-2) linearly independent,
v_(r-1)=sum_(i<r-1)v_i,
```

and let `theta` be primitive.  Write `v_i=theta^(p_i)` modulo
`N=2^h-1`.  On uniform `A in K`, define

```text
G_t(A)=(-1)^(Tr(A theta^t)).                                 (8.2)
```

Every proper subset of the selected row is iid fair, while

```text
product_(i<r)G_(t+p_i)=1                                    (8.3)
```

for every `t`.  The shift is one cyclic generator of period `N`.  A
count-vector cell has field label `product_i v_i^(a_i)`, so all physical
collisions and axis symmetries are literal.  Frobenius gives

```text
sum_i v_i^(2^k)=0,                                          (8.4)
```

hence every dilated row is again hard.

Multiplying the name by an independent full-support biased noise word on
the same cycle gives the exact soft row law (7.1) with positive parameter
`rho=b^r`.  Proper row marginals remain product.  These models satisfy all
finite algebraic identities with hard or soft nonzero coefficient, but the
generator is periodic.  In the hard case the endpoint in (5.5) wraps around
the same recurrence and has correlation one; precisely the mixing input of
Corollary 5.2 fails.

Larger finite fields can make every prescribed bounded-depth collection of
count cells collision-free and widely separated before wraparound.  Thus no
fixed-depth finite identity distinguishes the cyclic model from the desired
graph geometry; the period and model change with that finite request.

### 8.3 Abstract pairwise-independent all-depth tower

The R-139 inverse-limit simplex code supplies, for every `|rho|<1`, an
atomless sign array `(Z_a)` on all count-vector depths with:

* literal axis symmetry and zero-face recursion;
* exact noisy-parity parameter `rho` on every line;
* iid fair law on every set of fewer than `r` distinct cells, in particular
  pairwise independence;
* full support on every finite depth.

After zero-face identification this is exactly the noisy version of the
Pascal field (1.11) on `N^(r-1)`.  Its two-sided hard extension is the
Ledrappier/tensor-parity field on `Z^(r-1)`.  It is therefore the exact
locally free template, not merely an unrelated array analogy; the
finite-field cyclic construction realizes every prescribed fixed radius
while the coefficient length of its rank-one relation escapes.

For its ordered multinomial vertex average

```text
M_d=sum_(|a|=d)w_d(a)Z_a,
```

pairwise independence gives

```text
||M_d||_2^2=sum_a w_d(a)^2
           =Theta_r(d^(-(r-1)/2))->0,                       (8.5)
```

while every line coefficient remains `rho`.  Thus even an exact
smoothing-like decay of the fixed vertex average is compatible with a
nonzero all-line defect.

In this tower the Frobenius product of `r^k` line characters reduces to its
`r` boundary cells and has expectation `rho`, not `rho^(r^k)`.  The tower
therefore gives an exact dependence countermodel to every attempted
Frobenius amplification.

It is not a quotient by the one-dimensional evaluation `a |-> a dot p`.
The cyclic finite model supplies that quotient at every bounded request;
Theorem 7.1 supplies it for one fixed soft row in a genuinely mixing
system.  What none of these models supplies is one fixed mixing system with
a fixed `G` and an infinite separated family having the same nonzero
coefficient—that would be the target obstruction itself.

## 9. Complete limit-order audit

Let `m` index a separated bad row sequence, `d` the random-walk/cube depth,
`k` the Frobenius depth, and `ell` the binomial-certificate multiple.

1. **Fixed depth, then row escape.**  For every fixed `d`, ordinary
   off-diagonal convergence can pass the finite degree-`d` count array to a
   limit.  It gives an all-line symmetric tower.  It gives no statement at
   a depth `d=d_m` growing with `m`.
2. **Fixed row, then depth.**  For every fixed `m`, both
   `A_(p(m))^dG->0` and
   `A_(p(m))^d(H_(p(m))-rho_m)->0`.  Only the first convergence is uniform
   in `m` by R-177.
3. **A safe diagonal for `G`.**  Equation (2.4) licenses

   ```text
   lim_(m->infinity)||A_(p(m))^(d_m)G||_q=0
   ```

   for every `d_m->infinity`, including collision depths and certificate
   depths chosen after seeing `p(m)`.
4. **The forbidden moving-secret interchange.**  There is no license for

   ```text
   lim_(d->infinity) sup_m
   ||A_(p(m))^d(H_(p(m))-rho_m)||_2=0.                       (9.1)
   ```

   The norm in (9.1) is a moving `2r`-point correlation.
5. **Certificate before mixing.**  For every `m`, first form the exact
   finite identity (5.5).  Only after it has two fixed-`G` endpoints may
   `m->infinity` be taken in (5.9).  This order is valid even though the
   number `K_m` of line factors moves.
6. **No factorization after certificate growth.**  The conclusion
   `E product_(j<=K_m)Y_(m,j)->0` and the equalities
   `E Y_(m,j)=rho_m` do not imply `rho_m->0` when `K_m->infinity`.  Replacing
   the former by `rho_m^(K_m)` assumes the missing independence.
7. **Frobenius order.**  Fixed `k` before `m` leaves the same unknown arity
   `r`; fixed `m` before `k` is not controlled by lower-order mixing; a
   diagonal `k(m)` has neither estimate.
8. **Changing-system stress tests.**  The Markov and large cyclic models
   may be chosen after a finite row/depth request.  Their mixing or period
   constants are not uniform, so they cannot be assembled into a
   counterexample in one fixed system.
9. **Rank-one coefficient order.**  For every finite stage, the map from
   the Pascal lattice to time has the kernel `Lambda_(p(m))`.  If its
   shortest coefficient length tends to infinity, one must first choose a
   depth comparable to that length before using the relation.  Taking
   `m->infinity` at a fixed depth deletes the relation.  R-177 remains
   uniform in its coefficients only because it never resolves this kernel;
   Theorem 5.1 resolves it at the cost of the nonuniform `h_m,K_m`.

## 10. Exact frontier

The repeated-same-row mechanism does yield a genuine origin-sensitive
fact: every row-dependent high-depth network can be reduced algebraically
to a remote two-point correlation of the original fixed observable.  This
closes the hard endpoint and any near-hard regime whose relation error
beats the binomial certificate cost.

For a fixed soft coefficient, the reduction produces an unbounded number
of equally biased but strongly dependent line secrets.  The exact mixing
Markov model in Theorem 7.1 shows that all same-row count-cube identities,
all count collisions, Frobenius, remote binomial endpoints, and fixed-`G`
random-walk smoothing are simultaneously compatible with `rho!=0`.

A continuation would need at least one of the following genuinely new
uniform statements for the one fixed escaping-row system:

* a bound on the certificate weight times line-relation error;
* a decorrelation or positive-dependence estimate for the growing family of
  line secrets in (5.5);
* the normalized hybrid bound (3.12);
* a uniform moving-secret spectral estimate, proved without substituting
  `H_p` into R-177.

Equivalently, in the locally free branch one needs an estimate uniform in
the growing coefficients of the finite-stage rank-one lattice relation
`Lambda_p`.  No such coefficient-uniform collision or random-walk
inequality is obtained here.

Each would use more than commutativity, axis symmetry, the all-line law,
Frobenius, exact count collisions, qualitative mixing, and uniform
fixed-observable smoothing.  No coefficient-zero inequality follows from
the present package.
