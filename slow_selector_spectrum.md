# R-123: slow selectors, escaping spectral mass, and paired rows

## 0. Outcome

Let `r>=3` be a least failed mixing order, let

```text
Phi_m(x)=(T^(n_0(m))x,...,T^(n_(r-1)(m))x),
Delta_m=(Phi_m)_*mu -> lambda,
delta_m=min_(i!=j)|n_i(m)-n_j(m)| -> infinity,        (0.1)
```

and suppose that the diagonal system

```text
S=T x ... x T on (X^r,lambda)                         (0.2)
```

is not ergodic.  Minimality of `r` says that every proper coordinate
marginal of `lambda` is the corresponding product measure.  The following
origin-sensitive consequence is rigorous.

**Escaping spectral-mass theorem.**  There are fixed bounded centered
functions `f_0,...,f_(r-1)` and, after a subsequence, integers
`L_j->infinity` and row indices `m_j` such that, with

```text
G_j=product_i U^(n_i(m_j)) f_i,
H_j=G_j-integral G_j dmu,                              (0.3)
```

one has

```text
L_j/delta_(m_j) ->0,
||L_j^(-1) sum_(k<L_j) U^k H_j||_2^2 -> beta>0.        (0.4)
```

More exactly, the spectral measures of the centered graph pullbacks converge
weakly to the spectral measure of `g-integral g dlambda` in the limiting
joining, and that limiting measure has an atom of mass `beta` at `1`.
Consequently the spectral measure of the one fixed tensor row `H_j` has a
fixed positive amount of mass in arcs of width `O(1/L_j)` about `1`.  Every
individual measure is Rajchman and has no atom at `1`; the atom is created
only in the changing-row weak limit.

There is also a multiplicative-derivative consequence.  The same slow
diagonal may be chosen with `j<=d_j<L_j`, hence
`d_j/delta_(m_j)->0`, such that

```text
Re <H_j,U^(d_j)H_j> >= beta/4.                         (0.5)
```

Equivalently,

```text
Re [ integral product_i U^(n_i(m_j))
                    (f_i U^(d_j) conjugate(f_i)) dmu
     - |integral product_i U^(n_i(m_j))f_i dmu|^2 ]
 >= beta/4.                                           (0.6)
```

All `2r` exponents `n_i(m_j),n_i(m_j)+d_j` are pairwise separated.  This is
the strongest spectral consequence that survives the quantifier audit.

The hoped-for arity reduction does **not** follow.  Formula (0.6) is the
covariance of two complete bad rows.  Each of those rows is a proper subset
of the doubled configuration, so least-order mixing supplies no
factorization.  For `r=3`, a pair of derivative blocks already uses four
points, beyond the known twofold mixing.  For `r=4`, a pair of derivative
blocks uses exactly four points and can carry the original least-order
defect.  Centering the derivative blocks, passing to `T x T`, applying
Cauchy--Schwarz, or using the homogeneous sign normal form does not lower
this count.

Two exact stress tests locate the gap.  A Bernoulli majority construction
gives finite-stage mixing pure-top process joinings whose fixed top tensor
has precisely the spectral escape (0.4)--(0.6) and whose limit is
nonergodic.  It lacks cyclic graph origin.  The torsion tensor-code action
of R-104 has top-order obstruction geometry without the slow selector seen
by its line-syndrome test: on two separated parallel lines its two syndromes
are independent.  Thus the present route can at most exclude nonergodic bad
clusters.  It does not touch an ergodic singular residual.

The missing statement is now concrete: a uniform Rajchman or paired-row
lemma for fixed tensor rows made from powers of one generator.  No such
lemma is obtained here; using ordinary twofold mixing on the moving row
`G_j` would be exactly the invalid uniformity step.

---

## 1. A fixed fully centered tensor sees the invariant factor

Write `P_lambda` for the orthogonal projection in `L2(lambda)` onto the
`S`-invariant functions.

### Lemma 1.1 (pure-top invariant witness)

If `(X^r,lambda,S)` is nonergodic and every proper coordinate marginal of
`lambda` is product, then there are bounded functions `f_i` satisfying

```text
integral f_i dmu=0,                                   (1.1)
g(x_0,...,x_(r-1))=product_i f_i(x_i),                (1.2)
q=P_lambda(g-integral g dlambda) !=0.                 (1.3)
```

#### Proof

Choose an invariant set `E` with `0<lambda(E)<1`.  Finite linear
combinations of rectangular indicators are dense in `L2(lambda)`.  Hence a
finite rectangular simple function `h` can be chosen so close to `1_E`
that

```text
P_lambda(h-integral h dlambda) !=0.                   (1.4)
```

Expand each rectangular tensor in centered coordinates,

```text
1_A=mu(A)+(1_A-mu(A)).                                (1.5)
```

Every resulting term is supported on some coordinate set `J`.  If
`J` is proper, its `L2(lambda)` orbit statistics are exactly those in
`L2(mu^J)`, because the `J`-marginal of `lambda` is `mu^J`.  The product
action `T^J` is mixing and hence ergodic.  Therefore the invariant
projection of every centered proper-support term is zero.  The constant
term contributes only a constant.  Thus at least one full-support term in
the finite expansion of `h` has nonzero centered invariant projection.
Its factors are bounded and centered, and it gives (1.1)--(1.3).  QED.

Put

```text
a=integral g dlambda,
beta=||q||_(L2(lambda))^2>0.                           (1.6)
```

This lemma uses the least-order hypothesis exactly once: it kills the
invariant projections supported on fewer than `r` roles.  It neither
assumes nor proves that arbitrary pairwise-independent joinings are product.

---

## 2. Spectral mass escaping to one

Let `U f=f o T`, and set for every original row

```text
G_m=g o Phi_m=product_i U^(n_i(m))f_i,
a_m=integral G_m dmu=integral g dDelta_m,
H_m=G_m-a_m.                                         (2.1)
```

For `A_L=L^(-1)sum_(k=0)^(L-1)U^k`, equivariance of the graph map gives

```text
A_L G_m=(A_L^S g) o Phi_m.                            (2.2)
```

For each fixed `L`, graph convergence therefore gives

```text
||A_L H_m||_2^2
 -> ||A_L^S(g-a)||_(L2(lambda))^2                    (2.3)
```

as `m->infinity`.  The mean ergodic theorem on `(X^r,lambda,S)` gives

```text
||A_L^S(g-a)||_2^2 ->beta                            (2.4)
```

as `L->infinity`.  Choose `L_j->infinity`, and then choose `m_j` so slowly
that (2.3) is accurate to `1/j` and

```text
delta_(m_j)>j L_j.                                   (2.5)
```

This proves (0.4), with no exchange of two moving limits.

Let `sigma_j` be the spectral measure of `H_(m_j)`, and write

```text
D_L(e^(it))=L^(-1)sum_(k=0)^(L-1)e^(ikt).             (2.6)
```

Before using the slow diagonal, there is an exact weak spectral limit.  Let
`sigma_lambda` be the spectral measure of `g-a` for the diagonal Koopman
operator on `L2(lambda)`.  For every fixed integer `d`, graph convergence
gives

```text
<H_m,U^dH_m> -> <g-a,(g-a)oS^d>_(L2(lambda)).         (2.6a)
```

Thus all Fourier coefficients converge and

```text
sigma_m ->sigma_lambda weakly on the circle.          (2.6b)
```

By the spectral theorem, the mass of `sigma_lambda` at `1` is the squared
norm of the invariant projection:

```text
sigma_lambda({1})=||P_lambda(g-a)||_2^2=beta.         (2.6c)
```

This atom is the exact spectral image of the nonergodic component label.

There is a fixed `M` with `sigma_j(T)<=M`.  For `K<L` and
`K/L<=|t|<=pi`,

```text
|D_L(e^(it))| <= pi/K.                               (2.7)
```

For all large `j`, the left side of (0.4) is at least `beta/2`.
Choose fixed `K` with `pi^2 M/K^2<=beta/4`.  Equations (2.6)--(2.7) then
give

```text
sigma_j({e^(it): |t|<=K/L_j}) >=beta/4.               (2.8)
```

For each fixed `j`, mixing of `T` gives

```text
hat(sigma_j)(d)=<H_(m_j),U^d H_(m_j)> ->0             (2.9)
```

as `|d|->infinity`; in particular `sigma_j` has no atom at `1`.  Thus
(2.8) is escape of a family of continuous spectral measures toward `1`,
not a fixed eigenfunction or a compact factor.  Ordinary mixing has no
uniform Rajchman rate over the moving vectors `H_m`.

### 2.1 Tensor spectral type versus diagonal multiplication

There is a useful exact dichotomy behind (2.8).  In the Hilbert tensor
product put

```text
v_m=U^(n_0(m))f_0 tensor ... tensor U^(n_(r-1)(m))f_(r-1),
W=U tensor ... tensor U.                              (2.10)
```

The spectral measure `tau` of `v_m` for `W` is independent of `m`, since

```text
<v_m,W^d v_m>=product_i <f_i,U^d f_i>.                (2.11)
```

It is the convolution of the individual spectral measures.  Every `f_i`
is centered and `T` is mixing, so those measures are continuous; hence
`tau` is continuous and `tau({1})=0`.

Formally, pointwise diagonal multiplication sends `v_m` to `G_m` and
intertwines `W` with `U`.  After removing constants it sends `v_m` to
`H_m`.  If these formal maps were bounded on the corresponding cyclic
subspaces with one common bound `C`, the spectral theorem would give

```text
sigma_m(A)<=C^2 tau(A)                                (2.12)
```

for every Borel arc `A`.  Taking the shrinking arcs in (2.8) contradicts
`tau({1})=0`.  More quantitatively, if `C_j` denotes the best polynomial
bound

```text
||p(U)H_(m_j)||_2 <=C_j ||p(W)v_(m_j)||_2,             (2.13)
```

then spectral approximation to the arc in (2.8) gives

```text
C_j^2 >= (beta/4)/tau({|arg z|<=K/L_j}) ->infinity,   (2.14)
```

with the convention `C_j=infinity` if the formal map is not well defined
on the Hilbert cyclic quotient.

Thus nonergodicity forces an exact blow-up of the diagonal-multiplication
norm.  This is not a contradiction: restriction of an `L2(mu^r)` tensor
to the measure-zero diagonal is not a bounded, or even generally closable,
operation.  Lower-order mixing does not provide the missing common bound.

---

## 3. Extracting a remote multiplicative derivative

In the limiting joining put

```text
C(d)=<g-a,(g-a) o S^d>_(L2(lambda)).                  (3.1)
```

The mean ergodic theorem and (1.6) imply

```text
1/N sum_(d=0)^(N-1) C(d) ->beta.                      (3.2)
```

Hence there are arbitrarily large positive `d` with
`Re C(d)>=beta/2`.  In choosing the slow lengths in Section 2, take `L_j`
so large that some

```text
j<=d_j<L_j,          Re C(d_j)>=beta/2.               (3.2a)
```

This is possible because the contribution of the first `j` terms to
(3.2) becomes negligible.  For each fixed `d_j`, graph convergence applies
to the fixed rectangular tensor
`g conjugate(g o S^(d_j))`.  We may consequently take the row index
`m_j` still farther out so that

```text
delta_(m_j)>j max(L_j,d_j)                            (3.3)
```

and the finite correlation differs from `C(d_j)` by at most `beta/4`.
This proves (0.5).

Define

```text
b_(i,d)=f_i U^d conjugate(f_i),
gamma_i(d)=integral b_(i,d)dmu.                       (3.4)
```

Direct multiplication gives the exact identity

```text
<H_m,U^d H_m>
 = integral product_i U^(n_i(m)) b_(i,d) dmu-|a_m|^2. (3.5)
```

Since every `f_i` is centered, twofold mixing gives

```text
gamma_i(d)->0.                                       (3.6)
```

In fact there is a stronger one-role statement:

```text
b_(i,d) ->0 weakly in L2(mu).                         (3.6a)
```

Indeed, for fixed `psi in L2(mu)`, boundedness of `f_i` and mixing give

```text
integral psi f_i U^d conjugate(f_i)dmu
 -> integral psi f_i dmu integral conjugate(f_i)dmu=0. (3.6b)
```

Thus the centered versions below are bounded weak-null sequences, not just
scalar-centered moving functions.

Replacing every `b_(i,d_j)` by its centered version
`b_(i,d_j)-gamma_i(d_j)` changes the first integral in (3.5) by `o(1)`,
by a finite telescoping expansion and the uniform `L-infinity` bounds.
Thus (0.6) remains a nonzero `r`-fold correlation even after every
derivative block is centered.

Finally, (3.3) implies that

```text
E_j={n_i(m_j),n_i(m_j)+d_j: 0<=i<r}                  (3.7)
```

has `2r` distinct elements and

```text
min_(s!=t in E_j)|s-t|
 >=min(d_j,delta_(m_j)-d_j) ->infinity.               (3.8)
```

The derivative has therefore increased, rather than decreased, the number
of separated sites.

### 3.1 Exact product-system identity

Let

```text
Delta_d^(2)=(Id,T^d)_*mu,
A_i(x,y)=f_i(x) conjugate(f_i(y)),
V=U_(T x T).                                         (3.9)
```

Then (3.5) is equivalently

```text
<H_m,U^dH_m>
 = integral product_i V^(n_i(m))A_i dDelta_d^(2)
   -integral product_i V^(n_i(m))A_i d(mu x mu).      (3.10)
```

Indeed the second integral is exactly `|a_m|^2`.  Although
`Delta_d^(2)->mu x mu` as `d->infinity`, the test in (3.10) moves with the
complete `r`-row.  Replacing the first source by the second uniformly is
precisely what ordinary twofold mixing does not say.

### 3.2 The exact noncompact diagonal

Let `c_(i,d)=b_(i,d)-gamma_i(d)`.  By (3.6a) each `c_(i,d)` is bounded and
weakly null.  For fixed `d`, taking the graph-row limit first defines the
top multilinear form

```text
Lambda_lambda(h_0,...,h_(r-1))
 =integral product_i h_i(x_i) dlambda.                (3.11)
```

The diagonal selection above gives a sequence `d_j->infinity` on which
`Lambda_lambda(c_(0,d_j),...,c_((r-1),d_j))` does not tend to zero.

For `r=3`, disintegration over coordinate zero defines a contraction

```text
R_lambda:L2(mu^2)->L2(mu),
<R_lambda(h_1 tensor h_2),conjugate(h_0)>
 =Lambda_lambda(h_0,h_1,h_2).                         (3.12)
```

The vectors `c_(1,d) tensor c_(2,d)` are weakly null in `L2(mu^2)`, because
this holds against simple tensors and their norms are bounded.  The vectors
`c_(0,d)` are weakly null in `L2(mu)`.  A compact `R_lambda` would send the
first sequence to zero in norm and would make (3.12) vanish.  Hence the
surviving derivative is exactly a noncompact diagonal of the threefold
joining operator.

For `r=4`, group coordinates `{0,1}` and `{2,3}`.  The proper product pair
marginals define a contraction

```text
R_lambda:L2(mu^2)->L2(mu^2).                          (3.13)
```

The derivative is the pairing of
`c_(0,d) tensor c_(1,d)` with
`R_lambda(c_(2,d) tensor c_(3,d))`.  Both tensor sequences are weakly null;
again a compact joining operator would kill the diagonal.  Boundedness
alone does not: the identity operator pairs a weakly null orthonormal
sequence with itself.  Thus the spectral route rigorously locates a
noncompact top channel but obtains no compactness mechanism from mixing.

---

## 4. The arity audit for `r=3`

Normalize by a common translation and write the row as

```text
0,p_m,q_m,
min(|p_m|,|q_m|,|p_m-q_m|)=delta_m.                  (4.1)
```

The derivative correlation is

```text
integral [f_0 U^d conjugate(f_0)]
 U^(p_m)[f_1 U^d conjugate(f_1)]
 U^(q_m)[f_2 U^d conjugate(f_2)] dmu,                (4.2)
```

on the six sites

```text
0,d,p_m,p_m+d,q_m,q_m+d.                             (4.3)
```

For `d=d_m=o(delta_m)` all six sites are separated.  Least-order
minimality controls only subconfigurations of one or two sites.  It does
not control (4.2).

Treating each close pair as one derivative role does not help.  A singleton
derivative role is centered by (3.6), but a pair of derivative roles uses
four separated sites.  Twofold mixing is not fourfold mixing, and its
application to the moving functions
`f_i U^d conjugate(f_i)` would require a uniform estimate absent from the
hypothesis.

There are `2^3=8` three-site transversals obtained by choosing one point
from each of the three close pairs.  Two are the complete rows

```text
{0,p_m,q_m},          {d,p_m+d,q_m+d},                (4.4)
```

and six are mixed transversals.  Every one is a separated order-three
configuration; none is controlled by minimality.  In the whole six-point
set the theorem controls only the `6+15=21` nonempty subsets of sizes one
and two.  In particular both potentially bad rows in (4.4) are proper
subsets of the doubled configuration.

Cauchy--Schwarz either discards a norm-one factor and becomes trivial or
duplicates another row and raises the number of sites.  Formula (3.10)
turns the problem into the same order-three row for `T x T`; products
preserve lower mixing orders but do not promote order two to order three.

---

## 5. The arity audit for `r=4`

After a common translation write the four bases as

```text
0,p_m,q_m,s_m                                             (5.1)
```

with all six differences escaping.  The derivative uses the eight sites

```text
0,d,p_m,p_m+d,q_m,q_m+d,s_m,s_m+d.                    (5.2)
```

Minimality gives mixing through order three.  It controls the
`8+28+56=92` nonempty subsets of (5.2) of sizes at most three, but no
four-site subset.  In particular a pair of derivative roles already has
four sites and may carry the original least-order defect.  Thus the
derivative role vector is not known even to have product two-role
marginals.

There are `2^4=16` four-site transversals, two complete rows and fourteen
mixed transversals.  All are separated order-four configurations.  The
least-order hypothesis controls none of them.  A triple of derivative roles
uses six sites, so centering or an attempted induction on derivative roles
only worsens the ledger.

This is the sharp place where the tempting claim

```text
"the derivative row has all proper marginals product"               (5.3)
```

fails: lower-order mixing of the original point variables does not imply
lower-order mixing of moving two-point blocks.

---

## 6. Homogeneous signs and Laurent support

In the homogeneous sign normal form, take one fixed centered sign `F` in
all roles and put

```text
A_m(u)=sum_i u^(n_i(m)),
R_m=product_i U^(n_i(m))F.                            (6.1)
```

Then

```text
R_m U^dR_m
 =product_(e in supp((1+u^d)A_m)) U^eF.               (6.2)
```

If `0<d<delta_m`, the two sets
`supp A_m` and `d+supp A_m` are disjoint.  Hence

```text
|supp((1+u^d)A_m)|=2r.                               (6.3)
```

There is no Laurent cancellation and no lower-arity polynomial.  Taking
`d` equal to a row difference could cancel sites in characteristic two,
but the slow-selector extraction gives `d=o(delta_m)`, so this option is
excluded.  Dividing (6.2) by `1+u^d` merely recovers the original bad row;
it supplies no new relation.

The individual factors `F U^dF` are signs with means tending to zero.
Nevertheless (0.5) gives only a positive correlation, not a correlation of
modulus one.  A finite sum of tensor terms can carry a nearly invariant
Boolean selector while the selected individual tensor carries only a
fixed fraction of its energy.  Thus norm-one rigidity results do not apply:
no exact norm-one weak limit or cyclic coboundary relation has been derived.

---

## 7. Bernoulli pure-top majority stress

This construction satisfies every soft process and spectral statement
above while deliberately omitting off-diagonal cyclic graph origin.

Let `(W_t)` be iid fair signs and, for odd `L`, let

```text
M_L(t)=sign(sum_(k=0)^(L-1) W_(t+k)).                 (7.1)
```

Fix real `rho,alpha` with `0<|alpha|` and `|rho|+|alpha|<1`.  Using iid auxiliary uniforms,
conditionally independently over `t`, choose signs `N_L(t)` with

```text
E(N_L(t)|M_L(t))=rho+alpha M_L(t).                    (7.2)
```

Let `A_1,...,A_(r-1)` be independent fair Bernoulli sign processes,
independent of everything above, and define the `r` role processes by

```text
X_i=A_i                       (1<=i<r),
X_r=N_L product_(i<r)A_i.                               (7.3)
```

### Proposition 7.1

For every finite `L`:

1. the joint role process is mixing of all orders;
2. every proper family of whole role processes is a product of fair
   Bernoulli processes;
3. its full row syndrome is
   `Y_L(t)=product_(i=1)^r X_i(t)=N_L(t)`, and
   `E Y_L(t)=rho`.

#### Proof

The construction is a finite-window factor of a Bernoulli shift, proving
the first assertion.  If the last role is omitted, the second is immediate.
If it is retained while some `A_j` is omitted, the independent fair process
`A_j` is a one-time pad: conditionally on all other processes,
`N_L product_(i<r)A_i` is an independent fair Bernoulli process.  This
proves the proper-process assertion.  The syndrome identity follows by
squaring every `A_i`.  QED.

For `d!=0`, conditional independence of the auxiliary uniforms gives

```text
E Y_L(0)Y_L(d)-rho^2
 =alpha^2 kappa_L(d),
kappa_L(d)=E M_L(0)M_L(d).                            (7.4)
```

If `d_L->infinity` and `d_L/L->0`, then

```text
kappa_L(d_L)->1.                                     (7.5)
```

For completeness, write `S=sum_(k<L)W_k` and
`S'=sum_(k=d)^(d+L-1)W_k`.  Then `E|S-S'|^2=2d`.  If the two signs differ,
`|S|<=|S-S'|`.  With `eta=(d/L)^(1/4)`, Chebyshev gives

```text
P(|S-S'|>eta sqrt(L)) <=2 sqrt(d/L).                  (7.5a)
```

The standard central-binomial bound
`max_k P(S=k)<=C/sqrt(L)` gives

```text
P(|S|<=eta sqrt(L)) <=C eta+C/sqrt(L).                (7.5b)
```

Both bounds tend to zero, proving (7.5).  Thus the fixed top tensor has a
nonvanishing remote multiplicative derivative exactly as in (0.5).

For every fixed finite set of times, `M_L(t)` converges in law as
`L->infinity` to one common fair sign `H`, because the pairwise disagreement
probabilities tend to zero.  In the limiting role joining, conditionally on
`H`, the variables `N(t)` are independent with mean `rho+alpha H`.  The
limit is nonergodic: the invariant sign `H` is recovered from

```text
lim_(N->infinity) 1/N sum_(t=0)^(N-1) Y(t)=rho+alpha H. (7.6)
```

This also gives the exact doubled-row Walsh ledger.  For the `2r` variables
`X_i(0),X_i(d)`, a Walsh moment can be nonzero only if, at each of the two
times, either all `r` roles or no role is selected.  The only nontrivial
moments are therefore

```text
E product_i X_i(0)=rho,
E product_i X_i(d)=rho,
E product_i X_i(0)X_i(d)=rho^2+alpha^2 kappa_L(d).     (7.7)
```

For `r=3`, among the eight one-from-each-pair transversals, the two pure
rows have moment `rho` and the six mixed transversals have moment zero.  For
`r=4`, the corresponding count is two pure rows and fourteen zero mixed
transversals.  Their two full-row syndromes retain covariance
`alpha^2 kappa_L(d)`.

This is a sharp model for the arity-doubling failure.  It is a sequence of
finite-stage mixing process joinings with fixed coordinate test and product
proper process marginals.  It is not a sequence of graph joinings of powers
of one fixed transformation, so it is not a counterexample to the target
theorem.  It shows exactly which extra cyclic-origin identity a spectral
argument would have to use.

---

## 8. Torsion tensor-code audit

Take the R-104 action of

```text
Gamma=direct_sum_(n>=1) Z/qZ,
q=r,                                                   (8.1)
```

and the bad line

```text
L_m={0,e_m,2e_m,...,(q-1)e_m}.                         (8.2)
```

Every proper point subset of a line is iid fair and its full sign product
has expectation `rho!=0`.  If `d` lies in a new independent torsion
direction, `L_m` and `d+L_m` are disjoint parallel lines.  R-104's proper
line-family theorem says that these two complete line vectors are
independent, because `2<q`.  Hence, writing `Y_0,Y_1` for their syndromes,

```text
E Y_0=E Y_1=rho,
E Y_0Y_1=rho^2,
Cov(Y_0,Y_1)=0.                                      (8.3)
```

A one-from-each-pair transversal which uses points from both lines takes a
proper subset from each of two independent line vectors and has top moment
zero.  Thus the exact counts are again

```text
q=3:  2 pure nonzero triples, 6 zero mixed triples;
q=4:  2 pure nonzero quadruples, 14 zero mixed quadruples.     (8.4)
```

If `d` lies in the cyclic subgroup generated by `e_m`, translation merely
permutes the same line and the two syndromes coincide.  Then their
covariance is `1-rho^2`, but the purported `2q` configuration has only `q`
distinct sites and violates pairwise separation completely.

The underlying tensor-code action itself is mixing and hence ergodic, and
its order-`q` failure is present without a slow line-syndrome selector: for
every fixed nonzero common translation lying outside the line subgroup the
two syndrome vectors are independent.  This confirms that the present
mechanism addresses only the nonergodic-cluster branch; it does not remove
the general top-order tensor-code geometry even at the abstract action
level.

---

## 9. The precise surviving target

One possible cyclic statement strong enough to close this branch is the
following uniform paired-row assertion.

**Candidate paired-row lemma.**  Suppose `T` is mixing through order
`r-1`, the `f_i` are fixed bounded centered functions, the bases `n_i(m)`
are pairwise separated, and

```text
d_m->infinity,
d_m/min_(i!=j)|n_i(m)-n_j(m)| ->0.                    (9.1)
```

Then the covariance in (0.6) tends to zero.

The theorem of Sections 1--3 proves that this candidate would rule out
every nonergodic least-order off-diagonal cluster.  It would not by itself
prove multiple mixing: an ergodic pairwise-independent bad cluster remains
possible, and the torsion model shows that this branch cannot see it.

No proof of the candidate lemma follows from the present hypotheses.
Equation (3.10) shows it is a uniform replacement of
`(Id,T^(d_m))_*mu` by `mu^2` on a moving complete `r`-row.  Sections 4--5
show that least-order mixing does not control the doubled arity.  Section 6
shows that the one-sign Laurent form has `2r` distinct monomials and no
cost-free cancellation.  Section 7 satisfies all corresponding soft
joining, privacy, finite-stage mixing, spectral, and cluster-count
statements and violates the analogous paired-row conclusion once the
cyclic graph and fixed-observable hypotheses are removed.

Accordingly the exact unresolved input is a new identity peculiar to the
constant one-generator graph maps.  Spectral concentration, ordinary
Rajchman decay, centering, products, and minimality do not supply it.

---

## 10. Quantifier and circularity audit

1. The construction begins only after passing to an ordinary cluster
   subsequence of the original arbitrary separated tuple.  Every later
   diagonal is a subsequence chosen after a fixed `L` or fixed `d`; no
   moving test is inserted into a previously asserted mixing limit.
2. Common-time normalization is used only in the displayed `r=3,4`
   ledgers.  All proofs use absolute differences, retain negative and
   interlaced original times, and add one positive `d_j` smaller than the
   absolute minimum gap.
3. The tensor factors `f_i` are fixed once in Lemma 1.1.  The Bernoulli
   majority example explicitly changes its finite-stage joining (or,
   equivalently, its moving majority observable) and is not cited against
   the fixed-power candidate lemma.
4. Cesaro averaging is used only to detect the invariant projection and to
   choose an ordinary derivative lag.  No Cesaro conclusion is substituted
   for the required ordinary multiple-mixing limit.
5. The near-one measures belong to different centered row vectors.  Their
   weak limit has an atom, but no individual vector is an eigenvector and
   no spectral gap or uniform Rajchman rate is assumed.
6. Minimality is applied only to proper fixed coordinate marginals in
   Lemma 1.1 and to the explicit site counts in Sections 4--5.  It is not
   applied to a derivative block whose defining observable moves with
   `d_j`.
7. Neither the candidate paired-row lemma nor boundedness of diagonal
   multiplication is imported.  Either would be a new origin-sensitive
   assertion; (2.14) and (3.10) quantify exactly why the available soft
   bounds do not provide it.
8. The Bernoulli process-joining and torsion-action models are stress tests,
   not claimed counterexamples for powers of one mixing `Z`-automorphism.
   The route's proved conclusion is only the spectral/derivative theorem,
   not multiple mixing.
