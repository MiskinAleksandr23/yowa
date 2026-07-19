# R-466: independent bad-joining lines, common anchors, and the exact rematching budget

## 0. Outcome

Let `T` be twofold mixing and let

```text
lambda in C_r(T),             r=s+1>=3,
```

be a nonproduct off-diagonal cluster whose every proper coordinate
marginal is product.  This note separates three constructions which can
look identical if the block labels are suppressed.

1. For every fixed `M`, the independent power `lambda^(tensor M)` is a
   genuine fully separated cluster of the original single transformation
   `T`.  It is realized at the literal times

   ```text
   a_b(N)+p_i(m_N),       1<=b<=M, 0<=i<=s.          (0.1)
   ```

   The shifts `a_b(N)` are chosen successively after the row `p(m_N)` is
   frozen.  Only twofold mixing is used.
2. The same `T` also realizes `M` conditionally iid arms over one common
   anchor.  If

   ```text
   lambda(dx,dy)=mu(dx)kappa_x(dy),
   ```

   their law is

   ```text
   Gamma_M(dx,dy^1,...,dy^M)
     =mu(dx) product_(b=1)^M kappa_x(dy^b),           (0.2)
   ```

   at the literal times

   ```text
   0, p_i(m_(b,N)),       1<=b<=M, 1<=i<=s.          (0.3)
   ```

   These arms are conditionally independent, not independent.
3. Neither construction combines independence, one common target, and
   the proper-product marginal structure needed at a least failed order.
   This is not merely a qualitative obstruction.  For a bounded full-top
   witness `psi` put

   ```text
   g(x)=int psi(y)kappa_x(dy),
   sigma^2=||g||_2^2>0,       tau^2=||psi||_2^2.
   ```

   On `M` iid `lambda`-lines define the matched and independently
   rematched statistics

   ```text
   B_M=M^(-1/2)sum_b psi(Y^b),

   D_M=M^(-s/2)sum_((b_1,...,b_s) in [M]^s)
          psi(Y_1^(b_1),...,Y_s^(b_s)),

   A_M=M^(-1/2)sum_b g(X_b).
   ```

   Then the exact conditional identities are

   ```text
   E(B_M | X_1,...,X_M)=A_M,
   E(D_M | X_1,...,X_M)=M^((1-s)/2) A_M.             (0.4)
   ```

   Thus even the full anchor array, and hence every bounded nonlinear
   statistic of it, sees the rematched direction only through the exact
   vanishing coefficient `M^((1-s)/2)`.  The empirical Gaussian
   regression retains the matched address diagonal and does not force
   rematching.

There are two further exact no-broadcast statements.  If one observable
`H` of the iid anchor array is required to have the same correlation with
all `M` remote lines, its correlations obey a Bessel `ell_2` budget and
are at most of order `M^(-1/2)`.  If `M` independent remote outputs are
all required to have the same nonzero conditional mean `g(W)` over one
common target `W`, then necessarily

```text
M||g||_2^2<=||psi||_2^2.                              (0.5)
```

Hard parity violates (0.5) already for `M=2`; noisy parity with parameter
`rho` requires `M rho^2<=1`.  By contrast, the common-anchor star avoids
(0.5) precisely because its arms are correlated: their off-diagonal
covariance is `||g||_2^2`.

## 1. Setup and a bounded full-top witness

Normalize a separated row realizing `lambda` as

```text
p(m)=(0,p_1(m),...,p_s(m)),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                (1.1)
```

Disintegrate over the zero coordinate:

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s.      (1.2)
```

For every proper `I subsetneq [s]`, proper-productness of the marginal
on `(x,y_I)` and uniqueness of conditional expectation give

```text
(pi_I)_*kappa_x=mu^I                 for a.e. x.      (1.3)
```

Also `int kappa_xdmu(x)=mu^s`.

Let

```text
Qh(x)=int h(y)kappa_x(dy).                            (1.4)
```

Since `lambda` is nonproduct, `Qh` is nonconstant for some bounded real
`h`.  Let `Pi_top=product_(j=1)^s(I-E_j)` be the Hoeffding projection on
`L2(mu^s)`, where `E_j` integrates the `j`th coordinate.  Every centered
lower-sector function is killed by `Q`, by (1.3).  Consequently one may
replace `h` by the bounded function

```text
psi=Pi_top h,              int psi dmu^s=0,           (1.5)
```

and, after centering `Qh`, obtain

```text
g=Qpsi!=0,                 int g dmu=0.               (1.6)
```

In particular

```text
int psi(y)dmu(y_j)=0
```

for almost every choice of the other coordinates and every `j`.

## 2. Independent lines have a literal one-`T` origin

### Proposition 2.1 (hierarchically translated line packing)

For every fixed `M`, there are row indices `m_N` and integers

```text
a_1(N)=0,a_2(N),...,a_M(N)                            (2.1)
```

such that the graph law at all `Mr` times

```text
t_(b,i)(N)=a_b(N)+p_i(m_N),
1<=b<=M, 0<=i<=s,                                    (2.2)
```

converges to `Lambda_M=lambda^(tensor M)` and

```text
min_((b,i)!=(c,j))|t_(b,i)(N)-t_(c,j)(N)| -> infinity. (2.3)
```

#### Proof

Freeze `m`.  For a block rectangle put

```text
F_b^(m)(x)=product_(i=0)^s f_(b,i)(T^(p_i(m))x).
```

Once `a_1,...,a_(b-1)` are fixed, their translated product is one fixed
bounded function `H`.  Twofold mixing gives

```text
int H(x)F_b^(m)(T^a x)dmu
 ->int H dmu int F_b^(m)dmu       as |a|->infinity.  (2.4)
```

Choose `a_b` far enough for the current finite list of rectangle tests
and outside the finitely many intervals which would put a time in the new
block close to a time in an old block.  Induction over `b` makes the
`M`-block graph law arbitrarily close to the product of `M` copies of the
frozen graph-row law.

At stage `N`, first choose `m_N` so that the internal gaps exceed `N` and
the frozen row approximates `lambda` on the first `N` members of a
countable determining rectangle algebra.  Then perform the preceding
finite induction, with every cross-block gap greater than `N`.  Finite
products preserve weak convergence, so diagonalization gives
`lambda^(tensor M)`.  This proves both (2.2) and (2.3).  Negative entries
of `p(m)` cause no change, since every choice is made outside finitely
many bounded intervals.  QED.

Under `Lambda_M`, write the independent lines as

```text
(X_b,Y^b),       1<=b<=M.                            (2.5)
```

The exact joint law is

```text
Lambda_M(d(x_1,y^1),...,d(x_M,y^M))
 =product_(b=1)^M [mu(dx_b)kappa_(x_b)(dy^b)].        (2.6)
```

Thus the lines, their anchors, and their remote coalitions are genuinely
iid.  This is stronger than having product one-coordinate marginals.

## 3. The address-diagonal cochannel and exact rematching attenuation

Put

```text
G_b=g(X_b),            Z_b=psi(Y^b).                 (3.1)
```

From (2.6),

```text
E(Z_b|X_1,...,X_M)=G_b,
E(G_aZ_b)=sigma^2 1_(a=b).                           (3.2)
```

This is the exact address-diagonal cochannel.  It immediately gives the
first identity in (0.4).

For the second identity, fix an address vector
`b=(b_1,...,b_s)`.  If it is nonconstant, then, for every line `c`, the
selected role set

```text
I_c={j:b_j=c}
```

is a proper subset of `[s]`.  Conditional on the anchor array, different
lines are independent, and (1.3) says that `Y^c_(I_c)` has law
`mu^(I_c)`, independent of `X_c`.  The selected `s` coordinates therefore
have joint law `mu^s`, under which `psi` has mean zero.  If the address
vector is constant, say `(c,...,c)`, its conditional mean is `g(X_c)`.
Only the `M` constant address vectors survive, and hence

```text
E(D_M|X_1,...,X_M)
 =M^(-s/2)sum_(c=1)^M g(X_c)
 =M^((1-s)/2)A_M.                                    (3.3)
```

This proves (0.4).  More generally, for every centered
`H in L2(sigma(X_1,...,X_M))`,

```text
E(H D_M)=M^((1-s)/2)E(H A_M).                        (3.4)
```

Thus nonlinear selection of a common anchor statistic cannot remove the
coefficient in any linear rematching response.

The remote marginal under (2.6) is the product law on all `sM`
coordinates.  Consequently the matched and rematched embeddings are
isometries on the full-top sector and

```text
||B_M||_2=||D_M||_2=tau,
<B_M,D_M>=M^((1-s)/2)tau^2.                          (3.5)
```

Indeed, in the double sum only a matched line and the identical constant
address vector survive.  Formula (3.5) is the same address incidence as
(3.3), now calculated entirely in the remote product marginal.

### 3.1 Exact finite law and the Gaussian regression

The pairs `(G_b,Z_b)` are iid, with

```text
EG_b=EZ_b=0,
E G_b^2=sigma^2,       E Z_b^2=tau^2,
E G_bZ_b=sigma^2.                                      (3.6)
```

Their normalized sums have the exact characteristic function

```text
E exp(iuA_M+ivB_M)
 =[int exp(iu g(x)/sqrt(M))
       {int exp(iv psi(y)/sqrt(M))kappa_x(dy)}dmu(x)]^M. (3.7)
```

In particular the ordinary bivariate CLT gives

```text
(A_M,B_M) => (G,G+sqrt(tau^2-sigma^2)Z),              (3.8)
```

where `G` and `Z` are independent centered Gaussians with
`Var(G)=sigma^2` and `Var(Z)=1`.  Already at finite `M`,

```text
E(B_M|A_M)=A_M.                                      (3.9)
```

The Gaussian regression is therefore genuine, but it is the matched
regression.  Equations (3.3)--(3.5) show that the independently rematched
statistic remains at angle `M^((1-s)/2)`.

## 4. One common anchor gives a different law

### Proposition 4.1 (conditional `M`-star origin)

For every fixed `M`, the law `Gamma_M` in (0.2) belongs to
`C_(1+Ms)(T)`.  It is realized at the times (0.3), with all times
pairwise separated.

#### Proof

For a bounded block function `h`, set

```text
Q_mh(x)=h(T^(p_1(m))x,...,T^(p_s(m))x).
```

Graph convergence says `Q_mh -> Qh` weakly in `L2(mu)`.  For bounded
`a,h_1,...,h_M`, successively send `m_M`, then `m_(M-1)`, and so on to
infinity in

```text
int a(x) product_(b=1)^M Q_(m_b)h_b(x)dmu(x).         (4.1)
```

At each step every other factor is fixed and bounded, so weak convergence
replaces `Q_(m_b)h_b` by `Qh_b`.  The result is

```text
int a(x) product_(b=1)^M Qh_b(x)dmu(x),              (4.2)
```

which is the integral under (0.2).  A diagonal choice on a countable
determining algebra chooses `m_(1,N)` first and each later row after all
earlier rows have been frozen.  Besides the finitely many integral
requirements, require every new internal and cross-row gap to exceed
`N`.  Since every `|p_i(m)|` and every within-row difference tends to
infinity, this is possible.  QED.

Under `Gamma_M`, the exact sampling description is

```text
X~mu;       conditionally on X=x,
Y^1,...,Y^M are iid with law kappa_x.                 (4.3)
```

Hence, for `Z_b=psi(Y^b)`,

```text
E(Z_b|X)=g(X),
E(Z_aZ_b)=sigma^2                    (a!=b),          (4.4)

E[(M^(-1/2)sum_b Z_b)^2]
 =tau^2+(M-1)sigma^2.                                (4.5)
```

The ordinary average, rather than the CLT average, satisfies

```text
E[(M^(-1)sum_b Z_b-g(X))^2]
 =(tau^2-sigma^2)/M.                                 (4.6)
```

Thus the common-anchor star retains and reconstructs the common response;
it does so by creating, rather than eliminating, cross-line dependence.

## 5. Two exact no-broadcast inequalities

### Proposition 5.1 (Bessel budget for an aggregate target)

Let `H` be a centered element of `L2(mu^M)` on the iid anchor array in
Section 2.  Then

```text
sum_(b=1)^M |E[H psi(Y^b)]|^2
 <=sigma^2||H||_2^2.                                 (5.1)
```

#### Proof

Let `P_bH=E(H|X_b)`.  The centered one-coordinate subspaces
`L2_0(X_b)` are mutually orthogonal, so

```text
sum_b||P_bH||_2^2<=||H||_2^2.                        (5.2)
```

By (3.2),

```text
E[H psi(Y^b)]=<P_bH,g(X_b)>.
```

Cauchy--Schwarz followed by (5.2) proves (5.1).  QED.

If all `M` correlations have the same magnitude `c`, then

```text
|c|<=sigma||H||_2/sqrt(M).                           (5.3)
```

The normalized aggregate `H=A_M/sigma` saturates the order in (5.3): it
has correlation `sigma/sqrt(M)` with each line and correlation `sigma`
with their normalized collective average.  It is therefore a collective
observable supported on all `M` anchors, not one original target
coordinate with `M` nonattenuating copies.

### Proposition 5.2 (one target with independent outputs)

Let `W` be any random variable and let `Y^1,...,Y^M` be independent,
each with law `mu^s`.  Suppose

```text
E(psi(Y^b)|W)=g(W)             for every b,           (5.4)
```

where `psi` is centered and `||g(W)||_2=sigma`.  Then (0.5) holds.

#### Proof

Independence and centering give

```text
||sum_b psi(Y^b)||_2^2=M tau^2.
```

Conditional Jensen and (5.4) give

```text
M tau^2
 >=||E(sum_b psi(Y^b)|W)||_2^2
 =M^2 sigma^2.
```

Divide by `M`.  QED.

In particular, if every pair `(W,Y^b)` is required to have the same law
`lambda`, then (5.4) holds with the fixed response `g=Qpsi`; such outputs
cannot exist for arbitrarily large `M`.  If the complete random vectors
`(W,Y^b)` themselves are required to be independent for two different
`b`, the common sigma-field `sigma(W)` is independent of itself and is
therefore trivial.  A nonproduct `lambda` is then impossible already for
`M=2`.

## 6. The exact proper-marginal/arity obstruction

The following elementary point is decisive for applying these replicas
inside a least-order induction.

### Lemma 6.1

If a `q`-coordinate law has product law on every proper coordinate
marginal, no proper coordinate subset can carry a fixed nonproduct law
`lambda`.

Thus neither of the two useful line constructions is a new
proper-product cluster with the old lines retained:

- `Lambda_M=lambda^(tensor M)` contains each nonproduct `lambda`-line as
  a proper marginal when `M>=2`;
- `Gamma_M` contains `(X,Y^b)` with law `lambda` as a proper marginal
  when `M>=2`.

For the common star, delete the anchor and put

```text
rho_M(dy^1,...,dy^M)=int product_b kappa_x(dy^b)dmu(x). (6.1)
```

When `M=2`, every proper individual-coordinate marginal of `rho_2` is
product: any proper subset leaves at least one arm incomplete, and (1.3)
then integrates that arm independently.  This is exactly the R-425
conditional-square lift.  For `M>=3`, retain two complete arms and omit
all coordinates of a third.  This is a proper marginal and has law
`rho_2`, which is nonproduct because

```text
E_(rho_2)[psi(Y^1)psi(Y^2)]=||g||_2^2>0.             (6.2)
```

Therefore, among `M>=2`,

```text
rho_M has all proper coordinate marginals product iff M=2.           (6.3)
```

Every iterated R-425 output is itself proper-product.  Lemma 6.1 shows
that it cannot contain even one original nonproduct `lambda` as a proper
coordinate line.  Iteration creates a new squared full-top defect; it
does not pack independent copies of the old defect while preserving the
least-order marginal hypothesis.

Finally, productness of individual coordinate marginals is much weaker
than independence of the complete arms.  The law `rho_2` is the sharp
example: all of its proper coordinate marginals are product, while the
two full-arm observables in (6.2) are correlated.  Hence no outer-face
productness may be inferred from the proper-coordinate statement.

## 7. Hard and noisy parity audit

Let all variables be signs and take

```text
lambda_(r,rho)(x,r_1,...,r_s)
 =2^(-r)[1+rho x product_(j=1)^s r_j],
0<|rho|<=1.                                           (7.1)
```

Put `P=product_jR_j`, `psi(R)=P`.  Then

```text
g(X)=E(P|X)=rho X,
tau^2=1,                  sigma^2=rho^2.              (7.2)
```

### 7.1 Independent lines

An exact sampling model is

```text
(R_(1,b),...,R_(s,b)) iid fair within and across b,
E_b iid signs with EE_b=rho,
X_b=E_b product_jR_(j,b).                             (7.3)
```

Consequently

```text
E[X_aP_b]=rho 1_(a=b),
E[g(X_a)P_b]=rho^2 1_(a=b).                          (7.4)
```

The empirical pair

```text
(M^(-1/2)sum_b X_b, M^(-1/2)sum_b P_b)
```

converges to a bivariate standard Gaussian pair of correlation `rho`.
This is a genuine nondegenerate Gaussian regression.

Let

```text
D_M=product_(j=1)^s[M^(-1/2)sum_b R_(j,b)].           (7.5)
```

Character orthogonality gives the stronger exact identities

```text
E(D_M|X_1,...,X_M)
 =rho M^((1-s)/2) M^(-1/2)sum_bX_b,                  (7.6)

E(D_M|P_1,...,P_M)
 =M^((1-s)/2) M^(-1/2)sum_bP_b.                     (7.7)
```

Indeed, every monomial in (7.5) with nonconstant address tuple exposes a
nonempty proper character in at least one line and vanishes; only the
constant address tuples remain.  Hence even conditioning on the entire
matched parity vector does not improve the rematching coefficient.

At hard parity `rho=1`, each line has `X_b=P_b`, but different lines
remain iid; (7.6)--(7.7) still have the incidence coefficient.  At noisy
parity, the same exact attenuation coexists with the ordinary correlated
Gaussian limit.

### 7.2 Common anchor

Under `Gamma_M`, take one fair sign `X`, iid signs `E_b` of mean `rho`,
and set

```text
P_b=XE_b.                                             (7.8)
```

The shares inside each arm are otherwise uniform subject to their
parity.  Thus

```text
E(P_b|X)=rho X,
E(P_aP_b)=rho^2                 (a!=b).               (7.9)
```

For `rho=1`, all arm parities equal the common target exactly.  For
`0<|rho|<1`,

```text
M^(-1)sum_bP_b ->rho X           in L2.              (7.10)
```

The deleted `M`-star has the exact density

```text
2^(-sM) sum_(F subset [M], |F| even)
             rho^|F| product_(b in F)P_b.            (7.11)
```

For `M=2` this is

```text
2^(-2s)[1+rho^2P_1P_2],                              (7.12)
```

the proper-product squared defect.  For `M>=3`, the term
`rho^2P_1P_2` already occurs in a proper two-arm marginal.

Finally, Proposition 5.2 becomes

```text
M rho^2<=1                                           (7.13)
```

for independent parity outputs sharing one target.  Hard parity forbids
two outputs.  The common-anchor construction evades (7.13) exactly by
the covariance (7.9), so it cannot be relabelled as an iid-line packing.

## 8. Quantifier and status audit

1. Every one-`T` realization is for a fixed finite `M`; its graph stages
   are then diagonalized.  Sending `M` to infinity is a later empirical
   limit and is not disguised as one fixed-arity joining.
2. All graph times are integers, may have either sign, and their absolute
   pairwise gaps tend to infinity.  No rate of mixing is used.
3. `lambda^(tensor M)`, `Gamma_M`, and `rho_M` are three different laws.
   Independent, conditionally independent, and merely product coordinate
   marginals are nowhere interchanged.
4. The proof uses proper-productness only for the conditional privacy
   identity (1.3).  It does not assume productness of complete outer
   faces.
5. The iid-line construction supplies an exact collective Gaussian
   regression, but the same construction supplies the exact attenuated
   rematching identity (0.4).  Retaining a single common coordinate uses
   `Gamma_M` and necessarily loses line independence.  Retaining the
   proper-product arity hypothesis uses only the deleted two-star and
   necessarily loses the original `lambda` line.

Status: completed exact line-packing and no-broadcast audit.  The branch
does not yield order descent.  A reopening would require a same-`T`
operation which is not a coordinate marginal, preserves a fixed response
through arbitrarily many replicas, and evades both the Bessel budget
(5.1) and the exact address-incidence identity (3.3).
