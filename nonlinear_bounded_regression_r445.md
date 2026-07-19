# R-445: Bounded nonlinear regression, diagonal secrets, and the Hoeffding boundary

## 0. Scope and outcome

Let `r=s+1>=5`, let `lambda` be the least-order proper-product joining,
and let `(eta_d)` be the literal ordered same-row hierarchy used in R-438.
For a bounded centered real `f`, put

```text
y=Cf,                 tau=||y||_2>0,
X_d=A_[d]f,           Y_d=B_[d]y.
```

Inside `eta_(d+1)`, `X_d` is a function of the target slab, `Y_d` is a
function of the `s` remote slabs, and the cochannel identity is

```text
E(X_d | all remote slabs)=Y_d.                         (0.1)
```

This note tests whether a bounded nonlinearity of `X_d`, or a fixed
Hermite family in a Gaussian limit, can turn (0.1) into a nonattenuating
independent-word response.  The conclusions are negative for that route.

1. For every bounded Borel `phi`, the centered response

   ```text
   Z_(d,phi)=E(phi(X_d)-E phi(X_d) | all remotes)       (0.2)
   ```

   is *exactly* in the full remote-role Hoeffding sector.  This is a
   direct consequence of the proper marginals and requires neither a CLT
   nor finite tensor rank.
2. If

   ```text
   H_(d,phi)=E(Z_(d,phi)|Y_d),                          (0.3)
   ```

   then nonzero regression forces a nonzero full-top component of `H`,
   quantitatively,

   ```text
   ||Pi_top H||_2 >= ||H||_2^2/||Z||_2.                (0.4)
   ```

   It does not force `H` itself to be top, and it does not identify that
   top component with the independently rematched statistic `D_[d]y`.
3. A fixed bounded clipping nonlinearity retains a uniform amount of the
   soft response in the actual R-438 hierarchy.  If

   ```text
   L>=2 sqrt(3)||f||_4^2/tau,
   ```

   then the regression of `clip_L(X_d)` on `Y_d` has norm at least
   `tau/2` at every depth.  Thus bounded nonlinear regression is genuinely
   nonzero, including for infinite-rank `y`; the missing point is its
   direction, not its size.
4. Noisy parity gives the exact obstruction.  In `N` iid Cartesian
   copies, every bounded target response is already a function of the
   diagonal parity sum `Y_N`.  Every centered function of `Y_N` is full
   Hoeffding-top: the whole diagonal sigma-field is a perfect secret from
   every proper remote coalition.  Nevertheless

   ```text
   E(D_Ny | sigma(Y_N))=N^((1-s)/2)Y_N.                (0.5)
   ```

   Consequently the projection of `D_Ny` onto the *entire* diagonal
   sigma-field vanishes in norm.  Exact Krawtchouk modes of order other
   than one, including the mode converging to the order-`s` Hermite
   polynomial, have zero overlap with `D_Ny`.
5. In arbitrary iid Cartesian copies, `(B_Ny,D_Ny)` converges jointly to
   an independent ordinary Gaussian and decoupled Gaussian chaos.  Hence
   every fixed finite family of bounded continuous, or fixed-degree
   polynomial, functions of the common Gaussian sum has vanishing
   projection onto `D_Ny`.  This is deliberately a fixed-family statement;
   it does not assert strong convergence of the full conditional
   expectation onto `sigma(B_Ny)`.
6. R-438 supplies only the physical marginal Wick laws through degree
   four, not a joint CLT for `(X_d,Y_d)`.  If an additional joint Gaussian
   limit is proved, its nonlinear regression is the usual heat transform
   with Hermite coefficient `(tau/||f||_2)^q` in degree `q`.  That soft
   regression is nonzero but, by points 2--5, gives neither a proper-role
   contradiction nor a rematching bridge.

An explicit finite proper-product kernel of every relevant arity also
shows that projection onto `sigma(Y)` need not preserve topness.  Thus the
two logically possible behaviors both occur: a diagonal interaction
sigma-field may consist entirely of secrets, or nonlinear projection may
create lower-role components which are canceled by the orthogonal
residual.  Neither behavior contradicts the topness of (0.2).

---

## 1. The typed nonlinear response is obligatorily full-top

Let `R_(d,j)` be the sigma-field of remote slab `j`, let

```text
R_d=join_(j=1)^s R_(d,j),
R_(d,-j)=join_(k!=j) R_(d,k).                         (1.1)
```

The remote marginal of `eta_(d+1)` is the product `eta_d^(tensor s)`.
For a remote function let `E_j` integrate the `j`th slab while retaining
all the others.  The `E_j` commute, and the orthogonal full-top projection
is

```text
Pi_top=product_(j=1)^s (I-E_j).                       (1.2)
```

The target slab together with any proper collection of remote slabs is a
proper role marginal of `eta_(d+1)`, hence is product.  Therefore, for
every bounded Borel `phi`,

```text
E(phi(X_d) | R_(d,-j))=E phi(X_d).                    (1.3)
```

Center `phi` relative to the law of `X_d` and define

```text
phi_d^o(X_d)=phi(X_d)-E phi(X_d),
Z_(d,phi)=E(phi_d^o(X_d)|R_d).                        (1.4)
```

The tower property and (1.3) give, for every `j`,

```text
E(Z_(d,phi)|R_(d,-j))=0.                              (1.5)
```

Thus

```text
Pi_top Z_(d,phi)=Z_(d,phi).                           (1.6)
```

This proof applies to an arbitrary bounded response.  It does not use a
rank decomposition of `y=Cf`, moments beyond the second, or asymptotics.

### 1.1 Projection onto the soft statistic

Since `Y_d` is remote-measurable, put

```text
H_(d,phi)=E(Z_(d,phi)|Y_d)
          =E(phi_d^o(X_d)|Y_d).                       (1.7)
```

Orthogonal projection gives

```text
||H_(d,phi)||_2^2=<Z_(d,phi),H_(d,phi)>.
```

Because `Z_(d,phi)` is full-top, it is orthogonal to every lower
Hoeffding sector.  Hence

```text
||H_(d,phi)||_2^2
 =<Z_(d,phi),Pi_top H_(d,phi)>
 <=||Z_(d,phi)||_2 ||Pi_top H_(d,phi)||_2.             (1.8)
```

Whenever `Z` is nonzero this proves

```text
||Pi_top H_(d,phi)||_2
 >=||H_(d,phi)||_2^2/||Z_(d,phi)||_2.                 (1.9)
```

This is the general Hoeffding projection bound.  Notice its direction:
nonzero regression must retain *some* full interaction.  It does not say
that `H` has no lower components, nor does it select the one-dimensional
direction `D_[d]y` inside the usually enormous top sector.

The tempting stronger step

```text
Pi_top E(Z|Y)=E(Pi_top Z|Y)                           (1.10)
```

is false in general.  It would require the projection onto `sigma(Y)` to
commute with all the proper-role conditional expectations.  Topness of
the single random variable `Y` does not provide that commutation because
the full-top subspace is not an algebra.

---

## 2. Uniform bounded truncation retains the soft response

R-438 and the cochannel identity give, with

```text
sigma=||f||_2,       tau=||y||_2,
```

the exact relations

```text
||X_d||_2=sigma,       ||Y_d||_2=tau,
E(X_dY_d)=E(Y_d^2)=tau^2,                             (2.1)

||X_d||_4<=3^(1/4)||f||_4.                            (2.2)
```

Let

```text
q_L(t)=max(-L,min(t,L)),
M=sqrt(3)||f||_4^2.                                   (2.3)
```

The elementary tail estimate

```text
||X_d-q_L(X_d)||_2
 <=||X_d||_4^2/L
 <=M/L                                                  (2.4)
```

is uniform in `d`.  Therefore

```text
|E(q_L(X_d)Y_d)-tau^2|<=tau M/L.                     (2.5)
```

Centering `q_L(X_d)` does not change this covariance because `Y_d` is
centered.  If `H_(d,L)` denotes (1.7) for `q_L`, the coefficient of its
orthogonal projection onto `span{Y_d}` is

```text
a_(d,L)=<H_(d,L),Y_d>/tau^2,
|a_(d,L)-1|<=M/(Ltau).                                (2.6)
```

Consequently, if `L>=2M/tau`, then, for every `d`,

```text
a_(d,L)>=1/2,
||H_(d,L)||_2>=tau/2,
||Z_(d,L)||_2>=tau/2.                                (2.7)
```

Moreover centering decreases the second moment and `|q_L(t)|<=|t|`, so

```text
||Z_(d,L)||_2<=||q_L(X_d)-E q_L(X_d)||_2<=sigma.
```

Combining this with (1.9) gives the explicit top-sector lower bound

```text
||Pi_top H_(d,L)||_2>=tau^2/(4sigma).                 (2.8)
```

Thus a single bounded response retains a uniform amount of the defect in
the literal physical hierarchy.  Equations (2.6)--(2.8) are insensitive
to whether `y` has finite or infinite tensor rank.  They still locate the
retained mass only in the diagonal/common-word interaction sector.

---

## 3. Hard and noisy parity: exact nonlinear regression

Let all variables take values in `{ -1,1 }`.  Take the remote signs

```text
R_1,...,R_s
```

independent and fair, take an independent sign `B` with `EB=rho`, and put

```text
S=product_(j=1)^s R_j,       X=BS.                   (3.1)
```

Equivalently, the joining has density

```text
2^(-r)(1+rho x product_j r_j).                        (3.2)
```

It is a proper-product joining.  Omitting the target leaves the iid
remotes; omitting any remote sign makes the target fair and independent of
all observed roles.  Its cochannel is

```text
E(X|R_1,...,R_s)=rho S.                               (3.3)
```

Every function on a fair sign has the form `a+bX`; after centering it is
`bX`.  Hence, for every bounded `phi`,

```text
E(phi(X)-Ephi(X)|R_1,...,R_s)=b rho S.                (3.4)
```

For `rho!=0`, `sigma(rho S)=sigma(S)`.  The parity `S` is fair and
independent of every proper remote coalition, so every centered function
of `rho S` is full-top.  Hard parity is `|rho|=1`; strict noisy parity is
`0<|rho|<1`.

### 3.1 Cartesian copies and an arbitrary bounded response

Take `N` independent copies and write

```text
S_l=product_j R_(j,l),       X_l=B_lS_l,
H_N=N^(-1/2)sum_l S_l,
X_N=N^(-1/2)sum_l X_l,       Y_N=rho H_N.             (3.5)
```

Given all remotes, the `B_l` remain independent.  If

```text
k=#{l:S_l=1}=(N+sqrt(N)H_N)/2,
u=t/sqrt(N),
```

then the exact conditional moment generating function is

```text
E(exp(tX_N)|remotes)
 =(cosh u+rho sinh u)^k
  (cosh u-rho sinh u)^(N-k).                          (3.6)
```

It depends on the remotes only through `H_N`.  Thus for every bounded
Borel `phi` there is a finite function `F_(N,phi)` such that

```text
E(phi(X_N)|all remotes)=F_(N,phi)(H_N).               (3.7)
```

When `rho!=0`, this conditional expectation is already its own projection
onto `sigma(Y_N)`.

More is true.  Condition on any `s-1` complete remote role arrays.  The
missing role array randomizes `(S_1,...,S_N)` to an iid fair-sign vector,
independent of that coalition.  Therefore

```text
sigma(H_N) is independent of every proper remote coalition. (3.8)
```

Every centered function of `Y_N` is full Hoeffding-top.  This is the
diagonal perfect-secret mechanism.

### 3.2 Sign and truncation kernels

Put `p=(1+rho)/2`.  Conditional on `H_N=h`, let

```text
A~Bin(k,p),       C~Bin(N-k,p)
```

be independent.  Then

```text
X_N=(2(A-C)-sqrt(N)h)/sqrt(N).                        (3.9)
```

For the convention `sign(0)=0`, the exact sign regression is therefore

```text
F_(N,sign)(h)
 =sum_(a=0)^k sum_(c=0)^(N-k)
   binom(k,a)binom(N-k,c)p^(a+c)(1-p)^(N-a-c)
   sign(2(a-c)-sqrt(N)h).                             (3.10)
```

For `|rho|<1`, the ordinary conditional CLT yields, at continuity points,

```text
F_(N,sign)(h) ->2 Phi(rho h/sqrt(1-rho^2))-1.         (3.11)
```

At `rho=1` it is the deterministic `sign(h)`; the analogous statement
holds at `rho=-1`.  The same binomial formula with `sign` replaced by
`q_L` is the exact clipping regression.

### 3.3 Exact Krawtchouk and fixed Hermite coefficients

For a fixed degree `q<=N`, define the normalized symmetric Walsh chaos

```text
K_(q,N)(x_1,...,x_N)
 =binom(N,q)^(-1/2)
   sum_(A subset [N], |A|=q) product_(l in A)x_l.     (3.12)
```

It is a function of the normalized sum of the signs and has `L2` norm
one.  Independence of the `B_l` gives the exact eigenrelation

```text
E(K_(q,N)(X_1,...,X_N)|remotes)
 =rho^q K_(q,N)(S_1,...,S_N).                         (3.13)
```

For each fixed `q`, as `N->infinity`,

```text
K_(q,N)(S) => He_q(G)/sqrt(q!),                       (3.14)
```

where `He_q` is the probabilists' Hermite polynomial.  Thus the exact
finite coefficient tending to the Gaussian Hermite coefficient is
`rho^q`.

Raw Hermite polynomials contain finite-`N` lower-chaos corrections.  The
first four exact conditional formulas, with `h=H_N`, are

```text
E(He_1(X_N)|H_N=h)=rho He_1(h),

E(He_2(X_N)|H_N=h)=rho^2 He_2(h),

E(He_3(X_N)|H_N=h)
 =rho^3 He_3(h)-[2rho(1-rho^2)/N]He_1(h),

E(He_4(X_N)|H_N=h)
 =rho^4 He_4(h)
  -[2(1-rho^2)/N]
    {4rho^2 He_2(h)+1+rho^2}.                         (3.15)
```

These identities illustrate why fixed-degree Krawtchouk chaos is the
clean finite model and why no all-degree CLT is being smuggled into the
argument.

---

## 4. Exact failure of the Hermite-to-rematching bridge

For the parity payload

```text
y(r_1,...,r_s)=rho product_j r_j,
```

the common- and independent-word statistics are

```text
B_Ny=rho H_N,

D_Ny=rho product_(j=1)^s G_(j,N),
G_(j,N)=N^(-1/2)sum_l R_(j,l).                        (4.1)
```

Condition on the entire parity vector `(S_l)_(l<=N)`.  In the expansion

```text
D_Ny=rho N^(-s/2)
      sum_(v_1,...,v_s in[N]) product_j R_(j,v_j),    (4.2)
```

the conditional expectation of a monomial is zero unless

```text
v_1=...=v_s=l
```

for one `l`.  Indeed, at each copy index, conditioning on the product of
the `s` role signs annihilates every nonempty proper character.  The sole
survivor has conditional value `S_l`.  Consequently

```text
E(D_Ny|S_1,...,S_N)
 =rho N^(-s/2)sum_l S_l
 =beta_N B_Ny,

beta_N=N^((1-s)/2).                                   (4.3)
```

The right side is already a function of `Y_N=B_Ny`, so another tower step
gives the full-sigma identity

```text
E(D_Ny|sigma(Y_N))=beta_NY_N.                         (4.4)
```

In particular,

```text
||Proj_(L2(sigma(Y_N)))D_Ny||_2
 =beta_N||y||_2=beta_N|rho|.                          (4.5)
```

No finite family, no growing family, and no arbitrary bounded nonlinear
function of the common parity sum can improve (4.5).

Combining (3.13) with (4.3) and orthogonality of the `K_(q,N)` gives

```text
<rho^q K_(q,N)(S),D_Ny>=0             for q!=1.       (4.6)
```

Thus the exact order-`s` Krawtchouk response, which converges to
`He_s(H_N)/sqrt(s!)`, has zero `D_Ny` component.  At hard parity all its
mass survives in the diagonal secret, but none moves into the
independent-word direction.  Raw `He_s` has only its finite-`N`
lower-chaos correction available, and (4.4) forces even that overlap to
vanish.  This is stronger than a Gaussian heuristic and directly rules
out a universal `He_s(Af)` rematching argument.

---

## 5. Arbitrary iid Cartesian copies: the licensed Gaussian statement

Return to an arbitrary proper-product joining.  For one copy put

```text
F=f(X_0),              V=Cf(X_1,...,X_s),
sigma^2=E F^2,         tau^2=E V^2.                   (5.1)
```

The tower property gives

```text
E(F|V)=V,       E(FV)=E(V^2)=tau^2.                  (5.2)
```

For iid copies define

```text
X_N=N^(-1/2)sum_l F_l,
Y_N=N^(-1/2)sum_l V_l=B_Ny.                           (5.3)
```

The ordinary bivariate CLT is fully licensed here.  It gives

```text
(X_N,Y_N)=>(G,H),
Var G=sigma^2,     Var H=tau^2,     Cov(G,H)=tau^2.   (5.4)
```

Equivalently,

```text
G=H+sqrt(sigma^2-tau^2) Z,                            (5.5)
```

with `Z` standard Gaussian independent of `H`.  For bounded continuous
`phi` and bounded continuous test `psi`,

```text
E(phi(X_N)psi(Y_N))
 ->E(R_phi(H)psi(H)),                                 (5.6)

R_phi(h)=E phi(h+sqrt(sigma^2-tau^2)Z).               (5.7)
```

Equation (5.6) is a weak regression statement.  It does not by itself
give norm convergence of `E(phi(X_N)|Y_N)`.

Let `alpha=tau/sigma`.  If

```text
phi(sigma z)-E phi(sigma Z)
 =sum_(q>=1) a_q He_q(z),

a_q=E(phi(sigma Z)He_q(Z))/q!,                        (5.8)
```

then the Gaussian regression is

```text
R_phi(H)-E phi(G)
 =sum_(q>=1) a_q alpha^q He_q(H/tau),                 (5.9)

||R_phi(H)-E phi(G)||_2^2
 =sum_(q>=1) q! a_q^2 alpha^(2q).                    (5.10)
```

The heat transform is injective, so for `tau>0` every nonconstant bounded
`phi` modulo Gaussian null sets has nonzero regression.  For the centered
sign response,

```text
R_sign(h)=2 Phi(h/sqrt(sigma^2-tau^2))-1              (5.11)
```

when `sigma>tau`; the endpoint is interpreted deterministically.  The
degree-one normalized Hermite coefficient of sign is `sqrt(2/pi)`.

### 5.1 A fixed nonlinear family still does not see `D_Ny`

The top property of `y` implies, for every centered one-role test `h_j`,

```text
E[y(X_1,...,X_s)h_j(X_j)]=0.                          (5.12)
```

For finite-tensor `y`, apply a multivariate CLT jointly to `B_Ny` and all
the finitely many one-role empirical sums which occur in that tensor.
Equation (5.12) makes the limiting ordinary Gaussian `G_y` independent of
all role Gaussian fields.  Since `D_Ny` is the corresponding multilinear
polynomial in those role sums,

```text
(B_Ny,D_Ny)=>(G_y,Z_y),                               (5.13)
```

where `G_y` and the decoupled chaos `Z_y` are independent.  Bounded
finite-tensor approximation in `L_(2k)`, together with the uniform
fixed-even-moment estimates of R-436, extends (5.13) to every bounded
infinite-rank top payload.

It follows that, for every fixed bounded continuous `psi`,

```text
E[psi(B_Ny)D_Ny]->0.                                  (5.14)
```

The same holds for every fixed-degree polynomial `psi`; R-436 supplies
the needed uniform integrability at that fixed degree.  Hence, for a
fixed finite family `psi_1,...,psi_m` whose Gaussian Gram matrix is
nonsingular,

```text
||Proj_span{psi_i(B_Ny)-Epsi_i(B_Ny)} D_Ny||_2 ->0.   (5.15)
```

Thus a finite Hermite family in the common Gaussian statistic cannot
produce a nonattenuating `D_Ny` component.  The quantifiers are essential:
the family and all degrees are fixed before `N->infinity`.  No claim is
made here about arbitrary `N`-dependent high-frequency functions of
`B_Ny`; parity supplied the stronger full-sigma calculation separately.

---

## 6. What R-438 does and does not license

For the actual ordered hierarchy, R-438 proves the following physical
facts used above.

* The cochannel identity (0.1) is exact.
* `X_d` and `Y_d` have fixed second moments and uniform fourth moments.
* Complete-grid scalar marginals, and finite vectors built on one common
  base system, obey the Wick law through total degree four.
* `B_[d]y` has the ordinary Gaussian fourth limit, while `D_[d]y` has the
  strictly larger decoupled-chaos fourth limit.

It does not prove a full joint distributional CLT for the typed pair
`(X_d,Y_d)` living across the target and remote slabs of `eta_(d+1)`.
Separate Gaussian-looking marginal moments through degree four do not
determine the joint law, and mixed moments with two or more target factors
are not supplied by (0.1).  Therefore one may not insert `sign`, an
infinite Hermite series, or the heat kernel (5.7) into the actual hierarchy
without an additional joint-limit theorem.

If a subsequence is separately shown to converge jointly to the Gaussian
pair (5.4), with the relevant uniform integrability, then (5.7)--(5.10)
describe its weak nonlinear regression.  Even under that extra hypothesis
there is no contradiction:

1. (1.9) says the regression retains some top component, not that it is
   the independently rematched component.
2. The parity calculation shows that the whole diagonal regression
   sigma-field may itself be full-top while its `D` projection is exactly
   attenuated.
3. Section 7 below shows that, in another proper-product joining,
   projection onto `sigma(Y)` can acquire lower-role components.  Those
   components are canceled by `Z-E(Z|Y)` when one conditions the full
   response on a proper coalition.

Thus neither nonzero soft Gaussian regression nor a finite list of its
Hermite coefficients supplies the positive common-to-independent bridge
missing from R-438.

---

## 7. Projection onto a top statistic need not preserve topness

The failure is already finite and persists in every arity needed above.
Let `s>=3`.  Let `A,B` be independent uniform variables on `{0,1,2}` and,
for `3<=j<=s`, let `C_j` be independent fair signs.  Put

```text
Q=product_(j=3)^s C_j.                                (7.1)
```

Use the following matrices, with rows indexed by `A` and columns by `B`:

```text
M=[[-3,-2, 5],       N=[[ 0, 2,-2],
   [-3, 1, 2],          [-2, 0, 2],
   [ 6, 1,-7]],         [ 2,-2, 0]].                  (7.2)
```

Every row and every column of both matrices sums to zero.  Hence

```text
Y=Q M(A,B),          Z=Q N(A,B)                       (7.3)
```

are full-top functions of the `s` remote roles.

Let `h(t)=E(Z|Y=t)`.  Since `Q` is a fair sign independent of `(A,B)`,
`h` is odd and

```text
E(Z|Y)=Q h(M(A,B)).                                   (7.4)
```

A direct averaging over the level sets of `M` gives

```text
h(M)=[[-1, 0,-2],
      [-1,-1, 0],
      [ 2,-1, 0]].                                    (7.5)
```

Its row sums are `(-3,-2,1)` and its column sums are `(0,-2,-2)`.
Therefore (7.4) has a nonzero conditional expectation when `A` or `B` is
integrated out.  It is not full-top.

This geometry is realized by a genuine proper-product joining.  Let a
target variable `W` be uniform on four points and define

```text
f(W) in {-3,-1,1,3},
g(W)=f(W)^2-5 in {4,-4,-4,4}.                         (7.6)
```

Then

```text
Ef=Eg=E(fg)=0,       E(f^2)=5,       E(g^2)=16.       (7.7)
```

Relative to the product law of `W,A,B,C_3,...,C_s`, give the joining the
density

```text
1+epsilon f(W)Y+epsilon g(W)Z,       0<epsilon<=1/58. (7.8)
```

Indeed, `|fY+gZ|<=3*7+4*2=29`, so (7.8) is positive.  Integrating any one
role annihilates both perturbations: for the target use (7.7), for a
remote role use the topness of `Y,Z`.  Thus every proper role marginal is
product.  Its cochannel satisfies

```text
Cf=5epsilon Y,        Cg=16epsilon Z.                 (7.9)
```

Choose a bounded Borel `phi` which agrees with `t^2-5` on the four values
of `f`.  Then `phi(f(W))=g(W)` is centered, its full remote response is the
top function `16epsilon Z`, but its projection onto `sigma(Cf)=sigma(Y)`
is

```text
16epsilon Q h(M(A,B)),                                (7.10)
```

which has proper-role components.  There is no contradiction: the
orthogonal residual between (7.9) and (7.10) supplies the opposite
proper-role conditional expectations.

This example is a proper-product implication stress, not an off-diagonal
cluster of powers of one transformation.  It is used only to refute the
unlicensed operator identity (1.10).

---

## 8. Boundary and reopen criterion

The nonlinear route produces a real positive statement: a bounded
response can retain a uniform full-top component in the actual hierarchy.
What it does not produce is a direction selector from that component to
`D_[d]y`.  Hard parity proves that no theorem based only on proper
marginals, positivity, and diagonal Gaussianization can provide such a
selector: all nonlinear information may remain in a perfect diagonal
secret while the full `D` projection is exactly `N^((1-s)/2)`.

A successful continuation would therefore need additional physical graph
origin which does at least one of the following:

```text
* identifies a fixed part of Pi_top L2(sigma(Y_d)) with D_[d]y;
* supplies a positive map from diagonal word labels to independent word
  labels with coefficient bounded away from zero;
* or proves a graph-specific commutation/intersection theorem excluding
  both the perfect-secret and projection-cancellation mechanisms.
```

R-438's marginal moment laws, a joint Gaussian limit by itself, and any
fixed finite Hermite family do none of these.  No unrestricted order
descent is claimed.
