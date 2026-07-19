# R-438: transpose-symmetric grid moments and the physical fourth law

## 0. Scope and outcome

Fix an arity

```text
r=s+1>=5
```

and a separated row of integer times

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                 (0.1)
```

After passage to a subsequence, suppose that the graph joinings of a
mixing automorphism `T` converge to a joining `lambda` on `X^r` and that
every proper marginal of `lambda` is the corresponding product marginal.
Let `(eta_d)` be the genuine ordered same-row hierarchy obtained by
reapplying this row at every level.  Axes are ordered from newest outermost
to oldest innermost, as in R-109/R-151.

R-435 correctly observed that the complete newest-outer faces are not known
to form a proper-product family.  The common-word statistic, however, has
more structure than an arbitrary family of outer-face tests.  At finite
scale it is a composition of normalized Koopman polynomials

```text
R_m=r^(-1/2)sum_(i<r)U_T^(p_i(m)),                    (0.2)
```

and all the `R_m` commute.  Consequently the innermost limit can be applied
to a fixed observable even when all outer scales are still finite.  No
limits are exchanged and no uniform mixing estimate is used.

The resulting exact physical identities are as follows.  If

```text
A_[d]h=r^(-d/2)sum_(w in [r]^d)J_w h,                 (0.3)
```

where `J_w` is the actual cell pullback into `L4(eta_d)`, then every real
centered `h in L4(mu)` satisfies

```text
int (A_[d]h)^4 d eta_d
 =3(int h^2dmu)^2
  +r^(-d){int h^4dmu-3(int h^2dmu)^2}.                (0.4)
```

For the actual common-word and independent-word statistics on `s`
independent role copies,

```text
B_[d]y=r^(-d/2)sum_w J_w^(tensor s)y,
D_[d]y=(A_[d]^(tensor s))y,                           (0.5)
```

one obtains, for every nonzero bounded Hoeffding-top payload `y`,

```text
int(B_[d]y)^4 ->3||y||_2^4,
int(D_[d]y)^4 ->E Z_y^4>3||y||_2^4.                   (0.6)
```

Here `Z_y` is the decoupled Gaussian chaos associated with `y`.  Thus the
Gaussian/chaos fourth-law separation of R-423 is valid for the literal
one-`T` common-word hierarchy after all.  Its proof does not promote outer
faces to proper blocks; it uses only the special uniform complete-grid
sum and commutativity of powers of one transformation.

This repairs the first, orientation, arrow in R-435's frontier.  It does
not construct a state-preserving positive map from the common statistic to
the independently rematched statistic.  That positive-alignment problem
remains separate.

---

## 1. The literal ordered hierarchy and its finite realization

Let `eta_0=mu`, let `S_d` be the coordinatewise action of `T` on
`X^([r]^d)`, and put

```text
Gamma_m^(d)z=(S_d^(p_i(m))z)_(i<r).                  (1.1)
```

Relabel the subsequence on which the base graph joining converges to
`lambda`.  Fix a free ultrafilter `omega` only as a convenient simultaneous
cluster selector and define

```text
eta_(d+1)=lim_(m->omega)(Gamma_m^(d))_*eta_d.         (1.2)
```

All conclusions below are identities of these cluster laws.  The same
proof works with successively selected ordinary subsequences: at the step
where one row variable is sent to infinity, every other row variable is
fixed, and every selected outer subsequence still has the same base
joining limit `lambda`.

For a word `w=(w_d,...,w_1) in [r]^d`, let `J_w h` be the cell function
`h(x_w)`.  On the base system write

```text
R_m^T h=r^(-1/2)sum_(i<r)h o T^(p_i(m)).              (1.3)
```

All these operators commute:

```text
R_m^T R_n^T=R_n^T R_m^T,                             (1.4)
```

because every term is a Koopman power of the same `T` and integer addition
is commutative.

### Lemma 1.1 (unfolding the full grid average)

For every bounded measurable `h`, every `d>=1`, and `k in {2,4}`,

```text
int(A_[d]h)^k d eta_d
 =lim_(m_d->omega)...lim_(m_1->omega)
   int(R_(m_d)^T...R_(m_1)^T h)^k dmu.                (1.5)
```

The right side has the literal hierarchy order: `m_1`, the oldest
innermost scale, is sent to its limit first.

#### Proof

At finite scales the cell indexed by `w=(w_d,...,w_1)` is

```text
T^(sum_(q=1)^d p_(w_q)(m_q))x.                       (1.6)
```

Expanding the product of the normalized sums in (1.3) therefore gives

```text
R_(m_d)^T...R_(m_1)^T h
 =r^(-d/2)sum_(w in [r]^d)
   h o T^(sum_q p_(w_q)(m_q)).                        (1.7)
```

The recursive definition (1.2), applied successively to the bounded test
given by the `k`-th power of (1.7), gives (1.5).  QED.

For `L4` rather than bounded `h`, truncate and recenter.  At each fixed
depth the left side is a finite sum of `L4` pullbacks, so the passage from
bounded functions is legitimate.  The depth-uniform bound proved below
will subsequently make the same approximation uniform in `d`.

---

## 2. The depth-two transpose identity

It is useful to see the special symmetry before using the stronger
commutation argument.  Let

```text
Y=X^s,       nu=mu^s,       S=T^(times s),            (2.1)
```

and let `y in L4(nu)` be real and centered.  For two finite scales `m,n`
define

```text
Z_y(m,n)(x_1,...,x_s)
 =r^(-1)sum_(a,i<r)
   y(S^(p_a(n)+p_i(m))(x_1,...,x_s)),                 (2.2)

F_y(m,n)=int_Y Z_y(m,n)^4dnu.                        (2.3)
```

Since `(a,i) mapsto(i,a)` is a bijection of `[r]^2` and

```text
p_a(n)+p_i(m)=p_i(m)+p_a(n),                          (2.4)
```

one has the pointwise identity

```text
Z_y(m,n)=Z_y(n,m),       F_y(m,n)=F_y(n,m).           (2.5)
```

For a pure tensor `y=product_(ell=1)^s h_ell`, the fully expanded literal
correlation is

```text
F_y(m,n)
 =r^(-4)sum_(a_1,...,a_4)sum_(i_1,...,i_4)
   product_(ell=1)^s
   int_X product_(t=1)^4
      h_ell(T^(p_(a_t)(n)+p_(i_t)(m))x)dmu(x).        (2.6)
```

Swapping `m,n` and transposing every selected cell
`(a_t,i_t) mapsto(i_t,a_t)` leaves (2.6) term-for-term invariant after a
bijection of the summation indices.  For a general bounded `y`, (2.5)
proves the same statement without a tensor expansion.

If both scale variables range along the fixed row subsequence, either
ordered iterated limit of `F_y` has the value computed in Section 3 below.
Thus the two ordered limits commute for this restricted statistic.  This
does not imply equality of the two complete depth-two grid laws: arbitrary
cell test arrays are not invariant under transposition.

More explicitly, put

```text
a=r^(-1),       b=3(r-1)r^(-1),
sigma^2=||y||_2^2,       m_4=||y||_4^4.               (2.6a)
```

Using the one-row formulas (3.1)--(3.2), first with `R_ny` fixed and then
with `y`, gives

```text
lim_n lim_m F_y(m,n)
 =a(am_4+b sigma^4)+b sigma^4
 =3sigma^4+a^2(m_4-3sigma^4).                         (2.6b)
```

The calculation with `m,n` reversed is identical.  Thus even if the two
levels were selected by two different cofinal subsequences of the same
row, each having base joining limit `lambda`, the restricted ordered
moments agree.  When one common ultrafilter is used, the same conclusion
also follows immediately from (2.5) by renaming the two variables.

The strongest immediate symmetric subclass is the following.  If a
depth-two coefficient array `c=(c_(a,i))` is transposed together with the
axes, then

```text
F_c(m,n)=F_(c^transpose)(n,m).                        (2.7)
```

Hence a transpose-invariant array gives a symmetric moment.  At arbitrary
depth, coefficient tensors invariant under a permutation of the depth
axes give the analogous symmetry.  The uniform complete-grid tensor in
(0.3) is invariant under every axis permutation.  A general outer-face
test or a moving marked array has no such protection.

---

## 3. Exact physical scalar fourth recursion

The one-row joining limit gives the following standard formulas for every
real centered bounded `z`:

```text
lim_(m->omega)||R_m^T z||_2^2=||z||_2^2,              (3.1)

lim_(m->omega)||R_m^T z||_4^4
 =r^(-1)||z||_4^4
  +3(r-1)r^(-1)||z||_2^4.                             (3.2)
```

Indeed, the `r` row coordinates have common law `z`, and every family of
at most four distinct labels is independent because `r>=5` and every
proper marginal of `lambda` is product.  In the fourth-power expansion,
the one-label terms contribute `r||z||_4^4`; the two-pair terms contribute
`6 binom(r,2)||z||_2^4`; every other term vanishes by centering.  Division
by `r^2` gives (3.2).  Pairwise productness gives (3.1).

### Theorem 3.1 (complete-grid fourth identity)

For every real centered `h in L4(mu)` and every `d>=0`,

```text
||A_[d]h||_(L4(eta_d))^4
 =3||h||_2^4+r^(-d)(||h||_4^4-3||h||_2^4),           (3.3)

||A_[d]h||_(L4(eta_d))<=3^(1/4)||h||_4.              (3.4)
```

Moreover,

```text
||A_[d]h||_(L2(eta_d))=||h||_2.                      (3.5)
```

#### Proof

First take bounded `h`.  In the ordered expression (1.5), fix all outer
scales `m_2,...,m_d` and put

```text
z=R_(m_d)^T...R_(m_2)^T h.                           (3.6)
```

The function `z` is fixed while the innermost variable `m_1` tends to its
limit.  By commutativity (1.4),

```text
R_(m_d)^T...R_(m_1)^T h=R_(m_1)^T z.                 (3.7)
```

Therefore (3.2) evaluates the actual innermost limit.  There is no
exchange of the `m_1` limit with any outer limit and no estimate uniform
in the moving function `z`.

Let `M_d` denote the left side of (3.3).  Applying the remaining outer
limits after (3.2) gives

```text
M_d=r^(-1)M_(d-1)+3(r-1)r^(-1)Q_(d-1),              (3.8)
```

where `Q_(d-1)` is the corresponding iterated limit of `||z||_2^4`.
Formula (3.1), applied in the same innermost-first manner, shows successively
that

```text
Q_(d-1)=||h||_2^4.                                   (3.9)
```

Thus

```text
M_d=r^(-1)M_(d-1)+3(r-1)r^(-1)||h||_2^4,             (3.10)
```

and solving this recursion proves (3.3).  The same iteration of (3.1)
proves (3.5).  Since `||h||_2<=||h||_4`, (3.3) gives (3.4).

Truncate and recenter an arbitrary `h in L4`.  For each fixed `d`, the
finite cell sum is continuous in `L4`; both sides of (3.3) pass to the
limit.  QED.

### Corollary 3.2 (physical joint Wick law through degree four)

For real centered `h_1,...,h_M in L4(mu)`, the vector

```text
(A_[d]h_1,...,A_[d]h_M)                               (3.11)
```

has the same covariance matrix as `(h_1,...,h_M)`, and every joint
fourth cumulant is multiplied by `r^(-d)`.  Consequently all its joint
moments of total degree at most four converge to those of the centered
Gaussian vector with covariance

```text
E G_iG_j=int h_i h_jdmu.                              (3.12)
```

#### Proof

Polarization of (3.5) gives the covariance identity.  Apply (3.3) to every
linear combination `sum_j t_jh_j`.  Subtracting three times the square of
its variance and comparing coefficients in the polynomial in `t` shows

```text
kappa_4(A_[d]h_(j_1),...,A_[d]h_(j_4))
 =r^(-d)kappa_4(h_(j_1),...,h_(j_4)).                 (3.13)
```

The analogous one-row expansion gives multiplication of third cumulants
by `r^(-1/2)` at one scale; the same commutation argument gives
`r^(-d/2)` at depth `d`.  Means are zero.  The moment-cumulant formula now
gives the assertion.  QED.

At the endpoint `r=5`, four distinct row labels still form a proper
subfamily, so (3.2), (3.13), and the conclusion remain valid without any
extra term.  The first arities at which an all-label contribution can enter
a fourth moment are `r=3,4`, exactly as in R-418.

---

## 4. The actual common-word statistic

Let

```text
Y=X^s,       nu=mu^s,       S=T^(times s).            (4.1)
```

Regrouping the coordinates of `Y^r` as `(X^r)^s` shows that the graph
joining of `S` along the row `(p_i(m))` converges to

```text
Lambda=lambda^(tensor s).                            (4.2)
```

Every proper marginal of `Lambda` is product: in each of the `s` factors,
the corresponding proper marginal of `lambda` is product.  Moreover, the
ordered same-row hierarchy of `(Y,nu,S)` is exactly

```text
(eta_d^(tensor s))_(d>=0).                            (4.3)
```

Indeed, at every recursive step,

```text
(Gamma_m^(d,S))_*(eta_d^(tensor s))
 =((Gamma_m^(d,T))_*eta_d)^(tensor s),                (4.4)
```

after regrouping coordinates, and finite tensor powers of probability
measures commute with weak limits.

Under (4.3), the complete-grid average `A_[d]^S y` is precisely

```text
B_[d]y=r^(-d/2)sum_(w in[r]^d)J_w^(tensor s)y.        (4.5)
```

Thus Theorem 3.1, applied to `(Y,nu,S,Lambda)`, proves the following
physical identity for every real centered `y in L4(mu^s)`:

```text
||B_[d]y||_4^4
 =3||y||_2^4+r^(-d)(||y||_4^4-3||y||_2^4),           (4.6)

||B_[d]y||_4<=3^(1/4)||y||_4.                        (4.7)
```

No independence assertion about the complete newest-outer face algebras
has been made or used.

---

## 5. The actual independent-word statistic: finite tensors

On `s` independent copies of `eta_d`, define

```text
D_[d]y=(A_[d]^(tensor s))y.                           (5.1)
```

Suppose first that

```text
y=sum_(k=1)^N c_k product_(j=1)^s h_(k,j)(x_j),       (5.2)
```

where all `h_(k,j)` are bounded, real, and centered.  Then

```text
D_[d]y
 =sum_(k=1)^N c_k product_(j=1)^s A_[d]h_(k,j).      (5.3)
```

The `s` role spaces are independent.  Expanding the fourth power of (5.3)
gives, in each role, a joint moment of four members of the finite vector
`(A_[d]h_(k,j))_k`.  Corollary 3.2 therefore gives

```text
int(D_[d]y)^4d eta_d^(tensor s) ->E Z_y^4,            (5.4)
```

where, for independent isonormal Gaussian processes `gamma_j` over
`L2_0(mu)`,

```text
Z_y=<y,gamma_1 tensor ... tensor gamma_s>.            (5.5)
```

This is an ordinary limit as `d->infinity` of exact moments of the already
constructed cluster laws.  The scale variables were treated in their
literal nested order in Theorem 3.1.

---

## 6. Infinite-rank top-sector extension

For `1<=j<=s`, let `E_j` integrate coordinate `j` and put

```text
T_4={y in L4(mu^s):E_jy=0 for every j},
Pi_top=product_(j=1)^s(I-E_j).                        (6.1)
```

The commuting conditional expectations make `Pi_top` a bounded projection
on `L4`, with norm at most `2^s`.  Applying it to bounded measurable
rectangle sums shows that finite sums (5.2) are dense in `T_4` in `L4`.

### Lemma 6.1 (physical conditional one-role bound)

Let `(U,theta)` be any probability space and let `z in L4(mu times theta)`
satisfy

```text
int_X z(x,u)dmu(x)=0                                  (6.2)
```

for almost every `u`.  Apply the actual `A_[d]` only in the `x` variable.
Then

```text
||A_[d]^(x)z||_(L4(eta_d times theta))
 <=3^(1/4)||z||_(L4(mu times theta)).                 (6.3)
```

#### Proof

For almost every fixed `u`, apply (3.3) to the centered slice `z(.,u)`.
Its right side is at most three times `int|z(x,u)|^4dmu(x)`.  Integrate in
`u`.  Approximation handles arbitrary `L4` slices.  QED.

Applying Lemma 6.1 successively in the `s` roles preserves the condition
`E_jy=0` in every not-yet or already treated role.  Hence

```text
||D_[d]y||_4<=3^(s/4)||y||_4                         (6.4)
```

for every `y in T_4`, uniformly in `d`.

There is no hidden measurable-selection issue in this slicing step.  For a
bounded rectangle sum, `A_[d]^(x)z` is a finite measurable sum and (6.3)
follows by pointwise application of (3.3) and Tonelli.  Bounded rectangle
sums are dense in `L4(mu times theta)`; (6.3) itself makes their images
Cauchy, giving the unique measurable extension.  The top projection has
the explicit bound

```text
||Pi_top||_(L4->L4)<=2^s,                             (6.4a)
```

so applying it to bounded rectangle approximants gives bounded finite
top-tensor approximants with no depth-dependent constant.

For completeness, the Gaussian chaos extends from finite tensors to the
Hilbert tensor product because repeated Gaussian Wick estimates give

```text
E Z_y^4<=3^s||y||_2^4.                                (6.5)
```

If `y!=0` and `s>=2`, condition on all Gaussian roles except the last.
The conditional law is centered Gaussian with random variance `V`, so

```text
E Z_y^4=3EV^2,       EV=||y||_2^2.                   (6.6)
```

The variance `V` cannot be almost surely constant.  Flattening `y` in one
role gives a nonzero Hilbert--Schmidt operator `L`; conditioning in that
role gives the quadratic Gaussian variable `||L gamma||^2`, whose variance
is

```text
2||L^*L||_(HS)^2>0.                                  (6.7)
```

Therefore

```text
E Z_y^4>3||y||_2^4.                                  (6.8)
```

Choose bounded finite-tensor approximants `y_N->y` in `L4`.  Formula
(5.4), the uniform bound (6.4), and the Gaussian bound (6.5) allow first
`N->infinity` and then `d->infinity`.  Thus:

### Theorem 6.2 (physical Gaussian/chaos gap)

For every nonzero real `y in T_4`,

```text
int(B_[d]y)^4d eta_d^(tensor s) ->3||y||_2^4,

int(D_[d]y)^4d eta_d^(tensor s) ->E Z_y^4
                                      >3||y||_2^4.    (6.9)
```

The theorem applies in particular to every bounded response payload of a
proper-product joining.  Indeed, if

```text
y=C_0f=E_lambda(f(X_0)|X_1,...,X_s)                  (6.10)
```

with bounded centered `f`, then every proper marginal of `lambda` being
product implies

```text
E(y|X_j, j!=k)=0                                     (6.11)
```

for every `k`, and conditional Jensen gives `y in L-infinity`.

---

## 7. Consequences and the remaining boundary

Theorem 6.2 restores the literal physical input to the Jensen comparison:
for all sufficiently large `d`, no state-preserving positive unital map
`P_d` can satisfy

```text
P_d(B_[d]y)=D_[d]y,                                  (7.1)
```

because such a map is an `L4` contraction by conditional Jensen, whereas
the fourth moment on the right of (7.1) is eventually strictly larger.

This is a no-go theorem, not the construction of (7.1).  The actual
cochannel recursion transports the response in the common-word sector:

```text
C_dA_[d]f=B_[d]C_0f.                                 (7.2)
```

The unresolved bridge is still a positive, state-preserving operation
which would independently rematch the remote word labels without
attenuating the nonzero response.  Hilbert partial isometries, convex
coordinate permutation, and selector-free Markov circuits considered in
R-405/R-426/R-434 do not yet provide that bridge.

What has changed is the orientation ledger.  One no longer needs to prove
that the newest-outer complete faces are proper-product blocks in order to
obtain the common Gaussian fourth law.  The uniform complete-grid average
can be evaluated through the certified innermost row at every finite depth,
because the averaging polynomials commute before any limit is taken.

---

## 8. Quantifier, sign, and adversarial audit

1. **Literal nested order.**  In (3.6)--(3.8), the innermost scale is sent
   to its limit first, exactly as in the physical hierarchy.  No two weak
   limits are interchanged.
2. **No moving-test uniformity.**  All outer indices are fixed when (3.2)
   is invoked.  The test `z` may depend arbitrarily on those fixed indices;
   qualitative convergence of the base row joining suffices.
3. **Restricted symmetry only.**  Formula (2.5) concerns the complete
   uniform grid sum.  It does not make `eta_2` axis exchangeable and does
   not identify arbitrary complete outer-face moments.
4. **Arity.**  The hypothesis `r>=5` is used exactly to ensure that every
   set of at most four distinct row labels is a proper family.  No claim of
   the same exact fourth recursion is made at arity three or four.
5. **Signed rows.**  The proof uses only addition of integer powers,
   commutativity `T^aT^b=T^(a+b)`, and the given joining convergence.
   Negative times are handled by invertibility and require no reordering.
6. **Zero normalization.**  Subtracting `p_0(m)` from every row time is a
   common translation and leaves all invariant correlations unchanged.
7. **Infinite rank.**  Finite tensors are only a dense proof class.
   Lemma 6.1 supplies a depth-uniform `L4` estimate, so (6.9) holds for the
   full `L4` Hoeffding top sector and in particular for every bounded
   response.
8. **Ordinary depth limit.**  The limit `d->infinity` in (6.9) is an
   ordinary numerical limit given by the explicit factor `r^(-d)` and
   finite-dimensional fourth-moment convergence.  Ultrafilters select the
   fixed finite-depth cluster laws only; no ultrafilter limit replaces the
   asserted depth convergence.
9. **No conclusion by pairwise independence.**  The proof never infers a
   fourth law from outer word-sector orthogonality.  It returns every
   fourth calculation to the original proper-product base row before
   taking the innermost limit.

### 8.1 Hard and noisy parity tests

On `{+1,-1}^r`, both the hard parity law

```text
X_0X_1...X_(r-1)=1                                   (8.1)
```

with uniform mass on its solutions and the noisy parity law

```text
P(X=x)=2^(-r)(1+rho product_i x_i),       |rho|<=1,   (8.2)
```

have product proper marginals.  Their top `r`-fold moment can be nonzero,
but for `r>=5` it cannot occur in the expansion of a fourth power.  Direct
enumeration therefore gives (3.2) for every scalar test of one coordinate,
at `rho=1`, `rho=0`, and every soft value in between.  The iteration in
Theorem 3.1 does not harden or discard this top interaction; it simply
shows that the uniform normalized sum has the stated fourth law despite
it.  This is the intended stress against accidentally assuming the full
row product law.

### 8.2 Non-axis-exchangeable ordered laws

For the literal finite two-scale grid law `kappa_(m,n)`, let `tau` transpose
the two grid axes.  Integer addition gives only the covariance

```text
tau_*kappa_(m,n)=kappa_(n,m),                         (8.3)
```

not invariance of either law.  Consequently an ordered cluster may satisfy

```text
eta_2!=tau_*eta_2                                    (8.4)
```

whenever the two nested limits fail to commute on some marked test.  The
complete-grid fourth test `G=(r^(-1)sum_(a,i)y_(a,i))^4` satisfies
`G o tau=G`; hence (8.3) forces its two ordered cluster values to agree
even in the non-axis-exchangeable case.  A marked cell array with
`c!=c^transpose` is sent instead to the distinct test in (2.7), so the
argument supplies no equality for it.  This stress separates precisely
the theorem proved here from the false promotion of the whole hierarchy
to an axis-exchangeable or outer-proper-block law.

**Status.**  Completed exact transpose/commutation repair of the physical
common and independent fourth laws for `r>=5`, including arbitrary bounded
top-sector payloads.  The state-preserving positive common-to-independent
alignment remains unproved.
