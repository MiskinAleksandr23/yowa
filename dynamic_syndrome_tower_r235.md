# R-235: the dynamic syndrome tower and the conditional-iid star invariant

## 0. Outcome

Fix a least failed order `r>=3`, put `s=r-1`, normalize the marked row by

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,
```

and let its off-diagonal joinings converge to a nonproduct joining
`lambda` every proper marginal of which is product.  Reusing the same row
in ordered graph limits gives the R-109 hierarchy `eta_d`.

There is an exact dynamic consequence which is stronger than the static
proper-slab, parity, and cube identities and which is especially transparent
in syndrome language.

Disintegrate the row joining with role `a` as anchor:

```text
lambda^[a](dx,dy)=mu(dx) kappa_x^[a](dy),
y in X^([r]\{a}).                                      (0.1)
```

Then, in every depth-`d` ordered sum grid, the `d` axis arms through a
single cell are conditionally independent given that cell.  If the center
has role vector `c=(c_1,...,c_d)`, their exact joint law is

```text
mu(dx) product_(q=1)^d kappa_x^[c_q](dy^q).            (0.2)
```

In particular, through the all-zero cell the arms are conditionally iid
with law `kappa_x^[0]`.  Unlike the full cube law, this star projection is
independent of the order in which the scale limits are taken.  The proof is
not a Fubini theorem: it is an induction which at each step uses ordinary
convergence of one graph joining against a test that is fixed after all
earlier scales have been fixed.

Consequently, for every bounded `psi` on `X^s`, with

```text
g(x)=int psi(y)dkappa_x^[0](y),                        (0.3)
```

the empirical arm decoder satisfies the exact estimate

```text
||N^(-1)sum_(q<=N)psi(Y^q)-g(X)||_2^2
 =N^(-1)int Var_(kappa_x^[0])(psi)dmu(x)
 <=N^(-1)||psi||_2^2.                                 (0.4)
```

If `lambda` is nonproduct, one may choose a bounded full-coalition tensor
`psi=product_(i=1)^s f_i`, with every `f_i` centered, for which `g` is a
nonzero fixed function on `X`.  For every `N`, (0.4) can be realized to
arbitrarily small error by one honest finite collection of orbit powers,
with all `sN+1` physical times pairwise far apart.  Choosing the requested
accuracy after `N` gives physical decoders converging strongly to `g` at
the rate permitted by (0.4).

This is a genuine all-depth origin invariant.  It immediately rejects the
soft tensor/Frobenius tower: for a binary line coefficient `rho`, its two
arm syndromes have moment `rho^(2-2/r)`, while (0.2) requires `rho^2` when
the cell alphabet itself is binary.  The hard tensor tower passes (0.2),
as does the exposed-hard-coordinate entropic tower of R-220; in both cases
the infinite arms recover the already present deterministic hard factor.

The invariant does not yet lower the mixing order.  Each decoder in (0.4)
uses a growing full-role coalition.  Translating it by a new marked row
moves its center to a different cell, and (0.2) then predicts precisely the
decorrelation required by twofold mixing.  There is no fixed escaping
translation which aligns a positive proportion of the arms.  The remote
face maps also fail to define maps on the zero-face inverse limit: their two
possible extensions differ by an explicit cross-operator defect.  Thus the
hard response tail is a mixing factor of the central cell, not an invariant
or compact factor.

The note also records the complete operator and time-addition ledger.  The
finite-field cyclic models fail either the star identity already at depth
two (soft case) or mixing (hard case).  Rare-reset models approximate any
fixed finite chart, but in each fixed positive-reset system every genuine
separated asymptotic row is product; retaining the chart while depth grows
changes the system and sends the reset rate to zero.  They therefore do not
satisfy the one-fixed-system, one-fixed-sequence dynamic recursion.

---

## 1. Setup and rerooted kernels

After a common translation and a subsequence, write

```text
Phi_m(x)=(T^(p_i(m))x)_(i in [r]),
(Phi_m)_*mu -> lambda.                                  (1.1)
```

Minimality of `r` gives

```text
(pi_J)_*lambda=mu^J             for every proper J subset [r]. (1.2)
```

For `a in [r]`, put

```text
q_i^[a](m)=p_i(m)-p_a(m),
Phi_m^[a](x)=(T^(q_i^[a](m))x)_(i in [r]).             (1.3)
```

Invariance of `mu` shows that `(Phi_m^[a])_*mu` is exactly the coordinate
rerooting of `(Phi_m)_*mu`, not merely asymptotically so.  Its limit is
denoted `lambda^[a]`, with coordinate `a` placed first.  Since all spaces
are standard, choose a regular conditional probability as in (0.1).
Diagonal invariance of `lambda` gives the equivariance formula

```text
kappa_(Tx)^[a]=(T^(times s))_*kappa_x^[a]              (1.4)
```

for almost every `x`, after the usual common conull modification.

Every proper role marginal of `kappa_x^[a]` is the corresponding product
measure.  Indeed, if `J proper [r]\{a}`, then the `(a union J)` marginal
of `lambda` is product, and disintegration gives

```text
(pi_J)_*kappa_x^[a]=mu^J                 for mu-a.e. x. (1.5)
```

The full kernel cannot be essentially constant when `lambda` is
nonproduct.  If `kappa_x^[a]=mu^s` almost everywhere for even one `a`,
then (0.1) is `mu^(s+1)`.  Thus every anchor orientation has a nonconstant
full-coalition response.

Define the response map and its factor by

```text
D_a(x)=kappa_x^[a] in Prob(X^s),
R_a(nu)=(T^(times s))_*nu,
mathcal R_a=sigma(D_a).                                (1.6)
```

Equation (1.4) says that `D_a:(X,T)->(Prob(X^s),R_a)` is a factor map.
It is nontrivial in the failed case, and it is mixing because it is a
factor of the mixing transformation `T`.  This last point is important:
recovering `D_a(x)` from remote arms does not by itself create an invariant
selector.

---

## 2. Ordered sum grids and the exact star theorem

For distinct scale variables `m_1,...,m_d`, the literal sum grid is

```text
G_d(m_1,...,m_d)(x)_alpha
 =T^(sum_(q=1)^d p_(alpha_q)(m_q))x,
alpha in [r]^d.                                        (2.1)
```

The integer sum in (2.1) is commutative.  If axes and their scale
variables are permuted together, the finite array is merely relabelled.
The corresponding nested weak limits need not be equal, because the order
of the weak limits is part of their definition.

Fix one ordering of the scales and let `eta_d` be the resulting nested
limit.  Equivalently, starting with `eta_0=mu`, put

```text
Omega_d=X^([r]^d),
S_d=T^(times [r]^d),
Gamma_m^(d)(z)=(S_d^(p_i(m))z)_(i in [r]),
eta_(d+1)=lim_m (Gamma_m^(d))_*eta_d.                  (2.2)
```

The limit may be read along one fixed nonprincipal ultrafilter or along
successively chosen ordinary subsequences on a countable determining
algebra.  No conclusion below depends on the notation used to select the
cluster point.

For a center word `c=(c_1,...,c_d)`, let

```text
X_c=G_d(c),
Y^(q,c)=(G_d(c_1,...,c_(q-1),i,c_(q+1),...,c_d))_(i!=c_q).
                                                               (2.3)
```

Thus `Y^(q,c)` is the complete arm through the center in axis `q`, with
the center itself deleted.

### Theorem 2.1 (conditional-iid star law)

For every `d`, every center word `c`, and every order of the nested scale
limits, the projection of the limiting grid to the center and its `d`
arms has law

```text
mu(dx) product_(q=1)^d kappa_x^[c_q](dy^q).            (2.4)
```

In particular, if `c=0^d`, the arms are iid conditional on the central
cell, with common kernel `kappa_x^[0]`.  The star projection is invariant
under permutations of its axes together with the corresponding anchor
roles, even though the complete ordered cube generally is not.

#### Proof

At every finite tuple of scales, translate the entire grid by

```text
-sum_q p_(c_q)(m_q).                                   (2.5)
```

Invariance of `mu` changes neither its law nor any correlation.  The
center is now the source point `x`, and the `q`-th arm becomes

```text
(T^(q_i^[c_q](m_q))x)_(i!=c_q).                       (2.6)
```

It remains to prove a general repeated-graph lemma.  Suppose

```text
Law(x,P_m x)->mu(dx)kappa_x(dy)                        (2.7)
```

for measurable graph maps `P_m`.  Then, for every fixed `N`, every nested
limit of

```text
Law(x,P_(m_1)x,...,P_(m_N)x)                           (2.8)
```

is `mu(dx)kappa_x^tensor N`.

For `N=1` this is (2.7).  Fix all but the first scale in a chosen limiting
order.  Every bounded test involving those frozen graph values is now one
fixed bounded function of `x`.  Applying (2.7) to the remaining graph
value replaces it by one conditional integral against `kappa_x`.  That
integral is again a fixed measurable function of `x` for the next limit.
Repeating the argument gives

```text
int h(x) product_(j=1)^N [int psi_j(y)dkappa_x(y)]dmu(x) (2.9)
```

for rectangular tests.  A monotone-class argument gives (2.8) for the
whole product sigma-algebra.  The value (2.9) is symmetric in the graph
labels, so the result is the same for every nested order.

Apply this argument with the possibly different rerooted graph sequences
in (2.6).  At the step belonging to axis `q`, use the kernel
`kappa^[c_q]`.  The result is exactly (2.4).  No two limits have been
exchanged: every chosen order is evaluated separately and happens to give
the same conditional product.  QED.

### 2.1 Why this is stronger than pairwise face information

At depth two, (2.4) says that the two crossing arms are conditionally
independent over their shared **full** cell state.  At depth `d`, it says
mutual, not merely pairwise, conditional independence of all `d` arms.  A
finite observable of the arms remains conditionally independent given the
full central state.  Conditioning only on a finite observable of the
center may mix different kernels and destroy conditional independence; the
distinction is quantified in (6.5) below.

The theorem is local to a star.  It does not say that two complete
coordinate faces are conditionally independent over their intersection.
Nor does it identify row-first and column-first laws of the entire square.
Those assertions involve all `s^2` corner cells and are outside the
repeated-anchor calculation (2.7)--(2.9).

---

## 3. The response tail and a quantitative finite decoder

Fix the all-zero center and abbreviate `kappa_x=kappa_x^[0]`.  For bounded
real `psi in L^2(mu^s)`, put

```text
Kpsi(x)=int psi(y)dkappa_x(y)=g(x).                    (3.1)
```

The remote marginal in (0.1) is `mu^s`, so `K` is a Markov contraction
from `L^2(mu^s)` to `L^2(mu)`.  Under the depth-`N` star law define

```text
A_N=N^(-1)sum_(q=1)^N psi(Y^q).                        (3.2)
```

### Proposition 3.1 (exact empirical hardening)

One has

```text
E(A_N|X)=g(X),
||A_N-g(X)||_2^2
 =1/N [||psi||_(L2(mu^s))^2-||g||_(L2(mu))^2].        (3.3)
```

In particular `A_N->g(X)` in `L^2` at rate at most
`||psi||_2/sqrt(N)`.

#### Proof

Conditional on `X=x`, Theorem 2.1 makes the summands in (3.2) iid with
mean `g(x)`.  Their conditional variance is
`Var_(kappa_x)(psi)/N`.  Integrate it over `x`; the barycenter of
`kappa_x` is `mu^s`.  This gives both formulas in (3.3).  QED.

Let `(psi_l)` be a countable bounded measure-determining family on `X^s`.
Conditional strong laws, simultaneously in `l`, show that the empirical
measures

```text
N^(-1)sum_(q<=N)delta_(Y^q)                           (3.4)
```

recover `kappa_X`.  The permutation-invariant sigma-algebra of the
infinite star is consequently `sigma(kappa_X)`, modulo completion.  This
is the response factor `mathcal R_0` in (1.6).  It is nontrivial but mixing.

### Proposition 3.2 (a nonzero full-coalition tensor)

If `lambda` is nonproduct, there are bounded centered real functions
`f_1,...,f_s` such that, for

```text
psi(y)=product_(i=1)^s f_i(y_i),                       (3.5)
```

the function `g=Kpsi` is centered and nonzero.

#### Proof

The operator `K-Theta`, where `Theta psi=int psi dmu^s`, is nonzero because
the disintegration is nonconstant.  By (1.5), it vanishes on every tensor
whose nonconstant coordinate support is a proper subset of `[s]`.
Bounded algebraic tensors are dense in `L^2(mu^s)`.  Expand each coordinate
factor into its mean plus a centered factor.  Every proper-support term is
killed, so one all-coordinate centered tensor has nonzero image.  Its real
or imaginary part gives (3.5).  Since the tensor integral is zero and `K`
preserves integrals, `g` is centered.  QED.

### Proposition 3.3 (honest separated physical decoders)

For every sequence `N->infinity`, one can choose finite scale lists

```text
m_(N,1),...,m_(N,N)                                    (3.6)
```

such that all times

```text
0,  p_i(m_(N,q))            (1<=i<=s,1<=q<=N)         (3.7)
```

are pairwise distinct with minimum gap tending to infinity, and the fixed
functions on the original system

```text
B_N(x)=1/N sum_(q=1)^N
 psi((T^(p_i(m_(N,q)))x)_(i=1)^s)                     (3.8)
```

satisfy

```text
||B_N-g||_2 ->0.                                      (3.9)
```

More precisely, the scales can be chosen so that the square of the error
in (3.9) is at most the right side of (3.3) plus any prescribed
`epsilon_N->0`.

#### Proof

For fixed `N`, Theorem 2.1 gives the desired star law as a nested ordinary
limit.  Include the bounded test `|A_N-g(X)|^2` in a finite determining
list, approximating it first by rectangular tests if necessary.  Choose
the scale variables successively in the licensed nesting order so that
its integral differs from (3.3) by at most `epsilon_N`.

At every choice there are only finitely many previously selected integer
times.  For `i>0`, `|p_i(m)|->infinity`, and the pairwise differences in
one row also escape.  The new scale may therefore be chosen still farther
out so that all of its remote times avoid the old finite set by an
arbitrarily prescribed gap.  Impose gap `N` at the `N`-th construction.
This proves (3.7)--(3.9).  Signed and interlaced rows cause no change,
because only absolute differences are used.  QED.

Proposition 3.3 is stronger than an unspecified infinite-replica decoder:
it gives one fixed nonzero target function and a rate-free finite empirical
scheme.  Its arity is `sN`, however, and its support changes with `N`.

---

## 4. Complete dynamic and operator ledger

This section lists the exact identities retained from one fixed source.
They fall into distinct categories; merging two categories is the source
of several false rigidity arguments.

### 4.1 Finite time-addition identities

For every finite tuple of scales, (2.1) is one array of literal powers of
`T`.  Thus:

1. all coordinate time maps commute;
2. permuting axes and their scale variables together merely relabels the
   array;
3. fixing role `0` deletes that summand exactly;
4. rerooting one row at role `a` is a common translation by
   `-p_a(m)`;
5. for a sign array, contractions in two axes commute pointwise, because
   both orders multiply the same cells.

For a square, row-first and column-first presentations are therefore equal
at each finite `(m,n)`.  Opposite iterated weak limits of that bounded
double array need not agree.  The star theorem is a special projection for
which each order can be calculated by disintegration and does agree.

### 4.2 Recursive graph origin and faces

The defining identity is

```text
int product_(i<r)F_i(z_i)deta_(d+1)
 =lim_m int product_(i<r)F_i(S_d^(p_i(m))z)deta_d(z). (4.1)
```

Every `eta_d` is `S_d`-invariant.  Every axis line has law `lambda`, every
coordinate face has the induced lower-depth ordered law, and every proper
family of slabs in the distinguished innermost direction is the product
of the corresponding lower-depth laws.  For a different nested order, the
distinguished product direction changes with the order.

Let

```text
J_(d,a):L^2(eta_(d-1))->L^2(eta_d)                    (4.2)
```

be pullback from newest outer face `a`.  These are isometries and intertwine
the diagonal actions.  Normalizing the marked row at any role proves every
outer-face version of the identities below; it does not exchange two scale
limits.

### 4.3 Forward and adjoint response channels

Regard `eta_(d+1)` as a joining of its `r` innermost slabs.  Distinguish one
slab as target and let

```text
C_d:L^2_0(eta_d)->L^2_0(eta_d)^(tensor s)              (4.3)
```

be its conditional-expectation cochannel; put `A_d=C_d^*`.  Constants may
be adjoined to read the same formulas as Markov-operator statements.  For
every outer face and every target-role orientation,

```text
C_d J_(d,a)=J_(d,a)^(tensor s) C_(d-1),               (4.4)
A_d J_(d,a)^(tensor s)=J_(d,a) A_(d-1).               (4.5)
```

Equation (4.5) is a genuine reducing/adjoint statement; it is stronger than
merely taking the adjoint compression of (4.4).  Iterating gives, for every
composite face word `w`,

```text
C_(k+L)K_w=(K_w)^(tensor s)C_k,
A_(k+L)(K_w)^(tensor s)=K_w A_k.                      (4.6)
```

The conditional-iid star theorem is the probability-kernel form of the
same repeated-anchor provenance, applied simultaneously to arbitrarily
many axes.  In particular, (4.5) at depth two gives the pairwise crossing-
arm conditional independence which is only the first case of (2.4).

### 4.4 Cross-face weak limits and every tree Gram identity

On `H_k=L^2_0(eta_k)`, write `U_k=U_(S_k)` and

```text
R_(ab)^[k]
 =J_(k+1,a)^*J_(k+1,b)
 =WOT-lim_m U_k^(p_b(m)-p_a(m)).                      (4.7)
```

Then

```text
R_(aa)^[k]=I,
(R_(ab)^[k])^*=R_(ba)^[k],
(R_(ab)^[k])_(a,b) is a positive block matrix.        (4.8)
```

All `R_(ab)^[k]` lie in the abelian von Neumann algebra `W^*(U_k)`, so
they are commuting normal contractions.  Consecutive graph levels give

```text
R_(ab)^[k+1]J_(k+1,c)=J_(k+1,c)R_(ab)^[k],            (4.9)
J_(k+1,c)^*R_(ab)^[k+1]=R_(ab)^[k]J_(k+1,c)^*.        (4.10)
```

If `K_w:H_k->H_(k+L)` is the composite face isometry for
`w=(w_1,...,w_L)`, then the complete word Gram formula is

```text
K_u^*K_v=product_(t=1)^L R_(u_t v_t)^[k].             (4.11)
```

The response channels transport this whole commuting monoid:

```text
C_k R_(ab)^[k]=(R_(ab)^[k])^(tensor s)C_k,
A_k(R_(ab)^[k])^(tensor s)=R_(ab)^[k]A_k.             (4.12)
```

The identities also hold for products of the cross operators.

At finite stage,

```text
(p_b-p_a)(m)+(p_c-p_b)(m)=(p_c-p_a)(m).              (4.13)
```

It does **not** follow that

```text
R_(ab)R_(bc)=R_(ac).                                  (4.14)
```

The left side is an ordered two-scale limit, and the right side is the
same-index diagonal limit.  The exact surviving residual is

```text
R_(ac)-R_(ab)R_(bc)
 =J_a^*(I-J_bJ_b^*)J_c.                               (4.15)
```

Thus (4.1)--(4.13), including every adjoint orientation, do not supply a
same-scale cocycle or an idempotent cross operator.

---

## 5. The inverse-limit syndrome and the face-coherence defect

Because the newest role-zero face is literally the preceding level, the
maps `pi_0:Omega_(d+1)->Omega_d` form a projective system.  Let

```text
(Omega_infty,eta_infty,S_infty)                       (5.1)
```

be its inverse limit.  The central cell is one fixed copy of `(X,mu,T)`.
The arms through it form the conditionally iid sequence in Theorem 2.1,
and their empirical tail is exactly the response factor `D_0(X)`.

This supplies a real syndrome tail, but not remote face maps on (5.1).
The failure can be measured without choosing point representatives.  Let
`iota_k:H_k->H_infty` be the zero-face inductive embedding.  A tentative
remote isometry would have to satisfy

```text
V_a iota_k h=iota_(k+1)J_(k+1,a)h.                   (5.2)
```

Represent the same vector `iota_k h` one level later by
`J_(k+1,0)h`.  The two prescriptions for (5.2) are the face words

```text
J_(k+2,a)J_(k+1,0)h,
J_(k+2,0)J_(k+1,a)h.                                 (5.3)
```

By (4.11), their squared distance is

```text
2 <h,[I-R_(0a)^[k]R_(a0)^[k]]h>.                     (5.4)
```

For `k=0` and `a!=0`, twofold mixing gives
`R_(0a)^[0]=0`; hence (5.4) is `2||h||^2`.  The two extensions are
maximally different already on the base centered space.  They agree only
on the unitary common-data sector of the relevant cross operator.

Equation (5.4) is the cohomological obstruction to treating all remote
faces as commuting maps of the inverse limit.  The finite cells commute,
but the two paths in (5.3) represent opposite ordered limits.  A syndrome
recovered from infinitely many arms therefore cannot be transported around
a square by fixed inverse-limit maps.

### 5.1 Exact overlap ledger for two bouquets

The most favorable overlap occurs for two centers which differ in one
coordinate.  It still does not turn the decoder into a two-point witness.

At finite scales put

```text
tau(c)=sum_(q=1)^d p_(c_q)(m_q),
L_q(c)=tau(c)-p_(c_q)(m_q)+{p_i(m_q):i in [r]}.       (5.5)
```

Thus `L_q(c)` is the complete physical line through `c` in axis `q`.  If
`c,c'` differ only in coordinate `q`, then

```text
L_q(c)=L_q(c'),
h:=tau(c')-tau(c)=p_(c'_q)(m_q)-p_(c_q)(m_q).         (5.6)
```

Without translating either bouquet, this is the only common complete line.
At the address level the two open bouquets have only `r-2` common cells.
More generally, two Hamming-grid open neighborhoods have intersection

```text
r-2,  if dist(c,c')=1;
2,    if dist(c,c')=2;
0,    if dist(c,c')>2.                                (5.7)
```

Dominance selection of the physical scales makes the address-to-time map
injective, so it creates no additional overlaps.  The unshifted common
fraction is therefore `O(1/d)` at the cell level and one line among `d` at
the arm level.

After translating the first bouquet by the center gap `h`, the picture is
the opposite.  For every `t!=q`,

```text
h+L_t(c)=L_t(c'),                                     (5.8)
```

because `c_t=c'_t`.  Hence `d-1` arms align exactly.  If

```text
M_c=d^(-1)sum_(t=1)^d psi_t(c)                        (5.9)
```

is the equal-weight empirical star statistic, with the same oriented arm
test on matching roles, then at the finite physical stage

```text
||U_T^h M_c-M_(c')||_infinity<=2||psi||_infinity/d.   (5.10)
```

This apparently large overlap is tautological from the viewpoint of the
decoded factor.  The center also moves by `h`.  If all entries of `c` are
one role `a` and only `c'_q=b`, Theorem 2.1 and (3.3) give

```text
M_c       -> g^[a](X_c),
M_(c')    -> [(d-1)g^[a]+g^[b]](X_(c'))/d,
X_(c')=T^hX_c.                                        (5.11)
```

Thus (5.10) converges to the identity
`U_T^h g^[a](X_c)=g^[a](X_(c'))`; it does not compare `g` with its distant
translate at one fixed center.  Without the translation, the empirical
covariance has only one potentially shared arm term among `d^2` terms.

For homogeneous signs and the arm product, the common-line term is even
more explicit.  If the two centers occupy roles `a` and `b` on that line,

```text
[product_(i!=a)f(X_i)] [product_(i!=b)f(X_i)]
 =f(X_a)f(X_b).                                       (5.12)
```

The large common part cancels, leaving an ordinary two-point correlation
at the escaping center gap, which tends to zero by mixing.  Other arm tests
may retain a full `r`-coordinate line moment, but their coefficient in the
two empirical averages is only `1/d^2`.

The same conclusion holds for weighted empirical decoders through a
constant-role center, so that all arms have the same kernel.  If
`M=sum_t w_t psi(Y^t)`, `sum_t w_t=1`, then conditional independence gives

```text
E(|M-g(X)|^2|X)=Var_(kappa_X)(psi) sum_t |w_t|^2.     (5.13)
```

Unless `psi(Y)=g(X)` already gives deterministic common data, hardening
forces `sum|w_t|^2->0` and hence every individual line weight to zero.
Putting positive weight on the one unshifted common line prevents the
decoder error from vanishing.  Translating first aligns many lines but also
aligns the centers, as in (5.11).

Three or more rerooted centers add no holonomy.  For a cycle
`c^0,...,c^L=c^0`, the center gaps telescope exactly:

```text
sum_(j<L)[tau(c^(j+1))-tau(c^j)]=0.                  (5.14)
```

Composing the analogues of (5.10) therefore returns the same translated
central function.  Large individual gaps such as `N,N,-2N` are compatible
with mixing; the zero total shift makes the cycle identity a tautology.

### 5.2 Alternating rerooted kernels

There is a parallel operator audit.  On the one-line joining let
`A_a=sigma(X_a)` and `B_a=sigma(X_i:i!=a)`.  The round-trip operator on
`L^2(A_a)` is

```text
P_a h=E(E(h|B_a)|A_a)=K_a K_a^*h.                    (5.15)
```

It is a positive self-adjoint Markov contraction commuting with `T`.  The
von Neumann alternating-projection theorem gives

```text
P_a^n -> E(.|A_a intersection B_a)       strongly.    (5.16)
```

Thus a nondecaying infinite round trip detects exactly deterministic
common data between one coordinate and the full complementary coalition.
In the binary noisy-parity channel, on the centered sign,

```text
P_a e=rho^2e,                                         (5.17)
```

so every fixed cycle is nonzero while repeated cycles decay when
`|rho|<1`.  A fixed nonzero value of `K_i^*K_j`, or any other finite
alternating composition, therefore does not imply a norm-one factor or a
two-point obstruction.

Compositions involving different roots live naturally as products of
conditional-expectation projections in `L^2(lambda)`.  Their fixed space is
the intersection of the corresponding sigma-algebras.  Proper-coordinate
independence kills intersections made only from proper individual
coalitions, but it does not kill a top-secret intersection
`A_a intersection B_a`.  Such a sector is precisely deterministic common
data; it still need not furnish Latin divisions, and transporting it
between graph stages meets the face-coherence defect (5.4).  Hence the
three-kernel cycle supplies no extra bounded-away-from-zero invariant in
the genuinely soft sector.

There is no contradiction with the quantitative decoder in Section 3.
For the physical `B_N` in (3.8) and any escaping integers `q_N`, strong
convergence gives

```text
<B_N,U_T^(q_N)B_N> ->0                                (5.18)
```

whenever the same subsequence is used and `g` is centered: replace both
copies by `g` and apply twofold mixing.  A new sum-grid axis translates the
entire decoder to a star centered at another cell.  The line law makes the
two center functions independent, so the dynamic hierarchy predicts (5.18)
rather than opposing it.  Commutativity only aligns the sparse
synchronized paths in (5.3), for which (5.4) records the failed limit
exchange.

---

## 6. Binary syndrome audit

Suppose the cell alphabet is a fair sign and one line has law

```text
P_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i).                        (6.1)
```

With role zero as center, put

```text
P_q=product_(i=1)^(r-1) X_i^(q)                       (6.2)
```

for the syndrome of arm `q`.  The conditional kernel in (6.1) gives

```text
E(P_q|X)=rho X.                                       (6.3)
```

Theorem 2.1 therefore forces, for distinct axes,

```text
E(P_qP_l)=rho^2.                                      (6.4)
```

For a general full-state system and a sign observable `f`, the analogous
conditional response `g(X)` may contain information beyond `f(X)`.  Then

```text
E(P_qP_l)=||g||_2^2>=|<f,g>|^2=rho^2,                 (6.5)
```

with equality exactly when the response is the scalar `rho f`.  Thus one
must not impose (6.4) after a non-sufficient factor map.

### 6.1 Soft tensor/Frobenius failure

In the soft tensor code, write the line coefficient as `rho` and the iid
site-noise mean as `b=rho^(1/r)`.  Two axis lines through a cell have full
syndromes `R=X P_q` and `C=X P_l`.  The common cell cancels in `RC`, leaving
`2r-2` independent site noises.  Hence

```text
E(P_qP_l)=E(RC)=b^(2r-2)=rho^(2-2/r).                 (6.6)
```

For `0<rho<1`, (6.6) differs from (6.4).  This is the first exact
infinite-tower clause missed by the soft Frobenius realization, and it is
already visible at depth two.  It is the same crossed-moment leakage as the
first full R-151 cochannel failure.

At `rho=1`, the Haar tensor code satisfies (6.4) and every arm determines
the hard parity of its center.  The exact finite-field cyclic realization
then has a compact periodic factor and is not mixing.  It is not a model of
the hypotheses in Section 1.

### 6.2 The exposed-hard-coordinate tower

R-220's all-depth state is `(K_v,Z_v)`, with `K` Haar on
`W^tensor d` and the `Z_v` exposed iid noise.  Given the central state, the
hard parts of different arms are independent subject to their common
center and their exposed noises are independent.  Thus (2.4) holds.  The
empirical tail recovers the hard coordinate `K` and no contradiction
results from the remaining fresh `Z` coordinate.

This model shows why the star theorem alone cannot prove endpoint
rigidity.  It identifies a deterministic factor when one is already
present.  It does not prove that every soft kernel has such a finite-level
factor, nor that an inverse-limit response tail has a nonzero projection to
a proper coalition.

---

## 7. Finite cyclic charts and rare resets

The finite-field construction realizes every prescribed finite static
sum grid by powers of one finite cyclic generator.  There are two cases.

1. With soft hidden site noise, its grid law is the tensor law audited in
   (6.6), so it fails the dynamic conditional-iid star identity and the
   full response reduction at the first square.
2. At the hard endpoint it passes the star and response identities, but
   the field multiplier is a finite compact factor.  Its separated integer
   representatives are separated only in `Z`; modulo the finite period
   their graph powers retain the same compact correlations.  The generator
   is not mixing.

The rare-reset replacement uses a fixed positive reset probability
`epsilon`.  Coupling to the deterministic orbit on an interval of diameter
`M` has error at most `epsilon M`.  This proves an excellent finite-chart
approximation when `epsilon M` is small.  But for that one fixed Markov
shift, every sequence whose pairwise time differences tends to infinity
eventually crosses many independent reset opportunities.  The genuine
off-diagonal limit is product, so its `eta_1` has `kappa_x=mu^s` and its
entire dynamic tower is product.

Choosing `epsilon_D M_D->0` while `D->infinity` retains the requested
finite charts only by changing the transformation and degrading its mixing
modulus.  In an ultraproduct the chart powers become infinite
hyperintegers; on the separable standard-time factor they are not standard
integer powers.  Thus the exact failed quantifier is

```text
one fixed T, one infinite separated row p(m), and
eta_(d+1)=off-diagonal-cluster_p(eta_d) for every d.   (7.1)
```

No finite-depth identity distinguishes the rare-reset approximation from
the desired chart uniformly in `D`.  The star identity distinguishes the
soft tensor chart already at depth two; the hard chart is separated only
by the fixed-system mixing clause in (7.1).

---

## 8. Diagonal-selection and convergence audit

1. The star law (2.4) evaluates each nested order separately.  It never
   infers joint-net convergence or equality of complete ordered cube laws.
   A same-index diagonal may still have a different limit.
2. Proposition 3.3 chooses `N` first, then a finite list of scale indices,
   and finally the approximation tolerance.  It does not assert a uniform
   mixing rate or one infinite physical grid at a fixed stage.
3. The central time occurs once.  All `sN` remote times in (3.7), including
   times from different rows, are chosen pairwise separated.  Absolute
   differences handle negative times.
4. The empirical decoder converges strongly to one fixed function `g`, but
   its number of role occurrences and its physical support grow.  Replacing
   it by `g` inside a bounded product is legitimate by telescoping and
   interpolation; claiming that a moving sum-grid translation aligns its
   support is not.
5. The WOT products in (4.11) are independent-scale ordered limits.  The
   same-index equality (4.13) does not pass to (4.14).
6. The inverse-limit defect (5.4) is an exact norm identity.  Calling the
   two face words equal would be precisely the forbidden exchange of their
   outer limits.
7. A finite observable factor can enlarge the conditional response when
   conditioning is returned to the full central state.  Formula (6.4) is
   used only when the cell alphabet itself is the binary factor; (6.5) is
   the correct general statement.
8. The rare-reset systems are individually mixing of all orders.  They are
   used only to approximate finite charts, never as a counterexample or as
   a source of a nonproduct asymptotic row.

---

## 9. Exact frontier

The strongest new lemma is Theorem 2.1 and its quantitative consequence
Proposition 3.3.  A true dynamic hierarchy contains infinitely many
conditionally iid full-role observations of the response kernel of every
cell, and a nonproduct row therefore yields a nonzero fixed central
function with an explicit finite empirical decoder.

This closes the possibility that the only difference between dynamic and
static towers is an unspecified tail.  The tail and its finite
approximants are explicit.  What remains is geometric: every observation
uses all `r-1` remote roles, different centers carry mixing copies of the
response factor, and no one escaping translation aligns a positive portion
of two empirical stars.  The word-Gram defect (5.4) prevents promoting the
remote faces to commuting maps of the zero-face inverse limit.

A continuation of this route would need one further identity that couples
two different centers while preserving a nonvanishing fraction of the
conditional-iid arms, or a theorem forcing the response factor recovered
by (3.4) to contain a deterministic Latin/compact quotient visible at a
fixed finite level.  The conditional-iid star, all channel adjoints, all
cross-operator tree products, and finite time-addition commutativity do not
by themselves provide either conclusion.
