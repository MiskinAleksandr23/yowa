# R675 — sparse entropy stability and the moving-reader diagonal

**Status:** completed theorem/no-go report (2026-07-16 UTC).  The sparse
relative-entropy lemma and the conditional-reader estimate are proved.  The
diagonal needed to apply them to the unrestricted soft family is not proved,
and no order descent or solution of the original conjecture is claimed.

## 0. Outcome

Let `W=(W_n)_(n in Z)` be a stationary finite-alphabet process, let `pi` be
its one-site law, and measure entropy and relative entropy in bits.  Put

```text
epsilon=H(pi)-h(W)>=0.                                      (0.1)
```

The proposed sparse estimate is true, needs no separation hypothesis, and
has a slightly sharper constant.  For every nonempty finite `A subset Z`,

```text
D_2(Law(W_A) || pi^A) <= (|A|-1) epsilon <= |A| epsilon.    (0.2)
```

The first coordinate costs no total correlation because its law is already
`pi`.  Equality in the first inequality is attained on every consecutive
block by a stationary first-order Markov chain, so `|A|-1` cannot be
improved universally.

Now specialize to signs, write `b=E W_0`, and let `H` be any fixed bounded
reader measurable from the whole path of `W`.  For a finite cylinder `F`
and a cylinder approximation `G=g(W_F)`, `|g|<=1`, define

```text
eta_F(G)=E|H-G|,
beta_(F,A)(G)=|E_(pi^F)[g(Z_F) chi_(A intersect F)(Z)]|<=1. (0.3)
```

Then, for every arbitrary signed time set `A subset Z`,

```text
|E[H chi_A(W)]|
 <= eta_F(G)
    +beta_(F,A)(G)|b|^(|A\F|)
    +sqrt(2 ln(2) (|A union F|-1)_+ epsilon).                (0.4)
```

The right side may be minimized over all finite `F` and all such `G`, and
the resulting bound may be truncated at one.  Conditional expectations
`G=E(H|W_F)` converge to `H` in `L2` along an exhausting cylinder sequence,
so (0.4) contains R672's iid fixed-reader lemma when `epsilon=0`.  Unlike
R592 Proposition 7.2, its entropy term depends on cardinality, not span.

Applied to R672's fixed-remainder identity, (0.4) gives an exact sufficient
diagonal.  If

```text
P_m=P_j A_(j,m)+R_(j,m),
c_m=E[H_(j,R_(j,m)) chi_(A_(j,m))(W^j)],             (0.5)
```

then a contradiction to `c_m->rho!=0`, `|rho|<1`, would follow from indices
`j_l<m_l`, finite sets `F_l`, and cylinder functions
`G_l=g_l(W^(j_l)_(F_l))`, `|g_l|<=1`, for which

```text
eta_l=E|H_(j_l,R_(j_l,m_l))-G_l| ->0,
|A_(j_l,m_l)\F_l| ->infinity,
(|A_(j_l,m_l) union F_l|-1) epsilon_(j_l) ->0.        (0.6)
```

Here polynomials in (0.5) are identified with their supports.  A convenient
stronger version of the last two conditions is

```text
|A_(j_l,m_l)|-|F_l| ->infinity,
(|A_(j_l,m_l)|+|F_l|)epsilon_(j_l) ->0.               (0.7)
```

Nothing currently available forces this diagonal.  In fact, once R672 has
proved the strict pointwise slacks `epsilon_j>0`, any hypothetical bad family
can be thinned hierarchically so that every later Euclidean quotient obeys

```text
wt(A_(j,m)) epsilon_j >= epsilon_j^(-1),               (0.8)
```

the opposite of the needed estimate.  Same-row binomial certificates do not
control these cross-row quotients, and R592's multi-filter identity supplies
only one entropy stream.  Moving readers have an independent, rate-free
cylinder-complexity obstruction.  Thus (0.2)--(0.4) sharpen the exact
stability frontier but do not close it.

---

## 1. Arbitrary finite sets cost cardinality, not span

For a stationary finite-alphabet process the entropy rate has the standard
one-sided conditional form

```text
h(W)=H(W_0 | W_(-1),W_(-2),...).                      (1.1)
```

This identity does not require ergodicity.

### Theorem 1.1 (sharp sparse total-correlation bound)

Let `A={a_1<...<a_k}` be any nonempty finite subset of `Z`.  Then

```text
H(W_A)>=H(pi)+(k-1)h(W),                              (1.2)
D_2(Law(W_A)||pi^A)<= (k-1)[H(pi)-h(W)].              (1.3)
```

There is no interval, span, density, or separation hypothesis.

#### Proof

The chain rule and monotonicity of conditional entropy give

```text
H(W_A)
 =H(W_(a_1))+sum_(i=2)^k H(W_(a_i)|W_(a_1),...,W_(a_(i-1)))
 >=H(pi)+sum_(i=2)^k H(W_(a_i)|W_t:t<a_i)
 =H(pi)+(k-1)h(W).                                    (1.4)
```

The middle inequality conditions each later coordinate on the entire past,
which can only reduce entropy.  Stationarity and (1.1) identify every last
term with `h(W)`.  Since every marginal on `A` is `pi`,

```text
D_2(Law(W_A)||pi^A)=kH(pi)-H(W_A),                    (1.5)
```

and (1.3) follows.  QED.

### Sharpness

Take any stationary first-order Markov chain with one-site law `pi` and
entropy rate `h`.  On `A={0,1,...,k-1}` the Markov chain rule is exact:

```text
H(W_A)=H(pi)+(k-1)h,
D_2(Law(W_A)||pi^A)=(k-1)epsilon.                     (1.6)
```

Thus even primitive, exponentially mixing chains attain (1.3).  Sparse
holes often make the actual divergence much smaller, but entropy rate alone
cannot replace `k-1` by a lower universal coefficient.

For signs with mean `b`, Pinsker applied to (1.3) immediately gives

```text
|E chi_A(W)-b^|A||
 <=sqrt(2 ln(2) (|A|-1)epsilon),                      (1.7)
```

with the right side optionally truncated at two.  The factor `ln(2)` is the
conversion from bit relative entropy to natural relative entropy in
Pinsker.  With natural-log entropy it is absent.

## 2. The fixed conditional-reader estimate

We first state the analytic estimate without Laurent notation.

### Theorem 2.1 (sparse stability against a cylinder-approximated reader)

Let `W` be a stationary sign process with one-site mean `b` and deficit
`epsilon` from (0.1).  Let `H` be `sigma(W)`-measurable with `|H|<=1`.
For arbitrary finite `A,F subset Z` and any function

```text
G=g(W_F),                 g:{-1,+1}^F ->[-1,1],       (2.1)
```

the estimate (0.4) holds.  Equivalently,

```text
|E[H chi_A(W)]|
 <= min(1, inf_(F,g) {
       E|H-g(W_F)|
       +|E_(pi^F)[g(Z_F)chi_(A intersect F)(Z)]|
          |b|^(|A\F|)
       +sqrt(2 ln(2)(|A union F|-1)_+ epsilon) }).    (2.2)
```

#### Proof

Put `B=A union F` and let `nu_B=Law(W_B)`.  Theorem 1.1 gives

```text
D_2(nu_B||pi^B)<= (|B|-1)_+ epsilon.                  (2.3)
```

The function `g(W_F)chi_A(W)` is bounded by one.  Therefore Pinsker gives

```text
|E_nu[g(W_F)chi_A(W)]-E_(pi^B)[g(Z_F)chi_A(Z)]|
 <=sqrt(2 ln(2)(|B|-1)_+epsilon).                     (2.4)
```

Under `pi^B`, the coordinates in `A\F` are independent of the cylinder and
of one another, so the second expectation factors exactly as

```text
E_(pi^B)[g(Z_F)chi_A(Z)]
 =b^(|A\F|) E_(pi^F)[g(Z_F)chi_(A intersect F)(Z)].  (2.5)
```

Finally, replacing `H` by `G` costs at most `E|H-G|`, because a character
has modulus one.  Equations (2.4)--(2.5) prove (0.4) and then (2.2).  QED.

If `H_F=E(H|W_F)`, choose an arbitrary bounded version on cylinder atoms of
zero `Law(W_F)`-mass.  Then

```text
E|H-H_F|<=||H-H_F||_2,
beta_(F,A)(H_F)<=||H_F||_(L2(pi^F))<=1.               (2.6)
```

The last norm bound uses the chosen pointwise version `|H_F|<=1`.  As `F`
increases through any finite exhaustion of `Z`, martingale convergence makes
the first term tend to zero.  There is no rate uniform in a moving `H`.

The cases suppressed by absolute-value notation are harmless.  For `b=0`,
the product term is exactly zero whenever `A\F` is nonempty; no `0^0`
convention is used.  Negative `b` changes only the sign in (2.5).  At
`|b|=1` there is no attenuation, as expected.

### Corollary 2.2 (R672 fixed-remainder form)

Fix a nonmonomial `P in F_2[u]`, `P(0)=1`, of degree `D`, put

```text
W=Phi_P X,
B_W=sigma(W_t:t in Z),
H_R=E(chi_R(X)|B_W),        deg(R)<D.                 (2.7)
```

For every Laurent polynomial `A` (identified with its finite support),

```text
E chi_(PA+R)(X)=E[H_R chi_A(W)].                      (2.8)
```

Consequently (0.4) and (2.2) apply verbatim with `H=H_R`.  The support of
`A`, the cylinder `F`, and the original times may contain arbitrary negative
integers.  No factorization of dependent expectations occurs.

## 3. What the estimate would need from the bad family

Work after the homogeneous sign reduction of R141/R143, as in R672.  For
one fixed `r>=3`, translate each row by a Laurent monomial and write

```text
P_j in F_2[u],       P_j(0)=1,       wt(P_j)=r,
sep(P_j)->infinity,
c_j=E chi_(P_j)(X)->rho,             0<|rho|<1.        (3.1)
```

Let

```text
W^j=Phi_(P_j)X,
b_j=c_j,
epsilon_j=H_2((1+b_j)/2)-h(X).                        (3.2)
```

Every nonzero one-dimensional cellular filter is finite-to-one and
preserves entropy rate, so `h(W^j)=h(X)`.  R672 proves that persistence of
the later family excludes equality at every fixed row:

```text
epsilon_j>0                    for every fixed j.     (3.3)
```

On the other hand,

```text
epsilon_j -> epsilon_infinity
 =H_2((1+rho)/2)-h(X)>=0.                              (3.4)
```

Thus the new sparse estimate can only have a chance in the limiting-
saturation branch `epsilon_infinity=0`.  If `epsilon_infinity>0`, any
quotient weight tending to infinity makes `wt(A)epsilon_j` diverge rather
than vanish.

For `j<m`, divide

```text
P_m=P_j A_(j,m)+R_(j,m),       deg(R_(j,m))<D_j=deg(P_j). (3.5)
```

The exact reader identity and Theorem 2.1 give, for every cylinder
`G=g(W^j_F)`,

```text
|c_m|
 <= E|H_(j,R_(j,m))-G|
    +beta_(j,m,F)(G)|b_j|^(|supp(A_(j,m))\F|)
    +sqrt(2 ln(2)(|supp(A_(j,m)) union F|-1)_+ epsilon_j),
                                                               (3.6)
```

where `0<=beta<=1`.  Therefore (0.6) is a literal sufficient condition.
Since `b_j->rho` with `|rho|<1`, the middle term vanishes whenever
`|supp(A_(j,m))\F|->infinity`.  In coarse cardinality language, the required
window is

```text
reader approximation eta_(j,m,F) ->0,
reader size |F|=o(1/epsilon_j),
quotient weight wt(A_(j,m))=o(1/epsilon_j),
unread quotient sites |supp(A_(j,m))\F|->infinity.    (3.7)
```

For one fixed `j` with `epsilon_j=0`, choose a cylinder for its fixed reader
first and then send `m->infinity`; this is precisely R672 and gives an
ordinary limit after the finite-remainder subsequence argument.  When `j`
moves, both the reader and its cylinder approximation move, and (3.7) is a
new diagonal requirement.

One sequence satisfying every clause of (3.7) would already contradict the assumed
ordinary limit `c_m->rho!=0`.  To prove decay for an arbitrary coefficient
sequence without first passing to a nonzero limiting subsequence, one would
need the same extraction from every subsequence.  No ultrafilter or iterated
limit is being substituted for either statement.

## 4. Why no known datum forces the diagonal

### 4.1 The original family can be thinned in the wrong direction

R672's fixed-remainder separation lemma says, for every division (3.5),

```text
sep(P_m)<=(wt(A_(j,m))+1)D_j,
wt(A_(j,m))>=sep(P_m)/D_j-1.                          (4.1)
```

This is a lower bound, whereas (3.7) needs an upper window.

Assume the limiting-saturation branch, so (3.3) holds and
`epsilon_j->0`.  Starting with any hypothetical bad family, recursively
thin it as follows.  After retaining rows `P_(n_1),...,P_(n_l)`, choose the
next row so far out that

```text
sep(P_(n_(l+1)))
 >= max_(i<=l) D_(n_i)(epsilon_(n_i)^(-2)+1).         (4.2)
```

This is possible because the row separation tends to infinity.  For every
earlier retained row and every later retained row, (4.1)--(4.2) give

```text
wt(A_(n_i,n_l))>=epsilon_(n_i)^(-2),
wt(A_(n_i,n_l))epsilon_(n_i)>=epsilon_(n_i)^(-1).     (4.3)
```

The thinning preserves fixed arity, coefficient convergence, stationarity,
and all signed-row hypotheses.  Hence those hypotheses alone cannot force
`wt(A)epsilon_j->0`; a purported universal proof would have to survive this
subfamily.  This is a quantifier obstruction, not a construction of the
conjectural bad process.

### 4.2 Same-row binomial certificates do not control cross quotients

For every `r>=2`, put

```text
g_r(v)=1+v+...+v^(r-1),
P_N(u)=g_r(u^N).                                      (4.4)
```

Then `wt(P_N)=r`, `sep(P_N)=N`, and the same-row certificate has weight two:

```text
(1+u^N)P_N=1+u^(rN).                                 (4.5)
```

But division of a much later `P_M` by `P_N` has

```text
wt(A_(N,M))>=M/((r-1)N)-1.                            (4.6)
```

Choosing `M/N` hierarchically large makes the cross quotient jump past any
prescribed `1/epsilon_N` window while the physical certificate weight in
(4.5) remains two.  Thus no inequality relating the two weights is
available.

In one fixed hypothetical mixing process, (4.5) and R671's union bound rule
out an eventual coefficient magnitude greater than `1/2` for this
particular arithmetic-progression family.  At magnitudes at most `1/2` it
does not contradict persistence, and for general shapes the same-row
certificate weight may diverge.  In neither case does it manufacture the
cross-reader diagonal (3.7).

### 4.3 Multi-filter entropy is still one stream

R592 proves for every nonempty finite catalogue that

```text
h(Phi_(P_1)X,...,Phi_(P_M)X)=h(X).                    (4.7)
```

The quotient code has a finite-radius Bezout inverse and all nonempty
subcatalogues carry the same entropy rate.  Applying Theorem 1.1 separately
to one syndrome stream is legal and sharp, but (4.7) gives neither an
additive family of deficits nor an upper bound on Euclidean quotient weight.
Charging the catalogue against independent product streams would again
count deterministic code codimension as probabilistic entropy.  The sparse
lemma does not alter R592's one-stream audit.

### 4.4 Entropy deficit does not control a moving reader's cylinder size

There is also an obstruction independent of polynomial overshoot.  Let
`Z_n` be iid fair signs and let `V_n` be an independent stationary fair
binary Markov chain which flips with probability `theta in (0,1)`.  The
four-symbol process

```text
W_n=(Z_n,V_n)                                         (4.8)
```

is primitive Markov and has

```text
H(W_0)=2,
h(W)=1+H_2(theta),
epsilon=1-H_2(theta).                                 (4.9)
```

For any finite `B subset Z`, take the moving reader

```text
H_B=product_(t in B) Z_t.                             (4.10)
```

If a cylinder `F` omits even one time in `B`, the missing fair `Z_t` makes

```text
E(H_B|W_F)=0,
inf_(g(W_F)) E|H_B-g(W_F)|=1.                         (4.11)
```

Choose `|B|=ceil(epsilon^(-2))`.  Every cylinder with approximation error
less than one must contain `B`, and hence

```text
|F|epsilon>=epsilon^(-1).                             (4.12)
```

This is an actual primitive finite-alphabet stress showing that entropy
deficit alone supplies no uniform cylinder modulus for moving readers.  It
is not asserted that (4.10) is a Laurent remainder reader of one fixed
binary source; proving such extra rigidity would itself be the missing
provenance theorem.

### 4.5 A literal binary derivative reader with vanishing slack

There is a sharper stress in the actual conditional-reader language.  Let
`Z_t` be iid fair signs.  Define the balanced Boolean function `f` by the
following values in lexicographic order on `{-1,+1}^3`:

```text
(1,1,-1,1,-1,-1,-1,1).                               (4.13)
```

Put, first at unit scale,

```text
F_t=f(Z_t,Z_(t+1),Z_(t+2)).                           (4.14)
```

Direct enumeration gives

```text
E F_0=0,
E F_0F_1=1/4,
E F_0F_2=-1/4,
E F_0F_1F_2=1/4.                                     (4.15)
```

Let `B_t` be iid signs of mean `theta`, independent of `Z`, and set

```text
X_t=B_tF_t.                                           (4.16)
```

The process `X` is fair and two-dependent, hence mixing through every
order.  For the derivative filter `P=1+u`,

```text
W_t=X_tX_(t+1),
E W_0=theta^2/4,
E X_0X_1X_2=theta^3/4.                                (4.17)
```

For `theta!=0`, the remainder reader for `R=1` is exact and nonlocal:

```text
H_1(W)=E(X_0|sigma(W))=X_0             almost surely. (4.18)
```

Here is a direct proof.  From the derivative path define

```text
Y_0=1,
Y_n=product_(k=0)^(n-1) W_k=X_0X_n.                  (4.19)
```

By the ergodic theorem and (4.17),

```text
(1/N)sum_(n<N)Y_nY_(n+1)Y_(n+2)
 ->X_0 theta^3/4.                                    (4.20)
```

Thus the sign of the limit, corrected by the known sign of `theta`, recovers
`X_0` measurably from `W`.  Equivalently, the laws of `X` and its global
flip have opposite odd triple statistics and are mutually singular ergodic
lifts of the same derivative law.

The syndrome slack nevertheless tends to zero.  The map from `(B,Z)` to an
`N`-block of `X` is deterministic, and at `theta=0` that block is exactly
fair iid.  Data processing against the `theta=0` source gives

```text
N-H(X_[0,N))
 <=N[1-H_2((1+theta)/2)].                             (4.21)
```

Hence

```text
h(X)>=H_2((1+theta)/2).                               (4.22)
```

The derivative map has a two-point kernel and preserves entropy rate, so

```text
0<epsilon_theta
 =H_2((1+theta^2/4)/2)-h(W)
 <=H_2((1+theta^2/4)/2)-H_2((1+theta)/2)
 ->0.                                                 (4.23)
```

Strict positivity for `theta!=0` also has a direct two-coordinate witness:

```text
E W_0W_1=E X_0X_2=-theta^2/4,
(E W_0)(E W_1)=theta^4/16.
```

Thus `W` is not iid and
`h(W)<=H(W_0,W_1)/2<H(W_0)`.  Equivalently, the fixed-filter canonicality
lemma of R092 would reach the same conclusion: equality would make the
derivative iid, force every off-ideal coefficient
`E[X_0 chi_A(W)]` to vanish, and contradict density of finite characters
and the norm-one reader (4.18).

At `theta=0`, `X` is iid fair and the global derivative orientation is fair
and independent of every finite `W`-cylinder.  Finite-dimensional laws vary
continuously in `theta`.  Therefore, for every one fixed finite `F`,

```text
||E_theta(X_0|W_F)||_2 ->0,
||X_0-E_theta(X_0|W_F)||_2 ->1.                       (4.24)
```

To make the cardinality conclusion uniform over cylinders whose locations
may move with `theta`, use the independent `B` layer.  For every nonzero
Laurent polynomial `q`,

```text
|E chi_q(X)|<=|theta|^wt(q).
```

If `A` is a nonempty derivative character and `P=1+u`, then `PA` is
nonzero of positive even weight and `1+PA` has positive odd weight.  Hence,
uniformly over the positions in `A`,

```text
|E chi_A(W)|<=theta^2,
|E[X_0 chi_A(W)]|<=|theta|.
```

Fourier inversion on any `K`-site cylinder `F` therefore gives, whenever
`(2^K-1)theta^2<=1/2`,

```text
||E(X_0|W_F)||_infinity<=2(2^K-1)|theta|.             (4.24a)
```

Thus the best approximation error tends to one uniformly over all
bounded-cardinality cylinders, not merely for each fixed cylinder.  The
necessary cylinder cardinality diverges, but no rate such as
`|F_theta|epsilon_theta>=c` is claimed.

The construction can be placed at any separation scale `L` by replacing
(4.14) with

```text
F_t=f(Z_t,Z_(t+L),Z_(t+2L)),
P=1+u^L.                                               (4.25)
```

The residue classes modulo `L` are independent copies of the preceding
process.  Now `X` is `2L`-dependent, the derivative has `2^L` orientations,
and the odd empirical statistic on each residue selects the unique physical
orientation.  In particular (4.18) still holds for `X_0`.  This is a
literal binary, all-orders-mixing, arbitrarily separated finite-scale
stress.  The process changes with `(theta,L)` and the filter has weight two;
it is not claimed to realize the full fixed-`r>=3` infinite bad family in
one source.

## 5. Primitive finite-prefix and hierarchical stresses

The arithmetic hierarchy (4.4) also gives a literal finite-prefix mixing
stress.  Fix `r>=2` and retain gaps `N_1,...,N_M` coprime to `r`.  In
`F_2[u]/(g_r(u))` one has `u^r=1`, and multiplication by `N_j` permutes the
residue classes modulo `r`.  Therefore

```text
g_r(u) divides g_r(u^(N_j)),
P_(N_j)=g_r a_j.                                      (5.1)
```

Let

```text
K_M=max_(j<=M) wt(a_j),
b_M=rho^(1/K_M),                 0<rho<1.             (5.2)
```

Use the canonical primitive recurrence in which `Phi_(g_r)X` is iid with
mean `b_M` and the finite cellular fiber is uniform.  R404's exact Fourier
law gives, simultaneously for the whole finite prefix,

```text
E chi_(P_(N_j))(X)=b_M^(wt(a_j))>=rho.                (5.3)
```

The process is centered and mixing of all orders because `|b_M|<1`.  The
gaps may be chosen so that every cross quotient has the overshoot property
(4.3), while every same-row certificate still has weight two by (4.5).
As the finite hierarchy grows, `K_M->infinity`, `b_M->1`, and the mixing
modulus escapes.  Thus every finite stage is compatible with the requested
biases; there is no compact fixed-mixing limit.  This is the primitive
common-gcd stress from R404 in an explicit all-`r` hierarchy.

R592's finite positive Gibbs construction removes even the common-gcd
restriction: any prescribed finite catalogue can be biased in one
finite-range, stationary, mixing law, with the interaction range and mixing
threshold depending on the catalogue.  Neither finite stress is a
counterexample to the original one-fixed-process statement.  Together they
show that a proof of (3.7) cannot be a finite-catalogue entropy or
high-temperature inference.

## 6. Quantifier, sign, arity, and endpoint audit

1. **Arbitrary finite alphabet.**  Theorem 1.1 holds for every stationary
   finite-alphabet process and every finite coordinate set.  Ergodicity,
   mixing, separation, and a one-dimensional cellular origin are unused.

2. **All arities.**  The entropy and reader lemmas do not involve `r`.
   The polynomial stresses work for every `r>=2`.  The application to the
   original least-failed-order problem inherits the `r>=3` homogeneous
   reduction and all orders covered by R141/R143.

3. **Signed times.**  The sets `A` and `F` in Theorems 1.1 and 2.1 are
   arbitrary subsets of `Z`.  Original Laurent rows are translated by one
   monomial before Euclidean division; stationarity preserves their means
   and internal separation.  No reflection or one-sided probabilistic
   assumption is made.

4. **Signed biases.**  Formula (2.5) is exact for negative `b`; (0.4) uses
   `|b|`.  If the original coefficients change sign, pass to a sign-stable
   subsequence.  Binary entropy is symmetric under `b -> -b`.

5. **Zero and hard endpoints.**  At `b=0`, one unread site kills the iid
   cylinder term exactly.  At `|b|=1`, it does not attenuate.  The hard
   endpoint is already excluded in the mixing application by R671/R672's
   binomial phase argument.  The present report concerns `0<|rho|<1`.

6. **Remainders.**  For fixed `j` there are only `2^(D_j)` Euclidean
   remainders, so R672 may freeze one on a subsequence and keep a fixed
   reader.  Along the proposed moving diagonal, `j`, the remainder reader,
   and its cylinder all move; finiteness at each separate `j` supplies no
   uniform modulus.

7. **Ordinary limits.**  Every estimate here is finite-stage.  R672's
   exact-saturation conclusion is an ordinary limit obtained by the usual
   “every subsequence has a fixed-remainder subsubsequence” argument.  In
   the near-saturated branch, (0.6) would give an ordinary contradictory
   subsequence, but its existence is precisely what is missing.  No claim
   is made from an iterated `j`-then-`m` limit.

## 7. Comparison and duplicate audit

### R592 Proposition 7.2

R592 placed a character inside a containing interval of length `L` and used

```text
D_2(Law(W_[0,L))||pi^L)<=L epsilon.                   (7.1)
```

Theorem 1.1 replaces `L` by the number `k` of actually read coordinates and
improves the constant to `k-1`.  For a sparse quotient this removes the
entire span cost.  It does not remove the cardinality cost, and the Markov
sharpness example shows that entropy rate alone cannot do so.

### R672

R672 supplies both indispensable algebraic inputs: the fixed-remainder
quotient bound and the exact conditional-reader identity (2.8).  Its iid
weak-null lemma is (2.2) with `epsilon=0` and a fixed reader.  R675 gives the
sharp near-iid perturbation of that lemma.  The new perturbation still has
the moving quotient/cylinder diagonal (3.7), so R672's stated first gap is
refined rather than closed.

### R404

R404 proves quotient-weight growth for fixed-gcd multiples and the exact
canonical primitive Fourier law.  R672 extends the growth estimate to a
fixed Euclidean remainder; R675 uses both facts in (4.1) and in the finite
stress (5.1)--(5.3).  Growth is the wrong direction for the stability
window unless accompanied by a new no-overshoot upper bound.

### R092 and the registry duplicate

R092, `global_soft_parity_fourier_notes.md`, already says after (6.13) that
the total correlation of any `K` coordinates is at most `K delta_m`, and
uses it to prove local iid convergence for every fixed multiplier.  Thus
the qualitative cardinality observation is not new to the registry.  The
exact theorem here sharpens `K` to `K-1`, proves it for arbitrary
finite-alphabet processes and signed sets, combines it with R672's
conditional reader, and audits the missing moving diagonal explicitly.
It should be recorded as a continuation of the R092/R592/R672 entropy-
saturation branch, not as an independent solution mechanism.

### R564/R671 and multi-filter identities

The binomial certificate controls `Q_mP_m=1+u^(M_m)` and yields R671's
union-bound condition on `wt(Q_m)(1-|c_m|)`.  The conditional reader uses a
different object, the quotient of `P_m` by an earlier `P_j`.  Equations
(4.4)--(4.6) separate the two weights explicitly.  R592's joint syndrome
identity, meanwhile, explains why cataloguing more filters cannot add
entropy deficits to repair this mismatch.

## 8. Exact frontier

The valid advance is the span-free estimate

```text
sparse KL + fixed conditional reader
 -> error controlled by
    reader approximation
    + iid attenuation
    +sqrt((quotient cardinality + cylinder cardinality) epsilon). (8.1)
```

To turn it into a proof one still needs a theorem peculiar to the one fixed
source and the original bad family which forces cylinders and cross
quotients into the common window (3.7), or a reader-independent contraction
which bypasses that window.  Euclidean division supplies only a lower bound;
binomial certificates control another quotient; finite catalogues share one
entropy stream; and arbitrary moving readers have no entropy-controlled
cylinder modulus.

Accordingly, the limiting-saturation branch remains open.  The report does
not assert that the primitive or four-symbol stresses have the full original
one-generator provenance, and it does not infer a counterexample.  It also
does not claim a proof of multiple mixing of all orders.

## 9. Verification artifact

`verify_r675_sparse_entropy.py` checks:

1. (1.3) on arbitrary signed sparse sets in biased stationary Markov chains;
2. equality in (1.3) on consecutive Markov blocks and the cardinality/span
   separation;
3. the full cylinder-reader estimate (0.4), including negative one-site
   mean and the exact iid factorization (2.5);
4. the primitive four-symbol parity-reader complexity stress;
5. the literal binary derivative-reader truth-table moments, finite-block
   entropy bound, algebra underlying orientation reconstruction, and
   fair-endpoint fiber;
6. a hierarchical `r=3` quotient overshoot with weight-two same-row
   certificates; and
7. the common-gcd primitive finite-prefix compiler.

Run

```text
python3 verify_r675_sparse_entropy.py
```

It prints

```text
R675 sparse entropy stability checks: PASS
```
