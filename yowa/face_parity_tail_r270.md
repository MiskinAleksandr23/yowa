# R-270: face-parity Gram tails and the finite-attainment boundary

## 0. Outcome

Fix `r>=3`.  This note isolates a consequence of an all-depth Hamming
hierarchy which is independent of the sparse Walsh completion of R-260.
Let `F` be the full parity of one distinguished `k`-face and let `H_j` be
the full parity of a `(k+1)`-face obtained by adjoining fresh direction
`j`.  Put

```text
b=h_k=E F,                 c=h_(k+1)=E H_j.             (0.1)
```

If the fresh complete-face arms are conditionally iid over the central
`k`-face `Z`, and

```text
Q(Z)=E(H_j|Z),                                                (0.2)
```

then the exact identities are

```text
E(FH_j)=b^(r-1),
E(H_iH_j)=E Q^2                         (i!=j),
E(Q|F)=c+[b^(r-1)-bc](F-b)/(1-b^2).                       (0.3)
```

Consequently, for `delta=b^(r-1)-bc` and `v=Var Q`,

```text
delta^2 <=(1-b^2){v+(1-c^2-v)/N}       for every N,
v >=delta^2/(1-b^2).                                      (0.4)
```

The endpoint interpretations are exact.

* If there is no directing component, namely `Q=c` almost surely, then
  `b=0` or

  ```text
  h_(k+1)=h_k^(r-2).                                      (0.5)
  ```

* Equality in the limiting bound in (0.4) says only that `Q` is the
  two-valued affine function of `F` displayed in (0.3).  Excess variance
  can have overlapping conditional laws given `F`; then the directing
  tail does not even determine `F`.
* A nonconstant `Q` is recovered by the empirical means of countably many
  fresh faces, but this does not make it recoverable from any fixed finite
  number of faces.  A strictly positive Lancaster joining below proves
  this distinction exactly.

There is also a sharp positivity restriction which comes before any
dynamic argument.  The `r` parallel `k`-face parities have law

```text
P(Y=y)=2^(-r){product_i(1+b y_i)+(c-b^r)product_i y_i}.     (0.6)
```

For the no-directing recursion (0.5), a nonzero strict value `|b|<1` is
possible only when

```text
|b|<=1/2,                           r even,
|b|<=alpha_r,                       r odd,                 (0.7)
alpha_r^(r-2)(1+alpha_r)=(1-alpha_r)^(r-1).
```

In particular, for `r=3`, fixed `h_(k+1)=h_k=b` is locally fully
positive exactly for `|b|<1/3` (with nonnegative endpoints at `1/3`).
Thus Bessel orthogonality does not itself kill a small fixed ternary
defect.

For the genuine ordered R-109 hierarchy, (0.2) has an additional exact
origin formula: it is a weak-star limit of full row products of one fixed
face observable under powers of the diagonal system.  That tag is real,
but it does not imply `|Q|=1`, finite attainment, or a product-law
operation.  The empirical decoder uses an unbounded number of fresh axes,
and the integer scales realizing it depend on that number.  No
standardization from this countable decoder to one fixed line is proved
here.  The soft and hard models in Sections 6--8 show precisely which
origin-free promotions are false.

## 1. Universal face-parity law

Let `eta_k` be the law of a binary array on `[r]^k`.  Its full parity is

```text
F_k(x)=product_(u in [r]^k)x_u.                         (1.1)
```

View `eta_(k+1)` as a joining of the `r` complete parallel `k`-slabs.
Assume every proper family of these slabs has the corresponding product
law.  If

```text
Y_a=F_k(slab a),              a in [r],                (1.2)
```

then, writing `b=E Y_a` and `c=E product_a Y_a`,

```text
E product_(a in A)Y_a=b^|A|       for every A proper [r]. (1.3)
```

### Lemma 1.1 (exact biased parity table)

The joint law of `(Y_a)` is (0.6).  It is nonnegative if and only if, with
`Delta=c-b^r`,

```text
-min_(0<=t<=r, t even)(1+b)^(r-t)(1-b)^t
 <=Delta<=
 min_(0<=t<=r, t odd)(1+b)^(r-t)(1-b)^t.              (1.4)
```

It is strictly positive exactly when both inequalities are strict and
`|b|<1`.

#### Proof

Fourier inversion on `{+-1}^r` and (1.3) give

```text
2^(-r)[sum_A b^|A| product_(a in A)y_a
       +(c-b^r)product_a y_a],                         (1.5)
```

which is (0.6).  For a pattern with `t` minus signs, its numerator is

```text
(1+b)^(r-t)(1-b)^t+Delta(-1)^t.                       (1.6)
```

The even and odd inequalities in (1.4) are therefore necessary and
sufficient.  QED.

### Lemma 1.2 (conditional full parity)

Let `H=product_aY_a` and distinguish `Y_0=F`.  For `|b|<1`,

```text
E(H|F=+1)=(c+b^(r-1))/(1+b),
E(H|F=-1)=(c-b^(r-1))/(1-b).                          (1.7)
```

#### Proof

Since `F H=product_(a!=0)Y_a`, proper-slab independence gives
`E(FH)=b^(r-1)`.  Also

```text
E[H 1_(F=f)]=(c+f b^(r-1))/2,
P(F=f)=(1+fb)/2.                                     (1.8)
```

Division proves (1.7).  QED.

This derivation uses only complete-slab product marginals.  It does not
use the sparse moment rule of R-260, axis exchangeability, a graph limit,
or an exchange of nested limits.

## 2. Fresh-face Gram theorem

Now fix a central complete `k`-face with full state `Z` and parity
`F=F_k(Z)`.  Suppose `(H_j)_(j>=1)` are the full parities of fresh
`(k+1)`-faces and are iid conditional on `Z`.  This whole-face hypothesis
must be stated: conditional independence of the cell arms alone does not
automatically imply it.

Put `Q=E(H_j|Z)`.  Conditional independence gives, for every distinct
`j_1,...,j_n`,

```text
E(product_(l=1)^n H_(j_l)|Z)=Q^n.                    (2.1)
```

### Theorem 2.1 (exact Gram and directing formulas)

With `b,c,delta,v` as in Section 0,

```text
E H_j=c,
E(FH_j)=b^(r-1),
E(H_iH_j)=c^2+v                       (i!=j),          (2.2)
E(Q|F)=c+delta(F-b)/(1-b^2),                          (2.3)
```

and (0.4) holds.

Moreover,

```text
||N^(-1)sum_(j<=N)H_j-Q||_2^2
   =N^(-1)E(1-Q^2).                                  (2.4)
```

Thus the empirical mean recovers `Q` in `L^2` and almost surely.

#### Proof

The first and third identities in (2.2) follow from conditioning.  The
second is Lemma 1.2 before division:

```text
E(FH_j)=E product_(a!=0)Y_a=b^(r-1).                 (2.5)
```

Because `Q` is conditioned on the full central face,
`E(Q|F)=E(H_j|F)`.  The two values in (1.7), or solving the two equations

```text
E Q=c,                    E FQ=b^(r-1),               (2.6)
```

give (2.3).

Let `bar H_N=N^(-1)sum_jH_j`.  Then

```text
Cov(F,bar H_N)=delta,
Var(bar H_N)=v+(1-c^2-v)/N.                           (2.7)
```

Cauchy--Schwarz gives (0.4).  Finally, conditional on `Z`, the `H_j` are
iid signs with mean `Q`, so the conditional variance of their average is
`(1-Q^2)/N`.  Integrating proves (2.4).  QED.

### Corollary 2.2 (three distinct regimes)

Assume `|b|<1`.

1. If `Q=c` almost surely, then `delta=0`.  Hence either `b=0` or
   `c=b^(r-2)`.
2. Equality `v=delta^2/(1-b^2)` holds if and only if

   ```text
   Q=c+delta(F-b)/(1-b^2) almost surely.              (2.8)
   ```

   If `delta!=0`, this `Q` determines `F`.
3. If the inequality is strict, (2.3) specifies only the two conditional
   means of `Q`.  It gives no singularity of `Law(Q|F=1)` and
   `Law(Q|F=-1)`; those laws may be equivalent or have overlapping
   support.

The first assertion is the exact Bessel alternative.  When `v=0`, the
centered `H_j` are pairwise orthogonal and (2.7) gives the finite bound

```text
|delta|<=sqrt((1-b^2)(1-c^2)/N)       for every N.    (2.9)
```

The word “no tail” here means `Q` is constant.  The equation `delta=0`
alone does not exclude a directing variable orthogonal to `F`.

## 3. Positivity of the no-tail recursion

Suppose `0<|b|<1` and `c=b^(r-2)`.  Then

```text
Delta=b^(r-2)(1-b^2).                                 (3.1)
```

### Proposition 3.1 (sharp soft interval)

The law (0.6) is nonnegative precisely on the interval in (0.7).  It is
strictly positive when the inequalities there are strict.

#### Proof

First take `b>0`.  Then `Delta>0`, so only the odd-pattern upper bound in
(1.4) can be active.  If `r` is even, its minimum occurs at `t=r-1` and
gives

```text
b^(r-2)(1-b^2)<=(1+b)(1-b)^(r-1),
```

equivalently `b<=1/2`.  If `r` is odd, the minimum occurs at `t=r` and
gives

```text
b^(r-2)(1+b)<=(1-b)^(r-1).                           (3.2)
```

The left-to-right ratio in (3.2) is strictly increasing from zero to
infinity, so it has the unique root `alpha_r` in `(0,1)`.

For `b<0`, when `r` is even the upper bound is minimized at `t=1`; when
`r` is odd `Delta<0` and the lower bound is minimized at `t=0`.  After
putting `q=|b|`, these are exactly the same two inequalities.  QED.

For `r=3`, (3.2) becomes `b(1+b)<=(1-b)^2`, hence `|b|<=1/3`.
At `b=0`, a constant `Q=c` is compatible with every `c in [-1,1]`; the
recurrence cannot be obtained by division.  At `b=+-1`, proper marginals
make all slab parities deterministic and force `c=b^r=b^(r-2)`.  These
are the two zero/endpoint cases omitted by informal cancellation.

### 3.1 A countable local no-tail bouquet

Whenever (0.6) is nonnegative and `c=b^(r-2)`, sample one central sign
`F` of mean `b`.  Conditional on it, sample countably many independent
copies of the remaining `r-1` signs from the conditional law (0.6).
For each arm let `H_j` be the product of its `r` signs.  Formula (1.7)
gives

```text
E(H_j|F)=c.                                           (3.3)
```

Thus the `H_j` are iid of mean `c` and independent of `F`; there is no
directing tail at all.  Iterating this construction with
`b_(k+1)=b_k^(r-2)` gives a projective rooted tree of formal face
parities.  For `r=3` and `|b|<1/3`, all levels have the same fixed `b`.

This is an exact stress for arguments which use only one distinguished
face and its fresh-arm parity kernels.  It is not a Hamming cell field:
it does not identify remote faces shared by two different axis planes and
does not impose the plane circuits or the R-109 graph equation.

## 4. What the literal R-109 origin adds

Let the genuine ordered hierarchy be generated by a normalized row

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| ->infinity,                 (4.1)
```

and put

```text
S_k=T^(times [r]^k),
eta_(k+1)=lim_m Law_eta_k((S_k^(p_i(m))Z)_(i<r)).     (4.2)
```

Let `F_k` be (1.1), regarded as a sign in `L^infinity(eta_k)`.  Then the
central conditional full-face parity is

```text
Q_k=E_eta_(k+1)(product_i F_k(Z_i)|Z_0).              (4.3)
```

### Proposition 4.1 (exact graph-shadow formula)

Along the subsequence or ultralimit defining (4.2),

```text
product_(i<r) F_k o S_k^(p_i(m))  -> Q_k             (4.4)
```

weak-star in `L^infinity(eta_k)`.  If

```text
A_k(g_1 tensor ... tensor g_(r-1))
 =E(product_(i=1)^(r-1)g_i(Z_i)|Z_0),                (4.5)
```

then

```text
Q_k=F_k A_k(F_k^tensor(r-1)).                         (4.6)
```

#### Proof

For every bounded `g` on the central face, (4.2) gives

```text
int g Q_k d eta_k
 =int g(Z_0)product_iF_k(Z_i)d eta_(k+1)
 =lim_m int g(z)product_iF_k(S_k^(p_i(m))z)d eta_k.  (4.7)
```

This is (4.4).  Pulling out the anchored factor `F_k(Z_0)` gives (4.6).
QED.

Formula (4.4) is the additional datum absent from static Hamming models.
It does not, by itself, give any of

```text
|Q_k|=1,
Q_k measurable from one remote coalition,
Q_k measurable from N remote coalitions for one fixed N,
Q_k invariant under S_k.                              (4.8)
```

A weak-star limit of signs may be strictly inside the unit ball.  The
tail law does give finite approximants: by (2.4), `N` fresh faces recover
`Q_k` to error `O(N^(-1/2))`.  In the graph hierarchy, each fixed `N` can
be realized by finitely many nested, pairwise-separated powers.  But `N`
must tend to infinity for exact recovery, and the selected powers and the
finite decoder then move with `N`.  Standardness makes the countable tail
measurable; it does not turn a countably generated sigma-algebra into one
of its finite stages.

If `|Q_k|=1`, a single sign `H_j` equals `Q_k` conditionally almost surely,
and (4.6) gives a genuine deterministic full-line operation.  Proving this
endpoint, or finite attainment of the same factor by a richer arm, is the
missing statement.  It is not a consequence of (0.3)--(0.4).

## 5. A strict finite-attainment countermodel

The following standard Lancaster model is an exact warning against
replacing the missing finite-attainment statement by a tail argument.

Let `(Z,mu)` be a standard probability space, let `psi` be a nonconstant
centered real function with `|psi|<=1`, and take `0<|theta|<1`.  On `Z^r`
put

```text
d lambda/d mu^r=1+theta product_(i<r)psi(z_i).        (5.1)
```

This density lies between `1-|theta|` and `1+|theta|`.  Every proper role
marginal is therefore exactly product.  Conditional on the target `z`, a
remote coalition `Y=(z_1,...,z_(r-1))` has density

```text
1+theta psi(z) product_(i=1)^(r-1)psi(z_i)            (5.2)
```

relative to `mu^(r-1)`.

### Proposition 5.1 (tail recovery with scalar finite MD)

Let `(Y^j)` be conditionally iid remote coalitions given `Z`.  Then their
empirical averages of

```text
Psi(Y)=product_(i=1)^(r-1)psi(z_i)                    (5.3)
```

recover `psi(Z)`, because

```text
E(Psi(Y)|Z)=theta (E psi^2)^(r-1) psi(Z).             (5.4)
```

For every finite `N`, however, the target and `(Y^1,...,Y^N)` have no
nonconstant deterministic common factor.

#### Proof

Equation (5.4) and the conditional strong law give recovery.  For fixed
`N`, the joint density is the product of `N` factors of the form (5.2),
and is strictly positive relative to
`mu tensor (mu^(r-1))^N`.  If a target function equals an output function
almost surely, the same equality holds under that product measure.
Independence then makes both functions constant.  QED.

For `Z={+-1}`, fair `mu`, and `psi(z)=z`, (5.1) is exactly the strict
noisy-parity line

```text
2^(-r)(1+theta product_i z_i).                        (5.5)
```

Thus even the line law in the target problem has countable conditional
replicas which recover the target sign, while every finite replica
channel has scalar multiplicative domain.  The recovery uses the whole
remote coalition; its full-line parity has constant conditional mean, so
it should not be confused with `Q_k` in (0.2).

### 5.1 A nonconstant parity tail which does not reveal the parity

There is also an exact version for the scalar `H_j` tail.  Let
`Z=(F,U)`, where `E F=b`, `U` is uniform on `[-1,1]`, and the two are
independent.  For `0<b<1`, set

```text
psi(F,U)=(F-b+U)/(2+b),
a=E(F psi)=(1-b^2)/(2+b),
theta=1/2.                                            (5.6)
```

Then `E psi=0`, `|psi|<=1`, and (5.1) is equivalent to product measure.
For `H=product_iF_i`,

```text
c=E H=b^r+theta a^r,
Q(F,U)=E(H|F,U)
      =F[b^(r-1)+theta a^(r-1)psi(F,U)].              (5.7)
```

It obeys exactly

```text
E Q=c,                    E FQ=b^(r-1).               (5.8)
```

For all sufficiently small positive `b`, the intervals
`supp Law(Q|F=1)` and `supp Law(Q|F=-1)` overlap.  Indeed, putting
`K=theta a^(r-1)/(2+b)`, they are

```text
[b^(r-1)-Kb, b^(r-1)+K(2-b)],
[-b^(r-1)+Kb, -b^(r-1)+K(2+b)],                      (5.9)
```

and overlap whenever `b^(r-1)<=K(1+b)`, which holds near zero.  Also
`|Q|<1` there.  Conditional iid signs of mean `Q` therefore recover `Q`
from their infinite empirical mean, but neither a finite sign sample nor
the infinite value `Q` determines `F`.

This is a strict soft, proper-product, secret-sharing stress for the full
Gram package.  It is a one-line joining and its conditional-replica
extension, not an all-depth Hamming filling and not an off-diagonal limit
of one mixing `Z`-automorphism.

At the exceptional value `b=0`, an especially transparent finite-state
version takes independent fair signs `(F,U)`,

```text
psi=(F+U)/2,                 theta=1/2.               (5.10)
```

Then `c=2^(-(r+1))` and

```text
Q=2^(-(r+1))(1+FU),                                  (5.11)
```

which is nonconstant but independent of the identity of `F`.  This
exhibits why `b=0` and `delta=0` do not imply absence of a tail.

## 6. Hard tensor model: the lower bound is sharp

Use the all-depth model of R-249.  A cell is `(K,Z)` with `K` a fair bit,
`E Z=a`, and the hard arrays have law Haar on

```text
W^tensor k,             W={u in F_2^[r]:sum_i u_i=0}. (6.1)
```

For the scalar sign `f(K,Z)=(-1)^K Z`, the hard part of the full parity
of every positive-dimensional face is one, because the total-sum
functional vanishes on `W^tensor k`.  Hence

```text
h_k=a^(r^k).                                            (6.2)
```

Writing `b=h_k`, a fresh full face has

```text
c=h_(k+1)=b^r,
Q=b^(r-1)F.                                            (6.3)
```

Consequently

```text
delta=b^(r-1)(1-b^2),
Var Q=b^(2r-2)(1-b^2)
     =delta^2/(1-b^2).                                (6.4)
```

Thus the universal variance bound is sharp.  The empirical parity tail
recovers `F` exactly, but no fixed finite collection of parity signs does
so when `0<|b|<1`.

This is not a strict-soft endpoint.  The full cell exposes `K`, and the
remote hard roles satisfy a deterministic sum relation.  Projecting to
the scalar sign hides that factor and makes every line full support, but
then two cell arms have conditional-independence defect

```text
a^(2r-2)(1-a^2)>0                                    (6.5)
```

as computed in R-249.  The model therefore tests the Gram theorem and
shows sharpness, but fails strict softness or the star after either choice
of observation.

## 7. What is special to the sparse R-260 table

In R-260's finite Walsh table, the full support `[r]^d` is neither missing
a direction nor a primitive incident cross once `d>=2`.  Therefore

```text
h_1=rho,                    h_d=0 for d>=2.            (7.1)
```

This is not a universal identity of star/slab hierarchies.

At depth two, let `F` be the parity of a distinguished row and `H` the
parity of the whole plane.  Directly from the R-260 moments,

```text
E(H|row)=rho^(r-1)(F-rho)/(1-rho^2).                  (7.2)
```

Indeed its pairing with every proper row character is zero, its mean is
zero, and its pairing with the full row character is `rho^(r-1)`; these
characters span the row algebra under the noisy-parity row law.  Thus the
finite sparse table has a strict two-valued response which would recover
the row parity from infinitely many genuine whole-face replicas.

R-260 proves neither a common nonzero positivity radius through all depths
nor conditional iid of complete `k`-face arms; it proves cell-star iid.
Accordingly (7.2) cannot be promoted to an all-depth decoder.  Conversely,
it must not be imported as a universal formula in place of (0.3).

## 8. Quantifier and origin audit

1. The universal statements are Lemmas 1.1--1.2 and Theorem 2.1.  They
   require proper complete-slab marginals and explicitly require
   whole-face conditional replicas for the countable Gram argument.
2. Cell-star conditional independence, projective faces, and symmetry do
   not by themselves supply whole-face conditional iid.  In the dynamic
   hierarchy this is obtained by a separate same-row replica construction.
3. `Q` is fixed at a fixed level `k`; the empirical decoder is not fixed
   at a finite replica number.  Passing `N->infinity` before selecting
   physical scales changes the graph configuration.
4. A nonconstant tail factor always has norm-one indicator functions as
   an abstract sigma-algebra, but these indicators live on the infinite
   replica tail.  Calling them a one-line multiplicative-domain factor is
   exactly the invalid finite-attainment step refuted by Proposition 5.1.
5. The hard tensor model is a genuine all-depth static Hamming hierarchy
   and saturates (0.4), but exposes a hard line factor.  Its scalar soft
   projection loses the star.
6. The Lancaster model is strictly soft and refutes tail-to-finite-factor
   inference, but supplies neither Hamming cycle compatibility nor the
   graph-shadow formula (4.4).
7. Formula (4.4) is the strongest extra consequence of literal R-109
   provenance established here.  A proof that it forces endpoint
   attainment would be a new origin-sensitive theorem; none of the Gram,
   positivity, or static examples proves it.

The exact remaining question for this branch is therefore whether the
one-generator weak-star origin in (4.4), together with all compatible
levels, forbids a strictly soft nonconstant `Q_k` without first passing to
an infinite replica tail.  The present calculation neither assumes nor
proves that assertion.
