# R-539: higher-excess moment induction and the first `r-1`-load endpoint

## 0. Scope and outcome

Fix a marked proper-product physical hierarchy of arity `r>=6`, its literal
ordered complete-grid laws `(eta_d)`, and bounded centered payloads.  Write

```text
W_d=[r]^d,                 N_d=r^d.
```

This report develops the moment induction at

```text
n=2r+e.
```

The main requested strip is `0<=e<=r-4`.  The report also audits the first
adjacent endpoint `e=r-3`, where a role can have load `r-1`.

The conclusions are as follows.

1.  For `0<=e<=r-4`, the complete raw nonterminal address alphabet has
    cardinality `L_(r,e)` given exactly in (1.7).  In the moment-theoretic
    range `r>=6`,

    ```text
    L_(r,e)<r^(n-2)                                      (0.1)
    ```

    fails exactly at

    ```text
    (6,1), (6,2), and (r,r-4) for 7<=r<=13.             (0.2)
    ```

    Thus it holds throughout the requested strip for every `r>=14`.
    Purely combinatorially, at the smaller arities it also fails at
    `(4,0),(5,0),(5,1)`.

2.  The low-load synthesis theorem proposed in R-535 is independently
    valid.  It gives a depth-uniform block norm for every load at most
    `r-2`.  A generating-function Hoeffding argument below proves the
    general Wick-to-distinct-cell remainder `O(N_d^(-1/2))`, using only
    syntheses of strictly smaller load.

3.  With moments through degree `n-1` as induction hypothesis, the R-526
    pair-target proof extends to every no-singleton load of total degree
    `n<=3r-4`.  The early raw-alphabet estimate, late exact-kernel trace
    estimate, repeated-source incidence ledger, singleton/heavy-role
    ledger, and triangular cumulant recursion are all closed without using
    the desired degree.

4.  Consequently all ordinary and polarized physical Gaussian moments
    hold through

    ```text
    3r-4                    for every r>=14.           (0.3)
    ```

    For `7<=r<=13`, the same raw induction gives moments through `3r-5`;
    the last requested layer in (0.2) needs a refined profile automaton.
    At `r=6`, R-520/R-528 already supply the two refinements needed through
    degree fourteen.

5.  The two-axis endpoint theorem proposed in R-537 is also independently
    valid and gives

    ```text
    ||K_(r-1,d)||^2<=d+D_r.                            (0.4)
    ```

    The raw gap at `e=r-3` holds exactly for `r>=16`.  Its polynomial
    synthesis loss is absorbed by the strict exponential gap.  A new
    singleton profile `(r,r-1,1^(r-2))` is handled by the aggregate Bessel
    estimate.  Therefore the strongest window proved here is

    ```text
    all joint Gaussian moments through degree 3r-3,
    for every r>=16.                                  (0.5)
    ```

These are fixed finite moment theorems.  No all-orders, order-descent,
origin-rematching, or multiple-mixing conclusion is inferred.

---

## 1. Exact raw active alphabet

Let `O` be the labelled occurrence set, `|O|=n`, and let one address digit
be a map

```text
alpha:O->[r].                                        (1.1)
```

The R-506 small-fiber lemma, used only after the lower suffix is injective,
has the following exact consequence.

### Proposition 1.1 (complete nonterminal classification)

Suppose `n<=3r-3`.  Apart from one terminal light digit, every digit which
can occur in a nonzero recurrent history is in exactly one of these four
classes.

```text
A: alpha is surjective and every fibre has size at least two;

H: alpha is surjective and one fibre has size at least r;

P: alpha has proper image of size two and both positive fibres
   have size at least r;

C: alpha is constant.                                (1.2)
```

#### Proof

For a surjection whose fibres are all smaller than `r`, a singleton makes
the state terminal: after constant letters are suppressed, every later
nonconstant digit is killed by the small-fiber lemma.  The recurrent
all-small surjections are therefore exactly class `A`.

Every other surjection has a fibre of size at least `r`.  There cannot be
two such fibres, because two heavy fibres and the remaining `r-2` positive
fibres would use at least

```text
2r+(r-2)=3r-2>n.                                    (1.3)
```

This is class `H`.  It is disjoint from `A`: a heavy fibre together with
`r-1` fibres of size at least two again needs at least `3r-2` occurrences.

For a proper-image digit, the row coefficient factors over the used
slabs.  Every positive fibre of size below `r` has zero centered product,
so every used fibre has size at least `r`.  Since `n<3r`, there are at most
two of them.  One used fibre is class `C`, and two are class `P`.  QED.

### 1.1 Exact integer formulas

Put

```text
Onto(k,m)=sum_(j=0)^k (-1)^j binom(k,j)(k-j)^m.      (1.4)
```

This is the number of surjections from an `m`-set to a labelled `k`-set.
Inclusion--exclusion over labelled boxes whose load is zero or one gives

```text
A_(r,n)
 =sum_(j=0)^r (-1)^j binom(r,j)
    sum_(t=0)^j binom(j,t)(n)_t(r-j)^(n-t).          (1.5)
```

Indeed, after choosing `j` boxes constrained to have load at most one,
choose the `t` boxes which receive one point and inject `t` labelled
points into them; every other point has `r-j` choices.

The uniqueness of the heavy fibre and the proper two-image classification
give

```text
H_(r,n)
 =r sum_(h=r)^(n-r+1) binom(n,h) Onto(r-1,n-h),

P_(r,n)
 =binom(r,2) sum_(h=r)^(n-r) binom(n,h),

C_(r,n)=r.                                          (1.6)
```

Thus the exact raw total is

```text
L_(r,e)=A_(r,2r+e)+H_(r,2r+e)
         +P_(r,2r+e)+r.                             (1.7)
```

No transition splitting restriction or axis-line restriction has been
used in (1.7).  Hence this is an exact count of the four raw classes and
an upper bound for every physically admissible recurrent transition row.

### 1.2 Exact threshold audit in the requested strip

Exact integer arithmetic gives the following complete failure table for
`r>=6`, `0<=e<=r-4`.

| `r` | `e` | `L_(r,e)` | `r^(2r+e-2)` |
|---:|---:|---:|---:|
| 6 | 1 | 387078126 | 362797056 |
| 6 | 2 | 5601577416 | 2176782336 |
| 7 | 3 | 9764658412243 | 4747561509943 |
| 8 | 4 | 31678948018631656 | 18014398509481984 |
| 9 | 5 | 173411331472214425017 | 109418989131512359209 |
| 10 | 6 | 1449395174465112702950560 | 1000000000000000000000000 |
| 11 | 7 | 17234128675339277134918749011 | 13109994191499930367061460371 |
| 12 | 8 | 278579534352570438889425826494072 | 237376313799769806328950291431424 |
| 13 | 9 | 5933533173631176823167258244645493773 | 5756130429098929077956071497934208653 |

Every other pair in that strip satisfies the strict inequality.  The
boundary changes between

```text
L_(13,9)=5933533173631176823167258244645493773
        >13^33=5756130429098929077956071497934208653,

L_(14,10)=162615245012532003973670208419576193049574
         <14^36=182225556172186058674940229804729969934336.
                                                               (1.8)
```

At the optional endpoint `e=r-3`, exact arithmetic for `r<30` finds a
strict gap exactly from `r=16` onward.  The first passing value is

```text
L_(16,13)=5865792427011498458676208859812247035722810848567056
          <16^43
          =5986310706507378352962293074805895248510699696029696.
                                                               (1.9)
```

The script `verify_r539_higher_excess.py` reproduces all integers and the
complete exceptional sets.

### 1.3 Analytic proof of the infinite range

The finite audit above is not being extrapolated.  We now prove a uniform
tail estimate for every `r>=30` and every `0<=e<=r-3`; this includes both
the requested strip and the optional endpoint.

Normalize counts by `r^n` and view a map as throwing `n` independent balls
into `r` labelled boxes.  The events defining `A` and `H` are increasing
when another ball is appended.  Hence, for fixed `r` and `n<=3r-3`, their
normalized probabilities are at most their values at

```text
m=3r-3.                                             (1.10)
```

For `A`, the exponential generating function is exact:

```text
A_(r,m)=m![z^m](exp(z)-1-z)^r.                      (1.11)
```

All coefficients are nonnegative.  Taking `z=2` and putting
`g=exp(2)-3<22/5` gives

```text
A_(r,n)/r^(n-2)
 <=B_r:=r^2 m! g^r/(2^m r^m).                      (1.12)
```

The rational inequality `exp(2)<37/5` follows, for example, by summing its
Taylor series through degree twenty and bounding the positive tail by a
geometric series.  At `r=30`, direct integer cross-multiplication gives

```text
r^2(3r-3)!(22/5)^r/[2^(3r-3)r^(3r-3)]<4/5.         (1.13)
```

Moreover

```text
B_(r+1)/B_r
 <(27g/8)(r/(r+1))^(3r-2).                         (1.14)
```

The function on the right decreases for `r>=30`.  Indeed the logarithmic
derivative of `(r/(r+1))^(3r-2)` is negative, using

```text
log(1-x)<=-x-x^2/2.                                 (1.15)
```

At `r=30`, the rational certificate

```text
(27/8)(22/5)(30/31)^88<1                            (1.16)
```

proves that `B_r` decreases.  Thus the `A` contribution is below `4/5`
for every `r>=30`.

For the heavy class, a union bound over the heavy label and the usual
binomial Chernoff inequality, with mean `n/r<3`, give

```text
H_(r,n)/r^(n-2)
 <=r^3 P{Bin(n,1/r)>=r}
 <=r^3(3 exp(1)/r)^r
 <r^3(9/r)^r.                                       (1.17)
```

For the two-image and constant classes,

```text
P_(r,n)/r^(n-2)
 <=(r^4/2)(2/r)^(2r),

C_(r,n)/r^(n-2)<=r^(3-2r).                         (1.18)
```

Each of the three right sides in (1.17)--(1.18) decreases for `r>=30`
and is below `1/100` at `r=30`.  Combining (1.12)--(1.18) gives

```text
L_(r,e)/r^(2r+e-2)<4/5+3/100<1                     (1.19)
```

for every `r>=30` and `e<=r-3`.  Exact arithmetic covers the finite bridge
`16<=r<30`.  This proves, rather than numerically guesses, the infinite
range asserted in (0.1) and (0.5).

---

## 2. Independent synthesis and Hoeffding audit

### 2.1 The R-535 low-load block theorem is valid

Fix `2<=ell<=r-2` and an `ell`-set `F` of persistent cells.  For another
`ell`-set `G`, put `j=|F intersect G|`.  At every shared cell split the
product of its two payloads into scalar and centered parts.  If `E` is the
set of shared cells on which the centered part is chosen, the centered
support is

```text
S_E=(F triangle G) union E,
|S_E|=2(ell-j)+|E|<=2r-4.                           (2.1)
```

Subcritical productness, the exact `r`-cell axis-line theorem, and the
R-528 vanishing range `r<k<=2r-3` show that a nonzero term must satisfy

```text
|S_E|=r,
S_E=L for one coordinate-axis line.                 (2.2)
```

Writing

```text
e_j=r-2ell+2j,             a_j=r-ell+j,             (2.3)
```

one has `|E|=e_j` and `|F intersect L|=a_j>=2`.  Two points determine at
most one axis line, and the nested choice

```text
E subset A=F intersect L subset F                  (2.4)
```

forces

```text
G=(F setminus L) union E union (L setminus F).      (2.5)
```

Thus every Gram row has at most

```text
D_(r,ell)
 =sum_(0<=j<ell, 0<=e_j<=j, 2<=a_j<=ell)
    binom(ell,a_j)binom(a_j,e_j)
 <=3^ell                                             (2.6)
```

off-diagonal blocks.  Each diagonal cell-product map is an isometry and
each surviving cross block is a contraction.  The operator-valued Schur
test therefore gives, for arbitrary polarized payload tensors,

```text
||K_(ell,d)||^2<=1+D_(r,ell)<=1+3^ell.              (2.7)
```

This reconstructs R-535 without assuming its conclusion and confirms that
its norm is independent of depth.

### 2.2 General Wick-to-distinct-cell remainder

Let `1<=k<=r-1`, let `X_u=J_uh` with `h` bounded and centered, and put

```text
S=N^(-1/2)sum_u X_u.
```

Write `W_k(S)` for the degree-`k` Gaussian Wick polynomial with variance
`||h||_2^2`; use the multivariate Wick polynomial in the polarized case.
Let `W_k^[k]` be its term in which the `k` occurrences occupy `k` distinct
cells.

### Lemma 2.1 (uniform cell-Hoeffding remainder)

For fixed bounded payloads,

```text
||W_k(S)-W_k^[k]||_2=O_(r,k,h)(N^(-1/2)),
1<=k<=r-1.                                          (2.8)
```

The same estimate holds in every finite polarization.  At `k=r-1`, the
estimate uses only the depth-uniform syntheses `K_s` with `s<=r-2`; the
polynomial `K_(r-1)` norm is needed only for the leading distinct-cell
term.

#### Proof

Use the exact generating function

```text
exp(tS-sigma^2t^2/2)
 =product_(u in W_d)
   exp(tX_u/sqrt(N)-sigma^2t^2/(2N)).               (2.9)
```

Split each one-cell factor into its scalar mean `m_N(t)` and a centered
factor `Z_u(t)`.  Because `h` is centered and the variance term in (2.9)
is removed,

```text
m_N(t)=1+ coefficientwise O((t/sqrt(N))^3).         (2.10)
```

Every coefficient of degree `a>=1` in `Z_u(t)` is `N^(-a/2)` times a
centered bounded one-cell function in a fixed finite span.

Consider a degree-`k` term choosing centered factors on `s` cells and
nonconstant scalar corrections from `q` further cells.  Summing the scalar
cell choices costs `O(N^q)`; the coefficient `ell_2` norm over the centered
supports costs `O(N^(s/2))`.  Since every scalar correction has degree at
least three and every centered factor degree at least one,

```text
k>=3q+s,
N^(q+s/2-k/2)<=N^(-q/2).                            (2.11)
```

If `q>=1`, this is `O(N^(-1/2))`.  If `q=0`, the unique term with no loss
has `s=k` and takes the linear coefficient at every cell; this is exactly
`W_k^[k]`.  Every other term has `s<=k-1` and costs at most
`N^(-1/2)`.  Apply (2.7) to each centered synthesis `K_s` (and the
one-cell isometry when `s=1`).  For `k=r-1`, every remainder term indeed
has `s<=r-2`.  Only finitely many degree patterns occur.  This proves
(2.8).  Replacing `t` by finitely many polarization variables proves the
multilinear statement.  QED.

The lemma is stronger than a raw term count: it includes the skew linear
terms seen explicitly at cubic and quartic order and explains their
normalization through the absence of scalar degrees one and two in
(2.10).

### 2.3 Independent audit of the `r-1` endpoint

The first omitted synthesis has `ell=r-1`.  The following reconstruction
of R-537 is needed only for the optional layer `e=r-3`.

First, if `V` contains `s<=r-1` distinct centered cells and

```text
J_v^* product_(u in V)J_uf_u !=0,                  (2.12)
```

then either `s=1,V={v}`, or `s=r-1`, `v` is absent from `V`, and
`V union {v}` is one complete axis line.  This follows by testing against
a centered function in `J_vH_0`, using subcritical productness for
`s<=r-2` and the exact `r`-cell axis theorem at `s=r-1`.

Now induct on depth for a nonzero correlation on `2r-2` distinct cells.
If fewer than `r` innermost slabs are occupied, proper-product
factorization either reduces to the preceding depth or kills a slab with
fewer than `r` cells.  If all `r` slabs are occupied, choose a singleton
slab and apply the common-word cochannel identity.  Alternative (2.12)
forces every remote slab load to be one or `r-1`.  The total remote load
is `2r-3`, so exactly one remote slab has load `r-1`.  The singleton cells
form an outer axis line with one point removed, and the heavy slab forms an
inner axis line with the same point removed.  Therefore every nonzero
support of size `2r-2` is

```text
L triangle L'                                       (2.13)
```

for two intersecting axis lines.

In the Gram matrix for `(r-1)`-cell monomials, the old one-axis neighbors
have row degree at most

```text
D_r=sum_(j=0)^(r-2)
  1_(0<=2-r+2j<=j)
  binom(r-1,j+1)binom(j+1,2-r+2j)
 <=3^(r-1).                                         (2.14)
```

The two-axis case can occur only for disjoint supports.  A fixed
`(r-1)`-set which is not a whole punctured arm determines at most one
cross: two of its points determine one arm and a point off that arm fixes
the center and transverse direction.  A punctured arm belongs to exactly
`d-1` crosses, one in each other direction.  The operator-valued Schur
test gives

```text
||K_(r-1,d)||^2<=d+D_r.                             (2.15)
```

This is arbitrary-payload and polarized.  The hard parity hierarchy has
`d` punctured lines through a cell which all synthesize to the same cell
sign, so the order `sqrt(d)` is sharp.  No uniform endpoint norm is being
silently assumed.

---

## 3. The no-singleton critical interactions

Assume inductively that all polarized Gaussian moments through degree
`n-1` are known.  Let

```text
lambda=(lambda_0,...,lambda_(r-1)),
lambda_i>=2,             sum_i lambda_i=n.          (3.1)
```

Writing `lambda_i=2+m_i` gives `sum_i m_i=e`.  Hence

```text
max_i lambda_i<=e+2.                                (3.2)
```

In the requested strip every load is at most `r-2` and (2.7) applies.  At
`e=r-3`, every load is at most `r-1`; if one load equals `r-1`, it consumes
all the excess and every other role is a pair.

Lemma 2.1 and Cauchy--Schwarz reduce the role Wick polynomials to their
fully distinct-cell parts.  The remote `L2` norms needed here use moments
of degrees at most `2r-2<=n-1`, so the desired degree is not assumed.

### 3.1 Pair-target cochannel

There are at least

```text
p>=r-e                                               (3.3)
```

pair roles: every nonpair role consumes at least one unit of excess.  Thus
`p>=4` in the requested strip and `p>=3` at `e=r-3`.

Choose one pair role as target.  If `C_(a,d)` is its physical cochannel,
compress it by the target pair synthesis and all remote role syntheses:

```text
B_(a,d)
 =(tensor_(i!=a)K_(lambda_i,d)^*)
    C_(a,d)K_(2,d).                                 (3.4)
```

For `e<=r-4`, (2.7) gives

```text
||B_(a,d)||<=C_(r,lambda),
||B_(a,d)||_(S_2)^2<=C_(r,lambda) N_d^2.            (3.5)
```

At `e=r-3`, (2.15) changes the right sides only to

```text
||B_(a,d)||<=C_r sqrt(d+1),
||B_(a,d)||_(S_2)^2<=C_r(d+1)N_d^2.                (3.6)
```

There is at most one `K_(r-1)` factor.  Passing from unordered cell sets
to ordered occurrences costs only the fixed factor
`product_i sqrt(lambda_i!)`; it never changes an exponent in `N_d`.

### 3.2 Repeated-source ledger

Fix a completed occurrence-incidence pattern with `v<n` source vertices.
A source is incident at most once with each physical role.  Let `t` be the
number of vertices incident with all `r` roles.

Moments through `n-1`, multilinear uniform boundedness, and
partition-lattice inversion give the canonical-injection estimate for
every order `k<=n-1`:

```text
N_d^(-k/2) sum_(psi:[k] hookrightarrow W_d)
  int product_j J_(psi(j))f_j
```

is uniformly bounded for bounded centered, possibly moving finite-span
payloads.  To see the normalization directly, a partition term with `a`
address blocks and `s_0` singleton blocks satisfies

```text
k>=2a-s_0,
a-(k+s_0)/2<=0.                                    (3.7)
```

The second quantity is exactly its residual power of `N_d` after the
singleton factors are centered.  This proves the injection bound without
using an order-`n` moment.

After centering the line payload at each incidence vertex, only a full
vertex can retain a scalar mean.  If `s<=t` full vertices are scalarized,
the unnormalized incidence sum is

```text
O(N_d^((v+s)/2)).                                   (3.8)
```

For `t=0`, `v<=n-1`.  For `t>=1`, the full vertices consume `tr`
incidences and every other vertex consumes at least one, so

```text
v<=t+n-tr=n-t(r-1),
v+t-n<=-t(r-2)<0.                                  (3.9)
```

After the physical normalization `N_d^(-n/2)`, every repeated-source
pattern is therefore `o(1)`.  Since `n<3r`, at most two full vertices are
possible, but (3.9) already handles every case.  Only the fully disjoint
occurrence sector remains.

### 3.3 Early first separation

Let the innermost `ell-1` suffix have a nontrivial equality partition
`pi`, with

```text
v=|pi|<n.                                           (3.10)
```

Once the next digit makes the suffix injective, Proposition 1.1 applies
to every outer digit.  A terminal all-small singleton digit can occur only
once, so the number of possible outer histories is

```text
O_r((d+1)L_(r,e)^(d-ell)).                          (3.11)
```

The lower suffix has at most `r^(v(ell-1))` assignments and the separator
at most `r^n`.  Cauchy--Schwarz with (3.5), or with (3.6) at the endpoint,
gives

```text
|D_(d,ell,pi)|
 <=P_r(d) exp{-1/2[delta_(r,e)d
                   -(delta_(r,e)+log r)ell]},       (3.12)

delta_(r,e)=log(r^(n-2)/L_(r,e))>0,                (3.13)
```

where `P_r` is a fixed polynomial.  The squared support exponent before
fixed constants is exactly

```text
(d-ell)log L_(r,e)+v ell log r-(n-2)d log r.        (3.14)
```

The power `n-2` is forced by the pair-target domain dimension `O(N_d^2)`.
No false larger Hilbert--Schmidt budget is used.

### 3.4 Late common suffix

Put

```text
q=n-|pi|>=1,
c_a(pi)=# {pi-blocks crossing the pair-target/remote cut}.      (3.15)
```

If `t_pi` is the number of nonsingleton blocks, summing only over the `p`
physical pair roles gives

```text
sum_(a pair)c_a(pi)
 <=sum_(B:|B|>=2)|B|=q+t_pi<=2q.                   (3.16)
```

Since `p>=3`, one target, fixed from `pi` before any digit is summed,
satisfies

```text
c_a(pi)<=floor(2q/p)<=q-1.                          (3.17)
```

In this fixed cut, the normalized equality digit has the exact trace norm

```text
r^(-n/2)r^((|pi|-c_a)/2)r^(c_a)
 =r^(-(q-c_a)/2)<=r^(-1/2).                        (3.18)
```

The unrestricted digit has trace norm one.  The separating digit has
Hilbert--Schmidt norm at most one and rank at most `r^2`, hence trace norm
at most `r`.  On the quotient by `pi`, exactness of the suffix kernel is
Möbius inversion over `|pi|` blocks.  Its Schur norm is at most

```text
sum_rho |mu(hat0,rho)|=|pi|!.                       (3.19)
```

Every crossing equality selector is a common-label rectangle selector of
Schur norm one.  This is precisely the R-516/R-520 chronological mask and
does not realign the target.  Pairing once against the completed cochannel
gives

```text
|D_(d,ell,pi)|<=P_r(d) r |pi|! r^(-(ell-1)/2).      (3.20)
```

The polynomial is constant in the requested strip and at most a fixed
multiple of `sqrt(d+1)` at `e=r-3`.

### 3.5 Exponential closure

Split at `ell=theta d`, where

```text
theta=delta_(r,e)/(delta_(r,e)+2log r),
kappa=delta_(r,e)log r/[2(delta_(r,e)+2log r)]>0.   (3.21)
```

Equations (3.12) and (3.20), summed over the fixed Bell number of suffix
partitions, yield

```text
|D_d^disj|<=P_r(d)exp(-kappa d)->0.                 (3.22)
```

Together with Lemma 2.1 and (3.8)--(3.9), this proves decay of every
no-singleton marked Wick interaction whenever the raw gap is strict.

---

## 4. Singleton profiles and the cumulant step

We now audit the part which cannot be inferred from the no-singleton
cochannel alone.

### 4.1 All-light singleton profiles

After triangularly expanding each within-role raw product in the Gaussian
Wick basis, every lower total degree is controlled by the induction
hypothesis.  Consider the top Wick term.  If every role load is at most
`r-1`, reroot at a singleton role.  The aggregate R-446 Bessel estimate is

```text
|Delta(A_[d]h_b,(P_i)_(i!=b))|
 <=N_d^(-1/2)||C_(b,0)h_b||_2 product_(i!=b)||P_i||_2.          (4.1)
```

Each `P_i` has degree at most `r-1`; its squared norm uses moments through
degree `2r-2<=n-1`.  Thus (4.1) tends to zero without any degree-`n`
input.

### 4.2 A unique heavy role in the requested strip

Suppose one role has load `h>=r`.  It is unique by (1.3), and the remaining
loads sum to at most `2r-4`; in particular there is a singleton role and
every nonheavy nonlinear load is at most `r-2`.

Take the cell-Hoeffding decomposition in each nonheavy nonlinear role and
temporarily reroot at a singleton.  A component on `k>=2` distinct cells
has zero projection onto every common word `J_wH_0`: if `w` is absent the
test uses `k+1<=r-1` cells, and if it is present at least one of the other
centered cells remains.  Hence every such term is exactly zero.  By Lemma
2.1, every surviving one-cell component is a finite sum

```text
gamma_d A_[d]q_d,
gamma_d=O(N_d^(-1/2)),                              (4.2)
```

with uniformly bounded `q_d` in a fixed finite payload span.

All nonheavy roles are now linear.  Reroot at the heavy role and use the
R-442 adjoint identity.  It supplies

```text
beta_d=N_d^((2-r)/2)                                (4.3)
```

and leaves the scalar product of the heavy polynomial with one further
complete-grid average.  In the requested strip `h<=2r-3`; a least even
Hölder exponent at most `2r-2<=n-1` bounds this scalar product uniformly.
Thus every heavy singleton term is `O(beta_d)`, even before the favorable
factors (4.2), and tends to zero.

### 4.3 The new endpoint singleton case

At `n=3r-3`, a nonheavy role may have load `r-1`, so the common-word
projection argument can meet an `r`-cell axis line.  This happens together
with a heavy role only in the single profile

```text
(r,r-1,1,...,1).                                   (4.4)
```

Indeed the two displayed loads and the remaining `r-2` positive loads
already sum to `3r-3`.

Profile (4.4) is handled directly by (4.1), not by claiming that its
`r-1`-cell projection vanishes.  The heavy degree-`r` factor has uniformly
bounded `L2` norm because `2r<=3r-4=n-1`; the degree-`r-1` factor uses
degree `2r-2`.  Every other factor is linear.  Hence (4.1) gives
`O(N_d^(-1/2))`.

For every other endpoint heavy profile, all nonheavy nonlinear loads are
at most `r-2`, so Section 4.2 applies.  Now `h<=2r-2`; a least even Hölder
exponent at most `2r<=3r-4` bounds the final adjoint scalar product.  This
exhausts the endpoint singleton ledger.

### 4.4 Triangular cumulant recursion

Compare the order-`n` cumulant under one physical row with the cumulant
under the product of its proper role marginals.  In the
moment--cumulant expansion, every nonproduct partition term contains at
least one block meeting all `r` roles.  If such a block has size below
`n`, its defect tends to zero by the polarized moment theorem through
`n-1`; this remains true when two or more lower full-role blocks occur.
The only top block left is the complete-role interaction of the raw
within-role products.

Expand every raw product in the triangular Gaussian Wick basis.  Choosing
a lower Wick term strictly lowers the total degree and is already covered
by induction; choosing a constant in one role kills the complete-role
defect.  The degree-`n` top terms are therefore exactly:

* singleton profiles, removed by Sections 4.1--4.3; or
* no-singleton profiles, removed by Section 3.

Constant label maps in the one-step expansion contribute

```text
alpha_n kappa_(n,d),          alpha_n=r^(1-n/2),    (4.5)
```

and nonconstant proper-image label maps have zero joint cumulant.  Hence

```text
kappa_(n,d+1)=alpha_n kappa_(n,d)+o(1),
|alpha_n|<1.                                         (4.6)
```

Iteration proves the order-`n` cumulant tends to zero.  Finite
polarization gives every joint cumulant, and the moment--cumulant formula
gives the joint Gaussian moments at degree `n`.

---

## 5. Exact moment windows and unresolved automata

Starting from R-516/R-520 and the excess-two closures R-526/R-528, apply
Section 4 one degree at a time.

* For `7<=r<=13`, (0.1) holds through `e=r-5`, so the resulting moment
  window is through degree `3r-5`.  The next pair `(r,r-4)` is exactly one
  of the raw failures in (0.2).
* For `r=14,15`, the whole requested strip is subcritical, proving moments
  through `3r-4`.
* For every `r>=16`, the requested strip and the endpoint `e=r-3` are both
  subcritical.  Equations (2.15), (3.6), and (4.4) close the new endpoint,
  proving moments through `3r-3`.

The raw failures identify the pairs which require a refined transition
automaton; they do not prove that the corresponding moments fail.

* `(6,1)` was repaired by the exact R-520 state automaton.
* `(6,2)` was repaired by the weighted R-525/R-528 profile automaton.
* `(r,r-4)`, `7<=r<=13`, remain outside this raw-majorant proof.
* At the optional endpoint, `e=r-3` is raw-supercritical for every
  `r<=15`; the arity-six small-profile submatrix is already genuinely
  supercritical in R-520.

No statement is made at `e=r-2`.  There may be only two pair roles, so the
averaging argument (3.17) no longer guarantees a strict common-digit trace
loss; loads `r` and new synthesis geometry also enter.  This is a genuine
next boundary, not a license for an all-orders extrapolation.

---

## 6. Reproducibility, chronology, and quantifiers

Run

```text
python3 rokhlin/verify_r539_higher_excess.py
```

from the repository root.  The script uses exact integers and rational
arithmetic.  It verifies (1.5)--(1.9), the complete finite exceptional
sets, a rational Taylor upper bound for `exp(2)`, the base inequality
(1.13), the decreasing-ratio certificate (1.16), and rational bounds for
the other three classes.  Floating-point spectral or asymptotic guesses
are not used.

The proof has the following quantifiers.

1. `r`, the marked physical hierarchy, the finite list of ordinary or
   polarized bounded centered payloads, and the role load profile are fixed
   before `d->infinity`.
2. Moments through degree `n-1` are the only moment input in the degree-`n`
   repeated-source, remainder, singleton, and cumulant ledgers.
3. A physical pair target is chosen once for each fixed suffix partition.
   It is not realigned from digit to digit.
4. The chronological equality mask is paired once against the completed
   depth-`d` cochannel.  No nested row limits are exchanged.
5. At load `r-1`, the factor `sqrt(d+D_r)` is retained explicitly and
   absorbed only after a strict exponential address gap is established.
6. The block synthesis proofs use arbitrary centered payloads and therefore
   certify polarization directly; they do not polarize a special sign
   identity after the fact.

Status: completed and registered.  The theorem advances a rigorously
quantified finite moment window only.
