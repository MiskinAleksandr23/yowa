# R-118: unitary witnesses, rerooted Gram kernels, and exact alignment counts

## 0. Verdict

There are two exact gains in the unitary-alignment route.

First, no auxiliary randomization is needed to obtain unit-modulus witnesses
from a nonproduct least-order joining.  If `lambda` is an `r`-fold
self-joining whose proper marginals are product and
`lambda!=mu^r`, then on the original atomless mixing system there are fixed
balanced signs

```text
u_i:X->{-1,1},             int u_i dmu=0,              0<=i<r,
```

such that

```text
rho=int product_i u_i(x_i) dlambda!=0.                 (0.1)
```

Thus a separated graph sequence converging to `lambda` has the genuinely
pure, centered, unitary correlation

```text
rho_m=int product_i U^(n_i(m))u_i dmu ->rho.           (0.2)
```

This is stronger than merely decomposing a contraction into unitaries:
that elementary decomposition need not make the selected unitaries
centered, and its uncentered row expectation can vanish even when its
product defect does not.

Second, normalizing the whole row at each of its `r` possible origins gives
one simultaneous block Gram kernel.  If

```text
P_m=product_i U^(n_i(m))u_i,
V_m^a=U^(-n_a(m))P_m,                                  (0.3)
```

then every `V_m^a` is a unit vector of mean `rho_m`,

```text
K_((a,m),(b,n))=<V_m^a,V_n^b>                          (0.4)
```

is positive semidefinite, and

```text
K_((a,m),(b,n))-conjugate(rho_m)rho_n                  (0.5)
```

is positive semidefinite as well.  For a fixed anchor `a`, the integrand of
`K_((a,m),(a,n))` is obtained by translating the second whole row so that
coordinate `a` agrees with the first.  The two copies of `u_a` then cancel
pointwise.  These aligned words obey an exact shifted cocycle law, not just
a scalar Gram inequality.

The gain does not reduce the failed arity in general.  After the forced
anchor cancellation, let `p` be the number of other bounded cross-row
matches and let `k` be the number of those matches which cancel exactly.
The aligned expectation has

```text
L=2r-2-p-k                                               (0.6)
```

separated clusters.  Lower-order mixing applies only when `L<r`.  If the
matching is not complete, it then gives zero because an unmatched centered
singleton remains.  If the matching is complete, it gives only a product
of fixed two-point coefficients.  With one homogeneous sign and no
nonzero-lag bounded matches, two translated `r`-point rows must overlap in
strictly more than half their sites before (0.6) becomes subcritical.

In particular:

```text
r=3: one forced overlap leaves four sites;
     a second exact overlap leaves two sites.

r=4: one forced overlap leaves six sites;
     a second exact overlap leaves four sites (still order four);
     a third exact overlap leaves two sites.
```

Gram positivity forces positive *average* aligned energy for every chosen
origin, but it does not force the pairs carrying that energy to have the
additional overlaps.  A stationary stress model makes this sharp.  For

```text
Gamma=direct_sum_(m>=1) Z/rZ
```

the tensor-parity action of R-104 is mixing through order `r-1`, has one
fixed centered sign and bad rows

```text
{0,e_m,2e_m,...,(r-1)e_m},
```

and satisfies every rerooting, cocycle, unitary, and Gram identity below.
Two different rows, after any coordinate alignment, meet in exactly one
site, while their aligned Gram coefficient is the nonzero constant

```text
gamma=|rho|^(2-2/r).                                    (0.7)
```

For `r=3` this is `|rho|^(4/3)` and for `r=4` it is
`|rho|^(3/2)`.  The model retains stationarity, fixed-observable origin,
and genuine lower-order mixing; it deliberately replaces the powers of
one infinite-order generator by independent torsion directions.  A second
literal integer-lamp hyperstar realizes the same Gram obstruction on
superexponential, non-affine signed rerootings and misses only stationarity.

Consequently the proved new origin-sensitive statement is the simultaneous
rerooted Gram/cocycle lemma and its exact cluster ledger.  It does not close
the problem.  Reopening requires a specifically **cyclic overlap-transfer**
theorem: positive aligned Gram energy for powers of one mixing
`Z`-generator must reach a pair with enough exact/bounded matches to leave
an unmatched centered cluster below order `r`.  That assertion would kill a
least failed order directly and is therefore theorem-strength; it is false
for both stress models.

Throughout,

```text
Uf=f o T,                 <f,g>=int conjugate(f)g dmu. (0.8)
```

No time is assumed positive, ordered, affine, or polynomial in the row
index.

---

## 1. Least-order joinings and the centering ledger

Let `T` be an invertible probability-preserving transformation which is
mixing of every order below a least failed order `r>=3`.  Pass to a
separated sequence

```text
n(m)=(n_0(m),...,n_(r-1)(m)) in Z^r,
D_m=min_(i!=j)|n_i(m)-n_j(m)| ->infinity,              (1.1)
```

and to an ordinary joining cluster

```text
lambda_m=(T^(n_0(m)),...,T^(n_(r-1)(m)))_*mu
       ->lambda.                                        (1.2)
```

At a least failed order,

```text
(pi_I)_*lambda=mu^I              for every proper I,
lambda!=mu^r.                                           (1.3)
```

Convergence in (1.2) is in the self-joining compactum: it is convergence on
fixed coordinate rectangles.  Since all coordinate marginals equal `mu`,
bounded simple approximation extends it to every fixed bounded product
test.  No observable below depends on `m`.

### 1.1 Exact product and centered terms

For fixed bounded `g_i`, put

```text
a_i=int g_i dmu,                 g_i^0=g_i-a_i.        (1.4)
```

At a finite row, multilinearity gives

```text
int product_i U^(n_i(m))g_i dmu-product_i a_i
 =sum_(emptyset!=I subset [r])
    (product_(j notin I)a_j)
    int product_(i in I)U^(n_i(m))g_i^0 dmu.           (1.5)
```

The singleton terms vanish identically.  Every term with
`2<=|I|<r` tends to zero by the already known mixing order `|I|`.
Consequently

```text
int product_i U^(n_i(m))g_i-product_i a_i
 =int product_i U^(n_i(m))g_i^0+o(1).                  (1.6)
```

The limiting identity is even cleaner.  Expanding under `lambda` and using
(1.3), every nonempty proper centered term is zero, so

```text
int product_i g_i(x_i) dlambda-product_i a_i
 =int product_i (g_i(x_i)-a_i) dlambda.                (1.7)
```

Equivalently, if `Lambda=lambda-mu^r`, then

```text
Lambda(g_0 tensor ... tensor g_(r-1))
 =Lambda(g_0^0 tensor ... tensor g_(r-1)^0).           (1.8)
```

This is the precise pure-top reduction.  It is important not to select
uncentered unitary summands from the left side of (1.7) and then silently
treat their row expectations as the nonzero defect.  The defect and the
uncentered expectation differ by `product_i a_i`.

### 1.2 Balanced signs span the centered space

The system is atomless unless it is the one-point system.  Indeed, mixing
implies ergodicity.  A positive-mass atom has an orbit of equal-mass atoms,
so the orbit is finite; ergodicity then gives a finite cyclic system, and a
mixing finite cyclic system is trivial.  The trivial system has no
nonproduct self-joining and cannot occur in (1.3).

On an atomless probability space define

```text
S={2 1_A-1: mu(A)=1/2}.                                (1.9)
```

Every member of `S` is a centered sign.

**Lemma 1.1 (balanced-sign density).**  The complex linear span of `S` is
dense in

```text
L^1_0(mu)={f in L^1(mu): int f dmu=0}.                 (1.10)
```

**Proof.**  It is enough to compare annihilators in `L^infinity`.  Suppose
`h in L^infinity` satisfies

```text
int h(2 1_A-1)dmu=0
```

for every half-measure set `A`.  Then

```text
int_A h dmu=(1/2)int h dmu                             (1.11)
```

for every such `A`.  If `h` were not essentially constant, atomlessness
would give disjoint equal-measure sets `B,C`, of sufficiently small positive
measure, on which the averages of `h` differ.  Choose a set `D`, disjoint
from `B union C`, such that both `B union D` and `C union D` have measure
`1/2`.  Equation (1.11) applied to these two half sets would give
`int_B h=int_C h`, a contradiction.  Thus the annihilator of `span S` is
the constants, which is also the annihilator of `L^1_0`.  Hahn--Banach
proves (1.10).  QED.

The following estimate lets this one-coordinate density detect a possibly
singular joining.  If all functions except the `i`th are bounded, then

```text
|Lambda(g_0,...,g_(i-1),h,g_(i+1),...,g_(r-1))|
 <=2 ||h||_1 product_(j!=i)||g_j||_infinity.           (1.12)
```

Indeed, both `lambda` and `mu^r` have `i`th marginal `mu`; integrate the
absolute value first in that coordinate.

**Theorem 1.2 (original-system centered-unitary witness).**  Under (1.3)
there are signs `u_0,...,u_(r-1) in S` satisfying (0.1).  Along (1.2) they
satisfy (0.2), and every proper nonempty subproduct has limiting expectation
zero.

**Proof.**  Since `Lambda!=0`, a coordinate rectangle gives bounded
functions `f_i` with

```text
Lambda(f_0 tensor ... tensor f_(r-1))!=0.              (1.13)
```

Replace every `f_i` by its centered part using (1.8).  Approximate the first
centered function in `L^1` by a finite linear combination of balanced signs.
Estimate (1.12) shows that the multilinear value can be kept nonzero.
Proceed one coordinate at a time; at each stage all previously selected
finite combinations are bounded, so the next tolerance can be chosen using
(1.12).  At the end, expansion of the finite combinations produces at least
one tuple of balanced signs with nonzero `Lambda` value.  Since every sign
is centered,

```text
Lambda(u_0 tensor ... tensor u_(r-1))
 =int product_i u_i(x_i) dlambda=rho!=0.               (1.14)
```

Joining convergence gives (0.2).  A proper subproduct converges to its
`lambda` marginal, which is the product of zero means by (1.3).  QED.

Thus all later uses of `|u_i|=1` coexist with exact centering.  No product
constant is hidden in the Gram lower bound.

### 1.3 The maximally favorable homogeneous form

Theorem 1.2 gives role-dependent signs on the original system.  If two
different roles land at one time, their factors need not cancel.  To audit
the alignment idea in its most favorable form, one may instead use the
homogeneous-sign theorem of R-056: after one fixed mixing cyclic-root and
Bernoulli extension, preserving all lower mixing orders, there are one
fixed balanced sign `G` and separated integer rows for which

```text
int product_i U^(n_i(m))G dmu ->rho!=0.                (1.15)
```

The construction handles negative integers by Euclidean division and does
not make the observable depend on `m`.  Any no-go result proved in the
homogeneous form is therefore a no-go for the more permissive unitary
strategy.  Sections 4--7 state both the typed formula and this homogeneous
specialization.

---

## 2. The simultaneous rerooted Gram and cocycle lemma

Keep the centered unitaries of Theorem 1.2 and define `P_m` by (0.3).  A
common translation of a row does not change its expectation, so

```text
rho_m=int P_m dmu=int V_m^a dmu ->rho                 (2.1)
```

for every anchor `a`.

### Theorem 2.1 (all-origin unitary Gram kernel)

For `0<=a,b<r` and row indices `m,n`, put

```text
K_((a,m),(b,n))=<V_m^a,V_n^b>.                         (2.2)
```

Then:

1. `K` is a positive-semidefinite kernel and `K_((a,m),(a,m))=1`.
2. The centered kernel

   ```text
   K^0_((a,m),(b,n))
    =K_((a,m),(b,n))-conjugate(rho_m)rho_n             (2.3)
   ```

   is positive semidefinite.
3. Rerooting one row is an exact orbit identity:

   ```text
   V_m^b=U^(n_a(m)-n_b(m))V_m^a.                       (2.4)
   ```

4. For a fixed anchor `a`, let

   ```text
   q_a(m,n)=n_a(m)-n_a(n),
   Q_mn^a=conjugate(P_m) U^(q_a(m,n))P_n.              (2.5)
   ```

   Then

   ```text
   K_((a,m),(a,n))=int Q_mn^a dmu,                    (2.6)
   ```

   the two copies of role `a` cancel pointwise in `Q_mn^a`, and

   ```text
   Q_mn^a U^(q_a(m,n))Q_nl^a=Q_ml^a                  (2.7)
   ```

   pointwise for every `m,n,l`.

**Proof.**  Items 1 and 2 are the Gram identities for the vectors `V_m^a`
and `V_m^a-rho_m 1`.  Formula (2.4) follows immediately from (0.3).
Applying `U^(n_a(m))` to both vectors in
`<V_m^a,V_n^a>` gives (2.6).  In (2.5), the role-`a` factors are

```text
conjugate(U^(n_a(m))u_a)
 U^(q_a(m,n)+n_a(n))u_a=1.                            (2.8)
```

Finally `q_a(m,n)+q_a(n,l)=q_a(m,l)`, and the middle
`U^(q_a(m,n))P_n` factors in the left side of (2.7) cancel by unit modulus.
QED.

After normalizing first, (2.7) is the ordinary rank-one phase identity

```text
(conjugate(V_m^a)V_n^a)
(conjugate(V_n^a)V_l^a)=conjugate(V_m^a)V_l^a.         (2.9)
```

What is special in (2.7), rather than in abstract Gram positivity, is that
the normalizing shifts are the actual marked coordinate differences of the
same bad rows.  The full block (2.2) also retains the compatibility among
all `r` choices of origin; it is not a collection of unrelated positive
kernels.

### Corollary 2.2 (quantified aligned energy)

For every anchor `a`, every finite set `F` of row indices, and arbitrary
scalars `z_m`,

```text
sum_(m,n in F) conjugate(z_m)z_n K_((a,m),(a,n))
 >=|sum_(m in F)z_m rho_m|^2.                          (2.10)
```

In particular, if `F` is a sufficiently late interval of `N` selected row
indices, then

```text
sum_(m!=n in F) Re K_((a,m),(a,n))
 >=N^2(|rho|-o(1))^2-N.                               (2.11)
```

Consequently there are off-diagonal pairs with

```text
Re K_((a,m),(a,n))>=|rho|^2-o(1).                     (2.12)
```

Both indices can be required to tend to infinity.

The conclusion is an expectation statement.  Equivalently, after thinning
so that `V_m^a ->V^a` weakly, one has

```text
int V^a dmu=rho,             ||V^a||_2>=|rho|,         (2.13)
```

and a recursive further thinning can arrange the ordinary off-diagonal
limit

```text
<V_j^a,V_k^a> ->||V^a||_2^2
       as min(j,k)->infinity, j!=k.                    (2.14)
```

The finite number of anchors can be handled simultaneously.  Formula
(2.14) is obtained by testing each new vector against finitely many already
selected fixed vectors.  It is not a claim that weak convergence controls a
same-index moving test.

### Corollary 2.3 (Gram-of-aligned-products adds no new positivity)

Normalize the integrand in (2.5) by the common shift at the first anchor:

```text
C_mn^a=U^(-n_a(m))Q_mn^a
      =conjugate(V_m^a)V_n^a.                          (2.15)
```

Then

```text
|C_mn^a|=1,                 int C_mn^a dmu
                              =K_((a,m),(a,n)).        (2.16)
```

For a fixed base row `m`, the whole Gram matrix of the aligned products is
exactly the old rerooted Gram matrix:

```text
<C_mn^a,C_mp^a>=<V_n^a,V_p^a>
               =K_((a,n),(a,p)).                      (2.17)
```

After subtracting their scalar expectations, it is exactly the Schur
complement at the vector `V_m^a`:

```text
<C_mn^a-K_((a,m),(a,n)),
  C_mp^a-K_((a,m),(a,p))>
 =K_((a,n),(a,p))
  -conjugate(K_((a,m),(a,n)))K_((a,m),(a,p)).          (2.18)
```

In particular,

```text
||C_mn^a||_2=1,
||C_mn^a-K_((a,m),(a,n))||_2^2
   =1-|K_((a,m),(a,n))|^2.                             (2.19)
```

**Proof.**  Multiplication by the fixed unitary `conjugate(V_m^a)` is a
unitary operator on `L^2`.  It sends every `V_n^a` to `C_mn^a`, proving
(2.17).  Centering gives (2.18), and the diagonal case gives (2.19).  QED.

Thus taking positive Gram matrices or Schur complements of many
one-coordinate-aligned products does not iterate the cancellation.  It is
unitarily congruent to positivity already present in (2.2).  Lower-order
mixing can compute the scalar in (2.16) only in the subcritical cases of
Theorem 3.1.  In the unmatched case it gives

```text
int C_mn^a ->0,
||C_mn^a-int C_mn^a||_2 ->1,                           (2.20)
```

so even the centered norm stays maximal rather than becoming small.  In a
complete bounded matching, (3.7) determines the limiting centered norm by
(2.19).  In the generic `L>=r` case it determines neither the mean nor the
centered norm beyond the exact identity (2.19).

For an arbitrary family of pairs, rather than a common base row, the new
Gram entry is

```text
<C_mn^a,C_pq^a>
 =int V_m^a conjugate(V_n^a)
       conjugate(V_p^a)V_q^a dmu.                      (2.21)
```

This is a four-row word.  Unless endpoints coincide as in (2.17), its
cluster count rises and lower-order mixing has no general access to it.
Treating the two moving factors in (2.21) by weak convergence would be the
same prohibited uniformity discussed in Section 6.

---

## 3. Exact cross-row cluster taxonomy

Fix an anchor `a` and a sequence of distinct row pairs `(m_l,n_l)` with
both indices tending to infinity.  Write

```text
x_i(l)=n_i(m_l)-n_a(m_l),
y_j(l)=n_j(n_l)-n_a(n_l).                              (3.1)
```

Thus `x_a=y_a=0`, and the anchor factors have already canceled in (2.8).
After a subsequence, every difference

```text
y_j(l)-x_i(l),                 i,j!=a,                 (3.2)
```

is either a fixed integer or tends to infinity in absolute value.  The
pairs for which (3.2) is fixed form a partial matching `M` between the two
sets of nonanchor roles.  Indeed, one point of either row cannot stay close
to two points of the other row without contradicting within-row separation.

Put

```text
p=|M|.                                                   (3.3)
```

If `(i,j) in M`, write the eventual value in (3.2) as `d_ij`.  Its two
factors merge into the fixed cluster observable

```text
h_ij=conjugate(u_i) U^(d_ij)u_j.                       (3.4)
```

Call the pair *scalar-cancellable* when `h_ij` is an almost-everywhere
constant unit scalar `zeta_ij`, and let `k` be the number of such pairs.
It can then be deleted from the moving cluster list while retaining the
scalar `zeta_ij`.  Same-role, zero-lag matches have `zeta_ij=1`.  In the
homogeneous sign form every zero-lag match has `zeta_ij=1`, regardless of
its role labels.

### Theorem 3.1 (alignment count and lower-order evaluation)

After canceling the forced anchor and the `k` pairs in (3.4), the word
`Q_(m_l n_l)^a` has exactly

```text
L=2r-2-p-k                                               (3.5)
```

pairwise-separated fixed clusters.

1. If `L>=r`, lower-order mixing gives no value.
2. If `1<=L<r` and `p<r-1`, then

   ```text
   int Q_(m_l n_l)^a dmu ->0.                          (3.6)
   ```

3. If `1<=L<r` and `p=r-1`, then

   ```text
   int Q_(m_l n_l)^a dmu
      ->(product_(scalar-cancellable (i,j)) zeta_ij)
        (product_(noncancellable (i,j)) int h_ij dmu). (3.7)
   ```

4. If `L=0`, the two normalized words agree up to the product of the
   constants `zeta_ij`, and the coefficient is exactly that unit scalar.

**Proof.**  There are `2(r-1)` factors after the anchor cancellation.
Each of the `p` bounded pairs replaces two factors by one cluster, and each
of the `k` scalar-cancellable pairs deletes that remaining cluster.  This proves
(3.5).  All other intercluster differences escape by the subsequence
choice.  When `L<r`, order-`L` mixing factors the expectation.  If the
matching is incomplete, at least one unmatched factor is a singleton
`u_i` or `conjugate(u_i)` and has mean zero, proving (3.6).  For a complete
matching only the fixed observables (3.4) remain, giving (3.7).  The last
case is pointwise cancellation.  QED.

The complete-matching alternative is harmless for twofold mixing: (3.7) is
a product of fixed-lag two-function correlations.  It is not a remote
two-point defect.

### 3.1 Homogeneous geometric form

Let one centered sign `G` be used in every role and put

```text
S_m={n_0(m),...,n_(r-1)(m)}.                           (3.8)
```

For the translation `q_a(m,n)`, let

```text
b=number of bounded matches between S_m and S_n+q_a(m,n),
h=|S_m intersection (S_n+q_a(m,n))|.                  (3.9)
```

The forced aligned point is included, so `b=1+p` and `h=1+k` when the only
cancellations are exact overlaps.  Formula (3.5) becomes

```text
L=2r-b-h.                                               (3.10)
```

If there are no bounded nonzero-lag matches, `b=h` and

```text
L=2r-2h.                                                (3.11)
```

Therefore exact overlaps alone reach a lower mixing order precisely when

```text
h>r/2.                                                  (3.12)
```

The symmetric-difference formula behind this count is literal:

```text
Q_mn^a=W_(S_m triangle (S_n+q_a(m,n))),
W_E=product_(t in E)U^tG.                              (3.13)
```

It also shows why `|G|=1` does not by itself create the additional
overlaps: it deletes sites only after the integer sets already meet.

---

## 4. Order three in full detail

Use the homogeneous form, translate each row by its first time, and write

```text
S_m={0,a_m,b_m},
min(|a_m|,|b_m|,|a_m-b_m|)->infinity.                 (4.1)
```

The integers may change sign and need not be ordered or related by any
affine formula.  Put `G_t=U^tG`.  Anchoring at zero gives

```text
K_mn^0=int G_(a_m)G_(b_m)G_(a_n)G_(b_n)dmu.           (4.2)
```

This is generically a four-site expectation.  It is positive on average by
(2.11), but order-two mixing does not evaluate it.

Align the `a` coordinate instead.  With

```text
q=a_m-a_n,                                             (4.3)
```

the two `G_(a_m)` factors cancel and

```text
K_mn^1
 =int G_0 G_(b_m) G_q G_(q+b_n)dmu.                   (4.4)
```

No affine property of `(a_m,b_m)` was used.

The complete count, with `p,k` excluding the forced `a` match, is:

| `p` | `k` | clusters `L=4-p-k` | lower-order conclusion |
|---:|---:|---:|---|
| 0 | 0 | 4 | none |
| 1 | 0 | 3 | none: exactly the failed order |
| 1 | 1 | 2 | zero, because two singleton factors remain |
| 2 | 0 | 2 | product of two fixed pair coefficients |
| 2 | 1 | 1 | one fixed pair coefficient |
| 2 | 2 | 0 | an exact unit scalar (one for literal sign overlaps) |

For example, if

```text
b_m=q+b_n,                                             (4.5)
```

then a second exact overlap cancels the `b` factors and (4.4) becomes

```text
int G_0G_q dmu.                                        (4.6)
```

If `|q|->infinity`, twofold mixing makes (4.6) tend to zero.  If `q` is a
fixed integer, the two rows form a complete bounded matching and (4.6) is
merely the fixed autocorrelation `int G U^qG`.  Thus even the favorable
two-overlap case must distinguish an escaping unmatched pair from a nearly
congruent full matching.

Gram positivity does not assert that a pair satisfying (4.5) carries any
of the positive energy from (2.11).  A translation-Sidon family of triples
has at most one overlap between any two distinct translates, so all of its
aligned energy can remain in the first line of the table.

---

## 5. Order four in full detail

Write arbitrary normalized rows as

```text
S_m={0,a_m,b_m,c_m},                                   (5.1)
```

with every within-row difference escaping.  Align the `a` coordinate by
`q=a_m-a_n`.  The exact word is

```text
K_mn^1
 =int G_0 G_(b_m)G_(c_m)
       G_q G_(q+b_n)G_(q+c_n)dmu.                     (5.2)
```

It has six sites generically.  With `p,k` again excluding the forced
aligned coordinate, the possibilities before a complete matching are:

| `p` | possible `k` | clusters `L=6-p-k` | conclusion |
|---:|---:|---:|---|
| 0 | 0 | 6 | none |
| 1 | 0 | 5 | none |
| 1 | 1 | 4 | none: still exactly order four |
| 2 | 0 | 4 | none: still exactly order four |
| 2 | 1 | 3 | zero |
| 2 | 2 | 2 | zero |

When `p=3` the matching is complete and

```text
L=3-k.                                                  (5.3)
```

Lower-order mixing then gives a product of `3-k` fixed pair coefficients,
or one if all pairs cancel; it need not give zero.

In the pure exact-overlap regime, one forced overlap leaves six factors, a
second total overlap leaves four, and a third total overlap leaves two.  If
the fourth pair escapes, those two singleton factors make the limit zero.
Thus the tempting statement that “two aligned coordinates suffice at order
four” is false: two exact cancellations leave exactly the uncontrolled
failed arity.  A slightly different subcritical pattern is possible: one
additional exact cancellation, one additional nonzero-lag bounded match,
and an unmatched pair give `L=3` and hence zero.  Formula (3.5), rather
than just the number of exact intersections, is the safe ledger.

Again no ordering, positivity, arithmetic progression, polynomial growth,
or affine relation among `a_m,b_m,c_m` has entered.

---

## 6. Expectations, weak limits, and the moving-test prohibition

Three statements which look similar must remain separate.

1. **Exact finite expectation.**  For fixed `m,n`, (2.6) is the scalar
   expectation of the explicit aligned word.  Positivity of all finite
   matrices is exact.
2. **Weak profile.**  After a subsequence `V_m^a ->V^a` weakly, the fixed
   test `1` gives `int V^a=rho`.  A recursive gliding-hump selection gives
   (2.14).  This is an ordinary limit along the selected off-diagonal
   pairs, not a uniform statement over all pairs.
3. **Mixing evaluation.**  Theorem 3.1 applies only after the marked times
   have been grouped into fewer than `r` separated clusters carrying fixed
   observables.  It never treats a full moving row product as one fixed
   test.

In unnormalized notation,

```text
K_((a,m),(a,n))=<P_m,U^(q_a(m,n))P_n>.                (6.1)
```

Even if `|q_a(m,n)|->infinity`, ordinary twofold mixing does **not** imply

```text
<P_m,U^(q_a(m,n))P_n>
   -(int conjugate(P_m))(int P_n) ->0,                 (6.2)
```

because both `P_m` and `P_n` change with the pair.  The unit ball of
`L^infinity` is not a uniform mixing class.  Replacing (6.1) by (6.2) would
already contradict the lower bound (2.11); it is precisely the forbidden
moving-test uniformity.

Likewise, the cocycle identity (2.7) is pointwise, but expectation is not
multiplicative:

```text
int Q_mn^a U^(q_a(m,n))Q_nl^a dmu
 !=(int Q_mn^a dmu)(int Q_nl^a dmu)                   (6.3)
```

without an independently proved separation theorem at the resulting
arity.  Multiplying aligned words can cancel a complete intermediate row,
but it does not multiply their scalar Gram coefficients.  Determinants
have the same mismatch: they contain products of expectations, not the
expectation of the pointwise cocycle product.

---

## 7. A stationary sharp stress model

The following model satisfies substantially more than abstract Gram
positivity.  Fix `r>=3` and `0<|rho|<1`, and put

```text
Gamma=direct_sum_(m>=1) Z/rZ.                          (7.1)
```

Let `e_m` be the generator of the `m`th summand.  The tensor-parity
construction of R-104 gives a stationary sign field `(X_g)_(g in Gamma)`
whose shift action has these properties:

```text
the action is mixing of every order k<r;               (7.2)

every set of fewer than r distinct coordinates is iid fair; (7.3)

E product_(j=0)^(r-1) X_(j e_m)=rho                   (7.4)
for every m.
```

For completeness, at a finite stage `Gamma_d=(Z/rZ)^d`, let

```text
W={z in F_2^r: sum_j z_j=0}                            (7.5)
```

and sample the Haar sign array in `W^(tensor d)`, whose every coordinate
axis line has parity `+1`.  Multiply it by iid signs of mean

```text
theta=|rho|^(1/r).                                     (7.6)
```

For negative `rho`, use the compatible affine parity coset.  The finite
laws are translation invariant and projectively consistent.  Point
interpolation in `W^(tensor d)` makes fewer than `r` escaping cylinder
blocks independent, proving (7.2); an axis line gives (7.4).

Let the fixed observable be

```text
G=X_0
```

and define the bad row and its word by

```text
S_m={0,e_m,2e_m,...,(r-1)e_m},
P_m=product_(g in S_m)X_g.                             (7.7)
```

Translating `S_m` by any of its own points leaves the line unchanged.
Therefore all rerooted vectors in Theorem 2.1 coincide:

```text
V_m^a=P_m                   for every a.               (7.8)
```

For `m!=n`, the two lines meet only at zero.  Their Haar parity factors
multiply to one, the common iid noise sign cancels, and the remaining
`2r-2` noise signs give

```text
E(P_mP_n)=theta^(2r-2)=|rho|^(2-2/r)=gamma.            (7.9)
```

Thus on `N` rows every fixed-anchor Gram matrix is exactly

```text
K_N=(1-gamma)I_N+gamma J_N,                            (7.10)
```

and the centered Schur complement is

```text
K_N-|rho|^2J_N
 =(1-gamma)I_N+(gamma-|rho|^2)J_N >=0.                (7.11)
```

The full all-anchor block kernel is obtained by repeating each vector `r`
times and is positive as well.  The shifted cocycle (2.7), rerooting (2.4),
unit modulus, exact site cancellation, proper-product row marginals, and
lower-order mixing all hold literally.

For the requested small orders:

```text
r=3: Gamma=direct_sum Z/3Z,
     S_m={0,e_m,2e_m},       gamma=|rho|^(4/3);         (7.12)

r=4: Gamma=direct_sum Z/4Z,
     S_m={0,e_m,2e_m,3e_m},  gamma=|rho|^(3/2).        (7.13)
```

Every coordinate alignment of two different rows produces exactly one
overlap and hence the uncontrolled counts four and six, respectively.  All
positive Gram energy lives on those low-overlap pairs.

This is a realizable stationary, fixed-observable, lower-order-mixing stress
model.  It is not a counterexample for a `Z`-automorphism: `Gamma` is a
locally finite torsion group, and the escaping directions `e_m` are not
powers of one infinite-order generator.  Therefore any successful use of
(2.4)--(2.7) must exploit more than stationarity and group translation; it
must exploit the cyclic integer origin.

---

## 8. A literal non-affine integer-lamp stress model

The preceding example is stationary but its bad rows are finite cyclic
lines.  A complementary model shows that arbitrary non-affine integer
geometry does not force multiple overlaps.

Choose a superexponential sequence

```text
b_j=2^(2^j)                                             (8.1)
```

and partition its terms into `(r-1)`-tuples.  Let

```text
S_m={0,b_((r-1)m+1),...,b_((r-1)m+r-1)}.               (8.2)
```

Differences of distinct nonzero powers of two are unique: if

```text
2^A-2^B=2^C-2^D,       A>B, C>D,                      (8.3)
```

then the `2`-adic valuation gives `B=D`, and then `A=C`.  Differences
involving zero need one additional check: the exponents used in (8.2) start
at `2` and no two of them differ by `1`, so a difference of two selected
nonzero powers cannot itself be a selected power.  It follows that all
nonzero directed differences among the points used in (8.2) are distinct.
Hence the rerooted sets

```text
A_(m,a)=S_m-n_a(m),                                    (8.4)
```

for distinct pairs `(m,a)` meet only at zero.  These rows are strongly
non-affine; rerooting at a nonzero coordinate produces both positive and
negative times.

Now build actual signs on the integer-labelled sites.  Let `Z` be one fair
anchor sign.  For every edge `A_(m,a)`, use fresh fair signs on `r-2` of its
nonzero petals and a fresh sign `E_(m,a)` of mean `rho`; define the last
petal so that the product over the whole edge is `E_(m,a)`.  The nonzero
petals of different edges are disjoint, so this is consistent.  Fill every
unused integer site with a fresh fair sign.

Then every set of fewer than `r` sites is iid fair, every selected rerooted
edge has product mean `rho`, and for distinct edges

```text
E(W_(A_(m,a))W_(A_(n,b)))=rho^2.                       (8.5)
```

Thus every finite lamp Gram matrix is the exact equicorrelation matrix

```text
(1-rho^2)I+rho^2J,                                     (8.6)
```

and all symmetric-difference and pointwise unitary cancellations hold.
No two selected translates have more than the forced overlap.

The missing property is explicit: the law of the integer-labelled signs is
not invariant under translation.  The formal relabeling
`X_j |->X_(j+q)` is not implemented by a measure-preserving shift.  Thus
this model audits every arithmetic-intersection and lamp-Gram inference,
while the `Gamma` model audits stationarity and genuine lower-order mixing.
Together they leave only the conjunction of cyclic `Z`-stationarity with
the same non-affine bad rows untested.

---

## 9. What a successful new lemma must say

The exact remaining assertion can be stated without operator shorthand.

> **Cyclic overlap-transfer assertion.**  Let `G` be one fixed centered
> sign in a mixing `Z`-system which mixes through order `r-1`.  Let `S_m`
> be separated `r`-point integer sets with
> `int W_(S_m)->rho!=0`.  Then for some origin choices and some pairs of
> rows carrying a nonzero amount of the Schur energy (2.11), the aligned
> matching data satisfy `L<r` and leave an unmatched singleton.

Theorem 3.1 would make the same coefficients tend to zero, contradicting
their retained Gram energy.  Hence the assertion eliminates a least failed
order.  Conversely, the homogeneous-sign reduction of R-056 means that a
universal proof of this assertion would prove the unrestricted
multiple-mixing induction step.  It is not a routine strengthening of
positive definiteness.

The two stress models identify both indispensable adjectives:

* the tensor-parity `Gamma` action has stationarity, fixed-observable origin,
  lower-order mixing, and every unitary cocycle identity, but it is not
  cyclic;
* the integer hyperstar has the exact non-affine `Z`-label arithmetic and
  every lamp/Gram identity, but it is not stationary.

No argument based only on `|u|=1`, finite Gram determinants, the cocycle
(2.7), weak profiles, or the partial-matching count can prove the cyclic
overlap-transfer assertion.  The unitary-alignment route is therefore
complete up to that theorem-strength, genuinely one-generator lemma and is
otherwise blocked.

---

## 10. Audit checklist

1. **Centering.**  Equations (1.5)--(1.8) track every product term.
   Theorem 1.2 then selects signs with zero mean, so (0.2) itself is the
   pure top coefficient.
2. **No hidden extension in the first reduction.**  The balanced signs live
   on the original system.  The homogeneous extension is invoked only to
   give cross-role cancellation the strongest possible chance.
3. **Signed and unordered rows.**  Only differences of integer times are
   used.  Common translations are valid because `T` is invertible.  No
   positive cone or fixed order type is assumed.
4. **Ordinary limits.**  The bad coefficient, joining cluster, aligned
   subsequences, and gliding-hump limits are ordinary subsequential limits.
   Cesaro convergence is not substituted for them.
5. **Expectations versus weak limits.**  Finite Gram positivity is exact;
   weak convergence is used only against fixed earlier vectors.  Same-index
   moving products are never replaced by their weak limits.
6. **No moving-test uniformity.**  Formula (6.2) is explicitly prohibited.
   Mixing is applied only after bounded matches have become fixed composite
   observables and the remaining cluster count is below `r`.
7. **Small orders.**  At `r=3`, two total exact overlaps are the first
   potentially subcritical pattern.  At `r=4`, two total overlaps leave
   exactly order four; three are needed in the pure-overlap regime.
8. **Stress coverage.**  The stationary tensor action passes every derived
   unitary/Gram/cocycle identity.  The integer hyperstar additionally rules
   out a purely additive-combinatorial overlap theorem for arbitrary
   non-affine rows.
