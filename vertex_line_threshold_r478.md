# R-478: vertex-line regrouping closes every colliding pair sector below `2r`

## 0. Scope and outcome

Fix the literal ordered hierarchy associated with one separated `r`-row,
where

```text
r>=5,                 W_d=[r]^d,
N=|W_d|=r^d,          M=binom(N,2).                  (0.1)
```

As in R-457 and R-470, compress every role to its persistent two-cell
Hoeffding sector.  For a bounded centered base observable, let

```text
c_d(e_0,...,e_(r-1))                                 (0.2)
```

be the normalized coefficient attached to an ordered tuple of unordered
pair addresses `e_i in binom(W_d,2)`, and put

```text
b_(d,v)=M^(-r/2)
 sum_(|union_i e_i|=v)c_d(e_0,...,e_(r-1)).          (0.3)
```

R-470 proved by vertex thinning that `b_(d,v)->0` for `v<r`, but left the
cycle threshold `v=r` and all larger incidence sectors open.  The source
address, rather than target-role, regrouping gives a stronger conclusion:

```text
b_(d,v)->0                 for every 2<=v<2r.        (0.4)
```

The proof has two distinct parts.

1. Every `r` distinct persistent source cells which do not form one
   coordinate-axis line have product law.  Consequently the `v=r` pair
   coefficient is supported on exactly the

   ```text
   d r^(d-1)                                             (0.5)
   ```

   axis-line vertex sets.  If

   ```text
   A_r=sum_(j=0)^r(-1)^j binom(r,j)binom(r-j,2)^r,       (0.6)
   ```

   then at most `d r^(d-1)A_r` ordered edge tuples remain, and

   ```text
   |b_(d,r)|<=d r^(d-1)A_r M^(-r/2)
             =O_r(dN^(1-r)).                            (0.7)
   ```

2. R-446's joint moment theorem through degree `2r-1`, upgraded by the
   multilinear uniform-boundedness principle, uniformly bounds every
   centered injective source-cell `U`-statistic of order at most `2r-1`.
   Applied after grouping the pair monomial by its distinct source
   addresses, it gives, for each fixed incidence pattern with `v<2r`,

   ```text
   O_r(N^(v/2-r))                                      (0.8)
   ```

   unless a source vertex meets all `r` roles.  A full-degree vertex adds
   at most one free factor `N`; its incidence constraint forces
   `v<=r+1`, so the resulting bound still decays.

At `v=2r` every source vertex has degree one.  The required injective
estimate has order exactly `2r`; its discrete-partition term is the
uncontrolled mixed `2r`-th moment of the complete-grid averages.  Thus the
first failed projection is now exactly the disjoint-edge sector, not the
`r`-cycle sector.  No arbitrary `v`-cell product law, positive pair mask,
or interchange of ordered scale limits is used.

---

## 1. Ordered source-line regrouping

Let the marked row be

```text
p_0(m),...,p_(r-1)(m),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,               (1.1)
```

and let its selected graph limit be the proper-product joining `lambda`.
The ordered hierarchy is defined recursively by

```text
eta_(d+1)
 =lim_m (S_d^(p_0(m)),...,S_d^(p_(r-1)(m)))_*eta_d, (1.2)
```

with the ordinary selected limit understood in every finite correlation.
For `u in W_d`, write `J_u f` for the persistent copy of `f in L2(mu)` in
the source cell `u`.

An incidence pattern consists of a finite vertex set `V=[v]` and one
unordered two-element set

```text
E_i={alpha_i,beta_i} subset V                         (1.3)
```

for each target role `i in I=[r]`, with `union_i E_i=V`.  Its vertex
degrees are

```text
d_a=|{i:a in E_i}|,             sum_(a in V)d_a=2r. (1.4)
```

Let `phi:V -> W_d` be injective and put `e_i=phi(E_i)`.  For clarity take
the symmetric payload `h tensor h`, where `h` is bounded and centered;
the polarized bounded-payload statement is identical.  Define the
one-source-cell line function

```text
F_(a,m)(x)=product_(i:a in E_i) h(T^(p_i(m))x).      (1.5)
```

The defining graph formula (1.2), followed only by regrouping the finite
product according to its source address, gives

```text
c_d(phi(E_0),...,phi(E_(r-1)))
 =lim_m int_(eta_d) product_(a in V)J_(phi(a))F_(a,m).
                                                               (1.6)
```

This identity is the source-line input.  It is important that (1.6) is
used at one fixed depth `d`.  Sums over `phi` are finite, so summing (1.6)
and then taking the row limit involves no uniformity in `m` and no exchange
of two infinite limits.

Since a role edge has two distinct endpoints, a given role occurs at most
once in (1.5).  Proper marginal productness of `lambda` therefore gives

```text
lim_m int F_(a,m)dmu=0                   if d_a<r,   (1.7)
```

while for `d_a=r` the same mean has a bounded, not necessarily zero,
limit equal to the corresponding top `lambda`-correlation.

---

## 2. Exact product law for `r` non-axis source addresses

### Lemma 2.1 (the `r`-cell source dichotomy)

Let `U subset W_d` consist of `r` distinct persistent cells.  If `U` is
not one complete coordinate-axis line, then its joint law under `eta_d`
is exactly `mu^(tensor r)`.

#### Proof

Every proper subset of `U` has product law by the subcritical persistent
cell theorem, R-172 Lemma 1.1.  For arbitrary bounded centered functions
`(f_u)_(u in U)`, the multilinear form of the R-172/R-442 axis-support
theorem says

```text
int_(eta_d) product_(u in U)J_uf_u=0                 (2.1)
```

unless `U` is one coordinate-axis line.  The arbitrary-function version,
used already in R-446 and independently audited in R-459, follows by
rerooting the single-cell cochannel in every target orientation; it is not
polarization of one preferred sign.

For arbitrary bounded `g_u`, write

```text
g_u=int g_udmu + g_u^circ.                           (2.2)
```

Every proper centered term in the expansion of the product has its product
value by the proper-subset law, and the unique full centered term is zero
by (2.1).  Thus all bounded rectangular test functions have their product
integral.  A monotone-class argument gives the asserted product law.  QED.

### Proposition 2.2 (axis support and exact candidate count at `v=r`)

If an ordered pair tuple has exactly `r` distinct source addresses and
those addresses do not form an axis line, then its coefficient (0.2) is
zero.  Hence (0.7) holds.

#### Proof

Let `U=phi(V)` be non-axis.  Lemma 2.1 factorizes the source integral in
(1.6):

```text
int_(eta_d) product_(a in V)J_(phi(a))F_(a,m)
 =product_(a in V)int F_(a,m)dmu.                    (2.3)
```

At least one degree `d_a` is proper: otherwise the degree sum would be at
least `r^2>2r`.  Its factor tends to zero by (1.7), while every other
factor is bounded.  Thus (1.6) is zero.

There are exactly `d r^(d-1)` coordinate-axis lines in `[r]^d`.  On one
fixed `r`-point line, the number of ordered `r`-tuples of unordered edges
whose union is the whole line is, by inclusion--exclusion,

```text
A_r=sum_(j=0)^r(-1)^j binom(r,j)binom(r-j,2)^r.      (2.4)
```

The pair cochannel is contractive, so a unit-normalized payload has
`|c_d|<=1`.  Multiplication of the number of candidate tuples by
`M^(-r/2)` proves

```text
|b_(d,r)|
 <=d r^(d-1)A_r [N(N-1)/2]^(-r/2)
 =A_r 2^(r/2)r^(-1)dN^(1-r)(1-N^(-1))^(-r/2),      (2.5)
```

which tends to zero.  QED.

The word ``candidate'' is deliberate: (2.4) counts every edge tuple on an
axis line, although its actual coefficient may also vanish.

---

## 3. Uniform mixed moments inherited from R-446

Put

```text
A_df=N^(-1/2)sum_(u in W_d)J_uf.                    (3.1)
```

### Lemma 3.1 (uniform operator form of the `2r-1` moment theorem)

For every `1<=k<=2r-1` there is a finite constant `C_(r,k)` such that,
for every depth `d` and every bounded centered `f_1,...,f_k`,

```text
|int_(eta_d) product_(j=1)^k A_df_j|
 <=C_(r,k) product_j||f_j||_infinity.                (3.2)
```

#### Proof

For fixed `k`, define the continuous `k`-linear forms on the Banach space
`L_infinity,0(mu)` by

```text
L_d(f_1,...,f_k)=int_(eta_d)product_jA_df_j.         (3.3)
```

R-446, audited in R-459, proves convergence of (3.3) for every fixed tuple
when `k<=2r-1`.  Therefore the family `(L_d)_d` is pointwise bounded.
The multilinear uniform-boundedness principle gives

```text
sup_d||L_d||<infinity.                               (3.4)
```

This is exactly (3.2).  No `2r`-th moment and no pair-sector estimate is
used in this argument.  QED.

The purpose of (3.2) is that the functions may now vary with the outer row
parameter `m`; only their uniform `L-infinity` bounds matter.

---

## 4. Canonical injective source-cell statistics

For centered bounded `f_1,...,f_k`, define

```text
U_(d,k)(f_1,...,f_k)
 =N^(-k/2) sum_(phi:[k] hookrightarrow W_d)
       int_(eta_d)product_(a=1)^kJ_(phi(a))f_a.      (4.1)
```

### Lemma 4.1 (uniform canonical injection bound)

For every `k<=2r-1`,

```text
|U_(d,k)(f_1,...,f_k)|
 <=D_(r,k)product_a||f_a||_infinity                 (4.2)
```

uniformly in `d`.

#### Proof

Let `Pi_k` be the partition lattice, `hat 0` its discrete partition, and
`mu_Pi(hat 0,pi)` its Moebius function.  For `B in pi`, put

```text
g_B=product_(a in B)f_a.                             (4.3)
```

Inclusion--exclusion of equality collisions gives the exact identity

```text
U_(d,k)
 =sum_(pi in Pi_k)mu_Pi(hat 0,pi)
   N^((|pi|-k)/2)
   int_(eta_d)product_(B in pi)A_dg_B.               (4.4)
```

Write `g_B=m_B+g_B^circ`.  If `B` is a singleton, then `m_B=0` because
the corresponding `f_a` is centered.  Suppose `pi` has `p` blocks and
`s` singleton blocks.  In one term of the centered/constant expansion of
(4.4), let `q` blocks contribute their centered part.  Necessarily
`q>=s`.  Every constant part contributes `sqrt(N)m_B` through (3.1), so
the total power of `N` in this term is

```text
N^(p-(k+q)/2).                                       (4.5)
```

But every nonsingleton block has size at least two, whence

```text
k>=s+2(p-s)=2p-s.                                   (4.6)
```

Combining `q>=s` with (4.6) shows

```text
p-(k+q)/2<=p-(k+s)/2<=0.                            (4.7)
```

The remaining expectation contains `q<=p<=k<=2r-1` centered complete-grid
averages and is bounded by Lemma 3.1.  Also

```text
|m_B|<=product_(a in B)||f_a||_infinity,
||g_B^circ||_infinity<=2product_(a in B)||f_a||_infinity. (4.8)
```

There are only finitely many partitions and centered/constant choices for
fixed `k`.  Summing their bounds proves (4.2).  QED.

This is the exact point at which ordinary mixed moments, rather than a
formal Gaussian heuristic, control collision-free address sums.  The
partition inequality (4.6) prevents nonzero means of products `g_B` from
creating a hidden positive power of `N`.

---

## 5. Decay of every incidence sector with `v<2r`

Fix an incidence pattern `Gamma=(V,(E_i)_(i in I))` with `|V|=v<=2r-1`.
Let

```text
H_Gamma={a in V:d_a=r},          t=|H_Gamma|.        (5.1)
```

Center the line functions exactly at finite `m`:

```text
F_(a,m)=m_(a,m)+F_(a,m)^circ.                       (5.2)
```

All `F_(a,m)^circ` are centered and uniformly bounded in `L_infinity`.
By (1.7), after the `m`-limit every expansion term containing a scalar
`m_(a,m)` with `a notin H_Gamma` vanishes.  Thus only subsets
`Q subset H_Gamma` may be replaced by their scalar means.

If `q=|Q|`, first inject the remaining `v-q` vertices.  The number of ways
to extend that injection to the scalar vertices is exactly

```text
(N-v+q)_q.                                           (5.3)
```

Lemma 4.1 therefore gives the unnormalized estimate

```text
|sum_(phi:V hookrightarrow W_d)
 lim_m int product_aJ_(phi(a))F_(a,m)|
 <=C_(r,Gamma)sum_(q=0)^t N^((v+q)/2).              (5.4)
```

The degree ledger makes every exponent subcritical.

* If `t=0`, (5.4) is `O(N^(v/2))`.
* If `t=1`, the full-degree vertex consumes `r` of the total `2r`
  incidences.  Since every other used vertex has degree at least one,

  ```text
  v-1<=r,       hence v<=r+1.                        (5.5)
  ```

  The worst term in (5.4) is `O(N^((v+1)/2))`.
* If `t=2`, the two full-degree vertices consume all `2r` incidences, so
  `v=2`; the worst term is `O(N^2)`.

There are only finitely many incidence patterns for fixed `r`, and every
ordered pair tuple has one of them.  Since

```text
M^(-r/2)=O_r(N^(-r)),                               (5.6)
```

(5.4)--(5.6) give

```text
|b_(d,v)| <=
 { C_r N^(v/2-r),                  t=0,
   C_r N^((v+1)/2-r),              t=1,
   C_r N^(2-r),                    t=2. }            (5.7)
```

For `v<2r` the first exponent is at most `-1/2`; in the second case (5.5)
makes the exponent at most `1-r/2`; and the third exponent is negative.
Thus

```text
b_(d,v)->0                  for every 2<=v<2r.       (5.8)
```

At `v=r`, Proposition 2.2 gives the sharper origin-specific bound
`O_r(dN^(1-r))`.

The argument in this section may be viewed as a rigorous aggregate leaf
peeling.  A literal conditional expectation of one leaf against all other
source cells is not asserted.  Instead, the partition-lattice identity
peels every equality pattern and R-446 bounds the remaining canonical
statistic at its actual order.

---

## 6. The first failed projection is exactly `v=2r`

If `v=2r`, the degree sum (1.4) and positivity of every used degree force

```text
d_a=1                         for every a in V.      (6.1)
```

Thus the `r` role edges are pairwise vertex-disjoint.  For labeled roles,
the number of ordered disjoint-edge tuples in `W_d` is exactly

```text
(N)_(2r)/2^r.                                         (6.2)
```

Every line function in (1.5) is now one centered translate of `h`.  The
analogue of Lemma 4.1 would require the order-`2r` canonical statistic

```text
N^(-r)sum_(phi:[2r] hookrightarrow W_d)
 int_(eta_d)product_(a=1)^(2r)J_(phi(a))f_a.         (6.3)
```

In the partition identity (4.4), the discrete partition contributes

```text
int_(eta_d)product_(a=1)^(2r)A_df_a.                (6.4)
```

with coefficient one.  For the actual pair payload there are two vertices
for every role and

```text
f_(i,1)=f_(i,2)=h o T^(p_i(m)).                     (6.4a)
```

Since the complete-grid averaging polynomial commutes with the factor
action, the outer row limit of (6.4) is exactly

```text
int_(eta_(d+1))product_(i<r)(A_dh(x_i))^2,           (6.4b)
```

up to the already separated lower Hoeffding terms.  Thus the failed
discrete-partition contribution is not merely analogous to the original
all-fiber-two moment; it is that moment written in source-line order.

R-446 stops at total degree `2r-1`, precisely
because the all-fiber-two pattern first appears at degree `2r`.  Hence
multilinear uniform boundedness supplies (3.2) only through `2r-1` and
does not bound (6.4).

Equivalently, a direct leaf projection would ask for control of a centered
cell against a product on `2r-1` other distinct source cells.  R-442
controls the parastrophic projection with only one persistent cell in each
of the other `r-1` roles; it does not supply this `2r-1`-cell projection.
This is the first failed projection.  Its flat normalization is critical:
`N^(v/2-r)=1` at `v=2r`, so no counting power remains to force decay.

Consequently R-478 moves the pair-sector frontier from

```text
v>=r
```

to the single disjoint-edge sector

```text
v=2r.                                                (6.5)
```

It does not claim that (6.3) decays.

---

## 7. Stress tests

### 7.1 The R-459 cyclic perturbation

The cyclic character of R-459 uses

```text
E_i={i,i+1},                  i in Z/rZ,             (7.1)
```

so `v=r`, every degree is two, and `t=0`.  Proposition 2.2 says that in
the literal ordered hierarchy it can occur only when its `r` source
vertices form one coordinate-axis line.  At depth one the whole source
set is the unique axis line, so the finite R-459 stress survives exactly
as advertised.  At depth `d`, however, there are only `d r^(d-1)` possible
line supports, and its flat aggregate is covered by (2.5).  Thus the stress
tests the bound sharply at one level but does not contradict its physical
depth decay.

### 7.2 Hard and noisy parity

The matched-address parity pattern has `v=2` and both source vertices have
degree `r`, so `t=2`.  Formula (5.7) gives

```text
O_r(N^(2-r)),                                         (7.2)
```

which is the exact power in R-457/R-470.  In the hard model the two
full-line means equal one; independent base noise multiplies their product
by the corresponding squared line coefficient.  Thus the full-degree
exception in Section 5 is necessary and correctly normalized.

### 7.3 Quantifier and circularity audit

1. The row limit is taken first at each fixed depth, exactly as in the
   definition of the ordered hierarchy.  Only finite sums are interchanged
   with that limit.
2. Lemma 2.1 asserts product law only for exactly `r` distinct source cells
   off an axis line.  No product law for `r+1` or more cells is used.
3. Lemma 4.1 is an aggregate estimate, not termwise independence.  It is
   valid for moving bounded line functions because Lemma 3.1 is uniform in
   the functions.
4. The uniform estimate is deduced from the already proved moment range
   through `2r-1`.  R-446's proof of that range stops before, and does not
   use, the quadratic all-fiber-two sector.  There is therefore no
   circular appeal to the desired degree-`2r` bound.
5. The endpoint `v=2r` is explicitly excluded.  Bounding it by the same
   argument would be exactly the unproved next moment.

## 8. Registered status

The strongest certified conclusion is (5.8), with the sharper axis count
(2.5) at `v=r`.  In the R-457 decomposition of the first unknown quadratic
moment, all repeated-source-address sectors vanish.  The only remaining
term consists of `r` pairwise disjoint role edges, equivalently `2r`
distinct persistent source addresses.  Any continuation must attack the
critical canonical statistic (6.3) using an identity peculiar to the
one-`T` origin; neither collision counting nor the moment range through
`2r-1` leaves a decaying normalization factor there.
