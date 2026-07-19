# R-554: degenerate address response after the one-address obstruction

## 0. Scope and exact verdict

Write

```text
R=s+1,                 M=binom(N,k),                 1<=k<=N,
```

and let `(g_(a,w))_(a<=s,w<=N)` be iid standard Gaussians.  The
squarefree `k`-address statistic studied here is

```text
C_(N,k)=M^(-1/2) sum_(|S|=k)
          product_(a<=s) product_(w in S) g_(a,w).   (0.1)
```

For `k>=2`, every monomial in (0.1) uses at least two addresses, so the
one-address term from R-549/R-552 is literally absent.  The proposal has
four exact outcomes.

1. `C_(N,k)` is not a projection of the old linear statistic which keeps
   its response.  The old statistic is already entirely in the singleton
   address-Hoeffding sector.  The squarefree statistic is instead the
   squarefree part of a **degree-`k` Wick power**.  The R-549 row-sum
   rotation annihilates it for every `k>=2`.

2. There are nevertheless exact positive responses.  Independent role
   permutations send `C_(N,k)` to the rolewise squarefree target with
   coefficient

   ```text
   M^((1-s)/2).                                      (0.2)
   ```

   This is optimal for every bounded nonzero pure tensor, including hard
   XOR and asymmetric two-point factors.  For the Gaussian Wick target

   ```text
   W_(k,s)=product_(a<=s) H_k(G_a)/sqrt(k!),         (0.3)
   ```

   the optimal origin-blind Markov coefficient is computed exactly.  In
   the high-arity regime relevant below it is

   ```text
   c_G(N,k,s)=M^(-1/2)(k!/k^k)^(s/2).               (0.4)
   ```

   For the literal squarefree target the Gaussian optimum is also exact
   for `k=2`; for `s>=3` it is

   ```text
   c_sf(N,2,s)=N^s/[2^s binom(N,2)^((s+1)/2)].      (0.5)
   ```

   In particular `c_sf(3,2,3)=3/8`, strictly larger than the bounded
   selector value `1/3`.  Thus a blanket Gaussian positivity no-go would
   be false.

3. The high-moment collision is moved, not erased.  For every even `p`,

   ```text
   ||C_(N,k)||_p
    >=M^(1/p-1/2)||g||_p^(ks).                      (0.6)
   ```

   This is the contribution in which all `p` copies use the same
   `k`-subset.  If `k` is fixed and `p=3R+O(1)`, (0.6) again forces
   `d>=(1-o(1))R` for `N=R^d`.

   There is a genuinely different growing-order regime.  If `p>2` is
   fixed and

   ```text
   k=floor((3R-3)/p),                               (0.7)
   ```

   then the `p`th moment uses only `kp<=3R-3` address occurrences.  The
   repeated-subset condition now permits the shallow scale

   ```text
   d>=(C_p+o(1))R/log R,
   C_p=(2p/(p-2))log||g||_p.                        (0.8)
   ```

   Thus degeneration really does lower the *moment-validity* depth.
   It still does not open a contradiction.  An exact no-crossing
   inequality shows that whenever `C_(N,k)` is within a subexponential
   factor of its intended Hermite comparator, (0.4), even before any
   sibling attenuation, lies strictly below the `L^p` Markov ceiling
   `||H_k(g)/sqrt(k!)||_p^(1-s)`.

4. None of the maps attaining (0.2), (0.4), or (0.5) has automatic
   one-`T` provenance.  The genuine complete-sibling operator retains a
   coefficient on one complete arm, and its iid tensor power gives an
   exact `a^k` response on (0.1), but the tensor power is a Cartesian-copy
   operation.  At physical depth the certified complete-grid sibling
   operator does not factor by word address.  The Hoeffding/Wick deletion
   itself is a signed orthogonal projection, not a positive Markov map.

The final verdict is therefore sharper than “the same obstruction with a
new name.”  Growing `k` opens a real shallow moment scale, but exact
Gaussian constants close the scalar comparison before provenance is even
used.  The physical origin problem then supplies a second independent
failure.

---

## 1. Three exact versions of degeneration

Put

```text
r_w=product_(a<=s)g_(a,w),
B_N=N^(-1/2)sum_w r_w.                              (1.1)
```

### 1.1 Address-Hoeffding projection of the old statistic

Let `A_w=sigma(g_(a,w):a<=s)` and write `Delta_S` for the usual ANOVA
projection onto the exact address set `S`.  Since every `r_w` is centered,

```text
Delta_{ {w} }B_N=N^(-1/2)r_w,
Delta_SB_N=0                 if |S|!=1.             (1.2)
```

Consequently

```text
Pi_(address order >=2)B_N=0.                        (1.3)
```

The one-address contribution in `E|B_N|^p` is a collision among copies in
the moment expansion; it is not a lower Hoeffding component which can be
subtracted from `B_N` while leaving a nonzero linear statistic.

### 1.2 The canonical squarefree U-statistic

For `S subset [N]`, `|S|=k`, put

```text
x_(a,S)=product_(w in S)g_(a,w).                    (1.4)
```

Then (0.1) is equivalently

```text
C_(N,k)=M^(-1/2)sum_(|S|=k)product_a x_(a,S)
       =M^(-1/2)e_k(r_1,...,r_N).                  (1.5)
```

Its order-`k` kernel `product_(i<=k)r_(w_i)` is canonical: integrating any
one input gives zero.  Distinct subset monomials are orthogonal, hence

```text
E C_(N,k)=0,             E C_(N,k)^2=1.            (1.6)
```

The rolewise collision-deleted target is

```text
Z_(a,N,k)=M^(-1/2)sum_(|S|=k)x_(a,S),
D_(N,k)^sf=product_(a<=s)Z_(a,N,k).                 (1.7)
```

Again every factor and the product have variance one.

### 1.3 The squarefree part of a Wick power

Use probabilists' Hermite polynomials, `H_0=1`, `H_1(x)=x`.  In the
Gaussian Fock algebra,

```text
B_N^(diamond k)
 =N^(-k/2)sum_(w_1,...,w_k)
   product_(a,w)H_(n_w)(g_(a,w)),                  (1.8)
```

where `n_w=|{i:w_i=w}|`.  Let `Pi_sf` retain precisely the occupancy
profiles `n_w in {0,1}`.  Every `k`-subset has `k!` orderings, so

```text
Pi_sf[B_N^(diamond k)]
 =k!N^(-k/2)sqrt(M) C_(N,k).                       (1.9)
```

Thus Wick projection does produce (0.1), but only after raising the
degree from one to `k`.  It is not an alternative linear centering of
`B_N`.

For fixed `k` and `N->infinity`, the standard elementary-symmetric
limit gives

```text
Z_(a,N,k) => H_k(G_a)/sqrt(k!),
C_(N,k)   => H_k(G)/sqrt(k!),                       (1.10)
```

where the Gaussians on the right are standard.  The intended common law
has therefore moved from first chaos to `k`th chaos.

---

## 2. Exact finite-`N` moments and the new collision

Let

```text
mu_j=E g^j,
mu_(2j)=(2j-1)!!,       mu_(2j+1)=0.               (2.1)
```

For a `p`-tuple of `k`-subsets
`S_bold=(S_1,...,S_p)`, define its address degrees by

```text
nu_w(S_bold)=|{i:w in S_i}|.                        (2.2)
```

### Theorem 2.1 (exact incidence moment formulas)

For every integer `p>=1`,

```text
E C_(N,k)^p
 =M^(-p/2) sum_(S_1,...,S_p)
    product_(w<=N)mu_(nu_w)^s,                     (2.3)

E (D_(N,k)^sf)^p
 =[M^(-p/2) sum_(S_1,...,S_p)
    product_(w<=N)mu_(nu_w)]^s.                    (2.4)
```

If `p` is even, every summand in both formulas is nonnegative.  In (2.3)
the `M` tuples with

```text
S_1=...=S_p=S                                      (2.5)
```

contribute exactly

```text
M^(1-p/2)mu_p^(ks).                                (2.6)
```

Consequently (0.6) holds.

#### Proof

Expand the powers.  At a fixed role and address, the exponent is
`nu_w`; independence first over addresses and then over roles gives
(2.3) and (2.4).  For even `p`, a nonzero Gaussian monomial moment has
only even exponents and is positive.  Under (2.5), exactly the `k`
addresses in `S` have exponent `p`, proving (2.6).  QED.

For `k=2`, graph enumeration gives useful closed forms.  With
`M=binom(N,2)`,

```text
E C_(N,2)^3=6binom(N,3)/M^(3/2),                   (2.7)

E C_(N,2)^4
 =[M 9^s+18 3^s binom(N,3)+90binom(N,4)]/M^2,      (2.8)

E Z_(a,N,2)^4
 =[9M+54binom(N,3)+90binom(N,4)]/M^2.              (2.9)
```

The three classes in (2.8) are the quadrupled edge, a three-vertex even
multigraph, and a four-cycle.  These formulas are checked independently
by `verify_r554_degenerate_address.py`.

The phrase “collision deleted” must therefore be read literally but
narrowly: the support-one address class is absent, while the repeated-one-
`k`-subset class (2.5) remains.

---

## 3. Positive maps: what is killed and what survives

### 3.1 The universal role-permutation selector

Independently choose uniform permutations `pi_1,...,pi_s` of `[N]` and
average the induced measure-preserving coordinate permutations.  A fixed
`S` is sent independently and uniformly to each role subset.  Direct
counting gives the exact Markov identity

```text
H_(N,k)C_(N,k)=M^((1-s)/2)D_(N,k)^sf.              (3.1)
```

This is the R-475 selector with the address alphabet `[N]` replaced by
the `M` squarefree `k`-subsets.

### Theorem 3.1 (bounded pure-tensor optimum)

Let role `a` have iid centered nonzero bounded coordinates `X_(a,w)`,
not necessarily with the same law in different roles, and let
`L_a=||X_(a,1)||_infinity`.  Define `C,D^sf` by (1.5), (1.7).  Then

```text
||C||_infinity=sqrt(M)product_a L_a^k,
||D^sf||_infinity=M^(s/2)product_aL_a^k.            (3.2)
```

Hence the optimal bistochastic Markov scalar is exactly

```text
c_*(C,D^sf)=M^((1-s)/2).                            (3.3)
```

#### Proof

Put every coordinate in role `a` arbitrarily close to one fixed endpoint
of magnitude `L_a`.  All squarefree monomials then have the same sign, so
(3.2) is exact.  `L^infinity` contractivity gives the upper bound (3.3),
and (3.1) attains it.  QED.

No symmetry is used.  In particular one may take

```text
X=sqrt((1-q)/q)       with probability q,
X=-sqrt(q/(1-q))      with probability 1-q          (3.4)
```

for any `0<q<1`.  Hard XOR is the case of fair signs.  A noisy-parity
scalar multiplying source and target simultaneously cancels from (3.3).

### 3.2 The R-549 rotation annihilates the new source

Let `O` have first row `N^(-1/2)(1,...,1)`, put `Z_a=Og_a`, and let

```text
P_row=E(.|Z_(1,1),...,Z_(s,1)) U_O                (3.5)
```

be the R-549 map.  After `U_O`, each summand of `C_(N,k)` is a squarefree
set of rotated coordinates.  If `k>=2`, it contains a centered residual
coordinate whether or not its subset contains `1`.  Therefore

```text
P_row C_(N,k)=0,                         k>=2.      (3.6)
```

At `k=1`, the unique subset `{1}` survives and gives the R-549 coefficient
`N^(-1/2)`.  Exact degeneration has deleted precisely the component which
carried that response.

There is a different, weaker block response which is sometimes useful for
diagnosis.  After rotating, condition on the first `k` coordinates in
each role.  Only the subset `{1,...,k}` survives, giving

```text
P_block C_(N,k)
 =M^(-1/2) product_(a<=s,w<=k)g_(a,w).              (3.7)
```

This is a positive common-subset-to-one-independent-block map, but its
target is a product of `ks` first chaoses, not the Hermite target in
(1.10).

### 3.3 Exact Gaussian scalar for the Wick target

Put

```text
A_(k,p)=||H_k(g)/sqrt(k!)||_p.                      (3.8)
```

For unit vectors `u_a in R^N`, let

```text
G_a=sum_w u_(a,w)g_(a,w),
v_w=product_a u_(a,w).                              (3.9)
```

Gaussian second quantization gives, for every squarefree `S`,

```text
E[product_(w in S)g_(a,w)|G_a]
 =product_(w in S)u_(a,w) H_k(G_a).                (3.10)
```

Thus conditional expectation onto the `G_a` is a positive Markov map and

```text
P_u C_(N,k)=c(u) product_a H_k(G_a)/sqrt(k!),

c(u)=(k!)^(s/2)M^(-1/2)e_k(v_1,...,v_N).           (3.11)
```

Define

```text
Kappa_(N,k,s)
 =max_(||u_a||_2=1)|e_k(product_a u_(a,1),...,
                             product_a u_(a,N))|.   (3.12)
```

Hölder, followed by equality with all `u_a` equal and nonnegative, gives

```text
Kappa_(N,k,s)
 =max_(||u||_2=1) e_k(|u_1|^s,...,|u_N|^s).        (3.13)
```

The following elementary `ell_(2/s)` symmetric-polynomial extremum is
useful:

```text
Kappa_(N,k,s)
 =max_(k<=L<=N) binom(L,k)L^(-ks/2).                (3.14)
```

To prove (3.14), put `y_i=|u_i|^s`; the constraint is
`sum_i y_i^(2/s)=1`.  With all but two variables fixed, the objective has
the form

```text
A+B(x+y)+Cxy,              A,B,C>=0.                (3.15)
```

On `x^(2/s)+y^(2/s)=constant`, direct differentiation shows that its
maximum is at `x=0`, `y=0`, or `x=y`.  Pair compression therefore makes
all positive coordinates equal.  If their number is `L`, (3.14) follows.

### Theorem 3.2 (optimal Gaussian Wick alignment)

For all `N,k,s` with `s>=2`,

```text
c_*(C_(N,k),W_(k,s))
 =(k!)^(s/2)M^(-1/2)Kappa_(N,k,s).                 (3.16)
```

The conditional map (3.11) attains the right side.

#### Proof of optimality

Both variables are polynomials of total degree `ks`.  For a polynomial
`P` of degree `q` on a finite Gaussian space, radial/angular decomposition
gives

```text
lim_(p->infinity)p^(-q/2)||P||_p
 =constant(q) max_(||x||_2=1)|P_q(x)|,             (3.17)
```

where `P_q` is the top homogeneous part.  The constant cancels between two
polynomials of the same degree.  Optimizing role norms, the top-sphere
ratio for `C_(N,k)` and `W_(k,s)` is exactly the right side of (3.16).
Every bistochastic Markov map is an `L^p` contraction, so no larger scalar
is possible.  QED.

The ratio of successive values in (3.14) is

```text
[binom(L+1,k)(L+1)^(-ks/2)]/
 [binom(L,k)L^(-ks/2)]
 =(L+1)/(L+1-k) [L/(L+1)]^(ks/2).                 (3.18)
```

In particular, if

```text
s/2 >=(1+1/k)log(k+1),                             (3.19)
```

then the maximum is at `L=k`.  Indeed
`log((L+1)/(L+1-k))/(k log(1+1/L))` is bounded by
`(1+1/k)log(k+1)`.  In this regime (3.16) is exactly (0.4):

```text
c_G=M^(-1/2)a_k^s,
a_k=sqrt(k!/k^k).                                   (3.20)
```

Condition (3.19) holds with a wide margin when `s~R` and `k=O(R)`.

### 3.4 Exact literal squarefree Gaussian coefficient at `k=2`

For one role write

```text
e_(ij)=g_i g_j,
q=M^(-1/2)sum_(i<j)e_(ij)=Z_(N,2).                 (3.21)
```

The `e_(ij)` are orthonormal in second chaos and

```text
C_(N,2)=M^(-1/2)sum_(i<j)e_(ij)^(tensor s),
D_(N,2)^sf=q^(tensor s).                            (3.22)
```

As a quadratic form, `q` has eigenvalues

```text
(N-1)/(2sqrt(M)),             multiplicity 1,
-1/(2sqrt(M)),                multiplicity N-1.    (3.23)
```

Its orthogonal stabilizer is `O(1) times O(N-1)`.  Haar averaging over
that stabilizer projects the traceless second chaos onto `span{q}`; the
only other invariant quadratic is radial and is trace-orthogonal to every
`e_(ij)`.  Rotating the distinguished eigenline to a unit vector `u`
gives

```text
<e_(ij),q_u>=N u_i u_j/sqrt(M).                     (3.24)
```

This produces an explicit positive Markov map.  The polynomial-tail upper
bound is the same calculation as in Theorem 3.2 and is attained.

### Theorem 3.3 (exact quadratic squarefree Gaussian optimum)

For `s=2`,

```text
c_*(C_(N,2),D_(N,2)^sf)=M^(-1/2).                  (3.25)
```

For every `s>=3`,

```text
c_*(C_(N,2),D_(N,2)^sf)
 =N^s/[2^s M^((s+1)/2)].                           (3.26)
```

Indeed the common directional maximum is

```text
max_(z_i>=0,sum z_i=1)sum_(i<j)(z_i z_j)^(s/2)
 =M/N^2                         if s=2,
 =2^(-s)                        if s>=3.            (3.27)
```

The first line is elementary.  For the second, pair compression leaves a
uniform support of size `L`, where the value is
`binom(L,2)L^(-s)`; this decreases for `L>=2` when `s>=3`.

At `N=3,s=3`, (3.26) gives

```text
c_*=3/8>1/3=M^((1-s)/2).                           (3.28)
```

This is the smallest exact warning that bounded selector optimality is not
Gaussian optimality.

For general `k`, no literal-squarefree optimum is claimed.  The exact
bounds furnished here are

```text
M^((1-s)/2)
 <=c_*(C_(N,k),D_(N,k)^sf)
 <=N^(ks/2)Kappa_(N,k,s)/M^((s+1)/2).              (3.29)
```

The right side is the polynomial-tail bound.  If

```text
alpha_(N,k)^2=k!M/N^k=(N)_k/N^k,                   (3.30)
```

then the upper bound in (3.29) is `alpha_(N,k)^(-s)` times the Wick
optimum (3.16).  Also

```text
<Z_(N,k),H_k(S_N)/sqrt(k!)>=alpha_(N,k).            (3.31)
```

Even when `alpha_(N,k)^s->1`, (3.31) is only `L^2`/moment proximity.  It
does **not** imply convex order or a positive scalar map.  Theorems 3.2
and 3.3 use explicit positive maps and tail optimality; no step promotes
moment matching to convex order.

---

## 4. The two high-moment regimes

### 4.1 Exact Hermite moment formula

For even `p`, let `G_(p,k)` be the set of loopless multigraphs on
`[p]`, with edge multiplicities `n_(ij)>=0` and degree `k` at every
vertex.  The Hermite generating function gives

```text
A_(k,p)^p
 =(k!)^(p/2) sum_(n in G_(p,k))
     product_(i<j)1/n_(ij)!.                       (4.1)
```

Hypercontractivity yields

```text
A_(k,p)<=(p-1)^(k/2).                               (4.2)
```

Conversely, taking a balanced `k`-regular complete multigraph in (4.1)
and using Stirling gives, for every fixed even `p>2`,

```text
lim_(k->infinity) A_(k,p)^(1/k)=sqrt(p-1).          (4.3)
```

Rounding the edge multiplicities changes only `exp(o(k))`; when
`p-1` divides `k`, take every multiplicity equal to `k/(p-1)`.

There is also an exact one-block contraction which will close the proposed
diagonal.  If `G=k^(-1/2)sum_(i<=k)g_i`, then

```text
E[product_(i<=k)g_i|G]=k^(-k/2)H_k(G).             (4.4)
```

Here conditional expectation is the positive unital state-preserving map
from `L^p(gamma^k)` to the copy of `L^p(gamma)` generated by `G`.  Since
the source has norm `||g||_p^k` and the normalized target
`H_k(G)/sqrt(k!)` has norm `A_(k,p)`, (4.4) says that the exact scalar is
`a_k=sqrt(k!/k^k)`.  Therefore, for every `p>=1`,

```text
a_k A_(k,p)<=||g||_p^k,
a_k=sqrt(k!/k^k).                                   (4.5)
```

This is positive conditional Jensen/`L^p` contractivity, not a moment
comparison assumption.

### 4.2 Fixed `k`, moment `p~3R`

Let `m_p=||g||_p` and suppose the desired common comparison is

```text
||C_(N,k)||_p<=K A_(k,p).                           (4.6)
```

The repeated-subset bound (0.6) forces

```text
(1/2-1/p)log M
 >=ks log m_p-log(KA_(k,p)).                        (4.7)
```

For fixed `k`,

```text
log A_(k,p)=(k/2)log p+O_k(1),
log m_p=(1/2)log p+O(1).                            (4.8)
```

Thus, for `p=3R+O(1)`, `s=R-1`, `N=R^d`, and fixed `K`,

```text
log N>=(1-o(1))R log R,
d>=(1-o(1))R.                                       (4.9)
```

This is exactly the R-552 scale: replacing one address by any fixed
number of distinct addresses does not help, because the factor `k` occurs
both in `log M~k log N` and in the atomic moment `m_p^(ks)`.

### 4.3 Growing `k`, fixed `p`: the genuine shallow opening

Now fix an even `p>2` and choose (0.7).  The physical `p`th-power
expansion uses `kp<=3R-3` complete-address occurrences, so it lies formally
inside the certified occurrence window.  Using

```text
M<= (eN/k)^k                                          (4.10)
```

in (4.7) gives the exact necessary inequality

```text
log N
 >=log(k/e)+(2p/(p-2))
   [s log m_p-(1/k)log(KA_(k,p))].                 (4.11)
```

If `log K=o(ks)`, (4.3) and `s~R` reduce (4.11) to (0.8).  For example,

```text
p=4:       C_p=log 3=1.098612...,
p=6:       C_p=(1/2)log 15=1.354025....            (4.12)
```

So collision deletion with growing order does permit `d<R`; it moves the
moment wall to `Theta(R/log R)`.

### Theorem 4.1 (exact response/moment no-crossing)

Let `p>2` be even and put

```text
q=p/(p-2).
```

Assume (4.6).  Let `0<=a<=1` be any inherited complete-sibling scalar.
The best Gaussian Wick response furnished by `k` address copies is at
most

```text
gamma=a^k M^(-1/2)a_k^s.                           (4.13)
```

Then

```text
gamma A_(k,p)^(s-1)
 <=K^q [A_(k,p)/m_p^(ks)]^(q-1).                  (4.14)
```

#### Proof

From (0.6) and (4.6),

```text
M^(-(1/2-1/p))<=K A_(k,p)/m_p^(ks).                (4.15)
```

Raising (4.15) to `q` gives the required bound for `M^(-1/2)`.
Multiply by `a_k^s A_(k,p)^(s-1)` and use `a<=1` and the exact
one-block inequality (4.5):

```text
a_k^s A_(k,p)^s<=m_p^(ks).                         (4.16)
```

The result is (4.14).  QED.

In the regime `k~R`, `s~R`, and `log K=o(R^2)`, the right side of (4.14)
tends to zero exponentially in `R^2`.  Hence

```text
gamma=o(A_(k,p)^(1-s)).                             (4.17)
```

The coefficient is already strictly **below** the `L^p` contraction
ceiling which a contradiction would need it to exceed.  This includes the
hard endpoint `a=1`; an arbitrary initial witness, noisy-parity response,
or sibling coefficient only attenuates it.

The asymptotic constants make the separation transparent.  At the
smallest depth allowed by (4.11),

```text
-log c_G/(ks)
 >=[p/(p-2)]log m_p+1/2+o(1),

-log A_(k,p)^(1-s)/(ks)
 =(1/2)log(p-1)+o(1).                              (4.18)
```

The first constant is larger.  Numerically,

| `p` | `k/R` | response constant | target constant |
|---:|---:|---:|---:|
| 4 | `3/4` | `1.049306...` | `0.549306...` |
| 6 | `1/2` | `1.177013...` | `0.804719...` |

Inequality (4.5) proves the ordering for every even `p`, so optimizing
over a different fixed moment cannot reverse it.

This answers the `d<R` question exactly:

```text
fixed k, p~R:       moment wall remains d~R;
k~R, fixed p:       moment wall falls to d~R/log R;
positive response:  falls farther and never crosses the Markov ceiling.
                                                               (4.19)
```

The existing physical moment theorem also has a separate triangular-
uniformity issue: it proves each finite arity window, not a quantitative
uniform approximation for the moving signed observable (0.1) at
`k~R,d~R/log R`.  Theorem 4.1 grants the ideal comparison (4.6) and still
rules out the scalar contradiction, so no unproved uniformity is used in
the negative verdict.

---

## 5. Wick, Appell, and jackknife projections do not repair positivity

At degree two, for any iid centered variance-one address variables `r_w`,

```text
B_N^2-1
 =N^(-1)sum_w(r_w^2-1)
  +(2/N)sum_(i<j)r_i r_j.                           (5.1)
```

Under the R-549 Gaussian row rotation, with
`D_1=product_a Z_(a,1)`,

```text
P_row[N^(-1)sum_w(r_w^2-1)]
 =N^(-1)(D_1^2-1),

P_row[(2/N)sum_(i<j)r_i r_j]=0.                    (5.2)
```

Thus the entire quadratic response lies in the one-address term and the
collision-deleted term is annihilated.

The same statement has an all-degree Appell form.  Let `A_n^(N)` be the
monic Appell polynomial for the law of `B_N`, and `A_n^(r)` the one for
the law of one `r_w`.  Independence after the rotation gives

```text
P_row A_n^(N)(B_N)=N^(-n/2)A_n^(r)(D_1).           (5.3)
```

The response in (5.3) comes from the support-one address sector.  Every
canonical squarefree sector of order at least two is killed.

Using a Gaussian Hermite polynomial instead of the law-matched Appell
polynomial creates a scalar leakage already at degree four.  Since

```text
kappa_4(r_w)=3^s-3,
```

one obtains exactly

```text
P_row H_4(B_N)
 =N^(-2)H_4(D_1)+(3^s-3)(N-1)/N^2.                (5.4)
```

Wick notation therefore does not functorialize this Markov map.  A monic
Appell or Hermite polynomial also has the same leading tail as the raw
power, so subtraction of contractions cannot remove the repeated-support
tail.

The symmetric leave-one average is equally rigid.  If

```text
B^(-i)=(N-1)^(-1/2)sum_(w!=i)r_w,
```

then

```text
N^(-1)sum_iB^(-i)=sqrt((N-1)/N)B_N.                (5.5)
```

Its first-order jackknife residual is zero; higher canonical residuals
are scalar multiples of (0.1) and obey (0.6).

Finally, none of the deletion operators is positive.  For two signs or
two Gaussians,

```text
f(x_1,x_2)=(x_1+x_2)^2>=0,
Pi_{ {1,2} }f=2x_1x_2,                              (5.6)
```

which is negative when the inputs have opposite signs.  Likewise
`x^2 -> x^2-1` is not positive.  These projections lawfully define new
observables, but they cannot be inserted into a Markov channel while
retaining positivity by formal composition.

---

## 6. Sibling response and the exact provenance ledger

Suppose the binary complete-sibling channel from R-549 satisfies

```text
P_sibF=aF,                 0<=a<=1,                 (6.1)
```

with `a=||QF||_2^2>=t^2`.  On `N` **independent address copies**, its
tensor power gives the exact algebraic identity

```text
P_sib^(tensor N) C_(N,k)(F)=a^k C_(N,k)(F).         (6.2)
```

Combining (6.2) with the selector (3.1) gives

```text
H_(N,k)P_sib^(tensor N)C_(N,k)(F)
 =a^k M^((1-s)/2)D_(N,k)^sf(F).                    (6.3)
```

For the asymmetric/noisy pure-product density with `QF=theta f_0`, one
has `a=theta^2`, so the sibling factor in (6.3) is `theta^(2k)`.  At hard
XOR it is one, but the selector loss remains exact.

The provenance tags are different:

1. The unprojected one-arm operator `Q^*Q` is the Markov operator of the
   genuine R-425 ordinary one-`T` complete-sibling joining.
2. The binary scalarization in (6.1) is a finite-factor consequence of
   that joining, but its full relatively independent re-extension is not
   itself asserted to be a graph cluster.
3. The tensor power in (6.2) is a joining operation for a Cartesian power
   of the system.  It is not one power of the original `T` merely because
   each factor separately came from `T`.
4. At a completed physical depth, R-549 has the genuine complete-grid
   operator `M_d` and the exact Rayleigh coefficient
   `<B_dF,M_dB_dF>=a`.  It does not prove that `M_d` factors over word
   addresses, so (6.2) cannot be transplanted to the physical grid.
5. The role permutations, Gaussian conditional expectations, orthogonal
   rotations, and stabilizer Haar averages in Section 3 are external
   Markov operations.  None is an unweighted off-diagonal graph limit of
   an arbitrary original transformation.
6. Applying the signed projection `Pi_sf` after a genuine sibling channel
   loses positivity by (5.6); applying it before the R-549 row map gives
   zero by (3.6).

Thus the available exact one-`T` channel preserves one complete address
bundle, while every nonzero common-to-independent map proved here either
uses external address symmetry or a Gaussian rotation.  No WOT product or
grouped/interleaved limit is exchanged.

---

## 7. Bernoulli, clipping, and overlap with earlier mechanisms

### 7.1 Hard/noisy XOR and asymmetric factors

Theorem 3.1 is already the complete bounded stress.  At `N=3,k=2`, a
fair-sign one-role statistic has law

```text
Z_(3,2)=sqrt(3)         with probability 1/4,
Z_(3,2)=-1/sqrt(3)      with probability 3/4.       (7.1)
```

For `s=3`, the largest value of the product target is `3sqrt(3)`, while
the largest value of the common source is `sqrt(3)`.  Hence the exact sign
coefficient is `1/3`, in contrast with the Gaussian value `3/8` in (3.28).
The difference is orthogonal invariance, not moment matching.

The asymmetric law (3.4), and the proper-product density

```text
1+theta product_(i=0)^s f_i,
```

give the same selector ceiling.  Simultaneously scaling source and target
by `theta` leaves (3.3) unchanged; using the actual sibling round trip
adds the separate attenuation `theta^(2k)` in (6.3).

### 7.2 Nonlinear or clipped Gaussian coordinates

Let `phi(g)` be centered, normalized in `L^2(gamma)`, and put

```text
B_(N,phi)=N^(-1/2)sum_w product_a phi(g_(a,w)),
D_phi=product_a phi(S_a),
S_a=N^(-1/2)sum_wg_(a,w).                           (7.2)
```

The same R-549 rotation gives the exact positive identity

```text
P_row B_(N,phi)=N^(-1/2)D_phi.                      (7.3)
```

If `phi(g)` is symmetric (in particular an odd clipping of `g`), every
nonzero term in the even-moment expansion is nonnegative, and

```text
||B_(N,phi)||_p
 >=N^(1/p-1/2)||phi(g)||_p^s.                       (7.4)
```

Thus (7.3) is automatically below the `L^p` ratio by a factor
`N^(1/p)`.  Clipping cannot make the positive coefficient outrun the
single-address term.  A clipping low enough to change (7.4) also ceases to
match the required Gaussian high moments.  This stress does not use the
false implication “finite moment matching implies convex order.”

### 7.3 Relation to R-088 and R-475

R-088 already showed on a stationary noisy-parity model that auxiliary
U-statistic replication retains a complete-row selector instead of
lowering arity.  R-554 does not re-register that statement.  Its new
content is the exact squarefree Fock formula (1.9), the finite Gaussian
convex-order coefficients (3.16), (3.26), and the growing-order
no-crossing theorem (4.14).  The R-088 parity conclusion is recovered as
the bounded endpoint (3.3).

R-475 computed the `N^((1-s)/2)` external phase/permutation sketch.  Here
the natural selector alphabet has size `M=binom(N,k)`, producing (0.2).
Gaussian stabilizer averaging can beat that bounded coefficient, but it
remains an external symmetry and therefore does not repair R-475's
provenance boundary.

---

## 8. Final theorem ledger

1. **Exact degeneration.**  `B_N` has no address-Hoeffding component of
   order at least two.  The canonical replacement is (0.1), equivalently
   the squarefree Wick sector (1.9).
2. **Exact moments.**  Equations (2.3)--(2.6) are finite-`N` identities.
   The one-address term is removed, but a repeated-one-subset term remains.
3. **Bounded optimum.**  For hard XOR, noisy/asymmetric pure tensors, and
   every bounded nonzero role law, the optimal literal-squarefree scalar is
   exactly `M^((1-s)/2)`.
4. **Gaussian optima.**  The Wick-target coefficient is exactly (3.16),
   reducing to (0.4) in the relevant high-arity range.  For `k=2`, the
   literal-squarefree coefficient is exactly (3.25)--(3.26).
5. **High-moment scales.**  Fixed `k,p~3R` still requires `d~R`.
   Growing `k~R` with fixed `p` permits `d~R/log R`, but Theorem 4.1 proves
   that the response coefficient is then strictly below the Markov ceiling.
6. **Positivity and origin.**  The original positive row-sum response is
   zero on every degenerate sector.  Other positive responses are external
   selectors/Gaussian maps.  The signed projection itself has no Markov or
   graph provenance, and the genuine complete-grid sibling channel has no
   certified addresswise tensor factorization.

```text
one-address moment term:             removed;
repeated k-subset term:              exact and unavoidable;
shallow moment-valid depth:          opened for k~R,p fixed;
positive scalar contradiction:       ruled out by (4.14);
bounded/XOR repair:                  impossible by (3.3);
Gaussian repair:                     external and too small;
genuine one-T order descent:         not obtained.               (8.1)
```

**Status.**  Completed/registered as an exact squarefree/Wick response
calculation and a rejection of the degenerate-address order-descent route.
No unrestricted multiple-mixing theorem is claimed.
