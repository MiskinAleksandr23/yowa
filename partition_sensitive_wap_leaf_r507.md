# R-507: partition-sensitive double limits, the singleton leaf, and the filtered `HA` boundary

## 0. Scope and verdict

Fix a least possibly failed order

```text
r>=5,
```

so that `T` is mixing of every order strictly below `r`.  Let

```text
O=[r] times {0,1},
P=ker A,
Q=ker theta,
```

where every block of `P` has size two and `theta:O->[r]` is surjective.
The two-scale scalar under consideration is

```text
F_(A,theta)(m,n)
 =integral product_(x in O)
    U^(p_(A(x))(m)+p_(theta(x))(n)) f_x dmu.          (0.1)
```

Here the row `p(m)=(p_0(m),...,p_(r-1)(m))` is pairwise separated in
modulus.  By the common-shift invariance of every correlation we normalize
`p_0(m)=0`.  No order `r` mixing is used below.

There are three exact conclusions.

1. The pure-joining annihilation lemma of R-046 has a genuine
   partition-sensitive extension.  If the `theta`-axis is taken first,
   its cluster is a pure `r`-joining on the `Q`-blocks.  Since every
   surjective non-all-two `theta` has a singleton fiber, the subsequent
   `A`-axis kills the centered singleton contribution.  The proof uses
   only mixing through order `r-1`.  It remains valid even when

   ```text
   P meet Q != hat 0.                                (0.2)
   ```

2. This proves the `AH` Fubini order, with `H` innermost.  It does not
   prove the reverse `HA` order.  After the perfect-matching axis is taken
   first, the pure joining has one coordinate for each `P`-pair.  A
   singleton `Q`-fiber is then only one factor inside a moving quadratic
   payload; it is not a singleton coordinate of that joining.  R-046's
   action `R_g lambda` is therefore not type-correct.  R-494 removes the
   case `P meet Q!=hat 0`; the residual case is the fully split corner

   ```text
   P meet Q=hat 0.                                   (0.3)
   ```

3. There is an explicit one-generator operator stress on the bilateral
   shift.  Its centered unitary part is mixing, its top form is symmetric,
   diagonally invariant, and vanishes on every proper face, and its
   partitions satisfy (0.3) and `P join Q=hat 1`.  Nevertheless its
   filtered scalar is exactly

   ```text
   F_(A,theta)(m,n)=epsilon 1_(m<n).                 (0.4)
   ```

   Thus the two iterated limits are `epsilon` and zero.  The stress is not
   a positive moment state and is not an off-diagonal graph limit.  It
   proves that one-`U` commutativity, WOT mixing, all proper-face
   annihilation, and the partition meet/join data alone do not force the
   filtered WAP interchange.  Positivity together with literal graph
   recursion remains additional physical structure.

In particular no positive-density history estimate is inferred here.
The only theorem which tensorizes without a new hypothesis is the
innermost-singleton lemma; moving each positive-density `H` through an
older matching is precisely the unproved `HA` interchange.

---

## 1. The incidence graph and the two Fubini orders

Regard the `Q`-blocks as vertices.  Every two-element `P`-block is an edge
whose endpoints are the `Q`-blocks containing its two occurrences.  Loops
and parallel edges are retained.  Denote this multigraph by

```text
Gamma(P,Q).                                           (1.1)
```

It has `r` vertices, `r` edges, and total degree `2r`.  The elementary
partition identities are

```text
P meet Q=hat 0    iff Gamma(P,Q) has no loops,
P join Q=hat 1    iff Gamma(P,Q) is connected.       (1.2)
```

The degree of the vertex `j` is exactly `|theta^(-1){j}|`.  Consequently,
if `theta` is surjective and its fibers are not all of size two, then
`Gamma(P,Q)` has a vertex of degree one and a vertex of degree at least
three.

For fixed `m`, take a joining cluster of the `theta` row.  Lower-order
mixing makes it a diagonally invariant joining `lambda` on `X^[r]` with
every proper marginal product.  The inner `n` limit of (0.1) is

```text
I_m(lambda)
 =integral_(X^[r]) product_(x in O)
    U^(p_(A(x))(m))f_x(z_(theta(x))) d lambda(z).    (1.3)
```

This is the `AH` order.  Conversely, taking the `A` row first gives a pure
joining `kappa` on the `P`-blocks and leaves

```text
J_n(kappa)
 =integral_(X^[r]) product_(a<r)
   [product_(x in A^(-1){a})
       U^(p_(theta(x))(n))f_x(z_a)] d kappa(z).      (1.4)
```

This is the `HA` order.  Formulas (1.3) and (1.4) look formally symmetric,
but the coordinate partitions of `lambda` and `kappa` are different.
That typing difference is decisive.

---

## 2. A pure-joining leaf lemma

The following is the strongest unconditional two-axis statement obtained
in this audit.

### Theorem 2.1 (singleton leaf annihilation)

Let `r>=5`, let `T` be mixing of every order `<r`, and let `lambda` be a
diagonally `T`-invariant `r`-fold joining all of whose proper marginals are
product.  Let `A:O->[r]` have fibers of size two and let
`theta:O->[r]` be surjective and have a singleton fiber

```text
theta^(-1){v}={x_*}.                                  (2.1)
```

For bounded `f_x`, assume only

```text
integral f_(x_*) dmu=0.                               (2.2)
```

Then, for every pairwise-separated row `p(m)`,

```text
I_m(lambda)->0.                                      (2.3)
```

No condition on `P meet Q` or `P join Q` is required.

#### Proof

Let `a=A(x_*)`, let `y` be the other occurrence in the `P`-block of
`x_*`, and put `w=theta(y)`.  Since (2.1) is a singleton, `w!=v`.
Write

```text
d_j=|theta^(-1){j}|.
```

There is a vertex

```text
u notin {v,w},             d_u<=r-2.                 (2.4)
```

Indeed, otherwise

```text
sum_j d_j
 >=1+1+(r-2)(r-1)
 >2r                                                     (2.5)
```

for `r>=5`, contradicting `sum_j d_j=2r`.

Use diagonal invariance of `lambda` to subtract `p_a(m)` from every time.
Put

```text
q_b(m)=p_b(m)-p_a(m).
```

The entire `v`-coordinate integrand is now the fixed function `f_(x_*)`.
Since the marginal of the other `r-1` coordinates is `mu^(r-1)`, define

```text
Phi(z_(-v))
 =E_lambda(f_(x_*)(z_v) | z_(-v)).                  (2.6)
```

For every proper subset `S` of `[r] minus {v}`,

```text
E(Phi | z_S)=0.                                      (2.7)
```

To verify (2.7), test against a bounded function of `z_S`.  The marginal
of `lambda` on `{v} union S` is product, and (2.2) makes the resulting
integral zero.

The product-space Hoeffding decomposition now puts `Phi` in the full top
tensor space

```text
Phi in tensor_(j!=v) L2_0(mu).                       (2.8)
```

Hence, for every `eta>0`, choose bounded centered functions
`phi_(ell,j)` and a finite sum

```text
Phi_eta=sum_(ell=1)^L product_(j!=v)phi_(ell,j),
||Phi-Phi_eta||_2<eta.                               (2.9)
```

For `j!=v`, group repeated labels inside the `j`-th coordinate and write

```text
G_(j,m)
 =product_(b in S_j) U^(q_b(m)) H_(j,b),             (2.10)
```

where `S_j` is the set of distinct `A`-labels incident with `j`.  A loop
merely makes one `H_(j,b)` the product of two original functions.

Under `mu^(r-1)`, substituting one pure tensor from (2.9) factorizes the
integral exactly as

```text
product_(j!=v) integral phi_(ell,j) G_(j,m) dmu.     (2.11)
```

For the vertex `u` from (2.4), the label `a` is not incident with `u`,
because the edge `a` joins `v` to `w`.  The time family

```text
{0} union {q_b(m):b in S_u}                          (2.12)
```

is pairwise separated.  It has at most

```text
1+|S_u|<=1+d_u<=r-1                                 (2.13)
```

members.  Mixing of order at most `r-1` therefore gives

```text
integral phi_(ell,u) G_(u,m) dmu
 ->(integral phi_(ell,u)dmu)
      product_(b in S_u)integral H_(u,b)dmu
 =0.                                                 (2.14)
```

All other factors in (2.11) are uniformly bounded.  Thus every term in
(2.9) tends to zero.  Finally,

```text
|integral (Phi-Phi_eta) product_(j!=v)G_(j,m)dmu^(r-1)|
 <=eta product_(x!=x_*)||f_x||_infinity.             (2.15)
```

Let first `m` and then `eta` tend to their limits.  This proves (2.3).
QED.

### Corollary 2.2 (the `AH` iterated limit)

Suppose the inner `theta` limits in (0.1) exist, or pass to a common
joining subsequence on which they exist.  If `theta` is surjective and
non-all-two, choose a singleton occurrence `x_*`.  If its observable is
centered, then

```text
lim_m lim_n F_(A,theta)(m,n)=0,                      (2.16)
```

where `n` is the inner limit.

#### Proof

Every graph cluster of the `theta` row has all proper marginals product,
because every proper coordinate family has size `<r`.  One joining
subsequence represents all fixed outer indices `m`.  Formula (1.3) then
applies, and Theorem 2.1 gives (2.16).  Since any existing inner scalar
limit is unchanged on the joining subsequence, no subsequential value was
substituted for an ordinary iterated limit.  QED.

The theorem is a blow-up version of R-046 Lemma 2.1: the first cluster
coordinate may contain several occurrence factors.  The singleton fiber
provides one literal fixed coordinate after rerooting, and the full-top
conditional density supplies the product factorization needed to find a
lower-order mixed vertex.

---

## 3. Why the same proof does not reverse the limits

Take the matching axis first.  Its cluster `kappa` has coordinates indexed
by the `P`-blocks, and (1.4) can be written

```text
J_n(kappa)=integral product_(a<r) g_(a,n)(z_a)d kappa,

g_(a,n)
 =product_(x in A^(-1){a})U^(p_(theta(x))(n))f_x.    (3.1)
```

If `P meet Q=hat 0`, every `g_(a,n)` is a product at two distinct escaping
times.  A singleton `Q`-fiber says that one of these two factors uses a
time not used in any other `g_(b,n)`.  It does **not** say that one
`kappa`-coordinate is a fixed singleton function.  After rerooting that
time, the corresponding coordinate still contains its second moving
factor.

Disintegrating `kappa` over the other `r-1` coordinates gives a bounded
top operator

```text
V_kappa:L2(mu^(r-1))->L2(mu).                        (3.2)
```

and (3.1) becomes a moving pairing

```text
<g_(a,n),V_kappa tensor_(b!=a)g_(b,n)>.              (3.3)
```

Lower-order mixing makes each fixed-test quadratic payload weakly small
in the relevant centered cases.  It gives no norm convergence in (3.3),
and the top operator need not be compact.  Replacing the moving vector on
either side by its weak limit is the forbidden synchronized pairing.

R-046 Lemma 2.1 applies only when the second axis moves every coordinate of
`kappa` as a whole.  In partition language this requires `theta` to be
constant on every `P`-block.  For two partitions with `r` blocks this is

```text
P<=Q, hence P=Q,                                      (3.4)
```

the all-two rather than the non-all-two case.  Thus invoking R-046 on
(3.1) would silently replace split quadratic payloads by whole-coordinate
translates.

There is one additional physical identity.  R-494 proves that if even one
`P`-edge is a loop in `Gamma(P,Q)` and `theta` is nonconstant, the `HA`
coefficient vanishes after rerooting and applying the forward face
identity.  Hence the residual physical case satisfies

```text
P meet Q=hat 0.                                      (3.5)
```

Equations (3.2)--(3.3) are exactly R-494's fully transverse cochannel
corner.  The leaf theorem of Section 2 does not constrain that corner.

There is a sharp conditional statement which identifies the missing
operator regularity.

### Proposition 3.1 (compact transverse operator would kill `HA`)

Assume (3.5), assume that every `f_x` is centered, and let `V_kappa` be
the conditional operator in (3.2).  If its top compression

```text
P_0 V_kappa P_top:
 tensor_(b!=a)L2_0(mu)->L2_0(mu)                    (3.6a)
```

is compact, then

```text
J_n(kappa)->0.                                       (3.6)
```

#### Proof

Every pair payload `g_(a,n)` in (3.1) converges weakly to zero in `L2`.
Indeed, testing it against a bounded fixed function uses at most three
pairwise-separated time groups, and mixing of order at most three factors
the correlation; one centered remote mean makes the result zero.  Approximate
an arbitrary `L2` test by bounded functions.  It follows on elementary
tensors, and then by density, that

```text
tensor_(b!=a)g_(b,n) ->0 weakly in L2(mu^(r-1)).     (3.7)
```

The means of all `g_(b,n)` tend to zero as well.  Expand every payload
into its mean and centered part.  Since every proper marginal of `kappa`
is product, all terms outside the full top tensor are product terms and
contain a scalar mean tending to zero.  On the remaining term,
compactness of (3.6a) sends the centered version of (3.7) to norm
convergence.  Pairing with the uniformly `L2`-bounded `g_(a,n)` proves
(3.6).  QED.

This condition is not supplied by pure proper marginals.  A pure joining
operator may contain an isometric top corner, as in parity and hard-secret
models.  In fact a compact intertwiner between the relevant mixing
representations has no nonzero continuous-spectrum isometric part.  Thus
Proposition 3.1 is a useful exact sufficient condition, not a consequence
of R-046 or an available physical hypothesis.

---

## 4. A connected, fully split one-`U` operator stress

This section shows that the missing filtered interchange is not a theorem
of the preceding operator and partition data.

### 4.1 The partitions

Let

```text
A(i,epsilon)=i.                                      (4.1)
```

Define `theta` by

```text
theta(i,0)=i,

theta(0,1)=1,
theta(1,1)=0,
theta(2,1)=0,
theta(i,1)=i-1                  for 3<=i<r.           (4.2)
```

Every `A`-edge is split by `theta`.  The fiber degrees of `theta` are

```text
(3,2,2,...,2,1).                                     (4.3)
```

The incidence graph consists of a double edge between `0` and `1`, the
edge `2--0`, and the path

```text
3--2--...--(r-1).                                    (4.4)
```

It is connected and loopless.  Therefore

```text
P meet Q=hat 0,             P join Q=hat 1,          (4.5)
```

and `theta` is a surjective non-all-two letter of the exact residual type.

### 4.2 One mixing unitary and the scale row

Let

```text
H=direct_sum_(x in O) ell2(Z;R),
U=direct_sum_(x in O) S,                             (4.6)
```

where `S e_k=e_(k+1)` is the bilateral shift.  Thus

```text
U^q->0 in WOT                  as |q|->infinity.     (4.7)
```

Adjoin a fixed constant vector if desired; on the centered subspace (4.7)
is the ordinary mixing operator law.  Let `h_x=e_(0,x)` in the `x`-th
track.

Put

```text
M_k=(2r+1)^(2^k),              p_i(k)=iM_k.          (4.8)
```

The row is pairwise separated.  For `m!=n`, the ratio between `M_m` and
`M_n` is larger than `2r`; hence the distinct coefficient pairs
`(A(x),theta(x))` also give distinct combined times

```text
t_x(m,n)=A(x)M_m+theta(x)M_n.                        (4.9)
```

This last injectivity is not needed for boundedness, but confirms that the
hostile sector is not supported on occurrence collisions.

### 4.3 The invariant top form

Split the occurrence labels into two sets of size `r`:

```text
L={(0,0)} union {(i,1):1<=i<r},
R=O minus L.                                         (4.10)
```

For `k in Z`, define unit tensors

```text
a_(m,n,k)=tensor_(x in L)e_(t_x(m,n)+k,x),
b_(m,n,k)=tensor_(x in R)e_(t_x(m,n)+k,x).           (4.11)
```

Both families are orthonormal and their indices are unique.  On the left,
the `(0,0)` coordinate gives `k`, the `(1,1)` coordinate gives `M_m+k`,
and the `(3,1)` coordinate gives `3M_m+2M_n+k`.  On the right,

```text
t_(0,1)=M_n+k,
t_(1,0)=M_m+M_n+k,
t_(2,0)=2M_m+2M_n+k,                                (4.12)
```

so their differences recover `M_m`, `M_n`, and then `k`.

Define the partial isometry

```text
V a_(m,n,k)=b_(m,n,k)       if m<n,
V=0                         on the orthogonal complement.     (4.13)
```

If `U_L=U^(tensor r)` and `U_R=U^(tensor r)` on the indicated track
tensors, then

```text
V U_L=U_R V,                                         (4.14)
```

because both sides replace `k` by `k+1`.

Let `P_x` be the projection onto the `x`-th shift track and define the
labeled real multilinear form

```text
tau_0((f_x)_(x in O))
 =<V tensor_(x in L)P_x f_x,
       tensor_(x in R)P_x f_x>.                     (4.15)
```

Symmetrize it over all occurrence slots:

```text
tau=sum_(pi in Sym(O)) tau_0((f_(pi(x)))_(x in O)). (4.16)
```

This is a bounded symmetric `2r`-linear form.  On the specially tracked
inputs below, every summand except the identity permutation is zero.
Equation (4.14) gives exact diagonal invariance of `tau`.

To record the proper-face laws, work on `R1 direct_sum H` and set, at
arity `2r`,

```text
Lambda(f_1,...,f_(2r))
 =product_i <f_i,1>+epsilon tau(P_0f_1,...,P_0f_(2r)),  (4.17)
```

while every lower-arity moment is the product of the means.  Inserting a
constant into (4.17) kills the top term.  Thus every proper centered face
vanishes, exactly as for a pure top interaction.  The family is symmetric,
bounded, and diagonally `U`-invariant.

It is intentionally only an operator moment family: (4.17) is not asserted
positive on squares and need not arise from multiplication on a
probability space.

### Proposition 4.1 (hostile filtered matrix)

For the centered track vectors `h_x`,

```text
Lambda((U^(t_x(m,n))h_x)_(x in O))
 =epsilon 1_(m<n).                                  (4.18)
```

Consequently

```text
lim_m lim_n F(m,n)=epsilon,
lim_n lim_m F(m,n)=0,                                (4.19)
```

where in the first display `n` is the inner limit and in the second `m`
is the inner limit.

#### Proof

The left tensor in (4.15) is `a_(m,n,0)` and the right tensor is
`b_(m,n,0)`.  Formula (4.13) gives (4.18).  Track orthogonality removes all
nonidentity summands in (4.16).  For fixed `m`, eventually `m<n`; for
fixed `n`, eventually `m>n`.  This proves (4.19).  QED.

The stress preserves more than a bare scalar counterarray: one bilateral
generator supplies every time, the powers commute before limits, the
centered unitary is mixing, the combined occurrence times are separated,
the form is symmetric and diagonally invariant, and every proper face is
product at the formal moment level.  What it omits is exactly positivity
and singular off-diagonal graph provenance.  Therefore those properties
cannot be discarded in a future proof of the filtered interchange.

---

## 5. Consequences for dense exceptional histories

R-499 and R-501 show that a surviving history must contain a positive
density of nonconstant non-all-two letters.  Theorem 2.1 kills such a
letter when it is innermost relative to the current pure cluster.  It does
not assign a loss to the same letter after an older all-two matching has
formed a transverse pair payload.

Applying Theorem 2.1 independently at each exceptional axis would require
moving that axis through the chronological word.  Proposition 4.1 shows
that this move is not licensed by:

```text
one-generator commutativity,
WOT mixing on centered vectors,
all proper-face annihilation,
P meet Q and P join Q,
or ordinary boundedness of the top form.             (5.1)
```

R-494's physical face identities add monochromatic-edge deletion but leave
the fully transverse corner (3.3).  Hence no factor smaller than one can be
multiplied over the positive-density `H` positions on the basis of the
present two-axis theorem.  A valid continuation must establish a positive
Markov/graph-recursive restriction on the fully transverse top operator,
or a filtered double-limit theorem which uses that origin and is false in
the operator model of Section 4.

---

## 6. Registry verdict

1. **Proved lemma.**  A pure `r`-joining blown up along a surjective
   non-all-two partition is killed by a subsequent matching row whenever
   the singleton occurrence is centered.  The exact lower-order budget is
   at most `r-1`; arbitrary signs and loops are allowed.
2. **Exact partition range.**  `P meet Q=hat 0` means fully split and
   `P join Q=hat 1` means connected.  R-494 reduces the physical `HA`
   problem to the fully split case, and the connected unicyclic example
   (4.2) shows that no further lattice factorization is automatic.
3. **Unresolved step.**  Prove that the reverse `HA` scalar (1.4) vanishes
   or that its two filtered Fubini orders agree.  This requires control of
   a same-stage pairing of moving quadratic payloads through the pure
   joining operator (3.2).
4. **Strength.**  The missing filtered interchange is not implied by the
   listed partition, unitary, commutativity, or proper-face axioms; the
   one-`U` strict-order model proves this exactly.  A theorem using
   positivity plus literal off-diagonal graph recursion would be strictly
   stronger and remains a legitimate route.
5. **No density upgrade.**  The singleton leaf theorem is chronological,
   not a commutable per-letter contraction.  It cannot yet be multiplied
   over R-499's positive-density exceptional set.

Status: completed audit and proved one-sided partition-sensitive
annihilation.  The positive-density fully transverse `HA` sector remains
the physical frontier.
