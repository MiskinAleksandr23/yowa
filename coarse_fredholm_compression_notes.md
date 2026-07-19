# R-078: coarse Fredholm corners of a homogeneous bad row

## 0. Verdict

There is a clean operator consequence of a homogeneous least-bad row, but
it does not annihilate the row.

For a least bad triple, after writing the remote times as `(a_m,b_m)` and
putting

```text
x_m=U^(a_m)g,              y_m=U^(b_m)h,
q_m=conjugate(x_m)y_m,
```

one may first take `q_m -> p` weak-star and then thin superlacunarly.  Given
any prescribed countable unital star algebra `A_0` of bounded functions, the
thinning can be made so that both `(x_m)` and `(y_m)` are Riesz sequences and,
simultaneously for every `f in A_0`,

```text
V* M_f W = (integral f p dmu) I + S_f,       S_f in S_1.       (0.1)
```

Here `V,W:l^2->L^2(X)` are the (Gram-normalized) synthesis maps.  The
ordinary two same-side compressions can be selected at the same time:

```text
V* M_f V = (integral f dmu) I + S_f^V,
W* M_f W = (integral f dmu) I + S_f^W,       S_f^V,S_f^W in S_1.  (0.2)
```

For a homogeneous bad row, `integral p=0` but
`integral Gp=rho!=0` for the anchored sign `G`.  Thus `V*W` is trace class,
whereas `V*M_GW` is Fredholm of index zero.  In the Calkin algebra the cross
corner is the scalar functional

```text
alpha(f)=[V*M_fW]=lambda(f)1,       lambda(f)=integral fp.      (0.3)
```

This is a **corner**, not a representation.  Its products insert either the
partial isometry `WV*` or, after alternating with the reverse corner, a
range projection.  The omitted-range leakage is generally noncompact.  In
particular `M_G^2=I`, simultaneous reverse compression, one-dimensional
coarse geometry, property A, and mixing of the crossed-product inclusion do
not imply `lambda=0`.  If Calkin multiplicativity of `alpha` were separately
proved for all products, then `lambda(1)=0` would immediately force
`lambda=0`; that assertion is not supplied by compression and is already a
theorem-strength diagonal-promotion statement.

The construction extends verbatim to an arbitrary least failed order `r`
after splitting the `r-1` remote roles into two nonempty blocks.  The
nonempty condition is essential: it makes each moving block plus one fixed
test an order at most `r-1` correlation.  The exact Riesz conclusion uses
the fixed-sign normal form; for arbitrary bounded role functions a block
product need not have a norm bounded away from zero.

## 1. Least-bad setup and a type-correct split

Let `(X,mu,T)` be a mixing probability-preserving automorphism and let `U`
be its Koopman unitary.  Assume `r>=3` is the least failed mixing order.  In
the homogeneous fixed-sign normal form there are centered real signs

```text
G_0,...,G_(r-1),          G_j^2=1,       integral G_j=0,       (1.1)
```

and tuples, normalized by a common translation,

```text
n_0(m)=0,
min_(i<j)|n_i(m)-n_j(m)| -> infinity,                       (1.2)
integral product_(j=0)^(r-1) U^(n_j(m))G_j dmu -> rho!=0.   (1.3)
```

Nothing below requires the times to be positive or ordered.  Since there
are finitely many roles, a permutation may be frozen after a subsequence if
an ordering is desired, but the proof only uses absolute differences.

Put `R={1,...,r-1}` and choose a genuine split

```text
R=E disjoint_union F,          E,F both nonempty.             (1.4)
```

Define

```text
x_m=product_(j in E) U^(n_j(m))G_j,
y_m=product_(j in F) U^(n_j(m))G_j,
q_m=x_my_m.                                                (1.5)
```

All three functions in (1.5) are signs.  After a subsequence the unit ball
of `L^infinity` is weak-star sequentially compact on a standard probability
space, so

```text
q_m -> p weak-star in L^infinity,       ||p||_infinity<=1.  (1.6)
```

Lower-order mixing gives

```text
integral p=0,              integral G_0 p=rho.             (1.7)
```

Indeed, `q_m` is the product of `r-1` pairwise separated centered roles,
and (1.3) is its pairing with `G_0`.

### Lemma 1.1 (both split blocks are weakly null)

The sequences `(x_m)` and `(y_m)` converge weakly to zero in `L^2(mu)`.

**Proof.**  Test `x_m` against a fixed bounded `z`.  The resulting
correlation has the one fixed cluster `z` and `|E|` separated moving roles.
Since `F` is nonempty,

```text
|E|+1 <= r-1.
```

Least-order minimality therefore factors the limit as
`(integral z) product_(j in E)(integral G_j)=0`.  Bounded functions are
dense in `L^2`, and the `x_m` have norm one, so the assertion holds for
every `L^2` test.  The proof for `y_m` is identical.  `square`

For `r=3`, take `E={1}`, `F={2}`.  Then (1.5) is precisely

```text
x_m=U^(a_m)g,             y_m=U^(b_m)h.                   (1.8)
```

The split proof, rather than an appeal to uncontrolled threefold mixing,
is what will make every **off-diagonal** matrix coefficient small.

### Superlacunary thinning

Let

```text
D_m=min_(i<j)|n_i(m)-n_j(m)|,
R_m=max_j |n_j(m)|.
```

Since `D_m->infinity`, any recursive selection may additionally impose

```text
D_(m_k) > 2^k (1+sum_(l<k) R_(m_l)).                      (1.9)
```

Thus all old-to-new time differences escape faster than every prescribed
previous finite scale.  This is the only meaning of superlacunarity used
below.  It supplies no uniform mixing rate and is not used to replace the
fixed-observable quantifiers in Lemma 1.1.

## 2. Exact simultaneous Riesz and trace-class selection

The useful selection fact is abstract.

### Theorem 2.1 (two-sided multiplier gliding hump)

Let `x_m,y_m` be weakly null unit vectors in a Hilbert space of the form
`L^2(X,mu)`.  Suppose

```text
q_m=conjugate(x_m)y_m -> p weak-star in L^infinity.        (2.1)
```

Let `A_0={f_1,f_2,...}` be any countable family in `L^infinity`, with
`f_1=1`.  There is a subsequence, still indexed by `m`, such that:

1. the Gram errors are trace class and may be made arbitrarily small:

   ```text
   X*X-I in S_1,       Y*Y-I in S_1,
   ||X*X-I||+||Y*Y-I||<1/2;                              (2.2)
   ```

   here `Xe_i=x_i`, `Ye_i=y_i`;

2. for every `f in A_0`,

   ```text
   X*M_fY-lambda(f)I in S_1,
   lambda(f)=integral fp dmu;                             (2.3)
   ```

3. if `|x_m|=|y_m|=1` almost everywhere, the same selection gives

   ```text
   X*M_fX-tau(f)I in S_1,
   Y*M_fY-tau(f)I in S_1,
   tau(f)=integral f dmu.                                 (2.4)
   ```

The subsequence may simultaneously obey (1.9) and any other finite
lower-bound requirement on its next original index.

**Proof.**  At stage `n`, only the earlier labels `i<n` and the first `n`
functions are involved.  Weak nullity gives, for each such `i,k`,

```text
<x_i,M_(f_k)y_m> ->0,       <x_m,M_(f_k)y_i> ->0,         (2.5)
<x_i,x_m> ->0,              <y_i,y_m> ->0.                (2.6)
```

For example, the first limit in (2.5) tests `y_m` against the fixed vector
`M_(conjugate(f_k))x_i`; the second tests `x_m` against the fixed vector
`M_(f_k)y_i`.  If (2.4) is requested, the two analogous same-side
multiplier coefficients also tend to zero.

Weak-star convergence gives

```text
<x_m,M_(f_k)y_m> -> integral f_kp.                        (2.7)
```

For sign vectors the same-side diagonal is exactly
`<x_m,M_(f_k)x_m>=integral f_k`, and similarly for `y_m`.

Choose the new original index so far out that (2.5)--(2.7), (2.6), and all
geometric requirements hold with bounds, say,

```text
epsilon 2^(-n-i-k-6)       (i<n, k<=n)
```

and make the diagonal error in (2.7) at most
`epsilon 2^(-n-k-6)`.  For any fixed `k`, the uncontrolled pairs with both
indices below `k` form a finite matrix.  Every remaining entry is absolutely
summable.  A matrix `(c_ij)` with `sum_ij |c_ij|<infinity` is trace class,
because it is the absolutely convergent nuclear sum
`sum_ij c_ij |e_i><e_j|`.  This proves (2.2)--(2.4).  Taking `epsilon`
small gives the displayed operator-norm bound and hence the Riesz lower
bound.  `square`

Applied after (1.6), Theorem 2.1 proves the promised exact Riesz-subsequence
statement from lower-order mixing.  Notice the quantifier: only finitely
many fixed multipliers are imposed at each stage.  There is no supremum over
moving multipliers.

## 3. Gram normalization, the Calkin corner, and exact orthogonalization

From (2.2), `X*X` and `Y*Y` are positive and invertible.  Set

```text
V=X(X*X)^(-1/2),          W=Y(Y*Y)^(-1/2).               (3.1)
```

Then `V,W:l^2->L^2(X)` are isometries.  Functional calculus for a
trace-class perturbation of the identity gives

```text
(X*X)^(-1/2)-I in S_1,
(Y*Y)^(-1/2)-I in S_1.                                  (3.2)
```

The ideal property therefore preserves (2.3)--(2.4):

```text
V*M_fW=lambda(f)I mod S_1,                               (3.3)
V*M_fV=W*M_fW=tau(f)I mod S_1.                           (3.4)
```

In particular, (1.7) and `f=1` give

```text
C=V*W in S_1.                                           (3.5)
```

By starting sufficiently far out and choosing the summability tolerances
small, one may arrange `||C||<1`.  Let `P=VV*` and put

```text
W_perp=(I-P)W (I-C*C)^(-1/2).                            (3.6)
```

Then

```text
W_perp*W_perp=I,              V*W_perp=0,                (3.7)
W_perp-W is compact (indeed trace class as a map from l^2). (3.8)
```

Thus every Calkin formula is unchanged if `W` is replaced by `W_perp`, and
the two ranges can be made exactly orthogonal.

There are two different correct readings of “`A^1=0`”:

- for the literal orbit-vector synthesis maps, `A_1=V*W` is trace class,
  so `[A_1]=0` in the Calkin algebra;
- after the compact perturbation (3.6), `A_1=0` as an actual operator, but
  the columns of `W_perp` are no longer literal individual orbit products.

Claiming both literal orbit columns and exact zero without the perturbation
would be an unjustified strengthening.

Let `pi:B(l^2)->Q(l^2)` be the Calkin quotient.  For `f in A_0`, define

```text
alpha(f)=pi(V*M_fW)=lambda(f)1,
lambda(f)=integral fp.                                   (3.9)
```

If `A_0` is a countable unital star algebra, (3.9) extends in norm to its
separable uniform closure `A=C*(A_0)`.  On a standard probability space one
may choose `A_0` from a countable generating Boolean algebra (and adjoin the
finitely many role signs); it is dense in every finite `L^p`, while `A` is a
separable abelian C-star algebra.

This does **not** produce (3.9) for all of `L^infinity`.  Weak-star
convergence controls the diagonal for every fixed `f`, but compactness of
the infinite off-diagonal matrix is stable under uniform, not merely `L^1`
or `L^2`, approximation.  A nonatomic `L^infinity` has no countable
norm-dense family.  Any all-`L^infinity` version is an additional
simultaneous-uniformity hypothesis.

Whenever `lambda(f)!=0`, (3.3) says that `V*M_fW` is Fredholm of index zero.
For the anchored sign,

```text
lambda(G_0)=rho!=0,                                     (3.10)
```

so the bad row produces a genuine Fredholm cross corner even though the
unit cross corner vanishes in the Calkin algebra.

## 4. Complete product and leakage ledger

Replace `W` by (3.6) and keep the notation `W`.  Thus `V,W` are isometries
with orthogonal ranges.  Put

```text
P=VV*,             Q=WW*,
C_f^V=V*M_fV,      C_f^W=W*M_fW,
A_f=V*M_fW,        B_f=W*M_fV.                           (4.1)
```

For real `p`, the reverse corner has the same Calkin scalar:

```text
pi(B_f)=overline(lambda(conjugate(f)))1=lambda(f)1.       (4.2)
```

### 4.1 Same-side compression

The exact identities are

```text
C_(fg)^V-C_f^V C_g^V = V*M_f(I-P)M_gV,                  (4.3)
C_(fg)^W-C_f^W C_g^W = W*M_f(I-Q)M_gW.                  (4.4)
```

The right sides are the leakage through the complementary range.  Their
Calkin classes are

```text
[V*M_f(I-P)M_gV] = (tau(fg)-tau(f)tau(g))1,              (4.5)
[W*M_f(I-Q)M_gW] = (tau(fg)-tau(f)tau(g))1.              (4.6)
```

Thus even the positive unital same-side compressions are not
multiplicative.  For a centered sign `G`,

```text
[C_G^V]=0,       C_1^V=I,
[V*M_G(I-P)M_GV]=1.                                     (4.7)
```

The entire sign square may escape the compressed range.

### 4.2 Type-correct alternating cross products

The cross corner `A_f` maps `W`-coordinates to `V`-coordinates; the reverse
corner `B_g` maps back.  Their type-correct products are

```text
C_(fg)^V-A_fB_g = V*M_f(I-Q)M_gV,                       (4.8)
C_(fg)^W-B_fA_g = W*M_f(I-P)M_gW.                       (4.9)
```

Consequently

```text
[V*M_f(I-Q)M_gV]
   =(tau(fg)-lambda(f)lambda(g))1,                       (4.10)
```

and the analogous formula holds on the `W` side.  Taking `f=g=G_0` gives

```text
[A_G B_G]=rho^2 1,
[V*M_G(I-Q)M_GV]=(1-rho^2)1.                            (4.11)
```

This is the exact missing mass in the tempting use of `M_G^2=I`.

If one forgets the source and target labels and forms `A_fA_g` on the
abstract copy of `l^2`, the exact formula is instead

```text
A_fA_g=V*M_f (WV*) M_gW,                                (4.12)
A_(fg)-A_fA_g=V*M_f(I-WV*)M_gW.                         (4.13)
```

Here `WV*` is a partial isometry, not a projection.  Equation (4.13) is not
the compression formula (4.8), and treating it as one is a type error.

### 4.3 The honest two-corner completely positive map

Let

```text
R:l^2 direct_sum l^2 -> L^2(X),       R(xi,eta)=Vxi+Weta,
S=RR*=P+Q.                                                (4.14)
```

Since the ranges are orthogonal, `R` is an isometry.  The map

```text
Phi(f)=R*M_fR                                             (4.15)
```

is unital completely positive.  In `M_2(Q(l^2))`,

```text
[Phi(f)] = D(f) tensor 1,
D(f)=[[tau(f),lambda(f)],[lambda(f),tau(f)]]              (4.16)
```

for the real-sign setup.  Positivity of (4.16) for `f>=0` gives only

```text
|lambda(f)|<=tau(f),                                     (4.17)
```

which is the already-known bound `|p|<=1`.

The exact block leakage is

```text
Phi(fg)-Phi(f)Phi(g)=R*M_f(I-S)M_gR.                     (4.18)
```

Its Calkin class is `(D(fg)-D(f)D(g)) tensor 1`.  Entry by entry this is

```text
[[ tau(fg)-tau(f)tau(g)-lambda(f)lambda(g),
   lambda(fg)-tau(f)lambda(g)-lambda(f)tau(g) ],
 [ lambda(fg)-lambda(f)tau(g)-tau(f)lambda(g),
   tau(fg)-lambda(f)lambda(g)-tau(f)tau(g) ]].           (4.19)
```

For the centered anchored sign,

```text
D(G)=[[0,rho],[rho,0]],
D(1)-D(G)^2=(1-rho^2)I_2.                               (4.20)
```

Thus even the honest UCP block compression records the defect as a
noncompact complementary-channel projection.  No product has been silently
identified with a compressed product.

## 5. Which extra structures do and do not force `lambda=0`

### 5.1 Multiplicativity would suffice, but is not proved

If one separately knew

```text
alpha(fg)=alpha(f)alpha(g)       for all f,g in A,        (5.1)
```

then `lambda` would be multiplicative.  Since `lambda(1)=0`,

```text
lambda(f)=lambda(1f)=lambda(1)lambda(f)=0.               (5.2)
```

Equivalently, applying (5.1) to the sign would give
`lambda(G)^2=lambda(1)=0`.  But (4.10), (4.13), and (4.19) compute precisely
why compression does not imply (5.1).  Proving the relevant leakage compact
would already kill `rho` and hence has the strength of the desired
least-order conclusion.

### 5.2 One-dimensional coarse geometry and property A

Place the selected labels on `N`, or at their superlacunary integer times.
Subsets of `Z` (and the finite-product placements needed for a split) have
property A.  Formula (3.3) is stronger than any ghost conclusion:

```text
A_f-lambda(f)I in S_1 subset K.                          (5.3)
```

If `lambda(f)=0`, property A is consistent with compactness of this ghost.
If `lambda(f)!=0`, the constant diagonal `lambda(f)I` is not a ghost.
Property A has no rule relating the diagonal of `A_f` to that of `A_1`.
In particular `A_1` compact and `A_G` Fredholm coexist inside the
unitization of the compact operators, which is contained in every relevant
uniform Roe algebra.  There is no coarse index obstruction: every nonzero
scalar-plus-compact operator here has Fredholm index zero.

### 5.3 Crossed-product mixing inclusion

Mixing of `T` is equivalent to mixing of

```text
B=W*(u) subset L^infinity(X) crossed_product_T Z.
```

It makes each fixed two-letter coefficient operator compact.  The recursive
step in Theorem 2.1 uses exactly this separate compactness with the old row
held fixed.  The synchronized diagonal `i=j` is retained as `lambda(f)`.
Neither inclusion mixing nor compactness of every fixed coefficient map is
joint compactness for the moving outer products, so it gives no control of
the leakage projections in (4.8) or (4.18).  Promoting it to such joint
control is the same invalid uniform-moving-observable step exposed by the
diagonal kernel `delta_(ij)`.

For the triple one may also select, for every fixed integer `k`,

```text
[V*U^kV]=<g,U^kg>1,       [W*U^kW]=<h,U^kh>1,
[V*U^kW]=0.                                             (5.4)
```

These scalar positive-definite coefficients are states of `C*(Z)`, not
characters in general.  Hence even adjoining the distinguished powers of
the crossed-product unitary does not make the compressed map covariant or
multiplicative.

### 5.4 All multipliers and simultaneous reverse corners

Assuming (3.3) for every `f in L^infinity` would improve the quantifier but
would still only give the bounded linear functional `lambda(f)=integral fp`.
The finite-channel model in Section 6 realizes the formulas for its entire
abelian multiplication algebra and has `lambda!=0`.

Likewise, the reverse formula (4.2) merely supplies the other off-diagonal
corner of the UCP matrix (4.16).  Alternating the two corners produces the
projection `Q` or `P`, and (4.10) leaves a noncompact complement.  Reverse
compression therefore makes the bookkeeping type-correct; it does not make
the individual cross corner a representation.

## 6. Exact parity and scattering tests

These are operator tests, not claimed dynamical counterexamples.  They show
that no conclusion using only the displayed compression identities can kill
`lambda`.

### 6.1 The two-channel parity model

Let `K=l^2(N)`, `H=K tensor C^2`, and let the two-point multiplication
algebra act by

```text
M_(a,b)=I_K tensor diag(a,b).
```

Put

```text
v=(1,1)/sqrt(2),       w=(1,-1)/sqrt(2),
Vxi=xi tensor v,       Wxi=xi tensor w.                  (6.1)
```

Then, exactly,

```text
V*W=0,
V*M_(a,b)W=((a-b)/2)I,
V*M_(a,b)V=W*M_(a,b)W=((a+b)/2)I.                        (6.2)
```

For the multiplication sign `G=(1,-1)`,

```text
M_G^2=I,       M_Gw=v,       M_Gv=w,
A_1=0,         A_G=B_G=I.                                (6.3)
```

Thus the cross functional is the nonzero zero-unital functional
`lambda(a,b)=(a-b)/2`.  The full two-corner block compression is the original
multiplication representation in the parity basis, while either individual
off-diagonal corner is not a representation.  Replicating the block over
`N` makes every matrix a scalar operator in the uniform Roe algebra of a
property-A one-dimensional space.

### 6.2 An arbitrary scattering amplitude and its leakage

In the `V,W` channel basis, every `0<=rho<=1` occurs in the selfadjoint
unitary scattering matrix

```text
G_rho=[[sqrt(1-rho^2),rho],
       [rho,-sqrt(1-rho^2)]],        G_rho^2=I.           (6.4)
```

It is unitarily diagonalizable, hence is a two-point multiplication sign in
its eigenbasis.  With `P=diag(1,0)` and `Q=diag(0,1)`,

```text
P G_rho Q G_rho P=rho^2 P,
P G_rho(I-Q)G_rho P=(1-rho^2)P.                          (6.5)
```

Equation (6.5) is the finite-dimensional version of (4.11).

To match also the dynamical same-side scalars `tau(G)=0`, use four channels.
Let `G=diag(1,1,-1,-1)` and

```text
v=(e_1+e_3)/sqrt(2),
w=(rho e_1+sqrt(1-rho^2)e_2
   -rho e_3+sqrt(1-rho^2)e_4)/sqrt(2).                  (6.6)
```

Then `v,w` are orthonormal and

```text
<v,Gv>=<w,Gw>=0,       <v,Gw>=rho.                      (6.7)
```

For the whole abelian algebra `C*(G)={aI+bG}` its replicated compression is

```text
C_(aI+bG)^V=C_(aI+bG)^W=aI,
A_(aI+bG)=B_(aI+bG)=b rho I.                            (6.8)
```

The complementary two channels carry exactly `(1-rho^2)I` of (4.20).
This realizes all same-side, reverse, sign, positivity, multiplication, and
leakage formulas with `lambda!=0`.

## 7. Arbitrary order and limitations of the extension

For every `r>=3`, the nontrivial split (1.4) gives weakly null sign blocks,
the common diagonal product `q_m`, and hence Theorem 2.1.  The off-diagonal
entry

```text
<x_i,M_fy_j>,          i fixed, j->infinity,             (7.1)
```

is an order `|F|+1<=r-1` correlation after `fx_i` is treated as one fixed
observable.  The reverse orientation is order `|E|+1<=r-1`.  This is the
complete order ledger.  No correlation of order `2r-2` is invoked.

The following extensions would be ill-typed or unjustified.

1. If one split block is empty, the other block plus a fixed test has order
   `r`; Lemma 1.1 is no longer available.
2. For arbitrary bounded homogeneous role functions, a multi-role block
   product need not have norm one or even a positive limiting norm.  The
   Riesz conclusion therefore uses signs.  At `r=3`, singleton blocks retain
   the fixed norms of `g,h`, so normalization works without the sign
   hypothesis when both are nonzero.
3. Negative times cause no problem: (1.2), Lemma 1.1, and the recursive
   selection use absolute differences and the two-sided Koopman unitary.
4. Superlacunarity makes distinct selected rows geometrically remote but
   does not turn a moving block into a fixed observable uniformly over the
   other row.  The proof uses only finite-stage recursion.
5. The compact orthogonalization (3.6) preserves the Calkin data but not the
   literal one-row orbit provenance of each column.  Any argument returning
   from the orthogonalized channels to an exact row identity must account for
   that loss.

## 8. Cross-checks with the existing operator and gliding-hump routes

### R-051

R-051 proves that the full multiplication form is represented on trace
class but that `M_f` is noncompact on nonatomic `L^2`, and that coordinate
Hilbert factorizations do not provide a global Toeplitz Hilbertization.  The
present construction does not contradict this: it compresses to two
sequence-specific Riesz subspaces after a gliding-hump thinning.  Its
scalar-plus-compact corner gives no Hilbert representation of the whole
configuration group and no bound on the Toeplitz kernel.

### R-055

R-055's complementary splice produces two weakly null families with a
sparse diagonal cross Gram matrix.  Equation (3.3) is the multiplier-valued
and trace-class-stabilized version of that same diagonal selector.  Passing
to the Calkin algebra preserves the diagonal as `lambda(f)I`; it does not
standardize the selector into a fixed orbit template.  The parity model
(6.1) is the exact two-channel form of the R-055 WAP marker.

### R-073

R-073 warns that compression powers are not powers of a compression unless
the subspace is reducing, and distinguishes oriented products from positive
Gram products.  The ledger (4.3)--(4.20) is the corresponding calculation
here: the oriented cross square inserts `WV*`, the type-correct alternating
product inserts `Q`, and the UCP dilation inserts `P+Q`.  None equals the
identity without a proved reducing/multiplicative-domain statement.

### R-076

At the time of this audit, `R-076` occurs only as an orphan reservation in
the registry's portfolio sentence; there is no `R-076` entry or detailed
note to inspect.  Therefore no lemma from R-076 is used or claimed to be
cross-checked here.  In particular, the mere phrase “conditional-information
elimination” cannot be imported as a theorem about the Fredholm corner.
The available corner data remain only the two same-side states, the signed
density `p`, and the explicit leakage (4.19).  This is the exact limit of the
present comparison until an R-076 statement exists.

## 9. Exact frontier

The strongest new statement is Theorem 2.1 together with the complete
Calkin normal form (3.3)--(3.4): every homogeneous least-bad row yields, for
every nontrivial remote-role split and every prescribed separable abelian
multiplier algebra, two essentially orthogonal Riesz channels whose cross
compression is the nonzero scalar functional `f |-> integral fp` modulo
trace class.

The mechanism does not close.  Any one of the following would kill the
defect, but none follows from the proved hypotheses:

- Calkin multiplicativity of the cross corner including the unit;
- compactness of the projection leakages in (4.8) for the anchored sign;
- a reducing property for the two selected ranges under the multiplier
  algebra;
- positivity of the individual cross functional (as opposed to positivity
  of the full block matrix);
- an origin-sensitive theorem excluding the parity/scattering channel for
  two Riesz subspaces cut from one monothetic mixing orbit.

The first two assertions already imply `rho=0` by (5.2) or (4.11), so at a
least failed order they are theorem-strength.  Coarse property A, abstract
mixing-inclusion compactness, sign involutivity, all-fixed-multiplier scalar
compression, and simultaneous reverse compression are exhausted by the
explicit finite-channel tests above.
