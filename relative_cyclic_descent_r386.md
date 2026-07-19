# R-386: relative cyclic descent and the unbounded marked-group contraction

## 0. Verdict

Let

```text
A=L^infinity(X,mu),       M=A crossed_product_alpha Z,
uau^*=alpha(a),           B=W^*(u)=L(Z).                  (0.1)
```

For fixed `a_0,...,a_(r-1) in A`, put

```text
W_d=a_0u^(d_1)a_1u^(d_2)...a_(r-1)u^(d_r),
sum_(j=1)^r d_j=0.                                        (0.2)
```

The proposed cohomological descent does not close.  There are four exact
reasons.

1. `cd(Z)=1` is algebraically relevant but quantitatively nonuniform.  The
   comparison from the bar resolution to the length-one resolution uses

   ```text
   u^n-1=(u-1)D_n,
   D_n=sum_(k=0)^(n-1)u^k                 (n>0).           (0.3)
   ```

   In `B=L^infinity(T)`, this primitive is unique and

   ```text
   ||D_n||_infinity=|n|,        ||D_n||_2=sqrt(|n|),       (0.4)
   ```

   while `||u^n-1||_infinity<=2` and `||u^n-1||_2=sqrt(2)`.
   Thus there is no bounded, normal, or completely bounded contraction
   uniform in the marked exponent.
2. The Koopman version of the same operation requires `(I-U)^(-1)` on
   `L2_0`.  For an ergodic aperiodic transformation, `Ran(I-U)` is dense in
   `L2_0`, but it is not closed: mean-zero Rokhlin tower vectors are unit
   almost-invariants.  Hence the inverse is unbounded.  The all-`V` interval
   normalization of R-377 does not remove this defect; on `L2_0`, `V_n=U^n`
   and the long-edge primitive is still `D_n(U)`.
3. The relative `B`-bar complex avoids displaying `D_n` only because its
   balancing relation moves a marked power into the next coefficient:

   ```text
   (a u^d) tensor_B (c u^e)
     =a tensor_B alpha^d(c)u^(d+e).                       (0.5)
   ```

   The coefficient `alpha^d(c)` now moves with the row.  An absolute
   Hochschild face has the same problem:

   ```text
   (a u^d)(c u^e)=a alpha^d(c)u^(d+e).                    (0.6)
   ```

   Lower-order mixing applies to fixed coefficients, not these moving
   consecutive blocks.
4. Amenability/injectivity concerns Hochschild **cochains** with specified
   dual coefficient modules; it does not annihilate the cyclic trace class
   or provide a support-preserving chain contraction.  The degree-zero
   cyclic cocycle `tau` is nonzero.  For plain closed group words,
   `u^(d_1)...u^(d_r)=1` and `tau=1`, even when every proper consecutive sum
   escapes.  Hochschild/cyclic identities retain this class by parity and
   reduce only to tautological adjacent-face sums.

The concrete norm boundary is already present in a Bernoulli crossed
product: for independent signs `q_n=r_0r_n`, the relative-fusion vectors
`q_n tensor_B q_n` are orthonormal while multiplication sends each to one.
Any Hilbert-bounded consecutive contraction would make this nonclosable
map continuous.  Norms on which multiplication is completely contractive
retain the diagonal at norm one instead of making it vanish.

The Ledrappier `Z^2` word remains the sharp amenable/hyperfinite stress.
`cd(Z)=1` distinguishes the fixed groups algebraically from `cd(Z^2)=2`,
but not uniformly in moving markings: cyclic groups with two long marked
powers converge locally to `Z^2`, and the length-one contraction must see a
relation whose word length tends to infinity.  Its norm growth is exactly
(0.4).  No fixed lower-order correlation is obtained.

---

## 1. The word and its consecutive-gap geometry

Define partial sums

```text
p_0=0,
p_j=d_1+...+d_j                  (1<=j<r),
p_r=0.                                                     (1.1)
```

Then

```text
W_d=a_0 product_(j=1)^(r-1)alpha^(p_j)(a_j) in A,
tau(W_d)=int a_0 product_(j=1)^(r-1)alpha^(p_j)(a_j)dmu.  (1.2)
```

A proper cyclic consecutive sum of the `d_j` is a difference
`p_j-p_i` between two distinct vertices among
`p_0,...,p_(r-1)`.  Thus the hypothesis that every such sum escapes is
exactly

```text
min_(0<=i<j<r)|p_i-p_j| ->infinity.                       (1.3)
```

For an arbitrary signed separated time tuple, sort it after one
finite-permutation subsequence and translate the first time to zero.  The
ordered adjacent gaps are positive, the closing gap is their negative sum,
and (1.3) is unchanged.  Conversely, the cyclic formulas below use only
differences, so no positivity assumption is needed.

Put, with indices read cyclically,

```text
x_j=a_j u^(d_(j+1)),       0<=j<r,
W_d=x_0x_1...x_(r-1).                                      (1.4)
```

Merging consecutive slots gives

```text
x_jx_(j+1)
 =a_j alpha^(d_(j+1))(a_(j+1))
      u^(d_(j+1)+d_(j+2)).                                (1.5)
```

Although the merged exponent is again a proper consecutive sum and
escapes, the new `A`-letter in (1.5) depends on that same exponent.  This is
the moving-coefficient term which every bar or Hochschild telescope must
face.

At a least failed order the `a_j` can be fixed and centered, and every
proper fixed-letter correlation vanishes.  That fact supplies no estimate
uniform over the unit ball containing the moving letters in (1.5).  Indeed,
for a centered unitary `w in A`,

```text
x_n=alpha^n(w^*),       y=w,
E_B(x_nu^ny)=u^n.                                         (1.6)
```

Both outer letters are centered contractions, while the grouped expression
has norm one for every `n`.

---

## 2. Exact relative Hochschild and cyclic complexes

### 2.1 Normal completely bounded relative cochains

Let `X` be a normal dual operator `M`-bimodule with completely contractive
module actions.  For `n>=1`, let

```text
C^n_(B,sigma-cb)(M;X)                                     (2.1)
```

be the separately ultraweakly continuous completely bounded maps
`phi:M^n->X` which are `B`-multimodular:

```text
phi(bm_1,m_2,...)=b phi(m_1,...),
phi(...,m_jb,m_(j+1),...)=phi(...,m_j,bm_(j+1),...),
phi(...,m_nb)=phi(...,m_n)b.                              (2.2)
```

In degree zero, `C^0_B(M;X)=X^B={xi:bxi=xi b for all b in B}`.  The
relative Hochschild coboundary is

```text
(delta phi)(m_1,...,m_(n+1))
 =m_1 phi(m_2,...,m_(n+1))
  +sum_(j=1)^n(-1)^j
       phi(m_1,...,m_jm_(j+1),...,m_(n+1))
  +(-1)^(n+1)phi(m_1,...,m_n)m_(n+1).                    (2.3)
```

It obeys `delta^2=0`, preserves (2.2), and

```text
||delta phi||_cb <=(n+2)||phi||_cb.                       (2.4)
```

The same formulas define bounded or algebraic relative cohomology after
changing the cochain category.  Those categories must not be conflated:
an algebraic primitive need not be bounded, an absolute primitive need not
be `B`-multimodular, and a bounded primitive need not be normal.

### 2.2 Relative chains and the balancing loss

For an `M`-bimodule `X`, the relative Hochschild chains may be written

```text
C_n(M|B;X)=X tensor_(B^e) M^(tensor_B n),                 (2.5)
```

with `B^e=B tensor B^op`.  On a bar symbol
`[xi|m_1|...|m_n]`,

```text
b[xi|m_1|...|m_n]
 =[xi m_1|m_2|...|m_n]
  +sum_(j=1)^(n-1)(-1)^j
       [xi|...|m_jm_(j+1)|...|m_n]
  +(-1)^n[m_n xi|m_1|...|m_(n-1)].                       (2.6)
```

For `X=M` and `xi=m_0`, this is

```text
b(m_0 tensor...tensor m_n)
 =sum_(j=0)^(n-1)(-1)^j
    m_0 tensor...tensor m_jm_(j+1)tensor...tensor m_n
  +(-1)^n m_nm_0 tensor m_1 tensor...tensor m_(n-1).      (2.7)
```

The quotient by `B^e` is essential for the cyclic last face.  It also
imposes the balancing relation

```text
...tensor_B(m_jb)tensor_Bm_(j+1)...
 =...tensor_Bm_jtensor_B(bm_(j+1))....                    (2.8)
```

Taking `b=u^d` in (2.8) gives (0.5).  Therefore the relative complex does
not retain “the next coefficient is the fixed `c` at a large marked gap.”
It retains only an equivalent tensor in which the next coefficient is
`alpha^d(c)`.  A relative homotopy cannot simultaneously use balancing and
preserve all fixed letters.

The noncyclic relative bar resolution has `n+2` copies of `M` and only the
adjacent faces in (2.7), without the closing face.  The usual degeneracy

```text
s(m_0 tensor...tensor m_(n+1))
 =1 tensor m_0 tensor...tensor m_(n+1)                    (2.9)
```

has projective/Haagerup norm one and contracts the bar resolution as a
one-sided split complex.  It is not an `M^e`-linear contraction of
Hochschild chains, and it does not respect cyclic closure.  Its cancellation
merely reconstructs the closing term in (2.7).

### 2.3 Cyclic operators and parity

On the correct relative coinvariant quotient of (2.5), use the convention

```text
t_n(m_0,...,m_n)=(-1)^n(m_n,m_0,...,m_(n-1)),
N_n=1+t_n+...+t_n^n,
s_n(m_0,...,m_n)=(1,m_0,...,m_n),
B_n=(1-t_(n+1))s_nN_n.                                   (2.10)
```

Then

```text
b^2=B^2=bB+Bb=0.                                         (2.11)
```

Equivalently, a scalar `(n+1)`-linear cochain is cyclic when

```text
phi(m_0,...,m_n)=(-1)^n phi(m_n,m_0,...,m_(n-1)),         (2.12)
```

and its Hochschild coboundary is dual to (2.7).  In degree zero,

```text
(delta tau)(m_0,m_1)=tau(m_0m_1)-tau(m_1m_0)=0.           (2.13)
```

Thus `tau` is a nonzero cyclic cocycle.  It cannot be a coboundary from
degree `-1`, and `tau(1)=1`; its even periodic cyclic trace class is not
annihilated by amenability.

There is a revealing parity identity.  Let
`c=x_0 tensor...tensor x_n`, `W=x_0...x_n`.  Applying the product trace to
every face in (2.7) gives

```text
tau_product(bc)
 =[sum_(j=0)^n(-1)^j]tau(W)
 =tau(W),     n even,
 =0,          n odd.                                    (2.14)
```

For odd `n` the cyclic identity is `0=0`.  For even `n`, it writes
`tau(W)` as an alternating sum of lower-slot faces, but every face is still
the same full product after an adjacent merge such as (1.5).  Inserting a
unit to switch parity introduces degenerate copies of the original word;
applying `B=(1-t)sN` cancels them by cyclicity.  No parity produces a sum of
fixed-coefficient lower-order correlations.

---

## 3. What `cd(Z)=1` actually costs

### 3.1 The length-one resolution and its bar comparison

For `Gamma=Z=<u>`, the trivial module has the algebraic free resolution

```text
0 -> C[Gamma] --R_(u-1)--> C[Gamma] --epsilon--> C ->0.   (3.1)
```

Consequently the algebraic group cohomology complex of a left
`Gamma`-module `E` is

```text
0 -> E --(u.-I)--> E ->0,                                (3.2)
```

and `H^n(Gamma,E)=0` for `n>=2`.  This is the precise meaning of
`cd(Z)=1`; it does not say that the normalized bar complex has a uniform
bounded contraction for moving group elements.

The inhomogeneous group cochain and trivial-coefficient chain formulas are

```text
(delta f)(g_1,...,g_(n+1))
 =g_1.f(g_2,...,g_(n+1))
  +sum_(j=1)^n(-1)^j
       f(g_1,...,g_j+g_(j+1),...,g_(n+1))
  +(-1)^(n+1)f(g_1,...,g_n),                             (3.3)

partial[g_1|...|g_n]
 =[g_2|...|g_n]
  +sum_(j=1)^(n-1)(-1)^j
       [g_1|...|g_j+g_(j+1)|...|g_n]
  +(-1)^n[g_1|...|g_(n-1)].                              (3.4)
```

The comparison of a long edge `n` with the unit edge in (3.1) is

```text
D_n=sum_(k=0)^(n-1)u^k,              n>0,
D_n=-sum_(k=n)^(-1)u^k,              n<0,
(u-1)D_n=u^n-1.                                          (3.5)
```

Thus the bar contraction fills a marked edge by `|n|` unit edges.  A path
of positive ordered gaps has total filling length at least its diameter;
arbitrary signs change orientation, not the cost.

### 3.2 Exact normal and completely bounded norm obstruction

Identify `B=L(Z)` with `L^infinity(T)` and `u` with `z`.  Multiplication by
`z-1` is injective modulo null sets.  Hence (3.5) has the unique solution

```text
D_n(z)=(z^n-1)/(z-1).                                     (3.6)
```

Fourier orthogonality and values near `z=1` give

```text
||D_n||_2=sqrt(|n|),       ||D_n||_infinity=|n|,
||u^n-1||_2=sqrt(2),       ||u^n-1||_infinity<=2.         (3.7)
```

Therefore every right inverse `R` to multiplication by `u-1` on these
elements obeys

```text
||R||_(2->2)>=sqrt(|n|/2),
||R||_(infinity->infinity)>=|n|/2.                       (3.8)
```

On an abelian von Neumann algebra the cb norm of multiplication is its
operator norm, so (3.8) is also a cb lower bound.  In `l1(Z)`,
`||D_n||_1=|n|`.  Algebraic, Banach, Hilbert, normal, and operator-space
completions all see divergence at their appropriate scale.

This is not a defect of the standard comparison map.  Uniqueness in (3.6)
forces every solution of the same marked coboundary equation to take this
value.  An invariant mean can hide the primitive in a norm-one average only
by losing normality and the ordinary coefficient; it is not a normal/cb
consecutive-block homotopy.

### 3.3 The Koopman inverse is densely defined and unbounded

Let `U` be the Koopman unitary on `H_0=L2_0(mu)`.  Ergodicity gives

```text
closure Ran(I-U)=H_0,                                    (3.9)
```

because the orthogonal complement is `ker(I-U^*)`, the invariant centered
vectors.  For every aperiodic transformation the range is not closed.  Take
a Rokhlin tower

```text
E,TE,...,T^(2H-1)E                                       (3.10)
```

covering `1-o(1)` and set

```text
xi_H=sum_(k=0)^(H-1)1_(T^kE)
     -sum_(k=H)^(2H-1)1_(T^kE).                          (3.11)
```

It has integral zero and `||xi_H||_2^2=2H mu(E)->1`, while only a bounded
number of levels contribute to its one-step boundary:

```text
||(I-U)xi_H||_2^2<=C mu(E)=O(1/H).                       (3.12)
```

After normalization these are unit almost-invariants.  Hence
`(I-U)^(-1)` on its dense range is unbounded.

The long-edge identity is

```text
I-U^n=(I-U)D_n(U),                                       (3.13)
```

and the almost-invariants show `||D_n(U)||` can reach `|n|` on `H_0`.  In
a Bernoulli system, for a fixed generating centered sign `r_0`,

```text
||D_n(U)r_0||_2
 =||sum_(k=0)^(n-1)r_k||_2=sqrt n,                       (3.14)
```

while its essential supremum is `n`.

R-377's all-mean-zero interval word uses `V_g=U^g-P`, with `P` the
constant projection.  On `H_0`, `V_g=U^g`.  A bar-normalized contraction
which removes a long interval edge must therefore apply (3.13), with a
potential depending on the gap.  Its exact adjacent-block telescope leaves
the moving weak-null boundary alignment already isolated in R-377;
`cd(Z)=1` supplies no bounded improvement.

---

## 4. Consecutive faces preserve the top word in moving coefficients

Let `n=r-1` and apply (2.7) to

```text
c_d=x_0 tensor...tensor x_(r-1).                          (4.1)
```

Every noncyclic face replaces two slots by (1.5).  The last face uses

```text
x_(r-1)x_0
 =a_(r-1)alpha^(d_r)(a_0)u^(d_r+d_1),                    (4.2)
```

the same phenomenon across the cut.  All `r` cuts have the ledger

```text
number of slots:       r-1,
new gap:               d_j+d_(j+1),
new coefficient:       a_(j-1)alpha^(d_j)(a_j),
coefficient norm:      <=||a_(j-1)||infinity||a_j||infinity.
                                                               (4.3)
```

The last norm bound is not compactness.  For a Bernoulli sign `r_0`,

```text
q_n=r_0alpha^n(r_0)                                      (4.4)
```

is a centered unitary, `||q_n||_2=||q_n||infinity=1`, and the family is
orthogonal.  A second synchronized merge gives

```text
q_n^2=1.                                                  (4.5)
```

A bar identity can therefore lower the number of written slots while
retaining the top interaction inside a moving coefficient.  Applying
mixing to `q_n` as though it were fixed is the forbidden uniformity.

When `r` is odd (`n` even), (2.14) formally expresses `tau(W_d)` as an
alternating sum of the `r` traces of (4.3), but every trace is still
`tau(W_d)` after multiplication.  When `r` is even it gives zero.  A
degeneracy changing parity inserts the unit and reproduces the original
word among its faces.  Cyclic rotation merely chooses another moving block;
because every proper consecutive sum escapes, no cut has a bounded
exceptional gap.

---

## 5. What amenability and cohomology vanishing do and do not say

### 5.1 Dual cochains are not consecutive-block chains

Several different statements are often compressed into the inaccurate
phrase “amenability makes cohomology zero.”  The needed distinctions are:

1. Johnson amenability of a Banach algebra `C` is equivalent to vanishing
   of bounded `H^1(C;Y^*)` for every Banach `C`-bimodule `Y`; dimension
   shifting gives higher bounded cohomology with dual coefficients.  The
   group algebra `l1(Z)` is amenable in this sense.
2. Connes-amenability is the normal dual analogue: separately ultraweakly
   continuous derivations into normal dual bimodules are inner.  Injective
   finite von Neumann algebras have this property.  Higher normal vanishing
   obtained from a normal virtual diagonal remains a statement in that
   specified cochain/module category.
3. Relative cohomology for `B subset M` uses the smaller multimodular
   complex (2.1)--(2.3).  An absolute primitive need not satisfy (2.2), and
   injectivity of `M` and `B` does not by itself state that this particular
   relative complex has a support-preserving primitive.

Even granting vanishing of a relevant positive-degree relative cohomology
group would say

```text
delta phi=0  =>  phi=delta psi                              (5.1)
```

for a cochain `phi` with values in a named dual module.  The desired claim
is different: a bounded contraction of the **chain** `c_d` whose faces
retain fixed `A`-letters and the consecutive-gap geometry.  Neither the
support assertion nor uniformity in `d` follows from (5.1).  The marked
subcomplex already contains the equations (3.5), so any such uniform
contraction would contradict (3.8).

Hyperfiniteness likewise approximates each fixed finite set after that set
is chosen.  The powers `(u^n)` are orthonormal in `L2(M)` and escape every
fixed finite-dimensional subspace.  A matrix stage or Rokhlin tower which
contains a path of diameter `D` must have height much larger than `D`; this
is the same nonuniformity as the potential length in Section 3.

### 5.2 The cyclic trace class survives

Cyclic cohomology has a nontrivial degree-zero sector even for amenable
algebras:

```text
HC^0(M)={bounded traces on M}.                             (5.2)
```

The canonical `tau` is nonzero and pairs with the unit.  Its periodic even
images remain trace classes; there is no negative-degree Hochschild cochain
whose coboundary is `tau`.  Therefore positive-degree Hochschild vanishing
does not imply cyclic vanishing.

This is visible without coefficients.  For every `r>=3`, take

```text
d_1=...=d_(r-1)=N,       d_r=-(r-1)N.                    (5.3)
```

Every proper cyclic consecutive sum has absolute value at least `N`, but

```text
u^(d_1)...u^(d_r)=1,       tau(1)=1.                     (5.4)
```

Centering the `A`-letters removes this scalar example from the target
correlation; it does not remove the trace class from the cyclic complex.
The adjacent faces then hide the centered top word in moving coefficients,
as in (4.4)--(4.5).  Thus (5.4) is the required plain-group-word test on the
algebraic homotopy, not a counterexample to mixing.

Cesaro normalization does not help.  The normalized potential
`|n|^(-1)D_n` has bounded norm, but

```text
(u-1)[D_n/|n|]=(u^n-1)/|n|,                              (5.5)
```

so it no longer contracts the marked edge.  Multiplying back by `|n|`
restores (3.8).  An invariant mean gives a nonnormal iterated/averaged
identity and does not preserve the ordinary trace of the prescribed word.

### 5.3 Normal Haagerup versus Hilbert/fusion norms

The norm dichotomy is exact in one genuine Bernoulli crossed product.  Let
`r_j=alpha^j(r_0)` be iid signs and `q_n=r_0r_n`.  Then

```text
E_B(q_n^*q_m)=delta_(n,m)1.                               (5.6)
```

In `L2(M) tensor_B L2(M)`, the vectors

```text
t_n=q_n tensor_B q_n                                     (5.7)
```

are orthonormal, while algebraic multiplication gives `m(t_n)=q_n^2=1`.
Consequently

```text
z_N=N^(-1)sum_(n=1)^N t_n,
||z_N||_(fusion)=N^(-1/2),       m(z_N)=1.                (5.8)
```

Multiplication is nonclosable in the Hilbert/fusion norm.  Hence a
Hilbert-bounded homotopy which contracts synchronized adjacent blocks would
force a false continuity statement.

On the (relative normal) Haagerup tensor product, multiplication is
completely contractive, but the corresponding diagonal has

```text
||N^(-1)sum_n q_n tensor q_n||_(hB)=1.                    (5.9)
```

That topology retains rather than kills the collision.  Thus there is no
choice between normal/cb and Hilbert norms which both makes separated blocks
small and makes their consecutive multiplication bounded.  Bernoulli
systems mix of all orders; this is a norm stress on the proposed homotopy,
not a bad-row example.

---

## 6. Does `cd(Z)=1` distinguish the Ledrappier stress?

### 6.1 The qualitative distinction

For `Z^2=<s,t>`, the trivial module has the length-two Koszul resolution

```text
0 -> R --d_2--> R^2 --d_1--> R --epsilon--> C ->0,
R=C[Z^2],
d_1(x,y)=x(s-1)+y(t-1),
d_2(z)=(z(t-1),-z(s-1)).                                 (6.1)
```

Commutativity gives `d_1d_2=0`, and `cd(Z^2)=2`.  Thus `cd(Z)=1` really is
a qualitative invariant of the fixed marked group.  It is the only item in
this audit not shared by the hyperfinite Ledrappier construction.

Recall that construction.  On

```text
X_2={x in F_2^(Z^2):x_(i,j)+x_(i+1,j)+x_(i,j+1)=0},      (6.2)
```

let `f(x)=(-1)^(x_(0,0))`.  The `Z^2` action is mixing, and

```text
M_2=L^infinity(X_2) crossed_product Z^2,
B_2=L(Z^2)                                                (6.3)
```

is a hyperfinite factor with a strongly mixing masa.  Frobenius in
characteristic two gives, for

```text
g_m=2^m e_1,       h_m=2^m e_2,
```

the exact relation

```text
f alpha_(g_m)(f)alpha_(h_m)(f)=1.                         (6.4)
```

All three positions and pairwise differences escape, while the associated
closed alternating trace is one.  Hence amenability, hyperfiniteness,
relative mixing of the group masa, bar identities, and cyclic trace
identities cannot by themselves imply consecutive-block descent.

### 6.2 Why the qualitative distinction is not uniform in a moving marking

At a one-generator stage, two marked directions `a_m,b_m in Z` are the
image of

```text
phi_m:Z^2->Z,       phi_m(p,q)=p a_m+q b_m.               (6.5)
```

If `g_m=gcd(a_m,b_m)`, its kernel is generated by

```text
(b_m/g_m,-a_m/g_m).                                      (6.6)
```

When the word length of (6.6) tends to infinity, every fixed-radius marked
ball is the same as the corresponding ball in `Z^2`.  In other words,
`(Z;a_m,b_m)` converges locally to the two-generator lattice even though
each underlying group has cohomological dimension one.  Cohomological
dimension is not a local or uniformly marked invariant.

A contraction which used only a bounded consecutive window and had a norm
independent of `a_m,b_m` would pass to this local limit and apply to (6.4),
which is impossible.  The actual `Z` contraction distinguishes the stage by
traversing the long relation (6.6).  Its coefficient is a Dirichlet/path
sum, and Sections 3.1--3.2 show exactly why its word length, `L2` norm, and
cb norm diverge.  Thus `cd(Z)=1` distinguishes marked monothetic origin only
through a nonlocal primitive whose cost is forbidden by the desired
uniform estimate.

The Ledrappier action is not a counterexample to the one-`T` problem.  It is
the exact stress showing that any successful use of `cd(Z)=1` must quantify
the nonlocal marked relation without paying (3.8), something ordinary
cohomology does not do.

---

## 7. All orders, signs, and the exact failed estimate

For every `r`, the Hochschild formulas use the chain degree `n=r-1`; the
parity alternatives are already recorded in (2.14).  A cyclic permutation
changes only the chosen cut, and adjoints replace `(a,d)` by the appropriate
`(alpha^(-d)(a^*),-d)`.  Sorting arbitrary signed positions uses one fixed
finite permutation subsequence.  Every potential depends on `|d|`, so no
one-sided assumption occurs in the norm counterexample.

A useful consecutive-block homotopy would have to satisfy, for fixed `r`,

```text
||H_r(c_d)|| <=C_r product_j||a_j||infinity               (7.1)
```

uniformly over every row obeying (1.3), and its boundary faces would have
to be lower-order words with the original fixed `a_j`.  There are only two
ways to write such a contraction:

```text
retain marked gaps in the absolute/group bar complex
    => H_r contains D_(d_j), contradicting (3.8);

balance marked gaps in the relative B-complex
    => a fixed neighbor becomes alpha^(d_j)(a), so the
       lower-order mixing estimate has a moving coefficient.              (7.2)
```

The first failed norm inequality is therefore

```text
sup_(n!=0)||D_n||/||u^n-1|| <infinity,                    (7.3)
```

which fails linearly in normal/cb norm and as `sqrt(|n|)` in `L2`.  If one
avoids (7.3) by relative balancing, the first failed dynamical inference is

```text
tau(lower-slot face with a_j alpha^(d)(a_(j+1))) ->0
by lower-order mixing.                                    (7.4)
```

Statement (7.4) is not licensed because its displayed coefficient moves;
the Bernoulli identities (4.4)--(4.5) are a concrete norm-one stress.

The legal known operation remains an iterated limit: freeze the merged
coefficient, send the next gap away, and only later change the frozen gap.
A simultaneous bad row changes both together.  Cesaro averaging, an
invariant mean, hyperfinite sections chosen after the row, or a primitive
whose norm grows with the row all exchange this order and do not prove the
ordinary diagonal limit.

---

## 8. Registry verdict

R-386 is completed as a negative audit.  The relative Hochschild and cyclic
differentials are (2.3), (2.6)--(2.7), and (2.10).  Algebraic
`cd(Z)=1` gives the primitive (3.5), but its exact normal/cb and Hilbert
costs are (3.7)--(3.8); the Koopman inverse fails by the fixed-system
Rokhlin vectors (3.11)--(3.14).  Relative balancing replaces this
unbounded potential by the moving coefficient (0.5), and cyclic parity
produces only (2.14).

No bounded consecutive-block contraction preserving fixed coefficients and
uniformity in the escaping exponents exists in these standard complexes.
The trace class, Bernoulli nonclosability, and hyperfinite Ledrappier/local
`Z^2` stresses locate all three boundaries.  A reopening requires a new
marked-one-generator identity which is neither a bounded cohomological
primitive nor relative balancing, and which controls the moving product in
(1.5) without assuming the multiple-mixing conclusion.
