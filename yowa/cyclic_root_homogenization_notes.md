# R-056: cyclic-root homogenization and the finite-arity barrier

This branch asks a deliberately narrow question.  Starting with a typed
least-order obstruction for a mixing transformation `T`, can one pass to a
mixing finite cyclic root and obtain an obstruction in which the same fixed
observable occurs at every time?  The answer is yes, with no observable
depending on the sequence index.  There are two useful versions:

1. a root of degree `q=r+1` and one explicit sum `F` give the desired limit
   by lower-order mixing;
2. sparse modular anchors and `2^r` scalar sign tags give an exact coefficient
   identity before taking a limit.

The second half audits what this reduction buys.  Homogeneity alone does not
turn an `r`-coordinate defect into a two-coordinate defect.  Fixed finite
Laurent filters preserve the number of remote clusters, while filters whose
exponents follow the gaps create moving observables to which ordinary mixing
does not apply.  Sections 8--10 formulate this barrier precisely and test it
against the parity joining.

## 1. Hypotheses and conventions

Let `(X,B,mu)` be a probability space and let `T` be an invertible
measure-preserving mixing transformation.  Use the Koopman convention

```text
U_T f = f o T.                                          (1.1)
```

Fix `r>=3`.  The least-bad-order hypothesis used in the direct construction
is the following fully quantified statement.

**Hypothesis H(r).**

* For every `1<=k<r`, every bounded `g_0,...,g_(k-1)`, and every integer
  array `t_i(m)` satisfying

  ```text
  min_(i!=j)|t_i(m)-t_j(m)| -> infinity,                (1.2)
  ```

  one has

  ```text
  int product_(i<k) U_T^(t_i(m)) g_i dmu
       -> product_(i<k) int g_i dmu.                    (1.3)
  ```

* There are real, centered, bounded `f_0,...,f_(r-1)`, integer arrays
  `n_i(m)` satisfying (1.2), and `c!=0` such that, after passage to a
  subsequence,

  ```text
  C_m := int product_(i<r) U_T^(n_i(m)) f_i dmu -> c.   (1.4)
  ```

All estimates below work for complex functions as well.  There is no loss
in taking the witnesses real: expand each complex `f_i` into real and
imaginary parts, select one of the finitely many real multilinear terms with
nonzero limsup, and pass to a further subsequence.

The common-time normalization `n_0(m)=0` is optional.  Subtracting `n_0(m)`
from every time leaves (1.4) unchanged, including when some original times
are negative.  We retain all `n_i(m)` in the formulas in order to audit signs.

For completeness, a least failed order supplies centered witnesses.  If
bounded `g_i` witness a failure, write `g_i=int g_i+f_i`.  Multilinearity
gives

```text
int product_i U_T^(n_i)g_i - product_i int g_i
 = sum_(S subset [r], |S|>=2)
     product_(i notin S) int g_i
     int product_(i in S) U_T^(n_i)f_i.                 (1.5)
```

Every proper term tends to zero by (1.3), so the full centered term retains
the defect.  A nonzero limsup and compactness of a bounded disk give (1.4).

## 2. The cyclic root, all integer powers, and mixing

For an integer `q>=2`, put `Y=X^q`, `nu=mu^q`, number the coordinates by
`0,...,q-1`, and define

```text
R(x_0,...,x_(q-1))=(x_1,...,x_(q-1),T x_0).            (2.1)
```

Thus

```text
R^(-1)(x_0,...,x_(q-1))
   =(T^(-1)x_(q-1),x_0,...,x_(q-2)),
R^q=T x ... x T.                                       (2.2)
```

Write `[b]_q` for the representative of `b mod q` in `{0,...,q-1}`.

**Lemma 2.1 (power ledger, including negative powers).**  For every
`N in Z` and every coordinate `0<=a<q`,

```text
(R^N x)_a = T^(floor((a+N)/q)) x_([a+N]_q).            (2.3)
```

Equivalently, use Euclidean division

```text
N=qm+s,  m in Z,  0<=s<q.                              (2.4)
```

Then

```text
(R^N x)_a
 = T^(m+1_(a+s>=q)) x_([a+s]_q).                       (2.5)
```

**Proof.**  Formula (2.5) is immediate for `0<=s<q`: the coordinate crosses
the unique twisted edge in (2.1) exactly when `a+s>=q`.  Now use
`R^(qm+s)=(R^q)^m R^s`; the two factors commute.  Formula (2.3) is the same
identity because
`floor((a+qm+s)/q)=m+1_(a+s>=q)`.  Euclidean, rather than truncating,
division is essential for `N<0`.  For example, `N=-1` means `m=-1,s=q-1`
and recovers the first formula in (2.2).  QED.

**Lemma 2.2 (the cyclic root is mixing).**  If `T` is mixing, then `R` is
mixing as `|N|->infinity`.

**Proof.**  First `S:=T^{\times q}` is mixing.  On pure tensors this is the exact
factorization

```text
int A (B o S^m) dnu
 = product_(a<q) int A_a (B_a o T^m) dmu
 -> int A dnu int B dnu,                               (2.6)
```

and bounded or `L^2` tensor approximation extends it to arbitrary `A,B`.
For `N=qm+s` as in (2.4), `|N|->infinity` implies `|m|->infinity`, and

```text
int A (B o R^N) dnu
 = int A ((B o R^s) o S^m) dnu
 -> int A dnu int (B o R^s)dnu
 = int A dnu int B dnu.                                (2.7)
```

There are only `q` possible residues `s`, so the convergence is uniform over
this finite choice.  The same proof covers `m->-infinity`; alternatively,
negative mixing follows by swapping the two test functions.  QED.

The construction also preserves every lower mixing order needed in the
least-order argument.

**Lemma 2.3 (inheritance of `k`-fold mixing).**  Fix `k>=2`.  If `T` is
mixing of order `k`, then the cyclic root `R` is mixing of order `k`.  If
`B` is a Bernoulli shift, then `R x B` is mixing of order `k` as well.

**Proof.**  Let `M_l(m)`, `0<=l<k`, be arbitrary integer arrays with
pairwise differences tending to infinity.  Write

```text
M_l(m)=q t_l(m)+s_l(m),  0<=s_l(m)<q.                  (2.8)
```

Then

```text
|t_l(m)-t_j(m)|
 >= (|M_l(m)-M_j(m)|-(q-1))/q -> infinity.             (2.9)
```

There are finitely many residue vectors, so it is enough to work on a
subsequence on which all `s_l` are fixed; equivalently, take the maximum of
the finitely many resulting error bounds.

For pure tensors `A_l(x)=product_(a<q)g_(l,a)(x_a)`, formula (2.5) and a
reindexing of the product coordinates factor the `k`-fold integral into
`q` integrals on `X`.  At product coordinate `b`, exactly one factor from
each `A_l` occurs, at a time

```text
t_l(m)+delta_(l,b),  delta_(l,b) in {0,1}.             (2.10)
```

The `k` times in (2.10) remain pairwise separated by (2.9), so order-`k`
mixing of `T` makes this coordinate integral tend to the product of its
`k` means.  Multiplication over `b` gives `product_l int A_l dnu`.
Finite sums of pure tensors, bounded approximation, and a telescoping
`L^1` estimate extend the conclusion to arbitrary bounded `A_l`.

The Bernoulli shift is mixing of every order.  On observables which are pure
tensors between `Y` and `Omega`, the corresponding correlation for `R x B`
is the product of the `R` and `B` correlations.  The same density argument
finishes the proof.  QED.

## 3. Expansion by source coordinates

Choose distinct anchors `a_0,...,a_(r-1)` in `Z/qZ`, represented in
`{0,...,q-1}`, and put

```text
h_j(x)=f_j(x_(a_j)),
F_z=sum_(j<r) z_j h_j,
N_i(m)=q n_i(m)-a_i.                                   (3.1)
```

Here `z=(z_0,...,z_(r-1))` is a tuple of scalar tags.  Lemma 2.1 gives

```text
h_j o R^(N_i(m))
 = (U_T^(n_i(m)+kappa_(j,i)) f_j)
       (x_([a_j-a_i]_q)),                               (3.2)

kappa_(j,i)=floor((a_j-a_i)/q) in {-1,0}.              (3.3)
```

In particular, `j=i` lands in product coordinate zero with exponent
exactly `n_i(m)`.

Let

```text
P_m(z)=int_Y product_(i<r)(F_z o R^(N_i(m))) dnu.       (3.4)
```

For a map `sigma:[r]->[r]`, define

```text
d_i(sigma)=[a_(sigma(i))-a_i]_q,
J_d(sigma)={i:d_i(sigma)=d}.                            (3.5)
```

Product-measure factorization gives the exact finite expansion

```text
P_m(z)=sum_(sigma:[r]->[r]) product_i z_(sigma(i))
          product_(d:J_d nonempty) I_(sigma,d)(m),      (3.6)

I_(sigma,d)(m)
 = int_X product_(i in J_d(sigma))
       U_T^(n_i(m)+kappa_(sigma(i),i)) f_(sigma(i)) dmu.
                                                               (3.7)
```

Every sign, wrap, repeated type, and source coordinate is explicit in
(3.6).  Also

```text
|N_i(m)-N_j(m)|
 >= q|n_i(m)-n_j(m)|-|a_i-a_j| -> infinity,            (3.8)
```

so the new times are pairwise separated even for arbitrary signed original
times.

## 4. Direct homogenization with `q=r+1`

Take

```text
q=r+1,   a_i=i (0<=i<r),   F=sum_(i<r) f_i(x_i).       (4.1)
```

The anchor set is

```text
A={0,...,r-1}=Z/qZ minus {r}.                           (4.2)
```

**Lemma 4.1 (unique one-coordinate assignment).**  If a map
`sigma:[r]->[r]` has `d_i(sigma)=d` independent of `i`, then `d=0` and
`sigma=id`.

**Proof.**  For fixed `d`, the condition forces
`a_(sigma(i))=a_i+d mod q`.  Thus translation by `d` maps the `r` distinct
points of `A` into `A`, hence maps `A` onto itself.  Its complement, the
singleton `{r}`, is also invariant.  Therefore `r+d=r mod q`, so `d=0`,
and distinctness of the anchors gives `sigma(i)=i`.  QED.

**Theorem 4.2 (one fixed bounded observable).**  Under `H(r)`, the mixing
transformation `R` from (2.1), the fixed real centered bounded observable
`F` in (4.1), and the times

```text
N_i(m)=(r+1)n_i(m)-i                                   (4.3)
```

satisfy

```text
int_Y product_(i<r) U_R^(N_i(m))F dnu -> c!=0.         (4.4)
```

In particular, `F` has no dependence on `m`.

**Proof.**  In (3.6), the identity assignment has one source coordinate and
equals exactly `C_m`.  By Lemma 4.1 every other assignment uses at least two
source coordinates.  Hence every nonempty block `J_d` has size at most
`r-1`.  Within such a block the times in (3.7) remain pairwise separated,
because the corrections `kappa` are fixed integers.  Hypothesis (1.3) and
centering give

```text
I_(sigma,d)(m)->0                                      (4.5)
```

for every nonempty proper block (a singleton integral is zero already at
finite `m`).  Thus every nonidentity summand in (3.6) tends to zero.  There
are only `r^r` assignments, so

```text
P_m(1,...,1)=C_m+o(1)->c.                              (4.6)
```

This term-by-term statement rules out hidden cancellation: given `eta>0`,
choose one common threshold after which each of the `r^r-1` unwanted terms
has modulus below `eta/(r^r-1)`.  Finally,
`int F=sum_i int f_i=0` and
`||F||_infinity<=sum_i||f_i||_infinity`.  QED.

The same proof is uniform for tags in a fixed polydisc.  For every `L<infty`,

```text
sup_(|z_i|<=L)|P_m(z)-C_m product_i z_i| ->0.           (4.7)
```

This is the requested polynomial ledger in its smallest-root form.

## 5. Exact extraction by finite tags

The asymptotic use of lower-order mixing in Theorem 4.2 can be replaced by
an exact coefficient identity if one is willing to use a larger root.

Call the anchors *directed Sidon modulo `q`* if all nonzero ordered
differences are distinct:

```text
a_j-a_i = a_l-a_k mod q,  i!=j, k!=l
        => (i,j)=(k,l).                                 (5.1)
```

Such anchors exist explicitly.  Put

```text
a_0=0,  a_i=3^(i-1) (1<=i<r),
M=3^(r-2),  q=2M+1.                                    (5.2)
```

Indeed, for positive differences between powers of three,

```text
3^b-3^a=3^a(3^(b-a)-1),                                (5.3)
```

so the `3`-adic valuation first determines `a` and then the difference
determines `b`.  A difference from zero cannot equal a difference of two
positive powers, by the same valuation and the impossible equation
`3^k-1=1`.  Signs handle reversed pairs.  All integer differences lie in
`[-M,M]`; since `q=2M+1`, congruence modulo `q` preserves their uniqueness.

**Lemma 5.1 (exact square-free coefficient).**  With directed-Sidon anchors,

```text
[z_0 z_1 ... z_(r-1)] P_m(z)=C_m                    (5.4)
```

for every `m`, with no limiting argument.

**Proof.**  Only bijections `sigma=pi in S_r` contribute to the square-free
coefficient.  The identity contributes `C_m`.  If `pi!=id`, take a moved
index `i`.  Its nonzero source residue
`a_(pi(i))-a_i` occurs for no other moved index by (5.1), and cannot equal
the zero residue of a fixed point.  Thus its source coordinate contains one
factor only.  That coordinate integral is `int f_(pi(i))dmu=0`, so the whole
permutation summand is exactly zero.  QED.

Repeated-type assignments have not been ignored: they occur in nonsquarefree
monomials and are removed by the following finite projection.  For every
homogeneous polynomial `P` of total degree `r` in `r` variables,

```text
[z_0...z_(r-1)]P
 =2^(-r) sum_(epsilon in {+1,-1}^r)
       (product_j epsilon_j) P(epsilon).                (5.5)
```

For a monomial `z^alpha`, the sign average after multiplication by
`product_j epsilon_j` is nonzero exactly when every `alpha_j` is odd.  Since
`sum alpha_j=r` and there are `r` variables, this forces every `alpha_j=1`.

**Theorem 5.2 (exact finite-tag homogenization).**  Suppose merely that `T`
is mixing and that centered bounded `f_i` and separated `n_i(m)` obey
`C_m->c!=0`; no lower-order hypothesis is needed for this statement.  There
are a mixing cyclic root `R`, one tag vector
`epsilon in {+1,-1}^r`, one fixed centered bounded observable

```text
F_epsilon=sum_(j<r) epsilon_j f_j(x_(a_j)),             (5.6)
```

and a subsequence along which

```text
int product_(i<r) U_R^(q n_i(m)-a_i)F_epsilon dnu
   -> c_epsilon !=0.                                   (5.7)
```

**Proof.**  Apply (5.4)--(5.5) to `P_m`.  The `2^r` values `P_m(epsilon)`
are bounded uniformly in `m`.  Pass to one subsequence on which all of them
converge.  Their signed average converges to `c`, so at least one fixed tag
has a nonzero limit.  The tag is selected once and for all after the
subsequence; it is not allowed to vary with `m`.  Lemma 2.2 and (3.8) give
mixing and separation.  QED.

## 6. The full-cycle cancellation and the `r=3` audit

Taking `q=r` and every product coordinate as an anchor is unsafe.  Now the
anchor set has every translation as a stabilizer.  Besides the desired
assignment, for each `0<=d<q` there is an all-in-one-coordinate assignment

```text
sigma_d(i)=[i+d]_q.                                    (6.1)
```

Its contribution to the square-free coefficient is

```text
C_(d,m)=int_X product_(i<q)
 U_T^(n_i(m)-1_(i>=q-d)) f_([i+d]_q) dmu,              (6.2)
```

where the indicator is zero for `d=0`.  Consequently the coefficient
contains `sum_d C_(d,m)`.  Every cyclic orientation uses every tag once, so
commutative scalar tags give all of them the same monomial
`z_0...z_(r-1)` and cannot separate them.

Cancellation is not a cosmetic possibility.  For the fair Bernoulli shift,
with `(Tx)_k=x_(k+1)` and coordinate signs `xi_k(x)=x_k`, take

```text
f_0=xi_0,
f_1=xi_1,
f_2=xi_0 xi_1-xi_(-1)xi_1,
n_0=n_1=n_2=0.                                         (6.3)
```

The three functions are centered and distinct.  Direct independence gives

```text
C_0=int f_0 f_1 f_2=1,
C_1=int f_1 f_2 (f_0 o T^(-1))=-1,
C_2=int f_2 (f_0 o T^(-1))(f_1 o T^(-1))=0.            (6.4)
```

Thus the wanted orientation is nonzero but the full-cycle square-free
coefficient is zero.  This is an algebraic cancellation test, not a bad
separated sequence for the Bernoulli shift.

By contrast, `r=3,q=4`, anchors `(0,1,2)`, has the six permutation
displacement patterns

```text
000, 130, 202, 013, 112, 233.                           (6.5)
```

Every nonidentity pattern has a singleton source coordinate, so its
centered factor is exactly zero.  In fact for three factors every assignment
using at least two coordinates has a singleton, and the direct identity in
Theorem 4.2 is exact at every `m`.  For `r>=4`, a nonidentity assignment may
split as `2+2` or into larger proper blocks; lower-order mixing, rather than
centering alone, is then genuinely used.

## 7. A fixed sign and a fixed half-measure indicator

The observable in Theorems 4.2 and 5.2 is bounded but need not be a sign.
There is a canonical upgrade which does not introduce moving thresholds.

Let `(Omega,P,B)` be the two-sided iid uniform shift
`Omega=[0,1]^Z`,

```text
(B omega)_k=omega_(k+1).                               (7.1)
```

Let `(Y,nu,R)`, a real centered `F in L^infinity(Y)`, and distinct integer
times `N_i(m)` be as above.  Choose one fixed
`M>=||F||_infinity`, `M>0`, put `S=R x B`, and define the fixed sign

```text
G(y,omega)= +1  if omega_0 <= (1+F(y)/M)/2,
             -1  otherwise.                            (7.2)
```

**Lemma 7.1 (conditional sign lift).**  The product transformation `S` is
mixing, `G` is centered, and for every finite tuple of distinct integers
`t_0,...,t_(k-1)`,

```text
int product_(i<k) G o S^(t_i) d(nu x P)
 =M^(-k) int product_(i<k) F o R^(t_i) dnu.             (7.3)
```

**Proof.**  A product of two mixing transformations is mixing, first on
pure tensors and then by density.  With the orientation (7.1), the auxiliary
randomizer in `G o S^t` is exactly `omega_t`, including for negative `t`.
For distinct times these coordinates are independent conditional on the
entire base orbit, and

```text
E[G o S^t | y]=F(R^t y)/M.                              (7.4)
```

Multiplying (7.4) conditionally proves (7.3).  The case `k=1` and
`int F=0` gives centering.  QED.

The times in (3.8) are eventually distinct, so (7.3) gives a homogeneous
fixed-sign witness with defect `M^(-r)c` (or `M^(-r)c_epsilon`) along the
same tail and the same subsequence.  No threshold or observable depends on
`m`.

Finally let

```text
D={(y,omega):G(y,omega)=1}.                             (7.5)
```

Then `(nu x P)(D)=1/2` and

```text
1_D-1/2=G/2.                                            (7.6)
```

Thus one fixed half-measure indicator has the same homogeneous obstruction,
scaled by `2^(-r)M^(-r)`.  This supplies an indicator formulation without
assuming that the original bounded sum was itself an indicator.

Under `H(r)`, Lemma 2.3 says that both `R` and `S=R x B` retain every mixing
order below `r`.  Formula (7.3) gives a sharper description along the chosen
row.  Put

```text
Z_(i,m)=G o S^(N_i(m)),  rho=M^(-r)c.                  (7.7)
```

Every nonempty proper joint sign moment tends to zero, while
`E product_(i<r)Z_(i,m)->rho`.  Fourier inversion on `{+1,-1}^r` therefore
gives the limiting row law

```text
P(Z_0=e_0,...,Z_(r-1)=e_(r-1))
 ->2^(-r)(1+rho product_i e_i).                         (7.8)
```

Thus the sign lift produces the canonical noisy-parity row: all proper
subfamilies are asymptotically iid fair signs, and the sole nonconstant
Walsh coefficient is the top one.  This is a description of the selected
finite row, not an assertion that an arbitrary parity joining is an
off-diagonal limit.

## 8. The limiting defect lives in top arity

Let `(Z,eta,S)` be any invertible probability-preserving system, let
`t_0(m),...,t_(r-1)(m)` be pairwise separated, and define its off-diagonal
joining by

```text
int_(Z^r) product_i h_i(z_i) d lambda_m
   =int_Z product_i U_S^(t_i(m))h_i deta.               (8.1)
```

Pass to a subsequence on which `lambda_m` converges on the fixed tests under
discussion, and call the limit `lambda`.  At a least bad order, every proper
marginal of `lambda` is the corresponding product marginal.

Define the defect functional

```text
D_lambda(h_0,...,h_(r-1))
 =int product_i h_i d lambda-product_i int h_i deta.    (8.2)
```

**Lemma 8.1 (top-arity support).**  If all proper marginals of `lambda` are
product, then

```text
D_lambda(h_0,...,h_(r-1))
 =D_lambda(h_0^0,...,h_(r-1)^0),                        (8.3)

h_i^0=h_i-int h_i deta,                                (8.4)
```

and the defect is zero whenever one argument is constant.

**Proof.**  Expand every `h_i` as its mean plus its centered part.  Every
term except the one containing all `r` centered parts is an integral over a
proper marginal, where `lambda` and `eta^r` agree.  Those terms cancel in
(8.2).  QED.

Thus a homogeneous obstruction is a diagonal value
`D_lambda(F,...,F)!=0` of a genuinely `r`-linear functional.  Homogeneity
does not put that functional in a pair marginal.

This observation already gives an exact limitation on finite hypergraph
cancellations.  Any finite expression made only from moments on proper
vertex sets has the same value for `lambda` and for `eta^r`.  In particular,
an expression made from one- and two-vertex moments cannot equal the
nonzero quantity in (8.2) by a universal algebraic identity.  If a proposed
cancellation retains a term involving every vertex, it has retained the
order-`r` defect rather than reduced it.

## 9. Why fixed Laurent filters do not lower the order

The preceding statement continues to hold when each remote vertex is
replaced by an arbitrary fixed finite orbit block.

Fix finite sets `E_i subset Z` and fixed bounded Borel functions `Phi_i`,
and set

```text
H_i(z)=Phi_i((F(S^e z))_(e in E_i)).                    (9.1)
```

This includes a Laurent filter

```text
H_i=p_i(U_S)F=sum_(e in E_i)b_(i,e)U_S^e F             (9.2)
```

and any fixed polynomial in finitely many local orbit samples.

**Lemma 9.1 (fixed-radius cluster preservation).**  For the centers in
(8.1),

```text
int product_i H_i o S^(t_i(m)) deta
   ->int product_i H_i(z_i) d lambda.                   (9.3)
```

Moreover, if `D=max_i max_(e in E_i)|e|`, then for `i!=j`

```text
|(t_i(m)+e)-(t_j(m)+e')|
 >=|t_i(m)-t_j(m)|-2D -> infinity.                      (9.4)
```

Hence a fixed local expansion has exactly the same `r` remote clusters for
all sufficiently large `m`; it creates no collision between distinct
clusters.

**Proof.**  The identity

```text
H_i o S^(t_i(m))
 =Phi_i((F o S^(t_i(m)+e))_(e in E_i))                 (9.5)
```

shows that the whole local block is simply the fixed test `H_i` on the
`i`th coordinate of `lambda_m`.  Passing to the chosen joining limit gives
(9.3), and the triangle inequality gives (9.4).  QED.

For the linear filter (9.2), the ledger is especially transparent:

```text
int product_i U_S^(t_i(m))p_i(U_S)F deta
 =sum_(e_i in E_i) product_i b_(i,e_i)
    int product_i U_S^(t_i(m)+e_i)F deta.               (9.6)
```

Every summand on the right is another separated `r`-correlation.  Twofold
mixing evaluates none of them.  A telescoping choice such as `p_i(1)=0` may
cancel a particular finite collection of top-order values, but it does not
turn the surviving value into a pair correlation for arbitrary time arrays.

The same point covers finite hypergraphs with several local factors at a
vertex: multiply all factors based near `t_i(m)` into the one fixed block
observable `H_i`.  A term which omits some remote cluster is invisible to
`D_lambda` by Lemma 8.1; a term which touches them all remains top-arity.

### 9.1 The collision/moving-test dichotomy

A finite algebraic scheme can force a collision only by letting its offsets
follow the gaps.  More precisely, if

```text
t_i(m)+e_(i,a)(m)=t_j(m)+e_(j,b)(m),  i!=j,             (9.7)
```

then

```text
max(|e_(i,a)(m)|,|e_(j,b)(m)|)
 >=(1/2)|t_i(m)-t_j(m)| -> infinity.                   (9.8)
```

After recentering, such a factor is an `m`-dependent observable.  Ordinary
mixing has the quantifiers

```text
for fixed A,B,  int A (B o S^k)deta ->int A int B,      (9.9)
```

not a uniform statement over orbit-following `B=B_m`.  The failure is exact
inside every mixing system: for a nonzero real centered `H` and
`k_m->infinity`, put

```text
B_m=U_S^(-k_m)H.
```

Then

```text
int H (U_S^(k_m)B_m)deta=int H^2 deta,                  (9.10)
```

not zero.  Thus the two possible finite strategies are sharply separated:
bounded offsets preserve all `r` clusters; gap-following offsets collide
them but leave the scope of ordinary twofold mixing.

### 9.2 Arbitrary exponents, not generic exponents

Pairwise separation implies escape of each difference `t_i-t_j`; it does
not imply escape of an arbitrary nonzero Laurent linear form in the times.
For example, the separated arithmetic progression

```text
t_i(m)=i L_m,  L_m->infinity,                           (9.11)
```

satisfies `t_0-2t_1+t_2=0`.  Superlacunary arrays behave in the opposite
way.  Therefore an all-configurations argument cannot insert additive
independence when deciding that a Laurent monomial tends to infinity.  A
finite cancellation valid only away from resonance does not cover the
quantifier in (1.2).

## 10. The parity adversary

There is a positive, full-support finite model of exactly the top-arity
geometry left by Lemma 8.1.  Let `eta` be the fair measure on
`K={+1,-1}` and, for `|rho|<=1`, define a probability measure on `K^r` by

```text
d lambda_rho/d eta^r (x_0,...,x_(r-1))
 =1+rho product_(i<r)x_i.                               (10.1)
```

It has full support when `|rho|<1`; for `|rho|=1` it is the uniform measure
on one parity class.

**Lemma 10.1 (pure `r`-way interaction).**  Every proper marginal of
`lambda_rho` is product, but for the single centered sign `F(x)=x`,

```text
int product_(i<r)F(x_i)d lambda_rho=rho.                (10.2)
```

More generally, if `h_i(x)=alpha_i+beta_i x`, then

```text
D_(lambda_rho)(h_0,...,h_(r-1))
 =rho product_(i<r)beta_i.                              (10.3)
```

**Proof.**  Integrating (10.1) over any missing coordinate annihilates its
parity term, proving the marginal assertion.  Orthogonality of `1` and `x`
under `eta` gives (10.2)--(10.3).  QED.

Thus the quotient algebra `x_i^2=1` has one surviving top monomial
`x_0...x_(r-1)`, linearly independent of the span of monomials missing a
vertex.  No finite Boolean/Laurent polarization based only on proper-face
moments can express it as a quadratic statistic.  The sign lift in Section
7 produces precisely the noisy-parity law (10.1) on its selected asymptotic
row.

The measure `lambda_rho` is not asserted to be a separated off-diagonal
limit of one mixing `Z`-action.  That missing graph-origin condition is the
whole remaining source of possible rigidity.  Accordingly, Lemma 10.1 does
not refute an origin-sensitive identity; it refutes treating homogeneity,
positivity, sign-valuedness, or product proper marginals as if they were such
an identity.

## 11. Exact status and gap strength

The positive part is a genuine normal-form theorem:

```text
typed least-order bounded defect
   => homogeneous fixed bounded defect on a mixing cyclic root
   => homogeneous fixed sign (equivalently half-indicator) defect
      on a mixing product extension.                   (11.1)
```

Every arrow preserves pairwise separation, works for negative times, and
uses no `m`-dependent observable.  Lemma 2.3 preserves all lower mixing
orders as well.

In fact the universal homogeneous statement is equivalent in strength to
the original multiple-mixing problem.  If every mixing automorphism had
vanishing homogeneous correlations of every order for every fixed centered
bounded observable, Theorem 4.2 would eliminate a least typed failure.
Conversely, mixing of all orders trivially gives the homogeneous statement.
By Lemma 7.1 the same equivalence holds with one centered sign, or one fixed
half-measure indicator, on arbitrary mixing systems.

No finite Laurent/hypergraph order reduction has emerged from the normal
form.  The exact barrier is the following trilemma.

1. Fixed finite offsets never collide distinct remote clusters and only
   evaluate the same top-arity defect on different fixed local tests.
2. Offsets which do collide clusters must follow the unbounded gaps, creating
   moving observables for which twofold mixing is nonuniform, as (9.10)
   shows.
3. Any calculation using only the limiting proper marginals is satisfied by
   the parity model (10.1), whose homogeneous top coefficient is arbitrary
   and nonzero.

To go further one must prove a new identity from the singular
one-generator graph origin of `lambda_m` which is absent from (10.1), and
which remains valid under the gap-following limit without assuming uniform
mixing on moving tests.  Proving that identity for every separated array and
every `r` would eliminate the least bad order and is therefore exactly
Rokhlin-strength.  Homogenization removes type cancellation; it does not
remove the graph-origin/arity barrier.

## 12. Bounded and indicator approximation audit

For bounded `g_i,h_i` with all sup norms at most `M`, the telescoping bound

```text
|int product_i U_S^(t_i)g_i-int product_i U_S^(t_i)h_i|
 <=M^(r-1) sum_i ||g_i-h_i||_1                         (12.1)
```

is uniform in every integer time tuple.  Consequently, multiple-mixing
statements on indicators extend to bounded simple functions and then to all
bounded observables without any uniform mixing rate.  Conversely, expanding
a bounded simple witness into finitely many indicator rectangles and
passing to a subsequence selects an indicator tuple with nonzero defect.
Section 7 is stronger for the homogeneous normal form: after one mixing
extension it gives a single fixed half-measure indicator rather than a typed
tuple of sets.

## 13. Objection ledger

* `R` depends on `r` and on `T`.  This is legitimate for a universal
  reduction but does not create a homogeneous witness inside the original
  system.
* The direct `q=r+1` construction uses lower-order mixing only on fixed
  centered factors in (3.7).  No set or observable there depends on `m`.
* The exact directed-Sidon construction uses a subsequence to fix one of
  finitely many tags.  Once selected, the tag and observable are fixed; the
  resulting ordinary limit is along a genuine subsequence of the original
  bad sequence.
* Scalar tags do not repair the full-cycle choice `q=r`; (6.4) exhibits real
  cancellation among cyclic orientations.  The extra anchor space or the
  directed-Sidon property is essential.
* The auxiliary randomizer in (7.2) is always the coordinate `omega_0` of
  one fixed observable.  Its translates use `omega_t`; no threshold follows
  `m`, and negative times cause no change.
* The parity joining is an adversarial marginal model, not a counterexample
  mixing transformation.  Excluding it by an off-diagonal-origin identity
  is precisely the unresolved step, not a consequence already proved here.
