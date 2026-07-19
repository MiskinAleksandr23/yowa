# R-670 WIP: concentration profiles of role-deleted products

## 0. Scope

This is an independent test of Hilbert concentration--compactness under
escaping Koopman translations.  It does not use a spectral representation,
a joining-classification assertion, stability polynomials, junction-tree
gluing, or common-shift exchangeability.  The first profile inequality below
is exact for arbitrary signed rows and every finite `r>=3`.  Section 3 shows
that it is nevertheless only a static Bessel inequality and therefore cannot
be the desired order descent by itself.

## 1. Least-order normalization

Let `U f=f o T`.  At a least failed order `r>=3`, pass to a subsequence and
choose fixed real bounded readers `f_0,...,f_(r-1)` with

```text
int f_i dmu=0,
c_m=int product_(i<r) U^(n_i(m))f_i dmu -> rho != 0,       (1.1)
min_(i!=j)|n_i(m)-n_j(m)| -> infinity.                     (1.2)
```

Centering is licensed because every proper coordinate marginal of the graph
limit is product: expansion of a full correlation after replacing each
reader by its mean plus centered part leaves only the all-centered defect.
No time is assumed positive and no chronological ordering is used.

Put

```text
G_(j,m)=product_(i!=j) U^(n_i(m)) f_i,
V_m=sum_(j<r) G_(j,m).                                     (1.3)
```

Thus `G_(j,m)` is the global product obtained by deleting role `j`.

## 2. Escaping-profile lemma

### Lemma 2.1

After a further subsequence, for every `j<r` there is `psi_j in L2_0(mu)`
such that

```text
U^(-n_j(m)) V_m  -> psi_j weakly in L2,                    (2.1)
<f_j,psi_j> = rho.                                         (2.2)
```

Moreover

```text
liminf_m ||V_m||_2^2
 >= sum_(j<r)||psi_j||_2^2
 >= |rho|^2 sum_(j<r)||f_j||_2^(-2).                       (2.3)
```

#### Proof

The sequence is bounded in `L2`, so diagonal weak compactness gives (2.1).
For the `j`th deleted term,

```text
<f_j,U^(-n_j)G_(j,m)>=c_m.                                 (2.4)
```

For `k!=j`, the corresponding inner product is

```text
int f_j^2 product_(i!=j,k) U^(n_i(m)-n_j(m)) f_i dmu.      (2.5)
```

This involves only `r-1` separated sites.  Lower-order mixing makes (2.5)
tend to
`(int f_j^2)dmu product_(i!=j,k) int f_i dmu=0`; here
`r-2>=1`.  Equations (1.1), (2.4), and (2.5) prove (2.2).  Also, if
`a_m=int V_m dmu`, then `a_m->0` by order `r-1` mixing, hence every
`psi_j` is centered.  To apply the centered concentration lemma literally,
put

```text
Vtilde_m=V_m-a_m.                                         (2.6)
```

Then `||Vtilde_m-V_m||_2=|a_m|->0`, so all translated weak profiles in
(2.1) are unchanged.  Orthogonal projection onto the constants gives the
exact identity

```text
||Vtilde_m||_2^2=||V_m||_2^2-|a_m|^2.                    (2.7)
```

Thus `Vtilde_m` and `V_m` have the same norm liminf.

For completeness, the concentration--compactness calculation is as follows.
If a bounded `v_m in L2_0` has profiles
`U^(-q_j(m))v_m -> phi_j` weakly and all frame differences escape, mixing
gives

```text
<U^(q_j(m))phi_j,U^(q_k(m))phi_k> -> 0, j!=k.
```

Expanding
`||v_m-sum_j U^(q_j(m))phi_j||_2^2>=0` gives
`liminf ||v_m||_2^2>=sum_j||phi_j||_2^2`.  Apply this to
`v_m=Vtilde_m` with `q_j=n_j`, use (2.7), and then use
Cauchy--Schwarz in (2.2).  QED.

## 3. Exact static collapse

Let `lambda` be the proper-product graph limit of the row and on `X^r` put

```text
w(x)=sum_(j<r) product_(i!=j) f_i(x_i),
e_j(x)=f_j(x_j)/||f_j||_2.                                 (3.1)
```

The `e_j` are orthonormal because every two-coordinate marginal is product.
For `k!=j`, the inner product of `e_j` with the `k`th summand of `w` depends
on only the `r-1` coordinates other than `k`; its product marginal and the
centered factors make it zero.  The `j`th summand gives

```text
<w,e_j>_(L2(lambda))=rho/||f_j||_2.                        (3.2)
```

Bessel therefore gives exactly

```text
||w||_(L2(lambda))^2
 >= |rho|^2 sum_(j<r)||f_j||_2^(-2).                       (3.3)
```

Since `||V_m||_2^2 -> ||w||_(L2(lambda))^2`, (2.3) is already
(3.3).  It is valid for every abstract proper-product joining; no graph
origin was used.  For the soft parity law, with `|rho|<=1`,

```text
lambda_rho(x)=2^(-r)(1+rho product_i x_i), x_i in {-1,+1}, (3.4)
```

and `f_i(x_i)=x_i`, one has `||w||_2^2=r` while the lower bound is
`r rho^2`; hard parity `|rho|=1` saturates it.

## 4. Literal finite-branch amplification audit

Take `M` triangularly packed branches with common root and all nonroot scalar
addresses jointly escaping.  Let `G_(a,j,k)` be (1.3) for branch `a`.  On an
auxiliary finite sign space with independent Rademachers `epsilon_a`, define

```text
V_(M,k)(epsilon,x)
  =sum_(a<=M) epsilon_a sum_(j<r)G_(a,j,k)(x).             (4.1)
```

The auxiliary signs merely keep the branch ledger orthogonal; they do not
alter `T` or claim a new dynamical limit.  At every nonroot frame of branch
`a`, testing with `epsilon_a f_j` kills every other branch exactly, while
the within-branch contaminations are (2.5).  At the common root, the one
profile has nonzero inner products `rho` with all `M` orthogonal tests
`epsilon_a f_0`.  The profile lower bound is consequently

```text
liminf ||V_(M,k)||_2^2
 >= M |rho|^2 sum_(j<r)||f_j||_2^(-2).                    (4.2)
```

Although the auxiliary sign factor is invariant, every lane coefficient of
`V_(M,k)` has scalar mean tending to zero.  All frame-orthogonality uses the
mixing Koopman action on these centered `epsilon_a tensor L2_0(mu)` lanes;
no mixing of the invariant sign factor is asserted.

But sign orthogonality gives the independent upper ledger

```text
||V_(M,k)||_2^2
 =sum_(a<=M)||sum_(j<r)G_(a,j,k)||_2^2,                   (4.3)
```

which grows linearly in `M` and converges branchwise to
`M||w||_(L2(lambda))^2`.  Thus there is no sublinear upper bound from fixed
lower-order correlations.  Normalizing (4.1) by `M^(-1/2)` keeps the norm
bounded but reduces every profile amplitude by the same factor.

Without the auxiliary signs, cross-branch terms in the square of (4.1) are
correlations on as many as `2(r-1)` sites.  Lower-order mixing does not
control them, so declaring them negligible would be an illegal order
upgrade.  This is exactly where the profile replication attempt stops.

## 5. Current verdict and next pivot

The completely proved origin statement is Lemma 2.1.  Its first attempted
amplification, including the rooted-star packing, collapses to static Bessel
and has matching linear upper and lower energy.  Any continuation of this
family would need a new operation producing more escaping profiles without
the `M^(-1/2)` Hilbert-budget loss.  That assertion is target-sufficient and
is not proved here.  R-670 therefore pivots away from plain Hilbert profile
counting rather than treating (2.3) as progress toward multiple mixing.

## 6. First pivot: coarse capacity on configuration space

This section tests a non-Hilbert-profile operation and then freezes it.  Put
`d=r-1` and represent the translation quotient `Z^r/Z(1,...,1)` by
`p=(p_1,...,p_d)` with the zeroth time equal to zero.  Define the fixed-reader
correlation field

```text
C(p)=int f_0 product_(i=1)^d U^(p_i)f_i dmu.              (6.1)
```

It is a literal scalar-origin field, not an arbitrary assignment.  Its
coordinate gradient is

```text
Delta_j C(p)
 =int f_0 U^(p_j)(Uf_j-f_j)
       product_(1<=i<=d,i!=j)U^(p_i)f_i dmu.              (6.2)
```

In particular

```text
|Delta_j C(p)|
 <= ||f_0||_infinity ||Uf_j-f_j||_1
    product_(1<=i<=d,i!=j)||f_i||_infinity.              (6.3)
```

All formulas are signed and the gradient reader `Uf_j-f_j` is fixed.

### Lemma 6.1 (exact clustered-face limit)

Suppose a sequence of time tuples has a fixed partition into `s<r` clusters:
all within-cluster differences converge to fixed integers and every
between-cluster difference tends to infinity.  Mixing of order `s` gives

```text
int product_(i<r)U^(n_i(m))f_i dmu
 -> product_(clusters A)
       int product_(i in A)U^(ell_(A,i))f_i dmu,          (6.4)
```

after choosing one fixed relative offset `ell_(A,i)` in each cluster.  This
is merely order-`s` mixing applied to the fixed block reader belonging to
each cluster.  In particular, if one role `j` is moved until it collides with
the root while all other roles remain mutually separated and separated from
that pair, (6.4) is zero: the remaining singleton clusters have centered
readers and `r>=3`.

For a bad point `p(m)`, connect `p_j(m)` to zero by the coordinate lattice
path, leaving all other coordinates fixed.  If its length is `L_m`, exact
telescoping and Holder give, for every `q>=1`,

```text
|C(p(m))-C(p(m) with p_j=0)|
 <= L_m^(1-1/q)
    (sum_(edges e on path)|nabla C(e)|^q)^(1/q),          (6.5)

sum_(e on path)|nabla C(e)|^q
 >= |C(p(m))-C(p(m) with p_j=0)|^q/L_m^(q-1).             (6.6)
```

The endpoint tends to zero and the start tends to `rho`, but `L_m->infinity`.
Thus (6.6) supplies no fixed nonzero gradient correlation.

### Proposition 6.2 (critical-capacity sparse-spike stress)

For every `d>=2` there is a bounded function `B:Z^d->[0,1]` and points
`z_m` whose distance from every collision hyperplane and from one another
tends to infinity such that

```text
B(z_m)=1 for every m,
B tends to 0 on every fixed collision-offset sector,
sum_(nearest-neighbor edges)|nabla B|^d < infinity.       (6.7)
```

#### Construction

Choose disjoint lattice balls `Ball(z_m,R_m)` lying deeply inside one Weyl
chamber, with `R_m` and the distance of the ball from its walls tending to
infinity.  On the `m`th ball use the logarithmic cutoff

```text
b_m(x)=max(0,1-log(1+dist(x,z_m))/log R_m),               (6.8)
```

and put `B=sum_m b_m`.  There are `O_d(t^(d-1))` edges at radius `t`, while
the edge gradient in (6.8) is `O(1/(t log R_m))`.  Hence

```text
sum_edges |nabla b_m|^d <= K_d/(log R_m)^(d-1).           (6.9)
```

Choose `R_m` so the right sides are summable, then choose the centers much
farther apart than the radii and the chamber walls.  Disjointness makes the
sum bounded and adds the energies.  Fixed collision-offset sectors meet only
finitely many supports.  QED.

The stress is a coarse scalar field, not claimed to be a dynamical
correlation.  Its purpose is exact: ordinary nondecay on a superlacunary
interior sequence is compatible even with finite critical Sobolev energy.
Qualitative mixing supplies no global energy bound for (6.2) in the first
place.  Moreover (6.2) is signed and preserves all `r` roles.  It has neither
the positivity nor the full-root maximum principle of the registered
nonnegative chi-square capacity mechanism R-257.  Therefore coarse path or
capacity descent is strictly weaker than R-257 and is frozen here.

## 7. Second pivot: logical compactness and finite certificates

This pivot uses continuous first-order compactness for probability algebras.
It formalizes exactly what an infinite coherent catalogue has that unrelated
finite compilers do not.  It also shows that the missing uniformity is
counterexample-strength, so logical compactness alone is not a descent.

Fix pairwise-separated integer tuples `q^m=(q_(m,i))_(i<r)`, a number
`eta>0`, and a countable language containing a probability algebra
automorphism `tau` and named events `A_0,...,A_(r-1)`.  Enumerate all Boolean
terms in the events `tau^z A_i` as `s_1,s_2,...`.  A **mixing schedule** is a
collection of finite integers

```text
N(a,b,k),       a,b,k>=1.                                (7.1)
```

Consider the countable closed theory consisting of the probability-algebra
and invertible measure-preserving automorphism axioms, together with

```text
|mu(s_a meet tau^(-n)s_b)-mu(s_a)mu(s_b)| <= 2^(-k)
 for every a,b,k and every integer |n|>=N(a,b,k),         (7.2)

|mu(meet_(i<r)tau^(-q_(m,i))A_i)-product_i mu(A_i)|
 >= eta                    for every m.                   (7.3)
```

### Theorem 7.1 (uniform finite satisfiability is a counterexample)

If one schedule (7.1) makes every finite subset of (7.2)--(7.3) satisfiable,
then there is an invertible mixing automorphism of a standard probability
space which fails order `r` along the prescribed tuples.

#### Proof

Continuous-logic compactness gives a probability-algebra model of the whole
closed theory.  Let `C` be the metric completion of the countable Boolean
algebra generated by all `tau^z A_i`.  It is separable and `tau`-invariant.
For arbitrary `B,D in C` and `epsilon>0`, choose terms `s_a,s_b` with

```text
mu(B triangle s_a)<delta,  mu(D triangle s_b)<delta,
4 delta + 2^(-k)<epsilon.                                (7.4)
```

For every `|n|>=N(a,b,k)`, changing the two sets changes the intersection
term by at most `2 delta` and the product of their measures by at most
`2 delta`.  Thus (7.2) and (7.4) give the mixing inequality for `B,D`.
The named events belong to `C`, so every lower bound (7.3) remains true.
Every separable complete probability algebra is the measure algebra of a
standard probability space, and its automorphism is represented modulo null
sets by an invertible measure-preserving transformation.  The prescribed
pairwise separation and (7.3) finish the proof.  QED.

The converse is immediate: a fixed mixing bad system supplies its own
schedule `N(a,b,k)` and is one model of every finite subtheory.  Consequently
Theorem 7.1 is an exact equivalence, not evidence for either verdict.

The finite-compiler distinction is now precise.  A compiler for the first
`M` shapes may put its named readers on a support whose diameter and mixing
threshold grow with `M`.  Such compilers do not furnish one schedule (7.1):
a finite subtheory is allowed to request an arbitrary lag beyond the already
fixed `N(a,b,k)`, not merely lags beyond the compiler's later, `M`-dependent
threshold.  The finite Bernoulli lane catalogue also loses top coefficient
with its lane count.  Neither phenomenon verifies the hypothesis of
Theorem 7.1.

Equivalently, an affirmative proof would have to produce, for every proposed
schedule and fixed `eta`, a finite certificate: finitely many two-point
tests and finitely many bad-row constraints which are incompatible.  Logical
compactness does not construct that certificate.  Since a hypothetical bad
one-`T` system itself supplies the common schedule, asking one-T provenance
to supply it only restates the counterexample.  This pivot is therefore
frozen as a quantifier theorem.

## 8. Third pivot: compact-hull uniformization of mixing moduli

Pass to a subsequence on which one fixed permutation orders the roles,

```text
t_0(m)<t_1(m)<...<t_(r-1)(m).                            (8.1)
```

The readers are permuted with their roles, so this loses neither negative
times nor arbitrary signed configurations.  Every adjacent gap tends to
infinity.  At the cut after `k`, put

```text
g_(m,k)=t_(k+1)(m)-t_k(m),
L_(m,k)=product_(i<=k) U^(t_i(m)-t_k(m)) f_i,
R_(m,k)=product_(i>k) U^(t_i(m)-t_(k+1)(m)) f_i.          (8.2)
```

Then the exact cut identity is

```text
c_m=int L_(m,k) U^(g_(m,k))R_(m,k) dmu.                  (8.3)
```

Every block mean tends to zero.  A singleton block is one centered reader;
a larger block contains fewer than `r` pairwise-separated roles, so
lower-order mixing factors its centered means.

### Lemma 8.1 (rate-free uniformity on compact reader hulls)

If `K,L` are norm-precompact bounded subsets of `L2_0(mu)` and `T` is
twofold mixing, then

```text
sup_(F in K,G in L)|<F,U^nG>| -> 0 as |n|->infinity.      (8.4)
```

#### Proof

Given `epsilon`, take finite `delta`-nets `{F_a}` and `{G_b}`.  Mixing gives
one threshold for the finitely many fixed pairs.  Uniformly in `n`,

```text
|<F,U^nG>-<F_a,U^nG_b>|
 <= ||F-F_a||_2||G||_2+||F_a||_2||G-G_b||_2.             (8.5)
```

Choose `delta` from the common norm bound.  QED.

After subtracting the vanishing block means, Lemma 8.1 and (8.3) imply that
compactness of both cut-reader families at any one cut forces `c_m->0`.
Thus a bad row forces at least one nonprecompact coalition family at every
cut.  At an internal cut, a block containing at most `r-2` roles is weakly
null: testing it by one fixed reader uses at most `r-1` separated sites (the
test multiplies the reader at the anchored site and does not add a site).
At an endpoint cut the singleton side is fixed, so the opposite
`(r-1)`-role response family is necessarily nonprecompact.

This gives a quantitative threshold without a mixing rate only after
compactness is already known.  One fixed mixing system and fixed readers do
not provide it.  In a Bernoulli shift with the fixed Rademacher reader `x_0`,
take `t_i(m)=iQ_m` with distinct rapidly increasing `Q_m`.  Every nontrivial
block in (8.2) is a Rademacher monomial on a finite support.  Across `m` those
supports are distinct, so the monomials are orthogonal, weakly null, norm
one, and have no norm-convergent subsequence.  This stress has zero top
defect; its exact role is to refute automatic compactness from scalar
one-T/fixed-reader provenance.

The missing assertion that some cut has two compact coalition hulls is
target-sufficient when combined with Lemma 8.1, but it is not proved and is
not weaker than the registered compact-reader frontiers.

## 9. Duplicate and strength classification

The three operations have now been frozen rather than combined into a false
descent.

1. Lemma 2.1 is a role-deletion profile/Bessel ledger.  Section 3 proves it
   is static for every proper-product law; the finite branch version is the
   same bounded-endpoint/replica budget tested in R-108 and R-214, while the
   triangular common-root input is exactly the R-667 rooted-star packing.
2. The coarse gradient and path formulas are exact, but they preserve all
   `r` roles, lose `L_m^(1-q)`, and admit the logarithmic sparse-spike stress.
   They are strictly weaker than R-257's positive full-root capacity
   mechanism.
3. The logical theorem exactly equates a common finite-satisfiability mixing
   schedule with a genuine counterexample; it is counterexample-strength.
4. Lemma 8.1 is the standard compact-reader uniformity frontier already
   represented by R-624/R-636 and the registered chronological cut-reader
   arguments.  The Bernoulli monomial stress shows why no automatic compact
   hull follows from the hypotheses.

No cross-branch `2(r-1)`-site term was discarded, no soft correlation was
multiplied as a hard constraint, and no moving reader was treated as fixed.
Consequently R-670 proves exact quantifier and no-go lemmas but does not prove
order descent or unrestricted multiple mixing.
