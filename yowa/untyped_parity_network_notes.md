# R-059 — untyped parity networks after cyclic-root homogenization

## 0. Scope and conclusion

Assume the rigorous homogeneous reduction of R-056.  Thus, at a least
failed order `r>=3`, after a fixed mixing extension there are one fixed
centered sign `G`, a nonzero number `c_0`, and separated shapes

```text
E_m={N_0(m),...,N_(r-1)(m)},
N_i(m)=q n_i(m)-i,             q=r+1,                  (0.1)
```

such that every proper sign moment tends to zero and the full moment tends
to `c_0`.  We retain either sign of `c_0` (a global sign flip would not
change it when `r` is even).  The limiting law of
one row is

```text
P_c(s_0,...,s_(r-1))
 =2^(-r)(1+c product_i s_i).                           (0.2)
```

This note tests finite CSP amplification using arbitrary translates of the
untyped Laurent rows

```text
p_m(u)=sum_i u^(N_i(m)).                               (0.3)
```

There are three rigorous conclusions.

1.  The fixed residue signature in (0.1) gives a genuine finite-dimensional
    orientation algebra.  Its cyclic quotient contains two-row endpoint
    certificates, and multiplication by `p_m` admits an adjugate certificate
    with at most `(r+1)!` rows.  Every such lift, however, has a boundary
    block whose exponents still follow `m`.  A congruence modulo
    `u^(qL)-1` does not make that block fixed.

2.  After superlacunary thinning, all translated rows meeting either of two
    fixed endpoints first decompose into uniformly bounded star gadgets.
    This gives an explicit fiber-sensitive coupling for the star case and
    isolates the only possible role of nonstar connectors.

3.  The fixed complement-of-one-residue signature then yields a stronger
    color/cell coupling for **every finite translated network**, with no
    acyclicity, degree, syndrome, or predicate restriction.  After one
    attenuation depending only on `r`, every row has exactly (0.2) while the
    two selected endpoints are product.  Thus no finite CSP argument using
    only the individual canonical row laws can force a two-point defect.

Consequently neither the residue quotient, the profinite identity, nor any
finite Cayley/LDPC/PCP network based only on one-row laws completes the proof.
The surviving input would have to be a simultaneous multirow identity
derived from the one-generator off-diagonal origin.

---

## 1. Homogeneous attenuation and vector rows

The homogeneous bias can be decreased without restoring types.  On one
fixed independent Bernoulli factor choose an iid sign process `Z_k` with
mean `alpha in (0,1)` and replace

```text
G o S^k   by   (G o S^k) Z_k.                          (1.1)
```

For distinct times the Bernoulli signs are independent.  Every proper
moment remains zero, while the full coefficient becomes

```text
c=c_0 alpha^r.                                         (1.2)
```

Thus `c` may be fixed arbitrarily small while the same observable occurs at
every site.  A finite Cartesian `d`-fold power gives labels in
`F_2^d`; the row syndrome consists of iid `Bernoulli(p)` coordinates with

```text
p=(1-c)/2<1/2.                                         (1.3)
```

All attenuations and Cartesian powers are chosen once.  Products and the
Bernoulli extension remain mixing, and all lower mixing orders used in the
least-order reduction remain valid.

---

## 2. The residue module and the tempting finite quotient

Put `v=u^q`.  The Laurent ring is a free module of rank `q` over
`F_2[v,v^(-1)]`, with basis `1,u,...,u^(q-1)`.  In this basis `p_m` has one
monomial component in each residue class except class `1`:

```text
p_m
 =v^(n_0(m)) e_0
  +sum_(i=1)^(r-1) v^(n_i(m)-1) e_(q-i).               (2.1)
```

A translate `u^a p_m` rotates this missing class, with the usual one-cell
carry.  Hence an untyped network is not an arbitrary typed network: it has
`q` cyclic row orientations, and a row of orientation `a` contains exactly
one variable in every residue color except `a+1`.

Set `v=1`, equivalently work in

```text
A_q=F_2[u,u^(-1)]/(u^q-1).                             (2.2)
```

The row becomes

```text
h=1+u^(-1)+...+u^(-(r-1)),                             (2.3)
```

the all-ones residue vector with one coordinate removed.  If `h_a` denotes
the orientation missing color `a`, then for any distinct colors `a,b`,

```text
h_a+h_b=e_a+e_b.                                       (2.4)
```

Thus the residue quotient has a two-row certificate for a two-color
endpoint.  It is the exact complementary-pair geometry and has scalar
relative distance `1/2`.

Equation (2.4) is only a quotient identity.  In the Laurent ring, the two
rows are translates of the full moving polynomial, and their sum is of the
form

```text
(u^a+u^b)p_m,                                          (2.5)
```

not the fixed binomial `u^a+u^b`.  The difference between (2.5) and its
residue image is a multiple of `1+u^q`, with a quotient whose exponents
contain the `n_i(m)`.  Identifying cells modulo `v=1` silently identifies
different variables.  No such identification exists in the original
probability space.

The quotient obstruction is also statistically sharp.  If two row parity
signs `A,B` obey `AB=H`, there is, for every `0<=c<=1/2`, a joint law with

```text
E A=E B=c,             E H=0.                          (2.6)
```

Indeed, take `H` fair.  Conditional on `H=1`, set `A=B` with conditional
mean `2c`; conditional on `H=-1`, take `A` fair and put `B=-A`.  Therefore
the quotient complementary pair by itself cannot turn an arbitrarily small
row bias into a nonzero endpoint bias.

---

## 3. A bounded-row adjugate lift, and why it is still moving

Let `K=F_2(v)`.  Multiplication by `p_m` on the `q`-dimensional
`K`-space with basis `1,u,...,u^(q-1)` has a matrix `M_m(v)`.  Every nonzero
entry of this matrix is a Laurent monomial in `v`: distinct residue terms
of `p_m` cannot enter the same matrix position.  Since
`X^q-v` is irreducible over `F_2(v)` (use the `v`-adic Eisenstein
criterion), this algebra is the field `F_2(u)`, and multiplication by the
nonzero `p_m` is invertible.  Put

```text
D_m(v)=det M_m(v) !=0.                                 (3.1)
```

The adjugate identity gives, for every residue basis vector `u^a`,

```text
D_m(v)u^a
 =sum_(b=0)^(q-1) A_(a,b,m)(v) u^b p_m(u).             (3.2)
```

Each determinant term is a product of monomial entries.  Consequently

```text
|supp D_m|<=q!,
|supp A_(a,b,m)|<=(q-1)!,                              (3.3)
```

and the right side of (3.2), after expansion, uses at most `q!` translated
rows.  This is an actual bounded-row lift, not a quotient congruence.

It does not have a fixed boundary.  Both the monomial exponents in `D_m`
and those in the minors are integer combinations of the moving `n_i(m)`.
Thus (3.2) isolates a bounded-size but moving block `D_m(v)u^a`.  A pair
correlation of the corresponding block character at a moving lag has a
moving test function; qualitative mixing is not uniform over this family.

At `v=1`, multiplication by (2.3) has the elementary form

```text
y_j=S+x_(j-1),             S=sum_j x_j.                (3.4)
```

It is invertible when `q` is even (`r` odd).  When `q` is odd (`r` even),
its kernel is the all-ones line and its image is the even-sum hyperplane.
This explains the parity of `D_m(1)` but supplies no fixed lift: in the
second case `1+v` divides `D_m`, while the remaining factor still moves.

---

## 4. Profinite pairs: exact identity and exact cost

Use the R-061 profinite thinning.  For a divisibility chain `L_j->infinity`,
all sufficiently late `n_i(m)` are coordinatewise congruent modulo `L_j`.
For two such tail shapes `a,b`,

```text
p_a+p_b=(1+u^(qL_j))Q_(a,b,j),                         (4.1)
```

where `Q` is the sum of the `r` rolewise step-`qL_j` paths.  Because the
roles occupy different residues modulo `q`, these paths do not cancel one
another, and before accidental cancellation within a residue their total
length is

```text
sum_i |n_i(a)-n_i(b)|/L_j.                             (4.2)
```

There is no bound on (4.2).  For an explicit stress test, let

```text
n_i(m)=i M_m,
M_m=m!,                                                (4.3)
```

and take `L_j=j!`.  The tuples are pairwise separated, every tail is
coordinatewise `0 mod L_j`, and for `a,b` tending to infinity after `j`,
the quantity (4.2) tends to infinity.  Distinct residues prevent cross-role
cancellation.

For sign characters (4.1) is the pointwise identity

```text
chi_(p_a) chi_(p_b)
 =chi_Q (chi_Q o S^(qL_j)).                            (4.4)
```

The lag tends to infinity, but `chi_Q` changes with `a,b,j`.  In a Bernoulli
shift, characters of distinct finite coordinate sets form an orthonormal
family; one may thin (4.3) so that the `chi_Q` are norm-one, mutually
orthogonal moving tests.  Hence compactness does not turn (4.4) into a
correlation of one fixed observable.  This Bernoulli example audits the
freezing step only; it is not claimed to be a bad off-diagonal row.

Multiplying or subdividing the congruence modulus does not reduce the total
path quotient.  It merely changes the subdivision in (4.2).  A use of
`u^(qL_j)=1` without retaining `Q` is therefore an invalid cost-free lift.

---

## 5. Superlacunary normalization

Pass to a further subsequence and translate every shape so that

```text
0=e_(m,0)<...<e_(m,r-1),
E_m={e_(m,0),...,e_(m,r-1)}.                           (5.1)
```

The small residue corrections in (0.1) do not affect separation.  We may
arrange

```text
g_m=min_(i<j)(e_(m,j)-e_(m,i)),
R_m=e_(m,r-1),
g_m>4 sum_(k<m) R_k.                                   (5.2)
```

Write

```text
D_m={e_(m,j)-e_(m,i):i!=j}.                            (5.3)
```

Then every `d in D_m` satisfies `g_m<=|d|<=R_m`, and the
sets `D_m` are pairwise disjoint.  Translations and negative original times
cause no issue: (5.1) is a common Laurent monomial shift of each normalized
row, while network translations remain arbitrary integers.

Fix two distinct endpoint coordinates `s,t` and put `N=t-s`.  A translated
row of shape `m` which contains `s` is uniquely determined by the role
placed at `s`; hence there are at most `r` distinct such rows.  Every other
coordinate in it is `s+d` for some `d in D_m`.  The analogous assertion
holds at `t`.

---

## 6. Uniform decomposition theorem for endpoint-star rows

Call a row an endpoint-star row if it contains `s` or `t` (possibly both).
Literal repetitions are retained as weights, but count their common support
only once in the intersection geometry.

### Theorem 6.1 (bounded star gadgets)

For every finite family of translated endpoint-star rows from a tail
satisfying (5.2), form a graph on rows by joining two rows when they share a
coordinate outside `{s,t}`.  Every connected component has at most

```text
K_r=2r(1+2r(r-1))                                      (6.1)
```

distinct row supports.  Different components intersect only in `{s,t}`.

#### Proof

Group the at most `r` rows of shape `m` containing `s` into a block `(m,s)`,
and similarly form `(m,t)`.  Two same-side blocks with different shape
indices cannot meet outside the endpoint: an equality `s+d_m=s+d_l` would
give `d_m=d_l`, contrary to the disjointness of the `D_m`.

An opposite-side intersection between blocks `(m,s)` and `(l,t)` has the
form

```text
N=d_m-d_l,             d_m in D_m, d_l in D_l.         (6.2)
```

Call it off-diagonal when `m!=l`.  If an off-diagonal intersection has
largest index `h=max(m,l)`, then

```text
|N|>=g_h-sum_(k<h)R_k.                                 (6.3)
```

No off-diagonal intersection with a different largest index can give the
same `N`.  Indeed, an intersection using only indices below `h` has
absolute value at most `2 sum_(k<h)R_k`, whereas (6.3) is larger; an
intersection with largest index above `h` gives the symmetric contradiction.

Thus all off-diagonal intersections use one common largest index `h`.
For each of the at most `r(r-1)` choices of `d_h`, equation (6.2) determines
the other offset.  Since the `D_l` are disjoint, this offset belongs to at
most one other shape index.  Allowing `h` on either side gives at most
`2r(r-1)` neighboring indices.

Diagonal opposite-side intersections `(m,s)--(m,t)` may occur for
arbitrarily many `m`; a cancellation between two large gaps can equal the
same `N`.  They remain isolated two-block components unless their index is
one of the exceptional indices just counted.  Each index contributes at
most `r` rows on each side.  Hence the exceptional component has at most
the number in (6.1), and every ordinary diagonal component has at most
`2r`.  Rows containing both endpoints already lie in the corresponding two
blocks and do not change the count.  QED.

This argument does not assume generic exponent ratios.  In particular it
allows an exact or near arithmetic progression inside every individual
shape.  Such internal relations only create the bounded diagonal gadgets.

---

## 7. Exact positive coupling for a bounded gadget

The bounded decomposition has a stronger consequence than a scalar cut
estimate.  Work additively over `F_2`.  For a row support `a`, put

```text
chi_a(x)=(-1)^(sum_(v in a)x_v).                       (7.1)
```

### Lemma 7.1 (canonical row extension)

Let a finite gadget have `K` distinct `r`-element row supports, where
`r>=3`.  If `|c|<=1/K`, then

```text
f(x)=1+c sum_(a distinct row) chi_a(x)                 (7.2)
```

is a probability density relative to the uniform law on all gadget
variables.  Its marginal on every row `a` is exactly

```text
2^(-r)(1+c chi_a),                                     (7.3)
```

and its marginal on the two endpoints `{s,t}` is uniform product.

#### Proof

The density is nonnegative because `f>=1-cK`, and its integral is one by
character orthogonality.  When all variables outside one row `a` are
integrated out, the term `chi_a` remains.  Every different row `b` has the
same cardinality and is not contained in `a`, so it has a coordinate in
`b\a` and integrates to zero.  This proves (7.3), including the uniformity
of every proper row marginal.  Since every row has size at least three, no
row support is contained in `{s,t}`; every nonconstant term in (7.2)
therefore vanishes in the endpoint marginal.  QED.

Repeated copies of a row need no new density term: they observe the same
canonical row marginal.  They may carry different predicates, all of which
are nevertheless evaluated under that same correct marginal.

### Theorem 7.2 (fiber-sensitive star-network no-go)

Attenuate the homogeneous coefficient once so that

```text
0<|c|<=1/K_r.                                          (7.4)
```

For every finite endpoint-star network from the superlacunary tail and
every fixed Cartesian dimension `d`, there is a global probability law on
all network labels such that

1. every row has exactly the canonical vector law `P_c^(tensor d)`;
2. the two endpoint labels are independent uniform elements of `F_2^d`.

Consequently, for arbitrary row predicates `R_e` (not necessarily syndrome
measurable), every pointwise soundness inequality

```text
1_L(x_s,x_t)
 <=(eta |E|)^(-1) sum_e R_e(x|_e)                      (7.5)
```

implies

```text
P_product(L)
 <=(eta |E|)^(-1) sum_e E_(P_c^d) R_e.                 (7.6)
```

It therefore cannot give the strict error-versus-product-endpoint
inequality required by the R-049 transfer ledger.

#### Proof

Apply Lemma 7.1 separately to every component from Theorem 6.1.  Each
component law has the same uniform product marginal on `{s,t}`.  Sample the
endpoints once from this marginal and, conditional on them, sample the
auxiliary variables of the different components independently.  Components
share no other variables, so every component marginal and hence every row
marginal is preserved.  Take `d` independent copies of this whole law.
This gives assertions 1--2.  Integrating the pointwise inequality (7.5)
under the constructed law proves (7.6).  QED.

This theorem closes the fiber-symmetrization loophole for the entire
endpoint-star class.  It uses the full row tuple law, not merely its parity
syndrome, so a list-recovery predicate cannot evade it.

---

## 8. Why an arity-only fractional-cut theorem is false

The bounded star decomposition is an origin theorem, not a fact about all
`r`-uniform binary CSPs.  Here is a sharp abstract countertest already for
`r=3`.

Let `H=(V,E)` be an Eulerian graph.  For every edge `e=uv`, choose one of two
rows

```text
{s,u,v}        or        {t,u,v}.                      (8.1)
```

Choose an odd number of each orientation.  Every auxiliary vertex has even
degree, so the sum of all row functionals is `b=e_s+e_t`.  On the endpoint
hyperplane `x_s+x_t=1`, minimizing the row syndrome weight is exactly the
minimum number of unsatisfied edges in a signed graph.

Take `H=K_n` with odd `n`, so it is Eulerian, and choose the orientations
independently and fairly, with an `O(1)` final parity correction.  For each
of the `2^n` auxiliary labelings, the number of unsatisfied random signs is
`Bin(|E|,1/2)`.  Hoeffding's inequality followed by a union bound shows that,
with positive probability,

```text
min_(x_s+x_t=1) |Bx|
 >= |E|/2-O(n^(3/2)).                                  (8.2)
```

No edge is used in both orientations, so there is no complementary row
pair.  To obtain any fixed `r>3`, add the same `r-3` auxiliary variables to
every row and take `|E|` even; their total boundary cancels, and their common
parity only globally flips the signed instance.  The asymptotic bound (8.2)
is unchanged.

Thus absence of complementary pairs and fixed row arity do not imply a
uniform fractional cut below `1/2`.  This model normally requires many
comparable star shapes sharing auxiliary coordinates.  Superlacunary
thinning destroys precisely that geometry, as Theorem 6.1 shows.  The model
is an adversarial finite CSP, not an off-diagonal realization.

---

## 9. Single-shape, arithmetic, and long-certificate tests

### 9.1 One shape

Distinct translates of one nonzero Laurent polynomial are linearly
independent: if `sum_t a_t u^t p=0`, the integral domain property gives
`sum_t a_t u^t=0`.  Hence any finite list of distinct single-shape rows has
full row rank as linear functionals on its finite variable union.  Its
syndrome map is onto.  In particular an odd logical syndrome can be placed
on one selected row, so a long Bezout quotient does not by itself have
robust scalar distance.

### 9.2 Arithmetic-progression shape

For `r=3`, if the transformed shape is

```text
p=1+u^D+u^(2D),                                        (9.1)
```

then

```text
(1+u^D)p=1+u^(3D).                                     (9.2)

```

This is an actual two-row endpoint certificate, not merely a residue
congruence.  Its statistical ceiling is still (2.6): after attenuation to
`c<=1/2`, the two correct noisy-parity row marginals are compatible with a
fair endpoint parity.  A Hamming likelihood test on `d` copies only forces
one row to exceed half the weight when the endpoint difference is the
single atom `1^d`; that atom has product probability `2^(-d)`.  One must
compare its exponent with the local rejection exponent, rather than call it
a fixed positive-probability event uniformly in `d`.

### 9.3 Growing Laurent certificates

Smith/Bezout divisibility can represent a fixed binomial using many shapes
and a number of translations which grows with the tail.  Theorem 7.2 rules
out the case in which all those rows meet a fixed endpoint.  It does not
rule out a hierarchy of nonstar connector rows.  Presentation existence,
presentation length, scalar coset distance, and nonlinear predicate
soundness are four different ledgers and cannot be substituted for one
another.

---

## 10. Exact completion for acyclic nonstar connectors

The star theorem is not the only case in which arbitrary row fibers can be
handled.  Let the distinct row supports form an alpha-acyclic hypergraph:
there is a tree on the rows with the running-intersection property (the rows
containing any fixed variable form a connected subtree).  Intersections of
two distinct `r`-element rows are proper subsets, and the canonical law
(0.2) is uniform on every such separator.

### Lemma 10.1 (junction-tree coupling)

On an alpha-acyclic row hypergraph there is a global law with the exact
canonical marginal on every row.  Its density relative to the uniform law
on all variables is

```text
product_(e in E)(1+c chi_e).                           (10.1)
```

The row characters are linearly independent.  For any two endpoint
variables `s,t`, either no row subfamily has symmetric difference `{s,t}`
and the endpoint marginal is product, or there is a unique such subfamily
`F` and

```text
E chi_{s,t}=c^|F|.                                     (10.2)
```

#### Proof

Glue the canonical row laws successively along a leaf order of the join
tree.  The overlap with the preceding union is the proper separator with
uniform marginal, so the usual conditional gluing is consistent and
preserves every earlier marginal.  The quotient by the separator's uniform
density gives exactly (10.1).

A leaf row has a coordinate outside its neighbor; the running-intersection
property makes that coordinate private to the leaf in the remaining tree.
Peeling leaves proves linear independence of the row characters.  Expanding
(10.1), character orthogonality says that `E chi_{s,t}` is the sum of
`c^|A|` over subfamilies whose symmetric difference is `{s,t}`.  Linear
independence gives at most one such subfamily, proving (10.2).  QED.

The same leaf-private argument also gives the local span identity

```text
span{chi_a:a a row} intersect span{chi_A:A subset e}
 =span{1,chi_e}                                        (10.3)
```

for every row `e`.  In a minimal join subtree representing a character
supported inside `e`, any selected leaf other than `e` has a private
coordinate outside `e`.

This gives an exact small-certificate repair.  If the unique certificate
`F` has `|F|<=K` and `c<=1/K`, use on the whole hypergraph the positive
density

```text
(1+c sum_(e in F) chi_e)
 product_(e notin F)(1+c chi_e).                       (10.4)
```

It is nonnegative.  Row-character independence normalizes it and shows that
the coefficient of every individual row character is exactly `c`; (10.3)
annihilates all proper row coefficients.  The unique monomial which could
produce the endpoint character would use all rows in `F`, but the first
factor in (10.4) permits at most one of them.  Since `r>=3`, `|F|=1` cannot
be the endpoint binomial.  Thus the endpoint marginal is exactly product.
This argument does not assume that the certificate nodes form a connected
subtree.

If instead `|F|->infinity`, (10.2) already makes the endpoint law approach
product.  In `d` independent Cartesian copies its total-variation distance
from product is at most

```text
d c^|F|/2.                                             (10.5)
```

Therefore integrating an arbitrary fiber-sensitive soundness inequality
under the junction-tree coupling differs from the desired product-endpoint
inequality by `o(1)`.  Acyclic nonstar paths, hypertrees, long Laurent
Bezout chains, and repeated-path trees cannot furnish the missing transfer.

The remaining CSP at this stage of the audit must consequently contain a
growing cyclic core.  The
universal Koszul relation

```text
p_b p_a+p_a p_b=0                                     (10.6)
```

shows that such cores are not excluded merely by superlacunarity: it expands
to at most `2r` translated rows and survives for every pair of shapes.  What
is not automatic is robust endpoint soundness after these local cycles are
assembled.

---

## 11. All-network residue coupling

The fixed residue signature in fact supplies the missing adversarial
completion for cyclic cores as well.  This section does not assume acyclicity,
bounded degree, a syndrome predicate, or a bounded number of shapes.

Write every integer site uniquely as

```text
x=q k+a,             0<=a<q.                           (11.1)
```

After discarding a finite prefix, the gap inside every row exceeds `q`.
Hence the `r=q-1` sites of a row have distinct cell indices `k` as well as
distinct residue colors `a`.  The residue colors are exactly all of
`Z/qZ` except one color.

### 11.1 The color secret

Let `A_0,...,A_(q-1)` be signs with density, relative to the uniform law,

```text
f_A(A)=1+gamma sum_(j=0)^(q-1)
                    product_(a!=j) A_a,                (11.2)
```

where

```text
|gamma|<=1/(2q).                                       (11.3)
```

The density is normalized and satisfies `f_A>=1-|gamma|q>=1/2`.
Its Fourier ledger is exact:

```text
E product_(a in I)A_a
 =gamma   if I=[q]\{j} for some j,
 =0       for every nonempty I with |I|<=q-2.          (11.4)
```

There are no other nonzero coefficients except the constant.  Thus the
color part gives the same coefficient `gamma` to every cyclic row
orientation and annihilates every proper subrow.

### 11.2 Cell signs and the same-color endpoint correction

First suppose the two endpoint sites have different residue colors.  Take
independent cell signs `B_k` with mean `theta`, independently of `A`, and set

```text
X_(qk+a)=A_a B_k.                                      (11.5)
```

Every row has full moment `gamma theta^r`, every proper row moment is zero,
and the endpoint signs are independent because their two-color `A` moment
is zero.

It remains to handle endpoints of the same residue.  Write them as

```text
s=q kappa+a,        t=q lambda+a,       kappa!=lambda. (11.6)
```

Let `nu_0` be the following cell law.  All cells other than `kappa,lambda`
are independent signs of mean `theta`.  The endpoint-cell pair is independent
of them and has law

```text
nu_0(b,b')=(1+theta b+theta b')/4.                     (11.7)
```

For `0<theta<=1/4`, this is a full-support probability law with

```text
E b=E b'=theta,             E bb'=0.                  (11.8)
```

The base full cell moment of a row is `theta^r` unless its cell set contains
both `kappa,lambda`; in the latter case it is zero.

Only uniformly many distinct row cell sets are exceptional.  Indeed, if a
translated row contains a site in each endpoint cell, one of its signed
internal gaps belongs to the interval

```text
[q(lambda-kappa)-(q-1),
 q(lambda-kappa)+(q-1)],                               (11.9)
```

which has `2q-1` integer values.  The signed gap sets `D_m` of the
superlacunary shapes are disjoint, so at most `2q-1` shape indices occur.
For one shape, choosing a role and its position in the first cell gives at
most `rq` translations.  Hence the collection `C` of **distinct cell sets**
of exceptional network rows satisfies

```text
|C|<=J_r:=(2q-1)rq.                                   (11.10)
```

Literal row multiplicity does not enlarge `C`.

Define

```text
z(b)=(b-theta)/(1-theta^2),
psi(b,b')=bb'/(1+theta b+theta b'),                    (11.11)
H_C=psi(B_kappa,B_lambda)
       product_(k in C\{kappa,lambda}) z(B_k).         (11.12)
```

The denominator in `psi` is positive.  Directly from (11.7),

```text
E psi=E psi B_kappa=E psi B_lambda=0,
E psi B_kappa B_lambda=1,                              (11.13)
E z=0,                 E zB=1.                        (11.14)
```

For every `r`-element row cell set `D`, independence and (11.13)--(11.14)
therefore give the exact Kronecker identity

```text
E_(nu_0) H_C product_(k in D)B_k =1_(C=D).             (11.15)
```

This remains true when different exceptional sets overlap: if one ordinary
cell of `C` is missing from `D`, its centered `z` factor annihilates the
expectation; if none is missing, both sets have cardinality `r` and hence
`C=D`.

Now use the density

```text
f_B=1+theta^r sum_(C in C) H_C                        (11.16)
```

relative to `nu_0`.  It is normalized.  Moreover, for `theta<=1/4`,

```text
|z|<=4/3,             |psi|<=2,
|H_C|<=M_r:=2(4/3)^(r-2).                              (11.17)
```

Choose `theta` once so that

```text
0<theta<=1/4,
theta^r J_r M_r<=1/2.                                 (11.18)
```

Then `f_B>=1/2`, uniformly in the endpoint separation, the network size,
all row multiplicities, and all overlaps.  Equations (11.15)--(11.16) make
the full `B` moment of every row exactly `theta^r`.

The correction does not disturb the endpoint-cell moments.  In
`E f_B B_kappa B_lambda`, every correction term contains the `r-2>=1`
ordinary centered factors from (11.12), whose expectation is zero; the same
is true for the one-cell moments (and (11.13) already annihilates them).
Consequently

```text
E_(f_B nu_0) B_kappa B_lambda=0.                       (11.19)
```

### Theorem 11.1 (universal finite-network coupling)

Fix `r>=3` and a superlacunary tail of the R-056 shapes.  There is a number
`c_r>0`, depending only on `r`, such that for either sign and every
`0<|c|<=c_r`, every finite multiset of arbitrary translated tail rows and
every two distinct endpoint sites admit a global sign law with

1. exact row marginal `2^(-r)(1+c product_i x_i)` on every row;
2. independent fair endpoint signs.

The assertion remains true in every fixed Cartesian dimension `d`, with the
tensor canonical row law and independent uniform endpoint labels, and hence
for arbitrary row predicates inside the full vector fibers.

#### Proof

Take `gamma=sign(c)/(2q)` and

```text
theta=(|c|/|gamma|)^(1/r).                             (11.20)
```

For example, set

```text
theta_r=min(1/4,(2J_rM_r)^(-1/r)),
c_r=theta_r^r/(2q).                                    (11.20a)
```

Then `|c|<=c_r` makes `theta<=theta_r`, so (11.18) holds.  Sample the
color secret (11.2) independently of the corrected cell law and define `X`
by (11.5).  A row uses `q-1` distinct colors and `r` distinct cells.  Its
full moment is therefore

```text
gamma theta^r=c.                                       (11.21)
```

Every nonempty proper row subset uses at most `q-2` distinct colors, so its
moment is zero by (11.4), irrespective of the cell correlations.  Fourier
inversion gives the asserted full row law.

Each endpoint sign is fair because every `A_a` is fair.  Different-color
endpoints have zero product moment by (11.4); same-color endpoints have
product moment (11.19), since `A_a^2=1`.  Thus the endpoint marginal is
uniform product.  Taking `d` independent copies proves the vector statement.
QED.

Finally match this small coefficient exactly to the dynamical obstruction.
If the R-056 row coefficient is `c_0!=0`, choose `c` of the same sign with

```text
0<|c|<min(|c_0|,c_r),
alpha=(|c|/|c_0|)^(1/r).                               (11.22)
```

Multiplying the homogeneous sign at every time by an independent iid sign
of mean `alpha` changes the full coefficient to `c_0 alpha^r=c` and leaves
all proper limits zero.  This is one fixed mixing extension and one fixed
observable.

For a pointwise network soundness inequality, integrate under the coupling
of Theorem 11.1.  Its left side is the product endpoint probability and
each right-side row predicate has exactly its canonical noisy-parity
expectation.  Thus the strict transfer inequality is impossible, for
syndrome tests and fiber-sensitive tests alike.  Along the dynamical tail,
the finite row laws converge uniformly after a tail cutoff to the canonical
law (there are finitely many Fourier coefficients for fixed `d`), so a
growing multiset of tail labels supplies no nonuniform-convergence loophole.

---

## 12. Final frontier of this mechanism

A nonstar row may connect auxiliary variables belonging to different
bounded star gadgets, so the conditional product proof of Theorem 7.2 alone
did not cover it.  The color/cell coupling in Theorem 11.1 does: it matches
all rows simultaneously and makes no assumption on their intersection
graph, cyclic core, rank, or predicates.

Conversely, importing an LDPC or PCP theorem is not yet valid.  A suitable
construction would have to provide, uniformly along every superlacunary
tail:

1. rows which are actual translates of the available `p_m`, including their
   fixed residue signatures;
2. two fixed endpoint label observables at a lag tending to infinity;
3. a pointwise soundness constant independent of the moving tuple;
4. one-row rejection computed under the exact canonical full row law, not
   an independent external channel;
5. an error/product-event inequality with all alphabet-size exponents
   included; and
6. no periodic identification `u^(qL)=1` unless the Laurent quotient and its
   cost are explicitly lifted.

The abstract signed-graph construction in Section 8 shows why a blanket
hypergraph-cut theorem could not have supplied this conclusion.  What kills
the translated networks is the extra complement-of-one-residue signature,
not arity or pairwise independence alone.  Endpoint stars, acyclic and cyclic
nonstar connectors, arbitrary Tanner expansion, literal repetitions,
bounded adjugate gadgets, and arbitrary predicates inside full row fibers
are all covered by Theorem 11.1.

The exact conclusion for this family is therefore:

```text
No finite translated CSP whose only probabilistic input is the canonical
full law of each homogeneous bad row can force a nonproduct law on two
fixed endpoint labels.
```

This is a complete adversarial no-go for the finite-network mechanism, not a
proof of multiple mixing.  A new route would have to use information beyond
all individual canonical row marginals--for example a rigorously derived
joint law of overlapping rows peculiar to their simultaneous off-diagonal
origin.  Invoking that extra law without proving it would restore the
original compatibility problem.

---

## 13. Quantifier and adversarial audit

* The common time normalization and all Laurent shifts allow negative
  original times and arbitrary negative network translations.
* Superlacunary thinning is applied only after retaining a nonzero bad
  correlation subsequence.  It preserves the original ordinary-limit
  countersequence.
* The dimension `d`, attenuation, observables, and endpoint event are fixed
  before a mixing limit is invoked.
* Theorem 7.2 constructs full row marginals, so it covers syndrome tests,
  Hamming likelihoods, randomized boundaries, and fiber-sensitive tests.
* The product endpoint event in (7.6) may depend on fixed `d`, but its
  probability must be compared with the local-error exponent when `d` is
  selected.  A probability such as `2^(-d)` is not a dimension-uniform
  constant.
* The adjugate and profinite identities retain their moving boundary
  observables.  No weak limit of those observables is substituted into a
  moving-lag correlation.
* The signed Eulerian model tests an intermediate combinatorial lemma only;
  it is not asserted to arise as an off-diagonal limit of a mixing action.
* In Theorem 11.1 the exceptional objects are distinct **cell sets**, not row
  occurrences.  Their number is bounded before multiplicities and before
  the correction density is formed.
* The correction identity (11.15) is exact even for overlapping cell sets;
  positivity (11.18) is uniform in the endpoint gap and network size.
* The sign of the original homogeneous coefficient is carried by `gamma`;
  the iid attenuation in (11.22) changes only its magnitude, so even orders
  cause no sign error.

## 14. Registry diagnosis

The entire finite translated-CSP family is blocked by the explicit positive
coupling of Theorem 11.1, not by an appeal to arbitrary pairwise-independent
joinings.  The residue signature first introduced to homogenize the roles is
also what permits the complement-color secret and the bounded endpoint-cell
repair.  Any reopening must derive and use simultaneous multirow
off-diagonal information not determined by the exact one-row laws; changing
the code, predicate, Tanner graph, likelihood statistic, or Laurent
presentation alone cannot evade the coupling.
