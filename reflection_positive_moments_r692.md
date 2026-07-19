# R-692 — Reflection-positive moments, Toeplitz completions, and the fixed-core frontier

## 0. Scope and outcome

This note starts after the exact homogeneous balanced-sign reduction at a
least failed order.  Thus `r>=3`, `T` is mixing of every order below `r`,

```text
X_n=X o T^n,                 X in {-1,+1},       E X=0,       (0.1)
```

and, along a signed pairwise-separated row

```text
P_m={n_0(m),...,n_(r-1)(m)},
g_m=min_(i!=j)|n_i(m)-n_j(m)| -> infinity,             (0.2)
```

one has, after an ordinary subsequence,

```text
rho_m=E product_(i<r) X_(n_i(m)) -> rho != 0.           (0.3)
```

No joining classification is assumed.  Every limit below is an ordinary
subsequential limit, except where a finite exact model is explicitly being
constructed.

The positive-matrix calculation can be completed exactly.

1.  The limiting law at one row is the pure top-parity law

    ```text
    nu_rho(x)=2^(-r)(1+rho product_i x_i).              (0.4)
    ```

    Its full Boolean moment matrix is a direct sum of
    `2^(r-1)` copies of `[[1,rho],[rho,1]]`.  The matrix made from the role
    signs and all one-role toggles is `[[I,rho I],[rho I,I]]`.  Every Schur
    complement, exterior minor, polynomial square, and finite tensor power
    is positive for the entire sharp interval `|rho|<=1`.  Hence no
    one-row finite-degree SOS certificate forces `rho=0`.

2.  There is a genuine positive cross-shape lemma.  If `C_m` is any
    moving sign and `d_1(m),...,d_K(m)` are pairwise separated, then

    ```text
    sum_(j<=K)|E C_m X_(d_j(m))|^2 <= 1+o(1).           (0.5)
    ```

    This is the exact fixed-core/Hamming-star Bessel bound.  In particular,
    correlations of `r`-shapes sharing one `(r-1)`-site core have an
    `ell_2` budget.  More generally, an arbitrarily large pack of full-row
    monomials with asymptotically zero pairwise products would force their
    means to zero.  What is not supplied by stationarity is a way to turn
    one bad moving shape into arbitrarily many bad extensions of one common
    core.

3.  Ordinary Toeplitz positivity is available, but reverse/Hankel
    positivity is not.  Already in a fair Bernoulli shift, for
    `F=X_0+lambda X_1`, the reflected `2 by 2` matrix is

    ```text
    [[1+lambda^2, lambda], [lambda,0]],                 (0.6)
    ```

    of determinant `-lambda^2`.  The honest conditional-square reflection
    of (0.4) is positive, but its only nonconstant eigenvalue is `rho^2`;
    it preserves rather than eliminates the top secret.

4.  The finite-stage obstruction is sharp.  Given a finite common-translate
    window of diameter below `L`, then any finite shape whose minimum gap is
    at least `L`, and `|rho|<1`, an explicit primitive finite-state
    *homogeneous scalar* Markov chain makes those translated row vectors iid
    with law (0.4).  The same construction works for soft quasigroup laws.
    Thus every such one-shape finite block-Toeplitz, Gram, SOS,
    reflection-square, or common-translate test can occur inside an
    all-orders-mixing system whose memory depends on the tested shape and
    moment window.  The order is window first, sufficiently separated shape
    second; this does not realize arbitrarily wide windows for one shape
    fixed in advance.

5.  There are superlacunary signed rows whose nonzero difference spectra
    are disjoint and Sidon.  Two independently translated rows then meet in
    at most one site.  Consequently an overlap/SOS certificate which lowers
    the number of sites must use an index or reader radius growing with the
    row.  A fixed moment window cannot make the needed cancellation.

6.  Cross-row positivity by itself also has exact completions.  Infinitely
    many independent parity rows give the Schur-complement completion
    `rho^2 J+(1-rho^2)I`.  A single stationary sign process can even have
    independent coordinate pairs and the same nonzero separated triple
    moment on every arithmetic progression; its hidden invariant factor is
    exactly why the ambient transformation is not mixing.  Thus an argument
    must use twofold mixing for *all fixed block observables*, together with
    the persistence of one fixed reader, rather than coordinate-pair
    moments and stationarity alone.

The strongest positive lemma in this branch is (0.5), together with the
finite-window homogeneous compiler showing its sharp scope.  The missing
step is precisely a fixed-reader localization theorem which replicates a
nonzero full correlation on arbitrarily many extensions of one fixed
proper core, or an equally strong cross-row compatibility not representable
by the completions below.  No such step is proved here, so this note does
not claim the unrestricted all-order conclusion.

---

## 1. The exact limiting sign law

Write `R=[r]` and, for `A subset R`,

```text
chi_A(x)=product_(i in A)x_i,        chi_empty=1.       (1.1)
```

Let `nu_m` be the law of `(X_(n_i(m)))_(i<r)`.  Minimality of `r` gives

```text
hat nu_m(A)=E chi_A -> 0
                    for every nonempty proper A subset R, (1.2)
hat nu_m(empty)=1,
hat nu_m(R)=rho_m ->rho.                                  (1.3)
```

This uses order `|A|<r` mixing along the subtuple indexed by `A`; the
subtuple remains pairwise separated even when the original times have
arbitrary signs or are interlaced.

Fourier inversion on the sign cube is exact:

```text
nu_m({x})=2^(-r) sum_(A subset R) hat nu_m(A) chi_A(x).
                                                               (1.4)
```

Therefore `nu_m` converges in total variation to (0.4).  Positivity of the
limit gives the sharp and only scalar constraint

```text
-1<=rho<=1.                                                (1.5)
```

The endpoints are the two hard parity laws; every strict interior point is
full support.

### 1.1 The full moment Gram matrix

Index all Boolean monomials by subsets of `R`.  Their Gram matrix is

```text
M_rho(A,B)=E_(nu_rho) chi_A chi_B
           =hat nu_rho(A triangle B).                     (1.6)
```

Thus

```text
M_rho(A,B)=1       if A=B,
             rho  if B=R\A,
             0    otherwise.                              (1.7)
```

Choose one representative from every complementary pair `{A,R\A}`.  In
that basis

```text
M_rho = direct_sum_(2^(r-1) pairs)
          [[1,rho],[rho,1]].                              (1.8)
```

Its eigenvalues are `1+rho` and `1-rho`, each with multiplicity
`2^(r-1)`.  For a real polynomial

```text
q=sum_(A subset R)a_A chi_A,
```

one has the literal SOS ledger

```text
E q^2 =sum_({A,A^c})
        [a_A^2+a_(A^c)^2+2rho a_A a_(A^c)].            (1.9)
```

Consequently *all* finite polynomial-square inequalities on one row are
equivalent to `|rho|<=1`.  Principal minors, Schur complements, compound
matrices, exterior powers, and positive polynomial combinations cannot
shrink this interval, since (0.4) is itself a probability law throughout
the interval.

### 1.2 Role signs versus one-role toggles

Put

```text
Y=chi_R,        A_i=x_i,        B_i=Yx_i=chi_(R\{i}). (1.10)
```

For `r>=3`, the limiting Gram entries are

```text
E A_iA_j=delta_(ij),
E B_iB_j=delta_(ij),
E A_iB_j=rho delta_(ij).                               (1.11)
```

Indeed, every off-diagonal product in (1.11) is a nonempty proper Walsh
monomial.  Hence

```text
Gram(A_0,...,A_(r-1),B_0,...,B_(r-1))
   =[[I_r,rho I_r],[rho I_r,I_r]].                      (1.12)
```

The Schur complement is `(1-rho^2)I_r`; the two eigenspaces have eigenvalues
`1+rho` and `1-rho`, each `r` times.  This is the exact matrix behind all
one-role-toggle Cauchy--Schwarz and exterior-minor attempts.  Hard parity
saturates it without producing any proper-role correlation.

---

## 2. Honest reflection squares do not descend the order

Disintegrate (0.4) over the first sign `x_0`.  Given `x_0`, the remaining
arm `y=(x_1,...,x_(r-1))` has density

```text
2^(-(r-1))[1+rho x_0 product_i y_i].                   (2.1)
```

Take two conditionally iid arms `y,z` over the same `x_0`, then forget the
anchor.  Averaging the product of the two densities over the fair anchor
gives

```text
2^(-2(r-1))[1+rho^2(product_i y_i)(product_i z_i)].    (2.2)
```

This is an honest reflection-positive coupling.  If `Q` is conditional
expectation from one arm to the anchor and `P=Q^*Q` is its arm-to-arm
operator, the Walsh basis diagonalizes `P`:

```text
P 1=1,
P chi_(full arm)=rho^2 chi_(full arm),
P chi_A=0              for nonempty proper A.           (2.3)
```

Thus `0<=P<=I` is exact, but the top eigenvalue is merely squared.  Iterated
conditional squares replace `rho` by `rho^(2^d)` while doubling protected
arms.  For strict soft parity this tends to zero only in the enlarged
conditional-square hierarchy; it does not imply that the original `rho`
vanishes.  For hard parity the eigenvalue remains one at every depth.

This calculation also explains why exterior positivity adds nothing: every
compound eigenvalue is a product of numbers from `{1,rho^2,0}`.

---

## 3. Toeplitz positivity versus an unlicensed reflected Hankel form

For one fixed real `F in L2(mu)` and integers `q_1,...,q_K`, stationarity
gives the genuine Gram matrix

```text
C_(ab)=E (F o T^(q_a))(F o T^(q_b))
      =c(q_b-q_a),                                     (3.1)
```

which is Toeplitz-positive.  A proposed reflected matrix instead has
entries `c(q_a+q_b)`.  It is not a Gram matrix unless the system carries an
additional reflection-positive involution with the correct algebra.

### Proposition 3.1 (Bernoulli Hankel obstruction)

In a fair Bernoulli sign shift let

```text
F=X_0+lambda X_1,              lambda !=0.              (3.2)
```

Then

```text
c(0)=1+lambda^2,       c(1)=lambda,       c(2)=0.       (3.3)
```

The reflected corner at indices `{0,1}` is exactly (0.6), whose determinant
is `-lambda^2<0`.

#### Proof

Expand products of the independent centered signs.  Only matching site
indices survive, giving (3.3), and the determinant is immediate.  QED.

The example is already reversible as a Bernoulli process.  The issue is not
time reversibility of the law; it is that the raw Hankel pairing is not the
positive Osterwalder--Schrader form on a licensed half-algebra.

### 3.1 Exact block-Toeplitz completion

For every `|rho|<=1` there is also a positive completion saturating the
toggle matrix at every time.  Let `(A_n,B_n)_(n in Z)` be iid sign pairs with

```text
E A_n=E B_n=0,             E A_nB_n=rho.              (3.4)
```

For any distinct `q_1,...,q_K`, the Gram matrix of all `A_(q_a),B_(q_a)` is

```text
I_K tensor [[1,rho],[rho,1]].                          (3.5)
```

This is the constant matrix-valued spectral density completion.  All its
Schur complements and exterior minors are nonnegative on the sharp interval
`|rho|<=1`.  It is a literal Bernoulli `Z`-process, not merely an abstract
matrix.

---

## 4. The fixed-core positive lemma

The following statement is the useful surviving consequence of positive
cross-shape moments.

### Theorem 4.1 (moving fixed-core/Hamming-star Bessel bound)

Let `C_m` be arbitrary real signs in `L2(mu)`; in particular, `C_m` may be
a product over a moving `(r-1)`-site core.  Fix `K`.  Let
`d_1(m),...,d_K(m)` be integer sequences satisfying

```text
min_(j!=k)|d_j(m)-d_k(m)| -> infinity.                 (4.1)
```

Put

```text
a_(j,m)=E C_m X_(d_j(m)).                              (4.2)
```

If `T` is twofold mixing and `E X=0`, then

```text
limsup_m sum_(j<=K)|a_(j,m)|^2 <=1.                    (4.3)
```

More precisely, if

```text
G_m(j,k)=E X_(d_j(m))X_(d_k(m)),                       (4.4)
```

then `G_m->I_K`.  Whenever `G_m` is invertible,

```text
a_m^T G_m^(-1)a_m <= ||C_m||_2^2=1.                   (4.5)
```

#### Proof

The matrix `G_m` is the Gram matrix of the site signs.  Twofold mixing and
(4.1) give every off-diagonal entry `o(1)`, while the diagonal is one.
Let `V_m` be their span.  The orthogonal projection of `C_m` onto `V_m` has
coefficient vector `G_m^(-1)a_m` and squared norm
`a_m^T G_m^(-1)a_m`.  Projection contractivity gives (4.5); taking limits
gives (4.3).  No convergence or fixedness of `C_m` was used.  QED.

### 4.1 Shape form

Let

```text
C_m=product_(s in H_m)X_s,               |H_m|=r-1,   (4.6)
Y_(j,m)=C_m X_(d_j(m)).                                  (4.7)
```

Then the `r`-site shapes `H_m union {d_j(m)}` share the same core, and

```text
E Y_(j,m)Y_(k,m)=E X_(d_j(m))X_(d_k(m))->0            (4.8)
```

for `j!=k`.  Their full correlations therefore obey the `ell_2` budget
(4.3).  This remains valid when all core sites and extension sites are
signed and interlaced.

For `r=3`, sorting `P_m={a_m<b_m<c_m}` and reflecting the last point across
the sum of the first two gives

```text
Q_m={a_m,b_m,a_m+b_m-c_m}.                             (4.9)
```

The two shapes share the core `{a_m,b_m}` and

```text
Y_(P_m)Y_(Q_m)=X_(c_m)X_(a_m+b_m-c_m).                (4.10)
```

The two unmatched sites are separated by

```text
2c_m-a_m-b_m=(c_m-a_m)+(c_m-b_m)>=2g_m.               (4.11)
```

Hence, if the correlations on `P_m,Q_m` converge to `rho,tau`, positivity
gives the exact reflected-neighbor inequality

```text
rho^2+tau^2<=1.                                        (4.12)
```

It does not say that `tau=rho`; a one-shape compiler can make `rho` nonzero
and `tau` zero.

### 4.2 General orthogonal-pack criterion

The same Schur complement is useful without a common-core description.
Suppose signs `Y_(1,m),...,Y_(K,m)` satisfy

```text
E Y_(j,m)->b_j,
E Y_(j,m)Y_(k,m)->0                 (j!=k).             (4.13)
```

The augmented Gram matrix of `1,Y_1,...,Y_K` has limiting Schur complement
`I-bb^T`, so

```text
sum_j b_j^2<=1.                                         (4.14)
```

In the approximate equal-mean form, if every mean has the same sign and
modulus at least `beta`, while every off-diagonal product has modulus at
most `epsilon`, Cauchy--Schwarz applied to `sum_jY_j` gives

```text
beta^2 <= 1/K+(1-1/K)epsilon.                          (4.15)
```

Thus arbitrary packs with `K->infinity`, `epsilon->0` would prove the
desired vanishing.  The hard issue is creating the pack while retaining
the nonzero means.

If instead one freezes finitely many bad row observables and translates
them far apart, twofold mixing gives

```text
E Y_j o T^(q_j) Y_k o T^(q_k)
   ->(E Y_j)(E Y_k),                                   (4.16)
```

not zero.  The corresponding exact completion is

```text
C=(1-rho^2)I_K+rho^2 J_K,                              (4.17)
```

and the augmented Schur complement is `(1-rho^2)I_K`.  Therefore free
common translations orthogonalize only the centered residuals; they do not
remove the constant component which carries the bad mean.

---

## 5. Legal finite common translates and tensor saturation

The finite replica operation is valid, but its positivity is again sharp.

### Lemma 5.1 (row first, shifts second)

Let `T` be twofold mixing and `P` a fixed finite measurable partition.  For
every finite `K`, `eta>0`, spacing floor `L`, and finite forbidden set
`D subset Z`, there are integers

```text
q_1=0,q_2,...,q_K                                      (5.1)
```

whose pairwise differences avoid `D`, have modulus greater than `L`, and
such that

```text
d_TV(Law((P o T^(q_a))_(a<=K)),Law(P)^K)<eta.          (5.2)
```

#### Proof

Assume `q_1,...,q_(k-1)` have been selected.  Every atom of their joint
partition is a fixed measurable set.  For a candidate `q->+infinity`,
twofold mixing makes each of the finitely many intersections of such an
atom with a `q`-translate of an atom of `P` approach the product of their
measures.  Choose one sufficiently large `q_k` satisfying all finite error,
spacing, and forbidden-difference requirements.  Summing atom errors gives
the required TV estimate.  Induct on `k`.  QED.

The partition must be frozen before the shifts are selected.  In the
present application one first freezes `m`, takes `P` to contain the whole
finite name of row `P_m`, and only then chooses the replicas.

For the limiting parity law, `K` iid replicas have full moment matrix

```text
M_rho^(tensor K).                                      (5.3)
```

Every Walsh monomial has nonzero expectation only when, in each replica it
touches, it uses either no role or all `r` roles.  Its value is the
corresponding power of `rho`.  Since (5.3) is a moment matrix of an actual
probability law, finite tensoring, Schur complements, exterior powers, and
arbitrary finite SOS combinations again impose only `|rho|<=1`.

For odd `K`, if `Y_a` is the full parity of replica `a`, then

```text
H_K=sign(sum_(a<=K)Y_a)                                (5.4)
```

has mean

```text
h_K(rho)=P(Bin(K,(1+rho)/2)>K/2)
          -P(Bin(K,(1+rho)/2)<K/2),                    (5.5)
```

which tends to `sign(rho)` when `rho!=0`.  This is exact full-row
hardening.  Every term that detects it completes all roles in at least one
replica; no proper-role SOS has been produced.

### 5.1 A finite-window parity completion

Let `A` be any finite probability space with law `u` and let
`phi:A->{-1,+1}` be balanced.  On `A^r` define

```text
dP_rho/d(u^r)=1+rho product_i phi(a_i).                (5.6)
```

Every proper role marginal is exactly `u^S`, while

```text
E_(P_rho) product_i phi(a_i)=rho.                      (5.7)
```

Taking `A={-1,+1}^Q`, `u` uniform, and `phi(a)=a_0` realizes every fixed
finite within-role moment window.  Its complete polynomial moment matrix is
positive for all `|rho|<=1`.  Therefore merely enlarging a fixed Toeplitz
window from one site to a finite block cannot yield a rowwise SOS
contradiction.  The window must interact with physical origin across
infinitely many shapes.

---

## 6. A homogeneous finite-window one-shape compiler

The preceding finite completions have literal scalar stationary
realizations.

### Theorem 6.1 (primitive homogeneous parity-block compiler)

Fix

```text
D={0=d_0<d_1<...<d_(r-1)=b},                           (6.1)
```

an integer `L>=1` such that

```text
min_(i!=j)|d_i-d_j|>=L,                                (6.2)
```

and `|rho|<1`.  There is a stationary primitive order-`b` binary Markov
chain `(X_n)` for which the `L` row vectors

```text
(X_(q+d_0),...,X_(q+d_(r-1))),       0<=q<L,          (6.3)
```

are iid, each with law `nu_rho`.

The transition which appends `X_n=z` is

```text
P(X_n=z | X_(n-b),...,X_(n-1))
 =1/2[1+rho z product_(i<r-1)X_(n-b+d_i)].             (6.4)
```

#### Proof

First check stationarity.  Give every `b`-block the uniform mass `2^(-b)`.
For a proposed new block, sum the incoming transition weights over the two
possible oldest signs `X_(n-b)`.  That sign occurs exactly once in the
product in (6.4), so the `rho` terms cancel and the incoming mass is again
`2^(-b)`.

Every edge of the binary de Bruijn graph has probability at least
`(1-|rho|)/2>0`.  From any state to any target state, append the `b` target
symbols; hence the `b`th transition matrix power is strictly positive.
The chain is primitive.

Now start with the uniform block `(X_0,...,X_(b-1))`.  Condition (6.2)
makes the intervals

```text
[d_i,d_i+L-1],             0<=i<r,                    (6.5)
```

pairwise disjoint.  More explicitly, separation from the last site `b`
gives

```text
d_i+L-1<=b-1                    for every i<r-1,       (6.5a)
```

so every predictor in every one of the `L` rows lies in the *initial*
uniform `b`-block; none is an earlier output.  Those predictor intervals
are mutually disjoint, hence all predictor signs used at different `q` are
independent.  The interval `[b,b+L-1]` consists of the successive outputs,
whose transition coins are independent.  At each `q`, (6.4) gives the pure
parity law on the row in (6.3), and these two facts make the `L` complete
row vectors iid.  QED.

A primitive finite-state stationary Markov shift is mixing of all orders:
for cylinders ordered in time, insert the transition powers across the
gaps; primitivity gives convergence of each power to the stationary
rank-one kernel, and finite cylinder approximation extends this to all
measurable sets.  Thus Theorem 6.1 is an exact one-shape stress *inside an
all-orders-mixing system*.

The construction handles arbitrary signed/interlaced shapes: translate and
sort the finite set of times to obtain (6.1).  For a pairwise-separated row,
condition (6.2) holds for every fixed `L` once `m` is large.  The memory
`b`, however, grows with the tested shape.  It is not one fixed chain
supporting a persistent bad row.

Hard parity `rho=+-1` makes (6.4) deterministic and need not be primitive.
But strict soft parameters can approach either endpoint, so every finite
continuous PSD or SOS inequality valid for primitive systems must also
respect the hard limiting matrices.

### 6.1 Quasigroup version

Let `A` have `q` symbols and let `F:A^(r-1)->A` be a quasigroup in every
argument.  For `0<=epsilon<1`, replace (6.4) by

```text
P(X_n=z | past)
 =(1-epsilon)/q
   +epsilon 1_{z=F(X_(n-b+d_0),...,X_(n-b+d_(r-2)))}. (6.6)
```

Uniform `b`-block stationarity follows by summing over the oldest predictor:
the quasigroup property makes exactly one value solve the displayed
equation.  Every de Bruijn edge has positive probability, so the chain is
primitive.  Under (6.2), the `L` selected role rows are iid with law

```text
q^(-(r-1))[(1-epsilon)/q
             +epsilon 1_{z=F(a_0,...,a_(r-2))}].      (6.7)
```

Every proper role marginal is uniform product.  This supplies an exact
soft quasigroup stress for all finite moment and block-Toeplitz matrices,
not just binary parity matrices.

### 6.2 Consequence for one-shape finite-degree certificates

Fix one shape and any proposed certificate which inspects only:

* finitely many common translates;
* finitely many monomials or bounded functions of those sites;
* finitely many Toeplitz, reflected conditional-square, Schur, exterior, or
  SOS operations; and
* the rowwise proper-role product identities.

Choose `L` large enough to contain its common-translate window, then choose
that one shape satisfying (6.2).  Theorem 6.1 realizes the resulting
one-shape finite table with any strict `rho!=0` inside a primitive
all-orders-mixing chain.  Hence such a certificate cannot have a conclusion
`rho=0` based only on that table.  This statement deliberately does **not**
claim simultaneous realization of an arbitrary finite catalogue of
different, mutually constrained shapes.  Cross-shape compatibility is the
possible source of additional information.  A successful argument must use
that compatibility for *one fixed chain and one fixed reader across
infinitely many growing shapes*.  Allowing `L` or the memory/radius to grow
after the shape is exactly the moving-reader escape, not a fixed
proper-role witness.

---

## 7. Superlacunary collision and moment-index growth

Positive matrices become informative only when pointwise cancellations
turn a cross entry into a lower-order correlation.  Arbitrary separated
rows need not contain the required overlap geometry.

### Proposition 7.1 (difference-disjoint Sidon rows)

Fix `r>=3`.  Choose integers `B_m>=3` recursively so fast that

```text
B_(m+1)>2 B_m^(r-1),                                   (7.1)
```

and put

```text
P_m={0,B_m,B_m^2,...,B_m^(r-1)}.                       (7.2)
```

Then:

1. every `P_m` is Sidon in differences: an equality
   `B_m^j-B_m^i=B_m^l-B_m^k!=0` forces `(i,j)=(k,l)`;
2. the nonzero absolute difference spectra of distinct `P_m` are disjoint;
3. for `(m,q)!=(l,q')`, the translates `P_m+q` and `P_l+q'` meet in at most
   one point.

#### Proof

For item 1, the `B_m`-adic valuation of `B_m^j-B_m^i` is the smaller
exponent, because `B_m^(j-i)-1` is not divisible by `B_m`.  Equality first
forces the smaller exponents equal and then the larger exponents equal.
For item 2, every nonzero difference of `P_m` is at most `B_m^(r-1)`, while
every nonzero difference of `P_(m+1)` is at least `B_(m+1)-1` and (7.1)
separates the ranges; recursion handles nonadjacent rows.  If two translated
sets shared two points, subtracting those equalities would give a common
nonzero difference.  Items 1--2 then force the same ordered pair and the
same translation, proving item 3.  QED.

For two distinct translates in this family,

```text
|(P_m+q) triangle (P_l+q')|>=2r-2>=r.                 (7.3)
```

Thus least-order mixing supplies no value for their product.  A reflected
copy can overlap a Sidon set in two points, but no more when the set also
has distinct unordered pair sums; its symmetric difference still has
`2r-4` sites, below `r` only in the triple case already covered by (4.12).

There is also a literal radius statement for Bernoulli Walsh readers.  If
fixed nonempty finite supports `S_i subset[-R,R]` are translated to role
sites `n_i(m)`, then `g_m>2R` makes the sets `n_i(m)+S_i` pairwise disjoint.
Their symmetric difference cannot be empty, so the expectation of the full
Walsh product in a fair Bernoulli shift is zero.  Any Walsh cancellation
certificate producing a nonzero full moment must therefore have

```text
R>=g_m/2                                                   (7.4)
```

along some row, or must use a support indexed by the row differences.  In
either case the moment index/reader radius moves to infinity.

Proposition 7.1 is not asserted to be a bad row in a mixing system.  It is
the adversarial geometry which any purported universal collision pack must
handle.

---

## 8. Cross-row matrices and same-`Z` stresses

### 8.1 The canonical infinite completion

Let `Y_1,Y_2,...` be independent signs with common mean `rho`.  For the
first `K`, their Gram matrix is (4.17), and the augmented Gram matrix with
the constant has Schur complement `(1-rho^2)I_K`.  Equivalently, build
independent parity blocks as follows.  For each row label `m`, take
`r-1` fair signs `Z_(m,1),...,Z_(m,r-1)` and an independent sign `B_m` with
mean `rho`, then set

```text
Z_(m,r)=B_m product_(i<r)Z_(m,i).                      (8.1)
```

Every row has law `nu_rho`, all different row blocks are independent, and
the full row parity is `B_m`.  This is an exact probability model for every
finite cross-row PSD matrix.

One can make the row label family live in one mixing `Z`-action: take iid
copies of (8.1) at each ordinary time `q`, independently for every `m`, and
let the Bernoulli shift move `q`.  Then every row label has iid common
translates and all cross-row matrices have the canonical completion.  The
defect is that the readers depend on `(m,i)`; this is not one homogeneous
reader sampled at the physical sites of infinitely many shapes.

### 8.2 A fixed homogeneous stationary sign with infinitely many bad shapes

The following exact model tests stationarity and cross-row matrices in one
scalar sign process.  Let `(a,b)` be Haar on the two-torus, let
`(u_n)_(n in Z)` be iid uniform on `[0,1]`, and define

```text
S(a,b,u)=(a,b+a,shift(u)).                              (8.2)
```

Put

```text
h(t)=[cos(2pi t)+cos(4pi t)]/2                         (8.3)
```

and let `X` be `+1` when `u_0<=(1+h(b))/2`, and `-1` otherwise.  Then `X`
is balanced.  Conditional independence of the threshold coins gives, at
distinct times,

```text
E product_j X_(n_j)=int_(T^2) product_j h(b+n_ja) da db. (8.4)
```

The nonzero Fourier coefficients of `h` are `hat h(+-1)=hat h(+-2)=1/4`.
For two distinct times, the frequency equations

```text
k+l=0,             nk+ml=0                            (8.5)
```

have only `k=l=0`, outside that support.  Hence every two distinct displayed
signs are independent.  For every nonzero `N`, the triple at `(0,N,2N)` has
only the solutions `(1,-2,1)` and `(-1,2,-1)`, so

```text
E X_0X_NX_(2N)=2(1/4)^3=1/32.                         (8.6)
```

Thus all Gram matrices, coordinate two-point mixing statements, stationarity
identities, and infinitely many separated AP moments coexist in one
homogeneous sign process.  The ambient map is not mixing because the
coordinate `a` is invariant.  This is not a counterexample to the target;
it proves that a positive-moment argument must genuinely use twofold mixing
for hidden fixed block observables, not merely pair independence of the
displayed sites.

---

## 9. Exact frontier and comparison after the independent derivation

The positive route produces the following quantified implication.

```text
arbitrarily many nonzero bad extensions of one moving common core
 + pairwise separation of the extension sites
 ==> contradiction by Theorem 4.1.                       (9.1)
```

It does **not** produce the antecedent.  Translating whole bad rows far apart
gives the completion (4.17), while collision-aligned translations require
row-dependent differences and fail on Proposition 7.1.  Theorem 6.1 shows
that every finite moment window can be saturated by a different primitive
chain.  Consequently the unresolved assertion is not positivity of a
finite matrix but tight persistence of one fixed reader across infinitely
many shapes.

Only after deriving the preceding statements independently, the registry
and nearby branches were compared.

* **R-062** already separates positive finite-lamp multiplication from root
  addition and contains the stationary torus-threshold stress used in
  Section 8.2.  R-692 adds the explicit full Boolean/toggle diagonalization,
  the fixed-core Schur criterion, and the homogeneous finite-window Markov
  compiler; it does not repair the root/lamp mismatch.
* **R-394 and R-496** show that much richer static projective, diagram, and
  reflection-positive tables can remain feasible.  Their physical
  crossed-product or Hilbert--Schmidt constraints live in ordered grid
  hierarchies.  The present branch remains at the direct role-site moment
  level and supplies no new marked hierarchy contraction.
* **R-438** obtains a genuine fourth-moment identity from commutation of
  Koopman polynomials, but still lacks a positive alignment map.  Theorem
  6.1 explains why a finite local SOS replacement cannot supply that map.
* **R-512 and R-628** distinguish a licensed conditional reflection plane
  from an indefinite reverse/Hankel pairing.  Sections 2--3 give the base
  parity and Bernoulli calculations in the present direct setting and reach
  the same chirality boundary.
* **R-593/R-670/R-676** already contain all-cut and role-deleted Bessel
  ledgers.  Theorem 4.1 is the common-core version of that static Hilbert
  mechanism, not an order-descent theorem.
* **R-687 and R-685** prove legal finite common-shift extraction and locate
  signal on aligned full-row replicas.  Section 5 agrees exactly: tensor
  positivity and majority hardening retain a completed full row.
* **R-686** identifies escape of finite-complexity certificates.  The radius
  lower bound (7.4) and compiler memory `b` are the concrete moment/SOS form
  of that escape.
* **R-689** supplies a block-strengthened quasigroup compiler.  Theorem 6.1
  specializes and sharpens the binary homogeneous parity statement needed
  here; Section 6.1 records the quasigroup version.

The branch classification is therefore:

```text
PROVED:
  exact parity/toggle/reflection moment spectra;
  exact fixed-core and orthogonal-pack Schur bounds;
  exact Bernoulli Hankel obstruction and Toeplitz completions;
  exact primitive homogeneous finite-window compiler;
  exact superlacunary collision/radius obstruction.

NOT PROVED:
  one persistent fixed-reader bad row
    -> arbitrarily many nonzero extensions of one fixed proper core;
  or any alternative bounded fixed proper-role witness.
                                                               (9.2)
```

The missing arrow is at least the order-descent content required by this
mechanism.  No ordinary limit has been replaced by Cesaro or density-one
convergence, no time has been assumed positive, and no arithmetic-
progression restriction is placed on the target row.
