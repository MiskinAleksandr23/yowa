# R-553 — Independent audit of R-550: quotient escape, uniform box
# averages, XOR exposure, and the sparse affine model

## 0. Verdict and scope corrections

The quotient-escape theorem and the uniform translated-box theorem of
R-550 are correct.  The proof below reconstructs them without using
pairwise separation of the translating vector in the first theorem.  It
also supplies the two measure-theoretic/topological extensions that were
compressed in R-550:

1. the extraction of the bounded-difference partition is carried out for
   an arbitrary sequence escaping in
   `G=Z^r/Z(1,...,1)`;
2. rectangle convergence is extended, uniformly over all joinings with
   fixed marginals, to arbitrary bounded measurable rectangle functions on
   a standard probability space.

Two harmless scope qualifications should be made explicit.

* In the uniform-box theorem, the standing twofold-mixing hypothesis is
  retained.  For `r>=3` one assumes mixing of every order
  `2,...,r-1`; for `r=2`, twofold mixing itself is the needed hypothesis.
  In the least-failed-order application this is automatic.
* Statements about a compact invariant subset `K` tacitly require
  `K` to be nonempty.

The Bernoulli XOR example is an actual diagonally invariant
proper-product self-joining and is uniquely exposed **inside the
proper-product face**.  It is not an off-diagonal graph cluster.  The
sparse model is an exact countermodel only in the category of compact
`Z^(r-1)`-systems and positive affine actions on their probability
simplexes.  It is neither constructed nor asserted to be the joining
system of one mixing `Z`-automorphism.  With these scopes, R-550 is
accepted.

---

## 1. Joining topology on a standard probability space

Let `(X,B,mu)` be standard and let `T` be represented, after discarding a
null invariant set if necessary, by a Borel automorphism of a standard
Borel model.  The joining topology on `J_r(T)` may be metrized by the
values

```text
eta(A_0 times ... times A_(r-1))                     (1.1)
```

on a countable Boolean algebra dense in the measure algebra of `(X,mu)`.
The fixed one-coordinate marginals give the uniform estimate

```text
|eta(A_0 times ... times A_(r-1))
 -eta(C_0 times ... times C_(r-1))|
 <=sum_i mu(A_i symmetric_difference C_i).           (1.2)
```

Consequently convergence on the chosen countable algebra is equivalent to
convergence on every measurable rectangle.  This gives the usual compact
metrizable joining space and does not depend on the chosen standard Borel
model.

More generally, if `f_i,g_i in L^infinity(mu)` and
`M_i=max(||f_i||_infinity,||g_i||_infinity)`, telescoping the product and
using the fixed coordinate marginals gives, for every `eta in J_r(T)`,

```text
| integral product_i f_i(x_i) deta
 -integral product_i g_i(x_i) deta |
 <=sum_i ||f_i-g_i||_1 product_(j!=i) M_j.            (1.3)
```

Simple functions from the countable algebra are `L^1`-dense among bounded
measurable functions, with a common uniform bound after truncation.
Therefore

```text
Phi_f(eta)=integral product_i f_i(x_i) deta           (1.4)
```

is continuous on `J_r(T)` for every fixed bounded measurable tuple
`(f_i)`.  Formula (1.3) is uniform in `eta`, so no moving-time parameter is
lost in the extension.  Finally, measurable rectangles form a determining
pi-system; hence their moments determine the joining.

---

## 2. The bounded-difference partition for arbitrary quotient escape

Put

```text
G=Z^r/Z(1,...,1),
osc(a)=max_(i,j)|a_i-a_j|.                            (2.1)
```

Both `osc` and the coordinate action

```text
A_a eta=((T^(a_i))_(i<r))_*eta                       (2.2)
```

are independent of the representative of `a in G`, because every joining
under consideration is invariant under the common diagonal power.

### Lemma 2.1 (finite bounded-difference extraction)

Let `a^(m) in Z^r` satisfy `osc(a^(m))->infinity`.  From every subsequence
one can extract a further subsequence and a partition

```text
[r]=B_0 disjoint_union ... disjoint_union B_(k-1),   k>=2,              (2.3)
```

such that, on that further subsequence,

```text
a_i^(m)-a_j^(m) is constant              if i,j lie in one B_s,
|a_i^(m)-a_j^(m)|->infinity              if they lie in distinct blocks.
                                                               (2.4)
```

#### Proof

There are only `r choose 2` integer difference sequences.  Treat them one
at a time.  If the current difference sequence is bounded, pass to a
subsequence on which it is constant.  If it is unbounded, pass to a
subsequence on which its absolute value tends to infinity.  Later
extractions preserve both properties.  At the end define `i~j` when their
difference is constant.  This is an equivalence relation because

```text
a_i-a_k=(a_i-a_j)+(a_j-a_k).                          (2.5)
```

Every pair in distinct classes has absolute difference tending to
infinity.  If there were only one class, every pairwise difference, and
hence `osc(a^(m))`, would be constant, a contradiction.  QED.

This lemma uses only `max`-escape in the quotient.  Coordinates in one
block may remain at bounded distance, so it does not smuggle in the much
stronger condition `min_(i!=j)|a_i-a_j|->infinity`.

---

## 3. Audited quotient-escape theorem

Let

```text
P_r={eta in J_r(T):(pi_I)_*eta=mu^I
                    for every proper I subset [r]},
Pi=mu^r.                                             (3.1)
```

### Theorem 3.1 (quotient-escape collapse; accepted form of R-550,
Theorem 2.1)

Let `T` be an invertible twofold-mixing automorphism of a standard
probability space, let `r>=2`, and let `eta in P_r`.  For every sequence
`a^(m) in G` such that

```text
osc(a^(m))->infinity,                                (3.2)
```

one has

```text
A_(a^(m))eta ->Pi                                    (3.3)
```

in the joining topology.

#### Proof

First note that every Cartesian power `T^(times s)` is mixing.  On
rectangle functions its Koopman matrix coefficient factors into `s`
two-point matrix coefficients for `T`, and therefore tends to the product
of the integrals as `|n|->infinity`.  Rectangle functions are dense in
`L^2(mu^s)`, and the Koopman operators have norm one, so

```text
(U_(T^(times s)))^n F -> (integral F dmu^s) 1
                                                       weakly in L^2(mu^s)
                                                       as |n|->infinity.
                                                               (3.4)
```

It suffices to show that every subsequence in (3.2) has a further
subsequence converging to `Pi`.  Apply Lemma 2.1.  Choose `i_j in B_j`,
subtract the common exponent `a_(i_0)^(m)`, and set

```text
b_j^(m)=a_(i_j)^(m)-a_(i_0)^(m),
c_i=a_i^(m)-a_(i_j)^(m)       for i in B_j.           (3.5)
```

Here every `c_i` is fixed and `|b_j^(m)|->infinity` for `j>=1`.

Fix bounded measurable `f_0,...,f_(r-1)` and define

```text
F_j((x_i)_(i in B_j))
   =product_(i in B_j) f_i(T^(c_i)x_i).               (3.6)
```

Let `C=[r]\B_0`.  Since there are at least two blocks, both `B_0` and `C`
are proper.  Their `eta`-marginals are `mu^(B_0)` and `mu^C`.  Disintegration
therefore defines a contraction

```text
Q_eta:L^2(mu^C)->L^2(mu^(B_0)),
Q_eta H=E_eta(H(x_C)|x_(B_0)).                        (3.7)
```

In the product Hilbert space

```text
L^2(mu^C)=tensor_(j=1)^(k-1)L^2(mu^(B_j)),           (3.8)
```

put

```text
H_m=tensor_(j=1)^(k-1)
       (U_(T^(times B_j)))^(b_j^(m)) F_j.             (3.9)
```

By (3.4), each factor converges weakly to its integral.  The finite tensor
in (3.9) converges weakly to the tensor of those constants: this follows
first against elementary tensors by factorization of matrix coefficients,
then against every `L^2` test by density and the uniform norm bound.
Since every bounded linear map is weak-to-weak continuous,

```text
Q_eta H_m -> product_(j=1)^(k-1)
              (integral F_j dmu^(B_j)) 1             (3.10)
```

weakly.  Diagonal invariance of `eta`, followed by (3.7), now gives

```text
integral product_i f_i(T^(a_i^(m))x_i) deta
 =integral F_0 Q_eta(H_m) dmu^(B_0)
 ->product_(j=0)^(k-1) integral F_j dmu^(B_j)
 =product_i integral f_i dmu.                         (3.11)
```

The last equality uses both the product measure inside each block and
measure preservation of the fixed powers `T^(c_i)`.  By Section 1 the
conclusion holds for all measurable rectangles, which determine the
joining.  Every subsequence has a further subsequence with limit `Pi`, so
compact metrizability implies the whole sequence (3.3).  The use of
`|b_j^(m)|` makes the argument valid for negative and interlaced powers.
QED.

### Corollary 3.2 (orbit closure)

If `eta in P_r\{Pi}`, then its stabilizer in `G` is trivial and

```text
closure(G eta)=G eta union {Pi}.                      (3.12)
```

The orbit map identifies this closure equivariantly with the one-point
compactification of the discrete group `G`.

Indeed, a nonzero `g in G` has `ng->infinity`, because `G` is torsion
free.  Thus `A_g eta=eta` would contradict Theorem 3.1.  Every unbounded
sequence in the orbit converges to `Pi`; every bounded sequence in the
discrete group has a constant subsequence.  The same dichotomy proves both
the asserted closure and its topology.

### Corollary 3.3 (unique invariant measure)

Every nonempty compact `G`-invariant `K subset P_r` contains `Pi`, and the
only invariant Borel probability on `K` is `delta_Pi`.  Consequently
`{Pi}` is the only minimal compact invariant subset of `P_r`.

Existence of an invariant probability on `K` follows from amenability of
`G`.  If `theta` is invariant and `g_m->infinity`, then for every continuous
`F`, invariance, Theorem 3.1, and dominated convergence give

```text
integral F dtheta
 =integral F(A_(g_m)eta) dtheta(eta) ->F(Pi).         (3.13)
```

Thus `theta=delta_Pi`, which also forces `Pi in K`.  A minimal compact
`G`-flow supports an invariant probability with full support, proving the
last assertion.  The corresponding Ellis-remainder claim in R-550 is also
valid: sequential `C_0` convergence implies convergence along the
cofinite filter on the countable group `G`, so every Ellis limit at
infinity is constant equal to `Pi` on `P_r`.

---

## 4. Audited translated-box theorem

For `a in G`, normalize `a_0=0` and write

```text
B_N=[-N,N]^(r-1) intersect Z^(r-1),
Delta_a=(x |->(T^(a_i)x)_(i<r))_*mu.                 (4.1)
```

### Theorem 4.1 (uniform translated-cube Cesaro convergence; accepted
form of R-550, Theorem 4.1)

Assume that `T` is invertible and twofold mixing.  If `r>=3`, assume in
addition that it is mixing of every order `q` with `3<=q<=r-1`.  Then, for
every continuous `F:J_r(T)->C`,

```text
lim_(N->infinity) sup_(h in G)
  1/|B_N| sum_(a in B_N)
  |F(Delta_(h+a))-F(Pi)|=0.                           (4.2)
```

For `r=2`, only the standing twofold-mixing hypothesis is used.

#### Proof

Suppose (4.2) fails.  There are `N_l->infinity`, `h_l in G`, and
`epsilon>0` such that the displayed averages are at least `epsilon`.  Put

```text
Theta_l=1/|B_(N_l)| sum_(a in B_(N_l))
          delta_(Delta_(h_l+a)).                     (4.3)
```

After extraction, compactness of `Prob(J_r(T))` gives
`Theta_l->Theta`.  For fixed `g in G`, the total-variation discrepancy
between `(A_g)_*Theta_l` and `Theta_l` is at most

```text
|(B_(N_l)+g) symmetric_difference B_(N_l)|/|B_(N_l)| ->0,              (4.4)
```

uniformly in `h_l`.  Thus `Theta` is `G`-invariant.

It remains to prove that `Theta(P_r)=1`.  Define

```text
sep(t)=min_(0<=i<j<r)|t_i-t_j|,      t_0=0.           (4.5)
```

For any translated cube `h+B_N`, any pair `i<j`, and any `R>=0`, fixing
all but one coordinate shows that

```text
|{t in h+B_N:|t_i-t_j|<=R}|
 <=(2R+1)(2N+1)^(r-2).                               (4.6)
```

This includes pairs with `i=0`.  Hence, uniformly in `h`,

```text
|{t in h+B_N:sep(t)<=R}|/|B_N|
 <=binom(r,2)(2R+1)/(2N+1).                          (4.7)
```

For any compatible metric `d` on `J_r(T)`, lower-order mixing gives

```text
lim_(R->infinity) sup_(sep(t)>R) d(Delta_t,P_r)=0.    (4.8)
```

Indeed, otherwise a countersequence `t_l` with `sep(t_l)->infinity`
would have a joining cluster `lambda`.  For every proper nonempty
`I subset [r]`, the projected tuple remains pairwise separated, and
mixing of order `|I|` gives `(pi_I)_*lambda=mu^I` (the singleton case is
automatic).  Hence `lambda in P_r`, contradicting its positive distance
from `P_r`.

Combining (4.7) and (4.8), first letting `N_l->infinity` for fixed `R`
and then `R->infinity`, gives

```text
integral d(eta,P_r) dTheta(eta)=0.                    (4.9)
```

Thus `Theta` is invariant and supported on `P_r`.  Corollary 3.3 forces
`Theta=delta_Pi`.  Applying weak convergence to the continuous function
`eta |->|F(eta)-F(Pi)|` contradicts the lower bound `epsilon`.  QED.

### Corollary 4.2 (exact upper Banach density quantifier)

For arbitrary fixed `f_i in L^infinity(mu)` define

```text
C_f(a)=integral product_i f_i(T^(a_i)x) dmu
       -product_i integral f_i dmu,
E_epsilon={a in G:|C_f(a)|>=epsilon}.                 (4.10)
```

Then

```text
lim_(N->infinity) sup_(h in G)
 |E_epsilon intersect(h+B_N)|/|B_N|=0.                (4.11)
```

By (1.3), `Phi_f` is continuous on `J_r(T)` and
`C_f(a)=Phi_f(Delta_a)-Phi_f(Pi)`.  The pointwise inequality

```text
1_(E_epsilon)(a)<=|C_f(a)|/epsilon                    (4.12)
```

and Theorem 4.1 prove (4.11).  Thus this is convergence to zero of the
translated-cube upper densities, uniformly over every translate `h`; it is
not merely centered density, a subsequential assertion, or a Cesaro
statement with `h` fixed.  It still permits arbitrary sparse bad
sequences.

---

## 5. Exact audit of the Bernoulli XOR joining

Let `Omega={-1,1}^Z` with Haar product measure, let `T` be the two-sided
shift, and let `Z_1,...,Z_(r-1)` be independent `Omega`-valued Haar
processes.  Define

```text
X_i=Z_i                    (1<=i<=r-1),
X_r(n)=product_(i=1)^(r-1) Z_i(n),
lambda_XOR=Law(X_1,...,X_r).                           (5.1)
```

For every proper set of coordinates, the corresponding linear forms over
`F_2`

```text
z_1,...,z_(r-1), z_1+...+z_(r-1)                    (5.2)
```

are linearly independent.  Therefore the proper process marginal is the
full product process marginal, not merely a one-time marginal.  The map
from `(Z_1,...,Z_(r-1))` to `(X_1,...,X_r)` is a measure-theoretic
isomorphism onto its image and intertwines the shifts, so the diagonal
system is a product Bernoulli shift and is mixing.  Hence `lambda_XOR` is
an extreme point of `P_r`.

For

```text
L(eta)=integral product_(i=1)^r x_i(0) deta,          (5.3)
```

one has `L(eta)<=1`.  If `eta in P_r` and `L(eta)=1`, the sign-valued
integrand equals one almost surely.  Diagonal invariance gives

```text
product_i x_i(n)=1                                   (5.4)
```

almost surely for every `n in Z` simultaneously.  The first `r-1`
coordinate processes have law `mu^(r-1)` because that is a proper
marginal, and (5.4) determines the last process.  Hence

```text
eta=lambda_XOR.                                      (5.5)
```

Thus `L` uniquely exposes `lambda_XOR` in `P_r`.  Any coordinate is a
measurable function of the other `r-1`, and Theorem 3.1 sends this joining
to product under every quotient-escaping coordinate sequence.

This example refutes the origin-blind assertions `extreme PI implies
product` and `exposed PI implies product`.  It does **not** refute the
off-diagonal-origin conjecture: the Bernoulli shift is mixing of all
orders (first for cylinders with disjoint translated supports, then by
uniform measurable approximation), so `lambda_XOR` cannot be a separated
off-diagonal graph cluster of this shift.

---

## 6. Exact audit of the sparse affine countermodel

Let `G=Z^(r-1)`, `v=(1,2,...,r-1)`, `N_m=2^(2^m)`,
`g_m=N_m v`, and `S={g_m:m>=1}`.  On `{0,1}^G` use

```text
(tau_g q)(h)=q(h+g),
x=1_S,       y=1_{ {0} },       z=0,
Y=closure{tau_g x:g in G}.                            (6.1)
```

The normalized `r`-tuple `(0,g_m)` is genuinely pairwise separated:

```text
min_(0<=i<j<r)|(0,g_m)_i-(0,g_m)_j|=N_m.             (6.2)
```

For every finite `K subset G`, eventually

```text
(S-g_m) intersect K={0}.                             (6.3)
```

Indeed, `g_k-g_m=(N_k-N_m)v`, and for `k<m` or `k>m` its first coordinate
has absolute value tending uniformly to infinity as `m->infinity`, while
`k=m` gives zero.  Thus

```text
tau_(g_m)x->y.                                       (6.4)
```

Also `tau_h y->z` whenever `h->infinity` in `G`.

The set

```text
Y_0={tau_g y:g in G} union {z}                       (6.5)
```

is the one-point compactification of `G`, is closed and invariant, and is
contained in `Y`.  In the Bauer simplex `Prob(Y)`, set

```text
Delta_*=delta_x,   lambda_*=delta_y,   Pi_*=delta_z,
F_0=Prob(Y_0).                                          (6.6)
```

Then `F_0` is a closed invariant face, every `(tau_g)_*` is a positive
affine homeomorphism, and

```text
(tau_(g_m))_*Delta_* ->lambda_*,
(tau_h)_*lambda_* ->Pi_*              as h->infinity. (6.7)
```

In fact `(tau_h)_*nu->Pi_*` for every fixed `nu in F_0`, by dominated
convergence applied pointwise on `Y_0`.

To expose `lambda_*`, enumerate `G\{0}={h_j:j>=1}` and choose `w_j>0`
with `sum_j w_j<1`.  The uniformly convergent continuous function

```text
f(q)=q(0)-sum_(j>=1) w_j q(h_j)                      (6.8)
```

has the unique maximizer `y` on all of `Y`: if `q(0)=0`, then `f(q)<=0`;
if `q(0)=1` and `q!=y`, at least one positive penalty occurs.  Therefore
`nu |->integral f dnu` uniquely exposes `delta_y` in the whole simplex
`Prob(Y)`.

This is an exact countermodel to an argument which uses only compactness,
positive affinity, a closed invariant transient face, exposed extremality,
and an abstract separated `G`-orbit cluster tag.  It is not a graph-origin
model for the multiple-mixing problem: `Delta_*` is merely the Dirac mass
at a subshift point, the acting group has rank `r-1`, no single
automorphism `T` and no diagonal self-joining are supplied, and the orbit
points in (6.7) are not off-diagonal graph joinings of powers of one
mixing `Z`-action.  No stronger interpretation is legitimate.

---

## 7. Classification of the surviving gap

The exact conclusions audited here are:

```text
PI joining + quotient escape       => product limit;
lower-order mixing                 => uniform translated-box Cesaro decay;
exposed/extreme PI                 !=> product;
abstract separated orbit origin    !=> recurrence of its cluster.
```

They do not establish ordinary convergence along an arbitrary sparse
pairwise-separated sequence.  Any further extremal argument must use a
property specific to genuine off-diagonal graph joinings of a single
mixing `Z`-automorphism which is absent from the model of Section 6.  The
audit therefore accepts R-550 as a structural and boundary result, with no
order-descent or full multiple-mixing conclusion.

