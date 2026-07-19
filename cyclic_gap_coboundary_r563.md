# R-563: cyclic-gap coboundaries and the restored top configurations

## 0. Verdict

Let `T` be mixing, let `U` be its Koopman operator, and suppose that
`r>=3` is a least candidate failed mixing order.  After ordering a fully
separated row, write

```text
n_0<...<n_(r-1),
h_i=n_(i+1)-n_i                 (0<=i<r-1),
h_(r-1)=n_0-n_(r-1).                              (0.1)
```

Thus every `h_i` is nonzero, `sum_i h_i=0`, and
`min_i |h_i|->infinity` along the row sequence.
For an arbitrary labeled bad sequence, pass first to one of the finitely
many stable ordering permutations and relabel the fixed tests once.  No
row-dependent permutation or positive-time assumption is being made.

The long-step part of the proposed route is valid and quantitatively
strong.  For a centered bounded `f`,

```text
A_N^(h)f=(1/N)sum_(q=0)^(N-1)U^(qh)f
```

satisfies, uniformly for `|h|>=H`,

```text
||A_N^(h)f||_2^2
 <= ||f||_2^2/N + ((N-1)/N)rho_f(H),                 (0.2)
rho_f(H)=sup_(|k|>=H)|<f,U^k f>| ->0.
```

Moreover,

```text
f-A_N^(h)f=(I-U^h)g_(N,h)(f),
g_(N,h)(f)=sum_(k=0)^(N-2)((N-1-k)/N)U^(kh)f.        (0.3)
```

Consequently any choice `N_m->infinity` makes the rolewise replacement by
the cyclic-gap coboundaries asymptotically exact on the moving row.

The determinant/collision conclusion is false.  Before the internal sums
in the potentials are opened, a mixed edge choice does place two potentials
at one base vertex.  After (0.3) is opened, that collision usually splits.
The exact collapsed expansion is

```text
int product_i U^(n_i)(f_i-A_N^(h_i)f_i) dmu
 =sum_(q in {0,...,N-1}^r)
    (product_i d_(q_i))
    int product_i U^(n_i+q_i h_i)f_i dmu,             (0.4)

d_0=(N-1)/N,             d_q=-1/N  (1<=q<N).
```

The original row is the `q=0` summand and has coefficient
`((N-1)/N)^r->1`.  More strongly, if a term is called top when the actual
sites `n_i+q_i h_i` are pairwise distinct, then

```text
total absolute coefficient mass       -> 2^r,
collision absolute coefficient mass   = O_r(1/N),
top absolute coefficient mass         -> 2^r.         (0.5)
```

Thus the expansion is asymptotically almost entirely top-order in absolute
coefficient mass.  Its signed scalar coefficients do nearly cancel, but
they multiply correlations at different moving configurations.  Turning
that scalar cancellation into cancellation of values would require exactly
the unavailable uniform order-`r` information.

There are exactly two bijective *base* edge choices, all-zero and all-one.
For even `r` they have the same sign.  For odd `r` they have opposite signs
but cyclically permuted, gap-dependent potentials, so their integrals are
not equal.  No lawful role symmetrization repairs this for arbitrary labeled
tests.  R-563 therefore proves a useful row-adapted approximation lemma but
refutes the proposed induction/cancellation step.  It does not refute
multiple mixing for a mixing transformation.

---

## 1. The uniform long-step Rajchman estimate

For centered `f in L2`, mixing says that its autocorrelation is Rajchman:

```text
rho_f(H)=sup_(|k|>=H)|<f,U^k f>| ->0.                 (1.1)
```

The supremum-tail formulation is automatic from convergence of the scalar
sequence.  Expanding the square of the long-step average gives

```text
||A_N^(h)f||_2^2
 =N^(-2)[N||f||_2^2
   +2 Re sum_(d=1)^(N-1)(N-d)<f,U^(dh)f>].            (1.2)
```

If `|h|>=H`, every nonzero lag `dh` has modulus at least `H`.  Since
`2 sum_(d=1)^(N-1)(N-d)=N(N-1)`, (1.2) gives (0.2).  The argument treats
positive and negative `h` identically, so it includes the signed closing
gap in (0.1).

For a separated ordered row put

```text
H_m=min_i |h_i(m)|.
```

Then `H_m->infinity`.  For any integer sequence `N_m->infinity`, (0.2)
implies

```text
max_i ||A_(N_m)^(h_i(m))f_i||_2 ->0.                 (1.3)
```

There is no required rate coupling between `N_m` and `H_m`.

Subtracting the shifted triangular sum in (0.3) proves the exact identity
there.  Its elementary norm ledger is

```text
||g_(N,h)(f)||_infinity <= ((N-1)/2)||f||_infinity,
||f-A_N^(h)f||_infinity <=2||f||_infinity.            (1.4)
```

The potential grows with `N`; only its coboundary stays uniformly bounded.

Let

```text
c_(i,m)=f_i-A_(N_m)^(h_i(m))f_i.
```

A telescoping difference of products and Cauchy--Schwarz give

```text
| int product_i U^(n_i)f_i-int product_i U^(n_i)c_(i,m) |
 <=sum_i ||A_(N_m)^(h_i)f_i||_2
       product_(j<i)||c_(j,m)||_infinity
       product_(j>i)||f_j||_infinity.                 (1.5)
```

Therefore (1.3)--(1.4) make (1.5) tend to zero.  This is the unconditional
positive output of the route.

## 2. The base cycle and its two bijections

At one row suppress `m,N` and put `g_i=g_(N,h_i)(f_i)`.  From (0.1),

```text
U^(n_i)c_i=U^(n_i)g_i-U^(n_(i+1))g_i,                (2.1)
```

with indices read cyclically.  Expanding (2.1) gives

```text
sum_(sigma in {0,1}^r)(-1)^|sigma|
 int product_i U^(n_(i+sigma_i))g_i dmu.              (2.2)
```

The base placement map is

```text
phi_sigma(i)=i+sigma_i mod r.                         (2.3)
```

It is bijective exactly when `sigma` is all zero or all one.  Indeed, a
mixed cyclic binary word has a `1,0` transition.  At such a transition,
the two adjacent sources both map to the second vertex.  Conversely the two
constant words plainly give the identity and cyclic-successor bijections.

This combinatorial statement does not yet give order descent.  At a base
collision the observable placed at the repeated vertex is a product of two
potentials `g_i`, and those potentials depend on the entire moving row and
have the growing bound (1.4).  Lower-order mixing is a theorem for fixed
observables, not for these tuple-dependent products.

Opening the potentials makes the problem explicit.  In a summand of (2.2),
choose `k_i in {0,...,N-2}` from `g_i`.  Its actual site is

```text
t_i=n_i+(k_i+sigma_i)h_i.                             (2.4)
```

Thus a collision of the base vertices in (2.3) can split into `r` distinct
sites in (2.4).  The claim that all mixed selectors are lower-order faces
therefore confuses base labels with the actual Koopman times.

## 3. Collapsing the internal shifts

Let

```text
w_k=(N-1-k)/N,             0<=k<=N-2.
```

For one coordinate, the two edge choices in (2.2) give the coefficient of
`U^(qh)f`

```text
d_q=1_(q<=N-2)w_q-1_(q>=1)w_(q-1).                   (3.1)
```

Hence

```text
d_0=(N-1)/N,       d_q=-1/N for 1<=q<=N-1,           (3.2)
sum_q d_q=0.
```

Multiplying (3.1) in all roles proves (0.4).  This calculation also shows
why the two base bijections cannot be isolated from the mixed terms: after
the `k` sums are opened, different pairs `(sigma,k)` contribute to the same
`q`, and their cancellations are precisely (3.1).

The `q=0` term can arise only from `sigma=0,k=0`.  It is

```text
((N-1)/N)^r int product_i U^(n_i)f_i dmu.             (3.3)
```

In particular, the sought correlation occurs inside its own proposed
reduction with a coefficient tending to one.

### 3.1 Exact coefficient mass of top configurations

Put

```text
D_N=sum_(q=0)^(N-1)|d_q|=2(N-1)/N.                   (3.4)
```

Normalize the one-coordinate absolute weights by `D_N`.  The resulting
probability law is

```text
P(q=0)=1/2,
P(q=a)=1/[2(N-1)]             (1<=a<N).               (3.5)
```

Fix two different roles `i,j`.  A collision obeys

```text
n_i+q_i h_i=n_j+q_j h_j.                             (3.6)
```

The case `q_i=q_j=0` is impossible because the original sites are distinct.
If exactly one coordinate is zero, (3.6) has at most one value for the
other coordinate, of probability at most `1/[4(N-1)]`.  If both are
positive, each value of `q_i` allows at most one value of `q_j`, so that
case also has probability at most `1/[4(N-1)]`.  Therefore

```text
P(t_i=t_j)<=3/[4(N-1)].                               (3.7)
```

A union bound over pairs proves

```text
M_collision
 <=D_N^r 3 binom(r,2)/[4(N-1)],                      (3.8)

M_top
 >=D_N^r[1-3 binom(r,2)/[4(N-1)]].                   (3.9)
```

This is uniform in every distinct row and every nonzero choice of gaps; it
does not use arithmetic progression structure.  Equations (3.8)--(3.9)
give (0.5).  The original term alone has absolute mass
`((N-1)/N)^r->1`, and the remaining top terms have absolute mass at least
`2^r-1-o(1)`.

The order is sharp.  For every adjacent cyclic pair, the event
`q_i=1,q_(i+1)=0` forces

```text
n_i+h_i=n_(i+1).
```

Under (3.5) this one event has probability `1/[4(N-1)]`.  Consequently

```text
D_N^r/[4(N-1)] <=M_collision
 <=D_N^r 3 binom(r,2)/[4(N-1)],                       (3.9a)
```

so the collision mass is exactly `Theta_r(1/N)`.

Pairwise distinct at one row can be strengthened to genuinely separated
along the row sequence.  Let `Delta_m=min_(i<j)|n_i(m)-n_j(m)|` and choose
`R_m->infinity` with

```text
R_m<Delta_m,             2R_m<min_i |h_i(m)|.         (3.9b)
```

For fixed `q_i`, an interval of radius `R_m` contains at most one possible
`q_j`, so the proof of (3.7) is unchanged with `t_i=t_j` replaced by
`|t_i-t_j|<=R_m`.  Hence all but `O_r(1/N_m)` absolute mass has transformed
separation margin greater than `R_m`.  The obstruction consists of truly
escaping top configurations, not merely nonidentical sites at a fixed row.

There is an important signed/absolute distinction.  Since `sum_q d_q=0`,
the signed sum of all coefficients is zero.  Thus

```text
| signed sum over top q |
 =| signed sum over collision q |
 <=M_collision=O_r(1/N).                              (3.10)
```

This is only cancellation of scalar coefficients.  The top coefficients in
(0.4) multiply different values of the order-`r` correlation array.  No
lower-order hypothesis says those values are approximately equal.

### 3.2 Common translations do not rescue the route

Two `q` vectors can occasionally represent the same root-lattice point.
If `t(q')=t(q)+c(1,...,1)`, then

```text
(q_i'-q_i)h_i=c                 for every i.          (3.11)
```

Let `L=lcm_i |h_i|`.  If

```text
N-1<L/min_i |h_i|,                                    (3.12)
```

(3.11) forces `c=0`, hence `q'=q`.  Superlacunary gap rows allow `N_m` to
grow while preserving (3.12).  On those rows (3.9) is also the coefficient
mass after grouping equal root configurations.

Independently of (3.12), the original root point is unique for every ordered
cyclic-gap row.  If `t(q)=n+c(1,...,1)`, then `q_i h_i=c` for every `i`.
The ordered gap list has positive entries and one negative closing entry.
Since every `q_i>=0`, neither `c>0` nor `c<0` is possible.  Thus `c=0` and
`q=0`.

For an arithmetic-progression row

```text
n_i=iM,
h_i=M (i<r-1),          h_(r-1)=-(r-1)M,              (3.13)
```

some other configurations do acquire multiple representations once `N` is
large.  The preceding sign argument, or the direct equations
`q_0=...=q_(r-2)=s=-(r-1)q_(r-1)`, show again that the original AP point
has only `q=0`.  The coefficient (3.3) cannot be cancelled by regrouping
identical root points.

## 4. Explicit `r=3` and `r=4` ledgers

For the triple AP row `(0,M,2M)`, the mixed selector

```text
sigma=(0,1,0)
```

has base sites `(0,2M,2M)`.  Taking the middle internal shift `k_1=1`
gives `q=(0,2,0)` and actual sites

```text
(0,3M,2M),                                             (4.1)
```

which are fully separated.  The signed closing edge behaves the same way:
`sigma=(0,0,1)` has base sites `(0,M,0)`, while `k_2=1` gives

```text
q=(0,0,2),             t(q)=(0,M,-2M).                (4.2)
```

Both restored terms have coefficient magnitude
`((N-1)/N)^2/N` in (0.4).

For the quadruple AP row `(0,M,2M,3M)`, the selector `(0,1,0,0)` collides
at `2M`.  With `k_1=2`, so `q=(0,3,0,0)`, its actual sites are

```text
(0,4M,2M,3M),                                         (4.3)
```

again a top configuration, with coefficient magnitude
`((N-1)/N)^3/N`.

The phenomenon is not caused by the AP relation.  On the triple row
`(0,M,L)` with `L/M->infinity`, the same `q=(0,2,0)` gives

```text
(0,2L-M,L),                                           (4.4)
```

which is top and superlacunary.  Choosing, for example,
`(0,M,M+M^2)` and `N=o(M^2)` also makes (3.12) hold, so different `q`
vectors cannot hide by common-translation regrouping.

Each individual one-shift term in (4.1)--(4.3) has size `O(1/N)`.  There
are growing families of such terms.  The aggregate statement is (3.9), not
the smallness of any one coefficient.

## 5. Why the two bijections do not cancel

The all-zero and all-one terms in (2.2) are

```text
B_0=int product_i U^(n_i)g_i dmu,
B_1=int product_i U^(n_(i+1))g_i dmu
   =int product_j U^(n_j)g_(j-1) dmu.                 (5.1)
```

Their coefficients are `1` and `(-1)^r`.

- If `r` is even, the signs agree.
- If `r` is odd, the signs disagree, but (5.1) assigns different labeled
  potentials to every vertex.  In general `B_0!=B_1`.
- Even when the original `f_i` are chosen equal, the potentials depend on
  the outgoing signed gaps.  A nonzero cyclic gap list sums to zero, so it
  cannot be invariant under the successor assignment in the way required
  to identify the two displayed products.

There is an exact odd-order countercheck.  In a Bernoulli sign shift take
`r=3`, `n=(0,M,2M)`, and choose Walsh characters `g_i` so that the supports
of the three base translates `U^(n_i)g_i` are respectively

```text
{0},             {1},             {0,1}.              (5.2)
```

Then `B_0=1`.  The successor translates in `B_1` have mutually uncancelled
coordinates when `M` is large, so `B_1=0`.  With `N=2`, set `f_i=2g_i`;
then (0.3) gives `g_(2,h_i)(f_i)=g_i` for every signed gap.  Hence even
genuine gap-adapted potentials do not make the two odd-cycle bijections
equal.

Changing the cyclic root merely relabels every pair `(n_i,g_i)` and leaves
both expressions in (5.1) unchanged; it does not interchange them.
Rotating the potentials while holding the vertices fixed can make a cyclic
average of `B_0` agree with one of `B_1`, but it breaks the identities
`(I-U^(h_i))g_i=f_i-A_N^(h_i)f_i`.  Rotating the tests and gaps as well
changes the labeled correlation being proved.  An antisymmetrization that
does swap the two bijections also antisymmetrizes the original scalar
product and may kill it.  None is a valid reduction for arbitrary
`f_0,...,f_(r-1)`.

The collapsed formula gives an invariant diagnostic: every target-
preserving averaging retains the unique `q=0` AP term with coefficient
tending to one.  Cancelling it against distinct top configurations is the
unproved step, regardless of how the base selectors are named.

## 6. Bernoulli, Walsh, and XOR controls

### 6.1 Bernoulli/Walsh

In a Bernoulli shift let `epsilon_j` be singleton coordinate signs.  The
exact Walsh rule is

```text
E product_i epsilon_(t_i)=1
 iff every displayed site has even multiplicity,      (6.1)
```

and the expectation is zero otherwise.  The base triple collision in
(4.1) has multiplicity partition `2+1`; after the internal shift it has
partition `1+1+1`.  These are different Walsh characters.  A lower-order
calculation for the first partition says nothing about the second.

For fixed finite Walsh supports, the Bernoulli shift is mixing of all
orders and every sufficiently separated transformed top configuration has
zero correlation.  Accordingly, (0.4) does cancel in this positive control,
but it cancels because the values of this particular all-order-mixing
system are known at every transformed configuration.  It does not derive
that fact from the edge combinatorics.

### 6.2 XOR/parity

The finite hard-XOR row with `r-1` independent fair signs and last sign
their product has product law on every proper role subset and top product
one.  Thus all collision/base marginal tests can coexist with a nonzero
top parity response.  Address-indexed versions distinguish exact site
partitions just as (6.1) does.  They do not identify the many affine top
configurations in (0.4), so they provide no missing cancellation.

As in the earlier XOR audits, the direct persistent-parity shift is not a
mixing separated one-`T` realization.  It is an origin-blind algebraic
stress test, not a counterexample to multiple mixing.

## 7. Specific comparison with R-052

R-052 used the fixed-step approximation

```text
f-A_N^(1)f=(I-U)g_N
```

uniformly on the entire root lattice.  For fixed `N` the resulting
potential correlation array is one global bounded array, and the derivative
is the fixed group-ring operator

```text
P=product_i(I-tau_(rho_i)),          sum_i rho_i=0.    (7.1)
```

This yields exact root-box telescoping and uniform Cesaro cancellation, but
not cancellation of isolated bad points.

R-563 improves one local estimate: along a given separated row, (0.2)
makes the long-gap remainders small for every `N_m->infinity`.  It loses the
global structure.  Both `g_(N_m,h_i(m))` and the derivative directions
`h_i(m)rho_i` depend on the row, their sup norms grow with `N_m`, and there
is no single potential array or fixed box operator to telescope.  Treating
the moving potentials as fixed collision observables is exactly the
quantifier error that R-052 warned against.

The R-052 sparse marker tests this route directly.  It has isolated spikes
on AP rows with superlacunary scales, zero collision boundaries, and all
the fixed-root telescoping identities.  For each row, (0.4) samples only
finitely many affine root configurations.  Because `q=0` is the unique
sample returning the original AP point, the marker scales can be thinned
and `N_m` can be increased slowly so that every `q!=0` sample misses the
finite-union marker support.  The transformed value is then exactly

```text
((N_m-1)/N_m)^r B(x_m),                               (7.2)
```

while every collision face is zero.  This is a sharp refutation of the
claimed deduction from the origin-free derivative, WAP, boundary, and
telescoping properties.  As emphasized in R-052, the marker is not asserted
to be an actual higher correlation array of one mixing transformation.

## 8. Surviving theorem and induction status

### 8.1 The fixed-`N`, then `m`, quantifier order

Fixing `N` first does not turn the expansion into an induction.  From
(1.2), for every cyclic gap,

```text
||A_N^(h_i(m))f_i||_2^2 ->||f_i||_2^2/N              (8.1)
```

as `m->infinity`.  Thus (1.5) leaves an error
`O_(r,f)(N^(-1/2))`, not zero.  Since the `q` cloud is finite at fixed `N`,
one may thin `m` so that every transformed row has a stable cluster pattern.
Lower-order mixing evaluates the non-top patterns.  Every fully separated
pattern remains an unknown order-`r` correlation, and (3.9) says that these
patterns carry almost all coefficient mass when `N` is later made large.

Writing `C_m(q)` for the correlation at `t(q)`, (0.4)--(1.5) give

```text
(1-((N-1)/N)^r)C_m(0)
 =sum_(q!=0)(product_i d_(q_i))C_m(q)
   +O_(r,f)(N^(-1/2))                                 (8.2)
```

in the `m->infinity` limsup, after removing the lower-order limits if
appropriate.  The coefficient on the left is asymptotic to `r/N`.
Dividing (8.2) in an attempt to extract `C_m(0)` magnifies the controlled
error to `O(sqrt(N))`, while the other top terms have asymptotic absolute
mass `2^r-1`.  Hence the iterated limit `m` first, `N` second supplies only
a linear relation among unknown top configurations.

Choosing `N=N_m->infinity` reverses the defect rather than fixing it.  The
replacement error is then `o(1)`, but the target coefficient in (3.3) tends
to one and the finite cloud itself grows with `m`.  Lower-order mixing has
no uniform theorem for that moving cloud.  The identity reads "target
equals target plus a signed unknown top cloud," whose scalar coefficients
sum almost to zero by (3.10).  This is equivalent reformulation, not
extraction of the target correlation.

The exact valid statement is the following.

**Theorem 8.1 (row-adapted cyclic-gap package).**  Let `T` be mixing, let
`f_0,...,f_(r-1)` be bounded and centered, and let the ordered rows be fully
separated.  For any `N_m->infinity`, replacing each `f_i` at row `m` by the
cyclic-gap coboundary in (0.3) changes the `r`-fold correlation by `o(1)`.
The replacement has the exact expansion (0.4).  Its collision coefficient
mass satisfies (3.8), its top coefficient mass satisfies (3.9), and its
original-row coefficient is `((N_m-1)/N_m)^r`.

At a least failed order, lower-order mixing can evaluate genuine fixed
collision clusters.  It cannot evaluate the restored top configurations,
nor the base collisions before their moving potentials are opened.  Since
those top configurations carry asymptotically all absolute coefficient
mass and include the original bad row with coefficient tending to one,
there is no order descent.  A valid induction would require a new uniform
statement relating the correlation values over the entire affine cloud in
(0.4); that statement is at least as strong as the local-plateau/diagonal-
promotion gap already isolated in R-052.

## 9. Verification

`verify_r563_cyclic_coboundary.py` checks exactly:

1. the triangular coboundary coefficients (3.1)--(3.2);
2. the fact that the cycle has exactly two base bijections;
3. the restored `r=3`, `r=4`, AP, signed-closing, and superlacunary terms;
4. uniqueness of `q=0` for the original AP root configuration;
5. the exact signed and absolute coefficient-mass ledgers, including both
   sides of (3.9a) and the expanding near-collision bound;
6. the Bernoulli singleton site-partition rule and hard-XOR proper
   marginals.

The checker passes.
