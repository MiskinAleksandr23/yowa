# R-209. Hyperfinite crossed-product words and moving Rokhlin sections

## 0. Verdict

Let

```text
A=L^infinity(X,mu),       alpha(a)=a o T,
M=A crossed_product_alpha Z,       u a u^*=alpha(a),
tau(a u^n)=1_(n=0) int a dmu.
```

There is an exact finite-section formula for every closed alternating word.
If `p_j` are its partial sums, `D=max p_j-min p_j`, and `F_H` is an
interval of length `H`, then factorwise compression gives

```text
tr_(F_H)(W_(F_H))=(1-D/H)_+ tau(W).                    (0.1)
```

The analogous Rokhlin-tower error is at most `eta+D/H` for contractions,
where `eta` is the uncovered mass.  Thus a useful tower must have height
`H` much larger than the range of the **current** moving tuple.  For a
separated bad row `D_m->infinity`; fixed finite sections see zero eventually,
whereas sections chosen after the row recover the defect.  The two iterated
limits do not commute.

Amenability and hyperfiniteness therefore give pointwise finite-dimensional
approximations, not a uniform approximation of the moving powers `u^n`.
This is not just a defect of the proof.  A finite diagonal-sign XOR model
gives, from one permutation and one observable, pairwise orthogonal
conjugates whose top product is the identity.  The exact model can have
several permutation cycles.  After a coprime cyclic extension and a
quantified splice, the permutation is one transitive cycle, all proper
moments are `O_r(1/Q)`, and the top moment is `1-O_r(1/Q)`.  Hence no
dimension-free alternating-trace inequality continuous at zero and using
only finitely many two-point (or even proper-product) traces plus a boundary
term follows from hyperfiniteness or one-cyclic-permutation provenance.

This stress family is finite and nonmixing.  It is not a counterexample to
the Rokhlin multiple-mixing problem.  It identifies what a successful
compression proof must retain: that all rows live in one fixed mixing
system with one fixed collection of observables.  Abstract hyperfiniteness,
finite dimensionality, and the fact that all directions are powers of one
generator do not retain that information.

## 1. The exact word for an arbitrary signed tuple

Fix `r>=3`.  Let `s_0,...,s_(r-1)` be arbitrary distinct integers, with no
sign or ordering assumption, and let `pi` be any permutation of the
coordinates.  Write

```text
t_j=s_(pi(j)),
d_j=t_j-t_(j-1)                 (1<=j<r),
d_r=t_0-t_(r-1).
```

The increments close:

```text
sum_(j=1)^r d_j=0.
```

Define the partial sums

```text
p_0=0,
p_j=sum_(ell=1)^j d_ell=t_j-t_0       (1<=j<r),
p_r=0.                                                   (1.1)
```

For bounded `a_0,...,a_(r-1) in A`, put

```text
W=a_(pi(0)) u^(d_1) a_(pi(1)) u^(d_2) ...
       a_(pi(r-1)) u^(d_r).                              (1.2)
```

Using `u^d a=alpha^d(a)u^d` and the closing relation gives

```text
W=a_(pi(0)) product_(j=1)^(r-1)
       alpha^(p_j)(a_(pi(j))) in A,

tau(W)=int product_(j=0)^(r-1) alpha^(s_j)(a_j) dmu.    (1.3)
```

The last equality is invariance under the common shift `-t_0` and
commutativity of `A`.  Adjoints cause no change: replace an `a_j` by
`a_j^*`.  Thus (1.2) covers arbitrary signed positions, an arbitrary order
of multiplication, and arbitrary adjoint signs.

The only geometric number needed below is

```text
D(p)=max_(0<=j<=r) p_j-min_(0<=j<=r) p_j
    =max_i s_i-min_i s_i.                               (1.4)
```

It is independent of `pi`.  Pairwise separation

```text
min_(i!=j)|s_i-s_j| -> infinity
```

implies `D(p)->infinity`.

At a least failed order one may center all letters and arrange that every
proper coordinate correlation tends to zero while `tau(W_m)->rho!=0`.
Nothing in the finite-section calculation below uses centering or
minimality; those assumptions matter only when one tries to estimate the
right side of (1.3) from lower-order data.

## 2. Exact factorwise Følner compression

Use the regular covariant representation on
`L^2(A,tau) tensor ell^2(Z)`:

```text
(pi(a)xi)_k=alpha^(-k)(a)xi_k,       (Uxi)_k=xi_(k-1).
```

Then `U pi(a) U^*=pi(alpha(a))`.  For a nonempty finite `F subset Z`, let
`P_F` be the projection onto the `F` coordinates and equip
`P_F M_Z(A) P_F` with the normalized scalar trace

```text
tr_F(X)=|F|^(-1) sum_(k in F) tau(X_(k,k)).              (2.1)
```

Compress every factor of (1.2), not only the final product:

```text
W_F=P_F pi(a_(pi(0)))P_F U^(d_1)P_F pi(a_(pi(1)))P_F
       ... U^(d_r)P_F.                                  (2.2)
```

Define the path interior

```text
I_F(p)=intersection_(j=0)^r (F+p_j)
      ={k in Z: k-p_j in F for every j}.                (2.3)
```

**Lemma 2.1 (exact finite-section trace).**  For every finite `F`,

```text
tr_F(W_F)=|I_F(p)|/|F| tau(W).                           (2.4)
```

In particular, for `F_H={0,...,H-1}`,

```text
|I_(F_H)(p)|=(H-D(p))_+,
tr_(F_H)(W_(F_H))=(1-D(p)/H)_+ tau(W).                  (2.5)
```

**Proof.**  Since `U^d e_l=e_(l+d)`, calculation of the `k`th diagonal
entry proceeds from the right end of (2.2).  Immediately before the
diagonal letter `a_(pi(j))`, the coordinate is

```text
k+d_r+d_(r-1)+...+d_(j+1)=k-p_j.
```

All inserted projections survive exactly when `k-p_j in F` for every
`j`, which is (2.3).  If the path survives, its diagonal coefficient is

```text
alpha^(-k) (a_(pi(0)) product_(j=1)^(r-1)
                         alpha^(p_j)(a_(pi(j))))
 =alpha^(-k)(W).
```

Its `tau`-trace is `tau(W)`, independently of `k`.  All other diagonal
entries vanish.  Summation proves (2.4).

For an interval, `F_H+p_j` has left endpoint `p_j` and right endpoint
`H-1+p_j`.  Their intersection therefore contains exactly `H-D(p)`
integers if `H>D(p)`, and none otherwise.  This proves (2.5).  QED.

For a Følner sequence `(F_n)` and a **fixed** finite path `p`, the union
bound

```text
|F_n minus I_(F_n)(p)|
 <=sum_j |F_n triangle (F_n+p_j)|
```

shows `|I_(F_n)(p)|/|F_n|->1`.  The quantifier `p fixed` is essential.
There is no uniform Følner estimate when the translating set
`{p_0,...,p_r}` itself moves to infinity.

## 3. Rokhlin towers give the same boundary and no more

Assume `T` is aperiodic; mixing is more than enough.  Let `E` be the base
of a Rokhlin tower of height `H`:

```text
E,T E,...,T^(H-1)E are disjoint,
mu(union_(k=0)^(H-1)T^k E)>=1-eta.                     (3.1)
```

Subtract `min_j p_j` from every position.  This does not change the
increments or the correlation, and it gives positions

```text
q_j=p_j-min_i p_i in [0,D],       min q_j=0, max q_j=D.
```

On a starting level `T^kE`, every requested level `k+q_j` remains inside
the tower exactly for `0<=k<H-D`.  The tower equivalence relation gives
the matrix algebra `M_H(L^infinity(E))`; diagonal restrictions of the
`a_j` and the signed partial level shifts give a factorwise compressed
word `W_(E,H)`.  Its unnormalized matrix trace is precisely

```text
tau(W_(E,H))
 =int_(union_(k=0)^(H-D-1) T^kE)
       product_j alpha^(q_j)(a_(pi(j))) dmu.             (3.2)
```

This is the tower version of the path calculation in Lemma 2.1.

**Lemma 3.1 (quantified tower compression).**  If
`||a_j||_infinity<=1` and `H>D`, then

```text
|tau(W)-tau(W_(E,H))| <= eta+D/H.                       (3.3)
```

**Proof.**  The integrands agree on the interior in (3.2) and have
absolute value at most one.  The omitted mass is

```text
1-(H-D)mu(E)
 =1-H mu(E)+D mu(E)
 <=eta+D/H,
```

using (3.1) and `mu(E)<=1/H`.  QED.

For general letters, multiply the right side by
`product_j ||a_j||_infinity`.  A finite partition of `E` then approximates
the finitely many coefficient restrictions in (3.2), producing an honest
finite-dimensional matrix algebra.  Both the tower and that partition may
depend on the word.  The estimate says quantitatively that, for error
`epsilon`, one needs

```text
eta<epsilon/2,             H>2D/epsilon.                (3.4)
```

Thus a Rokhlin compression cannot be chosen before the moving tuple unless
one has an independent uniform bound on its partial-sum range.

## 4. The order of limits is the whole obstruction

Let `W_m` be a separated bad row with

```text
tau(W_m)->rho!=0,             D_m=D(p^(m))->infinity.
```

Put `c_(m,H)=tr_(F_H)((W_m)_(F_H))`.  Lemma 2.1 gives

```text
c_(m,H)=(1-D_m/H)_+ tau(W_m).                            (4.1)
```

Consequently

```text
lim_(m->infinity) lim_(H->infinity) c_(m,H)=rho,
lim_(H->infinity) lim_(m->infinity) c_(m,H)=0.           (4.2)
```

Indeed, for each fixed `H`, the compression is exactly zero once
`D_m>=H`.  Along a diagonal `H_m`, one retains the full defect only if
`D_m/H_m->0`; if `H_m<=D_m`, it is again exactly zero.  When
`H_m/D_m->lambda in (1,infinity)`, the surviving scalar factor is
`1-1/lambda`.

This also isolates the limitation of hyperfiniteness.  Since `Z` is
amenable and `A` is abelian, the crossed product is hyperfinite in the
usual standard separable setting.  Therefore every **fixed** finite subset
of `M` can be approximated in `L^2` by a finite-dimensional algebra.  It
does not follow that one finite-dimensional algebra approximates all
implementing powers.  In fact `(u^n)_(n in Z)` is orthonormal in `L^2(M)`.
If `V` is any finite-dimensional subspace and `P_V` its orthogonal
projection, Bessel's inequality gives

```text
sum_(n in Z) ||P_V u^n||_2^2 <=dim V.                   (4.3)
```

Hence `||P_Vu^n||_2->0` along `|n|->infinity`, and

```text
dist_2(u^n,V)->1.                                       (4.4)
```

The same moving powers which encode separation necessarily escape every
fixed matrix stage.  Hyperfiniteness supplies the diagonal order

```text
tuple m first, then matrix stage H=H(m),
```

not a uniform stage which can be held fixed while `m->infinity`.

## 5. Exact diagonal-sign XOR stress from one permutation

The preceding limit-order warning could conceivably coexist with a new
finite-dimensional trace identity forced by cyclic origin.  The following
family rules out such an identity at the level of lower moments.

Let

```text
K_r={x=(x_0,...,x_(r-1)) in {+1,-1}^r:
                         product_i x_i=1}
```

with uniform measure.  Its coordinate characters satisfy

```text
E product_(i in J)x_i=0
```

for every nonempty proper `J subsetneq {0,...,r-1}`, while the full
product is one.  Let `sigma` be the cyclic coordinate shift chosen so that
`(sigma x)_0=x_1`.

For an arbitrary gap `L>=1`, set

```text
Omega_(r,L)=K_r times Z/LZ
```

and define one permutation `R_L` by

```text
R_L(x,k)=(x,k+1)                    if k<L-1,
R_L(x,L-1)=(sigma x,0).                              (5.1)
```

Then `R_L^L(x,k)=(sigma x,k)`.  With the single sign observable
`G(x,k)=x_0`,

```text
G o R_L^(iL)=x_i,                    0<=i<r.             (5.2)
```

Let `S_L` be the permutation matrix defined by
`S_L e_y=e_(R_L y)`, let `D_L=diag(G)`, and put

```text
A_i=S_L^(-iL) D_L S_L^(iL).                            (5.3)
```

Normalized matrix trace and (5.2) give the exact identities

```text
tr(product_(i in J)A_i)=0       for nonempty proper J,
product_(i=0)^(r-1)A_i=I,
tr(product_(i=0)^(r-1)A_i)=1.                           (5.4)
```

In particular the `A_i` are centered diagonal sign matrices and are
pairwise trace-orthogonal.  They are not arbitrary diagonal matrices: all
are conjugates of one `D_L` by powers of one permutation.  Equivalently,
the top trace is the closed alternating word

```text
tr(D_L S_L^(-L) D_L S_L^(-L) ...
                   D_L S_L^((r-1)L))=1,                 (5.5)
```

whose partial-sum range is `(r-1)L` and whose underlying times are
pairwise `L`-separated.

Thus “all directions are powers of one permutation” does **not** exclude
the diagonal XOR stress.  The only caveat is that `R_L` need not itself be
a single transitive cycle.  That stronger requirement is treated next.

## 6. One transitive cyclic permutation: quantified splice

The cycles of `R_L` correspond to the orbits of `sigma` on `K_r`.  If
there are `c` such orbits, then

```text
c<=|K_r|=2^(r-1),
each R_L-cycle has length Ld with d dividing r.          (6.1)
```

Choose a prime `Q>rL` and take the product of `R_L` with the cyclic shift
on `Z/QZ`:

```text
P((x,k),q)=(R_L(x,k),q+1).                              (6.2)
```

Because `Q` is coprime to every cycle length in (6.1), the product of each
`R_L`-cycle with the `Q`-cycle is one cycle.  Hence `P` still has exactly
`c` cycles, now of lengths multiplied by `Q`.  The observable `G`, made
independent of `q`, still satisfies every identity (5.2)--(5.4) exactly.

Select one point `y_a` on each `P`-cycle and let `z_a=P y_a`.  Delete the
edges `y_a -> z_a` and insert `y_a -> z_(a+1)`, cyclically in `a`.  The
resulting permutation `P_tilde` is one transitive cycle.  It differs from
`P` only at the `c` selected points.

Let

```text
D_time=(r-1)L,       N=|K_r|LQ.
```

A starting point has the same `P`- and `P_tilde`-orbit through time
`D_time` unless one of its first `D_time` iterates under `P` hits a splice
point.  The union bound gives

```text
Prob(bad starting point)
 <=c D_time/N <=(r-1)/Q.                                (6.3)
```

Products of signs have absolute value one, so changing the orbit on a set
of mass `beta` changes any such moment by at most `2 beta`.  We have proved:

**Lemma 6.1 (transitive cyclic XOR stress).**  For every `r>=3`, `L>=1`,
and prime `Q>rL`, there are a single-cycle permutation matrix `S_tilde` and
a diagonal sign matrix `D_tilde` such that, with

```text
A_tilde_i=S_tilde^(-iL)D_tilde S_tilde^(iL),
```

```text
|tr(product_(i in J)A_tilde_i)| <=2(r-1)/Q
                 for every nonempty proper J,           (6.4)

tr(product_(i=0)^(r-1)A_tilde_i)
                 >=1-2(r-1)/Q.                          (6.5)
```

The selected times remain `L`-separated.  Taking `L_m->infinity` and then,
or diagonally with, primes `Q_m>rL_m` tending to infinity gives one
transitive cyclic permutation at every stage, vanishing proper moments,
and top trace tending to one.

The exact obstruction to (5.4) under the words “one cyclic permutation”
is therefore only the possible convention that “cyclic” means
**transitive**.  That convention eliminates the displayed exact
multi-cycle suspension, but the splice shows that it does not produce any
dimension-free identity stable under vanishing trace error.

## 7. No lower-trace-plus-boundary inequality

Here is the precise negative consequence needed for compression arguments.
Fix `r`.  There do not exist a function `Phi(t)->0` as `t->0` and a constant
`C_r<infinity` such that every finite one-cycle permutation `S`, every
diagonal sign `D`, and every separated power tuple of the above form obey

```text
|tr(A_0...A_(r-1))|
 <=Phi(max_(i<j)|tr(A_iA_j)|)+C_r beta                 (7.1)
```

whenever `beta` is merely a Følner/Rokhlin boundary error.  The same is
false if the maximum in (7.1) contains all nonempty proper-product traces,
or if finitely many of those traces are fed to any function continuous and
zero at the origin.

Indeed, apply Lemma 6.1.  Its lower traces are at most `2(r-1)/Q`, while
the left side is at least `1-2(r-1)/Q`.  There is no boundary in the full
finite cyclic matrix algebra, so one may take `beta=0`.  If (7.1) is
presented specifically as an auxiliary finite-section estimate, take an
additional interval height `H` with

```text
H/((r-1)L)->infinity;
```

Lemmas 2.1 and 3.1 then make `beta` tend to zero while preserving the top
trace.  Letting `Q,H/L->infinity` contradicts (7.1).

This no-go statement has a deliberate scope.  It rules out inequalities
deduced solely from finite dimensionality, hyperfiniteness, diagonality,
one-generator cyclic powers, and the displayed lower traces.  It does not
rule out an estimate which uses extra information tying every row to the
same fixed mixing transformation and the same fixed observable.  The
finite stress systems vary with `L,Q` and are not mixing.

## 8. Why noncommutative `L^p`, Haagerup, and fusion do not repair it

The endpoint obstruction from R-077 persists unchanged under hyperfinite
compression.

1.  For `1<p<infinity`, noncommutative `L^p(M)` is uniformly convex, but
    the weakly null Fourier powers have constant norm one.  Uniform
    convexity upgrades weak convergence only when the norms also converge
    to the norm of the weak limit; here they do not.  Banach--Saks or
    Cesaro decay of linear averages does not control a diagonal product.

2.  Haagerup, module-Haagerup, and projective `L^p` tensor norms make raw
    multiplication bounded.  That forces the diagonal averages

    ```text
    z_N=N^(-1)sum_(n=1)^N q_n tensor q_n,     q_n^2=1,
    ```

    to have norm at least one, because multiplication sends every `z_N`
    to `1`.  In the Hilbert tensor norm the same average has norm
    `N^(-1/2)`.  The topology which makes multiplication continuous has
    therefore discarded exactly the Hilbert weak-nullity supplied by
    twofold mixing.

3.  Connes fusion retains that Hilbert geometry.  On the orthonormal
    diagonal span `t_n=q_n tensor_B q_n`, raw multiplication satisfies

    ```text
    mu(t_n)=1.
    ```

    Its norm on `span{t_1,...,t_N}` is exactly `sqrt(N)`: the coefficient
    vector `(1,...,1)/sqrt(N)` is sent to `sqrt(N)1`.  Equivalently,
    `N^(-1)sum t_n` tends to zero in fusion norm but is always sent to one.
    Thus the infinite-dimensional multiplication is nonclosable.  Passing
    through finite matrix stages merely hides the blow-up in the growing
    dimension.

4.  In graph correspondences one has the formal cancellation
    `H_n tensor_A H_(-n)=H_0`, but the coefficient convergence obtained
    from mixing is not jointly continuous under this moving fusion.  The
    cancellation is the same diagonal contraction as in the preceding
    item, not a new estimate.

Thus uniform convexity, Holder multiplication, Haagerup continuity, and
Connes fusion reproduce the R-077 dichotomy: either multiplication is
bounded and diagonal weak convergence is lost, or Hilbert weak convergence
is retained and multiplication is unbounded/nonclosable.  Amenability does
not change the dimension growth in this dichotomy.

## 9. Quantifier audit and surviving frontier

The valid statements have the following order of choices.

```text
fixed word/tuple p and tolerance epsilon
 -> choose H >> D(p)/epsilon and eta << epsilon
 -> choose a finite partition for the finitely many coefficient functions
 -> obtain a finite matrix approximation of that word.                 (9.1)
```

For a moving bad row, the choices become

```text
row m -> D_m -> tower height H_m -> coefficient partition.              (9.2)
```

One may diagonalize so that `D_m/H_m+eta_m->0`, but one may not freeze the
matrix algebra and then send `m->infinity`.  Equation (4.2) proves that
the reversed order is wrong exactly, not just qualitatively.

For the cyclic stress, a single diagonal choice suffices:

```text
L_m->infinity,
prime Q_m>rL_m with Q_m->infinity,
H_m/((r-1)L_m)->infinity.                              (9.3)
```

Then separation tends to infinity, the splice error tends to zero, the
compression boundary tends to zero, every proper trace tends to zero, and
the top trace tends to one.  No exchange of two uncontrolled limits is
used in that stress test.

The remaining crossed-product frontier is consequently origin-sensitive
and genuinely uniform: one would need an estimate available for the rows
of one fixed mixing `T` which is stronger than any continuous function of
finitely many lower correlations and survives the necessary heights
`H_m>>D_m`.  Hyperfiniteness itself, a generic finite-matrix trace identity,
or a raw operator-space multiplication theorem cannot supply it.

The exact theorem-strength missing statement can be isolated without any
operator-algebraic ambiguity.  For fixed `T`, fixed centered contractions
`a_0,...,a_(r-1)`, and `R>=1`, let

```text
Omega_(T,a)(R)
 =sup {|tau(W_s)|:
       s is an integer r-tuple with min_(i!=j)|s_i-s_j|>=R}.             (9.4)
```

The missing assertion is

```text
Omega_(T,a)(R)->0 as R->infinity.                       (9.5)
```

Equivalently, in the tower language, one needs a fixed-origin estimate,
uniform in the signed tuple and in its range, for `H>D(s)`,

```text
|tau(W_(E,H),s)|
 <=omega_(T,a)(R)+eta+D(s)/H,                            (9.6)
```

where `omega_(T,a)(R)->0` and the constants do not grow with `H`, `D`, or
the matrix dimension.  Lemma 3.1 shows that (9.5) implies (9.6).  Conversely,
given (9.6), choose for each tuple a Rokhlin tower with
`eta+D/H->0`; Lemma 3.1 then gives (9.5).  Thus (9.6) is equivalent to the
desired fixed-origin multiple-mixing estimate, not a consequence of
hyperfiniteness.  The construction in Section 5 and Lemma 6.1 show
precisely why replacing the fixed-origin dependence in `omega_(T,a)` by
abstract finite-matrix lower traces cannot prove it.
