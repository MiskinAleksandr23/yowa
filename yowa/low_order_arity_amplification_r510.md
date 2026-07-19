# R-510: low-order arity amplification, the marked-row hypothesis audit, and the exact `r=4` transfer

## 0. Scope and verdict

Let `C_q(T)` denote the set of ordinary weak limits of pairwise-separated
`q`-fold off-diagonal graph joinings of one invertible probability
preserving transformation `T`.  Call `lambda in C_q(T)` a **PI defect** if

```text
lambda != mu^q,
(pi_I)_*lambda=mu^I             for every I proper in [q].       (0.1)
```

There is no remaining small-arity obstruction to applying an argument
which rules out marked PI defects at every arity at least five.  The exact
R-425 conditional-square construction gives

```text
PI defect at r  =>  PI defect at 2(r-1),                         (0.2)
3 -> 4 -> 6,                 4 -> 6,                             (0.3)
```

inside the same transformation `T`, with fixed bounded coordinate tests,
ordinary convergence, and pairwise-separated signed integer times.  More
generally, every failure of multiple mixing produces a PI defect at an
**even** arity at least six.  Consequently it is enough for a complete
proof to exclude PI off-diagonal clusters at the even arities

```text
R=6,8,10,... .                                                    (0.4)
```

The quadratic chain R-438--R-506 applies to the marked amplified row.  Its
proofs use twofold mixing of `T`, productness of every proper marginal of
that one row, and the literal one-row graph recursion.  They do not use the
assertion that the amplified arity is the global least failed order of
`T`.  The older lower-order defect left in the ambient system is therefore
irrelevant to these arguments.  In particular, at the common target
`R=6`,

```text
n_6=12!/2^6=7484400,
beta_6=sqrt(n_6)/6^5=0.3518213924...,
a_6=6^(-5)=0.0001286008...,
a_6+beta_6=0.3519499933...<1.                         (0.5)
```

For completeness, the direct `r=4` route can also be repaired.  The exact
nonterminal R-506 transition matrix has spectral radius `1444`, not the
crude row bound `4^6=4096`, and the lost orthogonality of pair blocks is
replaced by a Bessel bound two.  The resulting fixed-separated-suffix base
is

```text
gamma_4=sqrt(1444)/4^3=38/64=0.59375<1.              (0.6)
```

At `r=3` the analogous transition radius is `86.040168...>3^4=81`, and
the pair-block Gram matrix has no comparable sparse Bessel description.
No direct `r=3` closure follows.  The origin-preserving lift to arity six
is the rigorous route around both difficulties.

Finally, the two-arm symmetry of an amplified cluster does **not** force a
one-collision address history (`v=2R-1`) to acquire a second collision.
Arm exchange preserves `v`, and the conditional-square Gram form permits
nonzero off-diagonal response pairs.  Thus R-425 does not by itself remove
the late one-collision chamber left by R-506.

---

## 1. Reconstruction of the one-`T` arity lift

Fix `r=s+1>=3` and let `lambda in C_r(T)` satisfy (0.1).  Normalize its
separated witnessing row by a common translation:

```text
p(m)=(0,p_1(m),...,p_s(m)).                           (1.1)
```

Disintegrate, using standardness,

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s,     (1.2)
```

and write

```text
(QF)(x)=int F(y)kappa_x(dy).                          (1.3)
```

### Proposition 1.1 (ordinary two-star provenance)

The law

```text
lambda^[2](dx,dy,dz)
 =mu(dx)kappa_x(dy)kappa_x(dz)                       (1.4)
```

belongs to `C_(1+2s)(T)`.  It is realized by times

```text
0, p_i(a_M), p_i(b_M),              1<=i<=s,         (1.5)
```

whose minimum pairwise absolute difference tends to infinity.

#### Proof

Put

```text
Q_mF(x)=F(T^(p_1(m))x,...,T^(p_s(m))x).              (1.6)
```

For bounded `A,F,G`, graph convergence to `lambda` gives, first with `m`
fixed and then with `m` escaping,

```text
lim_m lim_n int A Q_mF Q_nG dmu
 =lim_m int A Q_mF QG dmu
 =int A(QF)(QG)dmu.                                  (1.7)
```

The right side is the `(A,F,G)` integral of (1.4).  Choose a countable
determining algebra.  First choose `a_M` so that the second limit in (1.7)
is correct on its first `M` tests and all first-row gaps exceed `M`; then
choose `b_M` so that the first limit is correct, all second-row gaps exceed
`M`, and

```text
min_(i,j)|p_i(b_M)-p_j(a_M)|>M.                      (1.8)
```

For fixed `a_M`, (1.8) is possible because every `|p_i(n)|` escapes and
the original row is separated.  This diagonal gives ordinary convergence
on the determining algebra and hence weak convergence to (1.4).  No
continuity of relative products is asserted.  Negative times cause no
change, since only absolute separation and invertibility are used.  QED.

### Lemma 1.2 (privacy of every incomplete arm)

For every proper `I subsetneq [s]`,

```text
kappa_x^I=mu^I                    for mu-a.e. x,      (1.9)
```

simultaneously for all such `I`, and

```text
int kappa_xdmu(x)=mu^s.                               (1.10)
```

#### Proof

The `(x,y_I)` marginal of `lambda` is the product law by (0.1).  Test its
disintegration against a countable determining class in `x` and `y_I` and
use uniqueness of conditional expectation.  Equation (1.10) is the
marginal obtained by deleting `x`.  QED.

### Theorem 1.3 (anchor deletion)

Define

```text
rho(dy,dz)=int kappa_x(dy)kappa_x(dz)dmu(x).          (1.11)
```

Then `rho in C_(2s)(T)`, every proper individual-coordinate marginal of
`rho` is product, and `rho` is nonproduct.

#### Proof

Project (1.4) away from its time-zero coordinate.  This preserves ordinary
weak convergence and pairwise separation, so `rho in C_(2s)(T)`.

A coordinate subset of the two arms is `(I,J)`.  If it is proper, at
least one of `I,J` is proper in `[s]`; say `I` is.  Lemma 1.2 gives

```text
rho^(I,J)
 =int kappa_x^I tensor kappa_x^Jdmu(x)
 =mu^I tensor mu^J.                                  (1.12)
```

If `QF` were constant for every bounded `F`, then `kappa_x=mu^s` almost
everywhere and `lambda=mu^r`, a contradiction.  Choose bounded real `F`
with `QF` nonconstant.  Then

```text
int F(y)F(z)drho-(int Fdmu^s)^2
 =Var_mu(QF)>0.                                      (1.13)
```

Thus `rho` is nonproduct.  QED.

The nonproductness can be witnessed by individual coordinate tests.  The
proper-marginal hypothesis makes `Q` vanish, after centering, on every
proper Hoeffding sector of `L2(mu^s)`.  Algebraic tensors are dense in the
full sector, so one may choose bounded centered `f_1,...,f_s` such that

```text
F(y)=product_(i=1)^s f_i(y_i),       ||QF||_2>0.      (1.14)
```

The lifted top coefficient is then the positive square `||QF||_2^2`, and
the same fixed `f_i` are used in the corresponding roles of both arms.

### Corollary 1.4 (even-arity reduction)

If an invertible twofold-mixing `T` is not mixing of all orders, then it
has a PI defect in `C_R(T)` for some even `R>=6`.

#### Proof

Let `k>=3` be a least failed order.  A bad separated row has, after a
subsequence, a nonproduct cluster in `C_k(T)`.  Minimality makes every
proper marginal product.  If `k>=4`, apply Theorem 1.3 once and obtain
`R=2k-2>=6`.  If `k=3`, apply it twice and obtain `3->4->6`.  Each output
again satisfies the complete input hypotheses, so the second application
is legitimate.  QED.

Thus the following implication is exact:

```text
[no PI defect in C_R(T) for every even R>=6]
             => [T is mixing of all orders].         (1.15)
```

This is amplification, not the blocked descent of R-019/R-116/R-233.
No product auxiliary system or grouped moving graph measure is introduced.
It also differs from R-371: no role blocks are compressed into four states,
so no moving common source has to be replaced by an independent product
source.

---

## 2. Why the amplified row licenses R-438--R-506

Fix now an arbitrary `R>=5`, a mixing `T`, and a marked separated row
whose graph joinings converge to a PI defect `Lambda in C_R(T)`.  The
ambient transformation may already fail at some smaller order.  Build the
literal ordered same-row hierarchy `(eta_d)` from this marked row.

### Proposition 2.1 (marked-row sufficiency)

Every use of a lower-order assertion in the quadratic/HS/`HA` chain
R-438--R-506 follows from the hypotheses in the preceding paragraph; no
global minimality of `R` is required.

#### Proof and hypothesis ledger

1. **Persistent proper faces.**  Every proper collection of the `R`
   innermost row slabs has product law because it is a proper marginal of
   `Lambda`.  Iterating in the licensed innermost direction gives product
   law for every family of fewer than `R` persistent cells.  The forward
   and adjoint R-151 face identities use this recursion and twofold mixing,
   not mixing at arbitrary orders below `R`.

2. **R-438.**  The complete-grid averages are finite products of commuting
   Koopman polynomials associated with the one marked row.  The proof sends
   one row variable to its selected limit while all other row variables are
   fixed.  Its only probabilistic input is productness of the proper
   marginals of `Lambda`.  It does not promote newest outer faces to an
   independent family.

3. **R-446.**  The cumulant recursion through degree `2R-1` uses the same
   marked-row proper marginals, persistent-cell productness, the axis-line
   support identity, and the R-151/R-442 cochannels.  The phrase
   "lower-order mixing" in this calculation means evaluation of a proper
   subrow of the selected marked row.  It is not an invocation of global
   order-`j` mixing for all configurations.

4. **R-457 and R-470.**  Orthogonality of two persistent pair blocks uses
   the product law on the union of at most four cells.  This is automatic
   when `R>=5`.  The one-cell error, posterior compression, vertex masks,
   and pair-address polynomial then use only conditional-expectation
   contractivity.

5. **R-478/R-482.**  In the source-line regrouping, the mean of a block of
   fewer than `R` distinct marked-row labels is zero because the
   corresponding marginal of `Lambda` is product.  Uniform canonical
   statistics use R-446 through degree `2R-1`.  The incidence exponents

   ```text
   -1/2,              1-R/2,              2-R        (2.1)
   ```

   are negative.  No unrelated lower-order tuple is tested.

6. **R-483--R-501.**  Walsh localization, one-address transfer, collision
   removal, clipping, polarized pair faces, and the one-cochannel
   Hilbert--Schmidt budget are all finite-depth consequences of the same
   hierarchy.  R-493's uniform integrability uses the already proved
   marked-row moment `2R-2`.  R-499's estimate is the column budget of one
   physical contraction and requires no statement about the ambient least
   failed order.

7. **R-502--R-506.**  The transverse trace loss and the small-fiber
   projection use the R-151 identities in their chronological direction.
   Proposition R-506.1.1 tests at most `R-1` persistent cells, hence only
   the product law proved in item 1.  The automaton and Schatten/HS bounds
   are finite combinatorics plus contractivity.

This exhausts the places where the label "least order" occurs in the
scope statements of the cited notes.  Replacing it by "marked PI
off-diagonal row of arity `R`" leaves every displayed identity and bound
unchanged.  QED.

Corollary 1.4 and Proposition 2.1 show that the lower orders `3,4` need not
be treated by separate chaos estimates.  Any theorem closing the remaining
late-collision endpoint for every marked PI row at even arity `R>=6`
already covers them.

---

## 3. Independent direct audit at `r=4`

The arity lift is the clean reduction.  Nevertheless the recent mechanism
also has a direct `r=4` version after two exact modifications.

### 3.1 Moments and source-collision removal

R-446 extends through degree seven at `r=4`.  Orders below four obey the
same subcritical cumulant formula.  At order four the marked top term is
handled by the exact row-order recursion

```text
kappa_4(A_[d]h)
 =4^(-d)kappa_4(h)
  +d(3/2)4^(-(d-1))Phi_h,                            (3.1)
```

so fourth moments are uniformly bounded and converge to the Gaussian
values.  For orders five and six, every surjective multiplicity profile
has at least two singleton roles and every fiber size is at most three;
the one-cell influence proof is unchanged.  At order seven, the sole
heavy profile is `(4,1,1,1)`.  The R-442 adjoint identity leaves at most
five factors; Holder with exponent six is licensed by the already proved
degree-six moment bound.  Thus all joint moments through seven have the
required uniform bounds.

The R-478 proof then applies verbatim.  Its worst normalized incidence
powers at `r=4` are

```text
N^(-1/2),             N^(-1),             N^(-2),    (3.2)
```

and the four-cell product dichotomy says that four distinct persistent
cells are product unless they form one complete coordinate-axis line.

### 3.2 The pair blocks form a Bessel family of bound two

Let `E_d=binom([4]^d,2)`, let `M_d=|E_d|`, and for one unit normalized
symmetric pair payload put

```text
v_e=K_e xi in L2(eta_d),
V_d:ell2(E_d)->L2(eta_d),       V_d delta_e=v_e.      (3.3)
```

If `e!=f` overlap, their union has three cells and productness makes
`<v_e,v_f>=0`.  If they are disjoint and their four cells are not an axis
line, the four-cell dichotomy again gives zero.  The sole possible
nonzero entry occurs when `e` and `f` are complementary pairs of one
four-point axis line `L`:

```text
<v_e,v_f>=tau_L,                   |tau_L|<=1.        (3.4)
```

Every edge lies on at most one coordinate-axis line, and within such a
line complementation pairs the six edges into three disjoint pairs.
Consequently the Gram matrix `V_d^*V_d` is a direct sum of scalar blocks
`[1]` and blocks

```text
[[1,tau_L],[conjugate(tau_L),1]].                    (3.5)
```

It follows that

```text
||V_d||^2<=2.                                        (3.6)
```

If `C_d` is one target-oriented physical cochannel, the scalar pair
coefficient matrix is now

```text
B_d=(V_d^*)^(tensor 3) C_d V_d.                      (3.7)
```

Thus

```text
||B_d||<=4,
sum_(e_0,e_1,e_2,e_3)|c_d(e_0,e_1,e_2,e_3)|^2
 =||B_d||_HS^2<=16M_d.                               (3.8)
```

This replaces R-499's orthonormal-pair budget `M_d` by a fixed multiple.
It changes no exponential base.  The quadratic one-cell/pair
decomposition remains orthogonal because a one-cell/pair inner product
uses at most three cells.  Formula R-457.2.8 acquires the decaying
fourth-cumulant term (3.1), but all norms needed in the endpoint reduction
remain uniform.

### 3.3 Exact support transition matrix

Use the four nonterminal states

```text
A=(2,2,2,2),       H_+=(5,1,1,1),
H_0=(4,2,1,1),     P=(4,4).                          (3.9)
```

Constants preserve the current state and give four diagonal choices.
The exact matrix whose `(S,T)` entry counts allowed next nonterminal
letters of type `T` from an inner state `S` is

```text
M_4=
[[1444,   0, 2304, 96],
 [   0, 244,  720, 60],
 [   0,  96,  148, 12],
 [   0,   0,    0, 16]].                             (3.10)
```

Here are the counts.

* From `A`, an outer nonconstant letter must split all four matching
  edges.  Inclusion--exclusion gives

  ```text
  u_4=4![7!!-4*5!!+6*3!!-4*1!!+(-1)!!]=1440.        (3.11)
  ```

  The `H_0` and `P` counts are

  ```text
  v_4=4!*2^4*binom(4,2)=2304,
  w_4=2^4*binom(4,2)=96,                             (3.12)
  ```

  and `H_+` is impossible because its five-point heavy fiber cannot split
  four pairs.  Adding four constants gives `1444` on the `A` diagonal.

* From `H_+`, its three singleton occurrences have one common outer color
  `c`; the other five occurrences are arbitrary.  For an outer `H_+`,
  `c` occurs on two of those five positions and the other colors occur
  once, giving

  ```text
  4 binom(5,2)3!=240.                                (3.13)
  ```

  For `H_0`, choose the one additional `c`, the doubled other color, and
  its two positions:

  ```text
  4*5*3*binom(4,2)*2!=720.                           (3.14)
  ```

  For `P`, choose the one additional `c` and the other block color:

  ```text
  4*5*3=60.                                          (3.15)
  ```

* From `H_0`, its four small-fiber occurrences have one common color.
  The corresponding counts are

  ```text
  H_+: 4*4*3!=96,
  H_0: 4*3*binom(4,2)*2!=144,
  P:   4*3=12.                                       (3.16)
  ```

* From `P`, a nonconstant successor keeps its two blocks and assigns two
  distinct colors, giving `4*3=12`; constants give the diagonal total
  `16`.

For reference, an `A` state also has exactly `11904` terminal light
successors and `4992` proper-image successors outside `P`.  The latter
can occur only at the outer boundary; otherwise R-506 Proposition 2.3
kills them.  From `H_+` the corresponding terminal counts are `600` and
`2472`, and from `H_0` the proper-image terminal count is `768`.
Terminal letters occur only once and do not affect exponential growth.

The states `H_+,H_0,P` have row sums at most `1024`, and no one of them
returns to `A`.  A path starting at `A` stays there for some initial time
with `1444` choices per step and, after leaving, grows at base at most
`1024`.  A geometric sum therefore gives

```text
# surviving length-d nonterminal paths <=C 1444^d.  (3.17)
```

Equivalently, `rho(M_4)=1444`.  Combining (3.8), the exact orientation
multiplicity, and (3.17) gives the fixed-separated-suffix decay base

```text
sqrt(1444)/4^(4-1)=38/64.                            (3.18)
```

In R-506's first-separation ledger one may replace the crude `b_4=4^6`
by `1444`.  The corresponding positive gap and one-collision threshold
are

```text
delta_4=log(4^6/1444)=1.042593847...,
tau_4=delta_4/(delta_4+log 4)=0.429247358... .        (3.19)
```

This is a strict direct `r=4` extension of the certified partial closure;
it does not remove R-506's late-separation chamber.

### 3.4 Why the same direct calculation does not close `r=3`

For the states `A=(2,2,2)`, `H_+=(4,1,1)`, `H_0=(3,2,1)`, and
`P=(3,3)`, the exact analogous nonterminal matrix is

```text
M_3=
[[51,  0,144,24],
 [18, 39, 96,24],
 [ 0, 18, 21, 6],
 [ 0,  0,  0, 9]].                                  (3.20)
```

Its Perron root is

```text
rho(M_3)=86.040168...>3^4=81,                        (3.21)
```

so the support/HS base would exceed one even if the `r>=4` pair budget
were available.  It is not: two pair blocks can involve four persistent
cells, beyond the three-cell marked-row classification, and their Gram
matrix need not be a uniformly sparse complement matching.  Consistently,

```text
beta_3=sqrt(6!/2^3)/3^2=sqrt(90)/9=1.05409...>1.    (3.22)
```

Thus no direct `r=3` conclusion is claimed.

---

## 4. Replica symmetry does not remove the one-collision state

The R-425 output has useful extra structure.  For bounded full-arm tests,

```text
rho(F(y)G(z))-mu^s(F)mu^s(G)
 =<QF-mu^s(F),QG-mu^s(G)>_(L2(mu)).                  (4.1)
```

It is therefore invariant under arm exchange and its cross-arm form is
positive semidefinite.  Nevertheless neither property changes an equality
partition with `2R-1` blocks into one with at most `2R-2` blocks.

Indeed, the arm-swap permutation acts on the `2R` quadratic occurrences.
It preserves the number of equality blocks exactly.  Hence a one-collision
history is merely paired with another one-collision history.  There is no
antisymmetric sign: for the square witness (1.14), the relevant
coefficients are Gram entries and can have the same positive sign.

The absence of an abstract Gram zero is explicit.  Let the anchor be a
uniform sign `X`.  Let every remote role carry enough independent sign
coordinates to support a finite orthonormal family of full tensors

```text
F_a(y)=product_(i=1)^s chi_(a,i)(y_i),       a in A. (4.2)
```

For `0<epsilon<=|A|^(-1)`, define

```text
kappa_x(dy)
 =mu^s(dy)[1+epsilon x sum_(a in A)F_a(y)].          (4.3)
```

The density is nonnegative.  Every incomplete remote marginal is product,
because each `F_a` is centered in every role.  Moreover

```text
QF_a=epsilon X                    for every a in A.  (4.4)
```

After deleting the anchor, the conditional square has density

```text
1+epsilon^2[sum_aF_a(y)][sum_bF_b(z)],               (4.5)
```

and consequently every cross coefficient `(a,b)` equals
`epsilon^2>0`.  The index set `A` may be labeled by an arm-swap orbit of
one-collision address patterns.  Thus proper marginals, exact
conditional-square structure, arm symmetry, positivity, and a positive
square witness do not imply a second collision.

The iid stationary lift of (4.3) is a mixing diagonal joining of Bernoulli
marginal systems, but it is not a separated off-diagonal power limit of
its marginal shift.  It is therefore an implication stress, not a
counterexample to the target theorem.  To exploit one-`T` origin one would
need a further chronological identity.  Reapplying the amplified row at
the next grid depth does not retain the two arms as conditionally iid over
one visible anchor without exchanging the two ordered graph limits.  That
is precisely the filtered-limit operation excluded by R-425 Section 6 and
R-495.

Accordingly, R-425 supplies the rigorous low-order-to-high-order bridge but
does not improve R-506's collision multiplicity.

---

## 5. Mixed-anchor lifts and why they do not equal the one-collision shell

There is a valid cross-anchor extension of R-425, but it does not identify
the physical one-collision aggregate.

For every role `i`, reroot `lambda` at that coordinate and disintegrate

```text
lambda(dx_i,dy_(-i))=mu(dx_i)kappa_i,x_i(dy_(-i)).   (5.1)
```

Write

```text
Q_iF(x)=int F(y)kappa_i,x(dy).                       (5.2)
```

For two possibly distinct roles `i,j`, define the mixed deleted star

```text
rho_(i,j)(dy,dz)
 =int kappa_i,x(dy)kappa_j,x(dz)dmu(x).              (5.3)
```

### Proposition 5.1 (mixed-anchor one-`T` provenance)

For every `i,j`, `rho_(i,j)` belongs to `C_(2r-2)(T)` and every proper
individual-coordinate marginal is product.  For bounded arm tests,

```text
int F(y)G(z)d rho_(i,j)
 =<Q_iF,Q_jG>_(L2(mu)).                              (5.4)
```

#### Proof

If the original row is `p_0(m),...,p_(r-1)(m)`, use two independently
escaping rooted rows

```text
{p_a(m)-p_i(m):a!=i},
{p_b(n)-p_j(n):b!=j}.                                (5.5)
```

The WOT calculation in Proposition 1.1, with the first graph joining
rerooted at `i` and the second at `j`, gives the common-anchor law

```text
mu(dx)kappa_i,x(dy)kappa_j,x(dz).                    (5.6)
```

A countable diagonal chooses `m,n` so that all internal and cross gaps in
(5.5) diverge.  Delete the common zero time to obtain (5.3).  If a proper
subset of the `2r-2` coordinates is retained, at least one arm is
incomplete.  Conditional privacy for that rerooted arm makes its kernel
marginal the fixed product law, exactly as in (1.12).  Formula (5.4) is
the definition of the two conditional responses.  QED.

The law (5.3) need not be nonproduct when `i!=j`.  Take a probability
space carrying pairwise orthogonal bounded centered unit functions
`f_0,...,f_(r-1)` and, for sufficiently small nonzero `epsilon`, the PI
joining with density

```text
1+epsilon product_(a<r)f_a(x_a)                     (5.7)
```

relative to `mu^r`.  For the natural full-arm tests,

```text
Q_iF_i=epsilon f_i,
<Q_iF_i,Q_jF_j>=0                   when i!=j,        (5.8)
```

although the original top coefficient is nonzero.  In fact the
corresponding mixed law `rho_(i,j)` is product.  Thus no cross-anchor
nonproductness follows from PI structure alone.

This also removes the apparent positivity in the sum over collision
roles.  A collision between occurrences `(i,0)` and `(j,1)` has `i!=j`,
because the two endpoints of one physical role edge are distinct.  Hence
only off-diagonal forms occur.  Even in a common typing,

```text
sum_(i!=j)<q_i,q_j>
 =||sum_iq_i||_2^2-sum_i||q_i||_2^2,                (5.9)
```

which has no sign.  The positive diagonal squares used by R-425 are
precisely the terms absent from the one-collision shell.

There is a second, decisive chronology obstruction.  Proposition 5.1
uses two independently escaping row indices and takes a nested limit.  A
physical one-collision coefficient in the R-478/R-505 endpoint belongs to
one completed cochannel at one row index; after source regrouping it is a
same-index quadratic product.  Weak convergence of the rooted row
operators does not imply convergence of these products:

```text
Q_(i,m)->Q_i and Q_(j,m)->Q_j weakly
does not imply Q_(i,m)^*Q_(j,m)->Q_i^*Q_j.           (5.10)
```

The standard `U^n->0`, `U^(-n)U^n=I` example already shows the failure in
one abelian Koopman algebra.  Summing collision positions does not repair
(5.10), because the global injectivity mask is an additional nonpositive
Schur restriction.  Therefore the independently resampled top defect
(5.3) of arity `2r-2` is not the signed physical `v=2r-1` aggregate.  An
identity between them would be exactly the filtered-limit/relative-square
continuity missing in R-495/R-503/R-505.

---

## 6. Quantifier audit and registered conclusion

1. Every lift uses ordinary weak convergence on a countable determining
   algebra.  No Cesaro, density-one, IP, or ultrafilter-only conclusion is
   substituted for it.
2. Common time normalization preserves arbitrary negative configurations,
   and all new cross-gaps diverge in absolute value.
3. Coordinate tests after amplification are fixed bounded functions.  They
   do not depend on the selected time tuple.
4. The output law has product **every proper individual-coordinate
   marginal**, not merely product arm marginals.
5. The ambient lower-order defect is retained, but Proposition 2.1 proves
   that the marked-row hierarchy does not require its absence.
6. The direct `r=4` matrix is an exact nonterminal support count.  Terminal
   light/proper-image letters contribute only a fixed factor and one choice
   of chronological position.
7. The `r=4` Hilbert--Schmidt estimate uses the proved Bessel bound (3.6),
   not a false assertion of pair-block orthogonality.
8. No claim is made that amplification alone proves multiple mixing.  Its
   exact consequence is that any eventual high-arity closure for marked PI
   rows automatically covers least failed orders three and four.

**Status.**  Completed origin-preserving low-order bridge and
hypothesis-by-hypothesis applicability audit.  Independently completed the
direct `r=4` transition/Bessel repair and rejected an unjustified
replica-symmetry collision gain.  The surviving global frontier is the
same late one-collision/filtered-rematching sector already isolated at
high arity, now with no separate small-order caveat.
