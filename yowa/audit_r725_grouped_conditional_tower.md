# Independent hostile audit of R-725

Frozen primary artifacts:

```text
grouped_conditional_tower_r725.md
SHA-256 531e727260e8eef00973af9b17d6da61d011c9076d81f1e583bbcc8023344646

verify_r725_grouped_conditional_tower.py
SHA-256 eee0721f26def350b17a6873d96273c4f02f8f5d4f7abff1ac9d64a5d39744fa

grouped_conditional_tower_r725.sha256
SHA-256 5d788306ca82aff677ceee2f8bad1495a44980e8fb3f0b183d9bef91963b9a46
```

The frozen manifest and primary checker passed before this audit was
written.

## Verdict: ACCEPT in the selected binary grouped-star scope

R-725 correctly constructs one countable probability tower whose selected
R-723 crosses are literally the next grid rows.  The result holds for every
starting arity `n_0>=3` and every signed `rho_0 in [-1,1]`, including the
three degenerate cases `rho_0=-1,0,+1`.

At the selected interior anchor `(0,0)`, the R-723 generator splits into
the independent source families

```text
row arm:    (A_(0j))_(0<j<n-1) and r_0,
column arm: (A_(i0))_(0<i<n-1) and c_0,                         (0.1)
```

after conditioning on `x=A_00`.  The open signs are disjoint, and `r_0`
and `c_0` remain independent because the two complete syndrome vectors are
independent of each other and of the open corner.  Each arm has exactly

```text
kappa_(rho,x)(y)
 =2^(-(n-1))[1+rho x product_j y_j].                            (0.2)
```

Thus the selected star is the full positive law

```text
(1/2) kappa_(rho,x)(y)kappa_(rho,x)(z),                          (0.3)
```

not merely a top-moment match.  Deleting the anchor gives the full
pure-top law `L_(2(n-1),rho^2)`.

The overlap construction is also exact.  The old selected cross and the
new first row have the same complete probability law.  Disintegrating the
finite next-grid law over that row and using the resulting kernel gives
the correct next-grid marginal and literal overlap.  Iterating these
kernels is a direct Ionescu--Tulcea construction; zero-probability fibers
may be defined arbitrarily.  At `rho=+-1` the same argument simply runs on
the smaller parity support, so no positive denominator was silently used.

Finally, the history warning is correct.  A grouped square gives one
replica bit for an entire completed depth-`d` object and hence only the two
constant strings.  The physical amplified hierarchy chooses a replica bit
at each level and has all `2^d` strings.  The exact cell fraction retained
by the grouped embedding is `2^(1-d)`.  The overlap coupling does not
manufacture the missing mixed strings.

No falsification was found.  The accepted object is a tower of selected
binary line kernels and finite grid marginals.  It is not a tower of powers
of one transformation, not the full-state conditional operator tower of a
hypothetical off-diagonal joining, and not the levelwise interleaved R-519
hierarchy.  Those scope restrictions are stated in the frozen primary.

---

## 1. Exact selected-star disintegration

Let `x=A_00`.  Write

```text
B=(A_(0j))_(0<j<n-1),          D=(A_(i0))_(0<i<n-1). (1.1)
```

The remote row and column arms are

```text
Y=(B, r_0 x product B),
Z=(D, c_0 x product D),                                  (1.2)
```

up to the fixed ordering of their final coordinates.  Conditional on `x`,
the four sources `B,D,r_0,c_0` are mutually independent except for the
internal coordinates of each syndrome vector which are not used here.
Their relevant one-coordinate laws are

```text
P(r_0=e)=P(c_0=e)=(1+rho e)/2.                         (1.3)
```

For a prescribed arm word `y`, the map from `(B,r_0)` to `y` is bijective,
with

```text
r_0=x product y.                                      (1.4)
```

Equations (1.3)--(1.4) give (0.2).  Applying the same calculation to the
disjoint column sources gives the product in (0.3).  This proof remains
valid at the hard endpoints: (1.3) becomes a point mass and (0.2) becomes
the uniform law on one parity half.

The complete deleted-cross density follows by summing over the fair
anchor:

```text
sum_(x=+-1) (1/2) kappa_(rho,x)(y)kappa_(rho,x)(z)
 =2^(-2(n-1))[1+rho^2(product y)(product z)].          (1.5)
```

This is exactly `L_(n_(k+1),rho_(k+1))` under

```text
n_(k+1)=2(n_k-1),        rho_(k+1)=rho_k^2.            (1.6)
```

The audit checker independently enumerates (1.2) for several arities and
both signed soft and hard parameters.  It checks the complete star table,
not only (1.5).

## 2. Overlap kernel and countable consistency

Let `G_k=G_(n_k,rho_k)`, let `pi_k` extract the ordered selected cross, and
let `ell_(k+1)` extract the first row of `G_(k+1)`.  Section 1 and the R-723
line law give

```text
(pi_k)_*G_k=L_(n_(k+1),rho_(k+1))
           =(ell_(k+1))_*G_(k+1).                    (2.1)
```

For every overlap word `w` of positive mass, set

```text
K_k(x,dx')=G_(k+1)(dx' | ell_(k+1)(x')=pi_k(x)).      (2.2)
```

Then

```text
K_k(x,{x':ell_(k+1)(x')=pi_k(x)})=1,                 (2.3)
```

and, for every next-grid event `E`,

```text
int G_k(dx) K_k(x,E)
 =sum_w (pi_k)_*G_k(w) G_(k+1)(E|ell=w)
 =G_(k+1)(E).                                        (2.4)
```

Thus one transition preserves both the next marginal and the literal
overlap.  Starting with `X^0~G_0`, Ionescu--Tulcea applied to the finite
kernels `K_k` produces the countable tower.  Formula (2.4) inductively
proves every claimed level marginal.

There is no endpoint defect.  At `rho=-1` the old cross parameter is one;
both sides of (2.1) are uniform on the positive-parity half.  At `rho=1`
the same is true from the start.  At `rho=0` both sides are fully fair.
For intermediate softness every overlap word has positive pure-top mass.

The independent checker explicitly constructs the first transition
`n=3 -> 4` by disintegrating the complete enumerated `G_(4,rho^2)` law over
its first row.  It verifies (2.3)--(2.4) for negative, zero, positive, and
hard starting values.  The general countable step is exactly the same
finite identity.

The conditional independence in Section 1 is an internal statement under
each marginal `G_k`.  R-725 does not claim that the two arms remain
independent after conditioning on the complete past of the tower.  Such a
cross-level assertion is unnecessary for (2.1)--(2.4).

## 3. Recurrences and endpoints

The arity recurrence has the closed form

```text
n_k=2^k(n_0-2)+2,                                     (3.1)
```

so every level has finite arity at least three.  The coefficient recurrence
is

```text
rho_k=rho_0^(2^k).                                    (3.2)
```

For negative `rho_0`, only level zero is negative; all later coefficients
are nonnegative.  In particular, no sign choice in the R-723 syndrome law
is transported incorrectly across the first square.  The formulas include
`rho_0=0,+-1` without a limiting argument.

## 4. Grouped versus interleaved histories

In the grouped construction, one first completes a depth-`d` old object and
then chooses which one of two conditional copies contains it.  The replica
label is therefore global across the old address word, giving

```text
C_d={(0,...,0),(1,...,1)}.                            (4.1)
```

The literal hierarchy of the amplified row instead has a role digit
`(epsilon_q,i_q)` at every level `q`.  Its replica projection is

```text
I_d={0,1}^d.                                          (4.2)
```

Consequently

```text
|C_d|/|I_d|=2/2^d=2^(1-d).                            (4.3)
```

At depth two, the missing strings are exactly `01` and `10`.  Equivalently,
the grouped nesting orders the old indices as

```text
(a_1,a_2),(b_1,b_2),                                  (4.4)
```

whereas the physical hierarchy orders them levelwise as

```text
(a_1,b_1),(a_2,b_2).                                  (4.5)
```

Passing between (4.4) and (4.5) exchanges two moving ordinary limits.  A
finite probability overlap coupling proves no such continuity statement.

## 5. Exact scope

What is proved is

```text
R-723 binary grid marginal at every arity
+ one selected interior binary kappa_x tensor kappa_x star
+ finite overlap disintegrations
 -> one countable grouped probability tower.                         (5.1)
```

The word “grouped” is essential.  The construction does not provide

```text
* one stationary sign process across all levels;
* powers or signed times of one invertible mixing T;
* the full-state rerooted kernels of one bad joining;
* compatibility with the mixed replica strings in (4.2);
* an exchange of the grouped and interleaved limit orders.            (5.2)
```

It therefore neither constructs a multiple-mixing counterexample nor
shows that the origin-sensitive physical route fails.  It proves the
narrow and useful fact that positivity and countable projective consistency
alone do not obstruct the grouped scalar tower.

Status: ACCEPT.  No repair of the frozen primary is required.
