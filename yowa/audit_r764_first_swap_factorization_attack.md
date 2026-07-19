# Independent hostile audit of R-764 first-swap factorization

## 0. Verdict

**ACCEPT AFTER REVISION.**

The revised primary now has the correct stagewise quantifiers.  Proposition
1.1 needs one bounded separated Hilbert/reflexive factorization of the
entire cofinal `(a,b)` table after a depth and all other parameters have
been frozen.  Its finite constant, Hilbert space, and number of separated
summands may depend arbitrarily on that depth.  No depth-uniform constant or
rate occurs in the double-limit proof.

This correction is material to the strategy.  The finite half-graph
rectangles and the balanced finite cyclic chart prove that no factorization
constant uniform in the rectangle size follows from the soft bounded data.
They do **not** refute the weaker per-depth whole-table premise actually
needed for qualitative stagewise selection.  The primary now says this
explicitly.

The infinite Bernoulli null-graph chart does refute a whole-table
factorization for an arbitrary balanced Borel joint-mark representative on
one fixed mixing system.  It is correctly firewalled: the order pattern is
written only on a product-null union of orbit graphs and lacks the genuine
finite-window/one-source R-749 provenance.  It therefore demonstrates the
singular graph-restriction hazard, not an R-749 counterexample.

The earlier `p=infinity` issue also remains repaired.  Every fixed finite
`L_infinity(Omega_N^2)` is finite dimensional and hence reflexive.  The
finite family supplies neither one coherent infinite reflexive ambient nor
a uniform weak compactification as `N` grows.

The exact ledger is

```text
per-fixed-depth whole-table separated factorization
+ both fixed-parameter inner limits
 -> equality of first-swap limits and one legal point;          PROVED

finite R749 mark + bounded R733 payload
 -> per-depth whole-table separated factorization;              OPEN

finite half-graph rectangles
 -> refute existence of a finite factorization at each depth;   NO

arbitrary balanced Borel joint mark on orbit-null graphs
 -> whole-table reflexive factorization;                         FALSE
                                                   infinite half-graph

genuine R749 provenance
 -> excludes the infinite order property;                       OPEN

one successful swap -> all growing-depth swaps;                 NOT PROVED

G_split;                                                        OPEN
```

No multiple-mixing theorem or counterexample is claimed.

---

## 1. Exact graph-restriction norm and its scope

On the uniform `N`-point square, only the graph atoms `(x,Sx)` affect

```text
D_NF(x)=F(x,Sx).
```

Writing `z_x=F(x,Sx)`, for `2<=p<infinity`,

```text
||D_NF||_2=N^(-1/2)||z||_2,
||F||_p>=N^(-2/p)||z||_p,
||z||_2<=N^(1/2-1/p)||z||_p.
```

Hence `||D_N||<=N^(1/p)`.  Equality is attained by the graph indicator,
whose product-space mass is `1/N`.  At `p=infinity`, pointwise restriction
gives `||D_N||=1`, agreeing with `N^(1/infinity)=1`.

For finite `p`, the norm growth rules out one uniformly bounded restriction
map over growing `N`.  At the endpoint, each individual space is finite
dimensional and reflexive, but the varying spaces are not one fixed weakly
compact factorization of an infinite cofinal table.  These facts diagnose
the singular restriction; they do not prove that an unrelated genuine
fixed-depth table has no finite constant `C_d`.

---

## 2. Half-graph spectrum and the corrected quantifier

For the lower triangular all-one matrix `L_N`,

```text
(L_NL_N^*)_(i,j)=min(i,j).
```

The inverse is the tridiagonal difference matrix with diagonal
`(2,...,2,1)` and neighboring entries `-1`.  Its eigenvalues are

```text
4sin^2((2k-1)pi/(4N+2)),       1<=k<=N.
```

Thus the singular values are

```text
s_k=1/[2sin((2k-1)pi/(4N+2))].
```

The formula independently recovers
`sum_k s_k^2=N(N+1)/2` and `product_k s_k=1`.  If
`T_N(i,j)=<x_i,y_j>`, Schatten Cauchy--Schwarz gives

```text
||T_N||_*<=N max_i||x_i|| max_j||y_j||.
```

Since `sin t<=t`,

```text
||T_N||_*/N
 >=(2N+1)/(pi N)sum_(k=1)^N1/(2k-1)
 =(1/pi)log N+O(1).
```

The product of the two side bounds therefore grows at least
logarithmically.  This proves that the compatible finite rectangles cannot
be restrictions of one bounded factorization of the infinite half-graph.
It does not say that every different table occurring at a fixed hierarchy
depth lacks some finite factorization.

For the actual infinite half-graph the two ordered limits are one and zero,
so Grothendieck's double-limit criterion directly excludes bounded
factorization through any one reflexive space.

---

## 3. Conditional Grothendieck legalization

Freeze a depth `d`, every other row parameter, and a finite catalogue of
response tables.  Assume for one table

```text
H(a,b)=<xi_a,eta_b>,
sup_a||xi_a|| sup_b||eta_b||=C_d<infinity,
```

with literal separated dependence.  Let the grouped iterated limit be `L`
and suppose `h(b)=lim_a H(a,b)` exists for every fixed `b`.

If a subsequence `h(b_j)` tends to `L'`, restrict any cofinal `a_i` to the
subtable.  Bounded reflexive factorization and the double-limit criterion
give `L'=L`.  Every scalar cluster point is consequently `L`, so
`h(b)->L`.

Given a lower tail `R`, first choose `b>=R` with `h(b)` close to `L`.  Once
`b` is fixed, the R-730 threshold `A_legal(b,R)` is finite, and the limit in
`a` permits the choice

```text
a>=max(R,A_legal(b,R)).
```

The size of `C_d` never enters an error estimate.  At a general fixed depth
there are only finitely many intermediate response tables.  Finite
factorization constants `C_(d,q)` can be combined by a finite direct sum,
and the finitely many scalar conclusions are intersected coordinatewise by
taking maximum thresholds.  Constants and thresholds may grow arbitrarily
with `d`.

This proves one conditional swap and explains how the same qualitative
principle could be applied finitely many times after the necessary physical
factorizations are established.  It does not itself construct those
factorizations, preserve the response through all swaps, or prove
`G_split`.

---

## 4. Finite balanced chart

Let `M=2N+1`, `Omega=Z_M times {-1,1}`, and `A={0,...,N-1}`.  The joint mark

```text
m((x,s),(y,r))=1_(y-x in A)
```

has product-space mass `N/(2N+1)`, uniformly in `[1/3,1/2)`.  The centered
factors `phi(x,s)=s`, `psi(y,r)=r` form one rank-one payload.  On
`S_(j-i)(x,s)=(x+j-i,s)`, the payload is one and the mark equals one exactly
when `i<=j`, so the response is `T_N(i,j)`.

The calculation is exact.  Its scope is finite and quantitative: it
refutes a factorization bound uniform over all `N`.  Each individual finite
matrix still has a finite-dimensional factorization.  Moreover the mark is
a joint two-arm mark, not the genuine common one-arm R-749 label, and the
finite cyclic systems vary with `N`.

---

## 5. Infinite Bernoulli null-graph chart

Let `T` be the two-sided fair Bernoulli shift and
`Gamma_k={(x,T^k x)}`.  The countable union of these graphs is Borel and
product-null.  Altering a balanced binary mark only on that union preserves
both product atom masses.

The revised primary defines on the graphs

```text
m(x,T^k x)=1_(x_0x_k=1),       k>=1,
m(x,x)=1_(x_1=1),              k=0,
m(x,T^k x)=1_(x_(r(k))=1),     k<=-1,
```

with `r(k)` distinct from `0,k`, and uses the fixed payload
`phi(x)=psi(x)=x_0`.  Direct Bernoulli averaging gives response `1/2` for
`k>=0` and zero for `k<0`.  Substitution `k=j-i` is therefore the infinite
table `(1/2)1_(i<=j)`.

This is a genuine fixed-system whole-table order-property stress, but not a
licensed R-749 stress.  All order information was inserted by changing the
mark on a product-null set, while graph pullback reads exactly that
representative.  Product atom masses, `L^p` equivalence classes, and
ordinary cylinder approximation cannot see the change.  The primary
correctly labels this a null-graph representative pathology and leaves open
whether the physical R-749 finite-window/one-source construction can create
an infinite order pattern.

---

## 6. Handoff

The remaining first-swap gate is the qualitative per-stage statement:

> For every fixed genuine retained table, construct one bounded separated
> Hilbert/reflexive representation of the entire cofinal `(a,b)` table, or
> otherwise prove its double-limit property from the actual R-749 origin.

Finite mark cardinality, atom floors, and bounded cell-projective payloads
do not presently prove this.  Finite half-graph growth does not disprove it.
The arbitrary Borel infinite chart shows why physical representative
provenance is essential, but is not itself the genuine chronology.

Thus `G_first-factor` remains open in its corrected per-depth form, and
`G_split` remains open after it.
