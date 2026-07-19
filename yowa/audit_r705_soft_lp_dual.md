# Independent hostile audit of R-705 — syndrome transports and the affine-energy wall

## 0. Verdict

**ACCEPT in the exact relaxed and affine-energy scopes stated by the frozen
primary.**

I regenerated the histories from edge colourings rather than importing the
primary enumeration, reconstructed the quotient classes, evaluated all
`2^16` affine syndrome second moments by a separate Walsh transform, and
computed the two conditional-energy ledgers directly from the `28224`
history pairs.  Every displayed integer and strict inequality in R-705
checks.

The following scope clauses are essential and are correctly present in the
primary.

1.  The syndrome cosets are feasible points only of the relaxed deleted-edge
    `a`-sector.  They do not construct the all-odd payload `b` required by the
    honest forward/adjoint face program.
2.  The affine-energy wall concerns covers whose averaged right-hand side is
    a constant plus one common scalar multiple of the six functions `R_e`.
    It is not a lower bound on the unrestricted relaxed primal and does not
    exclude arbitrary dual potentials `phi_e`.
3.  Proposition 4.1 is stated for `lambda>=0`.  There is no hidden signed-
    coefficient loophole: the first explicit point makes every common
    `lambda<0` cost strictly larger than `1344`.  This is a harmless
    strengthening, not a repair needed by the frozen result.
4.  The analytic syndrome estimate is claimed for `r>=5`; its coarse bound
    is indeed above the target at `r=4`.

In particular, R-705 nowhere claims that the unrestricted R-701 transport LP
or the full honest face LP has been solved.  Its opening verdict, the end of
Section 0, and the firewall in Section 5 all say explicitly that both remain
open.

The frozen inputs are

```text
8c2b112beaf1fd08ce92adfcac0fb47647a2fdaf7f8b3c6afee48d2f9bf2cea0
    soft_lp_dual_r705.md
32ad9b631f84552bfd3b8c522dbf7893046315be14d83bd7d871e0e7f6ed5f12
    verify_r705_soft_lp_dual.py
```

Their manifest and checker pass.  The independent checker is
`verify_audit_r705_soft_lp_dual.py`; it imports no code from the primary
checker.

---

## 1. Frozen `r=3` history and character ledger

### 1.1 The count `168` has an independent elementary derivation

On each edge of one matching, an ordered pair of distinct colours can be
chosen in `3*2=6` ways.  Thus there are `6^3=216` transverse edge
colourings before the balanced multiplicity `(2,2,2)` is removed.

For a balanced colouring, every colour is absent from exactly one of the
three matching edges.  The three missing colours can be assigned to the
edges in `3!` ways and each of the three remaining unordered colour pairs
has two orientations.  Hence the balanced count is

```text
3! 2^3=48,
```

and each history set has `216-48=168` elements.  The same argument applies
to `P` and `Q`.

The address at every site records the ordered pair
`(theta(x),eta(x))`.  Since the nine address labels are distinct, an
address word determines both histories.  Therefore the `168^2=28224`
summands of `V` are distinct Walsh characters.  Orthogonality gives

```text
E V=0,                 E V^2=28224.
```

No quotient or rank-one identification is used here.

### 1.2 The quotient key is exact

Let `L={0,e_1,...,e_8}` be the simplex of address labels in `G=F_2^8`.
The annihilator of

```text
sum_(x even)y_x=0,      sum_(x odd)y_x=0
```

consists exactly of coefficient words which are constant on the three even
sites and independently constant on the three odd sites.  Hence two
history characters agree on the homogeneous code exactly when the four
differences in (2.5) agree.  This proves that the displayed key is neither
too coarse nor too fine.

My enumeration generates histories by assigning ordered colour pairs to
matching edges.  It obtains the stronger full multiplicity ledger

```text
class size       1       2      4     36
number       24948    1080    270      1.
```

Consequently

```text
#classes =26299,
sum_q n_q=28224,
max_q n_q=n_0=36,
sum_q n_q^2
 =24948+1080*4+270*16+36^2
 =34884.
```

These numbers reproduce (2.6) without calling the primary checker.

---

## 2. Deleted-edge feasibility and the density ceiling

Every edge of `P union Q` contains one even and one odd site.  Once the four
outside shapes have been fixed, the even syndrome equation uniquely fixes
the deleted even shape and the odd equation uniquely fixes the deleted odd
shape.  Thus every outside assignment has exactly one completion in every
syndrome coset, and the outside marginal is uniform product measure on
`G^4`.

The coset contains `|G|^4` atoms, compared with `|G|^6` ambient atoms, so
its density relative to the fair law is `|G|^2=2^16`.  Conversely, if a
nonnegative density `a` has one uniform deleted-edge marginal, then for
every outside assignment

```text
(1/|G|^2) sum_(deleted shapes) a =1.
```

Nonnegativity forces `a<=|G|^2` pointwise.  The syndrome law therefore
attains, rather than merely approaches, the ceiling imposed by any one of
the six deleted-edge constraints.

The independent checker also exhausts the same completion statement over
a toy two-bit group for every syndrome, outside assignment, and cycle edge;
this tests the indexing without attempting the unnecessary `256^6` atom
table.

---

## 3. Affine-coset Parseval and syndrome mixtures

Choose a representative of a coset by placing `sigma_E` at site `0`,
`sigma_O` at site `1`, and zero at the other four sites.  Within one quotient
class `q`, restriction to that coset multiplies each summand by a sign.  The
coefficient of the resulting homogeneous-code character is therefore a
signed sum of `n_q` units and has absolute value at most `n_q`.  Distinct
classes give distinct characters.  Parseval proves

```text
E_(C_sigma) V^2 <=sum_q n_q^2=34884.
```

At the zero coset all phases are positive, so equality holds and the
constant-character coefficient is `n_0=36`; hence `E_(C_0)V=36`.

As a hostile check, I did not stop at the triangle bound.  For every class I
formed the distribution of its two representative phase labels, summed all
ordered within-class phase differences, and applied a length-`65536`
Walsh--Hadamard transform.  This simultaneously computes the second moment
on all affine syndrome pairs.  It gives

```text
minimum second moment =27108,
maximum second moment =34884,
number of maximizers  =1,
second largest value  =32500.
```

Thus the advertised upper bound and its zero-coset equality are confirmed
by a calculation stronger than the one needed for the proof.

If a nonnegative normalized density depends only on the sixteen syndrome
bits, conditioning the fair law on those bits expresses it as a probability
mixture of the coset laws.  Cauchy--Schwarz on each component and then
averaging gives

```text
E a|V| <=sqrt(34884)<729.
```

The conclusion applies to every nonnegative syndrome-measurable mixture,
not only to a single code atom.  It says nothing about densities using
finer shape information.

---

## 4. The all-`r` collision estimate

### 4.1 Partner classification in the address simplex

For the simplex `L={0,e_1,...,e_(n-1)}`, a nonzero translate has intersection
with `L` of size at most two:

```text
t=e_i:        L intersect (L+t)={0,e_i},
t=e_i+e_j:    L intersect (L+t)={e_i,e_j},
weight(t)>2:  L intersect (L+t)=empty.
```

It follows that, for a fixed length-`r` address word `u`, a word `v` whose
label difference from `u` is constant has exactly the alternatives stated
in R-705:

* at least three symbols in `u`: only `v=u`;
* exactly two symbols: `u` and its pointwise swap;
* one symbol: any of the `n` constant words.

Thus (3.2) is a valid upper bound.  The number of length-`r` words using at
most two symbols is exactly

```text
S_r=n+binom(n,2)(2^r-2).
```

### 4.2 Collision summation

There are `h_r^2` actual paired-history address words.  Expanding the
product of the even- and odd-parity partner bounds gives one base partner,
two single-bad terms, and one both-bad term.  After forgetting the history
restrictions, the respective numbers of bad source words are at most

```text
S_r n^r,       S_r n^r,       S_r^2.
```

Summing over source words therefore gives exactly the advertised upper
bound

```text
sum_q n_q^2
 <=h_r^2+2(n-1)S_r n^r+(n-1)^2S_r^2=M_r.
```

This is an upper bound, not an asserted exact collision formula for general
`r`.

### 4.3 Strictness and numerical range

Every matching edge has `r(r-1)` transverse assignments, so

```text
h_r <=[r(r-1)]^r
    =n^r(1-1/r)^r
    <(1/2)n^r.
```

The last inequality follows from `(1-1/r)^r<e^(-1)<1/2`.  Direct
simplification also gives

```text
S_r=n[(n-1)2^(r-1)-n+2] <n^2 2^(r-1).
```

Writing `x=(n-1)S_r/n^r`, we obtain

```text
x<2^(r-1)/r^(2r-6).
```

The ratio of the right-hand side at `r+1` to its value at `r` is

```text
[2/(r+1)^2] [r/(r+1)]^(2r-6)<1,
```

so its maximum for `r>=5` is `16/625<13/500`.  Therefore

```text
M_r/n^(2r)
 <1/4+2(13/500)+(13/500)^2
 =75669/250000
 <1.
```

This proves the strict all-`r` claim without relying on a finite numerical
range.  Independent exact arithmetic reproduces

```text
h_3=168,      h_4=19296,      h_5=3134720,
M_5=14103853788400,
sqrt(M_5)/5^10=0.384564202572539... .
```

At `r=4`, the same formula gives `4354000896>4^16`; the primary correctly
makes no `r=4` assertion.

---

## 5. Rank-one factorization and the two physical quotient points

For a rank-one sign table `Y_x(a,b)=s_x(a)t_x(b)`, every summand of `V`
separates into its row-history and column-history factors.  Summing the two
independent history indices proves

```text
V(Y)=F_P(s)F_Q(t).
```

If the endpoint shapes of `e={p,q}` are left free, fixing their row labels
`(i,j)` and column labels `(k,l)` separates the remaining sum in the same
way.  Hence the conditional Walsh coefficient matrix is literally

```text
B_e[(i,k),(j,l)]=A_e^P(s)[i,j] A_e^Q(t)[k,l],
```

which is `A_e^P tensor A_e^Q`.  Parseval over the two fair deleted shapes
then gives

```text
R_e=||B_e||_F^2
   =||A_e^P||_F^2 ||A_e^Q||_F^2.
```

All rank-one tables used here are legitimate quotient shapes: their
reference entry is one, and the remaining eight signs specify an element
of `F_2^8`.  Rank-one is only a convenient subset of test points, not a
replacement of the honest address cube in the definition of `V` or `R_e`.

My checker computes each `B_e` directly by accumulating all `28224` history
pairs, independently of the tensor formula.  It obtains for the first point

```text
(F_P,F_Q)=(-24,-56),       V=1344,
(R_e)_(e in P)=(37632,37632,37632),
(R_e)_(e in Q)=(63232,63232,63232),
sum_e R_e=302592,
```

and for the second

```text
(F_P,F_Q)=(-24,-24),       V=576,
R_e=9984 for all six edges,
sum_e R_e=59904.
```

It also checks the tensor identity on additional deterministic pseudorandom
rank-one shapes.  Finally,

```text
448(1344-64)-302592=270848,
```

so the proposed inequality (0.14) is genuinely false with the exact stated
margin.

---

## 6. The affine dual cost and its exact scope

The tower property and `E V^2=28224` imply

```text
E R_e=28224
```

for every edge.  A cover

```text
|V|<=c+lambda sum_e R_e
```

therefore has cost `c+169344 lambda`.  Evaluation at the two points above
forces this cost to dominate

```text
L_1(lambda)=1344-133248 lambda,
L_2(lambda)= 576+109440 lambda.
```

The slopes have opposite signs and the intersection is

```text
lambda=1/316,
L_1=L_2=72864/79=922.3291139...>729.
```

For `lambda>=0`, the maximum of the two lines is minimized at this
intersection, proving Proposition 4.1.  If a signed common coefficient were
allowed, `lambda<0` would instead give `L_1(lambda)>1344`, so the same wall
only becomes stronger.

The six cycle edges are one orbit: rotating the sites by one step swaps `P`
and `Q`, while transposing row and column labels preserves `V`, fair measure,
and sends `R_e` to the energy of the rotated edge.  Consequently averaging
any affine cover of the form

```text
c+sum_e lambda_e R_e
```

over this finite action preserves its expected cost and gives the displayed
common-coefficient form.  Thus the calculation excludes this scalar
conditional-energy template even if it was initially written with
edge-dependent coefficients.

It does **not** exclude the true R-701 dual, whose `phi_e` may be an arbitrary
real function of all four outside shapes.  Nor does it exclude nonlinear
functions of the conditional matrices, higher orbit statistics, or the
honest face constraints.  The primary's final firewall draws precisely this
line.

---

## 7. Final hostile checks

The following possible overclaims were explicitly tested and are absent.

* The density ceiling is not used as a bound on arbitrary densities lacking
  a deleted-edge marginal.
* Parseval controls `E V^2` and then `E|V|`; it does not identify the latter
  with the square root.
* Formula `M_r` is an upper collision ledger, not an equality.
* The `r>=5` proof is not silently applied at `r=4`.
* Rank-one factorization is not substituted into the honest polynomial.
* Failure of one dual ansatz is not converted into a primal lower bound.
* A relaxed `a` is not claimed to provide a licensed odd payload `b`.

No counterexample to a stated R-705 theorem was found.  The correct verdict
is therefore **ACCEPT**, with the unrestricted relaxed and honest programs
remaining open exactly as the frozen report says.
