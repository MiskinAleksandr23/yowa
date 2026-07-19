# R-490: independent audit of the R-485 disjoint-address transfer

## 0. Verdict

R-485 contains two different assertions which must not be conflated.

1. Its one-coordinate identities and its critical nontransversal pattern
   are correct.  The factor `N^(-r)`, the tail-kernel reduction, the
   newest-label classification, the finite equality matrix, and the
   odd-triangle obstruction all survive direct audit.
2. The number

   ```text
   q_r=(2r)!/(2^r r^r)>1                             (0.1)
   ```

   is the normalized Perron value of the **positive labeled-occurrence
   majorant**.  It is not a proved eigenvalue, lower bound, or operator
   norm for the signed physical coefficient field of a one-`T`
   hierarchy.

The distinction is exact.  The `r!` label multiplicity in R-485 is not a
combinatorial overcount: those labels are actual address-coordinate
values, and a disjoint nontransversal state has a full
`((2r)!/2^r)`-ary continuation tree.  What is unproved is coherent
transport of the coefficients on that tree.  Thus `q_r>1` is a genuine
physical-support obstruction to a positive/counting proof, but only an
abstract coefficient countermodel, not a physical counterexample to
decay.

The remaining gap is chronological closure.  R-485 reduces a non-all-two
map only when that map is the licensed innermost surviving address
letter.  It does not prove that every non-all-two letter in an arbitrary
rematching word can be moved to that position.  Full complete-grid sums
have an axis-permutation symmetry, so a future symmetrized aggregate
argument is not ruled out; no uniform sector equation establishing such
an iteration is presently certified.

---

## 1. Exact identities independently checked

Let `O=[r] times {0,1}`.  In the quadratic expansion,

```text
(2/N)^r sum_(unordered role edges)
 =N^(-r)sum_(oriented role edges).                  (1.1)
```

Each unordered role tuple has exactly `2^r` orientations, so (1.1) is
exact.  On the disjoint sector the right side is a sum over injections
`phi:O hookrightarrow [r]^d`.

Write

```text
phi(x)=(theta(x),psi(x)),
theta:O->[r],       psi:O->[r]^(d-1).                (1.2)
```

Then

```text
phi injective
 iff psi|_(theta^(-1){j}) is injective for every j.  (1.3)
```

This is immediate by comparing the first address coordinate.  If
`pi=ker psi` is nontrivial under (1.3), every block of `pi` has distinct
`theta` labels and hence size at most `r`.

For `v=|pi|` and

```text
t=#{B in pi:|B|=r},                                  (1.4)
```

centering the block line functions and applying the R-478 canonical
injection bound gives

```text
O(N_tail^((v+t)/2-r)).                               (1.5)
```

The degree ledger is exhaustive:

```text
t=0: v<=2r-1,       exponent<=-1/2;
t=1: v<=r+1,        exponent<=1-r/2;
t=2: v=2,           exponent=2-r.                   (1.6)
```

Thus every nonglobal tail kernel is a certified lower-`v` remainder.
The argument allows a tail block to contain both occurrences of one
target role; (1.3) then makes their newest row labels distinct, so it is
a bounded lower-Hoeffding payload rather than a loop gap.

For globally distinct tails, let `n_j=|theta^(-1){j}|`.  The fiber sums
factor into the exact injective polynomials

```text
P_F=N_tail^(-|F|/2)
    sum_(z:F hookrightarrow W_tail)product_(x in F)J_(z(x))f_x.
                                                               (1.7)
```

The newest row limit therefore has the following verified classification.

- A constant `theta` transfers the same state and the `r` constants give
  `r^(1-r)` after the row normalization `r^(-r)`.
- If `2<=|im theta|<=r-1`, the proper slab marginal makes the result the
  product of the moments of the `P_F`.  A singleton factor is zero; with
  no singleton every degree is at most `2r-2`.
- If `theta` is surjective and `(n_j)!=(2,...,2)`, some `n_j=1`.  If all
  fibers are at most `r-1`, the certified singleton-role estimate applies.
  If a fiber is at least `r`, the only possible compositions are

  ```text
  (r+1,1,...,1),       (r,2,1,...,1),                (1.8)
  ```

  exactly the two R-457 heavy cases.
- If every `n_j=2`, the output is exactly the top interaction of `r`
  centered oriented quadratic polynomials.  Their two payloads retain
  their different outer histories; no scalar rematching is licensed.

This verifies the one-depth equation of R-485.  It does not verify an
iteration through an already formed quadratic top interaction.

---

## 2. Critical rematching pattern

Write the role occurrences as `a_i,b_i`, and put

```text
P_0={{a_i,b_i}:i in Z/rZ},
Q_1={{b_i,a_(i+1)}:i in Z/rZ},                      (2.1)

Q_2={{a_0,a_1},{b_0,b_1}}
    union {{a_i,b_i}:2<=i<=r-1}.                    (2.2)
```

Both `Q_1` and `Q_2` are perfect matchings.  They share no edge, so the
map

```text
x |-> (Q_1-label of x,Q_2-label of x)                (2.3)
```

is injective.  Hence (2.1)--(2.2) has exactly `2r` distinct complete
addresses and survives R-478.

A simultaneous two-transversal coloring would have to color the
endpoints of every edge of `P_0,Q_1,Q_2` oppositely.  The cycle

```text
a_0 -- b_0 -- a_1 -- a_0                            (2.4)
```

uses one edge from each matching and has odd length.  Therefore no such
coloring exists.  Appending any further address coordinate preserves
both the injectivity in (2.3) and the odd cycle.  This is a genuine
disjoint physical occurrence outside the R-479 transversal Gram
catalogue, not a colliding pattern.

---

## 3. Finite transition count

An all-fiber-two label map is a perfect matching of `O` followed by a
bijection of its `r` edges with `[r]`.  Therefore

```text
n_r=|mathcal M_r|=r!(2r-1)!!=(2r)!/2^r.             (3.1)
```

If `S` is the partial matching of endpoint pairs not yet separated by
the processed address coordinates and `|S|=k`, appending a new matching
retains `ell` old edges in

```text
K_(k,ell)=binom(k,ell)r!
 sum_(j=0)^(k-ell)(-1)^j binom(k-ell,j)
 (2(r-ell-j)-1)!!                                   (3.2)
```

ways.  This follows by forcing the `ell` retained edges and applying
inclusion--exclusion to the other `k-ell`.  Every row sum is `n_r`.
The disjoint state is `k=0`, and

```text
K_(0,0)=n_r.                                         (3.3)
```

The parity-constraint state reached by (2.4) is likewise absorbing, so
the combined disjoint occurrence automaton has a self-loop of multiplicity
`n_r`.  Hence its positive counting radius is exactly `n_r`, and
`n_r/r^r>1`; at `r=5` the ratio is `113400/3125=36.288`.

There is no missing division by `r!` in (3.1)--(3.3).  Relabeling a
matching changes the actual coordinate value in the word address.
Different histories give different oriented word maps; passage to
unordered role pairs or to vertex unions has multiplicity bounded only
by a constant depending on `r`, not by an exponential factor in depth.

---

## 4. What the Perron value does and does not prove

Let `mathcal T` be backward summation over the all-two alphabet on bounded
history fields:

```text
(mathcal T c)(w)=sum_(theta in mathcal M_r)c(w theta). (4.1)
```

Then

```text
||mathcal T||_(ell_infinity)=rho(mathcal T)=n_r.      (4.2)
```

On the free `ell_2` history tree, the corresponding append operator has
norm `sqrt(n_r)`, which is strictly below `r^r` because
`mathcal M_r` is a proper subset of the `r^(2r)` maps `O->[r]`.  Neither
norm is by itself the physical transfer norm.  The endpoint is an
`ell_1` evaluation of one depth-dependent signed coefficient field, and
no certified identity bounds its unnormalized `ell_2` norm recursively.

The diffuse counterfield in R-485 is internally consistent with the
known Boolean bounds.  On the invariant subtree set

```text
c_a=(r^r/n_r)^a.                                    (4.3)
```

Then the exactly normalized sum is one, while the squared physical
coefficient energy is

```text
n_r^a r^(-2ra)c_a^2=n_r^(-a).                       (4.4)
```

The fixed multiplicity incurred when histories are collected into
squarefree Walsh sets does not change this conclusion.  With nonnegative
coefficients summing to one, the associated homogeneous Walsh polynomial
also has `L_infinity` norm at most one.  Thus R-483's Parseval and
bounded-polynomial identities do not expose an arithmetic contradiction.

However, (4.3) is an assigned coefficient field.  R-485 does not build a
single mixing transformation whose chronological correlations realize
it.  The coarse matrices (3.2) and the parity automaton record support,
not coefficient evolution.  Consequently

```text
q_r>1
```

is a genuine obstruction to every positive absolute-value majorant, but
is not a physical nondecay theorem.

---

## 5. Exact remaining gap

In the R-161 operator notation, let `A` denote an all-two letter and `H`
a non-all-two letter.  The licensed innermost calculation controls

```text
A H C,
```

because the innermost surviving letter is `H`.  It does not control

```text
H A C.                                               (5.1)
```

After the inner `A` limit, the two atomic factors in each quadratic role
have different moving outer histories.  Reapplying the one-row formula
would exchange chronological limits.  R-172 eliminated the analogous
single-cell `HM` term in R-161 by a dynamic arbitrary-face identity; no
such identity is known for the pair top form.

The unrestricted complete-grid polynomial is symmetric under permutation
of its address axes.  A sector summed over all placements of a prescribed
multiset of letter classes also has a finite permutation symmetry.  This
leaves a possible aggregate strategy: symmetrize the location of a bad
letter before putting it innermost.  What is missing is a uniform equation
showing that the resulting exponentially many class-filtered sectors are
controlled by the R-478/R-446 bounds without reintroducing moving
top-synergy tests.  Marked-history symmetry alone does not supply that
equation.

**Audited status.**  R-485 is valid after reading every occurrence of
``transfer spectrum'' as the spectrum of the complete positive occurrence
majorant.  Its exact identities and critical odd-triangle state stand.
Its `q_r>1` value is not a one-`T` coefficient spectral radius, and the
counterfield is not a dynamical counterexample.  The disjoint endpoint
remains open at the chronological `HA`/symmetrized-axis closure step.
