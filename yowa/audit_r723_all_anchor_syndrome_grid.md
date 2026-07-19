# Independent hostile audit of R-723: all-anchor syndrome grids

## 0. Verdict

The frozen R-723 primary is accepted, with one material scope
qualification and one cosmetic defect.

The construction is exact for every fixed `n>=3` and every real signed
`rho in [-1,1]`.  Independent regeneration confirms:

```text
open (n-1) by (n-1) corner iid fair;
every one of the 2n lines pure-top with coefficient rho;
every one of the n^2 deleted crosses pure-top with coefficient rho^2;
product_i r_i=product_j c_j pointwise.               (0.1)
```

For `n=3`, this is the claimed simultaneous ledger of six complete line
laws and nine complete four-cell cross laws, including `rho=-1,0,+1`.
The all-arity circuit proof is correct.

The qualification is that “positive law” cannot mean a strictly positive
or full-support law on the whole cell cube.  With

```text
t=|rho|,       s=sign(rho), with s=1 at rho=0,        (0.2)
```

the construction always has

```text
product_(i,j) X_ij=s^n.                              (0.3)
```

For `|rho|<1`, its support is exactly that one parity half of the cell
cube.  It is strictly positive **on that half**, and zero on the other
half.  The primary never says “strictly positive” or “full support,” so
its stated nonnegative feasibility verdict remains correct; it must not be
upgraded silently to the full-support conclusion of a different stress.

The cosmetic defect is a duplicated display line labelled `(4.4)` in the
frozen primary.  It does not affect the argument.

Finally, the one-transformation firewall is correct and is sharpened by
R-724.  A physical ordered R-099 grid has

```text
E(r_i c_j)=<h_i,h_j>,
M-rho^2 J=Gram(h_i-rho g)>=0.                        (0.4)
```

The R-723 scalar law sets `M=rho^2J`, which passes this necessary Gram
test, but it constructs neither the full-state responses `h_i` nor their
common off-diagonal provenance.  In a physical grid, all nine equalities
would force `h_i=rho g` in all three roles.  R-723 does not prove that
response-purity statement and is not a one-`T` counterexample or a solution
of the multiple-mixing problem.

---

## 1. Frozen provenance and independent rerun

The frozen primary manifest records

```text
1b189a83ef12dfba8047903ccc69d60c0ae8c5ab583a2e9ad545a81146d435a2
    all_anchor_syndrome_grid_r723.md,
3105cc0e747d235064756229eebb41cdc5155e93f0d909b1689353bc7da426b7
    verify_r723_all_anchor_syndrome_grid.py.           (1.1)
```

Both hashes match.  The frozen primary checker was rerun independently and
passed all of its exact rational tests.

The audit checker below does not import the primary checker.  It assigns a
probability directly to each of the `512` sign grids at `n=3`, reconstructs
all `512` Walsh moments, and separately regenerates the `F_2` incidence
ranks through `n=12`.

---

## 2. Signed syndrome law

For a syndrome vector `U`, the frozen construction uses

```text
nu=t delta_((s,...,s))+(1-t)Unif{u:product_i u_i=s^n}. (2.1)
```

For every index set `I subset [n]`, its exact moment is

```text
m(I):=E product_(i in I)U_i
 =1                         if I is empty,
 =t s^|I|                   if 0<|I|<n,
 =s^n                       if I=[n].                (2.2)
```

This is worth stating explicitly.  The **uniform parity component** has
fair-product proper marginals, but `nu` itself generally does not: its
nonempty proper moments in (2.2) are nonzero when `t>0`.  The primary uses
only the one-coordinate mean

```text
m({i})=ts=rho                                      (2.3)
```

and the deterministic total parity.  It never incorrectly assigns product
proper marginals to `nu`.

At `n=3`, the atom at `(s,s,s)` has mass `(1+3t)/4`, and each of the three
two-flip atoms has mass `(1-t)/4`.  These weights are correct for both
signs.  They specialize to the even-parity uniform law at `rho=0`, the
point mass `+++` at `rho=1`, and the point mass `---` at `rho=-1`.

Independent copies `R,C~nu` obey

```text
product_i r_i=product_j c_j=s^n,
E r_i=E c_j=rho,
E r_i c_j=rho^2.                                    (2.4)
```

The last equality uses independence of the two syndrome **vectors**; no
independence of coordinates within either vector is asserted.

---

## 3. The cell lift is a bijection onto one parity half

Given the open corner `A`, row syndromes `R`, and column syndromes `C`, the
primary formulas determine all boundary cells.  Conversely, a completed
grid determines `A` as its literal open corner and determines `R,C` as its
row and column products.  The only compatibility equation is

```text
product_i r_i=product_(i,j)X_ij=product_j c_j.       (3.1)
```

It follows that, when `|rho|<1`, the lift is a bijection

```text
{+-1}^((n-1)^2) times H_(n,s) times H_(n,s)
  <-> {x in {+-1}^(n^2):product_(i,j)x_ij=s^n}.      (3.2)
```

The dimensions agree:

```text
(n-1)^2+(n-1)+(n-1)=n^2-1.                          (3.3)
```

Every source point in (3.2) has positive mass for `|rho|<1`, proving the
support statement in the verdict.  At `|rho|=1`, only the prescribed
all-`s` syndrome pair remains and the support has `2^((n-1)^2)` points.

For an arbitrary cell grid `x`, its exact probability under the
construction is therefore

```text
P(X=x)=2^(-(n-1)^2) nu(R(x))nu(C(x)),                (3.4)
```

with the right side zero unless (0.3) holds.  The independent checker uses
(3.4), rather than the forward sampler in the primary checker.

---

## 4. Complete line and deleted-cross Walsh laws

### 4.1 Lines

Condition on the syndrome vectors.  In every line, `n-1` cells are iid
fair signs and the remaining cell completes their product to the prescribed
one-coordinate syndrome.  This is immediate for the first `n-1` rows and
columns.  For the last row, the `n-1` open column blocks are disjoint; for
the last column, the open row blocks are disjoint.  Thus every line has
the full Walsh table

```text
E chi_I(line)=1       if I is empty,
                 rho if I is the full line,
                 0   otherwise.                     (4.1)
```

Fourier inversion gives exactly

```text
2^(-n)(1+rho product_k x_k)                          (4.2)
```

for both signs and all endpoints.  The nonzero proper syndrome moments in
(2.2) do not enter (4.1), because each proper cell selection leaves a fresh
open sign.

### 4.2 The all-arity circuit

Let `V=F_2^(n-1)` and

```text
v_i=e_i  (i<n-1),       v_(n-1)=sum_(i<n-1)e_i.      (4.3)
```

The open-sign mask of cell `(i,j)` is `v_i tensor v_j`.  The vectors
`v_0,...,v_(n-1)` form a circuit: their full sum is zero and deletion of
any one leaves a basis.

At anchor `(a,b)`, the remote cross masks are

```text
v_a tensor v_j  (j!=b),       v_i tensor v_b (i!=a). (4.4)
```

Suppose a selected subfamily sums to zero.  In the bases obtained by
deleting `v_b` and `v_a`, write the two arm sums as `x` and `y`.  Then

```text
v_a tensor x=y tensor v_b.                           (4.5)
```

If this tensor is zero, both selected subfamilies are empty.  Otherwise,
over `F_2` equality of nonzero simple tensors gives `x=v_b` and `y=v_a`.
The circuit expansion of each missing vector uses every vector in the
corresponding deleted basis.  Hence the whole remote cross is the unique
nonempty dependency.  Its rank is exactly `2n-3`.

Averaging over the open signs now gives the complete cross table

```text
E chi_I(cross)=1       if I is empty,
                  rho^2 if I is the full 2(n-1)-cell cross,
                  0     otherwise.                  (4.6)
```

The full character is `r_a c_b`, so (2.4) supplies its value.  This proves
the full law `2^(-2(n-1))(1+rho^2 product y)`, including all proper
marginals, rather than merely its top moment.

The same rank calculation also proves that two distinct cells are fair
independent: two distinct nonzero simple masks over `F_2` are linearly
independent.

### 4.3 A scalar-star strengthening

If the anchor cell is restored, the complete row and complete column
generate the two-dimensional dependency space of the `2n-1` star masks.
Thus the only nonzero star characters are

```text
empty,       full row,       full column,
full row symmetric-difference full column.           (4.7)
```

Their moments are `1,rho,rho,rho^2`.  Hence the binary cell-star density is

```text
2^(-(2n-1))(1+rho R_a)(1+rho C_b).                   (4.8)
```

So R-723 actually has conditional independence of the two **binary parity
arms** given the binary anchor cell.  This strengthening still does not
identify the full-state kernels required by one-transformation provenance.

---

## 5. Exact `n=3` full Walsh ledger

The mask map from the nine cells to `F_2^4` has rank four and kernel
dimension five.  Its `32` zero-mask characters are indexed by a row subset
`I` and column subset `J`, modulo

```text
(I,J)~(I^c,J^c),                                    (5.1)
```

because the product of all row characters equals the product of all column
characters.  Their moments are

```text
m(I)m(J),                                            (5.2)
```

with `m` from (2.2).  Every other one of the `512-32=480` Walsh
characters has moment zero.

For a generic positive `rho=t in (0,1)`, the complete count is

```text
moment 0:       480 characters,
moment 1:         2 characters,
moment t:        12 characters,
moment t^2:      18 characters.                     (5.3)
```

For a generic negative `rho=-t`, it is

```text
moment 0:       480 characters,
moment +1:        1 character,
moment -1:        1 character,
moment +t:        6 characters,
moment -t:        6 characters,
moment +t^2:      9 characters,
moment -t^2:      9 characters.                     (5.4)
```

At `rho=0`, only the empty character and the fixed full-grid parity have
moment one; the other `510` moments vanish.

The requested local catalogue is embedded correctly in this larger law:
the six line characters have moment `rho`, the nine deleted crosses have
moment `rho^2`, every proper line/cross character vanishes, and the open
four-cell corner has all `15` nonempty moments zero.  The additional
moments in (5.3)--(5.4) are allowed global syndrome correlations, not
extra conclusions of R-099 or R-510.

---

## 6. R-510 and one-`T` provenance firewall

The static phrase “nine deleted-square scalar moments” is harmless only
with the typing stated in the primary.

* At a physical intersection `(i,i)`, the two arms use the same rerooted
  kernel.  These three diagonal entries are literal R-510 norm squares.
* At `(i,j)` with `i!=j`, the arms use different rerooted kernels.  These
  six entries are mixed-anchor coefficients, not positive squares of one
  response.
* One ordered R-099 grid does license all nine forms simultaneously, but
  R-724 identifies their values as `<h_i,h_j>`, not automatically
  `rho^2`.

For a centered sign `g`, write

```text
h_i=rho g+v_i,       v_i perpendicular g.            (6.1)
```

Then a genuine one-`T` grid must satisfy

```text
E(r_i c_j)=rho^2+<v_i,v_j>.                          (6.2)
```

The R-723 target `rho^2` at all nine positions would therefore imply
`v_i=0` from the three diagonal entries, after which the six off-diagonal
equalities follow automatically.  The finite cell sampler neither starts
from a cluster joining `lambda` nor constructs the functions `h_i`; it
cannot prove (6.1) with `v_i=0` for a hypothetical bad row.

Conversely, its static scalar matrix `rho^2J` violates no Gram or circuit
condition.  This is why R-723 is a valid finite feasibility stress and not
a provenance counterexample.  No limit exchange, common moving source,
off-diagonal sequence, or mixing transformation is hidden in the cell
lift.

---

## 7. Audit conclusion

Subject to “positive” meaning a nonnegative probability law rather than
full support, the frozen theorem and checker are correct.  The exact
surviving statement is

```text
finite all-anchor scalar line/cross catalogue
 + signed endpoints + iid open corner + parity circuit
 -> feasible for every rho in [-1,1],

but

finite static feasibility
 -/-> simultaneous full-state R-510 kernels
 -/-> one-T off-diagonal provenance
 -/-> response purity or a multiple-mixing conclusion.          (7.1)
```

The audit makes no edit to the frozen primary.

---

## 8. Reproducibility

The independent checker is

```text
verify_audit_r723_all_anchor_syndrome_grid.py.
```

It verifies the frozen hashes, reconstructs the `n=3` law directly from
the inverse weight formula (3.4), exhausts all `512` cell states and all
`512` Walsh characters at signed rational probes and endpoints, checks the
exact line/cross/star tables and support sizes, and regenerates the circuit
ranks for `3<=n<=12`.  It also enforces the strict-positivity and
one-transformation scope firewalls in this audit.
