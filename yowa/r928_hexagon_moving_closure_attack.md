# R-928: the determinant hexagon orients into one replica

## 0. Verdict

**THE ROOT-FREE THREE-ROW HEXAGON REMOVES THE R-919 READER DEFECT, BUT
IT DOES NOT SURVIVE THE R-883 TRIANGULAR LIMIT AS A RELATION BETWEEN
THREE CONDITIONAL REPLICAS / AFTER ANY TWO ROWS ARE FROZEN, EVERY ONE
OF THE SIX MOVING HEXAGON FACTORS IS A FIXED CYLINDER OF THE SINGLE ROW
CHOSEN LAST / IN FACT THE THREE FORMAL ROW BLOCKS BECOME THREE FUNCTIONS
OF THAT SAME REMOTE PAIR AND THEIR PRODUCT IS THE INTERNAL PARITY
IDENTITY `1` / R-883 THEREFORE MAKES IID COPIES OF THE WHOLE PARITY
VECTOR, NOT INDEPENDENT COPIES OF ITS THREE COMPONENTS / REVERSING THE
ORDER ONLY CHANGES WHICH ROW ABSORBS THE HEXAGON, WHILE A SIMULTANEOUS
ORDER WOULD REQUIRE THE UNAVAILABLE MOVING-CYLINDER UNIFORMITY / IN THE
LEGAL LAST-ROW-FIRST, SKELETON-LAST ORDER, ORDINARY MIXING DRIVES THE
ONE-SITE HEXAGON LAW TO THE UNIFORM EVEN-PARITY LAW, WHOSE TV DISTANCE
FROM THE PRODUCT LAW IS `1/2` / ITS COMPLETE PROCESS STILL HAS A UNIFORM
ZERO-ENTROPY FIXED-PALETTE BOUND, SO TIME BLOCKING DOES NOT REPAIR THE
TYPING / THE SAME ONE-LAST-ROW ORIENTATION HOLDS FOR EVERY FULL-RANK
`s+1` COFACTOR CYCLE / AN EXACT TRANSVERSAL, RELATIVELY-WEAK-MIXING (OR
ORIGINAL-`T`) SPATIALIZATION WOULD FORCE `theta=1`, BUT THAT
SPATIALIZATION IS PRECISELY OPEN / NO `G_2`, NO `G_s`, AND NO MULTIPLE-
MIXING THEOREM OR COUNTEREXAMPLE IS PROVED.**

R-924/R-927 supplied the exact root-free Laurent cycles.  The question
here is whether the absence of a reader defect lets one retain the first
such cycle through the already audited R-883 triangular conditional-iid
compiler.  The answer for that compiler is exact and negative: the cycle
has the wrong **replica typing**.  This is stronger than merely saying
that some shift moves.  Once the last row is chosen, the whole completed
cycle is a cylinder of its one remote graph point.

The positive output is a very small remaining lemma.  The hexagon route
would close `G_2` if one could spatialize its three row blocks
transversally in three conditional-replica sigma-fields and at the same
time rule out a finite-period phase in their ratio extension.  Neither
part follows from fixed-window weak graph convergence.

---

## 1. The signed determinant hexagon

Let `F,G` be fixed fair centered signs and write

```text
H_j(t)=F(a_j+t)G(b_j+t),             d_j=b_j-a_j.       (1.1)
```

Here `F(t)=F o T^t`, and similarly for `G`.  For three rows `i,p,q`, put

```text
Delta_(r,s)(z)=z^(a_r+b_s)+z^(a_s+b_r).                (1.2)
```

The `2 x 3` cofactor relation gives, for every common translate `u`,

```text
C_i(u) C_p(u) C_q(u)=1,                                (1.3)

C_i(u)=H_i(u+a_p+b_q) H_i(u+a_q+b_p),
C_p(u)=H_p(u+a_i+b_q) H_p(u+a_q+b_i),
C_q(u)=H_q(u+a_i+b_p) H_q(u+a_p+b_i).                  (1.4)
```

This is the R-924 root-free hexagon.  If `d_p!=d_q`, then

```text
Delta_(p,q)(z)
 =z^(a_p+a_q+d_p) (1+z^(d_q-d_p)),                    (1.5)
```

up to interchanging `p,q`.  Thus the block belonging to a later row `i`
is a two-time increment with the fixed nonzero gap `d_q-d_p` once `p,q`
have been frozen.

Full physical separation implies `|d_j|->infinity`.  Consequently a fixed
gap can occur only finitely often, and after fixing distinct sufficiently
late `p,q`, every still later `i` may be assumed to make all three
binomial cofactors nonzero.

---

## 2. Exact one-last-row reindexing

Freeze `p,q` and choose `i` last.  Set

```text
y_1=T^(a_i)x,                  y_2=T^(b_i)x.             (2.1)
```

For a function `A` on `X`, write `A_r(y)=A(T^r y)`.  Directly reindexing
(1.4) gives three fixed functions on `X x X`:

```text
c_i(y_1,y_2)
 =[F_(u+a_p+b_q) F_(u+a_q+b_p)](y_1)
  [G_(u+a_p+b_q) G_(u+a_q+b_p)](y_2),                  (2.2)

c_p(y_1,y_2)
 =[F_(u+a_p+b_q) G_(u+b_p+b_q)](y_1)
  [F_(u+a_p+a_q) G_(u+b_p+a_q)](y_2),                  (2.3)

c_q(y_1,y_2)
 =[F_(u+a_q+b_p) G_(u+b_q+b_p)](y_1)
  [F_(u+a_q+a_p) G_(u+b_q+a_p)](y_2).                  (2.4)
```

Every offset on the right depends only on the two frozen rows.  Moreover

```text
c_i(y)c_p(y)c_q(y)=1             for every y in X x X. (2.5)
```

Indeed the two `F` values in (2.2) on `y_1` occur once more in (2.3) and
(2.4); the two `G` values in (2.2) on `y_2` do the same; the remaining
`G_(u+b_p+b_q)(y_1)` and `F_(u+a_p+a_q)(y_2)` each occur twice.

Equation (2.5) is not a consequence of a limiting joining.  It is a
formal sign identity on an arbitrary pair `(y_1,y_2)`.  On the original
graph point (2.1), equations (2.2)--(2.4) equal (1.4).  Hence the three
objects which were labelled by the physical rows `i,p,q` have all become
functions of the **same** last remote point.

This is the precise distinction from the desired typing:

```text
what the legal limit retains:       (c_i(Y_l),c_p(Y_l),c_q(Y_l));
what cycle collapse would need:      (c_i(Y_1),c_p(Y_2),c_q(Y_3))
                                      together with product =1. (2.6)
```

The second line is not obtained by relabelling the first.

### Corollary 2.1 (R-883 retains only iid parity vectors)

Put the three functions (2.2)--(2.4) into the fixed determining catalogue
after `p,q` are frozen.  The R-883 compiler may choose arbitrarily many
later rows `i_l` so that their remote pairs `Y_l` are iid conditional on
the root.  It then gives conditionally iid **vectors**

```text
V_l=(c_i(Y_l),c_p(Y_l),c_q(Y_l)),
product_(r=1)^3 (V_l)_r=1.                              (2.7)
```

It gives no independence between the three coordinates inside `V_l`.
The elementary law

```text
V_l=(U_l,V_l',U_l V_l'),
```

with fresh independent fair `U_l,V_l'`, is the sharp type firewall:
the vectors are iid, every vector has product one, and a transversal
product using three different vector labels is fair rather than one.

---

## 3. Every triangular order has the same failure

The cofactor dependency graph is complete.  The polynomial multiplying
row `j` is computed from all the other rows.  To make the block of row
`j` a fixed R-883 cylinder before selecting row `j`, every other row would
have to be frozen first.  No linear order can satisfy this for more than
one of the three rows.

More concretely:

1. **Freeze `p,q`, then send `i`.**  This is legal and gives Section 2:
   the whole hexagon is internal to `Y_i`.
2. **Choose another row last.**  Permuting `i,p,q` gives the identical
   calculation with that row's remote pair absorbing all six factors.
3. **Take many last rows over one frozen skeleton.**  This gives iid
   copies of the whole vector (2.7), not a cross-replica identity.
4. **Afterwards move a skeleton row.**  The functions (2.2)--(2.4) now
   move in the already constructed replica coordinates.  R-883 has no
   uniformity in that new variable, so the second limit cannot be inserted
   into the first fixed catalogue.
5. **Move all three rows simultaneously.**  Weak graph convergence tests
   fixed cylinders.  Every cofactor block changes with two other rows and
   has exact endpoint reuse.  A simultaneous passage is exactly the new
   moving-cycle closure one is trying to prove, not a consequence of the
   triangular compiler.

Choosing a different triangular order for each of the three blocks also
does not help.  The resulting objects live in three different limiting
couplings; there is no common probability space on which their product is
the finite-stage identity (1.3).

Thus the two iterated limits do not commute:

```text
frozen skeleton -> last graph row       fixed, but one-replica;
three replica blocks -> moving skeleton desired, but unsupported. (3.1)
```

This obstruction is root-free: no `J=FG` reader has to be adjoined, and
there is no collider/root-enlargement issue.  What remains is the moving
transversal typing itself.

---

## 4. Mixing drives the legal limit to parity, not product

There is a sharper `s=2` conclusion.  For fixed `p,q`, let the last row
`i` tend to infinity.  Since `|d_i|->infinity` and `T` is mixing,

```text
(T^(a_i)x,T^(b_i)x)_*mu ->mu tensor mu.                 (4.1)
```

Hence the one-site law of the literal hexagon blocks tends to the law of
`(c_i,c_p,c_q)` under `mu tensor mu`.

Now choose frozen skeleton pairs `(p_k,q_k)` increasingly far down the
tail with

```text
|d_(p_k)|, |d_(q_k)|, |d_(p_k)-d_(q_k)| ->infinity.     (4.2)
```

Such pairs always exist because `|d_j|->infinity`: after choosing `p_k`,
choose a later `q_k` with `|d_(q_k)|>|d_(p_k)|+k`.

Let

```text
r_F(h)=int F (F o T^h) dmu,
r_G(h)=int G (G o T^h) dmu,
r_FG(h)=int F (G o T^h) dmu.                            (4.3)
```

From (2.2)--(2.4) and independence of the two product coordinates,

```text
E c_i =r_F(d_p-d_q) r_G(d_p-d_q),
E c_p =r_FG(d_p)^2,
E c_q =r_FG(d_q)^2,                                    (4.4)
```

with harmless sign reversal in (4.3) under the opposite Koopman
convention.  Centering and mixing make all three quantities tend to zero
along (4.2).  Since `c_i c_p c_q=1`, every pair moment equals the remaining
first moment.  Therefore

```text
Law(c_i,c_p,c_q) -> uniform law on
 {(+,+,+),(+,-,-),(-,+,-),(-,-,+)}.                    (4.5)
```

The product of the three marginal laws tends to the uniform law on all
eight sign triples.  Consequently

```text
TV(Law(c_i,c_p,c_q), product of its marginals) ->1/2.   (4.6)
```

Thus ordinary mixing, in this fully legal order of limits, produces the
maximally nonproduct even-parity law.  It does not approximate the
transversal product needed in R-924 Theorem 5.2.

This is a firewall, not a counterexample to triple mixing.  The three
`c`'s are moving block readers created by reindexing one exact hexagon;
they are not three separated fixed observables at the original physical
times.

---

## 5. Zero entropy does not tensorize the parity defect

Let `P=sigma(F,G)`, a fixed finite partition.  For fixed `p,q`, the
complete process

```text
C(t)=(c_i(t),c_p(t),c_q(t))                              (5.1)
```

on `(X x X,mu tensor mu,T x T)` uses at most twelve translates of `P`
at each time.  An `N`-block is therefore contained in at most twelve
translated length-`N` name intervals, uniformly in all signed centres:

```text
H(C_[0,N)) <=12 H(P_[0,N))=o(N).                        (5.2)
```

The product system is mixing and zero entropy whenever `T` is.  By taking
`p,q` far enough in (4.2), its one-site law can be made arbitrarily close
to the two-bit even-parity law (4.5), while (2.5) remains exact for every
time translate and (5.2) remains uniform.

There is no entropy contradiction.  The two bits visible at one site are
stored with sublinear temporal complexity.  Turning the fixed one-site
TV gap (4.6) into a linear block-information gap would require exactly
the temporal-redundancy deficit already isolated in R-914/R-916; the
hexagon supplies no such deficit.

The orders involving the block length are therefore also exhausted:

```text
N fixed -> rows late:       legal, but gives one-replica parity cylinders;
rows fixed -> N late:       block entropy is o(N), so no linear release;
N and rows jointly late:    needs a uniform moving-cylinder estimate not
                            present in mixing or R-883.                (5.3)
```

---

## 6. `s+1` cofactors also orient into the last `s`-tuple

Fix `s>=2` and `s+1` rows.  Assume first that the `s x (s+1)` Laurent
matrix has full rank and use the R-924 cofactor vector.  Choose any row
`ell` last and freeze the other `s` rows.  A determinant occurrence in
the coefficient of row `j` is indexed by a bijection

```text
sigma:{1,...,s}->{all rows except j}.                   (6.1)
```

The corresponding shifted packet factor has shift

```text
t_sigma=sum_(a=1)^s n_(a,sigma(a)).                     (6.2)
```

If `j=ell`, its color-`a` reader is a fixed translate of
`y_a=T^(n_(a,ell))x`.  If `j!=ell`, the bijection assigns the last row
`ell` one color `b`; subtracting `n_(b,ell)` from (6.2) leaves a sum made
only from frozen rows.  Every color reader in this packet factor is
therefore a fixed translate of the single coordinate
`y_b=T^(n_(b,ell))x`.

If equal determinant exponents cancel modulo two, there are only finitely
many permutation/cancellation patterns.  Thin the last-row sequence so
that the pattern and one representative occurrence for every surviving
monomial are fixed.  The preceding reindexing then still uses a fixed
finite cylinder catalogue on

```text
Y_ell=(T^(n_(1,ell))x,...,T^(n_(s,ell))x).              (6.3)
```

Thus every one of the at most `(s+1)s!` packet factors, including those
formally labelled by the frozen rows, is a function of the **same** last
remote `s`-tuple.  The exact cofactor product passes to the one-row graph
cluster as

```text
product_(j=0)^s c_j(Y_ell)=1.                           (6.4)
```

For collision-free formal determinant expansions, (6.4) is already a
pointwise identity on arbitrary `X^s`.  Combinatorially, each occurrence
is a map from the `s+1` row labels to the `s` colors with exactly one
color repeated; the two possible distinguished rows carrying that color
give the cancelling pair.  The thinning argument above is enough for the
general specialized full-rank case.

The R-883 compiler consequently supplies iid copies of the whole vector

```text
(c_0(Y_l),...,c_s(Y_l)),                                 (6.5)
```

not independence of `c_j` across `s+1` different replica labels.  The
finite even-parity law on `s+1` signs is again an exact type firewall: it
has product one and every proper sign marginal is uniform, while iid
copies of the whole vector impose no transversal identity.

This section concerns the nonzero full-rank `s+1` cofactor cycle.  In a
rank-deficient tail R-924 may use a shorter `r+1` minor relation; accidental
rank relations can add further identities, but they do not turn fixed-
window triangular convergence into transversal conditional independence.
No claim that the `s=2` one-site parity limit (4.5) follows at higher
arity is made: a cofactor block can contain more than `s` time readers,
so mixing through order `s` does not control all of its moments.

The uniform entropy shadow does extend.  A full cofactor cycle contains at
most `(s+1)s!` packet factors and each packet uses `s` fixed sign readers,
so its complete reindexed vector process obeys

```text
H(C_[0,N)) <=s(s+1)s! H(P_[0,N))=o(N),                 (6.6)
```

uniformly in the signed cofactor offsets.

---

## 7. The exact remaining hexagon lemma

The smallest useful root-free statement is not another algebraic cycle.
It is a typing and spatialization theorem.

### `G_hex-transversal-spatialization`

For a strict fair-sign packet tail, spatialize one nonzero three-row
cofactor hexagon on a stationary common-root system so that:

1. its three complete row processes have identical conditional kernels
   and are conditionally independent over the root;
2. the block `C_j` in (1.4) is measurable in the **`j`-th row replica**,
   and `C_i(u)C_p(u)C_q(u)=1` holds for every integer `u` on that one
   common realization;
3. the two-replica ratio factor has no nonconstant finite-period component
   (it suffices that the realization is relatively weakly mixing over the
   mixing root, or that the ratios are readers on the original mixing
   `T`).

These hypotheses force `theta=1`.  Indeed conditional independence and
the exact product give

```text
1=product_(j in {i,p,q}) |E[C_j(u)|root]|,              (7.1)
```

so every block has a point-mass conditional law.  The mobile-row
polynomial (1.5) is a translate of `1+z^L`, `L=d_q-d_p!=0`.  Equality of
the complete row kernels transfers it to two replicas; their ratio `R`
obeys

```text
R_(t+L)=R_t.                                            (7.2)
```

Clause 3 makes `R` constant.  Conditional iid excludes constant `-1` and
constant `+1` forces the conditional row kernel to be a point mass.  The
off-diagonal packet Gram is then one, contradicting `0<theta<1`.

R-883 proves clause 1 only for fixed cylinders.  Section 2 shows that when
the actual hexagon cylinders are retained by its legal triangular order,
clause 2 is replaced by an internal identity in one replica.  Even an
abstract exact recurrence would not imply clause 3: a relative-product
extension may carry a random periodic phase.  Therefore
`G_hex-transversal-spatialization` is theorem-strength and remains open.

For every fixed `s`, the corresponding remaining lemma replaces the three
blocks by the `s+1` cofactor blocks and replaces (7.2) by the finite binary
recurrence attached to one nonzero Laurent cofactor.  A relatively
weakly-mixing/original-`T` spatialization then invokes the R-924 finite-
recurrence collapse.  The diagrams genuinely grow with `s`; proving the
hexagon lemma alone would close only `G_2`.

---

## 8. Ledger

```text
signed three-row determinant hexagon                              PROVED
last-row reindexing of all six factors to one remote pair         PROVED
R-883 yields iid whole parity vectors, not iid components          PROVED
every triangular row order has one absorbing last row             PROVED
legal s=2 outer limit is the uniform even-parity one-site law      PROVED
TV from the corresponding product law tends to 1/2                PROVED
uniform fixed-palette hexagon block entropy is o(N)                PROVED
one-last-row orientation for full-rank s+1 cofactor cycles         PROVED
uniform all-s cofactor-process entropy bound                       PROVED

R-919 reader defect needed for the root-free route                 FALSE
triangular relative iid makes the cofactor row blocks independent  FALSE
ordinary mixing turns the reindexed hexagon into product           FALSE
zero entropy tensorizes its one-site parity deficit                FALSE
different triangular orders can be glued automatically            FALSE

G_hex-transversal-spatialization                                  OPEN
all-s cofactor transversal spatialization                         OPEN
strict gates G_2 and G_s                                           OPEN
universal multiple mixing                                          OPEN
```
