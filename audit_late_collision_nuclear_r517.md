# R-517: independent audit of the R-516 late-collision nuclear estimate

## 0. Verdict

R-516 is correct under the hypotheses it cites from R-457, R-478,
R-505, and R-506.  In particular, the two estimates

```text
|D_(d,ell,c)|
 <=2^(r/2)(2r-1)!sqrt(1-1/r)||h||_2^(2r)
      r^(-(ell-1)/2),

|D_(d,ell,pi)|
 <=2^(r/2)r|pi|!||h||_2^(2r)r^(-(ell-1)/2)
```

have the stated physical normalization and are uniform in `d`, `ell`, and
the unrestricted outer address history.  The exact-kernel restriction is
not being treated by a false monotonicity assertion for trace norm: it is
implemented by a genuine completely bounded Schur multiplier of norm at
most `|pi|!`.  This remains true when blocks of `pi`, or blocks formed after
quotienting by `pi`, cross the target-versus-remote cut.

Combining the late estimate with the already certified R-506 early estimate
does give

```text
D_d -> 0.
```

Together with R-478 and the exact R-457 one-cell/two-cell decomposition,
this gives `K_d->0` and closes the degree-`2r` moment step for the fixed
marked hierarchy at `r>=5`.  By R-510 it applies, in particular, to the
even marked PI rows of arity at least six produced by the low-order
amplification.  It does not by itself prove an all-orders induction or a
multiple-mixing contradiction; those are correctly outside R-516's stated
scope.

The only qualification worth recording is bibliographic rather than
mathematical: the assertion that only R-478 and R-516 are involved should
be read with R-516's explicit import of the R-506 early-separation bound and
with R-457 supplying the conversion from the pair sector to `K_d`.  No flaw
was found in the claimed endpoint theorem.

## 1. Ordered/unordered lift and the factor `2^(r/2)`

Let `E_d=binom(W_d,2)` and let

```text
V delta_{ {u,v} }=2^(-1/2)(delta_(u,v)+delta_(v,u)).
```

For every nonloop ordered pair `(u,v)`,

```text
V^*delta_(u,v)=2^(-1/2)delta_{ {u,v} }.
```

Thus, if `B_(d,a)` is the target-`a` unordered pair cochannel and

```text
Btilde_(d,a)=V^(tensor(r-1))B_(d,a)V^*,
```

then each of the one target and `r-1` remote edge coordinates contributes
one factor `2^(-1/2)`.  For an oriented nonloop occurrence map `phi`,

```text
<Btilde delta_(phi(a,0),phi(a,1)),
 tensor_(i!=a)delta_(phi(i,0),phi(i,1))>
 =2^(-r/2)c_(d,a)(e(phi)).
```

The norm does not increase because `V` is an isometry.  If

```text
W_F=N_d^(-r)sum_(phi in F)|remote(phi)><target(phi)|,
```

then Hilbert-space trace duality gives

```text
|N_d^(-r)sum_(phi in F)sigma^(2r)c_d(e(phi))|
 <=2^(r/2)sigma^(2r)||W_F||_1.
```

There is no missing factor `2^r`.  The physical quadratic expansion has
coefficient `(2/N_d)^r` on unordered role-edge tuples, and every unordered
nonloop tuple has exactly `2^r` oriented occurrence lifts.  Therefore

```text
(2/N_d)^r sum_(unordered tuples)
 =N_d^(-r)sum_(oriented occurrence maps)
```

with the same restrictions.  The `2^(r/2)` above is instead the basis
coefficient introduced by the normalized symmetric lift `V`.

As a finite check, I generated a random norm-one matrix

```text
B:ell_2(E)->ell_2(E)^(tensor 2),
|W|=4, |E|=6,
```

formed `Btilde=(V tensor V)BV^*`, and checked every ordered lift of all
`6^3` unordered edge triples.  The maximum discrepancy from
`2^(-3/2)B_(e_1,e_2;e_0)` was `2.78*10^(-17)`, while the two operator norms
were `1` and `1+2.2*10^(-16)`.  This numerical test is supplementary; the
preceding one-line calculation proves the identity exactly.

## 2. The physical factor `N_d^(-r)` and digit tensorization

Since `N_d=r^d`,

```text
N_d^(-r)=r^(-rd)=product_(j=1)^d r^(-r).
```

An ordered occurrence map `O->[r]^d` is uniquely a tuple of `d` digit
maps `O->[r]`.  After permuting basis tensor factors so that coordinates,
rather than complete words, are adjacent, the full mask is therefore the
Kronecker product of its normalized one-digit masks.  This permutation is
a fixed unitary change of basis on the target and remote spaces.  It does
not reorder the selected transformation limits in the coefficient matrix.

At a target physical role there are `r^2` row digit assignments and
`r^(2r-2)` column digit assignments.  Hence the unrestricted normalized
one-digit mask has the exact rank-one norm

```text
r^(-r)sqrt(r^2)sqrt(r^(2r-2))=1.
```

Consequently any number of unrestricted outer coordinates costs exactly
one in trace norm.  This is the main reason R-516 can sum the whole outer
history rather than estimate histories separately.

## 3. The one-collision local matrices

Fix a collision pair `c={x,y}` and choose a target physical role whose two
occurrences avoid `c`.  Such a role exists for `r>=3`.  Then `c` lies
entirely on the remote side of the matrix cut.

For one common digit, the valid remote columns have cardinality
`r^(2r-3)`, while all `r^2` target rows are allowed.  The normalized matrix
is rank one and

```text
||E_(r,c)||_1
 =r^(-r)sqrt(r^2)sqrt(r^(2r-3))
 =r^(-1/2).
```

For the separating digit, the valid remote columns have cardinality

```text
r^(2r-4)r(r-1)=r^(2r-3)(r-1).
```

Thus that matrix is also rank one and

```text
||S_(r,c)||_1
 =r^(-r)sqrt(r^2)sqrt(r^(2r-3)(r-1))
 =sqrt(1-1/r).
```

Together with Section 2, `k` common digits and one separator have exact
unfiltered norm

```text
sqrt(1-1/r)r^(-k/2).
```

No coefficient bound or chronological interchange occurs in this
calculation.

## 4. Exact first separation really is a partition

Write an occurrence word as

```text
phi(z)=(omega(z),alpha(z),psi(z)),
```

where `psi` is the innermost `ell-1` suffix and `alpha` is the next digit.
If

```text
ker psi=pi,
alpha|_B is injective for every B in pi,
```

then `(alpha,psi)` is injective on all of `O`: occurrences in different
`pi`-blocks already have different `psi` values, and occurrences in the
same block have different `alpha` values.  Conversely, if the `ell`-suffix
is injective and the `(ell-1)`-suffix is not, these two conditions hold for
the unique nontrivial partition `pi=ker psi`.

Since suffixes are nested, noninjectivity at length `ell-1` also implies
noninjectivity at every shorter length.  Therefore `F_(d,ell,pi)` is exactly
the first-separation chamber, not a support enlargement.  The chambers are
disjoint and cover every injective complete occurrence map.  When the
codomain `[r]^(ell-1)` is too small to inject the quotient blocks, the
chamber is simply empty; the partition-lattice formula below still equals
zero.

The separator makes all `2r` complete suffix words distinct.  In
particular, the two occurrences of every physical role form a nonloop.
It is therefore legitimate that `Btilde` was extended by zero on the
ordered-pair diagonal while intermediate unfiltered masks may contain
loops.

## 5. Crossing blocks and the exact-kernel Schur multiplier

This is the point most likely to hide a trace-norm error.  It is sound.

Fix the base suffix partition `pi`, identify its `v=|pi|` blocks, and let
`rho` be a partition of those quotient blocks.  On the support
`pi<=ker psi`, the selector

```text
1_(rho<=ker psibar)
```

just imposes an equivalence relation on complete suffix-word coordinates.
Separate its constraints into row-only, column-only, and crossing
constraints.  Row-only and column-only constraints are diagonal
projections.  For the crossing constraints there are maps

```text
F:{valid row assignments}->Z,
G:{valid column assignments}->Z
```

which record the tuple of common word labels of all crossing blocks.  The
remaining Schur symbol is

```text
m(u,v)=1_(F(u)=G(v)).
```

Equivalently,

```text
m(u,v)=<e_(F(u)),e_(G(v))>.
```

Giving invalid rows or columns the zero vector incorporates the one-sided
projections.  This is a Schur factorization with both vector suprema at
most one, so the multiplier is completely contractive.  In elementary
block form it is

```text
X |-> sum_(z in Z)P_(F^(-1){z})XQ_(G^(-1){z}),
```

and both the row projections and the column projections are pairwise
orthogonal.  Hence its operator norm is at most one; the trace-class norm
is at most one by predual duality.

This argument includes the case in which a base `pi`-block already crosses
the cut and a block of `rho` merges it with other quotient blocks.  The
base support supplies one well-defined common label for that block, and
the enlarged tuple `F(u)=G(v)` still gives disjoint row-column rectangles.
No target realignment is needed.

Möbius inversion on the partition lattice now gives

```text
1_(ker psibar=hat0)
 =sum_(rho in Part([v]))mu(hat0,rho)
                         1_(rho<=ker psibar).
```

Since

```text
|mu(hat0,rho)|=product_(B in rho)(|B|-1)!,
sum_rho |mu(hat0,rho)|=v!,
```

the exact-injectivity filter has Schur completely bounded norm at most
`v!`, simultaneously on operator and trace class and independently of the
suffix length.  This proves R-516 Lemma 4.1 and its use in Theorem 7.3.

For a concrete crossing-block stress, take two target coordinates and two
remote coordinates over a three-letter alphabet, with base blocks
`{target_0,remote_0}` and `{target_1,remote_1}`, and then merge the two
quotient blocks.  The selector retains exactly the three rectangles on
which all four labels have one common value.  It is the direct sum of
three `1 by 1` corner projections, so its Schur cb norm is one.  Allowing
unused coordinates merely enlarges each corner to a rectangle and does
not change the norm.

## 6. Arbitrary partition: trace norm and the cut bound

Let `pi` have

```text
v=2r-q
```

blocks, and let `c_a(pi)` be the number of its blocks that meet both the
two target occurrences at physical role `a` and the remote side.  Tensor
the one-digit equality matrix over the blocks of `pi`.

* A block wholly on one side contributes an all-one vector of norm
  `sqrt(r)`.
* A crossing block contributes the equality matrix between its row and
  column common labels.  It has `r` singular values equal to one and trace
  norm `r`.

After the physical normalization `r^(-r)`, the exact result is

```text
||E_(r,pi)||_1
 =r^(-r)r^((v-c_a)/2)r^(c_a)
 =r^((v+c_a)/2-r)
 =r^(-(q-c_a)/2).
```

The combinatorial choice of target is also valid.  If `t` is the number
of nonsingleton blocks, then a nonsingleton block contributes to `c_a`
only at a physical role that it meets.  Therefore

```text
sum_a c_a(pi)
 <=sum_(B:|B|>=2)|B|
 =q+t
 <=2q.
```

Some role consequently satisfies

```text
c_a(pi)<=floor(2q/r).
```

For `r>=5` and integer `q>=1`, `2q/r<q`, so this is at most `q-1` and

```text
||E_(r,pi)||_1<=r^(-1/2).
```

This target depends only on the fixed finite partition `pi`, not on a
digit assignment, `ell`, `d`, or a row parameter.  The physical scalar
coefficient is the same joint moment in every rerooting, and the hierarchy
supplies a contraction in each target orientation.  It is therefore legal
to choose this target separately for each `pi` and then sum the finitely
many partition bounds by the triangle inequality.

## 7. The separating digit and the deficit-two refinement

For a general `pi`, the separating matrix has entries of modulus `r^(-r)`
and at most `r^(2r)` nonzero entries.  Hence

```text
||S_(r,pi)||_2<=1.
```

Its target row space has dimension `r^2`, so

```text
rank S_(r,pi)<=r^2,
||S_(r,pi)||_1<=sqrt(rank)||S_(r,pi)||_2<=r.
```

If a block has more than `r` occurrences, the separator is zero, which is
consistent with this estimate.

Combining the common-digit estimate, this one-axis separator cost, the
exact-kernel Schur cost, and the unrestricted outer factors gives

```text
||W_(F_(d,ell,pi))||_1
 <=r v!r^(-(ell-1)/2).
```

For `q=2`, the nonsingleton part is one triple or two pairs and occupies
at most four occurrences.  Since `r>=5`, some physical role is disjoint
from all those occurrences.  At that target, `c_a=0`, so every common
digit costs exactly `r^(-1)`.  The separator restriction is then wholly
on the remote columns; its normalized rank-one trace norm is at most one.
This proves the sharper

```text
||W_(F_(d,ell,pi))||_1
 <=(2r-2)!r^(-(ell-1)).
```

The refinement is correct, although the uniform `r^(-1/2)` estimate is
already sufficient for endpoint closure.

As a supplementary exhaustive check, I enumerated all `Bell(6)=203`
partitions of six occurrences at `r=3` in a fixed target cut.  Direct SVD
of every `9 by 81` normalized one-digit equality matrix agreed with

```text
3^((v+c_a)/2-3)
```

to maximum error `1.34*10^(-15)`.  Direct SVD of all corresponding
separator matrices gave maximum trace norm `16/9`, below the claimed crude
bound `r=3`.  This tests target-only, remote-only, one-crossing, and
two-crossing configurations.

## 8. A small exact first-separation matrix

To look for a finite countermodel to the tensor/filter step, take the
algebraically valid small instance `r=2`, put the collision pair wholly on
the remote side, use `k=2` common suffix digits, one separating digit, and
no outer digits.  Enumerating every map from the four occurrences to the
eight three-bit words, retaining exactly

```text
ker psi={{remote_0,remote_1},{target_0},{target_1}}
```

and requiring the separating bits of the collision pair to differ, gives
`192` maps.  With the physical per-word normalization `2^(-6)`, the mask
has four nonzero singular values

```text
sqrt(96)/64, sqrt(32)/64, sqrt(32)/64, sqrt(32)/64.
```

Thus

```text
||W||_1=(sqrt(6)+3sqrt(2))/16
       =0.4182581518...,
```

whereas the R-516 bound is

```text
3!sqrt(1-1/2)2^(-2/2)=3/sqrt(2)=2.1213203435....
```

The theorem is not asserted at `r=2`; this is a finite matrix stress of
the normalization, Kronecker decomposition, exact-kernel filter, and
separator.  It obeys the bound with room to spare.  The proof in Sections
1--7, rather than this experiment, covers `r>=5` rigorously.

## 9. Early/late exponent summation

R-506 (5.7), with `v=2r-1`, is

```text
C_(r,h)sqrt(d+1)
 exp{-1/2[delta_r d-(delta_r+log r)ell]},

delta_r=log(r^(2r-2)/b_r)>0.
```

This is the worst early bound among the finitely many `v<2r`.  Its sum for
`ell<=theta d` is a finite geometric sum dominated by its last term, so it
has the same exponential rate.  The R-516 late estimate, summed over the
fixed Bell number of partitions and over `ell>theta d`, is another
geometric sum and is

```text
O_(r,h)(r^(-theta d/2)).
```

The chosen value

```text
theta=delta_r/(delta_r+2log r)
```

lies strictly below R-506's admissible threshold
`delta_r/(delta_r+log r)`.  Moreover

```text
[delta_r-(delta_r+log r)theta]/2
 =theta log r/2
 =delta_r log r/[2(delta_r+2log r)]
 =kappa_r>0.
```

Floors at the boundary change only the leading constant.  Hence

```text
|D_d|<=C_(r,h)sqrt(d+1)exp(-kappa_r d)->0.
```

For `r=5`, `b_5=104005` gives

```text
delta_5 =1.3233090455818746...,
theta_5 =0.2913375574364834...,
kappa_5 =0.2344448551271118...,
exp(-kappa_5)=0.7910098528264745...,
```

agreeing with R-516.

## 10. Dependence on the observable

If `sigma=||h||_2=0`, every coefficient is zero.  Otherwise

```text
xi=(h tensor h)/sigma^2
```

is a unit Hilbert-tensor payload, and inserting it into the physical
cochannel gives a contraction.  Restoring the payload contributes exactly
`sigma^(2r)`.  Thus the explicit late estimate has precisely the displayed
`||h||_2^(2r)` dependence.

Boundedness and centering of `h` remain part of the upstream R-457/R-506
hypotheses.  The constant in the early estimate, and hence the final
`C_(r,h)`, may depend on the fixed bounded observable and the fixed marked
hierarchy.  It is uniform in `d` and `ell`, which is all the summation
requires.  R-516 does not claim a uniform theorem over an `L2` ball of
unbounded observables.

## 11. Conversion to `K_d` and the degree-`2r` moment

R-457 gives

```text
K_d=Lambda_d(q_d^(2),...,q_d^(2))+O_(r,h)(N_d^(-1/2)),

q_d^(2)=(2/N_d)sum_(e in E_d)K_e(h tensor h).
```

Decompose the edge-tuple sum by the number `v` of distinct source
addresses.  In R-478's notation,

```text
b_(d,v)=M_d^(-r/2)sum_(|union e_i|=v)c_d(e_0,...,e_(r-1)).
```

The physical contribution of a fixed `v<2r` sector is therefore

```text
sigma^(2r)(2/N_d)^r M_d^(r/2)b_(d,v)
 =sigma^(2r)[sqrt(2(N_d-1)/N_d)]^r b_(d,v),
```

which tends to zero by R-478 because the bracket is uniformly bounded.

At `v=2r`, the role edges are pairwise disjoint.  Each unordered tuple has
exactly `2^r` oriented lifts, and consequently its physical contribution is
exactly

```text
sigma^(2r)N_d^(-r)
 sum_(phi:O hookrightarrow W_d)c_d(e(phi))=D_d.
```

Section 9 proves that this last term tends to zero.  The one-cell error also
tends to zero, so `K_d->0`.

Finally, R-457's cumulant ledger is

```text
kappa_(2r,d+1)=r^(1-r)kappa_(2r,d)+c_rK_d+E_d,
E_d->0.
```

Since `0<r^(1-r)<1`, the vanishing forcing implies the desired degree-`2r`
cumulant limit.  R-516 proves the pair-flat assertion for every fixed
bounded centered `h`; ordinary finite polarization supplies the associated
mixed degree-`2r` statement used in the moment theorem.  This closes the
one degree step in the marked hierarchy.  It does not supply simultaneous
control at growing degree, the R-425 amplification itself, or the final
global order-descent argument.

## 12. Registered conclusion

R-516 survives the ordered/unordered, physical-normalization, exact
first-separation, crossing-block Schur, partition trace-norm, target-choice,
separator-rank, chronology, early/late summation, observable-dependence,
and endpoint-conversion audits.  No finite matrix counterexample was found,
and the two explicit small calculations agree with the exact formulas.

Status: completed independent audit.  The R-516 late nuclear estimate and
its combination with R-506 are certified; with R-478 and R-457 they prove
`K_d->0` and the fixed degree-`2r` physical Gaussian moment step in the
stated `r>=5` marked-row scope.
