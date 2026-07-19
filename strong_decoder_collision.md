# Strong factor decoders and licensed moving collision shifts

## 1. The diagonal estimate which strong convergence really licenses

Let `T` be mixing.  Suppose that `P_m,Q_m in L2(mu)` and

```text
P_m -> P,       Q_m -> Q                         (1.1)
```

strongly in `L2`, and let `h_m in Z` satisfy `|h_m|->infinity`.  Then

With the convention `<A,B>=integral conjugate(A)B dmu`, one has

```text
<P_m,U^(h_m)Q_m>
 -> conjugate(integral P dmu) integral Qdmu.                    (1.2)
```

Indeed, unitarity and Cauchy--Schwarz give

```text
|<P_m,U^(h_m)Q_m>-<P,U^(h_m)Q>|
 <=||P_m-P||_2 ||Q_m||_2+||P||_2 ||Q_m-Q||_2 ->0,             (1.3)
```

and the last fixed--fixed coefficient factors by mixing.  In particular,
if `P` is centered and `P_m->P` strongly, then

```text
<P_m,U^(h_m)P_m> ->0                                      (1.4)
```

for *every* moving collision displacement `h_m` escaping in absolute
value.  Unlike a past-threshold argument, (1.2) allows `h_m` to be chosen
after `P_m,Q_m` have been constructed.  The cost is the strong convergence
to fixed limits.

### 1.1 The lower-order version

Assume more generally that `T` is mixing of every order at most `k`.  Let
`P_(m,j)` be uniformly bounded in `L-infinity`, with

```text
P_(m,j) -> P_j strongly in L2,             1<=j<=k,    (1.5)
```

and let the `k` translation parameters `h_(m,j)` be pairwise separated.
Then

```text
integral product_(j=1)^k U^(h_(m,j))P_(m,j) dmu
 ->product_(j=1)^k integral P_j dmu.                    (1.6)
```

Replace the moving functions one at a time.  Uniform `L-infinity` bounds
and `L2` convergence make the resulting `L1` error `o(1)`.  The remaining
correlation contains fixed `P_j` and is exactly the order-`k` mixing limit.
Thus at a least failed order `r`, up to `r-1` self-dependent common
translations of strongly decoded fixed observables are licensed at once.

## 2. Where such strong decoders occur in the replica construction

Let a least-order cluster have directing kernel `D(x)=eta_x`.  Under the
conditionally iid complete-row law, infinitely many rows determine `D`.
Consequently, for every bounded centered `F(D)` and every `epsilon>0`, a
bounded statistic of finitely many rows can be chosen with conditional
posterior error below `epsilon`.  The fixed-replica graph realization then
gives, on a suitable cross-separated diagonal, bounded finite rectangular
functions `P_j` of one anchor and finitely many physical remote rows such
that

```text
||P_j-F(D)||_2 ->0.                                      (2.1)
```

The number of complete remote rows and the rectangular complexity may grow
with `j`.  Applying (1.4) proves that every escaping common translation of
the *whole* physical decoder has asymptotically zero covariance.  This is a
genuine origin-compatible improvement over applying mixing directly to a
moving decoder.

The same conclusion holds for a specified anchor witness `G` only after
replacing it by its nonzero projection `E(G|D)`.  No claim that `G` itself
is `D`-measurable is needed for (2.1).

## 3. Exact geometric obstruction to order descent

Write the normalized remote support of graph row `a` as

```text
F_a={d_1(a),...,d_s(a)}.                                (3.1)
```

A common translation `h` sends the whole row to another selected row only
if

```text
d_i(b)-d_i(a)=h             for every role i.           (3.2)
```

For two separated normalized full rows, (3.2) cannot persist along a
cofinal pair when their internal role gaps differ; arbitrary bad sequences
may be chosen so that no two remote shapes are translates.  More generally,
translating one rectangular monomial and choosing `h` from one of its
internal typed differences cancels at most the occurrences matched by that
single difference.  A strongly Sidon choice of all typed differences leaves
the doubled monomial with all but one matched pair exposed.

Thus (1.2) controls the analytic side of one self-dependent collision node,
but it does not supply a collision node with a small physical boundary.
Replica posterior approximation makes the problem sharper rather than
solving it: every nonconstant surviving Hoeffding monomial is a union of
complete rows, and the number of rows used by `P_j` grows as the decoding
error decreases.  A common shift can align two complete rows only under
(3.2); rolewise shifts would align them but are not powers of the single
source transformation.

In a homogeneous binary row with Laurent support polynomial `p`, the
lower-order extension (1.6) controls a product indexed by a multiplier `q`
with at most `r-1` monomials.  Its physical boundary is `qp`.  Hence a
universal descent by this route would require the coding statement

```text
for every r-term separated p, some nonzero q with |q|<=r-1
has |qp|<r.                                             (3.3)
```

This proposed universal statement is already false for `r=3`.  If
`p=1+u^a+u^b` is not an arithmetic progression and `q` has at most two
monomials, then a monomial `q` leaves weight three, while for
`q=u^c(1+u^h)` the product support is the symmetric difference of a
three-point set and its translate.  An intersection of size two would force
the three points to form an arithmetic progression, so the product has
weight at least four.  Even when an untyped polynomial has a short
multiple, role-specific observables cancel only at equal type as well as
equal time.  The fact that every binary Laurent polynomial divides some
binomial permits the multiplier weight to be arbitrarily large and
therefore lies beyond the licensed lower orders.

## 4. Frontier

This mechanism would yield an order descent if one could prove either:

1. bounded-complexity strong decoders whose physical supports admit a
   common-translation cancellation to fewer than the least failed order; or
2. a family of at most `r-1` common translations whose typed boundary is
   below `r`, or a way to iterate beyond `r-1` while keeping strong
   convergence to fixed functions.

The first assertion is defeated by the abstract noisy-private kernels and
is not supplied by graph convergence.  For the second, after one product
`P_j U^(h_j)P_j`, the result is only weakly null and has essentially fixed
`L2` norm; it does not converge strongly to a fixed function, so (1.2)
cannot simply be iterated.  A Laurent multiplier with many translations
would require higher-order factorization of the fixed factor observable,
which is the target problem on a factor.

Accordingly strong decoding licenses exactly one arbitrary moving common
shift from twofold mixing, and at a least failed order it licenses at most
`r-1` simultaneously separated translates.  The unresolved step is now
geometric: derive a sufficiently large typed cancellation from those
licensed translations using the cyclic origin of the normalized rows.
This is weaker than an unrestricted moving-set uniformity principle, but no
such cancellation theorem has been proved.
