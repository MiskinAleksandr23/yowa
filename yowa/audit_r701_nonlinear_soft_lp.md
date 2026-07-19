# Independent hostile audit of R-701 — nonlinear soft orbit LP

## 0. Verdict

**ACCEPT** in the exact finite-reduction/no-go scope stated by the frozen
primary.

The crossed Walsh characters are distinct, the history counts and all
rational density thresholds are correct, and even-flip averaging gives
exactly the two-sector quotient `p=a+gb`.  Deleted-edge proper marginals
constrain `a` and annihilate `gb` exactly.  The relaxed transport primal and
pointwise-cover dual have the stated signs, reference-measure factors, and
normalization.  The Boolean decoder gap and the fully honest parity
normalization point also survive independent reconstruction.

R-701 does not claim to solve the full R-696 atom program.  Its transport
LP drops the face equations, its parity point has value only `r^(-2r)`, and
the high-density all-odd sector is explicitly left open.  No licensed
value-one law or dynamical bad-row extraction is inferred.

The frozen primary inputs are

```text
2cd8137757f3d54728655a704d9a9aa9760778cdf810c9f1fe8f687bfd6c793a
    nonlinear_soft_orbit_lp_r701.md
f15f443da46f5738aeb35d5fcd76f75f2602f1508b9e429f39fb1a964cb0b371
    verify_r701_nonlinear_soft_lp.py
```

The primary manifest and checker pass.  My independent checker is
`verify_audit_r701_nonlinear_soft_lp.py`.

---

## 1. History characters and exact counts

For a fixed matching `M`, every one of its `r` ordered endpoint pairs has
`r(r-1)` different-color assignments.  Thus the number of transverse maps
is

```text
[r(r-1)]^r.                                          (1.1)
```

I reconstructed the balanced subtraction independently by
inclusion--exclusion.  Start with assignments in which every color occurs
twice.  If `k` selected matching edges are forced monochromatic, they must
consume `k` distinct colors.  Their contribution is

```text
binom(r,k) (r)_k (2(r-k))!/2^(r-k).                  (1.2)
```

Therefore the balanced transverse count is

```text
sum_(k=0)^r (-1)^k binom(r,k)(r)_k
                    (2(r-k))!/2^(r-k).               (1.3)
```

Subtracting (1.3) from (1.1) gives exactly

```text
r=3: 168,
r=4: 19296,
r=5: 3134720.                                        (1.4)
```

For a crossed pair `(theta,eta)`, the selected Walsh coordinate at
occurrence `x` is the ordered address `(theta(x),eta(x))`.  Equality of two
complete characters therefore forces equality of both maps at every
occurrence.  The `|H_P||H_Q|` characters are distinct.  They are
nonconstant because they contain one sign at each of the `2r` distinct
occurrence blocks.  Product Walsh orthogonality gives

```text
E_beta W=0,
||W||_2^2=|H_P||H_Q|=h_r^2.                          (1.5)
```

At `r=3` I additionally exhausted the full crossed catalogue and found
`168^2` distinct character supports.

---

## 2. Parseval, chi-square, and density thresholds

Since `L=r^(-2r)E_beta(pW)` and `E_beta W=0`,

```text
|L|<=r^(-2r)||p-1||_2||W||_2
    =h_r r^(-2r)sqrt(chi^2).                         (2.1)
```

Thus `|L|=1` requires

```text
chi^2 >= [r^(2r)/h_r]^2.                             (2.2)
```

Reducing the exact fractions gives

```text
r=3: 59049/3136,
r=4: 4194304/363609,
r=5: 3814697265625/393058779136.                    (2.3)
```

The last fraction is `9.7051572642...`.  If `0<=p<=M` and `E p=1`, then
`p^2<=Mp`, so `chi^2=E p^2-1<=M-1`.  At `r=5`, value one therefore needs

```text
M>=1+3814697265625/393058779136
 =4207756044761/393058779136.                        (2.4)
```

For `p=q1_E` with `beta(E)=1/q`, direct calculation gives

```text
chi^2=q-1.                                           (2.5)
```

Comparison with (2.3) makes the last strictly excluded integer values

```text
r=3: q=19,
r=4: q=12,
r=5: q=10.                                           (2.6)
```

The corresponding first powers of two not excluded by this budget alone
are `32,16,16`.  The primary correctly treats these as necessary density
thresholds, not feasible constructions.

The Parseval argument uses the full fair product address law.  No face
equation or rank-one proxy is needed, and adding physical constraints can
only reduce the feasible set.

---

## 3. Even-flip quotient and deleted-edge constraints

Let a local Walsh word have degree parity vector
`delta in F_2^O`.  It is invariant under every occurrence flip with even
total parity exactly when `delta` annihilates the even subspace.  Its
annihilator is

```text
{0_O,1_O}.                                           (3.1)
```

Hence even-flip averaging retains exactly the all-even and all-odd local
sectors.  With `t_x=z_(x,w_*)`,

```text
y_(x,w)=z_(x,w)t_x,
g=product_x t_x,                                     (3.2)
```

the quotient orbit is `(y,g)`.  Product reference measure makes `y`
uniform and `g` a fair independent quotient sign.  Every invariant density
has the unique form

```text
p(y,g)=a(y)+g b(y).                                  (3.3)
```

The two values of `g` show that positivity is exactly `a>=|b|`, while
normalization is `E a=1`.  Every history character becomes `g` times its
shape character, so

```text
W=gV,
E_lambda W=E(bV).                                    (3.4)
```

Now delete an edge `e={x,x'}`.  In the `gb` term, `g` contains both omitted
base signs to odd degree.  Averaging either one makes this entire term zero,
with no condition on `b`.  The remaining outside density is

```text
E_(y_e)a.                                            (3.5)
```

It is fair product exactly when (3.5) equals one pointwise in the outside
shapes.  I verified this directly by summing a nontrivial finite quotient
density.  Requiring (3.5) for every `P`- and `Q`-edge gives every smaller
proper role marginal by further deletion.

Thus the primary's high-rank firewall is real: proper-role productness
alone leaves `b` unrestricted except for `|b|<=a`; the forward/adjoint face
equations are the additional linear restrictions not solved here.

---

## 4. Transport primal and dual

After temporarily dropping the face equations, fixed `a` permits the
pointwise choice

```text
b=a sign V,                                          (4.1)
```

which is an honest nonnegative quotient density.  The relaxed unnormalized
primal is therefore

```text
sup E(a|V|)
subject to a>=0 and E_(y_e)a=1 for e in P union Q.   (4.2)
```

Any one deleted-edge equation implies `E a=1` after integrating the
outside variables.

For an unrestricted real multiplier `phi_e` on the shapes outside `e`,
the Lagrangian is

```text
sum_e E phi_e
 +E a[|V|-sum_e phi_e(y_(O\e))].                    (4.3)
```

This sign is correct: the multiplier is paired with
`1-E_(y_e)a`.  The supremum over `a>=0` is finite precisely when

```text
sum_e phi_e(y_(O\e))>=|V(y)|                         (4.4)
```

at every atom.  The dual cost is `sum_e E phi_e`.  Both spaces are finite,
the primal is feasible (`a=1`) and bounded, so ordinary finite LP duality
gives equality.  Restoring the crossed normalization multiplies both sides
by `r^(-2r)`.  A dual cover of cost below `r^(2r)` would therefore prove a
strict normalized gap.

I also reconstructed a finite constant-objective primal/dual pair: every
feasible `a` has objective one for `|V|=1`, and the cover which assigns the
constant one to one edge and zero to the others has dual cost one.  This
checks all averaging factors in (4.2)--(4.4).

The maximizing `b` in (4.1) need not satisfy the omitted face equations.
Consequently a large relaxed primal value is not a licensed soft endpoint,
exactly as the report states.

---

## 5. Boolean two-end decoder gap

For one `P`-edge decoder, set

```text
A_uv=E[f(X,Y)X_uY_v],
B_uv=sign A_uv                                       (5.1)
```

with an arbitrary sign choice at zeros.  Then

```text
sum_(u,v)|A_uv|=E[f X^TBY]<=E|X^TBY|.                (5.2)
```

The `n^2` pair characters are orthonormal, so

```text
E(X^TBY)^2=n^2.                                      (5.3)
```

For `n>=3`, `|X^TBY|` cannot be constant.  If it were, then for every fixed
`Y`, the Rademacher sum `X dot BY` would have constant magnitude, forcing
`BY` to be one-sparse.  Flipping one bit of `Y` makes the difference of two
one-sparse vectors equal twice a full-support sign column of `B`, impossible
when `n>=3`.

There are `2^(2n)` equally weighted input atoms and distinct absolute
values differ by at least two.  Therefore

```text
Var(|X^TBY|)>=2^(2-4n).                              (5.4)
```

Combining (5.3)--(5.4) gives

```text
E|X^TBY|
 <=sqrt(n^2-2^(2-4n))
 <=n-2^(1-4n)/n.                                    (5.5)
```

I exhausted all `2^9` sign matrices at `n=3`; every one satisfies the
second moment, nonconstant-modulus, variance, and rational mean bounds.

For `F=product_(e in P)f_e`, history coefficients factor over `P`-edges.
Summing absolute values over all address pairs, a superset of the licensed
histories, and using `n=r^2` gives exactly

```text
|L|<=[1-2^(1-4n)/n^2]^r<1.                           (5.6)
```

Conditional balance is sufficient for honest `P/Q` proper marginals:
deleting a `P`-edge removes a centered decoder, while deleting a `Q`-edge
integrates one endpoint from each adjacent `P` decoder.  The decoder face
equations are not automatic, and the primary does not claim otherwise.

---

## 6. Honest parity point and face-equation scope

For

```text
theta(x)=eta(x)=x mod 2,                             (6.1)
```

every edge of the alternating `P/Q` cycle joins opposite parities.  The
color multiplicities are `(r,r,0,...,0)`, which differ from `(2,...,2)` for
`r>=3`.  Hence `(theta,eta)` is a licensed history pair.

Let `chi_0` be its full occurrence character and put `p=1+chi_0`.  This is
a `0/2` density of mean one.  Omitting any occurrence integrates one
selected fair sign and kills `chi_0`; therefore every proper role marginal
is fair product for every matching, and all honest address characters keep
their full orthogonal Gram law.

The forward/adjoint equations claimed in the primary also hold in their
stated `P`-row and `Q`-column scope.  In a `P` role grouping, the top
cochannel is rank one on the role characters cut out of `chi_0`.  Each such
role character uses two different selected row labels, so it is orthogonal
to every function embedded from one common row face.  The row-face law is
itself fair product, making both sides of the centered forward and adjoint
identities zero.  Constants give the unital identities.  The same argument
uses opposite selected column labels on every `Q`-edge.  Since (6.1) splits
both `P` and `Q` in both coordinates, the argument survives if those two
listed orientations are imposed in both axes.  Coordinate restriction maps
commute literally.

This does not certify an arbitrary third occurrence matching or an
unlisted realignment cut.  The report claims only the required `P/Q`
face-square package.

Walsh orthogonality gives

```text
E_lambda chi_0=1,
E_lambda chi=0 for every other history character.    (6.2)
```

Thus the crossed value is exactly `r^(-2r)`, far below one.  The point
proves nonemptiness and normalization, not feasibility of the high-density
branch.

---

## 7. Diffuse sector and scope firewalls

The Parseval wall is rank-independent only at bounded `chi^2` or bounded
density.  Once `a` is allowed high spikes, `a>=|b|` permits an all-odd
payload with arbitrarily large Fourier rank.  Deleted-edge marginals still
do not see `b`; only the unsolved face Fourier equations and positivity tie
it to `a`.  Excluding one norm-preserved pair character therefore does not
exclude this diffuse sector.

The primary preserves all necessary firewalls:

```text
the transport LP is a relaxation, not the full face-square LP;
the density thresholds are necessary, not sufficient;
the honest parity point has tiny value;
no high-density feasible b is constructed;
no strict dual cover is produced;
no finite response is extracted from an actual signed bad row.        (7.1)
```

The support dichotomy in the all-odd face sector is also correctly scoped.
If one `P`-edge character is contained in a common row face, the forward
identity forces all remote edge characters into that row; the adjoint and
rerooted identities give the converse for every target edge.  Otherwise
every `P`-edge is row-transverse.  The analogous statement holds for
`Q`-columns.  These are linear support restrictions, not a collapse of
`b` to one pair phase.

---

## 8. Verification and final status

The frozen manifest reports

```text
nonlinear_soft_orbit_lp_r701.md: OK
verify_r701_nonlinear_soft_lp.py: OK
```

and the primary checker prints the exact rows

```text
r=3: h=168,     chi2_needed=59049/3136, last_q_excluded=19
r=4: h=19296,   chi2_needed=4194304/363609, last_q_excluded=12
r=5: h=3134720, chi2_needed=3814697265625/393058779136,
                  last_q_excluded=10.
```

The independent checker verifies a separate inclusion--exclusion count,
crossed-character distinctness at `r=3`, exact thresholds, even-flip
annihilators, a direct deleted-edge marginal, transport normalization, all
`3 by 3` sign-matrix decoder gaps, and the parity history.  It prints

```text
independent R-701 hostile-audit checks: PASS
```

**Final audit verdict: ACCEPT** as an exact symmetry/transport reduction
and bounded-density no-go.  The unrestricted high-density soft optimum and
the earlier bad-row extraction remain unresolved.

