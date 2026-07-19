# Finite random symmetrization of replicated defects

This round strengthens R-026 at the level of finite stages.  Instead of
Ramsey-thinning an already replicated array, we randomly permute a large
finite batch of separated bad rows.  Row exchangeability is then exact at
each stage.  Sampling without replacement differs from sampling iid from
the empirical row measure by `O(k^2/K_m)`, so the Loeb limit has an exact de
Finetti directing kernel.

The directing kernel is a genuine new invariant of the replicated array:
it carries a nonzero part of the fixed R-028 predictor.  It does not,
however, produce a new off-diagonal joining.  Its pointwise components are
normally noninvariant, have the wrong marginals, and are selected at finite
stages by moving conditioning events involving every row.  Extremality and
Choquet arguments therefore cannot collapse the directing measure.

## 1. Uniform finite batches of bad rows

Let `r>=3` be a least failed order, put `s=r-1`, and let

```
Delta_n=(Id,T^(n_1),...,T^(n_s))_*mu.                 (1)
```

After the usual common translation, finite-permutation subsequence, and
ordering, choose a bad sequence `n^ell` such that

```
Delta_(n^ell)->lambda!=mu^r,                          (2)
```

every proper marginal of `lambda` is product, and every internal gap of
`n^ell` tends to infinity.

Fix `epsilon_m->0` and integers `K_m->infinity`.  A recursive choice gives
indices `ell(m,j)`, `1<=j<=K_m`, with all of the following properties:

1. every anchored row joining `Delta_(n^(ell(m,j)))` is within
   `epsilon_m` of `lambda` on the first `m` members of a fixed countable
   determining algebra;
2. every two distinct remote sites, whether in the same row or different
   rows, are at distance at least `m`;
3. every remote site is at distance at least `m` from the anchor time zero.

For a finite batch this is possible by first going far enough in (2), then
choosing each next row after the largest remote time already selected.  No
uniform rate of mixing is asserted.

Let the row state space be

```
E=X^s,
R_(m,j)(x)=(T^(n_1^(ell(m,j)))x,...,
             T^(n_s^(ell(m,j)))x).                    (3)
```

At this point the row labels have no exact symmetry.

## 2. Exact finite exchangeability

Enlarge the stage-`m` probability space to

```
Omega_m=X times S_(K_m),
P_m=mu times uniform_(S_(K_m)).                        (4)
```

If `Pi_m` denotes the permutation coordinate, define

```
W_(m,j)(x,Pi_m)=R_(m,Pi_m(j))(x),
1<=j<=K_m.                                             (5)
```

The anchor `x` is untouched.  For every
`rho in S_(K_m)`, replacing `Pi_m` by `Pi_m o rho` preserves its uniform
law and sends the row array to `(W_(m,rho(j)))_j`.  Therefore

```
(x,W_(m,1),...,W_(m,K_m))                             (6)
```

is exactly `S_(K_m)`-exchangeable in the row labels with a fixed diagonal
anchor.

Its empirical row measure is

```
L_m(x)=(1/K_m) sum_(j=1)^(K_m) delta_(R_(m,j)(x)).     (7)
```

It is independent of the permutation label.  Conditional on `x`, the
first `k` symmetrized rows are an ordered sample without replacement from
the indexed multiset in (7).  If `f_1,...,f_k` are bounded by one, coupling
sampling with and without replacement gives

```
| E[product_(a=1)^k f_a(W_(m,a)) | x]
       -product_(a=1)^k L_m(f_a) |
 <=k(k-1)/K_m.                                        (8)
```

Indeed, iid uniform indices have a collision with probability at most
`k(k-1)/(2K_m)`; conditional on no collision they have the without-
replacement law, and two bounded expectations differ by at most twice the
collision probability.

The one-row anchored law is

```
Law(x,W_(m,1))
  =(1/K_m) sum_(j=1)^(K_m) Delta_(n^(ell(m,j))),       (9)
```

so (9) converges to `lambda` by the uniform batch choice.  Every fixed
proper selection of coordinate algebras from finitely many different rows
has product limiting law: its total number of selected algebras is at most
`s`, and all of their times satisfy the separation ledger in Section 1.

The external permutation is only a finite-stage symmetrization device.  It
is not being installed as a dynamical factor of `T`; doing so would require
a separate mixing audit.

## 3. Loeb limit and the directing kernel

Take a nonprincipal ultraproduct of (4).  Since `K_m->infinity`, every
standard finite permutation of the row labels acts internally for almost
all `m`.  Equation (6) gives an exactly exchangeable standard sequence

```
A, W_1,W_2,...,                                        (10)
```

where `A` denotes the constant diagonal anchor and every `(A,W_j)` has law
`lambda`.

There are two equivalent constructions of the directing measure.

1. Take standard parts of `L_m(f)` on a countable determining class of
   bounded row functions and extend to a random probability measure
   `Theta in P(E)`.
2. Apply the de Finetti theorem to the exchangeable standard-Borel-valued
   sequence `(W_j)`.  The resulting directing measure is identified with
   the first construction by (8) and the conditional strong law.

Let `B_L^x` denote the Loeb subalgebra represented by functions of the
original coordinate `x` (these functions may move with `m`), excluding the
auxiliary permutation label.  For every fixed `k`, bounded row functions
`f_a`, and bounded `B_L^x`-measurable function `F`, (8) gives the exact
limit identity

```
E[F product_(a=1)^k f_a(W_a)]
   =E[F product_(a=1)^k Theta(f_a)].                  (11)
```

Thus the rows are conditionally iid with law `Theta`, even relative to the
full original-coordinate Loeb base from which all the moving empirical
measures came.  The statement is deliberately not made for functions of
the permutation label, which reveal the finite sampling order.

### The three relevant sigma-algebras

They must not be conflated.

* `A_0` is the constant diagonal anchor algebra: it consists of fixed
  standard functions of `x`.
* `B_L^x` is the original-coordinate Loeb base algebra.  It contains
  internal moving functions such as `L_m(f)`, so `Theta` is
  `B_L^x`-measurable.
* `I_W` is the exchangeable invariant sigma-algebra, equivalently the tail
  sigma-algebra, of the standard row sequence.  De Finetti and the
  conditional strong law give

```
I_W=sigma(Theta)              modulo null sets.        (12)
```

Although every `L_m` is a function of the finite-stage point `x`, its rule
depends on `m` and on all remote powers.  Consequently `Theta` need not be
measurable with respect to the **constant** algebra `A_0`.  This is the same
graph-to-kernel phenomenon as
`(x,T^n x)_*mu->mu times mu`: finite-stage graph measurability does not
survive as standard measurability of the second coordinate from the first.

Let `kappa_Theta` be a regular conditional law of the anchor `A` given
`Theta`.  Taking `F` in (11) from `sigma(A,Theta)` shows that, conditional on
`Theta`, the anchor and the iid row sequence are independent.  Therefore

```
lambda(da,dw)
   =integral kappa_theta(da) theta(dw) d eta(theta),   (13)
```

where `eta=Law(Theta)`.  The full permutation-invariant sigma-algebra of
the marked array is `sigma(A,Theta)`; the row empirical tail itself is only
`sigma(Theta)`.

## 4. Exact constraints on `Theta`

For `J subset {1,...,s}`, write `theta_J` for the corresponding marginal of
`theta on E=X^s`.  The remote row is a proper part of the anchored
`r`-tuple, so

```
integral theta d eta(theta)=mu^s.                     (14)
```

Replication gives some almost-sure marginal information, but not all of
it.  If `2|J|<=s`, take the same `J`-subblock in two different rows.  The
total number of selected coordinate algebras is at most `s`, hence their
joint law is product.  Conditional iid then yields, on a countable
generating class,

```
E[theta_J(B)^2]=mu^J(B)^2,
E[theta_J(B)]=mu^J(B).                                (15)
```

Thus

```
theta_J=mu^J almost surely whenever 2|J|<=s.          (16)
```

In particular every one-coordinate marginal of `Theta` equals `mu` almost
surely.  For larger proper `J`, only the averaged identity in (14) is forced
by the available order count.  Secret-sharing kernels vary precisely in
the unforced top remote interaction.

The proper anchored marginals of `lambda` give, for `|J|<=s-1`,

```
integral kappa_theta(C) theta_J(B) d eta(theta)
    =mu(C) mu^J(B).                                   (17)
```

The full anchored law is instead

```
integral kappa_theta(C) theta(B)d eta(theta)
    =lambda(C times B),                               (18)
```

which is nonproduct for suitable `C,B`.  Equations (14)--(17) are averaged
constraints.  They do not say that `kappa_theta=mu` or
`theta=mu^s` pointwise.

## 5. Relation with the common predictor `Q`

Use the finite fixed quantization `Q` of the R-028 future-tail predictor
from R-032, and let `p` be its fixed pure row kernel.  Along every retained
row, after changing sign if necessary,

```
E[Q p(W_(m,j))]->c>0.                                 (19)
```

In the exchangeable limit define

```
b(theta)=E[Q|Theta=theta],
h(theta)=theta(p).                                    (20)
```

Conditional independence in (11) gives the exact identity

```
c=E[b(Theta)h(Theta)].                                (21)
```

If `|Q|,|p|<=1`, then

```
||b(Theta)||_2>=c,
||h(Theta)||_2>=c.                                    (22)
```

Thus the empirical directing tail is nontrivial and carries a nonzero
projection of the common anchor predictor.  Infinite replicated rows
recover `Theta` and hence `b(Theta)`, but in general they do not recover
`Q` itself:

```
E[Q | Theta,W_1,W_2,...]=E[Q|Theta]=b(Theta).          (23)
```

The residual `Q-b(Theta)` is conditionally independent of all rows.  The
noisy secret-sharing model in Section 8 makes this residual nonzero while
saturating (21).

## 6. Why extremality does not collapse the directing measure

The separated off-diagonal cluster set need not itself be convex.  If one
passes to its closed convex hull and chooses `lambda` extreme there, the
finite permutation average (9) gives no new decomposition: every summand
was deliberately chosen to converge to the same `lambda`.  The de Finetti
integral (13) is a different, point-conditioned decomposition, not a
mixture over row indices or over separated off-diagonal joinings.

Likewise, one may choose `lambda` extreme in a compact convex class of
invariant properly independent self-joinings, or take an ergodic component
after forgetting off-diagonal origin.  Formula (13) is not an admissible
convex decomposition in either class.
For a typical `theta`, the component

```
kappa_theta times theta                              (24)
```

has three defects:

1. `kappa_theta` need not equal `mu`;
2. the larger proper marginals of `theta` need not be product;
3. the component is normally not invariant under the diagonal action.

The last point is structural.  Let

```
R(theta)=(T^s)_*theta.                                (25)
```

The empirical field is equivariant, so `eta` is `R`-invariant and the
conditional kernels move covariantly along the `R`-orbit.  Extremality of
`lambda` permits a nonconstant **ergodic factor** `Theta`; it rules out only
nontrivial decompositions into invariant measures.  It does not make every
equivariant factor constant.

If one averages (24) along its `R`-orbit to recover invariant measures, one
has performed an ergodic/Choquet decomposition of an abstract joining.
There is no reason for the resulting component to be an off-diagonal
cluster point.  Even though product proper marginals survive ergodic
decomposition of an invariant joining (each `mu^J` is ergodic because `T`
is mixing), off-diagonal origin is not inherited by those components.

The coordinatewise secret-sharing systems in Section 8 are mixing under
the simultaneous shift.  Their anchored one-row laws are therefore
ergodic, hence extreme among all invariant measures, while their directing
measures remain visibly nonconstant.  This is an explicit extremality test,
not merely a formal objection.

## 7. Empirical-cell conditioning and its discontinuity

Let `D_m subset P(E)` be an empirical cell and put

```
C_m={x:L_m(x) in D_m}.                                (26)
```

Conditioning one symmetrized row on `C_m` gives

```
nu_m^C(A times B)
 =1/(K_m mu(C_m))
   sum_(j=1)^(K_m)
    integral 1_(C_m)(x)1_A(x)1_B(R_(m,j)(x))dmu(x).  (27)
```

The new weight `1_(C_m)` depends on all `K_m` moving rows.  Formula (27) is
not an unweighted off-diagonal joining, and ordinary mixing supplies no
uniform estimate for it.  Its anchor marginal is `mu(.|C_m)` and its remote
marginal is the conditioned empirical average; either can fail the required
marginal and proper-product conditions.  A small cell also introduces the
uncontrolled factor `1/mu(C_m)`.

At the limit, conditioning (13) on a cell `D` of `Theta` gives

```
lambda_D
 =1/eta(D) integral_D kappa_theta times theta d eta. (28)
```

This may be a useful abstract component, but (27) shows exactly why it is
not a newly constructed off-diagonal limit of fixed observables.

Three discontinuities must be kept separate.

1. **Conditional kernels.**  For a Bernoulli automorphism,
   `(x,T^n x)_*mu->mu^2`, while the finite conditional kernel of the second
   coordinate given the first is always the point mass `delta_(T^n x)`.
   These kernels do not converge in total variation or `L^1` to the
   constant kernel `mu`.  Weak convergence of graph measures therefore
   does not commute with disintegration.
2. **Moving events.**  In a binary Bernoulli shift, condition the graph
   joining of `(x,T^n x)` on
   `{x_0=(T^n x)_0}`.  The unconditioned graph joinings converge to product,
   but the conditioned limits retain the fixed relation `x_0=y_0`.  The
   conditioning event is a moving function on the original base, and the
   resulting measure is not diagonally invariant.
3. **Extreme/ergodic components.**  On the binary full shift, the invariant
   probability on the periodic orbit of the word `0^m1^m` is ergodic, but
   these measures converge to
   `(1/2)delta_(0^infinity)+(1/2)delta_(1^infinity)`, a nonergodic measure.
   Ergodic-component selection is not continuous under weak convergence.

If `D` is exactly invariant under (25), then its finite pullback `C_m` is
`T`-invariant because `L_m(Tx)=R(L_m(x))`.  Mixing makes `T` ergodic, so
`mu(C_m)` is zero or one.  A nontrivial invariant component appearing only
in the limit must therefore be approximated by moving almost-invariant
cells, returning to (27); it cannot be selected by a fixed positive-measure
invariant conditioning event at finite stages.

## 8. Exact secret-sharing tests

### 8.1 Noisy binary secret

Let `H,A_1,A_2,...` be independent fair signs and let `E` be an independent
sign with mean `rho`, where `0<|rho|<1`.  Put

```
Q=H E,
W_j=(A_j,H A_j).                                      (29)
```

Every two distinct variables among `Q` and all row coordinates are
independent fair signs, while

```
E[Q A_j (H A_j)]=rho.                                 (30)
```

Conditional on `H`, the rows are iid with directing law

```
theta_H(a,b)=(1/2) 1_(b=Ha).                          (31)
```

The measure `Theta=theta_H` determines `H`, but it does not determine `Q`
because the independent noise `E` remains.  For `p(a,b)=ab`,

```
h(Theta)=H,
b(Theta)=rho H,                                       (32)
```

so (21) is exact.

Take independent copies of `H,E,A_j` at every integer time and shift all
sequences simultaneously.  Every coordinate process is Bernoulli, the
whole marked array is mixing, and its anchored one-row law is ergodic and
pairwise independent but nonproduct.  Thus mixing invariance, extremality,
exact exchangeability, fixed marginals of `Theta`, and a noisy unrecovered
anchor are mutually compatible.  This joining is not an off-diagonal limit
of the Bernoulli shift; it tests only the structural claims made after that
origin tag has been discarded.

### 8.2 Polynomial shares at every order

Let `s=r-1`, choose a prime field `F_q` with at least `s+1` elements, and
fix distinct nonzero evaluation points `t_1,...,t_s`.  Let `H` be uniform in
`F_q`.  Conditional on `H`, independently for every row choose

```
P_j(t)=H+C_(j,1)t+...+C_(j,s-1)t^(s-1),              (33)
```

with uniform independent coefficients, and put

```
W_j=(P_j(t_1),...,P_j(t_s)).                          (34)
```

Vandermonde invertibility gives:

* every proper subtuple of one row is uniform and independent of `H`;
* the full row is itself uniform on `F_q^s` after averaging over `H`;
* the full row determines `H` by interpolation;
* arbitrary selections of at most `s` coordinates across different rows
  have product uniform law.

Let `E` be independent noise on `F_q`, set `Q=H+E`, and assume a nontrivial
additive character of `E` has expectation `rho` with
`0<|rho|<1`.  Then `Q` is uniform, every proper selection among the anchor
and a row is product, and the full anchored row has a noisy interpolation
defect of amplitude `rho`.  The directing law is `theta_H=Law(W_j|H)`; it
determines `H` but leaves the noise in `Q` unrecovered.

Applying this construction independently at every integer time again gives
a Bernoulli, hence mixing and ergodic, simultaneous shift.  It realizes the
constraints (14)--(23) for every finite order and shows that neither
polynomial interpolation, extremality, empirical conditioning, nor
Choquet selection forces the directing kernel to be product.

## 9. Outcome and reopening condition

Finite random symmetrization improves R-026 in four exact ways:

1. row exchangeability is exact at every stage, with no Ramsey loss;
2. the finite law is sampling without replacement from `L_m`, with the
   quantitative iid error `k(k-1)/K_m`;
3. the Loeb/de Finetti directing measure is exactly the empirical-tail
   variable and gives the marked disintegration (13);
4. the common R-028 predictor has a nonzero projection onto that empirical
   tail, quantified by (21)--(22).

The gain stops there.  `Theta` is moving-Loeb measurable, not necessarily
constant-anchor measurable.  Its point components fail invariance or the
prescribed marginals, and empirical-cell conditioning inserts the moving
weight (27).  Extremality controls invariant admissible decompositions, not
the equivariant noninvariant fibers in (13).  The noisy and polynomial
secret-sharing shifts saturate every surviving constraint while remaining
ergodic.

Reopen this route only with a new theorem proving that a positive-measure
empirical cell can be selected by **fixed** observables while preserving
unweighted off-diagonal origin and every proper product marginal, or with a
cyclic hyperpower identity forcing `Theta` (not merely its low marginals) to
be product.  Either assertion must use the one-generator relations between
different rows; exchangeability and de Finetti alone do not contain them.
