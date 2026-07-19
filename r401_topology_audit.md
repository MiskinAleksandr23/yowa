# Independent topology audit of R-401

## Verdict

The main claims in `stationary_law_baire_r401.md` survive the requested
audit.  In particular, I found no reversal of semicontinuity, no sign or
overlap error in the cut estimate, and no failure of the exact rare-reset
`bar d` computation.  There is one necessary alphabet qualification and
two places where wording should be read carefully.

## 1. Weak topology and Borel class

For fixed cylinders and a fixed lag the correlation defect is continuous
in the weak topology.  The coefficient `alpha_(k,N)` is a countable
supremum of these continuous functions, hence is **lower** semicontinuous:

```text
{alpha_(k,N)>a} is open,    {alpha_(k,N)<=a} is closed.
```

Thus

```text
Mix = intersection_(k,q) union_N {alpha_(k,N)<=1/q}
```

is correctly an `F_(sigma delta)` set (a countable intersection of
countable unions of closed sets).  The converse passage from cylinders to
arbitrary measurable sets has a time-uniform symmetric-difference bound,
so it does not lose the tail quantifier.  The second orientation in the
definition is equivalent to the first after exchanging the events and
using invariance; it also correctly covers negative lags.

The fixed-row functional is continuous, so `|Gamma|>=eta` is closed, and
the infinitely-often condition is correctly
`intersection_M union_(m>=M)D_m`, again `F_(sigma delta)`.

## 2. Hidden phase

The parity-block calculation is exact.  Conditional on the phase, every
proper subset of a parity block is uniform; hence any total set of fewer
than `ell` coordinates is iid uniform.  For the length-`ell` parity event,

```text
P(C)=(ell+1)/(2ell),
P(C and sigma^(-m ell)C)=(ell+3)/(4ell)
```

once the two tested block families are disjoint.  Their difference is
exactly `(ell-1)/(4ell^2)`.

For measurability of the phase, the wording about independent tests can
be made fully explicit.  At a wrong offset `s`, write `A_j` for the parity
of the first `s` bits of the `j`-th true block.  Then the parity of the
wrongly aligned window is

```text
Z_j=A_j+A_(j+1) mod 2,
```

with the `A_j` iid fair.  Consequently the wrong-offset parity sequence
has fair frequency `1/2` (indeed its finite-dimensional law is iid fair),
whereas the true offset is identically even.

## 3. Density claims

The positive-Markov density argument is valid: mixing an arbitrary
balanced `(L+1)`-block flow with positive iid flow gives a positive
balanced flow, and its context chain is the primitive full de-Bruijn
graph.  The periodic density argument is also valid: rationally
approximate the flow, add a vanishing positive balanced connector flow,
scale to integer multiplicities, and take one Euler circuit.

**Necessary qualification:** density of *nontrivial* periodic laws,
density of nonmixing laws, and empty interior of mixing require
`|A|>=2`.  They are false on the singleton alphabet, where the stationary
law space is one point and its shift is mixing.  The Bernoulli/de-Bruijn
claim likewise tacitly uses a nontrivial cylinder.  With `|A|>=2`, all
these statements are correct.

## 4. Two-block cut

After translating the cut at `n_j` to zero, the left product is supported
in

```text
[-(n_j-n_0),0]
```

and the right product in

```text
[g_j,g_j+(n_(r-1)-n_(j+1))].
```

Both fit the `k_j` algebras exactly.  For `[-1,1]` functions, rescaling to
`[0,1]` and applying layer cake gives `|Cov(F,G)|<=4 alpha`; the factor
four is correct.  Hence a centered pure top moment of height `eta` gives
`alpha_(k_j,g_j)>=eta/4` and therefore
`M_(k_j,eta/8)>g_j`.  The triple specializations in (5.7) have the correct
side complexities and gaps.

## 5. `bar d`

In a stationary joining with mismatch `e`, the translated joint cylinder
changes by at most `(s+t)e`, and its product of marginals by at most
another `(s+t)e`.  Therefore (6.2) has the correct constant
`2(s+t)`, uniformly in every signed lag, and (6.3) correctly becomes
`4(k+1) bar_d`.  For an `r`-fold cylinder intersection the corresponding
uniform defect bound is `2S bar_d`; this proves closure of each fixed
mixing order and hence of all orders, one finite `r` at a time.  Cylinder
approximation under the limiting law is uniform in the moving tuple.

The gluing argument for summable adjacent stationary couplings is valid.
The phrase "coordinates stabilize" should mean: every fixed coordinate
eventually stabilizes almost surely, with a stabilization index that may
depend on the coordinate.  It must not be read as uniform eventual
equality of the entire bi-infinite names.

## 6. Exact rare-reset distance

The equality `bar_d(nu_delta,nu_0)=1/2` is correct.  For a target
`L`-state, its two predecessors differ in the leaving bit.  Because the
recurrence includes the coefficient at `p_0=0`, the two required noise
bits are opposite, so their transition probabilities sum to one.  Thus
the uniform `L`-block law is stationary.  When `0<delta<1`, both appended
symbols have positive probability and the state graph is the primitive
full de-Bruijn graph; when `delta=0`, every target has one predecessor and
the transition is a finite permutation.

A mixing system has only the product joining with any finite invertible
system, even if the finite invariant law has several cycles.  Indeed,
decompose finite-system functions into permutation eigenfunctions and
conditionally project them onto the mixing system.  Nontrivial
eigenvalues give zero, while the zero-mean eigenvalue-one part projects
to a zero-mean invariant function and also vanishes.  Hence every
stationary joining here is product.  Both coordinate bits are uniform,
so product mismatch is exactly `1/2`; the product joining attains it.

## Final classification

Apart from the explicit `|A|>=2` qualification and the two wording
clarifications above, the audited topology, density, cut, and `bar d`
claims are verified as stated.  No theorem-strength missing step is
hidden in these lemmas; the finite-intersection requirement identified in
R-401 remains separate.
