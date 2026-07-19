# R-551: independent audit of R-549 response alignment

## 0. Verdict

The principal mathematical claims of R-549 are accepted.  In particular:

1. the complete-sibling operator is a positive state-preserving Markov
   operator and its scalar on the binary top sector is exactly
   `||QF||_2^2`, hence at least the squared rectangle witness;
2. normal bistochastic scalar alignment is equivalent to convex order on
   standard probability spaces;
3. the Gaussian coefficient is sharply `N^(-1/2)` and the Bernoulli
   coefficient is sharply `N^((1-s)/2)`;
4. the report does not exchange same-index WOT products or the grouped and
   interleaved hierarchy limits.

No finite counterexample was found.  Two statements should be read with the
scope corrections recorded in Sections 2 and 6 below.  These corrections do
not invalidate any principal theorem.

## 1. Complete-sibling positivity and the exact coefficient

Let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),
Qh(x)=int h(y)kappa_x(dy),
F=product_(j=1)^s f_j,
t=|<f_0,QF>|,
```

where every proper coordinate marginal of `lambda` is product and the
`f_i` are centered, real, two-valued, and `L2` normalized.  Proper
productness gives `kappa_x^I=mu^I` for every proper remote set `I`, on one
common conull set.  The deleted conditional square has complete-arm Markov
operator

```text
M=Q^*Q.
```

Both `M` and conditional expectation onto
`G=join_j sigma(f_j)` are positive, unital, state preserving, and
contractive on every `L^p`.  Hence so is

```text
P_sib=E_G M.
```

Since `QF` is centered, `Q^*QF` has zero conditional expectation on every
proper remote coordinate set.  Its projection to `G` therefore lies in the
one-dimensional binary Hoeffding-top sector `span{F}`.  With `||F||_2=1`,

```text
P_sib F=aF,
a=<F,Q^*QF>=||QF||_2^2,
t^2<=a<=1.
```

Thus the coefficient is exact, not merely a lower estimate.  The same
number is the full rectangle moment
`E_rho[F(Y^0)F(Y^1)]` in the deleted square.

### Asymmetric two-valued stress at `s=2`

Take a two-point base law with `mu{1}=1/3` and

```text
f(1)=sqrt(2),        f(0)=-1/sqrt(2).
```

This is centered and `L2` normalized but is not sign-symmetric.  For
`theta=1/5`, the three-coordinate density

```text
1+theta f(x_0)f(x_1)f(x_2)
```

relative to `mu^3` is strictly positive and has all proper marginals
product.  With `F=f tensor f`, direct conditioning gives

```text
QF=theta f,
t=theta,
Q^*QF=theta^2F,
P_sibF=theta^2F.
```

This tests state preservation, positivity, and the exact eigenvalue without
using fair signs or symmetric two-valued atoms.

## 2. Exact scope of one-`T` provenance

R-425 realizes the deleted square as an ordinary separated `2s`-coordinate
off-diagonal cluster of the same transformation.  Consequently the
unprojected operator `Q^*Q` is exactly the complete-arm Markov operator of a
genuine one-`T` limiting joining.  This provenance statement is correct.

There is one useful precision concerning R-549 lines 250--253.  The
restriction

```text
E_G Q^*Q |_L-infinity(G)
```

is the Markov operator of the binary-factor projection of that joining, and
the scalar identity on `F` is therefore a literal finite-observable factor
identity along the same separated tuple.  If `E_GQ^*Q` is instead viewed as
an operator from the full source algebra to the full target algebra, its
associated full coupling first forgets the target beyond `G` and then makes
a relative-independent extension.  That full Markov coarsening is not
itself the original off-diagonal joining.  R-549 already correctly states
that `P_sib` need not be a Koopman weak limit and that `G` need not be a
dynamical factor; the phrase "all its finite factor distributions" should
be read only as referring to the displayed binary-factor joining.

The all-depth Rayleigh statement is also correctly typed.  From the two
cochannel identities one obtains

```text
M_dB_dz=B_dQ^*Qz,
<B_dF,M_dB_dF>=||QF||_2^2.
```

It gives a positive Rayleigh coefficient at every completed depth, not an
eigenvector statement and not a positive lift of the binary projection
through the Hilbert isometry `B_d`.

## 3. Convex-order characterization

Let `U in L1(mu)` and `V in L1(nu)` be real and centered on standard
probability spaces.  For real `c`, R-549 claims

```text
there is a normal positive unital state-preserving P with PU=cV
iff
Law(cV)<=_cx Law(U).
```

The necessity is conditional Jensen.  Normality permits the Markov operator
to be represented by a countably additive bistochastic coupling, under
which `PU=cV` is `E[U(X)|Y]=cV(Y)`.

For sufficiency, Strassen's theorem gives a coupling `(Z,W)` of
`Law(cV)` and `Law(U)` with `E[W|Z]=Z`.  Standardness supplies regular
conditional laws of `mu` over `U` and of `nu` over `cV`.  Sampling `X` from
the former over `W` and `Y` from the latter over `Z` yields the correct
marginals and

```text
E[U(X)|Y]=E[W|Z]=Z=cV(Y).
```

Thus both directions and the orientation of convex order are correct.
Normality and standardness are the hypotheses excluding finitely additive
or disintegration pathologies.

## 4. Exact Gaussian coefficient

For iid standard Gaussians `X_(j,w)`, put

```text
B_N=N^(-1/2)sum_w product_j X_(j,w),
D_N=product_j[N^(-1/2)sum_wX_(j,w)].
```

An orthogonal rotation whose first coordinate is the normalized row sum,
followed by conditional expectation onto those first coordinates, gives

```text
P_NB_N=N^(-1/2)D_N.
```

This is a positive unital state-preserving construction.  Its optimality
proof is exact.  If `R_w=product_jX_(j,w)` and
`m_(2k)=(2k-1)!!`, expansion gives

```text
E(sum_wR_w)^(2k)/m_(2k)^s
 =sum_(k_1+...+k_N=k)
   Mult(k;k_1,...,k_N)^s
   /Mult(2k;2k_1,...,2k_N)^(s-1).
```

Multinomial Vandermonde gives

```text
Mult(2k;2k_1,...,2k_N)>=Mult(k;k_1,...,k_N)^2.
```

For `s>=2` each summand is at most one, while the `N` one-block
compositions equal one.  The number of compositions is polynomial in `k`
for fixed `N`, so taking `2k`-th roots gives

```text
lim_(k->infinity)||B_N||_(2k)/||D_N||_(2k)=N^(-1/2).
```

`L^(2k)` contractivity proves the upper bound, including at `s=2`, and the
rotation attains it.  Mehler thinning multiplies the result by `rho^s` and
cannot improve it.

## 5. Bernoulli selector and noisy parity

For fair signs,

```text
||B_N||_infinity=sqrt(N),
||D_N||_infinity=N^(s/2).
```

Therefore any Markov alignment satisfies
`|c|<=N^((1-s)/2)`.  Independently averaging coordinate permutations in
the `s` roles makes every address tuple equally likely and gives equality.
The coefficient is consequently sharp, with `N^(-1/2)` at the endpoint
`s=2`.

The same proof actually works for every nonzero bounded pure tensor
`F=product_jf_j` on an iid role-address array.  Essential-supremum norms
give

```text
||B_NF||_infinity=sqrt(N)||F||_infinity,
||D_NF||_infinity=N^(s/2)||F||_infinity,
```

and permutation averaging still attains `N^((1-s)/2)`.  Hence asymmetric
two-valued factors introduce no loophole.

The statement that a noisy-parity scalar `theta!=0` does not change the
optimum is correct when `theta` multiplies the source and target response
simultaneously, as it does for `B_N(theta F)` and `D_N(theta F)`.  If only
one side were scaled, the coefficient would of course rescale; this
simultaneous-scaling hypothesis should be explicit when the summary is read
in isolation.

## 6. WOT chronology and the R-552 shallow-depth correction

The chronology ledger is sound.  Same-index multiplication is not WOT
continuous: for unitaries `U_m`, `U_m^*U_m=I` even when the weak limit `Q`
has `Q^*Q!=I`.  R-425 obtains `Q^*Q` from two successively and independently
escaping rows, followed by an ordered diagonal selection.  The `U_m`
paragraph is a generic unitary warning; the actual multi-arm `Q` has
different source and target Hilbert spaces and should not literally be
identified with one Koopman sequence.

Likewise, taking a relative square after a depth-`d` hierarchy is completed
groups whole grids, whereas the amplified literal hierarchy interleaves the
two choices digit by digit.  Identifying them would exchange moving nested
WOT limits and is not licensed.

The R-552 exact-kernel improvement is valid.  After restricting to the base
equality support, quotient injectivity factors into a row projection, a
column projection, and target-only versus remote-only no-incidence masks.
For a pair target its `S1` multiplier norm is bounded by

```text
(1+sqrt(v))^2=O(v),
```

uniformly in the complete suffix-word alphabet.  This replaces the old
`v!` estimate.

One scope correction is required when this lemma is used at total degree
near `3r`.  The estimate `c_a<=floor(2q/r)`, and hence `c_a=0` for
`q<r/2`, belongs to the all-pair degree-`2r` profile.  In the full R-539
window only three pair roles are guaranteed.  The safe uniform conclusion
is

```text
c_a<=floor(2q/3),
q-c_a>=ceil(q/3).
```

Thus the common-suffix factor is
`r^(-(ell-1)ceil(q/3)/2)`.  Together with the bound
`#{partitions of deficit q}<=n^(2q)`, this still removes the Bell/factorial
obstruction after choosing a sufficiently long fixed suffix; it merely
forbids importing the stronger all-pair exponent verbatim.

## 7. The one-column obstruction to the shallow Gaussian rotation

At `p=3R-4`, `s=R-1`, and `N=R^d`, the formal Gaussian coefficient is
`N^(-1/2)`.  For `d=K R/log R` this is `exp(-KR/2)`, much larger than the
finite-window comparator scale

```text
||g||_p^(1-s)=exp[-(1/2+o(1))R log R].
```

There is no contradiction inside the exact Gaussian construction.  For
even `p`, the one-column terms in the exact moment expansion give

```text
E|B_N|^p
 >=N^(1-p/2)(E|g|^p)^s.
```

Relative to the proposed Gaussian source moment `E|g|^p`, this contribution
is

```text
N^(1-p/2)(E|g|^p)^(s-1).
```

Since `log E|g|^p=(p/2)(log p-1+o(1))`, suppressing the one-column term
requires

```text
log N >=(1+o(1))s log p,
```

or approximately `d>=R` when `p` is proportional to `R`.  At
`d=Theta(R/log R)` the Gaussian source is therefore far outside the
triangular Gaussian-moment regime.  Its rare product tails are precisely
what permit the finite-array rotation coefficient.

For bounded physical payloads high moments may Gaussianize earlier, but the
orthogonal rotation no longer preserves their law.  Finite agreement with
Gaussian moments does not imply convex order: the Gauss--Hermite quadrature
stress has the entire finite window exactly while its support-radius
`L-infinity` bound excludes the Gaussian coefficient.  Consequently the
tail, convex-order, provenance, and limit-order issues rigorously invalidate
the proposed inference from a finite moment window to a physical Gaussian
rotation.  They do not prove that every possible new origin-sensitive
one-`T` alignment is impossible.

## 8. Final classification

```text
complete-sibling positivity and coefficient: accepted;
Q^*Q one-T provenance:                        accepted;
full P_sib provenance:                        finite-factor scope only;
convex-order iff:                             accepted;
Gaussian moment formula and N^(-1/2):         accepted;
Bernoulli N^((1-s)/2):                        accepted;
R-552 exact-kernel improvement:               accepted with q/3 scope;
shallow Gaussian rotation for physical laws:  not supplied;
order descent:                                unresolved.
```

This audit therefore accepts R-549 as a correct boundary theorem, subject
to the stated provenance and simultaneous-scaling clarifications.  It does
not promote any external Markov alignment to an ordinary one-`T` graph
joining and does not claim mixing of all orders.
