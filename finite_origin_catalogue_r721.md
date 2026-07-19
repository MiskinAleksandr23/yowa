# R-721 — finite origin-compatible catalogues and the B0 lower-frame gap

## 0. Verdict

The finite additive route does not close B0.

There is an exact local completeness theorem behind the finite-catalogue
stress in R-690.  Let `C` be **any** finite family of nonempty Laurent
supports, not only subchecks of one row.  First cancel repeated occurrences,
normalize by translation, and retain one representative of every translation
orbit.  Then every sufficiently small real moment vector on `C` is realized
by one two-sided, full-support, primitive finite-range Markov sign process.
The radius depends on the complete catalogue.

This theorem compiles a full finite Walsh table.  In particular it includes

```text
* every proper and top check of finitely many bad-row shapes;
* every R-099 row, column, open-corner and sum-grid character;
* every finite R-510 conditional-square probability/Gram table;
* every scalar character in a finite R-519 box, collision, arm-completion,
  or fixed-payload complete-injective calculation.
```

The exact consistency test is equally simple locally.  Empty supports have
moment one.  Laurent translates must have the same requested moment.  There
is no further small-moment restriction.  The identities

```text
chi_A chi_B=chi_(A+B),          Phi_A Phi_B=Phi_(AB)               (0.1)
```

hold automatically in the realizing process.  Thus coincident sites,
commuting sum grids, and products of syndrome signs are handled before the
moment map, rather than added as independent constraints.

The complete R-099/R-510 crosswalk below has no conflicting orbit.  A
concrete signed-time example has 24 forced nonempty orbits.  Closing its
entire nine-site Walsh table gives 511 physical characters and 487
translation orbits; the generalized R-690 map compiles all of them for
small nonzero `rho`.  One tempting table is genuinely incompatible: the
particular shared-noise static array of R-099 Proposition 6.1 sets one
four-site character to one, whereas the R-510 square sets it to `rho^2`.
That hard value is a feature of the optional static adversary, not a forced
consequence of the one-source sum-grid theorem, so it supplies no
contradiction for B0.

Consequently no fixed finite scalar-moment catalogue can force an
origin-weighted lower frame or a nonzero fixed-payload complete-injective
response from the assertion `rho!=0`.  A successful B0 argument must use a
genuinely non-finite operation: a catalogue-uniform radius at one fixed
`rho`, one common process controlling an infinite nested catalogue, or a
moving-test/ordered-limit theorem which cannot be reduced to finitely many
Walsh moments.  R-690 supplies none of these quantifier exchanges.

This is an implication stress, not a counterexample to multiple mixing.
Every compiled process is exponentially mixing of all orders, and a
different potential may be used for each finite catalogue.  B0 remains
open.

All Laurent algebra below is over

```text
R=F_2[u,u^(-1)].
```

## 1. The arbitrary finite-orbit interpolation theorem

For a finite Laurent polynomial `A`, write

```text
chi_A(X)=product_(a in supp A) X_a.                              (1.1)
```

If the same site occurs twice, it cancels over `F_2`.  For nonempty `A`,
let

```text
nor(A)=u^(-min supp A) A.                                       (1.2)
```

This is the unique representative of the translation orbit of `A` whose
minimum exponent is zero.

### Theorem 1.1 (full finite Walsh compiler)

Let

```text
C={A_1,...,A_s}                                                  (1.3)
```

be any finite set of distinct normalized nonempty Laurent polynomials.
There is `epsilon_C>0` such that every real vector

```text
z=(z_1,...,z_s),             ||z||_infinity<epsilon_C             (1.4)
```

is realized as

```text
E chi_(A_i)(X)=z_i,             1<=i<=s,                          (1.5)
```

by a stationary two-sided full-support primitive finite-state Markov sign
process.  The process is exponentially mixing and hence mixing of every
finite order.

#### Proof

After (1.2), put `D=max_i max supp(A_i)` and use the finite-range potential

```text
phi_lambda(x)=sum_i lambda_i chi_(A_i)(x).                         (1.6)
```

Its transfer matrix has the binary de Bruijn graph of order `D` as support
and strictly positive weights on every allowed edge.  It is primitive.
Perron--Frobenius theory gives an analytic pressure `p(lambda)` and a unique
equilibrium Markov process.  Its moment map is

```text
F_i(lambda)=partial_i p(lambda)=E_lambda chi_(A_i).                (1.7)
```

At `lambda=0` the process is fair iid, so `F(0)=0`.  The pressure Hessian is
the integrated covariance

```text
partial_j F_i(0)
 =sum_(n in Z) E_0[chi_(A_i) chi_(u^n A_j)].                       (1.8)
```

A fair-sign character has nonzero mean only when its support is empty.
Thus a summand in (1.8) survives exactly when `A_i=u^n A_j`.  Distinct
normalized orbit representatives exclude this unless `i=j,n=0`.  A
nonempty finite support has no nonzero translation stabilizer.  Therefore

```text
DF(0)=I_s.                                                        (1.9)
```

The analytic inverse-function theorem gives (1.4)--(1.5).  Primitivity
gives full support and exponential mixing.  QED.

Theorem 1.1 is the proof of R-690 Theorem 2.1 with the unnecessary
``top/proper subcheck'' restriction removed.  Nothing in (1.6)--(1.9)
uses that restriction.

### Corollary 1.2 (analytic finite tables)

Suppose each requested orbit moment is a real function `z_i(rho)` with

```text
z_i(rho)->0             as rho->0.                                (1.10)
```

Then the entire table is realized for all sufficiently small `|rho|`.
This includes targets `rho`, `rho^2`, and arbitrary finite polynomials in
`rho` without constant term.

If the catalogue contains every nonempty Walsh character of a finite list
of physical signs, Fourier inversion shows that (1.5) specifies their full
joint probability law, not merely selected correlations.  Because the
realizing process has full support, conditional probabilities are obtained
by ordinary positive denominators.  Hence a finite conditional-independence
or conditional-expectation table can be imposed by prescribing the full
Walsh table of the desired positive law; no hidden division or continuity
claim is used.

## 2. Exact consistency criterion

Start with any finite labelled catalogue of raw occurrences and derived
syndrome products.  Replace each labelled test by its Laurent polynomial.
Then perform the following quotient.

1. Equal raw times are the same variable.  Even multiplicities cancel.
2. An empty support is the constant character and has moment one.
3. Nonempty translates are normalized by (1.2) and deduplicated.
4. Every label which reaches the same normalized support must request the
   same moment.

Call a table satisfying these rules **translation-consistent**.  Theorem
1.1 says that every sufficiently small translation-consistent table is
realizable.  Conversely, every stationary sign process necessarily obeys
all four rules.  Thus these rules are the exact local criterion.

In particular,

```text
chi_A chi_B=chi_(A+B)                                      (2.1)
```

does not imply

```text
E chi_(A+B)=(E chi_A)(E chi_B).                            (2.2)
```

The left side of (2.1) is merely the catalogue coordinate indexed by
`nor(A+B)`, unless `A+B=0`.  Treating (2.2) as a forced identity is exactly
the false independence step which the finite compiler detects.

If a proposed catalogue gives a top orbit a nonzero target and the same
orbit a proper-zero or endpoint-zero target, it is incompatible and would
be a genuine finite obstruction.  For subchecks of one weight-`r` row this
cannot happen because translation preserves support cardinality.  Across
different amplified shapes it is possible only as an additional arithmetic
collision; R-099, R-510 and R-519 do not force such a collision.

## 3. R-099 in Laurent-orbit form

Let

```text
P=sum_i u^(a_i),             Q=sum_j u^(b_j).                    (3.1)
```

The sum-grid site in row `i`, column `j` is `a_i+b_j`.  Its horizontal
and vertical top characters are

```text
H_i=chi_(u^(a_i)Q),          V_j=chi_(u^(b_j)P).                 (3.2)
```

Every horizontal line is therefore a translate of `Q`, and every vertical
line a translate of `P`.  All their proper subchecks are translates of the
corresponding proper supports.  The R-099 row/column conclusion is encoded
by target `rho` on the two top orbits and zero on all their nonempty proper
orbits.

The zero-boundary sum-grid identity is exactly

```text
product_i H_i
 =chi_(sum_i u^(a_i)Q)
 =chi_(PQ)
 =chi_(sum_j u^(b_j)P)
 =product_j V_j.                                                (3.3)
```

Equivalently, the product of both sides is `chi_(PQ+PQ)=chi_0=1`.
Thus (3.3) is an empty-support cancellation.  The moment `E chi_(PQ)` is
not fixed by (3.3); if its nonempty orbit is otherwise unused, it may be
set to zero by Theorem 1.1.

The iid open corner is also a finite Walsh prescription: every nonempty
corner subset has target zero.  If two labelled corner subsets reduce to
the same support, they are deduplicated first.  An actual R-099 limiting
corner is iid, so a persistent nontrivial coincidence would already be
impossible.

## 4. R-510 conditional squares as a full finite table

Normalize two rows sharing the anchor as

```text
P_a=1+A,                 P_b=1+B,                              (4.1)
```

with disjoint remote supports.  Put `Y=chi_A`, `Z=chi_B`, and let `x` be
the anchor sign.  The pure noisy-parity conditional kernels are

```text
kappa_x^A(y)=2^(-|A|)(1+rho xY),
kappa_x^B(z)=2^(-|B|)(1+rho xZ).                              (4.2)
```

Their common-anchor relative product has density

```text
2^(-(1+|A|+|B|))
 (1+rho chi_(P_a))(1+rho chi_(P_b)).                          (4.3)
```

Consequently its complete nonconstant Walsh table is

```text
E chi_(P_a)=rho,
E chi_(P_b)=rho,
E chi_(P_a+P_b)=rho^2,                                      (4.4)
```

and zero on every other character of the star.  Since the two anchors
cancel,

```text
P_a+P_b=A+B.                                                (4.5)
```

After anchor deletion this is the amplified R-510 top character.  Formula
(4.3), not only the scalar in (4.4), is compiled by Corollary 1.2 after all
star characters are included.  In particular every scalar conditional
expectation and Gram entry is fixed by a positive full-support finite law.

It is a typing error to call `A+B` a proper-zero subcheck of the five-site
star.  It is the full top character of the anchor-deleted row.  The
pre-deletion relative square is not itself a PI row.

At finitely many further R-510 stages the same calculation replaces

```text
rho_n by rho_(n+1)=rho_n^2.                                (4.6)
```

Every moment in the resulting finite conditional-square tree is a finite
polynomial in `rho` without constant term, except deterministic empty
characters.  Hence every translation-consistent finite tree is covered by
Corollary 1.2.

## 5. A complete concrete R-099/R-510 catalogue

The following example audits signed times, all subchecks, coincident
translates, the full sum-grid law, and one literal conditional square.
Put

```text
a=-10,        b=100,        c=-1000,        d=10000,
P=1+u^a+u^b,                 Q=1+u^c+u^d.                   (5.1)
```

All nine sites in `supp(PQ)` are distinct.  The R-099 open corner is

```text
K=(1+u^a)(1+u^c),
supp K={0,a,c,a+c}.                                           (5.2)
```

The two remote arms and amplified top are

```text
A=u^a+u^b,       B=u^c+u^d,
R=A+B,           supp R={a,b,c,d}.                            (5.3)
```

After normalization and deduplication, the 24 forced nonempty orbits are:

```text
weight 1, target 0:
  (0)

weight 2, target 0:
  gaps 10,100,110,990,1000,1010,1100,9900,10000,10010,11000

weight 3, target rho:
  (0,10,110)                    [P]
  (0,1000,11000)                [Q]

weight 3, target 0:
  (0,10,1000)       (0,10,1010)
  (0,110,10010)     (0,990,1000)
  (0,990,1100)      (0,990,11000)
  (0,1000,1010)     (0,1100,11000)

weight 4:
  (0,10,1000,1010)              target 0       [iid corner]
  (0,990,1100,11000)            target rho^2   [R].             (5.4)
```

No orbit receives two targets.  In particular neither top triple is a
zero triple, and the amplified top is not the corner rectangle.
Multiplying all four signed exponents by an arbitrary positive integer
preserves the table and gives arbitrary separation.

Now close under **all** nonempty subsets of the nine physical sites in
`supp(PQ)`.  The 511 characters reduce to 487 nonempty translation orbits.
Set target `rho` on the `P` and `Q` orbit representatives, `rho^2` on the
`R` orbit, and zero on the other 484 orbits.  On the nine physical sites
this means:

```text
* the three row and three column top characters have moment rho;
* the unique R character has moment rho^2;
* the other 504 nonempty physical subsets have moment zero.             (5.5)
```

Fourier inversion gives the complete marginal density

```text
2^(-9) [1
        +rho (sum of the three row characters
               +sum of the three column characters)
        +rho^2 chi_R].                                             (5.6)
```

It is visibly positive when `6|rho|+rho^2<1`.  The five-site marginal on
`{0,a,b,c,d}` is exactly

```text
2^(-5)(1+rho chi_P)(1+rho chi_Q),                         (5.7)
```

so it is the full R-510 conditional-square law (4.3).  Every row and column
has the pure-top noisy-parity law, and the corner (5.2) is iid.  Theorem 1.1
applied to all 487 orbits realizes the entire law (5.6), for sufficiently
small nonzero `rho`, in one primitive stationary Markov process.  Equation
(3.3) and every other Laurent identity then hold pointwise.

### 5.1 Why the R-099 shared-noise stress must not be merged wholesale

R-099 Proposition 6.1 is one optional completion of the forced row, column,
and corner marginals.  For `s=2`, its shared edge noise gives, in the
notation of (5.1),

```text
chi_R=1                                                       (5.8)
```

pointwise.  The R-510 conditional square instead requires

```text
E chi_R=rho^2.                                                (5.9)
```

For `|rho|<1`, (5.8) and (5.9) conflict.  This does not isolate a forced
finite identity.  The R-099 theorem fixes the six line laws, the iid open
corner, and the common bottom-cell consistency; it does not fix the
four-site moment in (5.8).  The shared-noise model chose that extra hard
moment.  The compatible completion (5.6) chooses `rho^2` instead.

This distinction is also why one cannot feed the entire Proposition 6.1
law directly into the near-iid IFT: it has nonempty hard-one characters.
Only the genuinely forced origin-compatible table is relevant to R-721.

## 6. R-519 boxes and the two proposed endpoints

Fix any finite R-519 hierarchy depth.  Every raw occurrence time is a
finite sum of selected row offsets.  Every scalar product of occurrences
is therefore one Laurent character after symmetric-difference cancellation.
All collision, arm-Gram, completed, and complete-injective scalar entries at
that depth form a finite set of Laurent orbits.  Theorem 1.1 applies after
the quotient in Section 2.

### 6.1 Fixed-payload complete-injective response

For a raw sign payload, a complete-injective `2R`-occurrence character has
support weight `2R`.  An R-510 absolute-square diagonal repeats the newest
remote address data and has at most `R` distinct source words.  Translation
does not change support weight.  Thus the protected square orbit cannot be
the complete-injective orbit.

For any finite list of complete-injective payload characters not otherwise
forced, assign their orbit moments zero and assign the protected row and
square moments `rho,rho^2,...`.  For sufficiently small nonzero `rho`,
Theorem 1.1 realizes the whole table.  A finite cylinder payload is a finite
Walsh sum, so the same statement applies term by term.  Any term which
loses injectivity through cancellation belongs to the collision sector and
must not be relabelled as a complete-injective response.

Hence a finite list of origin-compatible scalar tests cannot infer a
nonzero fixed-payload injective response from `rho!=0`.  An actual orbit
collision between a protected top character and an endpoint would be the
missing finite identity; the address-duplication ledger of R-519 gives the
opposite support typing.

### 6.2 The positive arm completion

Positivity gives

```text
U_d=<x_d,P_d^arm x_d> >= 0                                    (6.1)
```

It does not give a lower angle between the moving flat vector `x_d` and the
nonzero protected response space.  The finite noisy-parity conditional
square is already sharp: the protected coefficient is squared, while its
matched repeated-address contribution at `N=R^d` has the normalized size

```text
2^(R-1) sigma^(2R) rho_n^2 (N-1)N^(1-R),                       (6.2)
```

with `rho_n=rho^(2^n)`.  For fixed `R>=6`, (6.2) tends to zero.  More
generally R-519 proves `U_d->0` after the collision completion and R-516
endpoint decay, despite a nonzero protected operator.

Every fixed prefix of this noisy-parity box table consists of moments which
vanish with `rho`, so it is compiled by Corollary 1.2 whenever it is
translation-consistent.  Therefore no depth-uniform lower frame with a
catalogue-independent positive constant can follow from a fixed finite
prefix.  At one fixed depth positivity may of course give a tiny
dimension-dependent contribution; (6.2) records exactly why that is not
the required B0 lower frame.

An even simpler finite operator stress is the kernel

```text
kappa_x(dy)=mu(dy)[1+epsilon xF(y)],                           (6.3)
```

where `F` is a full-role Walsh character.  Its deleted square is positive
on `F` with eigenvalue `epsilon^2` and annihilates every orthogonal tested
full-role character.  Prescribing its full finite probability table and a
finite list of orthogonal endpoint tests is again covered by Corollary 1.2.
This is the finite-dimensional form of the missing lower angle, not an
off-diagonal counterexample.

## 7. The exact quantifier firewall

The compiler proves

```text
for every finite C, there exists epsilon_C>0
such that all ||z||_infinity<epsilon_C compile.                  (7.1)
```

It does **not** prove

```text
there exists epsilon>0 such that every growing C_d compiles,             (7.2)
```

nor does it give one process which realizes all `C_d`.  The range in (7.1)
depends on the number of orbits and their spans.  It may shrink to zero.
A weak limit of the finite Markov compilers may preserve the requested
moments and lose mixing.  Thus (7.1) cannot be diagonalized into a
multiple-mixing counterexample.

This leaves three precise ways for B0 to escape the finite no-go.

1. Prove a uniform inverse/localization estimate for the actual nested
   catalogues at one fixed nonzero `rho`.
2. Use one common bad process and an infinite compatible catalogue to force
   a top/proper or top/endpoint orbit collision which no finite prefix
   forces.
3. Prove a moving-test continuity theorem which converts grouped
   conditional squares into the levelwise interleaved physical hierarchy,
   or otherwise supplies a fixed payload uniformly over depth.

Each item changes a quantifier or exchanges moving ordinary limits.  None
is a further finite scalar identity.

The hard boundary `|rho|=1` is outside the IFT neighborhood.  R-099's
norm-one Haar/ideal argument excludes that sector using the whole orbit
process.  It does not repair the soft finite-catalogue gap.

## 8. Conclusion

The R-099 sum grid and R-510/R-519 conditional squares do add genuine
one-source identities.  After every finite selection is translated into
Laurent supports, however, those identities are exactly symmetric-
difference cancellations and duplicate orbit labels.  The generalized
R-690 Hessian is the identity on the remaining nonempty orbit coordinates,
so their small moments are locally free.

The explicit 24-orbit and 487-orbit catalogues verify the full crosswalk,
including signed times, all subchecks, the iid corner, the common-anchor
relative square, and all joint Walsh moments.  No forced conflicting orbit
appears.  The only displayed conflict comes from adding an optional hard
shared-noise completion which R-099 never forces.

Status: completed finite-catalogue no-go.  B0 is not closed.  Its minimal
remaining input is genuinely infinite or moving: uniformity across growing
catalogues in one process, or an ordered-limit localization theorem.
