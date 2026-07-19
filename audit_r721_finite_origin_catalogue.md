# Independent hostile audit of R-721

Frozen primary artifacts:

```text
finite_origin_catalogue_r721.md
SHA-256 ffa3aba89b299592d30683a501ed5b0356035853c4185b3775166b880bdcad30

verify_r721_finite_origin_catalogue.py
SHA-256 8ccdf8ea532dc64a111ffc3229af0f72927a4786387d5d70def7519b065f6f63

finite_origin_catalogue_r721.sha256
SHA-256 3ff2df55d1a52c36425c3a2826249077409fe4c094f5e6eaacbc980662420011
```

The frozen manifest is exact and the primary checker passes.

## Verdict: ACCEPT in the finite, near-iid, translation-consistent scope

The main local interpolation theorem is correct.  For a finite set of
distinct normalized nonempty Laurent supports, the Gibbs pressure moment
map has identity derivative at the fair iid process.  The analytic inverse
function theorem therefore realizes an arbitrary sufficiently small vector
of orbit moments in one full-support primitive finite-range Markov sign
process.  This is a genuine arbitrary-finite-catalogue result, not merely a
top/proper-check calculation.

The concrete R-099/R-510 certificate also survives independent exhaustive
checking:

```text
forced nonempty translation orbits                         24
nonempty physical characters on the nine grid sites       511
distinct normalized translation orbits                    487
physical rho characters (three rows plus three columns)      6
physical rho^2 characters (the deleted-square top)           1
remaining zero physical characters                         504
```

Its exact five-site marginal is the positive common-anchor conditional
square, including conditional independence of the two arms and the complete
deleted-square Gram table.  The R-099 shared-edge-noise array does impose
`chi_R=1`, but an independent biased-noise enumeration confirms that this is
an extra completion choice: the same forced six line laws and iid open
corner coexist with `E chi_R=rho^2` in the compatible table.  Hence the hard
value one cannot be imported as a forced origin identity.

The conclusion is correctly fenced.  It rules out a fixed finite scalar
catalogue as a universal route from merely `rho!=0` to the stated lower
frame/endpoint response.  It does not give a catalogue-uniform radius, one
process for an infinite nested family, a moving-test limit exchange, or a
multiple-mixing counterexample.  It does not close B0.

One harmless convention should be made explicit in any later reuse: if the
catalogue consists only of the singleton support, then the proof's
`D=max_i max supp(A_i)` is zero.  The order-zero de Bruijn presentation is
the one empty-word state with two positive labelled loops, equivalently one
may take memory `max(1,D)` and let the potential ignore the stored bit.  This
gives the biased iid process.  Thus this is a presentation edge, not a gap
in the theorem or a reason to alter the frozen primary.

---

## 1. Hostile audit of the full finite Walsh compiler

Let `A_1,...,A_s` be distinct normalized nonempty supports and let

```text
f_i(x)=chi_(A_i)(x).
```

For the finite-range potential `sum_i lambda_i f_i`, Perron--Frobenius
theory on the binary de Bruijn graph gives analytic pressure and an analytic
moment map

```text
F_i(lambda)=E_lambda f_i.
```

At the fair iid point all nonempty characters are centered.  Consequently
the Hessian entry is

```text
partial_j F_i(0)
 =sum_(n in Z) E_0[chi_(A_i) chi_(u^n A_j)]
 =sum_(n in Z) 1_{A_i=u^n A_j}.                       (1.1)
```

There is no missing overlap term in (1.1).  At fair iid, a product
character has nonzero expectation precisely when every raw sign occurs an
even number of times, which here means equality of the two supports.  Since
both representatives have minimum exponent zero, equality after a shift
forces `n=0`; distinctness then forces `i=j`.  A nonempty finite support has
no nonzero translation stabilizer.  Therefore

```text
DF(0)=I_s.                                             (1.2)
```

The independent checker exhausts every normalized support in a six-site
window and every possible overlap shift, obtaining exactly (1.2).  The
argument itself is window-independent.

The analytic inverse function theorem supplies an open image around zero;
shrinking inside it gives the asserted sup-norm cube.  The equilibrium law
is a finite-step stationary Markov law.  Primitivity gives positive
probability to every finite sign word and exponential mixing, which implies
mixing of every fixed finite order.  None of these conclusions asserts that
the inverse radius is uniform in the number or span of supports.

### 1.1 The order-zero edge case

If `C={{0}}`, the displayed memory length is `D=0`.  With the standard
labelled-edge convention the order-zero graph has one state and two loops
of weights `exp(lambda)` and `exp(-lambda)`.  Its pressure and moment are

```text
p(lambda)=log(2 cosh lambda),
F(lambda)=tanh lambda,
F'(0)=1.                                             (1.3)
```

This is just a full-support biased iid sign process.  Alternatively, using
an order-one graph makes the proof completely conventional.  The frozen
statement remains true as written; only the graph convention is implicit.

---

## 2. Exact local consistency and full tables

The four quotient rules in the primary are necessary:

1. repeated raw sites cancel in a sign character;
2. the empty support is the constant one;
3. stationarity identifies translated nonempty supports;
4. duplicate orbit labels must request one common value.

After quotienting, (1.2) makes these rules sufficient in a neighbourhood of
the fair iid table.  “Exact local criterion” must retain that neighbourhood
qualification.  It is not a global moment-polytope characterization, and
the primary never uses it as one.

If every nonempty character of a finite physical block is included, Walsh
inversion determines the entire joint law.  Thus conditional independence
is not inferred from a few correlations: it is encoded in the requested
full law and inherited exactly by the compiler.  Full support makes every
conditioning denominator positive.  The only prerequisites are those
stated in the primary:

```text
* the desired table is translation-consistent;
* all its nonempty moments approach zero in the iid limit.
```

The second condition excludes hard nonempty constraints such as
`chi_R=1` from the local IFT, exactly as it should.

---

## 3. Independent reconstruction of the 24/487 catalogue

For

```text
a=-10, b=100, c=-1000, d=10000,
P={0,a,b}, Q={0,c,d},
A={a,b}, B={c,d}, R=A triangle B,
```

all nine pairwise sums in `supp(PQ)` are distinct.  Rows are translates of
`Q`, columns are translates of `P`, and symmetric-differencing all three
rows or all three columns gives the same nine-site grid support.  Their
combined product is therefore the empty character, the pointwise R-099
identity.

The independent quotient of

```text
* all nonempty proper P and Q subchecks plus their tops;
* every nonempty character of the iid four-site open corner;
* all nonempty proper R subchecks plus the rho^2 top
```

has the exact weight profile

```text
weight 1:  1 orbit
weight 2: 11 orbits
weight 3: 10 orbits
weight 4:  2 orbits
total:    24 orbits.                                  (3.1)
```

No orbit receives incompatible targets.  In particular the two top triples,
the iid rectangle, and the four-site deleted-square top are all distinct.

Closing under all nonempty subsets of the nine physical sites gives `511`
physical Walsh basis elements.  Independent normalization gives `487`
orbits.  Exactly three physical translates of `P` and three of `Q` occur;
exactly one physical subset is the support `R`.  Consequently the proposed
density is

```text
2^(-9)[1+rho sum_(six lines) chi_line+rho^2 chi_R].     (3.2)
```

The triangle inequality gives the advertised sufficient strict-positivity
condition

```text
6|rho|+rho^2<1.                                       (3.3)
```

At the exact rational probe `rho=1/13`, the independent checker enumerates
all `512` sign assignments and all `511` nonempty moments of (3.2).  It
recovers precisely six `rho` coefficients, one `rho^2` coefficient, and
`504` zeros.

---

## 4. The common-anchor square is recovered as a full law

On the five-site star `S={0,a,b,c,d}`, marginalizing (3.2) kills the other
four line characters and leaves

```text
2^(-5)[1+rho chi_P+rho chi_Q+rho^2 chi_R]
 =2^(-5)(1+rho chi_P)(1+rho chi_Q),                   (4.1)
```

because `P triangle Q=R`.  Exact enumeration confirms (4.1) pointwise.
Conditioning on the anchor gives

```text
Law(A-arm,B-arm | x)
 =2^(-2)(1+rho x chi_A)
  2^(-2)(1+rho x chi_B),                              (4.2)
```

so the arms are conditionally independent.  For an `A`-arm character `S`,
the conditional expectation is

```text
1                         if S is empty,
rho x                     if S=A,
0                         otherwise.                  (4.3)
```

Averaging products of (4.3) over the fair anchor gives the complete
deleted-square Gram table: constant entry one, top/top entry `rho^2`, and
all other entries zero.  Thus there is no hidden inference from top moments
alone and no division-by-zero issue.

This audit does not reinterpret every mixed-anchor form as a literal
same-anchor square.  R-721's concrete crosswalk uses one literal
common-anchor square; the later all-anchor provenance question is a separate
typing issue and is not needed for the local compiler theorem.

---

## 5. Why the shared-noise hard value is optional

For the R-099 `3 by 3` static completion, take iid fair corner signs
`X_00,X_01,X_10,X_11`, independent signs `E_0,E_1,N` of mean `rho`, and set

```text
R_i=E_i product_j X_ij,
C_j=E_j product_i X_ij,
Z=N R_0 R_1=N C_0 C_1.                               (5.1)
```

The audit checker enumerates this biased law exactly.  Every one of the six
rows and columns has zero proper Walsh moments and top moment `rho`; the
open corner is iid.  Nevertheless, for the R-721 four-site support,

```text
chi_R=X_10 C_0 X_01 R_0=1                            (5.2)
```

pointwise.  Equation (5.2) uses the repeated edge noise `E_0` twice.

The compatible law (3.2) has exactly the same forced line and corner
marginals but `E chi_R=rho^2`.  For `|rho|<1` these two completions differ.
Their coexistence proves that (5.2) is not implied by the R-099 forced
catalogue.  Merging the whole optional shared-noise law with the R-510
square would manufacture, rather than discover, a contradiction.

---

## 6. R-519 and the lower-frame boundary

At any fixed R-519 depth there are finitely many raw occurrence times.
Every scalar product of occurrence signs reduces to one finite Laurent
support, so Theorem 1.1 applies after orbit quotienting.  The support-weight
firewall is sound in the stated raw complete-injective sector:

```text
complete-injective 2R occurrences:  2R distinct source words,
newest absolute-square diagonal:    at most R distinct source words.
```

Translation cannot identify supports of different cardinality.  Terms
which cancel are correctly sent to the collision sector rather than being
called complete-injective.

The matched repeated-address normalization is also correct:

```text
2^(R-1) sigma^(2R) rho_n^2 (N-1)N^(1-R),  N=R^d.      (6.1)
```

For fixed `R>=6`, (6.1) is positive at each finite depth and decays like
`N^(2-R)`.  Positivity of

```text
U_d=<x_d,P_d^arm x_d>
```

therefore gives no catalogue-independent lower angle.  The finite compiler
shows that a fixed finite list of otherwise unforced endpoint characters
may be assigned zero for sufficiently small `rho`; it does not replace the
separate R-519 moving-depth estimates.

The primary's conclusion must and does remain conditional on the absence
of an actual orbit collision between a protected character and an endpoint
character.  Such a collision would be a genuine finite obstruction.  The
displayed support ledger rules it out for the typed fixed-payload
complete-injective sector under discussion, not for every imaginable
nonlinear or moving observable.

---

## 7. Quantifier attacks and scope verdict

The hostile attacks and outcomes are:

| Attack | Outcome |
|---|---|
| Hidden degeneracy of the arbitrary-orbit moment map | Fails: the iid integrated covariance is exactly the identity. |
| Extra stationary consistency constraint near iid | Fails after Laurent cancellation and orbit quotienting. |
| Wrong `24` or `487` count | Fails by independent exhaustive enumeration. |
| Selected correlations silently promoted to conditional independence | Fails: all finite Walsh coefficients are prescribed and the full law is positive. |
| Import `chi_R=1` from the R-099 adversary | Invalid: it is an optional shared-noise completion and conflicts with another compatible completion. |
| Infer a uniform radius from the IFT | Explicitly disclaimed; `epsilon_C` may shrink with the catalogue. |
| Diagonalize the compilers into one mixing process | Explicitly disclaimed; a weak limit may lose mixing. |
| Claim a one-transformation off-diagonal counterexample | Explicitly disclaimed. |
| Claim B0 false or closed | Explicitly disclaimed; B0 remains open. |

Accordingly R-721 is accepted exactly as a finite-catalogue no-go and
quantifier firewall.  The only noted issue is the harmless implicit
order-zero de Bruijn convention.  No repair of the frozen primary is
required.
