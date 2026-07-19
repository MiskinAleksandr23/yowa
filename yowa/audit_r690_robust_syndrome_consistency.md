# Independent hostile audit of R-690

## 0. Verdict

**Final verdict on the repaired primary text: ACCEPT.**  The Laurent,
finite-pressure, correlated single-certificate, transitive-code, degree,
anchored-star, common-shift, Noetherian, trinomial, Frobenius, and
primitive-Markov calculations survive independent reconstruction.  The
initial frozen draft had two theorem-scope defects:

1. Theorem 4.1 said "oriented syndrome sign" but proved a bound only for the
   actual linear-code signs `(-1)^{y_e}` with nonnegative means.  A negative
   favored orientation is generally an affine translate of the code, not the
   same linear code.  An explicit three-coordinate counterexample below
   violates the displayed bound under the literal oriented reading.
2. Theorem 5.1 quantified over every nonzero physical parity `b`, although a
   logical functional on `im(B)` exists only when
   `b in im(B^T)`, equivalently when `b` is in the row span of the checks.
   The incidence estimate remains true for a separately defined raw
   sensitivity, but it is not then a logical syndrome-coset distance.

It also had one explanatory overstatement in Section 6: pairwise covariance
*does* control a majority of votes having a common truth and a uniform margin.
What fails here is the common-truth/fixed-endpoint premise, not Chebyshev's
inequality.  The repaired primary fixes all three points exactly: it states
the actual-sign and affine-coset variants separately, assumes
`0 != b in im(B^T)`, and identifies the missing common truth in Section 6.

These statement defects have been repaired.  They do not create an affirmative
order-descent theorem.  In particular, I found no bounded/tight certificate,
fixed proper reader, or uniform anchored-catalogue estimate hidden in the
finite arguments.  The report's main no-target-claim conclusion remains the
only conclusion supported by its machinery.

The initially rejected primary and unchanged primary checker were:

```text
cb7a2ddda3d4e0686f3f290166b609694cf68726af07cadec2e4c45f21871101  robust_syndrome_consistency_r690.md
ba717e36b2d55f29d2c8ef434edee31c4bc96615673c768ce990b2741ddc03f3  verify_r690_robust_syndrome_consistency.py
```

I did not edit either primary artifact and did not treat its checker as a
trusted oracle.

The repaired accepted primary is:

```text
a8aa56d664f6c0946e4445aec96328d4d0d5ada361d846ddefe6d7aad0828ac6  robust_syndrome_consistency_r690.md
```

## 1. Audit order and acceptance standard

I first reconstructed the conventions and proofs without consulting the
registry.  Only after obtaining the algebraic and probabilistic conclusions
below did I compare R-039, R-084, R-188, R-210, R-433, R-667, and R-671 for
provenance.  The executable audit is independent: it does not import or invoke
the primary checker.

The audit distinguishes four levels which the primary mostly keeps separate:

1. a static law satisfying one parity relation;
2. an exact finite-window law;
3. a stationary primitive Markov realization of one frozen finite catalogue;
4. one common mixing process realizing an infinite moving catalogue.

Only levels 1--3 are constructed.  Compactness from all finite catalogues can
lose mixing, and no catalogue-independent inverse-function radius is proved.
Thus none of the finite checks is evidence for level 4.

## 2. Laurent/F2 conventions and the commutator

Let `R=F_2[u,u^(-1)]`, with a finite polynomial identified with its support.
Then addition is symmetric difference and

```text
supp(AB)={a+b: a in supp(A), b in supp(B)} counted mod 2.
```

For signs,

```text
chi_A(X)=product_(a in A) X_a,
(Phi_A X)_n=chi_(u^n A)(X).
```

Direct expansion, including even-multiplicity cancellations, gives

```text
chi_(A+B)=chi_A chi_B,
Phi_A Phi_B=Phi_(AB).
```

There is no sign reversal in characteristic two and negative exponents cause
no change.  Hence

```text
Phi_(P_l)Phi_(P_m)X=Phi_(P_m)Phi_(P_l)X.
```

The displayed relation has `2r` formal syndrome occurrences.  After literal
identifications, variables of even multiplicity disappear and the number of
odd-multiplicity residual variables is still even.  An even-parity Gibbs law

```text
nu_theta(z) proportional to
 exp(theta sum_i z_i) 1_(product_i z_i=1)
```

has common mean varying continuously and strictly from `-1` to `+1`, because
the residual arity is even and both constant configurations are allowed.
Degenerate canceled variables may independently be given the same bias.  So
one zero-boundary commutator accepts every signed soft mean and cannot by
itself output a proper character.  The primary proof writes the generic
`2r`-variable version; the cancellation extension above is the needed
interpretation when occurrences coincide.

## 3. Complete finite subcheck catalogue

For each weight-`r` top row, every nonempty subset is required for Fourier
inversion of the row marginal.  Normalize a nonempty Laurent support by
subtracting its minimum.  This does three things exactly:

* it chooses one representative of each translation orbit;
* it preserves support cardinality;
* a finite nonempty support has trivial translation stabilizer.

Consequently duplicate proper subsets and translated duplicate top rows must
be deduplicated.  A top orbit cannot also be a proper orbit, since all top
supports have cardinality `r` and every proper support has cardinality at
most `r-1`.  This cardinality argument depends on the homogeneous fixed-`r`
setup and is valid there.

The primary checker tests one ordinary three-shape example.  The independent
checker also includes negative exponents, a translated duplicate top row,
and collisions among normalized proper subsets.

## 4. Pressure Hessian, inverse chart, and primitive Markov realization

Let the distinct normalized representatives be `A_1,...,A_s` and put

```text
phi_lambda=sum_i lambda_i chi_(A_i).
```

At fair iid signs, all nonempty Walsh characters have mean zero.  Therefore
the pressure Hessian is

```text
H_ij=sum_(n in Z) E_0[chi_(A_i)chi_(u^n A_j)]
    =sum_(n in Z) 1_(A_i=u^n A_j).
```

The sum is actually finite.  Trivial translation stabilizers give at most one
term, and normalized orbit representatives give one term precisely when
`i=j,n=0`.  Thus `H=I_s`; no orbit-size or stabilizer factor is missing.

The quantitative inverse-chart sentence is also correct.  If

```text
||DF(lambda)-I||_(infinity->infinity)<=1/2
```

on the closed cube of radius `a`, then for a target `y` of radius at most
`a/2`, the map

```text
G_y(lambda)=lambda+y-F(lambda)
```

is a `1/2`-contraction and maps that cube into itself:

```text
||G_y(lambda)|| <= ||y||+||lambda-F(lambda)||
                 <= a/2+a/2=a.
```

The fixed point satisfies `F(lambda)=y`.  The radius depends on the whole
catalogue; this proof supplies no positive infimum over growing catalogues.

If `D=max_i max supp(A_i)`, a span-`D` interaction is placed on a transition
between binary words of length `D`; the transition sees the `D+1` symbols
`x_n,...,x_(n+D)`.  Every allowed de Bruijn transition has a positive
exponential weight.  The underlying graph is strongly connected and has
constant-word self-loops, hence is primitive.  Perron--Frobenius therefore
gives a full-cylinder-support `D`-step Markov chain.  Its pressure and moment
map are real analytic near zero, and primitivity gives exponential mixing and
mixing of every finite order.  There is no off-by-one error in the state
length.

Targeting `rho` on the top orbits and zero on all proper orbits gives, for
each displayed row `S`,

```text
E chi_B=0   (empty != B proper subset S),
E chi_S=rho.
```

Walsh inversion then gives exactly

```text
P(X_S=x)=2^(-r)(1+rho product_(i in S)x_i).
```

This validates Theorem 2.1 for sufficiently small signed `rho`, including
the translation syzygies because all fields are actual cellular images of
the same constructed process.  It does not validate an infinite-catalogue
limit.

## 5. One certificate and the sharp code ledger

For signs `C_i` with `E C_i>=a>=0`, put `L=product_i C_i`.  Pointwise,
`L=-1` requires at least one negative check, hence

```text
P(L=-1)<=sum_i P(C_i=-1)<=k(1-a)/2,
E L>=max(-1,1-k(1-a)).
```

The half-all-plus/half-uniform-single-error law has every coordinate mean
`1-1/k` and fair parity.  Mixing it with fair iid signs realizes every
`0<=a<=1-1/k`.  Thus the single-certificate threshold is exact without an
independence assumption.

For a linear syndrome code `C=im(B)`, a nonzero functional `tau:C->F_2`, and

```text
d_tau=min{wt(y):y in C, tau(y)=1},
```

the pointwise inequality

```text
d_tau 1_(tau(y)=1)<=wt(y)
```

proves the primary bound whenever the **actual signs** satisfy
`E(-1)^(Y_e)>=a`.  If a coordinate-transitive group preserves both `C` and
`tau`, orbit-averaging a minimum logical-one word makes every error
probability `d_tau/(2|E|)` while keeping the logical bit fair.  Mixing with
uniform measure on `C` gives every mean from zero through `1-delta_tau`.
The path code has `d_tau=J` and `delta_tau=1/k`; the claimed unlimited-path
stress is exact.

### 5.1 Repaired defect: “oriented” is not a free linear recentering

Let

```text
C={000,110,101,011}
```

be the even-weight length-three code and let `tau(y)=y_0`.  Put equal mass on
the three weight-two words.  Every raw syndrome sign has mean `-1/3`, so
multiplying every coordinate sign by `-1` gives oriented mean `a=1/3`.
Here `d_tau=2`, hence the literal oriented reading of (4.3) predicts

```text
E(-1)^tau >= 1-(1-1/3)/(2/3)=0.
```

But `P(tau=1)=2/3`, so the actual logical mean is `-1/3`.  The all-one
orientation vector is not in `C`.  The executable audit reproduces this
strict violation.

The exact replacement is one of the following.

* Linear version: replace “oriented syndrome sign” by
  `E(-1)^(Y_e)>=a` for the actual codeword `Y in C`.  Keep Theorems 4.1 and
  4.2 as positive-bias statements.
* Affine version: for an orientation word `t in F_2^E` and logical phase
  `gamma`, define

  ```text
  d_(tau,t,gamma)=min{wt(y+t):y in C, tau(y)+gamma=1}.
  ```

  If `E(-1)^(Y_e+t_e)>=a`, then for
  `L_gamma=(-1)^(tau(Y)+gamma)`,

  ```text
  P(L_gamma=-1)<=|E|(1-a)/(2d_(tau,t,gamma)),
  E L_gamma>=1-(1-a)/(d_(tau,t,gamma)/|E|).
  ```

  If `t in C` and `gamma=tau(t)`, this reduces to the linear theorem after
  translating the codeword.  In particular, a common negative orientation
  may reuse `d_tau` only when the all-one word belongs to the code and the
  logical phase is adjusted compatibly.

The fixed single-certificate orientation in Section 3 remains valid: there
one pays only a deterministic sign for that chosen product and does not claim
that all alternative certificates form the same recentered linear code.
The repaired primary now states precisely these linear and affine versions.
For the counterexample above, `t=111,gamma=0` gives affine distance one, so
the repaired bound is `E L>=-1`, which the logical mean `-1/3` satisfies.

## 6. Growing types and translated replicas

For `M` types, `K` distinct translations per type, and row weight at most
`r`, a physical coordinate lies in at most `r` checks of each type.  Its
total degree is therefore at most `rM`.  If a nonzero physical parity
`b` is syndrome-determined, choose `v in supp(b)` and flip only `x_v`.
This changes the logical bit and at most `rM` syndrome coordinates, so

```text
d_b<=rM,
d_b/(MK)<=r/K.
```

Every certificate for `b` meets the incident checks at `v` oddly, so
edge-disjoint certificates inject into those at most `rM` checks.  The
counting proof is independent of `M` and permits signed sites and arbitrary
overlaps between types.

### 6.1 Repaired defect: the logical functional needs a row-span hypothesis

The map `tau_b(Bx)=<b,x>` is well-defined on `im(B)` exactly when

```text
b in im(B^T).
```

For example, if `B(x_0,x_1)=x_0` and `b=(0,1)`, configurations `(0,0)` and
`(0,1)` have the same syndrome and different `b`-parity.  No `tau_b` or
logical syndrome coset exists.

The exact repair is to state Theorem 5.1 for nonzero
`b in im(B^T)`.  Alternatively one may define

```text
tilde d_b=min{wt(Bx):<b,x>=1}
```

for arbitrary `b`; the same single-site proof gives `tilde d_b<=rM`, but
`tilde d_b` may be zero and must not be identified with Theorem 4.1's
logical-coset distance.

The repaired Theorem 5.1 adopts the first option and explicitly assumes
`0 != b in im(B^T)`.

The asymptotic conclusion applies when the replica count `K` grows.  With
bounded `K`, `r/K` need not tend to zero and the displayed upper bound alone
does not exclude a positive-distance growing-type code.  The primary's
later wording (“then giving every frozen type more and more ... replicas”)
has the correct order.

## 7. Anchored-star stress

For disjoint private petals `A_j` of size `r-1`, the incidence vectors of
`P_j={0} union A_j` are linearly independent.  Expanding

```text
product_j(1+rho chi_(P_j))
```

against fair product therefore normalizes exactly and pushes forward to iid
syndrome signs of mean `rho`, for every `rho in [-1,1]`.  A sum of `k`
distinct row vectors has weight

```text
k(r-1)+1_(k odd),
```

which is at least `r` for `r>=3`.  Hence all nonempty characters below weight
`r` vanish and each row has the pure-top marginal.  Adding the anchor
character to any row sum remains nonzero, proving independence of the fair
anchor from the entire syndrome vector.  Finally

```text
Z_j=chi_(A_j)=X_0 C_j
```

makes conditional majority recovery immediate for `rho>0`.

The decoder uses a growing union of petals.  This exact finite stress is not
stationary under translation and is not an infinite off-diagonal
counterexample.  The primary states those restrictions correctly.

## 8. Common-shift extraction and its legal order

Once a catalogue, its multipliers, all tested Boolean functions, `eta`, and
`K` are frozen, ordinary twofold mixing permits a recursive choice of outer
shifts.  Only finitely many correlations are forbidden at each step.  For a
centered real `H`, the resulting pair bounds give

```text
E|K^(-1)sum_a H o T^(q_a)|^2<=||H||_2^2/K+eta.
```

This is a valid ordinary extraction, not a Cesaro or density-one statement.
But a certificate with boundary `B` acquires boundary `u^(q_a)B`.  Recentring
every copy by `-q_a` removes exactly the outer separation which produced the
covariance estimate.  Thus the replicas do not vote on one fixed logical
bit.

The initial sentence that pairwise covariance does not control a nonlinear
majority was too broad.  If signs `V_a` share one truth, have mean at least
`mu>0`, and
pair covariances at most `eta`, then Chebyshev gives

```text
P(K^(-1)sum_a V_a<=0)
 <= [1/K+(K-1)eta/K]/mu^2.
```

The correct statement is: pairwise covariance does not determine an
arbitrary joint law, and here it cannot create the missing common logical
endpoint.  The repaired primary now says exactly this.  The precision does
not alter the fixedness obstruction.

## 9. Noetherianity versus occurrence norm

`F_2[u,u^(-1)]` is a PID.  A fixed finite family generates its gcd ideal and
has a finitely generated syzygy module, but neither fact bounds

```text
sum_j wt(A_j)  in  sum_j A_jP_j=B.
```

For tail ideals `I_N=(P_m:m>=N)`, removing a generator gives
`I_(N+1) subset I_N`, hence normalized generators obey

```text
d_N divides d_(N+1).
```

This is a descending chain of ideals, so the Noetherian ascending-chain
condition says nothing about stabilization.  Taking
`P_m=d^(2^m)` gives `d_N=P_N` with escaping degree.

For

```text
P_N=1+u^N+u^(N^2)
```

and `P_NQ=1+u^L` after Laurent normalization, the unique lowest and highest
terms imply `min supp(Q)=0` and `L=N^2+max supp(Q)`.  Below degree `N^2`,
coefficient comparison is

```text
q_t+q_(t-N)=1_(t=0).
```

Therefore

```text
q_0=q_N=...=q_((N-1)N)=1,
```

so `wt(Q)>=N`.  Translation and reversal preserve the count.  This proof is
self-contained and handles Laurent exponents.

For `N=2^k`, the cited exact result is also correctly attributed: R-433
proves least lag `N(N^2-1)` and exact minimum quotient weight `3^k-1`, not
merely the existence of the quotient checked by the primary script.  The
four-role product-binomial and arbitrary-`r` superlacunary conclusions are
prior results, not newly proved here.  For the supports

```text
{0,N,N^2,...,N^(r-1)},
```

base-`N` highest-digit domination gives every prescribed bounded
dissociation condition once `N` is large; base-`N` uniqueness with digits at
most two also gives the stated Sidon property for `N>=3`.

## 10. Hard, Frobenius, and primitive-compiler tests

A hard translated recurrence has a finite affine state space.  An invariant
mixing probability for a finite permutation is a point mass on a fixed state,
incompatible with a centered coordinate.  For near-hard checks a certificate
of cost `C_m` is useful only when
`C_m(1-|c(P_m)|)->0`; qualitative convergence to one is insufficient.

For `P_m=1+u^N+u^(2N)`, direct multiplication gives

```text
(1+u^N)P_m=1+u^(3N).
```

Thus two syndrome copies have product `X_0X_(3N)`.  Twofold mixing makes the
latter expectation tend to zero.  A two-sign table with both means `rho` and
zero product moment has probabilities

```text
1/4(1+rho a+rho b),
```

which are nonnegative exactly for `|rho|<=1/2`.  The threshold is sharp at
the local moment level for both signs.

For a fixed nonmonomial `P` and `|rho|<1`, take iid innovation bits with sign
mean `rho`.  Since the lowest and highest coefficients of normalized `P` are
one, each `D`-block state has two successor bits with complementary positive
innovation probabilities, and each next state has two predecessors with
the same complementary sum.  The uniform state law is stationary, the full
de Bruijn graph is primitive, and the innovations are iid.  Haar averaging
on the finite kernel gives

```text
c(A)=rho^(wt Q)  if A=PQ,
c(A)=0           otherwise.
```

This validates the strict-softness one-shape compiler and its signed
quantifier.  At `|rho|=1` primitivity fails, exactly as the hard audit says.

## 11. Provenance comparison

The post-derivation registry comparison found no provenance inflation:

* R-084 already contains simultaneous finite Gibbs stresses, Koszul cycles,
  and bounded-certificate thresholds.
* R-188 proves the translation-orbit pressure chart with identity Hessian;
  R-210 uses those charts for finite Walsh/entropy stresses.
* R-039 contains the logical ledger, bounded-degree obstruction, and
  arbitrary-`r` bounded-dissociation family.
* R-433 proves the exact `3^k-1` trinomial minimum and least lag.
* R-667 contains the private-petal/junction-tree mechanism and the
  one-shape translate injectivity distinction.
* R-671 records physical binomial divisibility and the primitive one-shape
  recurrence, with its earlier provenance.

R-690's genuinely new bookkeeping is limited to the exact transitive-code
sharpness model and cancellation of `M` in the balanced `M by K` incidence
bound, subject to the repaired hypotheses above.

## 12. Checker audit and adversarial coverage

The primary checker passes, but it does not prove the report.  In particular,
it:

* checks the Hessian incidence combinatorially but does not construct its
  finite-range equilibrium or invert the moment map;
* checks the positive code constructions but not the negative-orientation
  scope;
* checks degrees but never verifies that `b` is syndrome-determined;
* constructs the R-433 quotient but does not verify its global minimality;
* tests finite examples only and correctly disclaims the unrestricted claim.

The independent executable adds:

* random Laurent cellular composition with negative exponents and exact F2
  cancellation;
* degenerate residual-commutator parity and signed even-parity laws;
* catalogue deduplication with translated duplicate top rows;
* a direct de Bruijn transfer matrix, Perron vectors, numerical local moment
  inversion, pure-top Fourier law, and primitive graph test;
* exact single-certificate and transitive path-code stresses;
* the strict even-code counterexample to the oriented wording;
* the two-variable counterexample to a missing row-span hypothesis;
* random growing-type degree catalogues;
* anchored stars at both hard endpoints and both soft signs;
* shift/recentring, Noetherian-chain direction, exhaustive small trinomial
  quotients, exact power-of-two constructions, arbitrary-`r` dissociation,
  the Frobenius threshold, and primitive recurrence transitions.

All computations range only over finite catalogues.  No line in either
checker is promoted to a claim about one common infinite process.

## 13. Quantifier ledger

* **Signed times:** Laurent translation, multiplication, normalization, and
  reversal were checked with negative exponents.  No ordering assumption is
  used except after a harmless monomial normalization.
* **Signed `rho`:** the commutator, finite pressure chart, pure-top laws,
  anchored star, Frobenius table, and strict one-shape compiler accept both
  signs.  The linear-code ledger accepts actual nonnegatively biased error
  signs; a negative favored orientation needs the affine repair in Section
  5.1.
* **All `r`:** the target order is `r>=3`; commutator and finite-catalogue
  algebra work more generally.  Trinomials cover `r=3`, product binomials
  cover `r=4`, and base-power supports cover every fixed `r>=3`.  For `r=2`
  the target is ordinary mixing.
* **All finite catalogues:** every claim is catalogue-by-catalogue.  The IFT
  radius, Markov range, and process may change with the catalogue.
* **All replica counts:** the degree inequality holds for every finite
  `M,K`; decay of relative distance is a conclusion only along `K->infinity`.
* **Hard versus soft:** endpoints are treated separately; no strict-soft
  primitive statement is asserted at `|rho|=1`.
* **Ordinary limits:** outer shifts are chosen after a finite list is frozen.
  No Cesaro, IP, density-one, or triangular-array uniformity is smuggled in.

## 14. Satisfied repair gate and final frontier

The repaired primary satisfies all three acceptance requirements:

1. Theorem 4.1 is stated for actual signs with nonnegative means and also
   records the displayed affine distance with its logical phase.
2. Theorem 5.1 assumes `0 != b in im(B^T)`.
3. The majority sentence now distinguishes common-truth Chebyshev control
   from the translated endpoints actually supplied by the extraction.

After those repairs, the accepted finite package supports only this
conclusion:

```text
finite exact syndrome consistency and sharp first-moment obstructions
do not yield a fixed proper witness for one common infinite anchored family.
```

It does not prove, disprove, or narrow by assumption the universal implication
from twofold mixing to mixing of all finite orders.  The unresolved step is
still an origin-specific, one-common-process anchored localization theorem
under the full pairwise-separation quantifiers.
