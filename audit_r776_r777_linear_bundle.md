# Independent hostile audit of the R-776/R-777 linear-reader bundle

## 0. Verdict

**PASS WITH BINDING MARKOV, COMMON-CHART, AND MULTIPLICITY
QUALIFICATIONS.**

The finite Hilbert calculations in
`r776_linear_noise_feature_attack.md` and
`r777_many_chart_linear_gram_attack.md` are correct.  In particular, the
following arrows have been recomputed independently.

```text
rank-two projection onto span{1,G+epsilon v}
 -> epsilon^2 sigma^4/(tau^2+epsilon^2 sigma^2)(1-1/N)
    deleted grouped response;                                  PROVED

that projection
 -> a positive/unital Markov conditional expectation;          FALSE
                                                four-point stress

finite-state probabilities globally affine on the full
Rademacher-sum support
 -> retained normalized-flat energy <=1/N;                     PROVED
                                                sharp binary channel

two physically paired linear readers
 -> deleted cross response equals the one-arm response times
    their normalized reader cross scalar;                       PROVED

one exact shared anchor and an orthogonal word packet
 -> feature response + within-feature residual =0;              PROVED

M response vectors with one common component rho*g and norm <=B
 -> max off-diagonal real Gram entry
    >=rho^2-(B^2-rho^2)/(M-1);                                 PROVED, SHARP

M rho^2<=B^2
 -> a PSD permutation-invariant zero-cross response Gram;       PROVED
                                                simplex/coordinate model
```

None of these statements supplies the missing physical premise.  R-724
licenses one ordered Gram for the fixed rerooted roles of its real-sign
joining.  In the frozen three-role report it supplies three response
functions, not arbitrarily many charts, and it does not identify those
conditional responses with the R-776 orthogonal word flats.  Conditional
replicas provide infinitely many copies of one kernel over one exact
anchor, not infinitely many mixed rerooted kernels on legal disjoint rows.

The audit found one reproducibility defect: the R-776 bundle pinned a
pre-audit hash of the evolving R-775 grouped-matching report.  It has been
re-pinned to the frozen audited R-775 report

```text
98ca4a365db8b11a4b07e11965e7303b0b3c54a2921b8d09956098cbe2d3a2e8.
```

That bookkeeping change necessarily changed the R-776 primary hash and the
R-777 dependency hash; both component reports, checkers, and manifests were
refrozen and pass.  No substantive formula was changed.

The accepted conclusions are only the external Hilbert/finite-probability
lemmas and the two sufficient origin gates
`G_linear-cross-origin`, `G_many-anchor-response`, and
`G_one-anchor-response-purity` as explicitly conditional statements.  The
bundle proves neither universal multiple mixing nor a graph-origin
counterexample.

---

## 1. Frozen audited artifacts

After the dependency repair, the component artifacts are

```text
8f9acdef16cced18db3e1f6541dc428912c5d1d1a924a72aa6bbff5332c7c8bf
  r776_linear_noise_feature_attack.md

97b54ff09d926d55c03b75dc65c2f3f83b13466e910a80f3ace09f41d7a87da7
  verify_r776_linear_noise_feature_attack.py

457511bd973f4b298bc492bd688a435c96e5b159af0951334c31db4fd759b20a
  linear_noise_feature_attack_r776.sha256

2de5cff7fdd6346c105357f82b4a36cd46fcad56ca07d4aacb78ce8afb12b59f
  r777_many_chart_linear_gram_attack.md

c4b26ffec74dbfc05dab6c1c926845c376c0c3d13826a790a011088f32317f59
  verify_r777_many_chart_linear_gram_attack.py

3bb84df310ab8fd65fee51b82e8bec786be0add0e1594a0eafb4b64e30434b5e
  many_chart_linear_gram_attack_r777.sha256
```

The independent checker supplied with this audit pins these six artifacts,
the current R-775 report, and the frozen R-724 primary/audit.  It recomputes
the displayed claims without importing either component checker.

## 2. R-776 rank-two calculation and Markov firewall

Let the centered word vectors satisfy

```text
<X_u,X_w>=sigma^2 1_(u=w),
v=N^(-1/2)sum_wX_w,
G perpendicular span{1,X_w:w in W},
||G||^2=tau^2.                                      (2.1)
```

For `L=G+epsilon v` and `s^2=||L||^2`, the orthogonal projection on
`span{1,L}` obeys

```text
P_lin X_w
 =epsilon sigma^2/(sqrt(N)s^2)L.                   (2.2)
```

Therefore every projected word-Gram entry is

```text
epsilon^2 sigma^4/(N s^2),                         (2.3)
```

and direct summation gives

```text
<v,P_lin v>-N^(-1)sum_w<X_w,P_linX_w>
 =epsilon^2 sigma^4/s^2 (1-1/N).                  (2.4)
```

There is no missing factor of `N`, and `sigma^2` denotes the squared word
norm, explaining the fourth power in (2.4).

The operator is unital but not positive.  For independent fair signs
`G,X`, `L=G+X/2`, and `f=1_(G=X=1)`, orthogonal regression gives

```text
P_linf=1/4+(3/10)L,
(P_linf)(-1,-1)=-1/5.                              (2.5)
```

Thus the rank-two result is an external signed Hilbert compression.  It is
not an R-425 conditional expectation and cannot be inserted as an
unweighted joining kernel.  Conditioning on the full observation
`sigma(L)` restores positivity, but its range is not `span{1,L}` in
general and has growing or infinite rank.

This qualification is binding whenever the report says that linearity
removes a moving test: it removes the algebraic one-arm test only after the
external projection has been granted.

## 3. Exact scope of affine Markov dilution

For iid fair signs, `S=sum_wX_w` and `v=S/sqrt(N)`.  If

```text
P(Y=gamma|S)=p_gamma+b_gamma S                    (3.1)
```

is nonnegative at both attainable endpoints `S=+/-N`, then

```text
|b_gamma|<=p_gamma/N.                              (3.2)
```

Since the atom mass is `p_gamma` and

```text
E[v 1_(Y=gamma)]=b_gamma sqrt(N),                  (3.3)
```

one gets exactly

```text
||E(v|Y)||^2=N sum_gamma b_gamma^2/p_gamma<=1/N.  (3.4)
```

The binary channel `(1+ell S/N)/2` attains equality.  The conclusion also
survives a bounded independent tag if the probabilities remain affine in
`S` conditional on that tag: apply (3.2) on every tag fiber and use
Cauchy--Schwarz before averaging the slopes.

The restriction "globally affine on the full untruncated support" is
essential.  Equation (3.4) says nothing about clipped, saturated, or
otherwise nonlinear channels, nor about a generic conditional expectation
onto `sigma(L)`.  Those alternatives return to R-772's adapted-feature
problem rather than contradicting (3.4).

## 4. Cross-chart normalization and the exact-anchor residual

For two readers in one paired Hilbert chart, R-776 assumes the two sidewise
identities

```text
P_LX_u^L=epsilon sigma^2/(sqrt(N)s_L^2)L_L,
P_RX_w^R=epsilon sigma^2/(sqrt(N)s_R^2)L_R.         (4.1)
```

There are `N(N-1)` ordered off-diagonal pairs and an outside factor `1/N`.
Consequently

```text
N^(-1)sum_(u!=w)<P_LX_u^L,P_RX_w^R>
 =epsilon^2sigma^4 <L_L,L_R>/(s_L^2s_R^2)(1-1/N). (4.2)
```

For equal side norms, division by the one-arm value leaves exactly
`kappa=<L_L,L_R>/s^2`.  Cauchy--Schwarz only gives `|kappa|<=1`; identical
side laws do not fix its sign.  The `+1,0,-1` couplings and the literal
Bernoulli separated-block example verify sharpness.

Formula (4.2) is conditional on more than two separate one-arm ledgers:
the reader vectors and their word columns must already be identified in one
physical cross chart.  Creating a scalar output coordinate on each side and
then declaring the coordinates equal would set `kappa=1` by hand.

For one exact shared anchor and its orthogonal word family, define

```text
Phi(A)=<v,Av>-N^(-1)sum_w<X_w,AX_w>.               (4.3)
```

Then `Phi(I)=0`, so every orthogonal projection `P` satisfies

```text
Phi(I-P)=-Phi(P).                                  (4.4)
```

This includes a finite-label conditional expectation.  It proves exact
cancellation inside the bare same-anchor square.  It does not assert that
an arbitrary interleaved cross chart has the same residual, and it does not
turn `I-P` into a positive Markov kernel.  A common Bernoulli tag belongs to
this repeated-address situation; after anchor deletion the two remote tag
copies are independent.

## 5. R-777 sharp Gram lemma

For a real unit vector `g`, write

```text
h_j=rho g+v_j,              v_j perpendicular g,
||v_j||^2<=B^2-rho^2.                              (5.1)
```

Positivity of the residual Gram gives

```text
0<=||sum_jv_j||^2
 <=M(B^2-rho^2)+sum_(i!=j)Re<v_i,v_j>.             (5.2)
```

Averaging the `M(M-1)` ordered off-diagonal entries proves

```text
max_(i!=j)Re<h_i,h_j>
 >=rho^2-(B^2-rho^2)/(M-1).                       (5.3)
```

The centered regular-simplex residual Gram

```text
R_(ii)=B^2-rho^2,
R_(ij)=-(B^2-rho^2)/(M-1)                          (5.4)
```

is PSD and attains equality.  Its quadratic form is

```text
[M(B^2-rho^2)/(M-1)] sum_i(a_i-abar)^2.            (5.5)
```

If `M rho^2<=B^2`, the coordinate construction

```text
g=M^(-1/2)(1,...,1),
h_i=sqrt(M)rho e_i                                 (5.6)
```

has every off-diagonal response equal to zero.  It is PSD and invariant
under simultaneous permutation of the chart names.  Thus the threshold
`M rho^2>B^2` is sharp.

The bounded conditional-star example realizes the same zero Gram at the
level of finite kernels.  It is a stress for the stated conditional
independence and finite-exchangeability premises.  It is not proved to be a
single globally consistent rerooted joining, let alone a separated graph
cluster of one transformation.

## 6. Exchangeability and R-724 typing

An equicorrelated residual Gram with diagonal `d` and off-diagonal `c` has
eigenvalues

```text
d-c,                  d+(M-1)c.                   (6.1)
```

Finite exchangeability permits `c=-d/(M-1)`, the simplex endpoint.
Consistency with the same `d,c` for arbitrarily large `M` forces `c>=0`.
That infinite-extension observation is correct but is not physically
available here.

R-724 supplies, for its fixed real-sign roles,

```text
M_(ab)=<h_a,h_b>,
h_a=rho g+v_a,
M-rho^2J=Gram(v_a)>=0.                             (6.2)
```

The frozen report has three roles.  Hence its unconditional averaging
consequence is only

```text
max_(a!=b)M_(ab)>=rho^2-(1-rho^2)/2,               (6.3)
```

which need not be positive when `rho^2<=1/3`.  R-724 does not supply an
arbitrary `M>B^2/rho^2`, and its letter `h_a` denotes a rerooted conditional
response, not the normalized word flat called `h_j` in the proposed R-776
handoff.

Same-kernel conditional replicas do yield the positive square `||H||^2`,
but they repeat one full anchor and one kernel.  Mixed R-724 entries use
different rerooted kernels.  Extending the former replicas does not extend
the latter mixed chart family, and a many-replica law also fails the needed
individual-role proper-face condition once a proper face retains two
complete arms.

Accordingly the two R-777 reopen hypotheses are genuinely additional:

```text
G_many-anchor-response
 = simultaneous physically typed multiplicity + R776 word coefficients;

G_one-anchor-response-purity
 = one small diagonal excess ||h_a-rho g||^2.       (6.4)
```

Under those explicitly stated hypotheses, the conditional conclusions in
R-777 are valid.  Neither is derived by the bundle.

## 7. Final audit ledger

```text
R776 rank-two response and normalization;                    PASS
R776 four-point non-Markov counterexample;                    PASS
R776 affine Markov <=1/N theorem;                             PASS
                                               globally affine scope
R776 two-chart formula and +1/0/-1 firewall;                  PASS
                                               common-chart hypothesis
R776 exact-anchor residual cancellation;                     PASS
                                               same-anchor scope

R777 common-component pair bound;                            PASS, SHARP
R777 simplex/zero-cross constructions;                       PASS
R777 finite conditional-star stress;                         PASS
                                               static syntax only
R777 infinite-exchangeability observation;                   PASS
                                               wrong physical chart
R724 -> arbitrarily many mixed physical charts;              NO ARROW
R724 response function -> R776 orthogonal word flat;          NO ARROW

independent noise / PSD / finite exchangeability
 -> G_linear-cross-origin or G_many-anchor-response;          FALSE

the audited bundle
 -> universal multiple mixing or a counterexample;            NO CLAIM.
```

Subject to the qualifications above, the R-776/R-777 linear bundle is
accepted.
