# Independent hostile audit of the R-768C/R-769 outer-packet route

## 0. Verdict

The frozen R-768C averaged-tail report and the two frozen R-769
literal-origin reports are **ACCEPTED at their stated conditional/no-arrow
scope**.

The repaired selection quantifiers are sound.  For a finite packet whose
outer histories, marks and scalar tests have already been fixed, one may
restrict the common inner index so that every defect and response scalar
converges.  This restriction does not rewrite any outer history and
preserves every eventual legality condition.  It does **not** preserve a
response lower bound merely because some branch responds at each index.
Response retention must either be imposed on one fixed subfamily or be
deduced from a uniform pointwise positive-density lower frame after the
response scalars have been included in the same simultaneous extraction.
No frozen construction supplies either the common-tail/Bessel premise or
that retention premise.

The finite-row transpose and multiplicativity statements are also typed
correctly.  They hold before either row limit.  They do not exchange the two
iterated limits, make WOT multiplication continuous, or control a graph
diagonal selected after a moving test.  The `delta_(mn)` stress in R-769D
already proves the bare diagonal no-arrow.  A stronger symmetric
Hilbert/WAP stress proved below has a unit value on a graph
`m=phi(n)` with `phi(n)` beyond any prescribed finite dominance thresholds,
so the no-arrow survives the actual far-out outer-scale quantifier.

The scope-exact ledger is therefore

```text
fixed finite packet + bounded defect/response scalars
 -> one common scalar-convergent inner thinning;               PROVED

that thinning
 -> alteration of an already fixed outer-history formula;     NO

that thinning alone
 -> preservation of a branch response;                        FALSE
                                               rotating-response stress

uniform positive-density response on every retained index
+ simultaneous convergence of all response scalars
 -> a fixed positive-density limiting response family;        PROVED

common-tail BH square-sum bound + that retained family
 -> one fixed response-retaining small-limit branch;           PROVED
                                                           conditionally

existing literal one-T hierarchy
 -> the required common-tail/branch-energy packet;             OPEN

finite sum-grid transpose + WAP/double-limit equality
 -> decay on a legal moving graph diagonal;                    FALSE
                                              far-out WAP graph stress

finite graph multiplicativity + fixed-test WOT convergence
 -> products of limiting conditional pullbacks;               NO ARROW

typed parity exclusion
 -> decay for an arbitrary nonproduct literal graph cluster;   NO ARROW.
```

No nonproduct graph cluster, counterexample to multiple mixing, or proof of
multiple mixing is present.

The audited frozen artifacts are

```text
r768_averaged_outer_scale_dirichlet_attack.md
  b2b4ea74e26e1d7711cc002894a29ca98cdcb0958a4ba0f718b88807cb9f7bbc
verify_r768_averaged_outer_scale_dirichlet_attack.py
  6c47ffc2fdcdfb5ead90bfb9c2fe69a092ed72813cb4b165ef8b63486960e8c1
averaged_outer_scale_dirichlet_attack_r768.sha256
  8aa1146980a565fefda42799cdb3a17c234fcd9391816a51b8a440a78bd77eb8

r769_literal_origin_packet_reverse_attack.md
  f6ee73670ba16d556f3df3f842f2432636d6c12e295e0de94f43d2b77f548515
verify_r769_literal_origin_packet_reverse_attack.py
  395377211d64780591b135c64c809e9342bfed073e93fdf4089918b1b9424fe4
literal_origin_packet_reverse_attack_r769.sha256
  2061e6c4a7dfbb19adee43db80a8b49315d920e6326febb059e9edebd928fc61

r769_literal_graph_reverse_reduction_attack.md
  b53fb6f3644fcedcca3f168e4e729444e64ccf9fef3f6ac5261b65d1b5ca1deb
verify_r769_literal_graph_reverse_reduction_attack.py
  53a4a02b203b88126ece712cd7a276192a1a2e97c0ff3b022f78560b999581ed
literal_graph_reverse_reduction_attack_r769.sha256
  3040a35a037b94eb6be77be553b5a1ac4edfc9ab01f2d1dffc698f338f2c386f
```

---

## 1. What simultaneous thinning actually licenses

Fix a packet size `M`.  Suppose that before any new extraction one has
already specified, on one common inner tail,

```text
H_j(n)                         outer-history arrays,
D_j(n) in C                    defect scalars,
R_j(n) in C^s                  finitely many response/mark scalars,
1<=j<=M.                                                   (1.1)
```

All scalar sequences are bounded because the frozen catalogue is finite
and its colors are bounded.  The finite product of their compact closures
is sequentially compact.  Hence there is one increasing sequence `n_k`
such that every component of every `D_j(n_k),R_j(n_k)` converges.

This extraction replaces (1.1) by its restrictions

```text
H_j(n_k), D_j(n_k), R_j(n_k).                       (1.2)
```

It does not change the formulas defining `H_j`, the already selected
branch parameters, the cluster `kappa`, or the finite label catalogue.
Every condition which was eventual on the common original tail remains
eventual on (1.2).  If an outer law or a response scalar already had a
limit, a further subsequence preserves that limit.  This is the exact sense
in which the thinning is harmless.

There are two chronology firewalls.

1. The entire finite packet must exist on one common index set before the
   extraction.  Candidate-specific tails cannot be silently intersected
   when the list grows with `n`.
2. A response assertion must be represented among the scalars in (1.1)
   and must have a lower bound which survives restriction.  Compactness of
   the scalar range alone provides convergence, not positivity.

R-768C states both points as premises of `G_outer-common-tail-retention`;
R-769C/D explicitly say that the registered hierarchy does not yet provide
them.  Thus the reports use no hidden thinning license.

### 1.1 Fixed versus pointwise response families

The fixed-family formulation used in R-768C is sufficient.  There is a
slightly weaker equally valid formulation.  Let the response statistic be
real and suppose, for fixed `c>0` and `rho>0`,

```text
#{j:R_j(n)>=c} >= rho M                              (1.3)
```

on every index of the chosen tail.  Extract all `R_j` simultaneously and
write `r_j=lim_k R_j(n_k)`.  At least `rho M` of the limits satisfy
`r_j>=c`; otherwise finiteness gives a strict margin below `c` for too many
coordinates and contradicts (1.3) eventually.  Therefore

```text
J_good={j:r_j>=c},       |J_good|>=rho M.           (1.4)
```

If also

```text
sum_(j<=M)|D_j(n)|^2<=C,                            (1.5)
```

then passage to the common limit and minimization on (1.4) give one fixed
branch

```text
|lim_k D_j(n_k)|<=sqrt(C/(rho M)).                  (1.6)
```

Thus a fixed response family need not be named before thinning if the
uniform pointwise density (1.3) is available.  This observation does not
close the gate: neither (1.3) for actual alternative outer histories nor
the branch-energy bound (1.5) is frozen.

### 1.2 Repaired rotating-spike reading

For fixed `M`, put

```text
D_j(n)=1_(j=n mod M).                               (1.7)
```

Then `sum_j|D_j(n)|^2=1` and the pointwise minimum is zero, but every fixed
branch has full-tail limsup one.  On a residue-class subsequence all
coordinates converge, and a fixed zero-defect branch can indeed be chosen.
Consequently (1.7) refutes a **full-tail** selection, not the finite
simultaneous-subsequence lemma.

If the only response is

```text
R_j(n)=D_j(n),                                      (1.8)
```

then on every convergent residue-class tail the unique responding branch
has defect one and every zero-defect branch has response zero.  This proves
that simultaneous convergence alone does not retain response.  Notice that
(1.8) has density `1/M`, not a uniform positive density as `M` grows; it is
therefore consistent with, rather than a counterexample to, (1.3)--(1.6).
This is the scope-exact repaired interpretation of the rotating spike.

---

## 2. Compatibility with literal graph spatialization

Let `lambda_(m_l)->kappa` be the frozen literal graph subsequence.  After
`n_k` and all `M` branch tests at stage `k` have been fixed, ordinary weak
convergence supplies a graph index `m_(l_k)` beyond the preceding index and
beyond every finite legality threshold such that all `M` scalar graph
errors are below `1/k`.  Taking the maximum of the finitely many
fixed-test thresholds is legitimate.

This diagonal choice has three precise consequences.

```text
one graph index at stage k approximates all M already fixed tests;  YES
the selected graph index changes H_j(n_k) or the response tests;    NO
one m-tail is uniform over future/moving branch packets;            NO
```

Hence finite simultaneous graph spatialization is compatible with the
scalar thinning of Section 1.  It transports any response lower bound
already encoded by those fixed tests up to `o(1)`.  It does not identify
the different conditional vectors `z_(j,n)` in `L2`, and it gives no
branchwise Bessel estimate.  The reports distinguish these scalar and
vector statements correctly.

The order is essential: first fix the finite packet and its inner index,
then choose the tracking graph row.  Choosing a branch test as a function
of the graph row whose convergence is being invoked would be the forbidden
moving-test uniformity.  Neither R-768C nor R-769 asserts that exchange.

---

## 3. Common-tail averaging and the diagonal gauge

For one genuinely common payload, R-768C's collapse

```text
B_n(t)=<U^(-t)x_n,K_f mathcal R^(-t)h_n>
      =<U^t conjugate(f),z_n>                       (3.1)
```

is exact.  The Gram bound for a Blum--Hanson-separated orbit family then
gives a packet square-sum bounded independently of `M`.  This calculation
cannot be applied to branch-dependent tests `z_(j,n)`.

R-769C's co-translation packet identifies a necessary anchoring.  For

```text
phi_j=U^(s_j)phi,       z_(j,n)=U^(s_j)z_n,         (3.2)
```

unitarity gives

```text
<phi_j,z_(j,n)>=<phi,z_n>.                          (3.3)
```

The `s_j` can make both displayed families orthogonal in a Bernoulli model,
but pulling each branch to a common frame repeats both the leaf and the
payload.  Thus unanchored average packet energy is exactly the original
coefficient, not a weaker estimate.  A common global shift is only a
diagonal gauge copy, so the R-769 target correctly requires genuinely
different histories after quotienting that gauge.

The typed-parity correction is also valid.  The parity conditional operator
retains only a Walsh support occurring identically in every remote factor.
In the transverse all-two root-cycle incidence, every remote edge monomial
uses a nonempty part of both of its endpoint windows, while no endpoint is
present in all `r-1>=4` remote edges.  The common nonempty support is
therefore impossible.  Bounded cylinder approximation extends the result
to fixed bounded occurrence colors.  This removes the old abstract parity
packet as a physical incidence witness; it supplies no decay theorem for a
general literal graph cluster.

---

## 4. Finite-row transpose does not control a legal graph diagonal

Before taking either limit, every literal occurrence time has the sum-grid
form

```text
t_x(m,n)=p_(A(x))(m)+q_(theta(x))(n)+c_x.           (4.1)
```

Commutativity of the powers of `T`, with the full color/mark permutation,
gives exactly

```text
F_(A,theta,c,f)^(p,q)(m,n)
 =F_(theta,A,c^T,f^T)^(q,p)(n,m).                  (4.2)
```

Equation (4.2) relates two finite tables.  Taking the `m` cluster first on
the left and the `n` cluster first on the transposed table are different
iterated operations.  A WAP double-limit theorem can equate the two ordered
limits of one fixed scalar table when its hypotheses and both limits are
present.  It still says nothing about a moving graph value
`F(m(n),n)`.

The legal-scale version of the diagonal stress is as follows.  Choose a
strictly increasing injection `phi:N->N` recursively so that

```text
phi(n)>H(n),                                        (4.3)
```

where `H(n)` is any prescribed finite collection of outer-dominance
thresholds.  On `ell2(N)` let `A` be the adjacency operator of the
undirected graph with edges `{n,phi(n)}` and put

```text
S(m,n)=<e_m,Ae_n>
      =1_(m=phi(n))+1_(n=phi(m)).                  (4.4)
```

The graph has degree at most two, so `||A||<=2`.  Hence (4.4) is a bounded
Hilbert matrix-coefficient table and has the WAP double-limit property.  It
is symmetric.  Every fixed row and every fixed column has finite support,
so both ordered iterated limits are zero.  Nevertheless

```text
S(phi(n),n)=1                                      (4.5)
```

on the arbitrarily far-out legal graph (4.3).

This is an implication stress, not a one-`T` graph cluster.  It proves
exactly that transpose symmetry, Hilbert/WAP structure, equality of
iterated limits and arbitrary scale dominance do not by themselves control
the moving diagonal.  Any successful argument must use an additional
origin-sensitive incidence restriction.

---

## 5. Multiplicativity cannot be passed through WOT

At one finite literal graph row the pullback

```text
V_m^alg(tensor_a h_a)=product_a U^(s_a(m))h_a      (5.1)
```

is a star-homomorphism on the bounded tensor algebra, measured in the
actual moving remote marginal.  For fixed tests it converges only in matrix
coefficients to `V_kappa`.  Its domain Hilbert norm changes with `m`.

The elementary Bernoulli identity

```text
U^n chi_{0} ->0 weakly,       (U^n chi_{0})^2=1    (5.2)
```

shows that multiplication is not WOT-continuous.  Therefore

```text
V_m^alg(h_i conjugate(h_j))
 =V_m^alg(h_i) conjugate(V_m^alg(h_j))             (5.3)
```

at finite `m` does not identify the product
`(V_kappa h_i)conjugate(V_kappa h_j)` after the limit.  Obtaining that
product requires a relative-square/conditional two-star construction and
restores the enlarged occurrence budget.  Finite-row multiplicativity thus
does not provide a common-tail or finite-rank packet.

Combined with Sections 1--4, this confirms the frozen frontier:
`G_anchored-origin-frame-retention` and
`G_reverse-incidence-norming` remain open.  Even if the first were proved,
the later legal-row fusion and protected release stages would remain
separate obligations before a multiple-mixing theorem.
