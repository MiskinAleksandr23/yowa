# R-918: hostile independent audit of the R-915 exact no-gluing theorem

## 0. Verdict

**PASS, WITH TWO SCOPE CLARIFICATIONS THAT DO NOT REQUIRE A REPAIR.**

The exact core theorem in R-915 is correct.  For a single sign reader on
the original weakly mixing `Z` system, exact conditional iid of the full
row-noise processes over the full root process is incompatible with a
strict shared-root Gram parameter.  The literal rectangle identity makes
every row increment at every listed packet gap root-measurable; two
replicas then have all those gaps as periods; a finite Bezout combination
reduces them to the gcd period; weak mixing collapses the ratio; and
conditional iid makes the noise conditionally degenerate.  The resulting
off-diagonal row Gram is exactly one.

No step supplies the missing hypotheses for the actual `G_2` tail.  In
particular, R-915 does not prove conditional iid on the moving
cycle-completing diagram, does not handle distinct general centered
readers, and does not apply the weak-mixing argument to the abstract
relative-iid extension.  The report states all three limitations.

Two phrases must be read with their natural precise quantifiers.

1. In (2.9)--(2.13), the row labels must be chosen distinct, `i != j`, so
   that conditional independence applies.  There are countably infinitely
   many rows, and conditional identical distribution then transfers the
   resulting point-mass increment law to the omitted diagonal case
   `q=j`; hence this implicit restriction creates no gap.
2. The quantitative total-variation shadow (2.21)--(2.22) is a fibrewise
   statement: the conditional TV distance is at most `delta` almost surely
   (or the displayed inequalities hold pointwise with a root-dependent
   `delta(S)`).  An averaged conditional-TV bound would yield averaged,
   not pointwise, conclusions.  The exact theorem is unaffected.

The primary report and checker were left untouched.

---

## 1. Integrity and executable audit

The authoritative R-915 manifest has digest

```text
39d744980c266537fb3c3643926643574f23dfc7b1da7e6187fa4e4723c69267
```

and verifies the following exact primary hashes:

```text
944e479a05c8324dcc24357aeefc3b39febaa12f3cff83989856f456e2c14579
    r915_global_stationary_gluing_attack.md
3db5dbd6fc8fdd973e019205e7a5efe9691c5b781a17c92fda14fbae8374bd78
    verify_r915_global_stationary_gluing_attack.py
```

It also pins the authoritative R-909/R-913/R-905 manifests.  Both

```text
sha256sum -c global_stationary_gluing_attack_r915.sha256
python3 verify_r915_global_stationary_gluing_attack.py
```

pass.  The independent R-918 checker re-pins the primary manifest and
files, tests signed and negative-anchor reindexings, exhausts independent
Bernoulli conditional fibres on a rational grid, checks extended-Bezout
period propagation, checks the two possible deterministic replica ratios,
and exhausts the claimed TV inequalities on a finer rational grid.

The executable checks are finite shadows.  The proof audit below, rather
than the enumeration, establishes the ergodic-theoretic implication.

---

## 2. Rectangle reindexing is exact

For `P_d(s)=V_s V_(s+d)`, direct expansion gives

```text
P_p(s) P_p(s+q) P_q(s) P_q(s+p)
= V_s^2 V_(s+p)^2 V_(s+q)^2 V_(s+p+q)^2
= 1.                                                     (2.1)
```

Put `p=d_i`, `q=d_j`, and `s=a_i+u`.  Since

```text
H_l(t)=P_(d_l)(a_l+t),
```

the four factors become, in order,

```text
H_i(u),
H_i(u+d_j),
H_j(u+a_i-a_j),
H_j(u+a_i-a_j+d_i).                                    (2.2)
```

This is exactly R-915 (2.9).  It remains valid for negative anchors and
negative gaps; no order or separation assumption is involved.

After `H_l(t)=S_t B_l(t)`, the product of the four `B` factors equals a
sign determined by the four corresponding `S` coordinates.  For distinct
`i,j`, the two grouped increments

```text
A_i = B_i(u) B_i(u+d_j),
C_j = B_j(u+a_i-a_j) B_j(u+a_i-a_j+d_i)                (2.3)
```

are conditionally independent given the full root sigma-field.  If their
product is root-measurable and sign-valued, then

```text
1 = |E[A_i C_j | S]|
  = |E[A_i | S]| |E[C_j | S]|.                         (2.4)
```

Both conditional absolute means are at most one.  Equality forces each
sign to have a point-mass conditional law, equivalently to be
root-measurable.  There is no hidden positivity or entropy assumption.

---

## 3. Identical laws, ratios, gcd, and weak mixing

Fix a listed gap `d_j` and a row `q`.  Choose a helper row `i != j`.
Section 2 shows that

```text
B_i(u) B_i(u+d_j)
```

has a root-conditional point-mass law.  Conditional identical
distribution of the *complete processes* transfers this exact same law to
every row `q`, including `q=j`.  Thus, on one simultaneous full-measure
set (all indices and integer times are countable),

```text
B_q(u) B_q(u+d_j) = kappa_(j,u)(S)                    (3.1)
```

for every `q,j,u`.

For distinct replicas `q,r`, set `R_u=B_q(u)B_r(u)`.
Multiplying (3.1) for the two replicas gives

```text
R_u R_(u+d_j)=kappa_(j,u)(S)^2=1,
R_(u+d_j)=R_u.                                         (3.2)
```

Therefore the pathwise period subgroup of `R` contains every signed
`d_j`.  If

```text
g = gcd(|d_1|,|d_2|,...),                              (3.3)
```

then the gcds of the finite prefixes form a decreasing sequence of
positive integers and stabilize at `g`.  Consequently a finite subset of
the gaps already has gcd `g`; Bezout gives `g` as an integer linear
combination of that subset.  Iterating (3.2), in both directions, proves

```text
R_(u+g)=R_u.                                           (3.4)
```

This finite-subset observation removes any possible infinite-Bezout or
limit-of-null-sets issue.

Because every `B_j` is a reader on the original system,
`R_u=R_0 o T^u`.  Equation (3.4) says that `R_0` is `T^g`-invariant.
Weak mixing of `T` implies ergodicity of every nonzero power, so `R_0` is
an unconditional deterministic sign `c`.

Let

```text
p=P(B_q(0)=1 | S).
```

Conditional iid gives

```text
P(B_q(0) != B_r(0) | S)=2p(1-p).                       (3.5)
```

If `c=-1`, the left side would be one almost surely, impossible because
`2p(1-p)<=1/2`.  Thus `c=1`, and (3.5) is zero, forcing `p` to be zero or
one almost surely.  Hence

```text
|E[B_j(0)|S]|=1.                                       (3.6)
```

Since `H_j(0)=S_0B_j(0)`, for distinct rows

```text
E[H_i(0)H_j(0)|S]=E[B_i(0)B_j(0)|S]=m(S)^2=1.          (3.7)
```

The off-diagonal Gram is therefore exactly `theta=1`.  Applying the same
argument at each integer time, then intersecting countably many
full-measure sets, also justifies the prose statement that the complete
rows coincide conditionally.

---

## 4. Quantitative TV shadow

Let `Q_S` be supported on `AC=D(S)`, and let `P_S` be the product of the
two `Q_S` marginals.  Under the fibrewise convention

```text
TV(Q_S,P_S) <= delta <= 1/2,                            (4.1)
```

the event `AC != D` has `P_S`-probability at most `delta`.  Thus

```text
D E[A|S]E[C|S] >= 1-2delta.                            (4.2)
```

Because both absolute means are at most one, each is at least
`1-2delta` in absolute value.  For two conditional iid copies of the same
increment,

```text
P(A != A'|S)
= (1-E[A|S]^2)/2
<= (1-(1-2delta)^2)/2
= 2delta-2delta^2
<= 2delta.                                             (4.3)
```

So R-915 (2.21)--(2.22) is correct, and its constant can even be written
slightly more sharply as `2delta-2delta^2`.  This estimate alone does not
provide approximate invariance under the moving gaps; obtaining (4.1) on
the cycle-completed moving diagram is precisely the unproved step.

---

## 5. Projective and scope audit

The constant-word obstruction is immediate and correctly scoped.  The
length-two marginal gives `L(0)=L(1)` almost surely.  Stationarity shifts
this to every adjacent pair, so `L(0)` is invariant.  Its fair marginal
precludes ergodicity.  This rejects a single projectively consistent
stationary realization of all frozen constant-word laws; it does not
reject a horizon-dependent sequence of unrelated finite laws.

The theorem's exact hypothesis ledger is essential:

```text
one literal sign reader V at both endpoints                    REQUIRED
all B_j complete processes on the original weakly mixing T     REQUIRED
conditional independence over the full root process            REQUIRED
conditional identical distribution across rows                 REQUIRED
exact cycle identities on the moving completed diagram          REQUIRED

distinct general readers phi,psi                               NOT COVERED
conditional replicas only on a fixed window                    NOT COVERED
relative-iid replicas living only in an extension              NOT COVERED
approximate moving-coordinate replicas                          NOT PROVED
G_2 / triple mixing                                             NOT PROVED
```

For distinct readers the four vertex factors no longer square away into
(2.1).  For an abstract relative-iid extension, the ratio need not be a
factor of the original weakly mixing `T`.  And fixed-cylinder compactness
does not retain coordinates whose offsets move with `d_j` and
`a_i-a_j`.  R-915 explicitly records each firewall, so the theorem is not
being applied beyond its hypotheses.

---

## 6. External reference audit, kept separate from the core proof

The cited class and construction statements are accurate as scoped.

* Cortez--Petite identify `Z`-Toeplitz subshifts with minimal symbolic
  almost-one-to-one extensions of odometers.  A nonperiodic literal
  Toeplitz subshift therefore has a nontrivial odometer factor.  The
  pushforward of any invariant probability is Haar because the odometer
  is uniquely ergodic; its eigenfunctions lift, so the measure system is
  not weakly mixing.  This excludes literal Toeplitz gluing, not all
  hierarchical symbolic constructions.
* Kalikow's theorem is exactly that twofold mixing implies threefold
  mixing for rank-one transformations.  Hence a mixing rank-one
  construction cannot realize a strict failure of `G_2`.  This says
  nothing about multi-tower or infinite-rank constructions.
* Pavlov's theorem says that every prescribed zero-Banach-density subset
  of `N` can carry arbitrary finite-alphabet data inside a suitable
  minimal zero-topological-entropy subshift.  R-915 correctly uses it only
  as a topological sparse-coding warning, not as a measure-mixing graph
  construction.
* Recent problem surveys, including Ryzhikov's July 2026 discussion of
  Kalikow's theorem, do not announce a solution of the unrestricted
  Rokhlin problem.  This literature check supports the report's open-status
  language but is logically independent of Theorem 2.1.

Primary sources checked:

```text
https://arxiv.org/abs/math/0604492
https://arxiv.org/abs/1502.02307
https://doi.org/10.1017/S014338570000242X
https://arxiv.org/abs/2308.08013
https://arxiv.org/abs/2405.03641
https://arxiv.org/abs/2411.07234
https://arxiv.org/abs/2607.11852
```

---

## 7. Final ledger

```text
R-915 primary integrity/checker                              PASS
rectangle reindexing (2.9), all signed anchors/gaps          PASS
conditional independence -> root-measurable increments       PASS
conditional identical-law transfer, including q=j            PASS
replica ratio has every d_j as period                         PASS
infinite gcd reduced to finite Bezout subset                  PASS
weak mixing -> T^g ergodic -> deterministic ratio             PASS
conditional iid -> point-mass noise -> theta=1                PASS
quantitative TV shadow, fibrewise reading                     PASS
constant-word projective obstruction                          PASS
Toeplitz/rank-one/sparse reference claims                     PASS AS SCOPED

moving-cycle conditional-replica closure                      OPEN
distinct-reader analogue                                      OPEN
strict graph gate G_2                                         OPEN
triple and higher-order mixing                                OPEN
same-one-T graph counterexample                               NONE
```

The R-915 exact no-gluing theorem is suitable for registration as a
route-pruning result.  It is a genuine global compatibility obstruction,
but the theorem-strength moving-coordinate closure remains the bottleneck.
