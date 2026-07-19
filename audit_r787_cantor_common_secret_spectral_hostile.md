# Hostile audit of R-787: Cantor common-secret spectral localization

## 0. Verdict

**PASS after one material scope repair.**  The audit also removes an
unnecessary endpoint-component caveat by proving that the reduction is
automatic once the mixing source and all three pair products are present.

The relative-square lift, the three grouped-face formulas, the conditional
Host--Assani application, the positive pairwise-independent stress and the
multiplicity-one firewall are correct at their stated scope.  The audit
found one logical overstatement in the original verdict.  It had displayed
the full graph-secret gate as equivalent to supplying the grouped endpoint
product/orthogonality transfer.  Grouped endpoint product by itself gives
only AC localization in the general polarized branch.  It gives zero under
the extra proper-block conditions `Qf=Qg=0`; otherwise another
orthogonality, zero or same-row release is still needed.

The primary now records only the licensed one-way route

```text
grouped endpoint product
+ zero/orthogonality (or another same-row release)
 -> the required graph-secret release.                         (0.1)
```

It explicitly says that grouped endpoint product alone is not equivalent to
the gate.  No other mathematical repair was required.  R-787 proves neither
the universal multiple-mixing statement nor a graph-origin counterexample.

---

## 1. Exact relative-square lift

Disintegrate the source--remote joining as

```text
kappa(dz,dx)=mu(dz)kappa_z(dx)
```

and form its relatively independent square over `z`.  For

```text
F(x,x')=f(x)conjugate(f(x')),
G(x,x')=g(x)conjugate(g(x')),
```

conditional independence gives, including every conjugation,

```text
E[(W^aF)(W^bG)|z]
 = [int (U^af)(U^bg)dkappa_z]
   conjugate([int (U^af)(U^bg)dkappa_z])
 = |Q[(U^af)(U^bg)](z)|^2.                         (1.1)
```

This is an exact identity after the graph cluster has already produced
`kappa`; it does not commute a finite graph WOT limit with a nonlinear
square.  The independent checker rederives (1.1) over Gaussian-rational
complex data, whereas the primary checker used a real specialization.

The relative-square law is invariant, and its conditional expectation
operator `J` intertwines the diagonal remote action `W` with the source
Koopman action.  Therefore the two source--endpoint faces obey

```text
int phi(z)H(W^aA)drho=<phi,U_T^aJH>.                (1.2)
```

Two-sided source mixing and triangular escape of `a` (and separately `b`)
make those two faces product.  This is the complete use of the original
mixing hypothesis at this stage.

The third face is algebraically different.  Diagonal invariance gives

```text
int H_1(W^aA)H_2(W^bA)drho_A
 =int H_1(A)W^(b-a)H_2(A)drho_A,                   (1.3)
```

and for the lifted endpoint tests

```text
int F W^nG drho_A=||Q[f U^n g]||_2^2.              (1.4)
```

Formula (1.4) is exact.  It is not a mixing coefficient of an original
marginal system: `W` acts on the generally nonproduct relative-square
marginal `rho_A`.  That action need not be mixing or even ergodic.  Hence
`|b-a|->infinity` alone does not make (1.4) a product.  This is the precise
remaining grouped full-top face, not an omitted arithmetic gap.

---

## 2. Host--Assani hypotheses and contrapositive

Assani's Theorem 1 states the relevant local projection identity for a
pairwise-independent joining of three ergodic systems.  Applied with the
source in the first coordinate, it replaces the first test by the sum of
its Kronecker and absolutely-continuous spectral projections.  The theorem
does not add a separate assumption that the joining itself is ergodic.
The source used for this audit is:

```text
I. Assani, Multiple return times theorems for weakly mixing systems,
Ann. Inst. H. Poincare Probab. Statist. 36 (2000), Theorem 1,
https://www.numdam.org/item/AIHPB_2000__36_2_153_0/
```

The grouped endpoint system need not be ergodic, but this causes no extra
gate here.  Let `c_1,c_2` be its invariant ergodic-component labels.  The
endpoint pair product gives product law to these labels and gives endpoint
marginal `rho_(c_1) tensor rho_(c_2)` after conditioning on them.

For a bounded component-label test `psi(c_2)`, put

```text
K(z,A_1)=E[psi(c_2)|z,A_1].                         (2.1)
```

The label `c_2` is invariant, so `K` is invariant under `T times W` on the
product marginal `mu tensor rho_A`.  On every ergodic endpoint component,
`T times W_(c_1)` is ergodic because the mixing source `T` is weakly mixing.
Therefore `K` depends only on `c_1`.  Product law of `(c_1,c_2)` then makes
`K` constant.  Thus `c_2` is independent of the complete pair `(z,A_1)`;
symmetrically `c_1` is independent of `(z,A_2)`.

It follows that conditioning the cluster on `(c_1,c_2)` preserves all
three pair products:

```text
mu tensor rho_(c_1),
mu tensor rho_(c_2),
rho_(c_1) tensor rho_(c_2).                         (2.2)
```

The three component systems are ergodic, so Assani's identity applies
componentwise.  Integrating the component identities shows that for

```text
h(z)=E[F(A_1)G(A_2)|z]
```

one has

```text
h=P_Kh+P_ach.                                      (2.3)
```

For a mixing source the Kronecker space consists of constants, so

```text
h-int h=P_ach.                                     (2.4)
```

Consequently the valid contrapositive for a limit `y` has no component
alternative:

```text
P_sing y !=0
 -> the grouped endpoint face is nonproduct.                   (2.5)
```

The automatic reduction uses all three pair products and source weak
mixing.  It does not infer the missing endpoint product from arithmetic
separation; that third face remains the substantive hypothesis.

---

## 3. What positivity closes, and what it does not

Under the special proper-block typing

```text
Qf=Qg=0,
```

the lifted endpoint tests have zero means:

```text
int F drho_A=||Qf||_2^2=0,
int G drho_A=||Qg||_2^2=0.                         (3.1)
```

If the third pair marginal is product, the limiting mean of the
nonnegative conditional square (1.1) is zero.  Its bounded nonnegative
limit is therefore zero, and the centered elementary square response
vanishes.  This is a genuine closure of that specially typed branch.

For a general polarized payload, (2.2) yields only `y in H_ac`.  A nonzero
AC vector is compatible with mixing, and its pairing with an AC part of the
mark need not vanish.  Nor does AC membership give a uniform
Riemann--Lebesgue estimate for a moving family of spectral densities.  This
is why the original equivalence claim was too strong and why repair (0.1)
is material rather than editorial.

---

## 4. Positive pairwise-independent stress

The stress construction in R-787 is positive and pairwise independent.
Take the source to be a Bernoulli sign shift times a mixing singular-spectrum
system `R`, and conditionally sample remote signs with

```text
P(A_j=a,C_j=c|epsilon,z)=1/4[1+ac r_j],
r_j=alpha epsilon_j sqrt(1+delta h(R^jz)).         (4.1)
```

The strict bound `alpha sqrt(1+delta)<1` makes every probability positive.
Each individual remote sign is conditionally fair, hence each
source--remote law is product.  For the two remote processes, a Walsh
character with unequal index sets contains an unpaired fair sign.  With
equal nonempty index sets it contains distinct centered independent source
signs `epsilon_j`.  Every nonconstant mixed character therefore vanishes,
so the complete remote processes are independent.  Independent unused
`R` coordinates make the three role marginals identical without changing
this conclusion.

For the two time-zero remote signs,

```text
q=alpha epsilon_0 sqrt(1+delta h(z)).               (4.2)
```

The private Bernoulli sign kills every nonzero Fourier coefficient of `q`,
while its variance is `alpha^2`; hence `q` has Haar spectral measure.  But

```text
|q|^2-alpha^2=alpha^2 delta h,                     (4.3)
```

which is a nonzero singular-spectrum vector.  Thus the implication

```text
q in H_ac -> S(q) in H_ac
```

is false even inside a positive invariant pairwise-independent joining of
a mixing system.  The example is deliberately not an off-diagonal graph
cluster, so it is a firewall against an invalid spectral-algebra step, not
a counterexample to multiple mixing.

---

## 5. Multiplicity-one firewall

For AC vectors `y_1,...,y_m`, multiplicity is controlled by the pointwise
rank of their matrix spectral density.  One nonzero `y` supplies only one
cyclic channel.  Every translate `U^ny` and every `p(U)y` stays in that same
cyclic subspace and has pointwise fiber rank at most one.  The independent
checker verifies that all `2 x 2` minors of the corresponding Gram density
vanish even for a large labelled catalogue.

Cantor labels, separated rerooting times and a common nonzero weak limit do
not produce a second all-shift-orthogonal channel.  To prove rank at least
two one needs cross identities such as

```text
<U^n y_i,y_j>=0 for every n and i!=j.              (5.1)
```

For the proposed leaf channels those coefficients return to the covariance
of two complete conditional squares: four replicas and eight elementary
endpoint slots.  This is the same unreleased full top.  Moreover finite or
infinite Lebesgue multiplicity is not itself contradictory for a mixing
transformation.  A multiplicity argument would need both the missing rank
identity and a genuinely forbidden structural endpoint.

---

## 6. Final audit ledger

```text
relative-square conditional-square identity;                  VERIFIED

two source/endpoint grouped faces from source mixing;          VERIFIED

endpoint/endpoint coefficient = ||Q[fU^ng]||_2^2;              VERIFIED

endpoint difference escape -> endpoint grouped product;        FALSE

automatic endpoint-component reduction under all pair products; VERIFIED

Host--Assani projection after component reduction;             VERIFIED
                                      theorem hypotheses audited

P_sing y !=0 -> grouped endpoint nonproduct;                   VERIFIED

Qf=Qg=0 + grouped product -> elementary square zero;           VERIFIED

general grouped product -> full graph-secret gate;             NOT PROVED

q in H_ac -> S(q) in H_ac;                                    FALSE
                                      positive PI stress

one AC secret and all translates -> multiplicity >=2;          FALSE

actual graph chronology -> grouped endpoint product,
rank-Gram orthogonality or another same-row release;            OPEN.
```

The surviving bottleneck is therefore exact: derive a third grouped-face
release, or an equivalent zero/orthogonality release, from the actual
cofinal graph origin.  R-787 localizes the consequence of such a release;
it does not supply the release.
