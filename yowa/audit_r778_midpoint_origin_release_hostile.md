# Hostile audit of R-778 midpoint-origin release

## 0. Verdict

**PASS WITH BINDING QUALIFICATIONS.**

The exact finite claims in R-778 survive independent recomputation:

1. complement edges satisfy the integer midpoint and inverse-start
   identities;
2. one bounded operator cannot copy a fixed nonzero vector from a growing
   orthonormal edge packet;
3. the private source phase produces orthogonal physical outputs whose
   gap-gauge squares retain the same nonzero midpoint mark;
4. the finite conditional-star cylinders are positive and consistent;
5. deleting the source or any one complete occurrence role gives the
   required product marginal;
6. the remote parity inputs are orthonormal, their conditional images have
   Gram matrix `rho^2 I`, and conditional expectation is a contraction;
7. the parity is top for both canonical-cycle incidence partitions inside
   the abstract star; and
8. the matching contribution survives the critical pair normalization.

The hostile audit found and patched four material scope errors and three
notation/typing defects in the frozen primary:

```text
stationarity:
  the one-index conditional star is static; no invariant joining or
  Q-intertwining identity was proved;

track provenance:
  P_s are separate coordinate tracks, not proved translates of one fixed
  endpoint observable in the same graph system;

full-top typing:
  F and H are source-side functions; only the abstract input parity P_s is
  literally top in every star occurrence;

raw compiler syntax:
  the star does not realize the special R-767 insertion/coboundary,
  previsibility, or raw-window address map;

collisions:
  independent Bernoulli channels prevent accidental moment identities,
  not equality of physical addresses;

notation:
  B_d is now the integer midpoint and mathcal_M_d=binomial(N_d,2) is the
  critical pair count;

gate status:
  G_midpoint-origin-release is a proposed sufficient classification, not a
  proved exhaustive or minimal consequence of the compiler.
```

After these corrections, R-778 proves a useful static obstruction to any
argument using only centering, proper faces and Bessel bounds.  It does
**not** produce a nonproduct cofinal graph cluster, an equivariant joining,
or a licensed R-767 inverse-start term.  The remaining bottleneck is still
origin/provenance: transfer a positive midpoint-resonant term through the
literal fixed-function same-row compiler to a registered release endpoint.

Neither universal multiple mixing nor a counterexample is proved.

---

## 1. Frozen audited state

The corrected primary bundle is

```text
b554f801ce843fb7436be19bcc650e9d1884ba3ce6d9c83d489b5a8747cfcab4
  r778_midpoint_origin_release_attack.md

e9748ccb3d684c91af0a7570dc2283bc42d8f6bfb073d85a85143aafae155b17
  verify_r778_midpoint_origin_release_attack.py

7398c3031c8d533f3e4c8850ecdcb81661f835b7e2bac9aed9a652850a78298b
  midpoint_origin_release_attack_r778.sha256
```

The hostile checker does not import the primary checker.  It independently
enumerates the finite probability tables and recomputes the Walsh,
midpoint, Bessel, top-parity, normalization and equivariance claims.

---

## 2. Exact midpoint and Hilbert-space firewall

For a complement edge,

```text
t=C_d-s,              g=C_d-2s,
-s=(g-C_d)/2.                                           (2.1)
```

With

```text
epsilon_d=C_d mod 2,
B_d=(C_d-epsilon_d)/2,
k=B_d-s,
```

the endpoints are the integral pair

```text
s=B_d-k,              t=B_d+k+epsilon_d.              (2.2)
```

No half Koopman power occurs.  The audit enumerated every ternary-word
complement matching through depth ten and verified that its `N_d/2` starts,
ends and gaps have the claimed distinctness.

If `(v_e)_(e in S)` is orthonormal and one bounded `A` satisfies
`Av_e=lambda_e h_0`, `|lambda_e|=1`, then Bessel applied to `A^*h_0`
gives

```text
|S| ||h_0||^2 <= ||A||^2.                            (2.3)
```

Thus a fixed nonzero common line cannot occur on a growing matching under
one uniformly bounded operator.  This conclusion is about vectors, not
their pointwise squares.

---

## 3. Private-phase source table

On independent Bernoulli channels take

```text
H=xi(4/5+(3/5)m),       c=24/25,       rho=1/2.
```

Then

```text
E H=0,       E|H|^2=1,       |H|^2=1+cm,
||H||_infinity=7/5.                                      (3.1)
```

For every complement start `s`, put

```text
r_s=rho F V^(-s)H,
z_s=V^s r_s=rho(V^sF)H.                                 (3.2)
```

Exact Walsh multiplication gives

```text
|r_s|^2=rho^2(1+cV^(-s)m),
<V^(-s)m,|r_s|^2>=rho^2c=6/25,                          (3.3)

<z_s,z_t>=rho^2 1_(s=t).                                (3.4)
```

Consequently the physical outputs are Bessel although their squares have
the full affine midpoint predictor.  For `|S_d|=N_d/2` and
`mathcal_M_d=binomial(N_d,2)`, the signed matching trace is

```text
[N_d/(2sqrt(mathcal_M_d))](6/25) -> 6/(25sqrt(2)).       (3.5)
```

This is an exact fixed-function source-side table.  Equations (3.1)--(3.5)
do not identify `F` or `H` with a raw remote occurrence block.

---

## 4. Markov kernel, proper faces and top parity

For the `2r` occurrence roles of the canonical transverse cycle, let

```text
P_s=product_(x in O)Y_(x,s),
z_s=rho(V^sF)H.
```

For every finite set `I` of distinct tracks, the conditional cylinder law
is

```text
product_(s in I) 2^(-2r)(1+z_sP_s).                       (4.1)
```

Because `|z_s|<=7/10`, every atom is nonnegative.  Each factor normalizes
to one and has conditional parity mean `z_s`, hence the cylinders are
consistent and

```text
E[P_s | source]=z_s.                                      (4.2)
```

If one sign in a block is summed out, its parity perturbation vanishes.  If
one complete occurrence role is deleted, this happens in every block, so
the source and all remaining roles have product marginal.  If the source
is deleted, every nonempty finite remote Fourier coefficient is

```text
E product_(s in I)z_s
 =rho^|I| E[H^|I| product_(s in I)V^sF]=0,                 (4.3)
```

because the distinct `F` coordinates occur once.  Thus the entire remote
marginal is fair product and the `P_s` are orthonormal.

Conditional expectation between these probability marginals is a Markov
contraction.  Moreover (3.4) and (4.2) give

```text
<QP_s,QP_t>=rho^2 1_(s=t),                                (4.4)
```

so the output Bessel bound is independent of depth.

Each `P_s` contains one centered sign from every occurrence of the
canonical cycle.  It is therefore top for both all-two incidence
partitions in this abstract tensor star.  This statement does not bind the
star to the special inserted difference or to literal compiler addresses.

---

## 5. The exact equivariance defect

The static construction uses the one-index table

```text
z_s=rho(V^sF)H.                                           (5.1)
```

Under the natural source shift,

```text
V z_s=rho(V^(s+1)F)(VH),                                 (5.2)
```

whereas relabeling the coordinate track gives

```text
z_(s+1)=rho(V^(s+1)F)H.                                  (5.3)
```

The Walsh supports in (5.2) and (5.3) differ.  Therefore the displayed
one-index kernel supplies no diagonal invariance or `Q`-intertwining law.

The formal two-index table

```text
z_(a,b)=rho(V^aF)(V^bH),
V z_(a,b)=z_(a+1,b+1)                                    (5.4)
```

is equivariant.  But the desired outputs form the slice `(a,b)=(s,0)`,
whose invariant differences `a-b=s` change with the edge.  Formula (5.4)
therefore does not turn that slice into the orbit of one fixed observable.
Getting these changing differences from fixed colors and previsible graph
rows is exactly the missing origin theorem.

---

## 6. Binding scope ledger

```text
integer midpoint normalization;                              PROVED
phase-free common-output Bessel firewall;                     PROVED
private-phase marked-square source stress;                    PROVED
positive consistent finite conditional cylinders;             PROVED
all proper occurrence/source marginals product;               PROVED
static Markov contraction and output Gram rho^2 I;             PROVED
canonical-cycle top parity inside abstract star;               PROVED
critical matching response 6/(25sqrt(2));                      PROVED

static P_s tracks -> orbit of one fixed endpoint observable;   NOT PROVED
static Q -> Z-intertwining conditional expectation;            NOT PROVED
source-side F,H -> literal R767 root/tail occurrence factors;   NOT PROVED
independent channels -> distinct physical raw addresses;       FALSE
abstract parity -> special R767 insertion/coboundary syntax;    NOT PROVED
static star -> nonproduct cofinal off-diagonal graph cluster;   FALSE

actual fixed-function compiler -> response-retaining release;  OPEN
G_midpoint-origin-release exhaustive/minimal;                  NOT PROVED
universal multiple mixing theorem or counterexample;           NOT OBTAINED
```

The separately supplied `P/Q` mirror calculation with residual
`D(n_0-t_1)` is not a frozen input of this audit.  Any use of it remains a
declared companion dependency and still requires a typed mirror-tail
identity.
