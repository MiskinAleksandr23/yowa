# Independent audit of R-684 — cohomological contraction

**Date:** 2026-07-16 UTC

**Scope.**  This audit checks the frozen chain, invariant-mean, typed-face,
and cup-product calculations in `cohomological_contraction_r684.md`.  It does
not promote the package to an order-descent proof.  The missing fixed
proper-role certificate in (7.2) remains explicitly unproved.

## Verdict

The scoped mathematical conclusions survive after two local but necessary
repairs.

1. The first version mixed augmented and unaugmented degree-zero bar-chain
   conventions.  Formula (3.2), read literally at `p=0`, produced the empty
   simplex, while the cellular complex `P_*`, the assertion `H_0=0`, and the
   implementation all intended the unaugmented complex.  Moreover,
   `partial C_a+C_a partial=I` is false on a vertex in that convention: its
   value is `[v]-[a]`.  The document now sets `partial[a]=0`, restricts the
   cone identity to positive degree, and sets `H_(-1)=H_0=0`.  The primary
   checker now enforces zero boundary on vertices.
2. The first version called the all-upper term of (4.20) uniquely
   collision-free without first saying that the path vertices are distinct.
   Gaps `(1,-1)` give vertices `(0,1,0)`, so even the all-upper term then has
   a collision.  The statement now assumes pairwise distinct vertices,
   exactly the condition eventually supplied by the separated bad row.

Neither repair changes Proposition 3.1 in positive degree, the filling
bound, the mean identity, or the separated-row asymptotic cup ledger.

## 1. Normalized bar and cellular conventions

The normalized homogeneous basis quotients simplices with consecutive equal
vertices.  With the repaired unaugmented convention, the boundary is zero
on `B_0` and is the alternating deletion boundary in positive degrees.
Deletion preserves the degeneracy quotient, and double deletion cancels in
opposite-sign pairs, so `partial^2=0`.

For a one-simplex,

```text
partial L(a,b)=[b]-[a]=partial[a,b].
```

For a two-simplex the only chain-map condition is

```text
L(b,c)-L(a,c)+L(a,b)=0.
```

It holds for every ordering and equality pattern because signed paths add.
In degrees at least two the cellular projection is zero.  Thus `p` is a
chain map and `p i=I` on the cellular line.

For every positive-degree normalized chain, direct alternating deletion
gives

```text
partial C_a+C_a partial=I.
```

In the recursion, the induction hypothesis and the chain-map identity give

```text
partial z_sigma
 =partial sigma-i p(partial sigma)
  -partial H_(p-1)(partial sigma)=0.
```

Since `z_sigma` has positive degree, the repaired cone identity applies and
gives `partial H_p sigma=z_sigma`.  This proves
`partial H+H partial=I-i p`.  Every operation translates with the first
vertex, so the homotopy is equivariant.  The audit checker exhausts all
normalized simplices on five signed vertices through degree four and all
apices on a smaller degree-three catalogue, including nonconsecutive vertex
repetitions.

## 2. Signed degree-one formulas and the filling bound

For `b>a`, coning `[a,b]-L(a,b)` kills the first unit edge and gives

```text
H_1[a,b]=-sum_(j=a+1)^(b-1)[a,j,j+1].
```

For `b<a`, the sign of `L(a,b)` reverses and no term degenerates:

```text
H_1[a,b]=sum_(j=b)^(a-1)[a,j,j+1].
```

In particular `[a,a-1,a]` is allowed because its equal vertices are not
consecutive.  Direct boundary evaluation gives
`partial H_1[a,b]=[a,b]-L(a,b)` in both orientations.  The audit checks every
signed pair in `[-10,10]^2`.

If `d=|a-b|>=2`, the ordered long edge differs from each positively oriented
unit edge, hence

```text
||[a,b]-L(a,b)||_1=d+1.
```

Every normalized two-simplex has at most three nondegenerate faces.  By the
triangle inequality, for every finite real two-chain `A`,
`||partial A||_1<=3||A||_1`.  Therefore any filling of the displayed
boundary obeys `||A||_1>=(d+1)/3`.  This proof is coefficient-independent
and requires neither equivariance nor the particular recursive `H`.  The
checker additionally enumerates signed two-simplex combinations with
boundary cancellations.

## 3. Invariant mean and typed faces

For a diagonal-invariant homogeneous `p`-cochain, the terms in
`d(sF)+s(dF)` containing

```text
M_x F(x,g_0,...,hat(g_j),...,g_p)
```

occur with signs `(-1)^j` and `(-1)^(j+1)`.  They cancel, while deleting the
cone vertex leaves the constant `F(g_0,...,g_p)`.  This proves the pointwise
norm-one identity `ds+sd=I`.

For the correlation cochain, after the other coordinates are fixed,

```text
K(x,g_0,...)=int U^x f_0 . G dmu.
```

Twofold mixing and `int f_0=0` put this scalar sequence in `c_0(Z)`.  A
positive invariant mean vanishes on `c_0(Z)`, so `sK=0` and hence
`K=s(dK)`.  There is no exchange of a moving ordinary limit with the mean.
An actual finite cyclic probability model in the audit checker verifies the
same algebra exactly: averaging the orbit of a centered first reader gives
zero pointwise, and the cyclic Haar average of `dK` equals `K`.

The typed-face diagnosis is also correct.  In
`K(x,g_0,...,hat(g_j),...,g_q)`, all `r=q+1` reader slots remain; `f_0` is
attached to `x` and the remaining coordinates are reassigned by position.
This is not the typed marginal obtained by deleting both `f_j` and `g_j`.
When every reader is the same, the label mismatch disappears but the arity
mismatch remains.

## 4. Cup product, signs, and collision constant

With the standard left-module inhomogeneous differential,

```text
b_i(a+b)=b_i(a)+U^a b_i(b).
```

The cup convention used in (4.13)--(4.14) is

```text
(c cup d)(g_1,...,g_(p+q))
 =c(g_1,...,g_p) tensor U^(g_1+...+g_p)
    d(g_(p+1),...,g_(p+q)).
```

Thus `delta f_0=b_0`, every `delta b_i=0`, and the Leibniz rule gives
`delta(f_0 cup b_1 cup ... cup b_(r-1))=b_0 cup ... cup b_(r-1)` with no
extra sign.  The multiplication-integral functional is bounded and
invariant on the projective tensor product, so applying it commutes with
the scalar differential.

Expanding each factor

```text
U^(v_(i-1))b_i(g_i)=U^(v_i)f_i-U^(v_(i-1))f_i
```

gives coefficient `(-1)^(number of lower choices)`.  On pairwise distinct
path vertices, the all-upper term is the unique collision-free term.  If a
non-top choice has no singleton cluster, each occupied vertex must contain
two adjacent roles.  Starting at role zero forces the unique matching

```text
{0,1},{2,3},...,{r-2,r-1}.
```

It exists only for even `r`, has exactly `r/2` lower choices, and therefore
contributes

```text
(-1)^(r/2) product_j int f_(2j)f_(2j+1) dmu.
```

This confirms (4.24).  The independent checker enumerates the ledger through
`r=14` and verifies the general Leibniz identity by exact `Fraction`
arithmetic on cyclic probability spaces for `3<=r<=6`.

For `r=3`, direct multiplication freezes the signs as

```text
 K(0,a,a+b)
-int f_0 U^a(f_1f_2)
-int (f_0f_1)U^(a+b)f_2
+int (f_0f_1)U^a f_2.
```

The scalar inhomogeneous differential is
`a_2(b,c)-a_2(a+b,c)+a_2(a,b+c)-a_2(a,b)`, exactly as in (4.26).

## 5. Quantifier and circularity result

The chain calculations are finite identities for arbitrary signed integer
vertices.  The mean calculation is explicitly finitely additive and is not
used as ordinary convergence.  The cup asymptotics use pairwise separation
only after the exact expansion, and each non-top term then has at most
`r-1` fixed collision-cluster readers.  No rate, density-one replacement,
or moving-reader approximation is inserted.

The calculations lower bar/cochain degree but never delete a statistical
tensor role.  Consequently they do not prove (7.2), and the package does not
silently assume pairwise-independent joinings are product, uniform mixing,
or a bounded proper-role primitive.  The scoped verdict is therefore:
**exact obstruction package after repair; no target promotion.**

## 6. Verification commands

```text
python3 verify_r684_cohomological_contraction.py
python3 verify_audit_r684_cohomological_contraction.py
python3 verify_r667_independent_mechanism.py
python3 verify_r673_independent_mechanism.py
python3 -m py_compile verify_r684_cohomological_contraction.py \
  verify_audit_r684_cohomological_contraction.py
git diff --check -- cohomological_contraction_r684.md \
  verify_r684_cohomological_contraction.py \
  audit_r684_cohomological_contraction.md \
  verify_audit_r684_cohomological_contraction.py
```

The first two commands are the primary and independent audits.  The next
two are regression checks for the Laurent/compiler packages explicitly
reused by R-684.  All are expected to terminate with their frozen success
messages; none encodes the missing Rokhlin implication.
