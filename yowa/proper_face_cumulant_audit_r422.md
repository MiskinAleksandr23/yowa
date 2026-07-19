# R-422 — adversarial audit of proper-face cumulants and the finite-rank Gaussian/chaos gap

> **R-435 correction of this audit.**  The coefficient checks and abstract
> proper-block theorems below are correct, but the provenance verdict was
> not.  R-394 certifies proper families of oldest innermost slabs; the
> `J_(d,a)` in R-405/R-418 are newest outer faces, whose complete siblings
> need not be product.  R-405's full-space pairwise orthogonality is itself
> only an abstract assumption; physically, outer cross operators can be
> nonzero on new layers.  Hence the finite-rank fourth-law gap survives
> only as an abstract conditional theorem.

## 0. Verdict and corrections

This note audits R-418 against the R-394 provenance ledger and the abstract
R-405 interface, checks all scalar and vector coefficients, tests finite
models, and rederives the common-word/product-word fourth-moment comparison.

The core calculation is correct under an abstract proper-block hypothesis,
but its claimed application to the physical hierarchy is not.

1. R-394 certifies product law for every proper family of the oldest
   innermost slabs.  That hypothesis is enough for cumulant recursion in
   that direction.  The newest outer `J_(d,a)` maps used by the common-word
   recursion are a different direction.
2. The recursion must be applied to the `r` blocks at each successive
   level.  It is false that every proper subset of the `r^d` individual word
   cells is independent.  The hard field `W_r^(tensor d)` already has full
   line relations inside proper subsets of the whole cube.
3. Every coefficient in R-418 Sections 1--4 is correct:

   ```text
   r^(1-k/2),  12,  24,  3/2,  4/3,
   5,  21+12sqrt(3).                                  (0.1)
   ```

   Exact finite enumeration at `r=3,4` and arbitrary `r>=5` confirms the
   formulas.
4. Theorem 4.1 is sound abstractly for a nonzero algebraic finite-rank tensor contained
   in finite-dimensional centered `L4` subspaces.  The common statistic has
   fourth moment tending to `3||y||_2^4`; the product statistic tends to a
   decoupled Gaussian chaos with fourth moment

   ```text
   3||y||_2^4+3 Var(V)>3||y||_2^4.                    (0.2)
   ```

   Jensen has the stated orientation for `P_dF_d=G_d`.  It does not exclude
   a Markov map in the reverse direction.
5. Three ancillary statements required correction.  The independent-copy
   fourth error is `O_(r,m_0,sigma)(N^(-1))`, not `O_r(N^(-1))`; the
   `k`-th cumulant scales by `N^(1-k/2)`, not always by `N^(-1)`; and the
   Markov comparison for `L4` variables must use the canonical `L4`
   contraction extension.
6. A finite-partition witness retains a nonzero scalar defect and a nonzero
   finite-rank **projection** of a response.  It need not produce an exact
   finite-rank vector in the cochannel range, and non-equivariant coarse
   conditional expectations need not commute with face recursion.  Thus
   R-418 cannot be promoted to every least-order response by a silent finite
   partition reduction.

The corresponding provenance and wording corrections have been made
directly in `proper_face_cumulant_r418.md`.  No countermodel to the corrected
finite-rank theorem was found; explicit countermodels below show that each
discarded strengthening is genuinely false.

---

## 1. Which face independence is actually certified

At depth `d`, R-394 constructs `eta_d` by one ordered graph step from
`eta_(d-1)`.  In the oldest innermost slab coordinate it certifies

```text
Law((face_a)_(a in I))=eta_(d-1)^(tensor I)
                     for every I proper subset [r].   (1.1)
```

The same assertion is available in another direction only after that
direction has separately been certified by the ordered construction.  The
ledger explicitly does not include arbitrary axis exchangeability or
conditional independence of complete crossing faces.

R-405 uses the weaker Hilbert consequence

```text
J_(d,a)^*J_(d,b)=0              on L2_0, a!=b.         (1.2)
```

Equation (1.2) says that two distinct face algebras are orthogonal at the
centered level.  It does not imply that three or four of them are jointly
independent.

### Proposition 1.1 (exact hypothesis needed by the cumulant proof)

Let `(X_a)_(a<r)` be identically distributed random vectors.  For a joint
cumulant of order `k<r`, it is enough that every family of at most `k`
distinct block sigma algebras among the `X_a` is product.  Under this
hypothesis,

```text
kappa(Z_1',...,Z_k')
 =r^(1-k/2) kappa(Z_1,...,Z_k),                        (1.3)
```

where each primed variable is the normalized sum of the corresponding
coordinate over `a<r`.

#### Proof

Multilinearity expands the left side into `r^k` label assignments.  A term
using at least two labels is a mixed cumulant of independent block sigma
algebras and vanishes.  The `r` constant-label assignments remain, each
with normalization `r^(-k/2)`.  QED.

R-394's (1.1) supplies this hypothesis simultaneously for every `k<r` in
the innermost direction.  Thus R-418 Proposition 1.1 is valid for an
abstract recursion built in that direction.  It does not apply to the
outer `J_(d,a)` recursion from R-405 without a new compatibility theorem.

### Stress 1.2 (pairwise face orthogonality is insufficient)

Take independent Rademacher signs `A,B,C,D` and, for `r=5`, put

```text
X_0=A,  X_1=B,  X_2=AB,  X_3=C,  X_4=D.              (1.4)
```

All five variables have the same centered sign law and every pair is
independent, so (1.2) holds.  But

```text
E X_0X_1X_2=1.                                       (1.5)
```

The third cumulant of `5^(-1/2)sum_aX_a` therefore contains the nonzero term
`6/5^(3/2)`, although every individual third cumulant is zero.  This directly
falsifies the R-418 recursion if proper-block independence is replaced by
pairwise orthogonality.

### Stress 1.3 (wordwise proper independence is false)

In the hard R-394 model, Haar measure on

```text
V_d=W_r^(tensor d),
W_r={u in F_2^r:sum_a u_a=0},                          (1.6)
```

has the certified proper-slab law at every recursive level.  At depth two,
however, every full row and every full column of the `r by r` cell array has
even parity.  A row contains only `r` of the `r^2` cells and is therefore a
proper subset of the complete word set, but it is not independent.

Consequently the common-word sum must be grouped as

```text
F_d=r^(-1/2)sum_(a<r)J_(d,a)^(tensor s)F_(d-1),       (1.7)
```

and Proposition 1.1 applied one level at a time.  Expanding all `r^d` word
terms first and declaring every proper word set independent is invalid.

---

## 2. Scalar fourth-moment and constant audit

Let the `X_a` be centered, have variance `sigma^2`, common fourth moment
`m`, and proper-product block marginals.  Put

```text
Z'=r^(-1/2)sum_(a<r)X_a.                              (2.1)
```

The full multinomial expansion is

```text
r^2 E(Z')^4
 =sum_a E X_a^4
  +4sum_(a!=b)E X_a^3X_b
  +6sum_(a<b)E X_a^2X_b^2
  +12sum_a sum_(b<c; b,c!=a)E X_a^2X_bX_c
  +24sum_(a<b<c<e)E X_aX_bX_cX_e.                    (2.2)
```

Pairwise independence and centering kill the `3+1` terms and give

```text
E X_a^2X_b^2=sigma^4.                                (2.3)
```

This proves the R-418 coefficient ledger `6,12,24`.

### 2.1 Arity at least five

If `r>=5`, all three- and four-label families in (2.2) are proper product
families.  Hence

```text
m'=m/r+3(r-1)sigma^4/r,                               (2.4)
```

and iteration gives

```text
m_d=3sigma^4+r^(-d)(m_0-3sigma^4).                   (2.5)
```

The fourth cumulant is therefore multiplied by `r^(-1)`, consistent with
`r^(1-4/2)`.

An exact finite check is obtained from `U_1,...,U_(r-1)` independent
uniform variables in `Z/3Z`,

```text
f(0)=2, f(1)=f(2)=-1,
X_i=f(U_i),
X_0=f(sum_(i=1)^(r-1)U_i).                            (2.6)
```

Every proper subfamily is independent, `sigma^2=2`, and `m=6`.  Direct
enumeration gives

```text
E(Z')^4=12-6/r,                                       (2.7)
```

which is exactly (2.4).  The base third cumulant is `2`, and the normalized
sum has third cumulant `2/sqrt(r)`, checking the `k=3` factor as well.

### 2.2 Arity four

There is one unrestricted four-label moment

```text
theta=E X_0X_1X_2X_3.                                (2.8)
```

Equation (2.2) gives

```text
m'=m/4+9sigma^4/4+(3/2)theta
  =3sigma^4+(m-3sigma^4)/4+(3/2)theta.                (2.9)
```

Cauchy--Schwarz paired as `(X_0X_1)(X_2X_3)` and pairwise independence give

```text
|theta|<=sigma^4.                                     (2.10)
```

The upper recursion is `m'<=m/4+15sigma^4/4`; its fixed point is
`5sigma^4`, proving R-418's constant.  For Rademacher parity
`X_3=X_0X_1X_2`, one has `theta=1` and direct fourth moment `4`.  Reversing
the parity gives `theta=-1` and direct fourth moment `1`.  Both agree with
(2.9) and show that the top term is genuine.

### 2.3 Arity three

For `{b,c}=[3]\{a}`, put

```text
eta_a=E X_a^2X_bX_c.                                  (2.11)
```

Equation (2.2) gives

```text
m'=m/3+2sigma^4+(4/3)sum_a eta_a.                     (2.12)
```

Cauchy--Schwarz and independence of `X_b,X_c` give

```text
|eta_a|<=sqrt(E X_a^4) sqrt(E X_b^2X_c^2)
       =sigma^2 sqrt(m).                              (2.13)
```

Thus

```text
m'<=m/3+2sigma^4+4sigma^2sqrt(m).                     (2.14)
```

For `K=c sigma^4`, forward invariance requires

```text
c>=3+6sqrt(c),                                        (2.15)
```

whose least solution is

```text
c=(3+2sqrt(3))^2=21+12sqrt(3).                        (2.16)
```

For the finite model `X=(f(U),f(V),f(U+V))` with `U,V` uniform in
`Z/3Z` and `f` from (2.6),

```text
sigma^2=2,  m=6,  eta_0=eta_1=eta_2=2.               (2.17)
```

Both direct enumeration and (2.12) give `E(Z')^4=18`.  Fully independent
copies with the same marginal instead give `10`, so pairwise independence
does not determine the fourth law.

The calculations above also verify that the constants in R-418 are uniform
in depth but necessarily depend on `m_0` and `sigma` when independent-copy
Gaussianization is later invoked.

---

## 3. Vector cumulants and fourth-order Wick convergence

For finitely many centered `L4` observables, (1.3) applies to every joint
cumulant of order below `r`.  Covariances are fixed because the normalized
face average is an `L2` isometry.  At `r>=5`, joint third and fourth
cumulants therefore obey

```text
kappa_3(d)=r^(-d/2)kappa_3(0),
kappa_4(d)=r^(-d)kappa_4(0).                           (3.1)
```

The moment--cumulant formula then yields Wick's rule through total degree
four.  No distributional convergence or moments above four are used.  This
verifies R-418 Theorem 3.1 line by line.

The proper-product hypothesis here concerns the block sigma algebras, not
only the selected scalar coordinates.  R-394 supplies exactly that stronger
law in the certified direction, so taking several observables in one face
does not weaken the argument.

---

## 4. Common-word versus independent-role geometry

Put `s=r-1` and let

```text
0!=y in H_1 tensor ... tensor H_s,                    (4.1)
```

where the `H_j` are finite-dimensional real subspaces of centered `L4`.
The algebraic tensor condition ensures that every fourth-moment expansion
uses finitely many `L4` basis variables.

### 4.1 Common-word average

Write

```text
F_d=B_dF_(d-1)
    =r^(-1/2)sum_(a<r)J_(d,a)^(tensor s)F_(d-1).      (4.2)
```

If one assumes that every proper label set of the displayed outer block
algebras is product in each role, then the block variables in (4.2)
satisfy Proposition 1.1 and one obtains

```text
E F_d^4
 =3||y||_2^4+r^(-d)(E y^4-3||y||_2^4).               (4.3)
```

This is the valid proof.  It does not use wordwise independence, which
Stress 1.3 disproves.

### 4.2 Independent-role tensor average

For

```text
G_d=(A_[d]^(tensor s))y,                              (4.4)
```

expand `y` in bases of the `H_j`.  In each role, `G_d^4` uses joint moments
of at most four averaged basis variables.  Section 3 gives their Gaussian
limits, and independence of the role probability spaces lets the limits be
multiplied.  Thus

```text
E G_d^4 -> E Z_y^4,
Z_y=<y,gamma_1 tensor ... tensor gamma_s>.            (4.5)
```

No finite-dimensional CLT beyond fourth moments is being inserted.

### 4.3 Strict Gaussian-chaos gap

Condition on `gamma_1,...,gamma_(s-1)`.  The last Gaussian role makes `Z_y`
conditionally centered Gaussian with variance

```text
V=||y(gamma_1,...,gamma_(s-1),.)||^2.                 (4.6)
```

Consequently

```text
E Z_y^4=3E V^2
         =3||y||_2^4+3 Var(V).                        (4.7)
```

If `Var(V)=0`, then the finite Gaussian polynomial `V` is constant almost
surely and hence identically.  It is homogeneous of positive degree in the
first Gaussian block, so setting that block to zero makes the constant zero.
This forces every contraction of `y` to vanish and hence `y=0`.  Therefore
`Var(V)>0` for nonzero `y`.

For a rank-one unit tensor, the check is especially transparent:

```text
Z_y=product_(j=1)^s gamma_j,
E Z_y^4=3^s,                                          (4.8)
```

whereas the common limit is `3`.

### 4.4 Jensen orientation

Let `P_d` be state-preserving, positive, and unital from the common
probability algebra to the product probability algebra.  Its canonical
extension is contractive on `L4`; bounded truncation gives

```text
|P_dF_d|^4<=P_d(|F_d|^4).                             (4.9)
```

Thus

```text
P_dF_d=G_d  =>  E G_d^4<=E F_d^4.                    (4.10)
```

Equations (4.3), (4.5), and (4.7) contradict (4.10) for every sufficiently
large depth.  The orientation is essential: if `P_dG_d=F_d`, Jensen gives
`E F_d^4<=E G_d^4`, which is consistent with the limiting gap.

For `r=3,4` the top moments can reverse the comparison.  Even with fully
independent face copies and a rank-one unit-variance tensor whose one-role
fourth moment is `M=100`, the depth-one ledgers give

```text
r=3:  E F_1^4=10006/3,      E G_1^4=11236/9,
r=4:  E F_1^4=1000009/4,    E G_1^4=109^3/64.         (4.11)
```

Thus the absence of a universal small-arity theorem is substantive, not a
gap in the proof.

---

## 5. Why finite partitions do not give an exact finite-rank response

A nonzero least-order defect has bounded finite-rectangle witnesses.  Hence,
for a suitable response vector `C_0f`, there is a finite-dimensional tensor
subspace `E_1 tensor ... tensor E_s` such that

```text
y=Proj_(E_1 tensor ... tensor E_s) C_0f !=0.          (5.1)
```

This proves only that a finite-rank projection is nonzero.  It does not
prove

```text
y=C_0f'                                                (5.2)
```

for any `f'`, nor does `L2` approximation control the fourth moments of the
face averages uniformly in depth.

There is a second obstruction: coarse conditional expectation need not
commute with a face embedding or cochannel.  The following proper-face model
makes this exact for every `r>=3`.

Let `E=F_2^2`, let `S(a,b)=(b,a)`, choose independent uniform
`X_1,...,X_(r-1)` in `E`, and put

```text
X_0=S sum_(i=1)^(r-1)X_i.                             (5.3)
```

Every proper family of the `r` blocks is product uniform: if one input is
omitted it is recovered by an invertible affine equation.  Let the coarse
symbol be

```text
c(a,b)=a                                               (5.4)
```

and the fine face observable be `g(a,b)=(-1)^b`.  Then

```text
g(X_0)=(-1)^(sum_(i=1)^(r-1)c(X_i))                   (5.5)
```

is measurable from the coarse symbols outside face zero.  On the other
hand, the two coordinates of the uniform vector `X_0` are independent, so

```text
E(g(X_0)|c(X_0))=0.                                   (5.6)
```

Therefore

```text
E(g(X_0)|c(X_0),...,c(X_(r-1)))
 != E(g(X_0)|c(X_0)).                                 (5.7)
```

This is precisely the failure of the coarse global conditional expectation
to restrict to the coarse face conditional expectation.  Proper-face
products do not repair it because the full `r`-block law is where the top
dependence lives.

An equivariant symbolic factor generated by a finite partition avoids this
specific noncommuting compression: the factor hierarchy has its own marked
graph provenance and face identities.  But the full process factor has an
infinite-dimensional `L2` space, and its exact cochannel response need not
have finite tensor rank.  A one-time finite alphabet does not become a
finite-dimensional invariant factor of a mixing system.

Thus a general response reaches R-418 Corollary 4.2 only under an additional
exact hypothesis, for example that one nonzero response vector itself has
finite tensor rank or that a certified finite-rank subcochannel commutes with
every marked face map.  Neither follows from a finite-rectangle witness.

---

## 6. Independent-copy calculation

For independent copies `Z_d^(1),...,Z_d^(N)`, direct expansion gives

```text
E[N^(-1/2)sum_l Z_d^(l)]^4
 =3sigma^4+(m_d-3sigma^4)/N.                          (6.1)
```

The depth-uniform bounds in R-418 imply

```text
sup_d |m_d-3sigma^4|/N
 <=C(r,m_0,sigma)/N.                                  (6.2)
```

Dependence on `m_0` is unavoidable: at depth zero a variance-one law can
have arbitrarily large fourth moment.  More generally,

```text
kappa_k(N^(-1/2)sum_l Z_d^(l))
 =N^(1-k/2)kappa_k(Z_d),                              (6.3)
```

whenever the `k`-th cumulant exists.  Thus the third cumulant is divided by
`sqrt(N)` and the fourth by `N`.

This Cartesian Gaussianization neither decreases physical arity nor
constructs a positive common-to-product comparison.  It is a moment stress,
not an order-descent mechanism.

---

## 7. Correction ledger and exact surviving statement

The line-by-line audit yields the following status.

| R-418 component | verdict |
|---|---|
| Proposition 1.1 | correct abstractly with proper-block independence in the same recursive direction; unavailable for the physical outer `J` direction |
| Propositions 2.1--2.3 | coefficients and constants correct |
| Theorem 3.1 | correct through total degree four; no stronger CLT implied |
| Theorem 4.1 | correct for an abstract levelwise proper-block recursion; physical outer-word application unsupported |
| Corollary 4.2 | correct conditionally for common-to-product alignment on finite-rank `L4` payloads |
| Section 5 | correct after restoring dependence on `m_0,sigma` and the factor `N^(1-k/2)` |
| finite-partition extension | unavailable without exact range membership and face-compatible compression |

The strongest certified conclusion is therefore:

> At `r>=5`, every abstract hierarchy whose recursively averaged blocks have
> levelwise proper-family product law
> has fourth-order Gaussian common-face averages.  For every nonzero exact
> finite-rank `L4` tensor payload, its independent-role average has a
> strictly larger limiting fourth moment, so no state-preserving positive
> unital map can align the common statistic to the product statistic at all
> sufficiently large depths.

This remains an abstract comparison no-go.  The physical hierarchy does
not currently satisfy its recursively proper outer-block premise.  No
unrestricted multiple-mixing conclusion follows.

## 8. Verification record

The coefficient checks were performed both symbolically from (2.2) and by
exact finite enumeration:

```text
r=3, Z/3 model:        eta_a=2, fourth=18;
r=4, parity +/-:       theta=+/-1, fourth=4 or 1;
r>=5, Z/3 MDS model:   fourth=12-6/r.
```

The Markdown fences and registry/reservation references were checked after
editing.  All examples are abstract proper-face or finite probability
models used to test implications; none is claimed to be a bad off-diagonal
cluster of one fixed mixing transformation.

**Corrected status.**  R-418 is verified under an abstract recursively
proper-block hypothesis.  The earlier claim that R-394 certifies that
hypothesis for the outer word recursion is withdrawn.  The finite-rank
Gaussian/chaos and Jensen no-go survives abstractly; physical provenance
and the response-to-finite-rank reduction remain unavailable.
