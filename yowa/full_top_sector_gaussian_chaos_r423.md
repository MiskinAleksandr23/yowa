# R-423: the full-top-sector Gaussian/decoupled-chaos fourth-law gap

> **R-435 scope correction.**  This note proves an abstract theorem under
> a recursively proper-block hypothesis: the same `J_(d,a)` blocks used in
> `B_[d],D_[d]` must have product law on every proper family at every level.
> The literal one-`T` hierarchy does not currently satisfy this certified
> premise.  Its proper slabs are oldest/innermost, while its recursive
> `J_(d,a)` are newest/outer faces; even full-space outer orthogonality is
> not known on new layers.  Section 6's application to an actual
> least-order response is therefore withdrawn.  The `L4` density, chaos,
> strictness, and Jensen results remain valid abstractly.

> **R-438 update.**  The physical uniform-average conclusion (0.2) is now
> restored by a different proof.  Before any weak limit, the complete cell
> average is `R_(m_d)...R_(m_1)` for commuting Koopman polynomials.  Applying
> the base proper-product row law to the actual innermost scale, with all
> outer scales fixed, gives the exact scalar fourth recursion.  The slice
> bounds and density argument below then apply to the literal `B_[d],D_[d]`.
> This does not restore proper-productness of arbitrary newest-outer face
> algebras or full-space R-405 orthogonality.

## 0. Scope and conclusion

Fix `r>=5`, put `s=r-1`, and assume the abstract recursively proper-block
hypothesis stated above.  R-418 proved the corresponding fourth-law gap
for a finite-rank tensor payload.  This note removes that restriction.  The
correct domain is the `L4` Hoeffding top sector

```text
T_4={y in L4(mu^s): E(y | x_i, i!=j)=0 for every j<=s}.       (0.1)
```

For every nonzero `y in T_4`, the common-word and independent-word face
averages satisfy

```text
E(B_[d]y)^4 -> 3||y||_2^4,
E(D_[d]y)^4 -> E Z_y^4 > 3||y||_2^4,                         (0.2)
```

where `Z_y` is the decoupled Gaussian chaos canonically associated with
`y`.  Both are ordinary limits as the face depth tends to infinity.  The
proof gives depth-uniform bounds

```text
||B_[d]y||_4 <= 3^(1/4)||y||_4,
||D_[d]y||_4 <= 3^(s/4)||y||_4.                              (0.3)
```

Consequently the exact positive-alignment obstruction in R-418 applies to
every bounded full-top payload in the abstract hierarchy, not merely to a
finite-rank compression.  Attaching that hierarchy to a genuine
least-order response, and constructing a positive comparison, are separate
missing steps.

## 1. Face notation and the scalar fourth identity

Let a probability hierarchy have pullback blocks `J_(d,a)` such that every
proper family of the `r` complete block algebras is product at each
recursive level.  This is an abstract hypothesis stronger than the
physical outer-face ledger.  Write

```text
A_[d]h=r^(-d/2) sum_(w in [r]^d) J_w h.                       (1.1)
```

For `r>=5`, Proposition 2.1 of R-418 gives, for every centered real
`h in L4`,

```text
E(A_[d]h)^4
 =3(Eh^2)^2+r^(-d){Eh^4-3(Eh^2)^2}.                          (1.2)
```

In particular,

```text
||A_[d]h||_4^4
 <=r^(-d)||h||_4^4+3(1-r^(-d))||h||_4^4
 <=3||h||_4^4.                                               (1.3)
```

No rate of mixing occurs in (1.2).  It is an exact identity inside the
already constructed iterated face law.

On `s` independent copies of the hierarchy define

```text
B_[d]y=r^(-d/2) sum_(w in [r]^d)J_w^(tensor s)y,              (1.4)
D_[d]y=(A_[d]^(tensor s))y.                                  (1.5)
```

The first sum uses one common word in every role; the second uses
independent words.

## 2. Uniform `L4` bounds on the full top sector

### Lemma 2.1 (common-word bound)

If `y in T_4`, then

```text
E(B_[d]y)^4
 =3||y||_2^4+r^(-d){||y||_4^4-3||y||_2^4},                   (2.1)
||B_[d]y||_4<=3^(1/4)||y||_4.                                (2.2)
```

#### Proof

The variable `y` is centered.  The assertion is recursive and levelwise,
not a claim that every proper subset of the `r^d` word summands is
independent.  Write

```text
B_[d]y=r^(-1/2)sum_(a<r)J_(d,a)^(tensor s)(B_[d-1]y).       (2.2a)
```

The `r` displayed blocks have the same law.  Every proper collection is
independent in each role by R-394's certified proper-slab clause, and hence
also in the product of the `s` role spaces.  Apply the one-level identity
(1.2) to (2.2a) and iterate.  This gives (2.1); inequality (2.2) is (1.3).
QED.

### Lemma 2.2 (one-role conditional bound)

Let `z in L4(mu times nu)` satisfy

```text
integral z(x,u)dmu(x)=0 for nu-a.e. u.                        (2.3)
```

Apply `A_[d]` only in the `x` variable.  Then

```text
||A_[d]^(x)z||_(L4)<=3^(1/4)||z||_(L4).                      (2.4)
```

#### Proof

For almost every `u`, apply (1.2) to the centered slice `z(.,u)` and use

```text
{integral z(x,u)^2dmu(x)}^2
 <=integral z(x,u)^4dmu(x).                                  (2.5)
```

After integrating in `u`, the right side is at most three times
`||z||_4^4`.  QED.

### Proposition 2.3 (independent-word bound)

For every `y in T_4`,

```text
||D_[d]y||_4<=3^(s/4)||y||_4.                                (2.6)
```

#### Proof

Apply the `s` copies of `A_[d]` one coordinate at a time.  Membership in
the top sector is preserved after each application: integration in an
untouched role commutes with the face sum, and integration in the role
being averaged kills every centered face copy.  Lemma 2.2 therefore
applies at every step.  Multiplying its `s` bounds proves (2.6).  QED.

The constants in (2.2) and (2.6) are independent of the depth and of the
particular hierarchy.

## 3. Density of bounded finite tensors

For `1<=j<=s`, let `E_j` integrate the `j`-th coordinate, leaving all
others fixed, and put

```text
Pi_top=product_(j=1)^s(I-E_j).                               (3.1)
```

The conditional expectations commute and are contractions on `L4`, so
`Pi_top` is bounded on `L4` with norm at most `2^s`.  Its range is exactly
`T_4`.

### Lemma 3.1 (top-tensor density)

For every `y in T_4` there are finite sums

```text
y_n=sum_(k=1)^(N_n) product_(j=1)^s h_(n,k,j)(x_j),           (3.2)
```

where every `h_(n,k,j)` is bounded and centered, such that

```text
||y_n-y||_4 ->0.                                              (3.3)
```

#### Proof

Finite linear combinations of bounded measurable rectangles are dense in
`L4(mu^s)`.  Choose such `q_n` with `q_n->y` in `L4` and set
`y_n=Pi_top q_n`.  Since `Pi_top y=y`, boundedness of `Pi_top` gives
(3.3).  On a rectangle,

```text
Pi_top product_j g_j(x_j)=product_j(g_j-Eg_j),                (3.4)
```

which proves (3.2).  QED.

This argument uses only density of rectangles and therefore applies to an
arbitrary standard probability space, with its completed sigma-algebra.

## 4. The infinite-rank decoupled Gaussian chaos

Put `H_j=L2_0(mu)` and regard `y in T_4` as an element of the Hilbert
tensor product

```text
H_1 tensor_2 ... tensor_2 H_s.                               (4.1)
```

Let `gamma_j` be independent isonormal Gaussian processes over `H_j`.
For a finite tensor sum, define

```text
Z_y=<y,gamma_1 tensor ... tensor gamma_s>.                    (4.2)
```

The identity `E Z_y^2=||y||_2^2` extends (4.2) uniquely in `L2` to every
Hilbert tensor `y`.

### Lemma 4.1 (fourth-moment continuity)

For every Hilbert tensor `y`,

```text
E Z_y^4<=3^s||y||_2^4.                                       (4.3)
```

Consequently `y mapsto Z_y` is continuous from the Hilbert tensor norm to
`L4`.

#### Proof

For a finite-dimensional real Gaussian vector `(g_i)` and Hilbert vectors
`(v_i)`, Wick's formula gives

```text
E||sum_i g_i v_i||^4
 =(sum_i||v_i||^2)^2+2sum_(i,k)<v_i,v_k>^2
 <=3(sum_i||v_i||^2)^2.                                     (4.4)
```

Integrate the independent Gaussian blocks one at a time, using (4.4) in
each block.  This proves (4.3) for finite tensors.  Approximation in the
Hilbert tensor norm then gives both the `L4` extension and (4.3) in
general.  QED.

### Lemma 4.2 (strict non-Gaussian fourth moment)

If `s>=2` and `y!=0`, then

```text
E Z_y^4>3||y||_2^4.                                         (4.5)
```

#### Proof

Condition on the first `s-1` Gaussian blocks.  The last block is linear,
so `Z_y` is conditionally centered Gaussian with conditional variance
`V>=0`.  Hence

```text
E Z_y^4=3EV^2,                 EV=||y||_2^2.                 (4.6)
```

It remains to show `Var(V)>0`.  Flatten `y` in its first role as the
nonzero Hilbert--Schmidt operator

```text
L:H_1 -> H_2 tensor_2 ... tensor_2 H_s.                      (4.7)
```

Conditioning only on `gamma_1` and averaging the other Gaussian blocks
gives

```text
E(V|gamma_1)=||L gamma_1||^2.                                (4.8)
```

Here `L gamma_1` is a well-defined Hilbert-valued Gaussian because `L` is
Hilbert--Schmidt.  The standard quadratic Gaussian calculation yields

```text
Var(||L gamma_1||^2)=2||L^*L||_(HS)^2>0.                     (4.9)
```

Thus `Var(V)>=Var(E(V|gamma_1))>0`.  Strict Jensen in (4.6) proves (4.5).
QED.

## 5. Full-top-sector fourth-law theorem

### Theorem 5.1

For every nonzero `y in T_4`,

```text
E(B_[d]y)^4 ->3||y||_2^4,                                  (5.1)
E(D_[d]y)^4 ->E Z_y^4>3||y||_2^4.                          (5.2)
```

#### Proof

Equation (5.1) follows directly from (2.1).  Choose the finite tensor
approximants `y_n` of Lemma 3.1.  For fixed `n`, Theorem 3.1 of R-418,
applied to the finitely many one-role factors appearing in `y_n`, gives

```text
E(D_[d]y_n)^4 ->E Z_(y_n)^4.                                (5.3)
```

Proposition 2.3 gives, uniformly in `d`,

```text
||D_[d](y-y_n)||_4<=3^(s/4)||y-y_n||_4 ->0.                 (5.4)
```

Lemma 4.1 similarly gives

```text
||Z_y-Z_(y_n)||_4<=3^(s/4)||y-y_n||_2 ->0.                  (5.5)
```

Convergence in `L4` implies convergence of fourth moments; for example,

```text
|Ea^4-Eb^4|
 <=||a-b||_4 (||a||_4+||b||_4)(||a||_4^2+||b||_4^2).        (5.6)
```

First choose `n` using (5.4)--(5.5), and then let `d` tend to infinity in
(5.3).  This proves the equality in (5.2).  Its strict inequality is
Lemma 4.2.  QED.

### Corollary 5.2 (no exact state-preserving positive alignment)

For every nonzero `y in T_4`, at all sufficiently large depths there is no
state-preserving positive unital map `P_d` between the ambient commutative
probability algebras such that

```text
P_d(B_[d]y)=D_[d]y.                                          (5.7)
```

#### Proof

If `P_d` is initially specified only on `L-infinity`, take its canonical
contractive extension to `L4`.  Bounded truncation then extends Jensen's
inequality for the convex function `t mapsto t^4` to every real `F in L4`:

```text
(P_dF)^4<=P_d(F^4),
integral(P_dF)^4<=integral F^4.                              (5.8)
```

Taking `F=B_[d]y` contradicts the eventually strict gap in Theorem 5.1.
QED.

## 6. Base response fact and the physical uniform-average repair

Let `lambda` be a nonproduct `r`-fold joining all of whose proper
marginals are product, and distinguish role zero.  Its cochannel is

```text
C_0f(x_1,...,x_s)=E_lambda(f(X_0)|X_1=x_1,...,X_s=x_s).       (6.1)
```

Because `lambda` is nonproduct, there is a bounded centered real `f` for
which

```text
y=C_0f!=0.                                                    (6.2)
```

Indeed, otherwise the anchor would be independent of the entire remote
coalition, and the remote marginal is already `mu^s`, forcing
`lambda=mu^r`.

For every proper set `S subsetneq [s]`, the marginal of `(X_0,X_S)` is
product.  Therefore

```text
E(y|X_i,i in S)=E(f(X_0)|X_i,i in S)=0.                      (6.3)
```

In particular `y in T_4`, and `||y||_infinity<=||f||_infinity` by
conditional Jensen.  This proves that the base response has exactly the
payload regularity required by Theorem 5.1.  It does **not** prove that
arbitrary literal outer-face blocks satisfy the recursively proper-block
hypothesis of the abstract proof above.

The all-depth cochannel identity still yields only

```text
C_d A_[d]f=B_[d]C_0f.                                       (6.4)
```

Its `J` maps are newest outer faces.  R-151 certifies proper families in
the oldest innermost slab direction instead.  R-438 avoids identifying
these directions: the *uniform sum* in (6.4) unfolds to commuting
finite-scale averages, so the physical versions of (5.1)--(5.2) follow in
the actual nested order.  The remaining missing input is the positive
comparison (5.7); no general theorem about complete outer face algebras
follows.

## 7. Quantifier and boundary audit

* The only arity restriction is `r>=5`; it is used exactly when all terms
  involving at most four face labels lie in a proper family.
* The depth limits are ordinary limits of exact moments.  There is no
  Cesaro, density-one, or subsequence conclusion.
* The `L4` approximation is uniform in depth by (2.2) and (2.6); hence no
  limit exchange is hidden.
* Bounded finite tensors are used only as a dense proof class.  The abstract
  theorem covers every `L4` top-sector payload, and R-438 supplies an
  independent physical proof for the same uniform-word statistics.  Marked
  nonuniform outer-face tests remain outside this repair.
* The strict chaos inequality uses `s>=2`; it does not assume finite
  dimension.
* Corollary 5.2 is conditional on the existence of an exact
  state-preserving positive alignment.  Such an alignment is not inferred
  from the Hilbert response recursion, from pairwise independence, or from
  the graph origin.

**Updated status.**  Full infinite-rank extension completed.  R-438 restores
the theorem for the literal physical uniform common and independent word
statistics without restoring general outer-face productness.  The
positive-comparison construction remains open.
