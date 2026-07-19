# R-308 — Internal cyclicity, hyperinteger Smith reduction, and the absence of a standard shadow

## 0. Scope and exact outcome

Let `r=s+1>=3` be a least possibly failed order.  Normalize a bad row by
`p_0(m)=0` and represent it in the metric probability-algebra ultrapower of
one fixed mixing automorphism `T` by

```text
H_0=0,H_1,...,H_s in *Z,
|H_i-H_j| is infinite for i!=j.                       (0.1)
```

For a standard event `A`, the role copy is

```text
j_i(A)=tau_(H_i) Delta A,
tau_(-H_i)j_i(A)=Delta A.                             (0.2)
```

Thus all directions lie in the single internal rank-one module `*Z`, not
in an abstract `Z^s` action.  This note tests whether that fact, internal
Bezout/Smith reduction, standard-denominator roots, overspill, R-272
all-noise recovery, or the R-292 internal factor circuit produces a finite
standard coalition identity.

The exact answer is negative for all of these purely arithmetic mechanisms.
There is, however, a useful positive exclusion theorem.

1. Every fixed-standard-size hyperinteger matrix has Smith normal form, and
   every finite hyperinteger row has an internal Bezout gcd.  But a
   coefficient in `*Z` which is bounded by a standard integer is itself
   standard.  Hence every Smith/Bezout relation not already visible with
   fixed standard coefficients has **unlimited active length**.
2. This distinction is sharp even when the internal gcd is the standard
   integer one.  If `N` is infinite, then

   ```text
   H_1=N,        H_2=N^2+1,
   H_2-NH_1=1,                                      (0.3)
   ```

   while the minimum `l1` length of a Bezout certificate for `1` is
   `N+1`.  The corresponding rows are pairwise separated and admit no
   nonzero fixed-standard affine relation.
3. Let `H` be escaping, let `q>=1` be standard, and write

   ```text
   qK=H+n,       n in Z.                              (0.4)
   ```

   On the ultrapower Hilbert space put `V=tau_K`, and let `D` be the
   diagonal standard `L2` copy.  If `E` is any nonzero closed subspace of
   `D cap L2_0`, then `V` cannot preserve `E`.  Quantitatively,

   ```text
   ||(I-P_E)VP_E|| >=1/q.                             (0.5)
   ```

   Thus no rational hyperroot `tau_(H/q)` preserves a nontrivial standard
   response factor, permutes a finite family of standard factors, or yields
   a finite standard phase.  It may preserve the full **ultrapower** of a
   `T`-invariant factor; that is a different, nonseparable object.
4. An internal relation such as (0.3) gives a genuine global-automorphism
   identity

   ```text
   tau_(H_2) tau_(H_1)^(-N)=tau_1.                    (0.6)
   ```

   The exponent `-N` is hyperinteger.  Equation (0.6) is not a finite word
   in the standard action, not a Boolean identity among the two role
   algebras, and not a common translation of the joining.  Applying
   different inverse maps to different roles does not preserve their joint
   law.
5. R-292 gives a same-point standard factor inclusion.  Translating it by
   `H_i` translates **every** factor in the circuit by `H_i`; the external
   coalition translates factor `j` by `H_j`.  Replacing one join by the
   other would require exactly a forbidden standard shadow for
   `H_j-H_i`.
6. All-noise recovery says that a standard zero-entropy response process is
   measurable from every nondegenerate noisy output.  It is covariant under
   standard powers.  It does not make the diagonal response factor
   invariant under a nonstandard root.  The time-one horocycle map, which
   belongs to a flow and hence has every standard root, is the sharp test:
   its zero-entropy binary process is recovered from every BSC, while (0.5)
   still excludes every escaping hyperroot from the diagonal copy.
7. The compatible residues of a hyperinteger form one deterministic point
   of `hat Z`; they are extension/cocycle data, not a measurable phase of
   `x`.  Turning them into a nontrivial observable finite or compact phase
   would create a nonmixing factor and is not supplied by the arithmetic.

The split `Q^s direct_sum Z` parity action of R-284 satisfies all coherent
standard-denominator root identities and retains an exact pure-top defect.
Superlacunary rows force every integer recoding coefficient to escape.  The
two models meet at the same boundary: the full `*Z` action contains
hyperfinite inverse words, but the separable standard tangent sees only
standard/rational finite words.

Accordingly, internal cyclicity produces no standard factor identity beyond
the already known same-index return law.  A successful use of (0.6) would
need a new estimate converting an unlimited hyperword into a bounded
standard word, or a uniform norm-compact response carrier.  Overspill and
qualitative convergence supply neither.

---

## 1. Ultrapower and standard-shadow conventions

Fix a nonprincipal ultrafilter `omega` and write

```text
*Z=Z^N/omega,             H=[h_m].                    (1.1)
```

Let `M^omega` be the metric probability-algebra ultrapower of `(X,mu,T)`.
For `H=[h_m]`, define

```text
tau_H([A_m])=[T^(-h_m)A_m].                           (1.2)
```

Then

```text
tau_(H+K)=tau_H tau_K,       tau_H^(-1)=tau_(-H).     (1.3)
```

Let `Delta M` be the diagonal copy of the standard probability algebra and
let

```text
D=Delta L2(mu) subset L2(M^omega),
D_0=Delta L2_0(mu).                                  (1.4)
```

The adjective **standard** will always mean constant in the ultrapower.
In particular:

* a standard coefficient is an element of the diagonal `Z subset *Z`;
* a standard factor is a subfactor of `Delta M`, not an arbitrary separable
  factor isomorphic to it;
* a finite word contains a standard finite number of standard-action
  compositions;
* an internal hyperfinite word may have unlimited length and need not act
  inside any selected separable tangent algebra.

This distinction is essential.  If `F` is a standard `T`-invariant factor,
then its full ultrapower `F^omega` satisfies

```text
tau_H(F^omega)=F^omega                    (H in *Z),  (1.5)
```

because every component power preserves `F`.  In contrast,
`tau_H(Delta F)` is a moving copy and, for escaping `H`, is not contained in
`Delta F` unless `F` is trivial.

### Lemma 1.1 (limited hyperintegers are standard)

If `C in *Z` and `|C|<=L` for some standard `L`, then `C` is a standard
integer.  Consequently, for a fixed standard number of coefficients,

```text
sum_i |C_i| is limited
   iff every C_i is standard.                          (1.6)
```

#### Proof

Represent `C=[c_m]`.  The finite sets

```text
{m:c_m=k},       -L<=k<=L,
```

partition an `omega`-large set.  Exactly one cell belongs to `omega`, so
`C=k` in the ultrapower.  Apply this to each of the finitely many
coefficients.  QED.

Thus “internally cyclic” does not mean cyclic as an ordinary abstract group:
the ordinary subgroup generated by `1` is `Z`, whereas reaching a
nonstandard `H` requires an internal number of additions.

---

## 2. Internal Bezout and Smith reduction

### Proposition 2.1 (fixed-size internal Smith normal form)

Let `a,b` be standard positive integers and let

```text
M in Mat_(a by b)(*Z).                                (2.1)
```

There are internal unimodular matrices

```text
P in GL_a(*Z),       Q in GL_b(*Z)                    (2.2)
```

such that `PMQ` is diagonal and its nonzero diagonal entries satisfy the
usual divisibility chain.  In particular, for a standard finite row

```text
H=(H_1,...,H_s),                                     (2.3)
```

there is a nonnegative `D in *Z` and coefficients `C_i in *Z` with

```text
D=gcd(H_1,...,H_s),
sum_i C_iH_i=D.                                      (2.4)
```

#### Proof

For each fixed pair of matrix dimensions, the Smith normal form assertion
is a first-order statement in the language of rings: it quantifies only the
finitely many matrix entries, inverse matrices, diagonal entries, and
divisibility witnesses.  It holds in `Z`; elementarity transfers it to
`*Z`.  The row case is the first diagonal entry.  QED.

The matrices in (2.2) are internal.  Their entries need not be limited.
Therefore (2.4) is not a standard finite certificate.

### Proposition 2.2 (standard-shadow dichotomy)

Let `H_1,...,H_s in *Z`, with `s` standard finite.  Suppose

```text
sum_i C_iH_i=n in Z.                                 (2.5)
```

If `sum_i|C_i|` is limited, then (2.5) is a relation with fixed standard
integer coefficients.  If no nonzero fixed-standard relation among
`1,H_1,...,H_s` exists, every nonzero relation (2.5) has unlimited active
length.

#### Proof

Apply Lemma 1.1 to the coefficients.  QED.

Thus neither Smith form nor Bezout supplies a bounded relation by itself.
The only case which can be read in the standard action language is exactly
the case in which the coefficients already have a standard shadow.

### Proposition 2.3 (gcd one with necessarily unlimited cost)

Let `N in *N` be infinite and set

```text
H_1=N,               H_2=N^2+1.                     (2.6)
```

Then `H_1,H_2,H_2-H_1` are infinite,

```text
gcd(H_1,H_2)=1,       H_2-NH_1=1,                   (2.7)
```

and every solution of

```text
aH_1+bH_2=1                                           (2.8)
```

has

```text
|a|+|b|>=N+1.                                        (2.9)
```

Equality is attained by `(a,b)=(-N,1)`.

#### Proof

Reducing (2.8) modulo `N` gives `b=1+kN` for some `k in *Z`.  Substitution
gives

```text
a=-N-k(N^2+1).                                       (2.10)
```

For `k=0`, the length is `N+1`.  For `k>=1`, (2.10) has absolute value at
least `N^2+N+1`; for `k<=-1`, its absolute value is at least
`N^2-N+1`, while `|b|>=N-1`.  Since `N` is infinite, both cases exceed
`N+1`.  This proves (2.9).  QED.

Taking `N=[m!]` gives a concrete ordinary row

```text
p_0(m)=0,       p_1(m)=m!,       p_2(m)=(m!)^2+1,    (2.11)
```

whose pairwise differences escape.  A fixed-standard relation would give a
fixed polynomial identity

```text
c_2(m!)^2+c_1m!+(c_2-n)=0                            (2.12)
```

on infinitely many `m`, and hence all coefficients would vanish.  Thus
(2.7) is an exact standard-gcd relation with no standard coefficient
shadow.

### 2.4 Why Smith coordinate changes do not preserve the joining problem

An internal Smith matrix replaces the directions by stage-dependent
integer combinations.  This is not a finite permutation of the `r` role
coordinates and not a common time translation.  Its columns can:

* repeat a physical graph direction an unlimited number of times;
* cancel separated times;
* move a fixed observable to a stage-dependent orbit translate;
* leave the countable rational tangent algebra generated by the original
  directions.

Proper-product marginal information is stable under selecting a fixed
proper role family and under one common standard shift.  It is not stable
under an arbitrary `GL_s(*Z)` change of the time labels.  Smith normal form
therefore classifies the internal ideal generated by the `H_i`; it does not
classify the joint law of the role algebras.

---

## 3. Escaping hyperpowers have zero diagonal shadow

### Lemma 3.1 (diagonal projection)

Let `H=[h_m]` satisfy `|h_m|->_omega infinity`.  If `T` is mixing, then

```text
P_D tau_H Delta f=Delta(int f dmu)                   (3.1)
```

for every `f in L2(mu)`.  In particular,

```text
P_D tau_H|D_0=0.                                    (3.2)
```

#### Proof

For `g in L2(mu)`,

```text
<tau_H Delta f,Delta g>
 =lim_omega <U^(h_m)f,g>
 =(int f)(int conjugate(g))                          (3.3)
```

by mixing.  This characterizes the diagonal projection.  QED.

This is an ordinary twofold-mixing statement.  It uses no rate and no
higher-order conclusion.

### Theorem 3.2 (quantitative no standard shadow for a hyperroot)

Let `H` be escaping and suppose

```text
qK=H+n,             q>=1 standard, n in Z.           (3.4)
```

Put `V=tau_K`.  For every nonzero closed subspace `E subset D_0`, with
orthogonal projection `P_E`, one has

```text
||(I-P_E)VP_E|| >=1/q.                               (3.5)
```

In particular, `V` cannot map `E` into itself.

#### Proof

Assume `||(I-P_E)VP_E||<=epsilon`.  For a unit vector `f in E`, put

```text
a_k=||(I-P_E)V^k f||.
```

Splitting `V^k f=P_EV^kf+(I-P_E)V^kf` gives

```text
a_(k+1)
 <=||(I-P_E)VP_EV^kf||
   +||(I-P_E)V(I-P_E)V^kf||
 <=epsilon+a_k.                                      (3.6)
```

Since `a_0=0`, `a_q<=qepsilon`.  But

```text
V^q=tau_(H+n),                                       (3.7)
```

up to the harmless sign convention in (1.2).  The standard factor
`tau_n` preserves `D`, and `H+n` is escaping.  Lemma 3.1 makes `V^qf`
orthogonal to all of `D`, hence to `E`.  Therefore `a_q=1`, proving
`epsilon>=1/q`.  QED.

The sign in (3.7) depends only on whether (1.2) uses `T^h` or `T^(-h)`;
the escaping conclusion is unchanged.

### Corollary 3.3 (no finite standard factor orbit)

Under the hypotheses of Theorem 3.2:

1. `tau_K` preserves no nontrivial standard factor `Delta F`.
2. It cannot permute a finite family of nontrivial standard factors.
3. It cannot act as a finite or compact standard phase on a nonzero standard
   response subspace.

#### Proof

For item 1 take `E=L2_0(F)`.  For item 2 take the closed span of the
finitely many centered factor spaces; it is contained in `D_0` and is
`V`-invariant under the proposed permutation.  Item 3 reduces either to a
finite invariant span or, by taking the closed standard compact orbit span,
to a nonzero compact subrepresentation.  Its `q`th iterate would remain in
`D_0`, contradicting (3.2).  Equivalently, a nontrivial compact factor of a
mixing system has nondecaying character coefficients.  QED.

### Corollary 3.4 (no standard-to-standard transport by an escaping power)

If `H` is escaping and `F,G` are standard factors with

```text
tau_H(Delta F) subset Delta G,                        (3.8)
```

then `F` is trivial.

#### Proof

For every centered `f in L2(F)`, the left side of (3.8) lies in `D_0`,
whereas Lemma 3.1 says it is orthogonal to `D_0`.  Hence `f=0`.  QED.

This corollary is the exact obstruction to turning a hyperinteger root or
return word into a standard factor alignment.

---

## 4. Same-index inverse words are not finite coalition identities

At a genuine graph stage, every role has the labelled return

```text
tau_(-H_i)j_i=Delta.                                  (4.1)
```

There are two elementary type restrictions.

### Lemma 4.1 (no common return of two separated roles)

There is no `K in *Z` and standard integers `n_i,n_j` such that

```text
H_i+K=n_i,       H_j+K=n_j                           (4.2)
```

for two distinct roles.

#### Proof

Subtracting gives `H_i-H_j=n_i-n_j`, contradicting (0.1).  QED.

Thus the coordinatewise returns in (4.1) cannot be replaced by one common
automorphism of the full joining.  A common `tau_K` preserves every joint
probability but leaves all pairwise time differences unchanged.  Separate
maps `tau_(-H_i)` align the marginal source labels but do not preserve
intersections involving several roles.

### Proposition 4.2 (what an internal Bezout word actually says)

If

```text
sum_i C_iH_i=n in Z,                                 (4.3)
```

then the exact consequence is the global automorphism identity

```text
product_i tau_(H_i)^(C_i)=tau_n.                     (4.4)
```

When some `C_i` is unlimited, (4.4) is an internal hyperfinite composition.
It implies neither

```text
a Boolean identity among the j_i(A_i),
a common joining isomorphism returning all roles,
nor a finite conditional-expectation identity.       (4.5)
```

#### Proof

Equation (4.4) is (1.3).  Boolean joins and products of role observables do
not carry an action of the coefficient ring `*Z`: one may apply one common
automorphism to the whole Boolean expression, but applying different
automorphisms to its different factors changes its measure.  A finite
coalition expression also contains only a standard finite number of
operations, whereas an unlimited power in (4.4) is not such an expression.
QED.

For (0.3), (4.4) reads

```text
tau_(H_2)tau_(H_1)^(-N)=tau_1.                       (4.6)
```

Even a standard right side therefore does not give a standard left-hand
word.  On an all-orders-mixing Bernoulli system the roles at the times in
(2.11) have product cluster law, while (4.6) and all labelled inverse maps
hold exactly.  This is a genuine one-fixed-`T` sanity check that the
arithmetic identity alone carries no higher correlation.

---

## 5. Overspill and the active-length barrier

### Lemma 5.1 (overspill does not shorten one unlimited certificate)

Let `S subset *N` be the internal set of length bounds for which a fixed
internal relation has a certificate.  If its minimum length `L_*` is
unlimited, then

```text
S={L:L>=L_*}                                         (5.1)
```

contains no standard integer.  Overspill is inapplicable: it deduces an
infinite element from membership of every standard integer, not a standard
element from membership of one infinite integer.

More generally, an internal assertion

```text
there exists a hyperfinite word of length L_*         (5.2)
```

has no standard bounded shadow unless a separate limitedness estimate for
`L_*` is proved.

#### Proof

The first statement is the definition of the minimum.  The second follows
from Lemma 1.1: a limited hyperfinite word has standard finite length.  QED.

### Lemma 5.2 (hyperfinite substitution needs a rate)

Suppose a word uses `L_m` approximate transport steps, each with failure
probability at most `epsilon_m`.  The unconditional estimate is

```text
P(word fails)<=L_m epsilon_m.                         (5.3)
```

Qualitative convergence `epsilon_m->0` and `L_m->infinity` gives no
conclusion.  In nonstandard notation, an infinitesimal `epsilon` times an
unlimited `L` need not be infinitesimal.

#### Proof

The union bound proves (5.3).  The example
`L_m=m`, `epsilon_m=1/m` has product one.  QED.

R-272 gives decoders with error tending to zero for every **standard**
finite replica number sent to infinity.  To beat one fixed unlimited Bezout
length would require a nonstandard number of replicas.  The physical graph
construction proves each finite replica diagram after fixing its standard
size; it does not supply simultaneous proper-face independence or graph
separation for a hyperfinite family.  Even in an ideal Loeb conditional-iid
extension, an infinitesimal decoder error gives only the already known tail
decoder and no exact finite decoder by underspill.

This is the same active-weight condition in R-282: a Laurent or transport
certificate closes only when

```text
(active Bezout length) times (physical error) ->0.    (5.4)
```

No mixing rate or response-decoder rate is available to prove (5.4).

---

## 6. R-292 internal generation remains same-point

Let `B_i` be the standard invariant response factors of R-292.  Its new
factor-circuit theorem is

```text
B_i subset join_(j!=i)B_j.                            (6.1)
```

Inside the diagonal copy this is

```text
Delta B_i subset join_(j!=i)Delta B_j.               (6.2)
```

Translate (6.2) by the role-`i` hyperpower:

```text
tau_(H_i)Delta B_i
 subset join_(j!=i) tau_(H_i)Delta B_j.              (6.3)
```

The external complementary coalition in the off-diagonal row is instead

```text
join_(j!=i) tau_(H_j)Delta B_j.                      (6.4)
```

Equations (6.3) and (6.4) are different.  Replacing each factor in (6.3)
by its counterpart in (6.4) would require transport by

```text
tau_(H_j-H_i)Delta B_j subset Delta B_j              (6.5)
```

after a common recentering.  Since `H_j-H_i` is escaping, Corollary 3.4
makes every factor satisfying (6.5) trivial.

Thus R-292 provides a full internal deterministic circuit, but internal
generation does not make any hyperroot preserve a standard factor and does
not turn the circuit into external one-sample division.  Smith coefficients
do not help: applying an internal coordinate change to (6.3) translates the
factor maps by moving, role-dependent powers and loses the external joining
law.

---

## 7. All-noise recovery and systems with standard roots

Let `F` be the standard zero-entropy response factor supplied by R-272.
Universal posterior-square recovery says that every finite generator of
`F` is recovered from every nondegenerate BSC observation of its complete
standard orbit process.  Equivalently, `F` embeds in the multiplicative
domain of each output-to-source process channel.

This statement has standard-time covariance:

```text
decoder o shift^n =T^n o decoder       (n in Z).      (7.1)
```

It says nothing about

```text
tau_K(Delta F) subset Delta F          (K nonstandard). (7.2)
```

Indeed, (1.5) and (7.2) are opposite statements: all hyperpowers preserve
`F^omega`, while Theorem 3.2 forbids an escaping root from preserving the
diagonal `Delta F`.

### 7.1 The horocycle/root stress

Let `T=h_1` be the time-one map of the horocycle flow.  Standard facts used
here are:

```text
T is mixing and has entropy zero;
h_(1/q)^q=T for every standard q>=1;
a binary Krieger generator exists;
its zero-entropy process is recovered from every nondegenerate BSC. (7.3)
```

Let `H` be escaping, write `H=qK+n`, and let `R_q=h_(1/q)` be the **standard**
root.  For centered `f`,

```text
tau_K Delta f=[f o T^(k_m)]_omega,
Delta(R_q f)=[R_q f,R_q f,...].                      (7.4)
```

These are different roots of different operators.  Mixing gives

```text
<tau_K Delta f,Delta(R_q f)>=0,
||tau_K Delta f-Delta(R_q f)||_2^2=2||f||_2^2.       (7.5)
```

Thus the existence of every standard flow root and exact all-noise recovery
does not give a standard shadow for the hyperinteger root.  The standard
root preserves the standard system; the hyperroot is an escaping moving
copy orthogonal to it.

The same test can be made with any mixing zero-entropy flow having a finite
generator.  No special feature of horocycle spectrum is used in (7.5).

---

## 8. Nested congruence phases and the rational tangent stress

For every `H in *Z` and every standard `q`, there is a unique standard
residue

```text
H=r_q(H) mod q,          0<=r_q(H)<q.                (8.1)
```

The compatible family `(r_q(H))_q` is one point

```text
alpha_H in hat Z.                                    (8.2)
```

It describes the extension cocycle

```text
0->Z->E->span_Q([H_i])->0                            (8.3)
```

of R-284.  It is deterministic arithmetic data attached to the row, not a
random variable on `X`.  If `alpha_H` is an ordinary integer, one may
translate `H` to make it divisible by every standard denominator; if not,
the extension is nonsplit.  Neither case gives a phase factor.

If one actually constructed a measurable phase

```text
theta:X->Z/qZ,       theta(Tx)=theta(x)+1,            (8.4)
```

then `exp(2 pi i theta/q)` would be an eigenfunction.  An inverse-limit
`hat Z` phase gives a compact rotation factor.  Both are impossible for a
mixing transformation unless trivial.  The missing step is construction of
`theta`; the fixed residues (8.1) do not depend on `x` and cannot serve as
it.

The split factorial row

```text
H_j=[(m!)^j],                 1<=j<=s,                (8.5)
```

contains a literal copy of `Q^s direct_sum Z` in `*Z`.  R-284's rational
simplex action has all of the following:

```text
coherent roots for every standard denominator;
a Bernoulli central Z-line;
mixing in every nonzero rational group direction;
proper independence of complete process-lines;
one fixed observable and an exact pure-top parity relation.             (8.6)
```

Thus every identity inside the countable rational tangent action is
compatible with a nonproduct top law.  Hyperinteger Smith coefficients not
in `Q` leave this separable tangent algebra, so invoking them re-enters the
nonstandard-shadow problem rather than strengthening (8.6).

At the opposite arithmetic extreme, the superlacunary rows of R-277 have
no bounded affine or bounded-depth additive recoding.  Every integer
dependence appears only with coefficients escaping every standard bound.
Proposition 2.3 is the two-direction gcd-one version of the same
phenomenon.  Hence neither split roots nor Smith reduction gives a bounded
phase or transport word.

---

## 9. External versus internal coefficient audit

The following four coefficient systems occur in the current proof search.
They are not interchangeable.

1. **Role coefficients.**  A finite correlation has exactly `r` fixed role
   slots.  Permuting roles or taking a proper subfamily is licensed.
2. **Standard time coefficients.**  Fixed integers give finite words in the
   standard `Z`-action and fixed Laurent polynomials.  Mixing applies to
   fixed observables under these words.
3. **Hyperinteger coefficients.**  Smith/Bezout coefficients in `*Z` give
   hyperfinite compositions on the full ultrapower.  They may be unlimited,
   leave every selected separable tangent algebra, and make the observable
   representative depend on the graph stage.
4. **Replica multiplicities.**  Conditional iid identities are proved for
   each standard finite number of replicas, followed by an outer limit.
   A hyperfinite multiplicity is not supplied by those quantifiers.

The identity

```text
sum_i C_iH_i=n                                       (9.1)
```

belongs to item 3.  A finite coalition decoder or Laurent transport
certificate belongs to items 1--2.  Passing from (9.1) to such a decoder is
exactly the bounded-standard-shadow theorem which is absent.  R-272
recovery and R-292 generation affect item 4 and the same-point factor
lattice; they do not bound item 3.

---

## 10. Quantifier and circularity audit

1. Smith normal form is transferred only for fixed standard matrix
   dimensions.  No hyperfinite-dimensional Noetherian assertion is used.
2. A limited hyperinteger coefficient is proved standard before any
   standard action conclusion is drawn.
3. Proposition 2.3 has ordinary representatives (2.11), arbitrary signed
   Bezout coefficients, and pairwise-separated times.
4. Theorem 3.2 uses only twofold mixing and one standard denominator `q`.
   It does not assume a mixing rate or multiple mixing.
5. `F^omega`-invariance is never called invariance of `Delta F`.
6. Coordinatewise returned-source maps are never applied as though they
   were one common joining automorphism.
7. R-292's internal inclusion is translated by one common `H_i` before it
   is compared with the differently translated external coalition.
8. Overspill is not used backwards.  One unlimited certificate does not
   imply a bounded standard certificate.
9. Hyperfinite union bounds are not declared infinitesimal without the
   active-length estimate (5.4).
10. Standard flow roots and hyperinteger roots are kept distinct in (7.4).
11. The `Q^s direct sum Z` parity action and the superlacunary rows are
    arithmetic/tangent stresses, not counterexamples to the conjecture.
12. No fixed nonzero finite or compact phase is assumed.  If one were
    constructed, mixing would exclude it by the standard eigenfunction
    argument.

---

## 11. Registry conclusion

The strongest positive theorem in this route is Theorem 3.2:

```text
qK=H+n with H escaping
   => every nonzero standard centered subspace leaks by at least 1/q
      under tau_K
   => no hyperroot preserves or finitely permutes a nontrivial
      standard response factor.                                      (11.1)
```

The strongest arithmetic no-go is the combination of Propositions
2.2--2.3:

```text
internal Bezout/Smith relation
   => either a pre-existing fixed-standard relation,
      or an unlimited active coefficient length;
gcd=1 does not prevent the second alternative.                         (11.2)
```

R-272 all-noise recovery preserves the full nonstandard response ultrapower
but supplies no diagonal root invariance.  R-292 gives the internal circuit
(6.2), while the external coalition is (6.4).  Same-index inverses return
each role separately, and internal Bezout words compose global
automorphisms hyperfinitely; neither operation supplies one common finite
coalition identity.

The exact unresolved bridge is therefore

```text
one fixed prelimit automorphism + a nonzero bad response
   => a limited standard shadow of one internal relation,
      or a norm-precompact standard response carrier.                 (11.3)
```

Neither internal rank one, Smith form, coherent rational roots, nested
residues, overspill, all-noise recovery, nor internal factor generation
proves (11.3).  Any future reopening must add a quantitative active-length
estimate or a genuinely standard compactness theorem, not another
hyperinteger relation.

**Status:** completed/registered.
