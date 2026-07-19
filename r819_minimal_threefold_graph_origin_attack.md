# R-819: minimal threefold graph origin leaves one same-sequence relative-square gate

## 0. Verdict

**EXACT REDUCTION / OPEN.**  Let `T` be an invertible mixing
probability-preserving transformation, let `U f=f o T`, and suppose

```text
lambda_j=(Id,T^(a_j),T^(b_j))_*mu -> lambda,                 (0.1)
|a_j|, |b_j|, |a_j-b_j| -> infinity.                        (0.2)
```

Then every two-coordinate marginal of `lambda` is `mu tensor mu`.  Assume,
as the residual branch left after the R-813 gate, that the diagonal system
`(X^3,lambda,T^3)` is weakly mixing.  This report does **not** prove that
`lambda=mu^3`.

There is, however, a canonical operator which contains exactly all possible
nonproductness.  Put

```text
A=L-infinity(mu) intersect L2(mu),       H=L2_0(mu),
```

and define

```text
K:L2(mu^2) -> L2(mu),
K v(x)=E_lambda[v(y,z)|x].                                  (0.3)
```

For an admissible bounded finite tensor
`v=sum_r g_r tensor h_r in A algebraic-tensor A`, let

```text
L_j v=sum_r U^(a_j)g_r U^(b_j)h_r.                          (0.4)
```

The literal graph origin and ordinary twofold mixing give, for admissible
bounded finite tensors `v,w`, the exact facts

```text
L_j v  -> K v weakly,
<L_j v,L_j w> -> <v,w>_(L2(mu^2)),
K(U tensor U)=U K.                                          (0.5)
```

Consequently `K` is a contraction and kills the one-face centered pieces.
Define its centered top restriction

```text
K_0=K|_(H tensor H):H tensor H ->H.
```

Then

```text
lambda != mu^3  iff  K_0 != 0.                              (0.6)
```

The new exact localization is the following diagonal/triangular ledger:

```text
lim_j <L_j v,L_j w>                         = <v,w>,
lim_j lim_k <L_j v,L_k w>                   = <K v,K w>.
                                                               (0.7)
```

Thus the same-row relative square is the identity on `L2(mu^2)`, whereas
the crossed, successively separated relative square is `K* K`.  Their
defect is

```text
I-K* K >= 0.                                                (0.8)
```

No inverse, composition, rerooting, finite cycle, spectral, self-convolution,
or weak-mixing argument examined here identifies the two sides of (0.7).
Such an identification would be a forbidden exchange of a same-index limit
with a crossed/iterated limit.  A diagonal selector can realize the second
line while making all four graph times pairwise separated, but that raises
the correlation to fourfold arity; ordinary mixing does not make it zero.

There is also a sharp spectral consequence.  For every trigonometric
polynomial `p`,

```text
||p(U)K v||_2^2 <= ||p(U tensor U)v||_2^2,                  (0.9)
sigma_(K v) <= sigma_v^(U tensor U).                        (0.10)
```

For `v=g tensor h`, the measure on the right is
`sigma_g * sigma_h`.  If `K_0` is nonzero, a nonzero spectral part of `U|H`
therefore embeds into `(U tensor U)|(H tensor H)`.  This is a necessary
convolution-type condition, not a contradiction in the Lebesgue-spectrum
branch.

Norm attainment is a genuinely stronger conditional bridge.  If a fixed
nonzero **admissible bounded finite tensor**
`v in (A intersect H) algebraic-tensor (A intersect H)` satisfies

```text
||K v||=||v||,                                               (0.11)
```

then `L_j v -> K v` strongly and

```text
v(y,z)=K v(x)                  lambda-a.s.                   (0.12)
```

This is a literal deterministic full-pair decoder for a private
origin observable.  It reaches the hard-secret/PID frontier of R-487; it
still does not furnish fixed reverse decoders from `x,y` and `x,z`, because
rerooting produces moving observables such as `U^(-a_j)K v`.

The remaining assertion can therefore be stated without auxiliary
language.

### `G_minimal-threefold-same-sequence-relative-square-release`

For every literal sequence (0.1)--(0.2) whose cluster is weakly mixing,

```text
K|_(H tensor H)=0.                                          (0.13)
```

Equivalently, every such weakly mixing cluster is `mu^3`.  This is precisely
the weakly-mixing residual of the threefold Rokhlin problem, not a consequence
of standard twofold mixing proved in this report.  Combined with a proof of
the universal cluster weak-mixing gate isolated in R-813, it would settle the
threefold step.  Neither gate is claimed here.

---

## 1. Canonical conditional kernel and the top sector

Use coordinates `(x,y,z)` on the limiting joining.  For admissible bounded
finite tensors and bounded test functions, graph convergence says

```text
int conjugate(f(x)) v(y,z) d lambda
 =lim_j int conjugate(f(x)) L_j v(x) dmu.                   (1.1)
```

This is exactly the first line of (0.5), with `K` as in (0.3).

### Lemma 1.1 (asymptotic isometry)

For `v,w in A algebraic-tensor A`,

```text
lim_j <L_j v,L_j w>=<v,w>_(L2(mu^2)).                       (1.2)
```

**Proof.**  It is enough to take `v=g tensor h` and
`w=g' tensor h'`.  Invariance gives

```text
<L_j v,L_j w>
 =int U^(a_j)(conjugate(g)g') U^(b_j)(conjugate(h)h') dmu
 =int conjugate(g)g' U^(b_j-a_j)(conjugate(h)h') dmu.       (1.3)
```

Since `|b_j-a_j|->infinity`, mixing sends (1.3) to

```text
int conjugate(g)g' dmu int conjugate(h)h' dmu=<v,w>.        (1.4)
```

Finite bilinearity proves the claim.  Boundedness ensures that the products
to which mixing is applied belong to `L2(mu)`.  `QED`

Weak lower semicontinuity applied to (1.1)--(1.2) yields
`||K v||<=||v||`.  Density extends `K` uniquely to a contraction on
`L2(mu^2)`.

Every pair marginal of `lambda` is product.  For example, (0.2) and mixing
give

```text
(x,y)_*lambda=(x,z)_*lambda=(y,z)_*lambda=mu^2.             (1.5)
```

It follows that

```text
K(g tensor 1)=int g dmu,
K(1 tensor h)=int h dmu.                                   (1.6)
```

Under the orthogonal decomposition

```text
L2(mu^2)=C 1 +(H tensor 1)+(1 tensor H)+(H tensor H),       (1.7)
```

only the last summand can carry a nonconstant output.  The trilinear top
moments are

```text
int conjugate(f(x))g(y)h(z) d lambda
       =<f,K(g tensor h)>,             f,g,h in H.          (1.8)
```

Pair-product marginals and density show that all top moments vanish if and
only if `lambda=mu^3`.  This proves (0.6).

Finally, on `A algebraic-tensor A`,

```text
L_j((U tensor U)v)=U L_jv.                                 (1.9)
```

Taking weak limits gives the exact intertwining relation in (0.5).
Weak mixing of `lambda` is not needed for this lemma; it merely specifies
the residual branch being attacked.

---

## 2. Rerooting preserves separation but not the limiting label

The original exponent row is

```text
(0,a_j,b_j).                                                (2.1)
```

Reroot at the second coordinate and cyclically list `(y,z,x)`.  With
`y=T^(a_j)x`, the row becomes

```text
(0,b_j-a_j,-a_j).                                           (2.2)
```

The next cyclic reroot, listed as `(z,x,y)`, is

```text
(0,-b_j,a_j-b_j),                                           (2.3)
```

and the third returns (2.1).  All six coordinate permutations similarly
use signed differences from

```text
{+/-a_j,+/-b_j,+/-(b_j-a_j)}.                              (2.4)
```

Hence every rerooted row remains pairwise separated.  At finite `j`, its
law is the corresponding coordinate permutation of `lambda_j`; in the
limit it is the same coordinate permutation of `lambda`.  There is no
reason for this permuted joining to equal the originally labelled joining.
Rerooting therefore supplies three curried versions of one trilinear form,
not three fixed inverse decoders.

Writing `K_x,K_y,K_z` for conditional expectation onto the named root, the
exact relation is, with the evident conjugation convention,

```text
<f,K_x(g tensor h)>
 = integral conjugate(f(x))g(y)h(z) d lambda,               (2.5)
```

and the analogous coordinate permutations give `K_y,K_z`.  A nonzero top
moment makes all three currying descriptions nonzero after suitable choices
of test functions.  It does not make them inverses or isometries.

The finite Koopman cycle exposes the same issue even more sharply.  On `H`,
put

```text
A_j=U^(a_j),   B_j=U^(b_j-a_j),   C_j=U^(-b_j).             (2.6)
```

Mixing and (0.2) give

```text
A_j ->0, B_j ->0, C_j ->0 weakly,                           (2.7)
```

but at every same index

```text
A_j B_j C_j=I.                                              (2.8)
```

Weak-operator multiplication is not jointly continuous.  If the three
indices are sent late successively, the combined exponent

```text
a_j+(b_k-a_k)-b_l                                           (2.9)
```

can be forced to escape, and the corresponding product tends weakly to
zero.  Replacing the same index in (2.8) by independent late indices is
exactly the illegal move; no amount of finite cycle bookkeeping repairs it.

---

## 3. Same-row versus crossed relative squares

For fixed `j`, weak convergence `L_k w ->K w` gives

```text
lim_k <L_jv,L_kw>=<L_jv,Kw>.                               (3.1)
```

Sending `j` to infinity then gives

```text
lim_j lim_k <L_jv,L_kw>=<Kv,Kw>.                           (3.2)
```

Together with Lemma 1.1, this proves (0.7).  In operator language, the
same-row Gram limit is `I`, while the triangular crossed Gram limit is
`K* K`.

This is not merely an iterated-limit curiosity.  Fix a countable dense
catalogue in the dense admissible algebraic tensor class.  By the usual
diagonal choice, one may select
`k(j)>j` so late that simultaneously

```text
<L_j v_r,L_(k(j))v_s> -> <K v_r,K v_s>                     (3.3)
```

for the first `j` catalogue pairs, and all signed differences among

```text
a_j,b_j,a_(k(j)),b_(k(j))                                  (3.4)
```

have magnitude at least `j`.  Hence (3.3) is a literal all-separated
four-time graph correlation.  If `K v!=0`, taking `r=s` retains
`||K v||^2>0`.

Ordinary mixing controls correlations of two fixed observables at one
escaping difference.  It does not assert that the four-time correlation
in (3.3) vanishes.  Invoking that vanishing would import a higher-order
mixing statement into the proof of higher-order mixing.

A sufficient new input would be a graph-specific theorem saying that every
such crossed selector kills (3.3) on `H tensor H`.  By (3.2), that statement
is exactly `K_0=0`.  Thus calling it a uniform crossed-row estimate does not
make it weaker than the missing productness gate.

The positive defect (0.8) also does not help by itself.  The same-row
identity says that information exists before the weak limit; `K* K` records
the portion surviving a crossed limit.  Strict contraction is compatible
with a nonzero surviving channel.

---

## 4. Spectral domination and its exact limit

For a trigonometric polynomial `p`, (1.9) gives

```text
p(U)L_jv=L_j p(U tensor U)v.                               (4.1)
```

Lemma 1.1 and weak lower semicontinuity therefore give

```text
||p(U)Kv||^2
 <=liminf_j ||p(U)L_jv||^2
 =||p(U tensor U)v||^2.                                    (4.2)
```

Fejer--Riesz factorization of nonnegative trigonometric polynomials,
followed by uniform approximation of nonnegative continuous functions,
turns (4.2) into the measure domination (0.10).  For a simple tensor,

```text
sigma_(g tensor h)^(U tensor U)=sigma_g * sigma_h.          (4.3)
```

There is also an operator form on the centered top channel.  Since `K_0*`
intertwines `U` with `U tensor U`,

```text
A_0=K_0 K_0*                                               (4.4)
```

is a positive contraction on `H` commuting with `U`.  If `K_0!=0`, choose
`epsilon>0` such that the spectral projection

```text
E=1_[epsilon,infinity)(A_0)                                (4.5)
```

is nonzero.  The polar part of `K_0*` restricts to an isometric intertwiner
from `E H` into `H tensor H`.  Thus a nonzero part of the source spectrum
must occur inside its tensor-square spectrum.

This rules out systems with a suitable spectral disjointness from their
tensor square.  It gives no contradiction for general mixing systems and,
in particular, no contradiction in the broad Lebesgue-spectrum branch.
Self-convolution can retain rather than destroy the channel, just as the
moving spectral atoms in R-809/R-813 survive convolution.

---

## 5. What bounded admissible finite-tensor norm attainment would buy

Let `v` be fixed in
`(A intersect H) algebraic-tensor (A intersect H)` and let `f=K v`.
Because the `(y,z)` marginal is
`mu^2`, the conditional-expectation identity gives

```text
||v(y,z)-f(x)||_(L2(lambda))^2
 =||v||^2-||K v||^2.                                       (5.1)
```

Therefore (0.11) is equivalent to the exact decoder identity (0.12).
Moreover, Lemma 1.1 and weak convergence show

```text
||L_jv||->||v||=||Kv||,       L_jv ->Kv weakly,             (5.2)
```

so Hilbert-space uniform convexity gives `L_jv->Kv` strongly.

Applying diagonal shifts to (0.12) recovers the whole orbit process of
`f(x)` from the pair `(y,z)`.  Since the `(x,y)` and `(x,z)` marginals are
products, that origin process is private from either single share.  Thus
attainment produces a literal equivariant full-pair secret decoder.

It still does not produce a Latin-square contradiction.  When the finite
graph is rerooted at `y`, the output corresponding to `f(x)` becomes the
moving observable `U^(-a_j)f(y)`; rerooting at `z` similarly uses
`U^(-b_j)f(z)`.  These do not converge to fixed reverse readers supplied by
(0.12).  Consequently the equality branch lands on the hard-secret/PID
frontier recorded in R-487 and the physical-reader chronology of R-812,
not on a proved impossibility theorem.

For an arbitrary `L2(mu^2)` vector the conditional identity (5.1) remains
valid, but its pullback to the singular finite graphs is not canonically
defined.  The bounded admissible finite-tensor restriction is therefore
essential for the strong-convergence statement (5.2).  Without such
attainment, the polar
spectral embedding of Section 4 is far weaker: it supplies an isometry only
after restricting and renormalizing a spectral block, not a fixed bounded
admissible finite tensor `v` with the pointwise graph decoder (0.12).

---

## 6. Two exact firewalls

### 6.1 Weakly mixing pairwise-independent nonproduct joining

At each integer time take signs `(X,A,B)` with law

```text
P(X=x,A=a,B=b)=1/8 (1+rho x a b),       0<rho<1,            (6.1)
```

and take these triples iid over time.  The diagonal shift is Bernoulli and
hence mixing.  Every pair of complete coordinate processes is independent,
but

```text
E[X_0 A_0 B_0]=rho,                                        (6.2)
```

so the joining is nonproduct.  Its law is symmetric under coordinate
permutations.

For finite time sets `E,F`, write `A_E=product_(t in E)A_t` and similarly.
The conditional kernel is exactly

```text
K(A_E tensor B_F)
 =rho^|E| X_E,          E=F,
 =0,                    E!=F.                              (6.3)
```

On the centered top sector, `||K||=rho`; `K* K` has eigenvalues
`rho^(2|E|)` on the matched Walsh tensors and zero on the unmatched ones.
Thus weak mixing, all pair-product marginals, coordinate symmetry,
intertwining, spectral domination, and a strict positive contraction defect
coexist with nonproductness.

This is an ambient-joining firewall, **not** a graph-origin counterexample.
For a Bernoulli base transformation every separated finite graph row tends
to product by mixing of all orders.  No claim is made that (6.1) is a
separated graph cluster of some mixing transformation.  Its role is only to
show that the soft limiting axioms do not force `K_0=0`.

### 6.2 Literal weak-operator cycle firewall

The operators (2.6)--(2.8) are already a literal graph-origin firewall:
three unitary powers can each tend weakly to zero while their synchronized
product is identically `I`.  On a bilateral shift this is visible on finite
support vectors with no ergodic-theory input.  Desynchronizing the powers
makes the total shift escape and the product tend weakly to zero.

This firewall does not create a nonproduct graph cluster.  Together with
(6.1), it identifies the missing bridge precisely: one needs a theorem
using the infinite same-sequence graph origin strongly enough to exclude
the noisy-parity-type channel, while never replacing synchronized cycle
indices by crossed indices.

---

## 7. Relation to the full theorem and exact remaining cases

For the three-coordinate step, every cluster of a separated row has product
pair marginals automatically.  Productness of every such cluster is exactly
threefold mixing.

R-813 isolates a first universal gate:

```text
every literal pair-face-product cluster is weakly mixing.   (7.1)
```

R-819 assumes (7.1) for the cluster at hand and isolates the residual gate

```text
weakly mixing + literal separated graph origin
                     => K|_(H tensor H)=0.                  (7.2)
```

The weak-mixing hypothesis removes compact and invariant component secrets,
but Section 6.1 proves that it does not remove an ergodic noisy channel.
The spectral argument removes only spectrally disjoint subbranches.  The
attained-norm argument upgrades a subbranch to a hard secret but does not
close the PID obstruction.  The strict-contraction branch remains entirely
possible under the presently proved identities.

Accordingly, after R-819 the minimal threefold ledger is:

```text
non-weakly-mixing cluster:  universal gate (7.1), open;
weakly-mixing cluster:      same-sequence release (7.2), open;
attained K-channel:         exact hard-secret reduction, PID gate open;
strict K-channel:           no contradiction beyond spectral domination.
                                                               (7.3)
```

Proving both (7.1) and (7.2) would settle the threefold step of the Rokhlin
multiple-mixing problem.  R-819 has reduced (7.2) to one canonical
contraction and one exact diagonal-versus-crossed discontinuity, but it has
not proved either missing statement and has not constructed a counterexample.

---

## 8. Scope ledger

**Proved here**

1. The canonical graph pullbacks converge weakly to the conditional kernel
   `K` and are asymptotically isometric on
   `A algebraic-tensor A`, where `A=L-infinity intersect L2`.
2. All nonproductness lies in `K|_(H tensor H)` and `K` intertwines the
   diagonal Koopman actions.
3. Same-row Gram limits give `I`; triangular crossed-row limits give
   `K* K`, with an all-separated diagonal realization.
4. Every output spectral measure is dominated by the input tensor spectral
   measure; nonzero `K_0` yields a tensor-square spectral subembedding.
5. Bounded admissible finite-tensor norm attainment yields strong graph
   convergence and an exact private full-pair decoder.
6. Reroot/cycle identities preserve separation but do not permit weak-limit
   multiplication.

**Not proved here**

1. `K_0=0`, productness of `lambda`, threefold mixing, or multiple mixing.
2. Universal weak mixing of literal clusters.
3. Norm attainment for any nonzero channel.
4. A fixed reverse decoder, a PID impossibility theorem, or physical
   spatialization of an abstract reader.
5. Fourfold decay for the crossed selector.
6. A graph-origin counterexample.
