# R-869: hostile audit of the R-865 direct triple scalar-return reduction

## 0. Verdict

**REPAIR / CORE REDUCTION ACCEPTED / THE BOXED STRICT GATE IS NOT CORRECTLY
SCOPED.**

The mathematical reduction before the boxed gate survives an independent
hostile audit.  In particular:

1. the Pinsker reduction is performed before the channel and its tensor are
   chosen, and the exact fixed-arity relative-Pinsker theorem applies to
   arbitrary signed pairwise-separated rows;
2. a nonzero top conditional channel exposes one *fixed bounded centered
   simple tensor*, not merely a finite sum or an abstract `L2` vector;
3. one recursive subsequence simultaneously makes every physical packet time
   escape and gives a tail-uniform scalar Gram law;
4. `theta=1` gives exactly the bounded rank-one attained decoder excluded by
   R-823 on the already localized zero-entropy factor;
5. `0<theta<1` gives the stated scalar `P/Q` algebra using only the literal
   two-packet graph vectors and their Gram data; no equality secret, singular
   operator, or process-privacy conclusion from R-860 is imported;
6. the bypass is confined to order three.  It does not supply the
   arbitrary-arity bridge and it proves neither threefold nor all-orders
   mixing.

There is nevertheless a mandatory scope defect in Section 5.1.  Its displayed
gate quantifies over a literal family on “one mixing transformation” but does
not state that `phi,psi` are centered and nonzero, and it omits the zero-
entropy hypothesis already supplied by the Pinsker-first reduction.  Read
literally without centeredness, the gate is false even for a Bernoulli shift.
With centeredness restored, the all-mixing version is at least stronger than
the reduction needs and cannot be called the exact residual without saying
so.

The repaired exact remaining order-three input should be a direct
zero-entropy centered strict-Gram exclusion, for example

### `G_graph-origin-scalar-return-decoherence`

> On an invertible mixing **zero-entropy** system, fixed nonzero
> `phi,psi in L-infinity intersect L2_0`, and one fully separated sequence of
> literal packets
> `xi_j=(U^(a_j)phi)(U^(b_j)psi)/(||phi||_2||psi||_2)`, no parameter
> `0<theta<1` can satisfy both `||xi_j||_2^2->1` and the tail-uniform law
> `<xi_i,xi_k>->theta` for late `i<k`.

The `P/Q` history calculation is an equivalent algebraic certificate of this
no-existence statement, not an independently available physical independence
principle.  R-865 proves the normal form but does not prove the repaired
chronology theorem.  Thus the core reduction is accepted after this wording
repair, but neither the frozen gate nor Rokhlin's problem is closed.

---

## 1. Frozen provenance and audit boundary

The primary manifest
`direct_triple_scalar_return_reduction_r865.sha256` has SHA-256

```text
a24689874f0b49ecd1896590ac35f2c883f2b5335ebb3e87f3183af7daf8cabb.
```

It freezes

```text
b636ef7b1d3712ee2a6f2b82eab45c5ec540960ca2e4e594642736488ac7dbc4
  r865_direct_triple_scalar_return_reduction.md

c2996e1f855d0073e696037195bdcb785faa97d65e6d42957721604be040f7c2
  verify_r865_direct_triple_scalar_return_reduction.py
```

and pins the audited R-819 and R-823 inputs, the hostile R-864 audit of the
R-860 scalar core, and the theorem-wide R-850 ledger.  The primary manifest
and checker pass mechanically, but their phrase checks do not detect the
missing hypotheses in the boxed gate.  This audit does not edit either primary
file.

The independent checker below uses different rational parameters and an
independent finite noisy-parity channel.  It is only a deterministic audit of
the algebraic and scope claims; it does not purport to verify the imported
ergodic theorems or the open chronology gate by finite computation.

---

## 2. Pinsker-first localization is correctly typed and noncircular

Suppose a mixing transformation fails threefold mixing.  After centering,
choosing a phase, and passing to a subsequence, there are bounded fixed
`f_0,f_1,f_2` and a signed separated row `0,a_j,b_j` with a nonvanishing
triple coefficient.  Put `Pi=Pi(T)` and `g_i=E(f_i|Pi)`.

The exact imported theorem is, for fixed bounded readers and arbitrary signed
pairwise-separated integer rows,

```text
||E(product_i U^(n_(i,j)) f_i | Pi)
    -product_i U^(n_(i,j)) E(f_i|Pi)||_2 ->0.             (2.1)
```

This is stated with the same quantifiers in R-597, Theorem A, and R-624,
Theorem 2.1; R-297, Proposition 10.1 independently checks the signed-row
ordering argument.  It has no ambient finite-entropy assumption and is the
standard multiple-mixing theorem for the relatively-K extension over the
completed Pinsker factor.  It is therefore not the target assertion for the
original system.

Integrating (2.1) retains the bad coefficient on the `g_i`.  Hence the
Pinsker-factor graph row has a nonproduct cluster.  This factor is mixing,
because mixing passes to factors, and has zero entropy by definition.  Its
pair marginals are product by ordinary twofold mixing.  Only now does R-865
define the conditional channel and select `phi,psi`.  Thus no ambient tensor
is silently projected after selection, and the use of zero entropy in the
rank-one branch is licensed.

The retained nonzero centered coefficient also shows that the localized
factor is nontrivial.  Standardness and invertibility pass to the completed
factor in the form required by the imported results.

---

## 3. The channel really yields one bounded centered simple tensor

Let

```text
K v = E_lambda[v(y,z)|x],       H=L2_0(mu).                (3.1)
```

Because all pair marginals of `lambda` are products,

```text
K 1=1,
K(phi tensor 1)=0,
K(1 tensor psi)=0             for phi,psi in H.           (3.2)
```

The orthogonal decomposition

```text
L2(mu^2)=C 1 direct-sum (H tensor 1) direct-sum
          (1 tensor H) direct-sum (H tensor H)             (3.3)
```

then shows

```text
lambda=mu^3  iff  K|_(H tensor H)=0.                       (3.4)
```

Indeed, if the top restriction vanishes, (3.2)--(3.3) make every bounded
rectangle integral equal its product value; the monotone-class theorem then
gives productness.  The reverse implication is immediate.

Put `B=L-infinity intersect H`.  `B` is dense in `H`, so the algebraic span
of the simple tensors `phi tensor psi`, `phi,psi in B`, is dense in
`H tensor H`.  If `K` killed every such simple tensor, continuity would kill
the whole top space.  Therefore nonproductness supplies a single pair

```text
phi,psi in B,       v=phi tensor psi,       Kv!=0.         (3.5)
```

This step does not merely produce a nonzero finite linear combination: if
the image of a finite sum is nonzero, at least one of its simple summands has
nonzero image.  Both factors in (3.5) are nonzero, so normalization by
`||v||_2=||phi||_2||psi||_2` is legal.  Conditional expectation preserves
boundedness here, `Kv` is centered by the remote pair-product marginal, and
contraction gives

```text
0<theta=||Kv||_2^2/||v||_2^2<=1.                          (3.6)
```

This is direct graph-admissible exposure, not an invocation of the abstract
attainment-to-finite-tensor compiler gate.

---

## 4. The one-subsequence tail-uniform Gram argument is legal

Define the literal bounded vectors

```text
xi_j=(U^(a_j)phi)(U^(b_j)psi)/||v||_2,
eta=Kv/||v||_2.                                           (4.1)
```

Graph convergence gives `xi_j -> eta` weakly.  Ordinary twofold mixing,
applied after translating one of the two factors, gives

```text
||xi_j||_2^2 ->1.                                         (4.2)
```

For each fixed `i`, weak convergence gives

```text
ell_i=lim_k <xi_i,xi_k>=<xi_i,eta>,
ell_i ->||eta||_2^2=theta.                                (4.3)
```

At recursive stage `n`, only finitely many old scalar coefficients and old
physical times need control.  Taking the next original row sufficiently late
simultaneously ensures

```text
| ||xi_(k_n)||^2-1 |<delta_n,
|ell_(k_n)-theta|<delta_n,
|<xi_(k_t),xi_(k_n)>-ell_(k_t)|<delta_n  for t<n,         (4.4)
```

and separates each new `a_(k_n),b_(k_n)` from the finite old list and from
each other.  The latter is possible precisely because `|a_j|`, `|b_j|`, and
`|a_j-b_j|` all diverge.  Hence on this one selector

```text
|<xi_(k_t),xi_(k_n)>-theta|<delta_t+delta_n.              (4.5)
```

Taking both indices beyond one tail makes (4.5) uniform.  Growing blocks are
legal by first fixing their finite size and required entry tolerance and then
placing them sufficiently far along this selector.  No uniform mixing rate,
no new selector for each word, and no exchange of the same-row limit (4.2)
with the crossed limit (4.5) occurs.

---

## 5. The `theta=1` branch matches R-823 exactly

Under the cluster law, `Kv(x)` is the conditional expectation of `v(y,z)`.
Since the `(y,z)` marginal is `mu^2`, conditional Pythagoras gives

```text
||v(y,z)-Kv(x)||_(L2(lambda))^2
  =||v||_2^2-||Kv||_2^2.                                  (5.1)
```

If `theta=1`, the right side is zero, so

```text
v(y,z)=Kv(x)                         lambda-a.s.           (5.2)
```

Moreover `L_jv ->Kv` weakly and `||L_jv||_2 ->||v||_2=||Kv||_2`.
The Hilbert-space weak-plus-norm criterion therefore gives

```text
L_jv ->Kv strongly in L2(mu).                             (5.3)
```

Here `v=phi tensor psi` is one fixed bounded centered nonzero rank-one
tensor and `f=Kv` is fixed, bounded, centered and nonzero.  Equations
(5.2)--(5.3), the same separated graph row, mixing, and the Pinsker-supplied
zero entropy are exactly the hypotheses of R-823, Theorem 4.2.  No cluster
ergodicity or weak mixing is missing.  Thus this edge is genuinely closed.

R-819 is useful provenance for the canonical graph/channel ledger, but the
rank-one contradiction does not smuggle in any stronger R-819 attainment
claim: R-865 proves its own strong convergence when `theta=1`.

---

## 6. The strict scalar tree is exact; the boxed gate needs repair

For `0<theta<1`, set

```text
P_j=|xi_j><xi_j|/||xi_j||^2,       Q_j=I-P_j.             (6.1)
```

On a sufficiently late finite block, exact rank-one multiplication followed
by the tail-Gram limit gives, for a word with `p` letters `P` and `q` letters
`Q`,

```text
W_epsilon ->theta^(p+1)(1-theta)^q.                       (6.2)
```

Distributivity is used before any limit, so

```text
sum_epsilon W_epsilon=<xi_0,xi_m> ->theta,                (6.3)
sum_epsilon |W_epsilon|^2
 ->theta^2[theta^2+(1-theta)^2]^(m-1) ->0.                (6.4)
```

The order of limits is legitimate: for each finite (possibly later growing)
block choose an entry error small enough for all its finitely many rational
projection expressions, then move the block down the one tail-uniform
selector.  Since the ideal Gram has least eigenvalue `1-theta`, the same
diagonal placement with entry error `o(1/N)` licenses the old-span formula

```text
d_N=N theta^2/[1+(N-1)theta] ->theta,
1-d_N ->1-theta.                                          (6.5)
```

All inputs to (6.1)--(6.5) were constructed directly in R-865 from the
nonzero channel.  Unlike R-860, R-865 has not assumed an attained equality
kernel in the strict branch and has not constructed a singular-coordinate
operator, an equality secret, constant section laws, or full-process
privacy.  None of those assertions is used in the scalar calculations.

The cyclic change of variables

```text
(a'_j,b'_j)=(b_j-a_j,-a_j)                               (6.6)
```

merely identifies R-860's two packet times with `a_j,b_j`; it transports
chronology and algebraic syntax only.  The R-864 audit validates that scalar
syntax but also leaves the same coherence release open.  Thus R-865 correctly
avoids importing equality/privacy hypotheses.  That fact does not cure the
missing centeredness and zero-entropy scope in its own boxed gate.

The finite noisy-parity shadow in the independent checker is useful here:
for strict noise it has all pair marginals product and `0<theta<1`, but no
deterministic equality secret.  The scalar channel parameter still exists.
This separates the valid channel/Gram algebra from the stronger equality
package that must not be imported.

### 6.1 Centeredness is mandatory: a literal Bernoulli firewall

Let `T` be the two-symbol Bernoulli shift, write `X_n in {-1,1}` for its iid
coordinates, and take

```text
phi=psi=1+X_0,
a_j=2^(2j),                 b_j=2^(2j+1).                 (6.7)
```

All packet times are distinct and their mutual distances tend to infinity.
The functions are fixed, bounded and nonzero, but not centered.  Since
`||phi||_2=||psi||_2=sqrt(2)`, the literal normalized packets are

```text
xi_j=(1+X_(a_j))(1+X_(b_j))/2.                            (6.8)
```

Independence of distinct Bernoulli coordinates gives exactly

```text
||xi_j||_2^2=1,
<xi_i,xi_j>=1/4                    for every i!=j.         (6.9)
```

Thus the literal Section 5.1 quantifiers admit `theta=1/4` even in a system
mixing of all orders.  Its proposed cross-history decoherence conclusion is
then false by the primary's own exact identities.  This is a counterexample
to the gate *as worded*, not to the centered reduction constructed in
Sections 1--4.

The phrase “family above” would be enough only if the boxed statement were
explicitly declared to inherit all of (2.1)--(2.3).  Because the report calls
the gate an exact reusable theorem, the safe repair is to repeat

```text
phi,psi in L-infinity intersect L2_0,       phi,psi!=0.    (6.10)
```

### 6.2 Zero entropy is the exact residual scope

The reduction enters the strict branch only after replacement by the Pinsker
factor, so its base is not merely mixing but mixing with `h(T)=0`.  A theorem
for every mixing base would be a stronger sufficient statement.  R-865 may
choose to conjecture that stronger form, but then it must label it
“stronger sufficient gate”; it is not the minimal exact residual frozen by
the reduction.

The clean exact gate is therefore:

> Let `T` be invertible, mixing and zero entropy, let fixed
> `0!=phi,psi in L-infinity intersect L2_0`, and let the two packet times of
> every selected row be tail-fully-separated from all packet times in every
> other selected row.  With
> `xi_j=(U^(a_j)phi)(U^(b_j)psi)/(||phi||_2||psi||_2)`, there is no
> `theta in (0,1)` for which the norms tend to one and
> `sup_(N<=i<k)|<xi_i,xi_k>-theta|->0` as `N->infinity`.

This direct no-strict-Gram statement says exactly what the preceding
reduction needs and nothing about artificial histories beyond what their
Gram already determines.

### 6.3 The `P/Q` “decoherence” is not a separate independence law

For every finite block, before limits,

```text
sum_(epsilon!=zeta) Re(conjugate(W_epsilon)W_zeta)
 =|sum_epsilon W_epsilon|^2-sum_epsilon|W_epsilon|^2.     (6.11)
```

Under the strict ideal Gram, (6.3)--(6.4) force the right side to tend to
`theta^2`, not zero.  Hence a chronology theorem making (6.11) vanish is
precisely a proof that the assumed strict literal Gram family cannot exist.
The `P_j` are global Hilbert projections, not physical events or conditional
expectations, so ordinary mixing does not give independence of the histories.

This is not a defect in the scalar algebra.  It is a necessary clarification
of what the open lemma must prove: direct graph-origin strict-Gram exclusion,
using same-one-`T` chronology and zero entropy.  Describing (6.11) as though it
were an additional probabilistic decorrelation conclusion obscures that the
desired contradiction is already algebraically equivalent to excluding the
input family.

---

## 7. Exact order-three versus all-arities scope

For a triple cluster there are exactly two remote roles.  A simple top tensor
has the literal pullback

```text
(U^(a_j)phi)(U^(b_j)psi),                                 (7.1)
```

which is the two-packet chronology used throughout Sections 4--6.  This is
why R-813 and compiler gates C1--C4 may be bypassed *conditionally for order
three*: the bad cluster itself supplies the channel, one simple tensor, and
the exhaustive scalar split.

At failed order `r>3`, a pure top simple tensor has `r-1` remote factors and
therefore `r-1` packets.  Grouping them into two objects changes the base to
a Cartesian product and does not preserve the literal single-transformation
three-reroot chronology.  No proved theorem in the frozen chain says that
threefold mixing implies mixing of every finite order.  Hence R-865 does not
bypass C5 or another arbitrary-arity terminal.

The exact audited ledger is

```text
Pinsker-first localization of a triple defect;                 PASS
nonproduct channel iff nonzero top restriction;                PASS
one fixed bounded centered simple tensor with Kv!=0;           PASS
one fully separated tail-uniform Gram selector;                PASS
theta=1 contradiction via R-823;                               PASS
strict scalar P/Q and old-span algebra;                         PASS
strict algebra independent of R-860 equality/privacy;          PASS

boxed gate retains phi,psi centered and nonzero;                REPAIR
boxed gate states zero-entropy exact scope, or says stronger;    REPAIR
P/Q decoherence identified as strict-Gram exclusion;            REPAIR

zero-entropy centered same-one-T strict-Gram exclusion;         OPEN
threefold mixing from current inputs;                           OPEN
arbitrary-arity bridge C5;                                     OPEN
universal multiple mixing;                                     OPEN
same-one-T graph counterexample;                                NONE.
```

Thus the sharp status is: after the three scope repairs above, R-865 correctly
reduces the remaining order-three problem to one zero-entropy, centered,
same-one-`T` strict-Gram exclusion.  The passage from order three to every
finite arity remains a separate open step.
