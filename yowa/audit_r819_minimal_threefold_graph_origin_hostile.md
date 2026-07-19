# Hostile audit of R-819: repaired graph-domain and centered-channel reduction

## 0. Audit verdict

**PASS AFTER VERIFIED PRIMARY REPAIR.**

The central reduction is correct.  A separated triple graph cluster has a
canonical conditional contraction

```text
K:L2(mu^2)->L2(mu),
Kv=E_lambda[v(y,z)|x],                               (0.1)
```

all nonproductness lies in its centered top restriction

```text
K_0:=K|_(H tensor H):H tensor H->H,                 (0.2)
```

and the dense literal graph pullbacks have the exact limiting Gram ledger

```text
same row:                 I,
successively crossed row: K_0^*K_0.                 (0.3)
```

The all-separated selector, spectral domination, polar spectral embedding,
finite-tensor attainment decoder, reroot ledger, synchronized Koopman cycle
and exact equivalence with weakly-mixing cluster productness all survive
hostile checking.

The hostile pass found two genuine hazards in the earlier draft.  The current
primary repairs both explicitly, and the repairs survive the tests below.

### Repair A verified: literal graph pullbacks use bounded/admissible tensors

For fixed `j`, the map

```text
L_j(g tensor h)=U^(a_j)g U^(b_j)h                  (0.4)
```

is not defined as an `L2` map on every algebraic tensor with merely
`g,h in L2`.  A product of two `L2` functions is only guaranteed to be in
`L1`, and restriction of `v in L2(mu^2)` to the singular graph has no
bounded `L2` extension.  The repaired primary accordingly states every use
of `L_j`, asymptotic isometry, and strong graph convergence on

```text
v,w in the bounded finite tensor algebra
(L_infinity intersect L2) odot (L_infinity intersect L2),    (0.5)
```

or in an explicitly admissible class whose graph pullbacks lie in `L2`.
This dense algebra is sufficient to identify and extend `K`, prove the
same-row/crossed limiting forms, and obtain the main equivalence.

The conditional decoder identity itself remains valid for every
`v in L2(mu^2)`.  The repaired strong-convergence statement correctly
requires (0.5), rather than only the words “finite tensor.”

### Repair B verified: spectral nonzero means the top channel

The full conditional operator in (0.1) is always nonzero because `K1=1`,
even for the product joining.  The repaired primary Section 4 therefore
uses

```text
K_0!=0,                                               (0.6)
```

equivalently `K^*|H!=0` or `(KK^*)|H!=0`.  With this centered restriction
the polar-embedding proof is exact.  Without it, the corresponding
full-channel sentence would be false
for `lambda=mu^3`: full `K` is nonzero, but `(KK^*)|H=0` and there is no
positive spectral block on `H`.

These repairs do not weaken the declared open gate, which is
`K|_(H tensor H)=0`.  They prevent the singular graph pullback and the
unavoidable constant channel from being silently used in the
spectral/attainment steps.

After these repairs, the primary bundle passes.  It proves no productness, threefold
mixing, universal cluster weak mixing, PID impossibility, fourfold decay,
or graph-origin counterexample.

---

## 1. Frozen bundle and integrity

The primary hashes are

```text
r819_minimal_threefold_graph_origin_attack.md
  f1a90c66697f5b5e575f9c2b7aa93eb893fec12ed499695411613a07d29ed33b

verify_r819_minimal_threefold_graph_origin_attack.py
  1cbfa8ef7de41e152752cf7d36e3e439240dfe99d73f68bf74bfdbbdb8fd385f

minimal_threefold_graph_origin_attack_r819.sha256
  7f6049b6b91a3daaa9640cc4a6db0899c0ce19cd589244d8330c7d23a0bf4e70
  manifest check: PASS
```

The primary checker independently confirms the six reroot patterns,
noisy-parity kernel, finite cyclic spectral shadow, hard parity endpoint,
and synchronized/crossed shift cycle.  The hostile checker adds an explicit
`L2`-but-not-`L4` domain stress and a centered polar-block test.

---

## 2. Correct domains and contraction

Let

```text
lambda_j=(Id,T^(a_j),T^(b_j))_*mu ->lambda,
|a_j|,|b_j|,|a_j-b_j|->infinity.                   (2.1)
```

Mixing gives all three pair marginals of `lambda` equal to `mu^2`.  In
particular, the `(y,z)` marginal is `mu^2`, so conditional expectation
defines (0.1) on **all** of `L2(mu^2)` and immediately gives

```text
||Kv||_2<=||v||_(L2(mu^2)).                        (2.2)
```

There is no domain issue for `K`.

For the literal graph map, use the dense bounded tensor algebra

```text
mathcal A=L_infinity(mu) odot L_infinity(mu).       (2.3)
```

For `v=sum_r g_r tensor h_r in mathcal A`, define

```text
L_jv=sum_r U^(a_j)g_r U^(b_j)h_r.                  (2.4)
```

This is a bounded, hence `L2`, source function for each fixed `j`.
Graph convergence gives `L_jv weakly ->Kv`.

For bounded simple tensors `v=g tensor h`, `w=g' tensor h'`,

```text
<L_jv,L_jw>
 =int (conjugate(g)g')
       U^(b_j-a_j)(conjugate(h)h')dmu
 ->int conjugate(g)g' dmu int conjugate(h)h'dmu
 =<v,w>.                                           (2.5)
```

Here the two products are bounded `L2` tests, so ordinary mixing applies.
Finite linearity proves asymptotic isometry on `mathcal A`.  Density then
identifies the already defined contraction `K` uniquely and extends every
bounded operator identity proved on `mathcal A`.

### 2.1 Why algebraic `L2` tensors are not enough

On an atomless probability space choose `g in L2\L4`.  For one fixed row
`j_0`, put

```text
h=U^(a_(j_0)-b_(j_0))g.                            (2.6)
```

Then `v=g tensor h` is an algebraic tensor in `L2(mu^2)`, but

```text
L_(j_0)v
 =U^(a_(j_0))g U^(b_(j_0))h
 =(U^(a_(j_0))g)^2,                                (2.7)
```

which is not in `L2` because `g notin L4`.  Thus no fixed-row bounded
operator `L_j:L2(mu^2)->L2(mu)` exists.

A concrete integrability shadow is `g(x)=x^(-1/3)` on `(0,1)`: `g in L2`
because `int_0^1 x^(-2/3)dx<infinity`, while `g notin L4` because
`int_0^1 x^(-4/3)dx=infinity`.

Consequently, the phrase “same-row Gram limit is `I` on `L2(mu^2)`” means
that the limiting sesquilinear form on the dense bounded algebra is the
identity form; it does not mean the individual singular pullbacks extend
to isometries on all `L2`.

---

## 3. Top sector and exact productness criterion

Write `H=L2_0(mu)`.  Pair-product marginals give

```text
K(g tensor 1)=int g,
K(1 tensor h)=int h.                               (3.1)
```

Under

```text
L2(mu^2)
 =C1 direct-sum (H tensor 1) direct-sum (1 tensor H)
    direct-sum (H tensor H),                       (3.2)
```

the first three sectors contain only the fixed product marginals.  For
`f,g,h in H`,

```text
int conjugate(f(x))g(y)h(z)dlambda
 =<f,K_0(g tensor h)>.                             (3.3)
```

Thus

```text
lambda=mu^3  iff  K_0=0.                           (3.4)
```

The reverse implication uses density of bounded rectangular tensors and
the already product strict marginals.  No weak-mixing hypothesis is needed
for (3.4); weak mixing only identifies the residual branch.

On `mathcal A`, the literal identity

```text
L_j((U tensor U)v)=U L_jv                         (3.5)
```

passes to weak limits.  By density,

```text
K(U tensor U)=UK                                   (3.6)
```

on all `L2(mu^2)`.  In particular `K_0` intertwines the centered tensor
action with `U|H`.

---

## 4. Same-row identity versus triangular `K_0^*K_0`

For bounded finite tensors `v,w`, Section 2 gives

```text
lim_j<L_jv,L_jw>=<v,w>.                            (4.1)
```

For fixed `j`, weak convergence in the second row gives

```text
lim_k<L_jv,L_kw>=<L_jv,Kw>.                        (4.2)
```

Sending `j` late and using weak convergence again yields

```text
lim_j lim_k<L_jv,L_kw>=<Kv,Kw>
                         =<v,K^*Kw>.               (4.3)
```

On the top sector this is `K_0^*K_0`.  Therefore the limiting defect is

```text
I-K_0^*K_0>=0.                                     (4.4)
```

There is no reason for (4.4) to be zero.  Positivity only says that the
crossed limiting channel is contractive.

### 4.1 All-separated diagonal selector

Fix a countable dense catalogue of bounded finite tensors.  At stage `j`,
weak convergence lets one choose `k(j)>j` so late that all first `j`
catalogue coefficients are within `1/j` of their fixed-`j` limits.  Since

```text
|a_k|,|b_k|,|a_k-b_k|->infinity,                  (4.5)
```

and `a_j,b_j` are fixed while choosing `k`, the same choice can make

```text
min{|a_k-a_j|,|a_k-b_j|,|b_k-a_j|,|b_k-b_j|}
 >=j.                                               (4.6)
```

Together with late `j`, all four times in the two rows are pairwise
separated.  A standard diagonal subsequence gives

```text
<L_jv,L_(k(j))w> -><Kv,Kw>.                        (4.7)
```

For `v=w` and `K_0v!=0`, the limit retains `||K_0v||^2`.  This is a
four-time graph correlation.  Killing it by “mixing” would assume the
higher-order conclusion being sought.

The selector proves that the crossed `K_0^*K_0` form has literal separated
graph provenance.  It does not identify it with the synchronized same-row
identity form.

---

## 5. Spectral domination and the centered polar embedding

Intertwining and contraction give, for every trigonometric polynomial `p`
and every `v in L2(mu^2)`,

```text
||p(U)Kv||_2
 =||K p(U tensor U)v||_2
 <=||p(U tensor U)v||_2.                           (5.1)
```

This proof extends directly from the bounded dense algebra and does not
require defining `L_jv` for arbitrary `L2` vectors.  Fejer--Riesz and
uniform approximation of nonnegative continuous functions yield

```text
sigma_(Kv)<=sigma_v^(U tensor U).                  (5.2)
```

For `v=g tensor h`, the right side is `sigma_g*sigma_h`.

For the embedding statement, restrict to the centered top channel (0.2).
Its adjoint satisfies

```text
(U tensor U)K_0^*=K_0^*U.                          (5.3)
```

Put

```text
A=K_0K_0^*:H->H.                                   (5.4)
```

Then `A` is a positive contraction commuting with `U|H`.  If `K_0!=0`,
there is `epsilon>0` with

```text
E=1_[epsilon,infinity)(A)!=0.                      (5.5)
```

In the polar decomposition

```text
K_0^*=V A^(1/2),                                   (5.6)
```

the partial isometry `V` is isometric on `E H` and obeys

```text
V U=(U tensor U)V                                  (5.7)
```

there.  Thus the nonzero reducing spectral subsystem `U|EH` embeds in the
tensor-square action.

For a product joining, `K_0=0` and `A=0`; the constant identity `K1=1` is
irrelevant.  This verifies why the centered-channel repair is essential.

Spectral inclusion is only a necessary condition.  It yields a
contradiction under spectral disjointness from the tensor square, but not
for general mixing systems or the Lebesgue-spectrum branch.

---

## 6. Attainment and the exact decoder

For every `v in L2(mu^2)`, conditional variance gives

```text
||v(y,z)-Kv(x)||_(L2(lambda))^2
 =||v||_2^2-||Kv||_2^2.                            (6.1)
```

Hence if a nonzero `v in H tensor H` attains equality,

```text
||Kv||=||v||,
```

then

```text
v(y,z)=Kv(x)                  lambda-a.s.           (6.2)
```

This decoder conclusion needs no boundedness.

To conclude literal strong graph convergence, additionally assume

```text
v in (L_infinity intersect H) odot
     (L_infinity intersect H),                     (6.3)
```

or another admissible fixed class for which `L_jv in L2`.  Then

```text
L_jv weakly ->Kv,
||L_jv||->||v||=||Kv||,                            (6.4)
```

so Hilbert uniform convexity gives `L_jv->Kv` strongly.

The orbit of `Kv(x)` is measurable from the full pair `(y,z)` and, because
the `(x,y)` and `(x,z)` marginals are product, private from either share
alone.  This is the hard full-pair secret conclusion.

Rerooting does not supply fixed reverse decoders.  At the finite graph row,
recovering the original output from the `y` root introduces
`U^(-a_j)Kv`, and the analogous `z` reader introduces `U^(-b_j)Kv`.
These observables move with `j`.  Attainment therefore reaches the
hard-secret/PID frontier; it is not a contradiction.

---

## 7. Reroot and synchronized-cycle audit

Starting with `(0,a_j,b_j)`, cyclic rerooting gives

```text
(0,b_j-a_j,-a_j),
(0,-b_j,a_j-b_j),
(0,a_j,b_j).                                      (7.1)
```

All six coordinate permutations use differences from

```text
{+/-a_j,+/-b_j,+/-(b_j-a_j)},                     (7.2)
```

so separation is preserved.  The limiting law is the corresponding
coordinate permutation of `lambda`, not necessarily the same labelled
joining.  The three conditional kernels are currying descriptions of one
trilinear form, not inverse maps.

The literal Koopman cycle is

```text
A_j=U^(a_j),
B_j=U^(b_j-a_j),
C_j=U^(-b_j).                                      (7.3)
```

Each factor tends weakly to zero on `H`, but

```text
A_jB_jC_j=I                                       (7.4)
```

at the synchronized index.  With successively chosen independent indices,
the total exponent can be forced to escape and the product tends weakly to
zero.  Replacing (7.4) by the crossed product is precisely the forbidden
weak-operator multiplication/limit exchange.

Neither rerooting nor a finite cycle equates the two limits in Section 4.

---

## 8. Firewalls and exact equivalence scope

The iid law

```text
P(X=x,A=a,B=b)=1/8(1+rho xab),       0<rho<1,       (8.1)
```

extended independently over time, is diagonally Bernoulli, has all pair
process marginals product, and is nonproduct.  Its centered top channel is

```text
K_0(A_E tensor B_F)
 =rho^|E|X_E   if E=F,
 =0            otherwise.                          (8.2)
```

Thus `||K_0||=rho<1`, while the joining is weakly mixing and coordinate
symmetric.  This verifies that the limiting soft axioms, spectral
domination and strict positive defect do not imply `K_0=0`.

It is not a graph-origin example: separated Bernoulli graph rows converge
to product by all-order mixing.

For an actual separated graph cluster, (3.4) gives the exact residual gate

```text
weakly mixing cluster + literal graph origin
   => K_0=0.                                         (8.3)
```

For a fixed weakly mixing cluster, (8.3) is equivalent to its productness.
Universally over all such clusters, it is equivalent to the weakly-mixing
residual of threefold mixing.  R-813's separate universal gate asks that
every qualifying cluster be weakly mixing.  Proving both gates makes every
separated triple cluster product and hence proves the threefold step.

This is an exact equivalence/reduction, not a weaker theorem derived from
twofold mixing.  The two remaining cases are

```text
non-weakly-mixing cluster: R-813 universal weak-mixing gate;
weakly-mixing cluster:     R-819 same-sequence K_0 gate.      (8.4)
```

Attained nonzero `K_0` reaches a hard decoder; a strict nonzero `K_0` has no
contradiction beyond the spectral condition.  Both remain possible under
the presently proved identities.

---

## 9. Hostile conclusion

```text
primary manifest/checker;                                     PASS

K:L2(mu^2)->L2(mu) conditional contraction;                   PASS

literal L_j on bounded/admissible finite tensors;             PASS

literal L_j on arbitrary finite L2 tensors;                    NOT CLAIMED
                                  generally false

all nonproductness in K_0;                                    PASS

same-row limiting form I versus crossed K_0^*K_0;             PASS

literal all-separated crossed selector;                       PASS

spectral measure domination;                                  PASS

nonzero full K -> centered spectral embedding;                 NOT CLAIMED
                                  generally false because K1=1

nonzero K_0 -> polar tensor-square subembedding;               PASS

attained L2 vector -> exact conditional decoder;               PASS

bounded finite attained tensor -> strong graph convergence;    PASS

reroot and synchronized cycle ledgers;                         PASS

weakly-mixing graph-cluster productness <=> K_0=0;             PASS

universal threefold residual solved;                           NO

threefold/multiple mixing theorem;                             OPEN

graph-origin counterexample;                                   NONE.
```

After the two verified primary repairs, R-819 is a rigorous and useful
canonical reduction.  Its remaining gate is still the original
same-sequence weakly-mixing threefold problem in operator form.
