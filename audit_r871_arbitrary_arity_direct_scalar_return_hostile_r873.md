# R-873 hostile audit of R-871: arbitrary-arity direct scalar reduction

## 0. Verdict

**REPAIR — CORE REDUCTION ACCEPTED; TWO MISSING-ROLE CHANNEL SENTENCES ARE
FALSE ON CONSTANTS AND MUST SAY “CENTERED/FULL-TOP RESPONSE CHANNEL.”**

All substantive arrows in R-871 survive independent reconstruction:

1. the relative-Pinsker localization has the required fixed-arity, signed,
   fixed-reader quantifiers and is performed before `K` and `v` are chosen;
2. least-order minimality makes every proper cluster marginal product and
   supplies exactly the `s=r-1` mixing needed for the same-row norm;
3. nonproductness is equivalent to a nonzero full-top restriction of
   `K:L2(mu^s)->L2(mu)`, and one fixed bounded centered simple tensor has
   nonzero image;
4. the crossed tail Gram is selected from weak convergence and uses no
   `2s`-fold mixing;
5. the `theta=1` conditional-modulus proof and the `s`-input Haar-coset
   extension are correct, including the common-stabilizer step;
6. the strict three-row Schur residual, longer `P/Q` tree and old-span
   formulas are correct;
7. proper faces do not produce a legal fixed-observable descent to R-870,
   and the noisy `s`-parity firewall has the stated proper marginals and
   strict full-top response.

There is one exact wording defect, appearing in R-871 Sections 0 and 7:

```text
“every channel using fewer than all s remote roles/signs is zero.”       (0.1)
```

The conditional Markov channel is never the zero operator: it sends `1` to
`1`.  Productness of the root with a proper remote face proves instead

```text
K_A g=integral g dmu^A,
K_A|_(L2_0(mu^A))=0,                                      (0.2)
```

and, in particular, it kills every nonempty centered Hoeffding sector and
every centered simple product on that face.  Equation (6.1) of the primary
already states (0.2) correctly, and every tensor used in the reduction is
centered.  Thus the defect does not affect the no-descent conclusion or any
formula; it is nevertheless a mandatory repair because (0.1), read
literally, is false.

The safe replacements are

```text
every centered/full-top response channel using fewer than all s roles is
zero;

every proper-face conditional channel is expectation onto constants.   (0.3)
```

After this wording repair the verdict is PASS.  The strict multi-packet gate
remains open, and R-871 still proves neither the induction step nor universal
multiple mixing.

---

## 1. Frozen provenance and audit boundary

The primary manifest
`arbitrary_arity_direct_scalar_return_reduction_r871.sha256` freezes the
report, checker, hostile R-869 audit of the triple reduction, and audited
R-823 bundle.  Through R-869 it also pins R-597/R-624's fixed-arity relative
Pinsker theorem and its signed-row audit.  All declared hashes and the
primary checker pass.

The independent checker accompanying this audit uses different rational
parameters, independently enumerates the noisy parity laws, tests the
constant-channel counterexample to (0.1), checks finite Haar coset
stabilizers, and reconstructs the scalar Schur/tree algebra.  Finite tests
do not prove the imported ergodic theorems or the open graph gate.

---

## 2. Least-order and Pinsker quantifiers are legal

Let `r=s+1` be the least failed order.  The imported relative-K theorem over
the completed Pinsker algebra says, for every **fixed** finite arity, fixed
bounded readers, and arbitrary signed arrays whose pairwise differences
escape, that the product conditional expectation is asymptotically the
product of the individual Pinsker projections.  It has no ambient finite-
entropy hypothesis.

Integrating at arity `r` preserves the bad coefficient.  Only then does
R-871 replace the system by its Pinsker-factor image, form the cluster,
define `K`, and select `v`.  The factor is mixing, zero entropy, still fails
at order `r`, and inherits every lower mixing order because mixing of a fixed
order passes to factors.  Thus no observable is selected on the ambient
system and projected afterward.

For any proper coordinate set of the `r`-cluster, its size is at most
`s=r-1`; the corresponding signed subrow remains pairwise separated.
Lower-order mixing therefore makes that marginal product.  This includes
the remote `s`-tuple and every marginal containing the root and at most
`s-1` remote roles.  No temporal ordering assumption is hidden: common
translation and a finite order-type subsequence are licensed by the signed
theorem.

---

## 3. Full-top channel and bounded simple exposure

The remote Hoeffding decomposition is

```text
L2(mu^s)=direct_sum_(A subset [s]) H_A.                       (3.1)
```

For a nonempty proper `A`, root-plus-`A` productness gives

```text
K H_A=0.                                                      (3.2)
```

Constants map to constants.  Hence if the full-top restriction
`K|H_[s]` also vanished, `K` would equal expectation on every algebraic
rectangle.  Density (or a rectangle monotone class) would make the entire
joining product.  Conversely a product joining kills the full top.  Thus

```text
lambda nonproduct iff K_top!=0.                               (3.3)
```

Bounded centered functions are dense in `H=L2_0(mu)`, and their algebraic
simple tensors are dense in `H^(tensor s)`.  If all simple tensors had zero
image, their finite span and then its closure would have zero image.
Therefore one fixed

```text
v=phi_1 tensor ... tensor phi_s,
0!=phi_a in L_infinity intersect L2_0,
Kv!=0                                                        (3.4)
```

exists.  This does not use a moving approximation or a grouping of roles.
The remote product marginal makes `K` contractive, `Kv` bounded, and
`integral Kv=integral v=0`.

---

## 4. Same-row norm and crossed Gram use different legal inputs

For the literal packet

```text
L_jv=product_(a=1)^s U^(n_(a,j))phi_a,                        (4.1)
```

the squared norm is a correlation of exactly the `s` fixed functions
`|phi_a|^2`.  Known `s`-fold mixing and within-row separation give

```text
||L_jv||_2^2 ->product_a||phi_a||_2^2.                        (4.2)
```

No `2s` functions occur in this step.

Graph-cluster convergence gives `xi_j->eta=Kv/||v||` weakly.  For a fixed
old `i`,

```text
lim_k<xi_i,xi_k>=<xi_i,eta>,
<xi_i,eta> ->||eta||^2=theta.                                (4.3)
```

Recursive diagonal selection controls the finitely many old coefficients
at each step.  At that same step, every new packet time can avoid the finite
old list because every signed packet time escapes zero; new within-row
differences escape by hypothesis.  This yields one tail-uniform fully
separated subsequence.

Although a crossed inner product expands into `2s` moving factors, (4.3)
comes from weak convergence, not an assertion that those `2s` factors mix.
The primary explicitly preserves this distinction.

---

## 5. The arbitrary-arity norm-one exclusion is sound

If `theta=1`, conditional Pythagoras gives

```text
f(x_0)=product_a phi_a(x_a),       f=Kv,          lambda-a.s. (5.1)
```

and weak convergence plus convergence of norms gives strong graph
convergence.  The remaining issue is whether R-823's two-input rank-one
argument really extends to `s` inputs.  It does.

For each `i`, condition `|f|^2=product_a|phi_a|^2` on all remote roles except
`i`.  Root/proper-face productness and remote productness give

```text
||f||_2^2=||phi_i||_2^2 product_(a!=i)|phi_a(x_a)|^2.          (5.2)
```

The constant is positive.  Under a product measure, a product of finitely
many nonnegative one-coordinate functions which is a positive constant has
each factor constant.  Varying `i` shows

```text
|phi_a|=c_a>0,                 |f|=product_a c_a.                (5.3)
```

Let `A_a` be the normalized phase orbit processes on
`mathbb K=(S^1)^Z`, let `C=product_aA_a` on the product remote space, and
let `F` be the normalized root process.  Countably many translates of (5.1)
give `law(C)=law(F)` and the corresponding joint-law identities with every
proper remote subcollection.

For each `i`, put `B_i=product_(a!=i)A_a`.  Remote productness gives
`A_i independent B_i`; the root-plus-role-`i` and root-plus-complement
product marginals give

```text
C independent A_i,                 C independent B_i.          (5.4)
```

R-823 Lemma 4.1 applied to `C=A_iB_i` gives Haar coset laws for a closed
subgroup `L_i`.  Crucially, the Haar law of `C` on a coset of `L_i` has
translation stabilizer **exactly** `L_i`.  Since `law(C)` is the same for
every split,

```text
L_i=Stab(law(C))=L                                             (5.5)
```

for every `i`.  This is not an unjustified choice of a common subgroup.

The shift preserves `L` and every stationary coset.  Each coset system is a
mixing zero-entropy factor of `T`; the difference of two independent copies
gives `(L,Haar,shift)` as a mixing zero-entropy compact abelian factor.  The
R-487/R-823 compact-group entropy theorem forces `L` trivial.  A stationary
Dirac phase process is constant, contradicting the centering and nonzero
choice of every `phi_i`.  The `theta=1` edge is therefore closed for every
finite `s>=2`.

---

## 6. Strict scalar algebra passes

For `0<theta<1`, let `G_j=||xi_j||^2`, `C_(i,j)=<xi_i,xi_j>` and let `P_j`
be the rank-one range projection.  With the convention conjugate-linear in
the first argument,

```text
<xi_i,(I-P_j)xi_k>
 =C_(i,k)-C_(i,j)C_(j,k)/G_j
 ->theta(1-theta)>0.                                          (6.1)
```

There is no missing conjugate in (6.1).  Repeated exact rank-one
multiplication, followed only afterward by the ideal-Gram limit, gives

```text
W_epsilon ->theta^(p+1)(1-theta)^q,
sum_epsilon W_epsilon ->theta,
sum_epsilon|W_epsilon|^2
 ->theta^2[theta^2+(1-theta)^2]^(m-1).                        (6.2)
```

The old-span Gram has eigenvalues `1-theta` and `1+(N-1)theta`, and the
captured energy is

```text
d_N=N theta^2/[1+(N-1)theta] ->theta.                          (6.3)
```

These are arity-free Hilbert identities.  R-871 correctly does not call
them a proof of graph decoherence; their physical input remains an
`s`-packet product.

---

## 7. Proper-face arity wall and the exact repair

For a proper remote set `A`, the correct identity is

```text
E_lambda[g(x_A)|x_0]=integral g dmu^A.                         (7.1)
```

Thus the proper-face channel is expectation onto constants, and its
restriction to centered functions is zero.  This proves everything the
descent audit needs: any fixed centered two-role response is zero, deleting
one role kills a full-top simple product, and inserting a noncentered reader
contributes only its constant part.

But (7.1) also supplies the literal counterexample to primary sentences
(0.1): take `g=1`, or `g=1+h` with `h` centered.  Then the missing-role
channel output is respectively `1` or `1`, not zero.  The primary must say
“centered response channel” or “nonconstant/full-top part.”

This repair does not create a descent.  Translating one packet to the origin
makes the product of the other roles depend on all moving relative gaps.
Treating that bracket as a fixed second observable violates the fixed-reader
quantifier.  Treating a block of roles as a point in a Cartesian power
changes the carrier to a moving diagonal graph, except in a fixed-offset
case excluded by full separation.  No R-870 hypothesis is obtained.

---

## 8. Noisy parity audit

For independent fair signs `Y_1,...,Y_s`, an independent sign `B` with
`E B=rho`, and

```text
X=B product_aY_a,                                             (8.1)
```

exact enumeration gives every proper marginal of
`(X,Y_1,...,Y_s)` equal to the fair product.  If
`v=product_aY_a`, then

```text
E[v|X]=rho X,                 theta=rho^2 in (0,1).             (8.2)
```

For every nonempty proper centered Walsh character `chi_A`,

```text
E[chi_A(Y_A)|X]=0,                                             (8.3)
```

whereas the full proper-face channel still sends constants to constants.
This simultaneously verifies the static arity firewall and exposes the
wording defect.

The iid-time lift is positive entropy and is not a separated same-one-`T`
graph cluster, so it is not a counterexample to the open gate.

---

## 9. Final hostile ledger

```text
least-order/Pinsker fixed-arity signed quantifiers                 PASS
proper marginals product after localization                        PASS
lambda nonproduct iff K_top nonzero                                 PASS
one fixed bounded centered simple tensor                            PASS
same-row norm uses only s-fold known mixing                         PASS
crossed tail Gram uses weak convergence, not 2s-mixing              PASS
theta=1 conditional modulus normalization                           PASS
n-ary Haar cosets and common Stab(law(C))                            PASS
strict Schur / P-Q / old-span algebra                               PASS
no fixed-observable grouping descent to R-870                       PASS
noisy s-parity proper-face firewall                                 PASS

“every missing-role channel is zero” literally                      FALSE
correct centered/full-top version                                   PASS

G_graph-origin-s-packet-scalar-Schur-release                        OPEN
universal multiple mixing                                           OPEN
```

Therefore R-871 needs only the narrow wording repair (0.3).  Its new
mathematical contribution — closure of the norm-one edge at every finite
arity — is accepted unchanged, and the strict multi-packet gate remains the
correct residual.
