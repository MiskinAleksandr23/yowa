# Independent hostile audit of R-776 fixed-degree thin gaps

Frozen patched primary artifacts:

```text
r776_fixed_degree_thin_gap_attack.md
SHA-256 573492565fa8821fdaf9767fc048f497fb59ef742de63c9422dfb7e4dc3f0590

verify_r776_fixed_degree_thin_gap_attack.py
SHA-256 d1f6437362a05ddc3546cac1e24541945d64fea5c019dda6b55564c10e10801f
```

The primary checker and manifest pass after the audit patches.

## Verdict: PASS WITH BINDING TYPING QUALIFICATIONS

The unconditional Hilbert-space statements in Sections 1--3 are correct.

1. The recursive word-orbit family of the fixed inherited mark can be made
   depth-uniformly Bessel by adding finitely many two-point Gram conditions
   at each scale.
2. Bessel alone gives

   ```text
   sum_g|a_g|^2<=B C_q^2 sum_g 1/j_g,               (0.1)
   ```

   and the singleton orthonormal example makes this sharp.
3. A genuinely fixed finite vector catalogue for the moving tests gives the
   desired depth-uniform square-sum by Jensen and Bessel.

The original version of Section 4 needed binding qualifications.  During
this audit the primary was patched so that its recursive nonresonant theorem
is explicitly conditional on all of the following.

- `q` counts fixed single-time original-`T` factors in the complete marked
  coefficient, including compiler and inverse-shifted tail factors.  It is
  not scalar polynomial degree in a flat and not formal degree on a
  directing source.
- The whole coefficient has an original-base one-`T` realization.
  Two-point covariance inheritance of `m_d` does not imply higher-order
  mixing for `V_d` or its conditional payloads.
- The template has an exact persistent-child identity, or a separately
  summable aggregate replacement error.
- The collision/resonance partition is finite and hereditary, and after
  coalescing every bounded-offset time cluster a fixed centered composite
  block remains.  Removal of proper faces alone does not guarantee that a
  collided product is centered.

Under these hypotheses the recursive `ell_2` calculation is valid.  They
are not proved for the actual R-774 thin-gap coefficient, so Section 4 is a
conditional analytic lemma, not a closure of the origin gate.

The complement-matching resonance in Section 5 is also correct in its
stated stress scope.  It can be written in two gauges.

```text
fixed mark gauge:
  h_g=V^((g-C_d)/2)h_0;

doubled-time midpoint gauge:
  mtilde_d=V^(C_d)m,
  y_(gtilde)=V^(gtilde/2)m,
  htilde_(gtilde)=V^(gtilde/2)h_0.                 (0.2)
```

The second has a depth-independent affine gap formula and integral midpoint
exponents.  It confirms that the obstruction is not merely the moving
`-C_d/2` in the first presentation.  The start, gap and mark gauges resonate
together.  In both gauges every singleton coefficient equals the same
nonzero constant and the square-sum grows like `N`.

This stress does not have a licensed actual R-425/R-519 conditional-arm
compiler.  It also need not satisfy the persistent-child hypothesis of
Section 4.  It refutes a blanket fixed-affine-degree square-sum, not the
fully qualified nonresonant recursion and not universal multiple mixing.

The R-767/R-772 scope statements are correct after the patch.  Fixed scalar
degree at one completed depth supplies neither a depth-uniform original-base
template nor persistent compatibility; a fixed stochastic rule supplies
neither one common physical feature nor nonresonance.

No theorem or counterexample for the Rokhlin problem is obtained.

---

## 1. Recursive block-Gram Bessel construction

At depth `d`, write the old word count as `N` and the new word family as

```text
x_(a,u)=U^(-p_a(n_d)-s_u)m,
a in [r], u in W_(d-1).                            (1.1)
```

Its Gram is an `r by r` block matrix.  Every diagonal block equals the old
Gram `G_(d-1)`, since the common translate cancels:

```text
<x_(a,u),x_(a,v)>=<U^(-s_u)m,U^(-s_v)m>.           (1.2)
```

For `a!=b`, an entry of the cross block is

```text
<m,U^(p_a(n_d)-p_b(n_d)+s_u-s_v)m>.                (1.3)
```

After the old scale is frozen, there are finitely many `s_u-s_v`.
Pairwise separation of the new role row makes every exponent in (1.3)
escape.  Twofold mixing therefore permits the entrywise demand

```text
|(1.3)|<=epsilon_d/N.                              (1.4)
```

An `N by N` matrix whose entries are bounded by `epsilon_d/N` has operator
norm at most `epsilon_d`.  The block Schur estimate gives

```text
||G_d||<=||G_(d-1)||+(r-1)epsilon_d.               (1.5)
```

Choosing `sum_d epsilon_d<infinity` proves the uniform bound.  No common
translate `p_a` needs to escape in a diagonal block; the primary was patched
to remove that unnecessary wording.

The directing-source version uses only the exact covariance identity

```text
<V_d^k m_d,m_d>=<U^k m,m>.                         (1.6)
```

Hence its finite word Gram is identical to the original one.  This transfer
is valid for Bessel, which is a two-point assertion.  It must not be reused
as a higher-moment factor theorem in Section 4.

---

## 2. Bessel alone and the fixed-catalogue theorem

For a gap fiber, let

```text
y_g=j_g^(-1)sum_(u in D_g)x_u.                     (2.1)
```

The Bessel synthesis bound gives

```text
||y_g||^2<=B/j_g.                                  (2.2)
```

Thus bounded `||q_g||<=C_q` yields (0.1).  With singleton `D_g={u_g}`,
orthonormal `x_u` and `q_g=x_(u_g)`, every coefficient is one.  Therefore no
uniform bound can follow from Bessel and disjoint starts alone.

For a fixed vector catalogue

```text
q_g=sum_(k<=K)c_(g,k)q_k,
sum_k|c_(g,k)|^2<=C_cat,                           (2.3)
```

Jensen and coefficient Cauchy--Schwarz give

```text
|a_g|^2
 <=C_cat j_g^(-1)sum_(u in D_g)sum_k|<x_u,q_k>|^2. (2.4)
```

The start sets are disjoint and `j_g>=1`, so summing and applying the
analysis form of Bessel gives

```text
sum_g|a_g|^2
 <=C_cat B sum_k||q_k||^2.                         (2.5)
```

This argument is exact.  It applies to vectors in one fixed Hilbert/source
catalogue.  A family of moving orbit translates is not made finite by
calling its formal monomial degree one.

---

## 3. Conditional nonresonant `ell_2` recursion

Assume the patched Section 4 hypotheses.  Let `N=N_(d-1)`.  The complete
new vertex set has `rN` elements.  The persistent `(0,0)` children contribute
exactly the old complete edge table, with `binom(N,2)` entries.  Every other
edge is new, so the number of new entries is

```text
binom(rN,2)-binom(N,2)=O(r^2N^2).                  (3.1)
```

At the finite stage, qualitative mixing can meet the simultaneous demand

```text
|c_new|<=sqrt(eta_d)/(rN)                          (3.2)
```

for every member of the fixed catalogue.  Squaring (3.2), multiplying by
(3.1), and absorbing the finite catalogue size gives

```text
S_d<=S_(d-1)+C eta_d.                              (3.3)
```

Summable `eta_d` yields a uniform complete-table square-sum.  Jensen on each
matching fiber then gives the R-774 joint gap square-sum.

Three typing clauses are indispensable to (3.3).

### 3.1 Persistent child

Formal word nesting alone proves that `(0,u),(0,v)` retains the old endpoint
times.  It does not prove that a depth-dependent mark, phase, inverse shift,
polynomial coefficient or template gauge is the same.  The coefficient
identity

```text
c_(d,tau)((0,u),(0,v))=c_(d-1,tau)(u,v)            (3.4)
```

must be checked for the full typed term.  If it fails on `Theta(N^2)` old
edges, an entrywise `o(1)` error can still have order-one or larger square
mass.  A total summable error is sufficient; degree alone supplies neither.

### 3.2 Hereditary resonance partition

The table summed in `S_d` must contain the persistent image of the table in
`S_(d-1)`.  If a depth gauge changes which edges are called resonant, the
mass moved across the partition must be accounted for.  Merely excluding a
finite list separately at each depth does not imply (3.3).

Fixed affine templates do give only finitely many collision equations, but
this conclusion uses fixed affine endpoint maps, not just a bound on the
number of multiplicative factors.

### 3.3 Centered separated composite

After bounded-offset factors collide, they form one fixed composite
function.  Even when its individual factors are centered, their product can
have nonzero mean.  Proper-face removal in the address/Hoeffding ledger does
not automatically center every time-collision composite.  Section 4 must
assume or prove that at least one separated composite block is centered.
Only then does qualitative multiple mixing make the new coefficient vanish.

---

## 4. Mixing-order threshold and source typing

If an arm monomial contains at most `q` fixed single-time original-base
factors, its polarized square contains at most `2q`.  One fixed centered
mark raises the safe count to `2q+1`.  Coalescence can reduce the number of
separated clusters, but extra compiler or tail factors can raise it and
must already be included in `q`.

At a least failed correlation order `r_0`, only orders strictly below
`r_0` are available.  Therefore the safe general condition is

```text
2q+1<r_0.                                           (4.1)
```

For the unresolved regime `r_0>=5`, degree one is allowed; degree two
requires `r_0>=6`.  These are sufficient thresholds under the complete
factor count, not assertions that every nominal degree-one or degree-two
payload is licensed.

The most serious source firewall is

```text
two-point covariance inheritance
 -> higher-order mixing of the directing source;              FALSE. (4.2)
```

R-774 already records that its protected/directing operator need not be a
mixing original-base factor.  To apply (4.1), every factor in the complete
coefficient must be carried by one original-`T` graph correlation, or by a
proved factor/intertwining map preserving the required higher-order law.
The primary now states this as a hypothesis.

---

## 5. Complement midpoint resonance

For

```text
s_w=sum_(ell<d)w_ell3^ell,
C_d=sum_(ell<d)3^ell,                              (5.1)
```

bitwise complement gives `t=C_d-s` and `g=C_d-2s`.  Restricting to newest
bit zero orients every edge positively.  The map `s->g` is injective, so
all `N/2` gaps are singletons.

With independent signs `m,xi` and

```text
h_0=xi sqrt(1+cm),
h_g=V^(-s)h_0,                                     (5.2)
```

one has

```text
|h_g|^2=1+cV^(-s)m,
<V^(-s)m,|h_g|^2>=c.                               (5.3)
```

Hence the joint square-sum is `(N/2)c^2`.  The word set has additive energy
`6^d`; normalized by `N^3=8^d`, this is `(3/4)^d`.  Thus additive-energy
decay does not exclude the resonance.

### 5.1 Depth-independent midpoint gauge

Double the times.  Then `gtilde=2(C_d-2s)` is even.  With

```text
mtilde_d=V^(C_d)m,
y_(gtilde)=V^(-2s)mtilde_d=V^(gtilde/2)m,
htilde_(gtilde)=V^(gtilde/2)h_0,                  (5.4)
```

all exponents are integral and

```text
<y_(gtilde),|htilde_(gtilde)|^2>=c,
V^(2s)htilde_(gtilde)=V^(C_d)h_0.                 (5.5)
```

The arm template now depends on the gap by the fixed affine formula
`gtilde/2`; the moving depth gauge has moved into the inherited mark.  Since
unitary translation preserves mark covariance, this is a valid abstract
stress against any argument using only that covariance.

It is not automatically a valid physical gauge of the actual previsible
mark, and the complement matching does not supply (3.4).  Therefore (5.4)
does not falsify the conditional theorem in Section 3.  It sharpens the
resonance diagnosis: a proof must control the joint start/gap/mark gauge,
not merely prohibit a depth-dependent exponent in `h_g`.

---

## 6. R-767/R-772 scope

R-767 produces a finite polynomial catalogue after fixing a depth and its
witness laws.  Its scalar degree, term count, coefficient mass, endpoint
offsets and collision templates need not be uniform as depth grows.  A
fixed scalar degree in a flat reading `N` orbit coordinates can expand into
an increasing physical catalogue.  R-767 therefore does not give the
Section 4 hypotheses.

R-772 fixes a stochastic rule, not one event/projector/root reader across
branches.  Its affine conditional probability can follow the resonant
moving flat while the hard sampled event remains branch dependent.  A
shared exact tag returns to the anchor residual/collision sector; independent
tags give different features.  It provides neither a fixed original-base
template nor resonance release.

---

## 7. Final audited ledger

```text
recursive two-point Gram selection
 -> depth-uniform Bessel mark packet;                         PASS

Bessel packet + arbitrary bounded moving tests
 -> uniform joint thin-gap square-sum;                        FALSE
                                                   singleton stress

fixed finite vector catalogue
 -> uniform joint square-sum;                                 PASS

nominal/scalar degree q alone
 -> at most 2q+1 original-base factors;                       FALSE

two-point directing-source covariance
 -> mixing through order 2q+1;                               FALSE

qualified original-base degree q
+ persistent-child identity
+ hereditary nonresonance
+ centered separated composite
+ 2q+1<r_0
 -> conditional nonresonant joint square-sum;                 PASS

fixed affine-template degree one
 -> blanket joint square-sum;                                 FALSE
                                                   midpoint resonance

midpoint resonance
 -> licensed common-root/collision release;                   OPEN

R-767/R-772
 -> qualified depth-uniform physical catalogue;               NO ARROW
```

The patched primary is accepted only with the displayed hypotheses treated
as hypotheses.  It proves neither their availability for the actual
thin-gap coefficient nor the resonant release.  No affirmative universal
multiple-mixing proof and no graph-origin counterexample is claimed.

---

## Frozen dependencies

```text
r773_critical_matching_collective_mark_attack.md
  aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9
r774_thin_gap_joint_energy_attack.md
  b09d2d45d0dee3bbd96a616a6c5618a9829f9beea0467a9fd5a8ccd3ba2361f8
audit_r774_thin_gap_joint_energy.md
  174a7f38c254071329ecb3d9a2bc3048da6f2420635bf43e1341878ee778f1d8
r767_adaptive_quantizer_chronology_attack.md
  ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80
r772_universal_randomized_quantizer_attack.md
  25c2f445b7fdeb3cad9fa4e4923aa21c633a86e0395fb047e5d47544ce601c12
```
