# Independent hostile audit of R-760F: JOINT root-to-Cartesian route

## 0. Verdict

**ACCEPT after three binding repairs.**  Route F now has the correct narrow
scope.  The imposed `JOINT_F` hypothesis closes only the source-adaptation
problem for one genuinely previsible fixed mark.  A fixed rooted coefficient

```text
beta=<m,K_0F>!=0
```

gives a nonzero source norm on one persistent common-word sector, but it does
not give the normalized marked all-common scalar required by R-757
Proposition 2.3 and does not give a full Cartesian reader.  The exact
persistent-word Gram is diagonal, so its bare deleted coefficient is zero.

The first draft required three corrections, now made in the primary.

1. `A_k` is defined only for `0<=k<=t-1`; hence
   `lambda_k=A_(k+1)/A_k` is defined only for `0<=k<t-1`.  The old range
   incorrectly referred to the nonexistent `A_t`.
2. R-758 supplies an origin-critical full-Cartesian trace **upper bound**
   only for the actual R-519 compiler with a bounded finite-projective
   payload.  It does not manufacture a positive trace from the payload
   alone.  The provenance and direction are now explicit.
3. The R-757 entrance is now typed in two steps: a positive normalized
   marked all-common **scalar**, together with JOINT source adaptation,
   gives a positive **unmarked** all-common Gram trace; propagation of that
   trace to the pair node remains open.

After these repairs the exact selector is valid and sharply separates the
two entrances.  It has one fixed source mark, one fixed vertex-pair payload,
conditionally iid protected arms, exact proper faces, rooted `beta=1`, and a
positive unmarked critical all-common trace.  Nevertheless its normalized
marked all-common response and full Cartesian source norm both tend to zero.
It is a conditional-source implication stress, not an off-diagonal graph
hierarchy of one transformation and not a counterexample to multiple
mixing.

Audited corrected snapshots:

```text
c64c586b4c461a3ea837fb098a052a1dd4b2c84f5887b0927d57fec400d3c2fb
  r760_joint_tag_root_to_cartesian.md

0b4c17848d339b176dc2f47a70d2e2064cec446ad20848a31855214b52701eb0
  verify_r760_joint_tag_root_to_cartesian.py
```

The remaining Route-F assertion is origin-specific: on the actual
JOINT-tagged recursive graph compiler, spread the inherited rooted response
across the `M^t` Cartesian address catalogue and produce a uniformly bounded
reader with nonvanishing response.  Neither the root coefficient, source
adaptation, positivity, nor the R-758 trace upper bound proves that lemma.

---

## 1. The two positive entrances are different

Let `q=K_0F`, `||F||_2=1`, `||m||_2<=B`, and
`beta=<m,q>`.  Cauchy--Schwarz gives exactly

```text
||q||_2^2>=|beta|^2/B^2.                           (1.1)
```

Because only finitely many arity amplifications are needed, repeated
squaring retains a positive number at the final fixed arity.  It gives no
depth-uniform lower bound under an unbounded number of amplifications, and
the primary says so.

`JOINT_F` is an imposed joint-convergence hypothesis, not a consequence of
an unmarked weak limit.  Under it the assumptions of R-757 Proposition 2.2
are literal: `m` is present at the base source, is unchanged by every common
arm pushforward, and its joint marked law is taken through the same outer
limit.  Relative de Finetti may therefore place `m` in the directing source.

R-757 Proposition 2.3 has an additional quantitative premise.  In its
notation one needs

```text
M^(-1/2)sum_e Re E[m X_e(Y^0)conjugate(Y_e(Y^1))]>=tau>0. (1.2)
```

Only then does conditional covariance and polarization imply

```text
M^(-1/2)sum_e||Q(X_e plus-or-minus Y_e)||_2^2>=2tau/B. (1.3)
```

Equation (1.1) is one fixed rooted coefficient; (1.2) is a normalized sum
over a growing all-common edge catalogue.  There is no formal implication
from the former to the latter.  Route F now assumes (1.2) explicitly in
Section 4 and never credits it to the root.

---

## 2. Exact persistent-sector obstruction

On the registered persistent word family,

```text
K_dF_w=J_wq,
<J_uq,J_vq>=1_(u=v)||q||_2^2.                      (2.1)
```

For `N` words and `b=N^(-1/2)sum_wF_w`, both the flat energy and the averaged
word-diagonal energy equal `||q||_2^2`.  Therefore

```text
Phi_d(K_d^*K_d)
 =<b,K_d^*K_db>-N^(-1)sum_w<F_w,K_d^*K_dF_w>
 =0.                                                (2.2)
```

The same subtraction applied to the Jensen defects is zero.  If a marked
rank-one compression has positive deleted coefficient, its orthogonal
complement has the exact opposite coefficient because their sum is the
bare identity-source Gram (2.2).  Making the mark source measurable
licenses the covariance identity; it does not erase this residual.

This is a genuine negative statement on the actual persistent sector.  It
does not say that every possible completed reader is diagonal, and the
primary does not make that stronger claim.

---

## 3. Address normalization and the corrected release ledger

There are `M` unordered word edges and `M^t` Cartesian edge tuples.  The
unit all-common and Cartesian vectors are

```text
a=M^(-1/2)sum_e v_(e,...,e),
u=M^(-t/2)sum_(e_1,...,e_t)v_(e_1,...,e_t).
```

Their overlap and squared overlap are exactly

```text
<a,u>=M^((1-t)/2),
||Proj_(all-common)u||_2^2=M^(1-t).                 (3.1)
```

For the positive Gram diagonal put

```text
A_k=sum_(e_1,...,e_k,e)
 ||Qp_(e_1,...,e_k,e,...,e)||_2^2,
                                      0<=k<=t-1.   (3.2)
```

Thus `A_0` is all-common and `A_(t-1)` is the full pair-diagonal trace.
For `0<=k<t-1` only, define `lambda_k=A_(k+1)/A_k`.  Each old sum is one
slice of the next, so positivity gives merely `lambda_k>=1`.  Unit-address
normalization gives

```text
Q_pair/Q_all
 =M^((1-t)/2)A_(t-1)/A_0
 =product_(k<t-1)[lambda_k/sqrt(M)].                (3.3)
```

Hence constant diagonal spread requires

```text
product_(k<t-1)lambda_k >= c M^((t-1)/2).           (3.4)
```

The actual R-519/R-733 origin theorem of R-758 instead gives the upper
bound `A_(t-1)<=CM^(t/2)`.  Its direction does not imply (3.4).  Even (3.4)
would control only diagonal mass; a full Cartesian norm additionally needs
coherence of the vectors `Qv_(bold e)`.

---

## 4. Independent audit of the fixed selector

For every role `i` take independent vertex signs `z_(i,u)`.  On the fixed
matching `e_j={2j-1,2j}` reveal

```text
B_j=product_i z_(i,2j-1)z_(i,2j),
mathcal C=sigma(B_1,B_2,...),
m=B_1.                                             (4.1)
```

Sample protected arms independently conditional on `mathcal C`, and use the
same pair payload `xi(x,y)=xy` in every role and at every size.  In Walsh
coordinates the source code is

```text
{(a,...,a): a is a finite union of matching edges}. (4.2)
```

One role-edge character has Hamming weight two.  It can belong to (4.2)
only when `a` is one matching edge.  Consequently

```text
Qv_(e_1,...,e_t)=B_j
  iff e_1=...=e_t=e_j,
Qv_(e_1,...,e_t)=0 otherwise.                      (4.3)
```

Every nonconstant source relation uses every role.  In the two-arm relative
square it uses every role in both arms.  Deleting any physical role block
therefore kills every nonconstant relation, which independently verifies
the claimed proper-face laws.

For `N=2L` vertices and `M=N(N-1)/2=L(2L-1)`, (4.3) gives

```text
A_k=L                    for 0<=k<=t-1,
lambda_k=1               for 0<=k<t-1,
A_0/sqrt(M)->1/sqrt(2),
||Qu||_2^2=L/M^t->0.                               (4.4)
```

The fixed root is detected perfectly because
`E[B_1v_(e_1,...,e_1)]=1`.  But the marked response to the unit sum of the
`L` revealed all-common labels is `L^(-1/2)`, and with the physical
all-`M` normalization it is `M^(-1/2)`.  Thus the positive quantity in
(4.4) is an unmarked trace, not the marked scalar premise (1.2).

The distinction persists for every fixed reader in this nested source.  The
characters `(B_j)` are orthonormal, so `c_j=<r,B_j>` lies in `ell2` and

```text
L^(-1/2)sum_(j<=L)c_j ->0.                          (4.5)
```

This Bessel statement is deliberately not promoted to the actual varying
post-limit sources `Q_d`, for which projective compatibility is not proved.
The selector therefore blocks only a soft implication and leaves an
origin-specific graph spreading theorem open.

---

## 5. Final audited ledger

```text
JOINT_F previsible unchanged mark
 -> marked conditional-iid source;                              PROVED

fixed rooted beta
 -> positive norm on one inherited persistent sector;          PROVED

that norm
 -> bare deleted persistent-word lower frame;                   EXACTLY ZERO

positive normalized marked all-common scalar + JOINT source
 -> positive unmarked all-common diagonal trace;                PROVED

actual R-519 compiler + fixed finite-projective payload
 -> full pair-diagonal trace upper bound O(M^(t/2));             PROVED

positive all-common trace
 -> cumulative diagonal spread;                                 OPEN

pair-diagonal spread
 -> coherent full Cartesian bounded reader;                     OPEN

such a reader + actual collision-retention provenance
 -> terminal CI contradiction;                                  PROVED
                                                                conditionally.
```

No theorem or counterexample for multiple mixing is certified by this
audit.  The one surviving Route-F lemma is the actual same-compiler
rooted-to-Cartesian spreading/reader assertion.
