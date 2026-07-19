# Hostile audit of R-759A: source-spectral lower-frame firewall

## 0. Audit verdict

**Accepted with the stated provenance firewall.**  The construction in
`r759_source_spectral_lower_frame.md` is an exact conditional-iid stationary
model.  Its parity code, all deleted-square proper faces, source covariance,
matching-diagonal compression, critical trace scale, bounded selected mark,
and vanishing full-flat response are correct.

The decisive distinction is also stated correctly.  This is a no-go for an
abstract inference from protected de Finetti/source data to a full-Cartesian
lower frame.  It is not a separated off-diagonal graph cluster of powers of
one marginal, its positive mass is collision-locked rather than internally
injective, and its matching mark is rebuilt with `N`.  It therefore proves
neither the marked graph lower-frame lemma nor a counterexample to multiple
mixing.

The audited frozen primary files are

```text
e5b8e1f661c88e3d8aafb9cd89a33724c383d203e12e9804deea4a9b40741693
  r759_source_spectral_lower_frame.md

90ac52918ac1ec50de7882edf04d90212719e58e206cf217bf4bcf79d036d8ca
  verify_r759_source_spectral_lower_frame.py
```

No primary patch is required.

---

## 1. Parity law and every proper face

For one selected matching edge and time, let

```text
chi(z)=product_(i=1)^t z_(i,u)z_(i,v).              (1.1)
```

Relative to the uniform law on the `2t` endpoint signs, the conditional law
given a source bit `b` has density

```text
dtheta_b/dmu=1+b chi.                               (1.2)
```

This is nonnegative because `chi` is a sign, has integral one, and is exactly
twice the indicator of `chi=b`.  The nonconstant character in (1.2) uses
both endpoint variables in every role.  Integrating out any one complete
role therefore kills that character and leaves the product marginal.

For two conditionally independent arms, averaging the common fair bit gives

```text
E_b[(1+b chi_0)(1+b chi_1)]=1+chi_0 chi_1.          (1.3)
```

The only nonconstant character in (1.3) uses every one of the `2t` physical
role blocks.  Deleting any role block kills it.  Thus every proper subset of
the full `2t`-block ledger has exactly product law, not merely matching low
moments.

The chosen edges form a matching, so their endpoint blocks are disjoint.
Different selected edges and times use independent source bits.  Products of
(1.2) and (1.3) therefore prove the global statements without a compatibility
assumption.  Unused vertex signs remain independent.  Conditional iid
replication of the whole arm supplies extensions of every replica order.

This also checks the role of vertex-derived edge characters.  Within one
role they obey all cycle identities, including

```text
partial{u,v}+partial{v,w}+partial{u,w}=0 mod 2.     (1.4)
```

The proof never replaces them by an independent-edge catalogue.

---

## 2. Exact matching-diagonal compression

For a subset `A` of selected matching edges, the constraint character has,
in every role, vertex incidence

```text
c_A=sum_(e in A)partial e.                          (2.1)
```

Because the matching edges are disjoint, `c_A` has Hamming weight `2|A|`.
A query `v_(e_1,...,e_t)` uses one edge in each role and hence has weight two
in each role.  Membership in the constraint span forces `|A|=1`, and the
same subset `A` must occur in every role.  Consequently

```text
K_Nv_(e_1,...,e_t)
 =b_(e,0)  if e_1=...=e_t=e in S_N,
 =0        otherwise.                              (2.2)
```

This argument also excludes a cross edge joining endpoints of two selected
matching edges: its incidence has weight two, whereas the sum of those two
matching incidences has weight four.  Cycle relations create no extra
survivor.

The source mark is genuinely measurable from the directing measure, not
from an unregistered enlargement.  Indeed

```text
b_(e,0)=theta_b(v_(e,...,e))                       (2.3)
```

for every selected edge, so `b -> theta_b` is injective on all source
coordinates and `m_N=sgn(sum_e b_(e,0))` is a Borel function of `theta_b`.

---

## 3. Critical normalization and the full-flat loss

Put

```text
M=N(N-1)/2,             L=floor(N/2).               (3.1)
```

Equation (2.2) leaves exactly `L` mutually orthogonal source characters.
Therefore

```text
A_all=A_pair=L.                                     (3.2)
```

The word "critical" means the scale `A_all asymp sqrt(M)`.  The limiting
constant in the primary is exact.  If `N=2m`, then

```text
(L/sqrt(M))^2=m/(2m-1)=1/2+1/[2(2m-1)].            (3.3)
```

If `N=2m+1`, then

```text
(L/sqrt(M))^2=m/(2m+1)=1/2-1/[2(2m+1)].            (3.4)
```

Thus `L/sqrt(M)->1/sqrt(2)`.  No hidden factor of two is missing.

The vectors

```text
w_N=L^(-1/2)sum_(e in S_N)v_(e,...,e),
u_N=M^(-t/2)sum_(bold e in E_N^t)v_(bold e)         (3.5)
```

are both unit before `K_N`: their summands are distinct Walsh characters.
Compression gives

```text
K_Nw_N=L^(-1/2)sum_(e in S_N)b_(e,0),
K_Nu_N=M^(-t/2)sum_(e in S_N)b_(e,0).               (3.6)
```

For `R_L=sum_e b_(e,0)`,

```text
E R_L^2=L,                  E R_L^4=3L^2-2L,
E|R_L|>=L^(3/2)/(3L^2-2L)^(1/2)>=sqrt(L/3).        (3.7)
```

Hence the bounded mark has

```text
||m_N||_infinity<=1,
response_N:=<m_N,K_Nw_N> >=1/sqrt(3).               (3.8)
```

For the required Cartesian flat, however,

```text
||K_Nu_N||_2^2=L/M^t.                              (3.9)
```

Every reader with `||y_N||_2^2<=B`, even one seeing the entire directing
source, therefore obeys

```text
|<y_N,K_Nu_N>|<=sqrt(BL/M^t)->0.                  (3.10)
```

This is stronger than failure of the particular sign mark: no uniformly
bounded-`L2` source reader can give a full-flat lower frame in the model.
The positive selected response and the vanishing full-flat response use
different normalized vectors; the primary does not conflate them.

All surviving tuples in (2.2) have one edge repeated in every role.  For
`t>=2` they use two source vertices, not the `2t` distinct vertices of the
internally injective arm catalogue.  Thus the protected arm-injective trace
is exactly zero.  This is why the critical collision trace cannot be read as
a positive R-734 complete-injective endpoint.

---

## 4. Source covariance and traveling spectrum

Let the bilateral time shift act on source bits and arm coordinates in the
same direction.  Directly from the defining parity constraints,

```text
S_*theta_b=theta_(Sb).                              (4.1)
```

The iid source law is invariant under `b -> Sb`, so the law `Pi_N` of the
directing measure is invariant.  Almost every bilateral iid bit sequence is
not shift fixed, and (2.3) recovers those moving coefficients from
`theta_b`; hence typical `theta_b` is not pointwise invariant.

For

```text
(K h)(theta)=theta(h),
(U h)=h o S,
(V F)(theta)=F(S_*theta),                           (4.2)
```

one has exactly `KU=VK`.  Invariance of `Pi_N` makes `V` unitary, while the
barycentre identity and Jensen make `K` a contraction.  None of these facts
projects a traveling response onto the invariant source factor.

Indeed the selected source coefficients satisfy

```text
<b_(e,0),V^n b_(f,0)>=1_(e=f,n=0).                 (4.3)
```

Their spectral measure is Lebesgue.  The source shift is Bernoulli and
ergodic, so its invariant functions are constants, orthogonal to this
centered first-chaos sector.  Invariant averaging erases the response rather
than turning the selected diagonal into the Cartesian flat.

---

## 5. Provenance firewall

The construction can be embedded in one stationary countable product by
placing the finite `(N,t)` blocks in independent coordinates.  That makes
the stationary identities simultaneous; it does not manufacture graph
provenance.

Three missing tags remain decisive.

1. The nonproduct `rho_N` is a stationary proper-face joining, not a cluster
   of pairwise-separated powers of its Bernoulli marginal.  The marginal
   mixes of all orders.  Realizing `rho_N` as the prohibited graph cluster
   would already amount to the desired counterexample.
2. The matching catalogue, tested block, and bounded mark are rebuilt as
   `N` changes.  They are not persistent copies of one inherited DER mark
   through the R-425/R-519 hierarchy.
3. The response is supported on the all-equal collision sector and has zero
   internally injective arm trace.  It is not the protected CI endpoint to
   which R-733/R-734 apply.

Therefore the valid conclusion is only

```text
proper directing marginals + invariant source law + covariance
+ critical collision trace + bounded selected mark
 -> bounded full-Cartesian source lower frame;          FALSE abstractly

actual fixed marked separated one-T graph origin
 -> same-compiler inherited full-flat reader;           OPEN.
```

Conditioning the external R-749 mark onto this post-limit source would not
close the open line: one must additionally prove same-row `o(1)` response
matching and protected payload stability in the original limit order.  The
primary keeps this origin-sensitive step open and makes no multiple-mixing
claim.

---

## 6. Checker assessment

The primary checker passes.  It independently enumerates the vertex cycle
relations and matching code, all proper one-arm and two-arm faces for `t=3`,
the selected trace/mark/full-flat ledger, finite source covariance, and scope
guards.

The accompanying hostile-audit checker adds:

- exact density normalization and face-character support for several `t`;
- compression tests for cross edges and changing matching sizes;
- exact even/odd formulas (3.3)--(3.4), rather than only positivity;
- source recoverability of the mark and exact moment identities;
- the arm-injective zero and frozen-primary SHA-256 guards.

Both checkers are finite audits of the displayed algebra.  They do not and
cannot verify the deliberately absent separated graph provenance.
