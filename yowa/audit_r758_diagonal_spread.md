# Independent hostile audit of R-758: protected trace and no-spread selector

## 0. Verdict

**ACCEPT after three binding scope repairs.**  The corrected R-758 trace
theorem is valid.  For the actual protected R-519 Gram field at physical
arity `R=2t`, its diagonal is literally

```text
G_d(bold e,bold e)
 =Gamma_d(e_1,...,e_t,e_1,...,e_t),                 (0.1)
```

where `Gamma_d` is the chronological order-`R` pair coefficient of the
same completed row, payload and cut.  Hence R-478 applies with `R` role
edges, of which the two roles in each protected pair carry one repeated
unordered edge.  The resulting full collision-permitting raw trace obeys

```text
sum_(bold e in E_d^t)G_d(bold e,bold e)
 <=C N^t<=C' M^(t/2).                               (0.2)
```

No response, R-516 endpoint, or order-`2R` moment is used.

The initial draft needed the following repairs, now made in the primary.

1. The physical identity (0.1) is stated explicitly.  An abstract PSD
   contraction does not satisfy (0.2) merely from positivity.
2. The Banach--Steinhaus constant may depend on the fixed selected ordered
   hierarchy.  It is uniform in completed depth and, under R-733, in a
   fixed bounded finite-projective payload class; it is not a universal
   `C(R,K,B)` over all transformations and hierarchies.  Likewise, R-478
   does not certify an arbitrary bounded pure two-cell kernel outside a
   finite polarized/projective class.
3. The exact Markov selector has `A_pair=L` only on the
   collision-permitting ledger.  Every survivor repeats one edge in all
   roles, so its internally injective R-519 trace is exactly zero for
   `t>=2`.  This is now explicit.

With those qualifications, the exact proper-face/deleted-square selector
is correct and proves the advertised soft no-spread implication failure.
It is an invariant conditional-joining stress, not an off-diagonal graph
hierarchy of powers of one payload under one `T`, and not a counterexample
to multiple mixing.

Audited corrected snapshots:

```text
49d890aa8395cab9ce210559df1d2ce36c9eb005081513cf8722591ed58980ab
  r758_diagonal_spread.md

04f31cb288f0df574a4538b3e0b2e1b90a309ba99f124e7594a1e5c55ca5a18a
  verify_r758_diagonal_spread.py
```

This audit certifies the trace upper theorem, the `O(dN)` arm-injective
diagonal bound, the previsible finite-catalogue acceleration lemma, and the
finite Markov selector in their stated scopes.  It does not construct the
open inherited marked reader or any lower diagonal-spread theorem.

---

## 1. Exact physical type of the Gram diagonal

Fix the literal selected hierarchy of one amplified row with

```text
R=2t>=6,       W_d=[R]^d,       N=R^d,
E_d=binom(W_d,2),                M=binom(N,2).
```

At the protected arm cut, R-519 flattens the same physical order-`R`
coefficient tensor into

```text
G_d(bold e,bold f)
 =<v_(bold e),P_d^arm v_(bold f)>,
0<=P_d^arm<=I.                                      (1.1)
```

This is not a newly declared Gram model.  If
`Gamma_d(a_(0,1),...,a_(1,t))` denotes the chronological coefficient
before flattening, then

```text
G_d(bold e,bold f)
 =Gamma_d(e_1,...,e_t,f_1,...,f_t).                 (1.2)
```

Setting `bold f=bold e` proves (0.1).  Thus each of the `t` source edges
appears in exactly two physical roles, `(0,i)` and `(1,i)`.  There are
`R=2t` role edges and `2R=4t` labelled endpoint occurrences, but at most
`R=2t` distinct source words.

The protected Gram typing is essential for two reasons.

- It makes every diagonal coefficient
  `G_d(bold e,bold e)=||K_dv_(bold e)||^2` nonnegative.
- It requires the corresponding roles in the two arms to use the
  identical/conjugate payload.  Unrelated arm payloads would give a
  bilinear coefficient, not the norm square used below.

The R-478 physical arity is `R`, not the arm length `t` and not the number
`2R` of endpoint occurrences.  Its first uncontrolled source statistic
would have `2R` *distinct* source words.  Equation (0.1) has at most `R`,
so it lies strictly inside the certified moment range.

---

## 2. Independent incidence and exponent derivation

For a tuple `bold e=(e_1,...,e_t)`, let `V` be the union of its endpoints.
In the physical order-`R` coefficient (0.1), define

```text
v=|V|,
d_a=#{physical role edges containing a}.
```

Each arm edge is duplicated, so

```text
2<=v<=2t=R,
d_a is even,
sum_(a in V)d_a=4t=2R.                              (2.1)
```

R-478 Section 5 first bounds the *raw* aggregate of one fixed incidence
pattern and only afterwards multiplies by `M^(-R/2)`.  With `q` the number
of scalarized full-degree vertices, its bound is

```text
C N^((v+q)/2).                                      (2.2)
```

There can be at most two vertices of degree `R`.  This gives three cases.

### 2.1 No full-degree vertex

Here `q=0`, and (2.2) is at most

```text
C N^(v/2)<=C N^(R/2)=C N^t.                        (2.3)
```

### 2.2 One full-degree vertex

If `a` lies in all `R` physical role edges, then it lies in both copies of
each protected edge.  Hence

```text
e_i={a,b_i},       i=1,...,t.
```

There are at most `t` distinct vertices among the `b_i`, so the duplicated
geometry improves the generic R-478 bound from `v<=R+1` to

```text
v<=t+1.                                             (2.4)
```

The raw exponent is therefore

```text
(v+1)/2<=(t+2)/2<=t              (t>=2).            (2.5)
```

### 2.3 Two full-degree vertices

If both `a` and `b` occur in every physical role edge, every two-point edge
must equal `{a,b}`.  Thus `v=2`; scalarizing both vertices gives the raw
bound `C N^2`, which is `O(N^t)` for `t>=3`.

Only finitely many labelled incidence patterns occur at fixed `R`.  For
each pattern, the actual summands are nonnegative by (1.1).  Therefore

```text
abs(sum_pattern G_d(bold e,bold e))
 =sum_pattern G_d(bold e,bold e).                   (2.6)
```

This is exactly where positivity removes the cancellation concern.  R-478
does not give a termwise bound; it bounds the complete unweighted pattern
aggregate.  Equation (2.6) converts that aggregate estimate into a trace
estimate without inserting absolute values inside a signed sum.

Summing the finite pattern list proves the first inequality in (0.2).  For
`d>=1`, `N>=2` and

```text
M=N(N-1)/2>=N^2/4,
```

so `N^t<=2^tM^(t/2)`, proving the second inequality.

---

## 3. Payload uniformity and the corrected constant

R-478's multilinear uniform-boundedness argument is uniform in bounded
centered one-cell functions *inside a fixed selected hierarchy*.  Its
independent R-482 audit explicitly records that the resulting operator
constant may depend on that hierarchy.  Consequently the honest notation
is

```text
C=C(mathcal H,R,K,B),                               (3.1)
```

where `mathcal H` includes the fixed selected row hierarchy and finite cut
data.  This is fully adequate: only uniformity in `d` is needed.

R-733 Section 2 expands each symmetric pair payload into at most a fixed
number of polarized elementary tensors, with fixed coefficient `ell1` mass
and factor `L-infinity` bounds.  The raw R-478 estimate (2.2) is uniform in
the chosen factors; the finite expansion changes only the constant in
(3.1).  Payloads may change after a depth is completed, but not with the
active row parameter whose ordinary limit is then being taken.

Only this R-478 uniformity portion of R-733 is used in the trace theorem.
The R-506/R-516 complete-injective endpoint and its lower/upper response
logic do not occur.  In particular, calling the result an R-733 extension
does not make the proof circular.

The projective qualification is binding.  R-478's source-line formula is
written for products of one-cell factors and finite polarization.  R-733
extends it to a uniformly finite/projectively summable class.  Neither
report supplies a raw `O(N^t)` trace estimate for an arbitrary bounded pure
two-cell kernel with unbounded or infinite projective complexity.  The
corrected primary no longer claims that extension.

---

## 4. Internally injective diagonal

If `bold e` has `2t=R` distinct endpoints, then the physical diagonal has
exactly `R` distinct source words and every source degree equals two.
R-478's exact `v=R` dichotomy says that its coefficient vanishes unless
those words form one complete coordinate-axis line in `[R]^d`.

There are exactly

```text
d R^(d-1)=dN/R                                      (4.1)
```

such lines.  On a fixed `R`-point line, the number of labelled ordered
`t`-tuples of unordered edges covering all vertices exactly once is

```text
R!/2^t.                                             (4.2)
```

For normalized role payloads, (1.1) gives each diagonal at most one.  With
uniformly bounded nonnormalized projective payloads, the same statement
holds with a fixed multiplicative constant.  Hence

```text
A_pair^arm-inj<=C_R dR^(d-1)R!/2^t=O_R(dN).         (4.3)
```

This is a raw trace estimate.  It is compatible with a nonzero off-diagonal
flat square because the latter sums `G_d(bold e,bold f)` over many
`bold e!=bold f` entries.

Again no R-516 endpoint is used: (4.3) follows from exact R-478 axis support
and counting alone.

---

## 5. No circularity with the desired reader or endpoint

The logical order of the corrected route is

```text
actual R-519 physical Gram provenance
 -> trace upper (0.2);                              proved here

same compiler + a bounded inherited flat reader
 -> positive arm square;                            conditional R-756/R-757

physical collision removal + CI endpoint
 -> contradiction;                                 conditional R-478/R-516

actual DER mark -> that inherited flat reader;      OPEN.
```

The trace proof uses only the already certified moment range through
`2R-1`, even though its diagonal actually has only `v<=R`.  It never uses
the desired response to bound a trace, never assumes the reader exists,
and never invokes CI decay.  Conversely, an abstract positive contraction
can have trace as large as `M^t`; the one-`T` identity (1.2) cannot be
deleted from the first arrow.

---

## 6. Exact proper-face Markov selector

Let the `t` remote role blocks contain independent fair bits/signs
`x_(i,e)`, `e in E`, and reveal at the anchor

```text
B_e=product_(i=1)^t x_(i,e),       e in S,
|S|=L=floor(sqrt(M)).                              (6.1)
```

In Walsh notation, the anchor code is

```text
C_S={(a,...,a):supp(a) subset S}.                  (6.2)
```

Projection of `C_S` onto any one role block is injective.  Therefore no
nonzero anchor character can be supported on a proper set of remote role
blocks: the anchor and every proper remote face are exactly independent.

For the relative two-arm square over the anchor, the joint Fourier support
is

```text
Delta C_S={(c,c):c in C_S}.                         (6.3)
```

Deleting any one of the `2t` physical role blocks forces the corresponding
coordinate of `c` to be zero.  Injectivity of the singleton projection then
forces `c=0`.  Thus every full deleted-square proper role face is exactly
product, not merely asymptotically product.

For

```text
v_(bold e)=product_i x_(i,e_i),
Kf=E(f|B),
```

the character of `v_(bold e)` lies in (6.2) iff

```text
e_1=...=e_t=e in S.                                 (6.4)
```

Consequently

```text
G(bold e,bold f)
 =1_(bold e=bold f=(e,...,e), e in S).              (6.5)
```

Every partial diagonal release therefore has raw trace `L`; all
`lambda_k=1`, and the exact R-755 normalization gives

```text
Q_pair/Q_all=M^(-(t-1)/2).                          (6.6)
```

The vertex-derived variant is also sound.  On a matching, the edge
incidence vectors are disjoint and linearly independent; a sum of two or
more has Hamming weight at least four, so it cannot equal another edge
incidence vector.  Hence (6.4)--(6.6) remain true even with all ambient
cycle relations present.

---

## 7. Collision and origin firewalls for the selector

The selector does **not** produce a legal arm-injective lower trace.  Every
survivor in (6.4) uses one edge in all `t` roles, so for `t>=2`

```text
sum_(bold e: |union_i e_i|=2t)G(bold e,bold e)=0.   (7.1)
```

This is consistent with the much stronger `O(dN)` upper bound (4.3).  Its
purpose is narrower: exact proper faces, conditional expectation, and a
critical all-equal trace do not by themselves imply collision-permitting
diagonal spread.

The stationary lift conditions on the invariant factor generated by all
time translates of the revealed parities.  It is an honest invariant
conditional expectation and retains the Fourier identities.  But its role
tracks and depth blocks are independently installed coordinates.  They are
not the persistent cells and powers of one fixed payload in the recursive
off-diagonal graph hierarchy that supplies (1.2).  The Bernoulli marginal
is mixing of all orders.  Thus neither (0.1) nor a bad graph row follows.

---

## 8. Previsible rate acceleration

For a fixed completed depth and a finite family of continuity-set tests,
ordinary weak convergence is simultaneous after taking the maximum of
finitely many thresholds.  Recursively selecting each finite hierarchy
axis therefore makes those errors smaller than any prescribed
`epsilon_d`, while also imposing any finite signed-gap threshold.

This validates the primary's conclusion for a **previsible finite**
catalogue, including its finite atom list.  It does not apply to a mark or
nonlinear label chosen from the completed future of the same active row;
that would be a moving-test interchange.  Nor can a rate lemma rule out the
selector above, whose proper-face error is exactly zero.

---

## 9. Reproducibility and final scope

The independent checker:

1. pins the corrected primary/checker and all cited R-478/R-482/R-519/R-733
   snapshots;
2. exhausts duplicated-edge incidence patterns and the full-degree
   geometry;
3. verifies every raw exponent and the exact `N^t` to `M^(t/2)` conversion;
4. enumerates axis lines and labelled perfect matchings;
5. directly enumerates a finite relative-square probability law and checks
   every deleted-one-role face is uniform product;
6. reconstructs the conditional-expectation Gram, partial-release traces,
   and the zero arm-injective trace;
7. verifies the vertex-matching code and the origin/scope markers.

Final status:

```text
origin-critical protected trace upper;              PROVED
arm-injective protected Gram diagonal O(dN);         PROVED
previsible finite-catalogue rate acceleration;       PROVED
soft exact proper-face diagonal-spread implication;  FALSE
actual marked graph lower frame / inherited reader;  OPEN
multiple-mixing theorem or graph counterexample;     NOT CLAIMED
```
