# R-757: collision retention after the protected global reader

## 0. Verdict

Work only **after** the following data have already been supplied on one
completed protected R-519 compiler:

1. the full Cartesian pair-address vectors are the orthonormal family

   ```text
   (v_(bold e))_(bold e in E^t),       E=binom(W,2),
   |W|=N,                              |E|=M=binom(N,2);       (0.1)
   ```

2. `h_(bold e)=K v_(bold e)` for one contraction `K` on that same
   compiler;
3. for

   ```text
   u=M^(-t/2)sum_(bold e in E^t)v_(bold e)             (0.2)
   ```

   there is a same-compiler reader `y` with

   ```text
   ||y||^2<=B,             |<y,Ku>|>=rho>0;            (0.3)
   ```

4. the protected trace has the R-756 upper scale

   ```text
   A_0=sum_(bold e in E^t)||K v_(bold e)||^2
      <=C M^(t/2).                                    (0.4)
   ```

These are assumptions here.  In particular this report proves neither
`G_PSD-identification`, `G_diagonal-spread`, nor the inherited-reader axiom
which gives (0.3).

For the later physical handoff, add one further, genuinely origin-sensitive
premise.  The Gram field

```text
G(bold e,bold f)=<K v_(bold e),K v_(bold f)>          (0.4a)
```

must be the actual protected R-519 coefficient field of the same completed
literal hierarchy, so that `K^*K=P_d^arm`, with its role pair payloads either
fixed and bounded or lying in one uniformly bounded finite cell-projective
class of R-733.  An abstract contraction with the same trace, or a
depth-dependent payload of unbounded projective complexity, does not satisfy
this premise.  Neither `K` nor the reader `y` is itself inserted as a payload
in R-478/R-516.

Under these assumptions, deleting every arm tuple with coincident word
endpoints costs only `O_t(N^(-1/2))` in reader response.  If `A` is the set
of labelled `t`-tuples of edges with all `2t` endpoints distinct and

```text
u_A=M^(-t/2)sum_(bold e in A)v_(bold e),              (0.5)
```

then

```text
|<y,Ku_A>|
 >=rho-sqrt(B delta_(N,t)),                           (0.6)

delta_(N,t)=1-(N)_(2t)/[N(N-1)]^t
 <=binom(t,2)(2N-3)/M=O_t(N^(-1)).                   (0.7)
```

Put

```text
rho_A(N,t)=[rho-sqrt(B delta_(N,t))]_+.              (0.7a)
```

The surviving trace only decreases.  Consequently, whenever `A_A>0`, the
retained R-756-form response-to-trace quotient stays bounded below:

```text
||sum_(bold e in A)h_(bold e)||^2
---------------------------------
       M^(t/2) A_A

 >=rho_A(N,t)^2/(BC),                                (0.8)

A_A=sum_(bold e in A)||h_(bold e)||^2.               (0.9)
```

For large `N`, the right side is at least `rho^2/(4BC)`.

Under the additional origin premise (0.4a), R-478 then removes the remaining
collisions **between** the two arms.  The positive square `||Ku_A||^2`
differs by `o(1)` from the complete-injective `4t`-endpoint coefficient.
R-506/R-516, uniformly in the registered R-733 payload class, make that CI
coefficient tend to zero.  Thus (0.3) conditionally closes the
collision-retention gate; it leaves no additional square-root loss.

R-730 and R-742 provide a useful arithmetic check, but they are not the
source of (0.6).  R-730 makes all word times distinct and bounds every
exact signed gap fibre by `N`.  R-742 shows that even the optional stronger
deletion of tuples containing two equal exact edge gaps has vanishing flat
cost.  The registered CI endpoint, however, requires distinct source
addresses, not distinct gap values.  Disjoint edges with the same gap are
legal and need not be removed.

The conclusion is conditional on the protected address isometry,
contraction, bounded reader, and physical R-478 provenance.  Trace scale
and a PSD matrix alone do not imply it.  A rank-one PSD stress can put the
whole response on the bad tuples while satisfying (0.4); its synthesis has
operator norm larger than one and is therefore excluded precisely by the
contraction hypothesis.

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. Typed setup and the two collision masks

Fix an amplified even arity

```text
R=2t>=6.                                               (1.1)
```

At completed hierarchy depth `d`, let

```text
W=[R]^d,        N=R^d,        E=binom(W,2),
M=|E|=N(N-1)/2,              F=E^t.                  (1.2)
```

For `bold e=(e_1,...,e_t)`, write

```text
V(bold e)=union_(i<=t)e_i.                            (1.3)
```

There are two different masks.

* The **internal arm mask** is

  ```text
  A={bold e in F:|V(bold e)|=2t}.                    (1.4)
  ```

  It removes repeated word endpoints among the `t` edges in one arm.

* The **complete-injective two-arm mask** retains `(bold e,bold f)` with

  ```text
  bold e,bold f in A,
  V(bold e) intersect V(bold f)=emptyset.            (1.5)
  ```

  It has `4t=2R` distinct source addresses.  The complement of (1.5)
  inside `A times A` is the cross-arm collision aggregate killed by
  R-478.

This distinction matters.  The internal mask can be inserted directly in
the Hilbert flat by a small-norm projection.  The cross-arm mask is not
positive: it deletes the Gram diagonal and cannot be inserted into a
square by contraction alone.  Its removal uses the registered physical
collision theorem.

The orthonormality in (0.1) is the protected R-519/R-733 pair-address
isometry.  It is not inferred here from pairwise mixing at one finite
same-`T` row.  At a completed hierarchy node it is exact because distinct
pure two-cell address copies have a proper persistent marginal, and tensor
products across the protected arm give the displayed orthonormal family.

R-730 chooses the word times

```text
s_w=sum_(j<=d)p_(w_j)(m_j),                           (1.6)
```

on one recursively separated hierarchy and proves that they are distinct.
Thus equality of word endpoints in (1.4)--(1.5) is also equality of the
corresponding physical times.  Equality of the differences
`|s_v-s_u|`, by contrast, need not mean equality of the edges `{u,v}`.

---

## 2. Exact internal-collision count

### Lemma 2.1 (good and bad tuple counts)

For `N>=2t`,

```text
|A|=(N)_(2t)/2^t,                                    (2.1)

|F|-|A|
 <=binom(t,2)(2N-3)M^(t-1).                         (2.2)
```

Consequently

```text
delta_(N,t):=(|F|-|A|)/M^t
 =1-(N)_(2t)/[N(N-1)]^t
 <=binom(t,2)(2N-3)/M.                              (2.3)
```

#### Proof

Choose and order `2t` distinct endpoints and then forget the orientation
inside each of the `t` labelled edges.  This gives (2.1).

For (2.2), if a tuple is bad, some pair of role edges intersects.  After
choosing the first edge, exactly

```text
M-binom(N-2,2)=2N-3                                 (2.4)
```

unordered edges meet it; this count includes the edge itself.  Choose the
two roles in `binom(t,2)` ways and leave every other role edge arbitrary.
The union bound gives (2.2).  Divide by `M^t` and use (2.1) for the exact
identity in (2.3).  QED.

For fixed `t`, (2.3) is `O_t(N^(-1))`.  Notice the critical scale: the
absolute bad count is of order `N M^(t-1)=Theta_t(N^(2t-1))`, much larger
than `M^(t/2)=Theta_t(N^t)` when `t>=2`.  Therefore comparing the number of
bad labels with the trace scale (0.4) proves nothing.  What matters is the
**squared flat mass** `(|F|-|A|)/M^t` in the orthonormal address space.

### Theorem 2.2 (reader and trace retention)

Assume (0.1)--(0.4).  Then (0.6) holds, the denominator-free bound (2.12)
below holds, and (0.8) holds whenever `A_A>0`.  In particular, once

```text
delta_(N,t)<=rho^2/(4B),                             (2.5)
```

the internally injective flat has response at least `rho/2`, normalized
positive square at least `rho^2/(4B)`, and response-to-trace quotient at
least `rho^2/(4BC)`.

#### Proof

Orthonormality gives the exact identity

```text
||u-u_A||^2=(|F|-|A|)/M^t=delta_(N,t).              (2.6)
```

Since `K` is a contraction and `||y||<=sqrt(B)`,

```text
|<y,K(u-u_A)>|<=sqrt(B delta_(N,t)).                 (2.7)
```

The reverse triangle inequality with (0.3) proves (0.6).  Also

```text
||Ku_A||^2
 >=|<y,Ku_A>|^2/||y||^2
 >=rho_A(N,t)^2/B.                                  (2.8)
```

Deleting diagonal labels cannot increase the trace, so

```text
A_A<=A_0<=C M^(t/2).                                (2.9)
```

Finally

```text
sum_(bold e in A)h_(bold e)=M^(t/2)Ku_A.            (2.10)
```

If `A_A>0`, insert (2.8)--(2.10) into the left side of (0.8).  Its numerator
is at least

```text
M^t rho_A(N,t)^2/B,                                 (2.11)
```

whereas its denominator is at most `C M^t`.  This proves (0.8).  If the
denominator vanishes, the quotient is left undefined; the denominator-free
statement remains valid.  Under (2.5), (0.6) gives a nonzero response, hence
`A_A>0`, so the asserted large-`N` quotient has no zero-denominator case.
QED.

Theorem 2.2 uses only the reader budget, the protected address isometry and
the contraction.  Positivity of the Gram is implicit in `G=K^*K`, but
positivity alone is not used as a substitute for (2.6).

The denominator-free form, which is the one passed to the physical
collision endpoint, is simply

```text
U_A:=M^(-t)||sum_(bold e in A)h_(bold e)||^2
    =||Ku_A||^2
    >=rho_A(N,t)^2/B.                                (2.12)
```

Thus deletion preserves the same reader response before any division by a
possibly small retained trace.  Equation (0.8) is an additional normalized
ratio consequence of (2.12) and the trace **upper** bound; it is not needed
to define the surviving positive square.

### 2.1 Exact unit-address normalization

The factor in (0.2), (0.5), and (2.12) is exactly `M^(-t/2)`, not merely
an asymptotic `N^(-t)`.  That exact choice is why the squared deleted mass
in (2.6) is the literal fraction of bad labels.

R-519 sometimes writes the physical arm vector with its fixed payload
variance included:

```text
x_A=(2 sigma^2/N)^t sum_(bold e in A)v_(bold e)
   =c_N^t u_A,                                       (2.13)

c_N=(2 sigma^2/N)sqrt(M)
   =sqrt(2) sigma^2 sqrt(1-1/N).                     (2.14)
```

Thus

```text
<x_A,P^arm x_A>=c_N^(2t) U_A.                       (2.15)
```

For one fixed nonzero payload, `c_N` is bounded above and away from zero for
all sufficiently large `N` (and `sigma^2=1` under unit normalization).  The
physical R-519 coefficient therefore retains the same positive constant,
multiplied by the explicit factor in (2.15).  With role-dependent normalized
payloads the same calculation gives the corresponding fixed product of
role factors.  R-478 sees the physical row arity `R=2t`, not the arm length
`t`, and uses the stripped critical normalization
`M^(-R/2)=M^(-t)`; inserting or removing the fixed factor `c_N^(2t)` does
not alter its `o(1)` collision conclusion.  No hidden replacement of `M`
by `N^2/2` is made in the proof.

---

## 3. Exact-gap coincidences: what R-730 and R-742 add

For an unordered word edge choose its positive physical gap and put

```text
n_g=#{e={u,v} in E:|s_v-s_u|=g},       g>0.          (3.1)
```

R-730 gives

```text
n_g<=N,                 sum_(g>0)n_g=M.             (3.2)
```

Let

```text
mathcal E_d=sum_(g in Z)
 #{(u,v):s_v-s_u=g}^2                               (3.3)
```

be the R-742 additive energy.  Since the word times are distinct,

```text
mathcal E_d=N^2+2sum_(g>0)n_g^2.                    (3.4)
```

For the R-730 scales, R-742 proves

```text
mathcal E_d<=N^3 theta_R^d,
theta_R=1-1/R+1/R^2<1.                              (3.5)
```

### Lemma 3.1 (optional equal-gap deletion)

The fraction of tuples in `F` for which two role edges have the same exact
positive gap is at most

```text
epsilon_gap
 <=binom(t,2) [sum_(g>0)n_g^2]/M^2                 (3.6)

 <=binom(t,2) N/M                                  (R-730)     (3.7)

 <=binom(t,2) N^3 theta_R^d/(2M^2).                (R-742)     (3.8)
```

Hence `epsilon_gap=O_t(N^(-1))` already by R-730, and R-742 sharpens this
to `O_t(theta_R^d/N)`.

#### Proof

For a fixed pair of roles, the number of ordered choices of two edges with
equal gap is `sum_g n_g^2`; the other `t-2` edges are arbitrary.  Sum over
the role pair and divide by `M^t` to obtain (3.6).  Equations (3.2) and
(3.4)--(3.5) give (3.7)--(3.8).  QED.

By the same orthonormal-flat and contraction argument, one may delete both
endpoint coincidences and repeated exact gaps at reader cost at most

```text
sqrt(B[delta_(N,t)+epsilon_gap]).                    (3.9)
```

This is an optional strengthening only.  The R-478/R-516 CI endpoint is
indexed by distinct source words.  It permits two disjoint edge translates
to have the same exact gap, so (3.6) is not part of the registered closure.

There is also a quantifier firewall.  R-742 controls the matched additive
energy of the R-730 word polynomial.  It does not bound an arbitrary
entrywise collision mask applied after `K`, and it does not make a growing
same-`T` family orthogonal before the hierarchy limit.  In Theorem 2.2 it
can count an optional subset only because the protected address vectors are
already orthonormal and `K` is already contractive.

---

## 4. From the retained square to the registered CI endpoint

Let

```text
G(bold e,bold f)
 =<K v_(bold e),K v_(bold f)>                       (4.1)
```

be the actual physical R-519 protected Gram.  Define

```text
U_A=||Ku_A||^2
    =M^(-t)sum_(bold e,bold f in A)G(bold e,bold f), (4.2)

D_CI=M^(-t)
 sum_(bold e,bold f in A,
      V(bold e) intersect V(bold f)=emptyset)
 G(bold e,bold f).                                  (4.3)
```

Theorem 2.2 gives

```text
liminf U_A>=rho^2/(4B)>0.                           (4.4)
```

after discarding finitely many depths.

Every term of `U_A-D_CI` has internally injective arms but a collision
between them.  Its `R=2t` role edges therefore use fewer than

```text
2R=4t                                                (4.5)
```

distinct source addresses.  Conversely every term in (4.3) has exactly
`4t` addresses.  The normalization in (4.2)--(4.3) is

```text
M^(-t)=M^(-R/2),                                    (4.6)
```

which is exactly the R-478 critical pair normalization.  Decomposing the
finite mask by its source-incidence pattern and applying R-478 gives

```text
U_A-D_CI=o(1).                                      (4.7)
```

This restriction is legal for a specific reason: internal injectivity of
each arm and cross-arm noninjectivity are properties of the labelled
source-incidence pattern itself.  Hence `U_A-D_CI` is a finite union, at
fixed `R`, of the complete incidence-pattern catalogues estimated in the
proof of R-478.  No arbitrary subset of one pattern and no entrywise
`K`-dependent mask is being passed to R-478.

For payloads allowed to vary with completed depth, (4.7) uses precisely the
bounded finite cell-projective class and uniform operator form registered
in R-733.  The same restriction is required for (4.8).  It does not hold
for an arbitrary abstract PSD Gram with the same trace, an arbitrary
moving unit vector in the growing pair Hilbert space, or a payload selected
while an active row parameter is still tending to infinity.

The reader/mark is not commuted through the collision mask.  It is used
only in (2.8) to lower-bound the unmarked physical square `U_A`; after that
step it disappears.  R-478 and R-506/R-516 are applied to the entries of
the actual physical Gram (4.1), not to `y`, `K`, or a marked response.

R-506/R-516 give, for the complete-injective aggregate in that same
registered class,

```text
D_CI=o(1).                                          (4.8)
```

Equations (4.7)--(4.8) contradict (4.4).  Therefore the conditional chain
is complete:

```text
protected address isometry + contraction
+ same-compiler bounded-reader response
+ protected trace upper scale
 -> internally injective response and trace;                  PROVED

actual bounded-payload R-519 physical provenance
 -> cross-arm collision removal by R-478/R-733;                PROVED

registered complete-injective endpoint R-506/R-516/R-733
 -> zero;                                                       PROVED

all premises simultaneously obtained from the original DER mark
 -> contradiction.                                             CONDITIONAL
```

The last line is conditional because the earlier provenance gates are not
proved here.  In particular (4.7) must not be applied to a synthetic Gram
chosen only because it is PSD or Markov.

---

## 5. Sharp stresses and necessity of the hypotheses

### 5.1 The square-root loss is sharp but harmless for fixed response

Let `K=I` on the orthonormal address space and let

```text
y_bad=(|F|-|A|)^(-1/2)
      sum_(bold e in F minus A)v_(bold e).           (5.1)
```

Then `||y_bad||=1` and

```text
<y_bad,u>=sqrt(delta_(N,t)),
<y_bad,u_A>=0.                                      (5.2)
```

Thus the exponent `sqrt(delta)=Theta_t(N^(-1/2))` in (0.6) cannot be
improved using contraction and an `L2` reader budget alone.  This reader
moves with depth and its response tends to zero; it does not satisfy the
fixed `rho` premise and is not an inherited marked graph response.

The identity is a Markov operator on many concrete realizations, but (5.1)
is only a Hilbert-space sharpness witness.  No claim is made that this
moving reader belongs to the bounded marked compiler class.

### 5.2 Trace counting without contraction is false

Let `b=|F|-|A|` and, in a one-dimensional Hilbert target, set

```text
h_(bold e)=a                   for bold e in F minus A,
h_(bold e)=0                   for bold e in A,
a=M^(t/2)/b.                                          (5.3)
```

Then the rank-one Gram is PSD and

```text
M^(-t/2)sum_(bold e)h_(bold e)=1,                    (5.4)

A_0=sum_(bold e)|h_(bold e)|^2=M^t/b=1/delta_(N,t). (5.5)
```

For fixed `t>=2`, (5.5) is `O_t(N)`, hence is far below
`M^(t/2)=Theta_t(N^t)`, while deletion of the bad tuples removes the entire
response.  The synthesis map sending the orthonormal `v_(bold e)` to
(5.3) has squared operator norm `A_0`, which diverges.  It is not a
contraction and is not an R-519/Markov compiler.

This stress proves exactly that the inequality

```text
bad label count + trace scale -> retained response                 (5.6)
```

is false.  The valid theorem uses the flat projection norm before the
contraction.  The stress is an abstract PSD implication stress, not a
same-`T` joining, not a proper-product graph hierarchy, and not a
counterexample to multiple mixing.

### 5.3 Same-`T` finite-row firewall

At one uncompleted same-`T` row, many translated pair functions can have
large moving mutual correlations.  R-730 controls how often an exact gap
occurs, and R-742 controls one matched word-polynomial energy, but neither
gives a uniform Gram bound for an arbitrary moving payload family.  Thus
one may not replace the protected isometry (0.1) by the assertion that the
finite-row functions are "approximately orthogonal".

The proof here begins after the completed protected address compiler is
available.  This preserves the ordinary-limit chronology and avoids
promoting a finite arithmetic stress to a dynamical counterexample.

---

## 6. Exact handoff

The collision-retention gate after R-756 is therefore not an additional
open square-root-coherence problem.  Its exact status is

```text
R-756 same-compiler normalized-flat response rho>0
+ R-519 protected address isometry and contraction
+ trace A_0=O(M^(t/2))
 -> response survives internal endpoint deletion;              PROVED

R-730 exact gap multiplicity / R-742 additive energy
 -> optional equal-gap deletion has vanishing flat cost;        PROVED
                                                                  not needed

retained square + actual R-519 bounded-payload coefficient
 -> registered R-478/R-733 cross-arm collision deletion;        PROVED

retained CI coefficient
 -> R-506/R-516/R-733 decay;                                    PROVED

original DER mark
 -> all assumed protected response/provenance inputs;            OPEN
```

Thus, once the global inherited reader has genuinely been obtained in the
same protected compiler, collision deletion does not consume its positive
constant, provided that compiler also supplies the fixed or uniformly
finite-projective physical payload premise (0.4a).  The unresolved work
remains upstream: obtaining that reader and the protected physical Gram in
this registered payload class from the original marked one-`T` chronology.
