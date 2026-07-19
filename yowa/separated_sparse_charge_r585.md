# R-585: separated sparse multiples and the charge-geometry boundary

## 0. Question and verdict

This round tests whether the hypothesis omitted by the six-point stress in
R-578 is already decisive: every listed Laurent row has one fixed weight
and its internal gaps tend to infinity.

Write

```text
R=F_2[u,u^(-1)].
```

There are two exact conclusions.

1. Divisibility by a fixed nonunit `g` is finite congruence data.  After a
   sufficiently large modulus `M=M(g)`, independently moving the exponents
   by arbitrary multiples of `M` preserves the class of a sparse row in
   `R/(g)`.  It can therefore make all physical gaps arbitrarily large
   without changing any root or Hasse-jet charge.
2. There is a stationary mixing, locally finite, homogeneous row
   environment with deterministic pairwise-separated trinomial tail types,
   tail gcd `1+u+u^2`, full conditional insertion, one geometric end, and
   every monomial in the wired closure.  The displayed version uses a
   deterministic local backbone.  Locality is inessential: Section 3.4
   replaces it by two deterministic trinomials having arbitrarily large
   internal gaps.  What is essential in both versions is a probability-one
   row orbit.  It makes an unbounded family of fixed binomials finitely open
   and prevents exact coupling to a fair mixing spin law.  Thus this is a
   geometry/insertion stress, not a Rokhlin counterexample.

Consequently physical separation by itself does not repair the missing
absolute end frame in R-578.  A successful use of separation must involve
the exact spin/current origin strongly enough to exclude the local-backbone
mechanism, and then prove that the remaining soft current cannot reproduce
it at diverging insertion energy.

---

## 1. Fixed quotient algebras cannot see physical separation

Let `0 != g in F_2[u]` have nonzero constant term.  The standard finite-field
period argument, including a Frobenius power for repeated factors, gives an
integer `M>=1` such that

```text
g | (1+u^M).                                                (1.1)
```

### Lemma 1.1 (congruence lifting)

If `a_i,b_i in Z` and

```text
a_i=b_i mod M       for 1<=i<=r,                            (1.2)
```

then, in `R/(g)`,

```text
sum_i u^(a_i)=sum_i u^(b_i).                                (1.3)
```

In particular one of these sparse polynomials is divisible by `g` if and
only if the other is.

#### Proof

Laurent monomials are units modulo `g`.  Equation (1.1) says `u^M=1` in
the quotient.  Reduce each exponent difference in (1.2), also when it is
negative.  This gives (1.3).  QED.

### Corollary 1.2 (arbitrary separation of one charge circuit)

Suppose `sum_i u^(a_i)=0` in `R/(g)`.  Given `D`, choose distinct integers
`k_i` recursively so that

```text
b_i=a_i+Mk_i,
min_(i!=j)|b_i-b_j|>D.                                     (1.4)
```

Then `sum_i u^(b_i)` has the same weight (after avoiding the finitely many
collisions), is divisible by `g`, and has all internal gaps greater than
`D`.

This is not merely a squarefree-root observation.  Choosing `M` in (1.1)
already includes all repeated-root Hasse jets.  Equivalently, if a root
`alpha` has multiplicity `e`, the conditions

```text
sum_i binom(a_i,j) alpha^(a_i-j)=0,       0<=j<e,            (1.5)
```

are unchanged by the lift (1.4).

### The trinomial quotient

Put

```text
h=1+u+u^2.                                                  (1.6)
```

At a primitive cubic root `alpha`, a binary trinomial with distinct
monomials is divisible by `h` exactly when its three exponent residues
modulo three are `0,1,2` in some order.  Hence every

```text
1+u^(3a+1)+u^(3b+2)                                        (1.7)
```

is an `h`-multiple, no matter how large and unrelated `a,b` are.  Its
proper one- and two-term subrows are not `h`-multiples.  Thus even the
minimal three-element charge circuit survives arbitrary physical
separation.

---

## 2. An explicit tail of separated trinomials with gcd `h`

For `k>=1`, let

```text
A_k=3*4^k+1,
P_(2k)=1+u^(A_k)+u^(2A_k),
P_(2k+1)=1+u^(A_k)+u^(2A_k+3).                              (2.1)
```

Both rows have residues `0,1,2` modulo three, weight three, and minimum
gap at least `A_k`.  Moreover

```text
P_(2k)=h(u^(A_k)),
P_(2k)+P_(2k+1)=u^(2A_k)(1+u^3).                            (2.2)
```

Since `A_k` is coprime to three, the only common factor of
`h(u^(A_k))` and `1+u^3=(1+u)h` is `h`: a common root has order dividing
both `3A_k` and `3`, is not `1`, and both polynomials are squarefree at
the cubic roots.  Therefore

```text
gcd(P_(2k),P_(2k+1))=h.                                    (2.3)
```

Every tail contains a complete adjacent pair from (2.1), while every row
is divisible by `h`.  Thus every normalized tail gcd is exactly `h`.

The AP member has the short identity

```text
P_(2k)(1+u^(A_k))=1+u^(3A_k),                              (2.4)
```

whereas no conclusion about the probability of this two-row current is
licensed when the insertion parameter of the moving type tends to zero.
Persistent spin response can be carried by other open rows.

---

## 3. A separated homogeneous one-end stress

This construction is intentionally a bond/row environment only.

For every `t in Z` open the local row

```text
u^t h.                                                       (3.1)
```

For `k>=1`, independently open every translate of both rows in the `k`th
pair (2.1), with

```text
p_(2k)=p_(2k+1)=2^(-k-3).                                  (3.2)
```

All coordinates `(t,j)` are independent.  The deterministic coordinates
(3.1) do not affect mixing of the Bernoulli shift on the remaining array.

### Proposition 3.1 (stationarity, mixing, insertion, local finiteness)

The row environment is stationary and mixing under `t -> t+1`.  For every
tail edge, its conditional probability given every other edge indicator is
exactly `p_j`; for a backbone edge it is one.  Every integer vertex is
incident to only finitely many open rows almost surely.

#### Proof

The environment is a countable product Bernoulli shift with constant extra
coordinates.  A vertex has three possible incident translates of each
tail type, so

```text
sum_j P(vertex is incident to a type-j row)<=3 sum_j p_j<infinity.  (3.3)
```

Borel--Cantelli gives local finiteness.  The conditional insertion statement
is literal independence.  QED.

### Proposition 3.2 (one end)

The incidence graph of the open hypergraph is connected and has exactly
one end almost surely.

#### Proof

The local rows (3.1) connect the integer line, so the graph is connected.
Delete a finite vertex set contained in `[-R,R]`.  The local backbone has
only two infinite remnants, a left and a right ray.

Let a tail row have support `{0,a_j,b_j}`, with
`0<a_j<b_j` and both gaps comparable to `4^k` for its pair index `k`.
There are at least

```text
N_(j,R)>=min(a_j,b_j-a_j)-2R-2                           (3.4)
```

translations for which the first two vertices lie to the left of `-R`
and the last lies to the right of `R`, or the first lies left and the last
two lie right.  All its vertices then avoid the deleted interval.  For the
subsequence (2.1), `N_(j,R)>=c4^k` for large `k`, whereas (3.2) is
`2^(-k-3)`.  Thus `p_jN_(j,R)>=c'2^k`, and

```text
P(no type-k bridge across [-R,R])<=exp(-c 2^k).             (3.5)
```

The failure probabilities are summable.  Borel--Cantelli, followed by a
countable intersection over `R`, supplies bridges outside every deleted
finite set.  Hence its left and right infinite remnants belong to one
component; all other remnants are finite.  There is exactly one end.  QED.

Here is the incidence-node detail implicit in that argument.  An arbitrary
finite deletion may contain both physical vertices and row vertices.  By
local finiteness, it is contained in a finite cut `C_R` consisting of the
physical interval `[-R,R]`, every open row vertex incident to that interval,
and the finitely many additionally deleted row vertices and their physical
endpoints; enlarge `R` once more to contain those endpoints.  The bridges
counted in (3.4) have every endpoint outside `[-R,R]`, so their row vertices
do not belong to `C_R`.  The surviving local rows connect the two outer
rays, and every remaining row vertex is attached to one of those rays.
Thus the complement of `C_R` has one infinite component.  Passing back to
the smaller original deletion cannot create a second infinite component:
only finitely many finite-degree vertices are restored.  This proves the
end statement for the actual incidence graph, not only for its physical
1-skeleton.

### Proposition 3.3 (all monomials are wired)

Let `W_fin` and `W_w` be the finite and wired row spaces of an open
configuration.  Then

```text
u^t in W_w       for every t in Z.                           (3.6)
```

#### Proof

The deterministic backbone gives

```text
h(1+u)=1+u^3,
h(1+u)sum_(q=0)^(K-1)u^(3q)=1+u^(3K).                      (3.7)
```

After translation, (3.7) is a finite current whose boundary inside any
fixed window is the single prescribed monomial once `K` is large.  This is
exactly wired membership.  QED.

The attainable `h`-charge channel is therefore all of
`R/(h) ~= F_4`.  Physical separation of every tail type has neither chosen
an absolute point in this channel nor reduced its dimension.

### 3.4 The local backbone can be made sparse

The word “local” in (3.1) is not the operative defect.  Fix an arbitrarily
large integer `C` and put

```text
a=6C+1,             b=a+6,
H_a=h(u^a)=1+u^a+u^(2a),
H_b=h(u^b)=1+u^b+u^(2b).                                 (3.8)
```

Open every translate of `H_a` and `H_b` deterministically, and keep the
independent tail rows (2.1)--(3.2).  Both deterministic types are
trinomials with arbitrarily large internal gaps.  Since
`gcd(a,b)=gcd(a,6)=1`, their physical 1-skeleton contains the Cayley graph
of `Z` generated by `a,b` and is connected.  A fixed Bezout word in
`+/-a,+/-b` joining `0` to `1` has bounded partial sums, so sufficiently
far translates of that word join consecutive vertices on either outer ray
without meeting a prescribed finite interval.  Thus this deterministic
finite-range backbone has two ends.  The random bridges in (3.4)--(3.5)
join those two rays after every finite incidence-graph deletion, and the
same one-end proof applies.

The wired identity is now

```text
H_a(1+u^a)sum_(q=0)^(K-1)u^(3aq)=1+u^(3aK).             (3.9)
```

Thus every monomial is still wired.  This replacement removes every short
deterministic row but does not make the construction soft: the
probability-one orbit of `H_a` makes all binomials `1+u^(3aK)` finitely
open.  It therefore has exactly the same ES obstruction as Section 4.

---

## 4. Why this is not an ES/spin counterexample

The backbone supplies, with probability one,

```text
1+u^(3K) in W_fin       for every K.                         (4.1)
```

Under the exact Edwards--Sokal identity this would give

```text
E(X_0X_(3K)|eta)=1,
E X_0X_(3K)=1,                                              (4.2)
```

which contradicts centered twofold mixing.  Equivalently, the local hard
constraints `X_tX_(t+1)X_(t+2)=1` generate a finite periodic sector.

For the sparse replacement (3.8), (3.9) instead gives
`1+u^(3aK) in W_fin` for every `K`; it forces the same nondecaying pair
correlations along the unbounded lags `3aK`.  Hence exact ES excludes every
deterministic nonmonomial row orbit, not merely a short `h` orbit: after
monomial normalization such a row divides some `1+u^M`, and concatenating
its translated certificate gives `1+u^(MK)` for every `K`.

Thus the construction verifies only the proposed geometric inference:

```text
stationary mixing row law
+ deterministic homogeneous separated tail catalog
+ full-other-indicator insertion
+ local finiteness
+ one end
+ full nonunit charge channel
```

does not force an absolute charge frame.  The exact fair-spin ES origin
forbids both the local backbone and its sparse deterministic replacement.
Replacing it by soft tail currents while keeping a persistent top spin
coefficient is precisely the unresolved compatibility, not a routine
modification of this stress.

---

## 5. Consequences for the route

The separated common-divisor route now splits into three logically distinct
statements.

1. **Finite charge algebra.**  Separation contributes no information at
   all beyond a congruence lift, by Lemma 1.1.
2. **Random geometry.**  Even trinomials with gaps tending to infinity can
   coexist with homogeneous insertion, one end, and a full `F_4` wired
   channel.  The hard prefix can itself consist only of arbitrarily sparse
   trinomials; its deterministic status, rather than its locality, is
   exactly visible to ES.
3. **Origin-specific remaining target.**  One would need to prove that in
   the actual fair-spin ES law the soft, vanishing-prefix replacement of
   the backbone either creates a uniformly positive remote binomial event
   or selects a nonconstant finite charge frame.  Neither conclusion follows
   from fixed weight, congruence/Hasse data, insertion, or one-endedness.

The exact theorem that survives this round is therefore negative but useful:
any future charge proof must use a quantitative coupling between persistent
spin response and the energy of the rows that perform one-end reconnection.
Pure sparse-polynomial classification cannot supply it.

## 6. Verification artifact

`verify_r585_separated_sparse_charge.py` checks:

* binary polynomial divisibility and the pair gcd identity (2.3);
* fixed weight and diverging internal gaps;
* every tested tail gcd;
* the local wired identity (3.7);
* the bridge-count lower bound and summability schedules;
* congruence lifting for repeated-root sample moduli.

No infinite mixing, Borel--Cantelli, or ES conclusion is inferred from the
finite checker; those are proved above.

**Status:** the physical-separation-only strengthening is blocked by an
exact homogeneous one-end stress.  No multiple-mixing descent is claimed.
