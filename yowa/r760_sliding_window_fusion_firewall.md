# R-760G: sliding-window endpoint fusion and the natural-prefix firewall

## 0. Verdict

Near-full canonical prefix decoders do not supply the missing tight endpoint
fusion.  There is an exact transport identity on the actual R-749 hierarchy
faces.  If a depth-`k` label `L` is lifted to depth `n`, then

```text
E(v_n|L)=r^(-(n-k)/2)iota_(k,n)E(v_k|L),
||E(v_n|L)||_2^2=r^(-(n-k))||E(v_k|L)||_2^2.       (0.1)
```

Consequently, if a prefix decoder at current depth `d` retains a fixed
positive energy, then its prefix depth satisfies the sharp bound

```text
k_d>=d-O(1).                                       (0.2)
```

But after that decoder is frozen, carrying it from depth `d` to any later
depth `n` multiplies its old response by exactly `r^(-(n-d))`.  The
canonical sliding-window response table therefore has

```text
ell_d=current response,                            (0.3)
```

not `ell_d->0`.

This does not undo R-760E.  R-760E obtains `ell_j->0` for the actual endpoint
arrays by appending every old array to each new finite rectangular
diagonalization.  Those rectangles are rebuilt cofinally from their first
level and have no known uniformly tight natural-prefix marginals.  Route G
shows that replacing this rebuilt construction by a canonical near-full
window gives the opposite half of the problem: compact label states, but
loss of the old response.  No registered operation combines the two halves.

Four proposed compactifications close negatively as soft implications.

1. A projectively coherent decoder with a fixed finite state or fixed finite
   state window has bounded `L2` rank.  The actual nested flat flag has Gram
   kernel `r^(-|i-j|/2)`, and a trace bound permits positive decoding at only
   finitely many depths in any fixed finite-rank field.
2. Finite-depth reversal does not commute with the natural prefix maps.  It
   constructs a suffix inverse system and reverses the ordered endpoint
   chronology.
3. The linear tail of the actual flat flag is zero.  A nonlinear tail field
   retaining the response would be a new source-adaptation hypothesis, not
   a consequence of the endpoint laws.
4. Fixed blocking only replaces `r` by `r^b`; every later block still erases
   an old window by the exact factor `r^(-b)`.  Right-anchored sliding blocks
   are not projectively nested.

Level sorting is also not a loophole.  The current finite flat scalar is
indeed invariant under a simultaneous permutation of its levels.  Sorting
therefore preserves the current `K_d`.  It does not preserve the natural old
response `K_j o pi_j`: after sorting, `pi_j` selects the `j` least current
levels, not the previously frozen `j` levels.  Sorting becomes compatible
with natural prefixes only when new levels are appended after all old ones.
Obtaining a positive current response under precisely that restriction is
the still-open fixed-prefix conditional-suffix estimate.

The R-749 chronology makes the conflict immediate.  A canonical label
visible before the first swap `b_1<->a_2` has prefix depth at most one,
whereas a positive normalized response requires `k_d>=d-O(1)`.  A near-full
label leaves only a bounded terminal suffix unseen, but it already depends
on `a_2,...,a_(k_d)` and hence is not previsible at the first swap.

The surviving direct gate is unchanged but sharper:

```text
R-760E simultaneous endpoint rectangles
 -> response-triangularity ell_j->0;                         PROVED

finite-state/sliding-window/order-free compactification
 -> uniform natural-prefix tightness without response loss; CLOSED NO
                                                        softly

actual one-T endpoint laws
 -> bare positive best-suffix limsup after a fixed prefix;
                                      NECESSARY DIAGNOSTIC ONLY

actual one-T endpoint laws
 -> one legal prefix-tight family with a uniform positive current mean
    and simultaneous preservation of the whole old-response vector;
                                                               OPEN

that joint tight response-triangular fusion
 -> direct DER branch;                                      PROVED.
```

No multiple-mixing theorem and no graph counterexample is claimed.

---

## 1. Exact transport of an old decoder on the actual prefix faces

Fix the amplified hierarchy arity `r>=5`, the actual completed hierarchy
laws `eta_d`, and the inherited centered bounded payload `q`.  Put

```text
W_d=[r]^d,
v_d=r^(-d/2)sum_(w in W_d)J_wq,
Q^2=||q||_2^2=||v_d||_2^2.                         (1.1)
```

For `k<=n`, let `A_(k,n)` be the registered canonical face obtained by
freezing the last `n-k` inner digits to zero, and let `iota_(k,n)` be its
isometric pullback.  R-749 proves

```text
E(v_n|A_(k,n))
 =r^(-(n-k)/2)iota_(k,n)v_k.                       (1.2)
```

Let `L` be any finite or countable label on `eta_k`, and use the same symbol
for its lift to `A_(k,n)`.  Write `P_L` for conditional expectation onto its
sigma-field.

### Proposition 1.1 (old-window transport)

For every `k<=n`,

```text
P_Lv_n
 =r^(-(n-k)/2)iota_(k,n)P_Lv_k,                   (1.3)

T_n(L):=||P_Lv_n||_2^2
 =r^(-(n-k))T_k(L).                                (1.4)
```

More generally, for every lifted reader `y in L2(eta_k)`,

```text
<iota_(k,n)y,v_n>
 =r^(-(n-k)/2)<y,v_k>.                             (1.5)
```

#### Proof

Because `sigma(L) subset A_(k,n)`, the tower property and (1.2) give

```text
P_Lv_n
 =P_LE(v_n|A_(k,n))
 =r^(-(n-k)/2)iota_(k,n)P_Lv_k.
```

The pullback is an isometry, proving (1.4).  Pairing (1.2) with the
`A_(k,n)`-measurable lift of `y` proves (1.5).  QED.

This is an identity of the actual recursive endpoint-face laws.  It uses no
abstract moving spike and no approximation.

### Corollary 1.2 (near-full is necessary and still nontriangular)

At current depth `d_j`, suppose a label `L_j` is lifted from prefix depth
`k_j` and put

```text
B_j=||E(v_(k_j)|L_j)||_2^2,
a_(n,j)=r^(-(d_n-k_j))B_j,              n>=j.      (1.6)
```

Thus `a_(j,j)` is its current energy and `a_(n,j)` is the energy of the
same frozen decoder against the later flat `v_(d_n)`.  Since `B_j<=Q^2`,

```text
a_(j,j)>=c>0
 -> d_j-k_j<=log_r(Q^2/c).                         (1.7)
```

On the other hand, (1.4) gives exactly

```text
a_(n,j)=r^(-(d_n-d_j))a_(j,j).                     (1.8)
```

Hence

```text
inf_(n>=j)a_(n,j)=0,
ell_j^win
 :=sup_(n>=j)[a_(j,j)-a_(n,j)]_+
 =a_(j,j).                                         (1.9)
```

If the current responses stay above `c`, the window table fails the R-758
condition by at least `c` at every depth.  Bounded lag
`h_j=d_j-k_j` controls only the current response.  It does not turn a
sliding decoder into an old-response-preserving decoder.

The phenomenon is already sharp for a binary label on a genuine word law.
In the product Rademacher specialization with odd `r`, take

```text
L_k=sgn(v_k).
```

Then

```text
T_k(L_k)=(E|v_k|)^2>=Q^2/3,                        (1.10)
```

by the usual second/fourth-moment interpolation.  At depth `k+h` the same
binary label retains at least `r^(-h)Q^2/3`, but every further level
multiplies that energy by `r^(-1)`.  Thus fixed alphabet, balanced atoms and
near-full depth do not alter (1.9).

---

## 2. A fixed finite-state window cannot contain all old flat responses

The canonical zero-face embeddings place all `(v_k)` in one inductive-limit
Hilbert space.  Normalize

```text
f_k=iota_kv_k/Q,
rho=r^(-1/2).                                      (2.1)
```

For `k<=l`, apply (1.2) at depth `l` to obtain

```text
<f_k,f_l>=rho^(l-k),
<f_k,f_l>=rho^|k-l|.                               (2.2)
```

This is the actual flat-flag Gram matrix, not an arbitrary orthogonal
family.

### Proposition 2.1 (finite-rank flag bound)

If `P` is an orthogonal projection of rank at most `M`, then for every `D`,

```text
sum_(k<=D)||Pf_k||_2^2
 <=M(1+rho)/(1-rho).                               (2.3)
```

Consequently a fixed field with at most `M` atoms can satisfy

```text
||E(f_k|field)||_2^2>=c                            (2.4)
```

at no more than

```text
M(1+rho)/[c(1-rho)]                                (2.5)
```

depths.

#### Proof

Let `F:C^D->H` send the `k`-th coordinate vector to `f_k`.  The Gram matrix
`F^*F` has entries `rho^|k-l|`.  Every row sum is at most

```text
1+2sum_(h>=1)rho^h=(1+rho)/(1-rho),                (2.6)
```

so its operator norm has the same upper bound.  Therefore

```text
sum_k||Pf_k||_2^2
 =Tr(PFF^*)
 <=rank(P)||FF^*||
 =rank(P)||F^*F||,
```

which proves (2.3).  Conditional expectation onto a field with `M` atoms
has rank at most `M`; summing (2.4) proves (2.5).  QED.

Now suppose finite decoder states `S_d` are genuinely nested, with

```text
|S_d|<=M,
phi_d:S_(d+1)->S_d.                                (2.7)
```

Restrict each `S_d` to the states which extend to an infinite compatible
path.  The restricted maps are surjective, so their cardinalities are
nondecreasing and bounded by `M`.  They are eventually constant and the
maps are eventually bijective.  The inverse-limit state field therefore has
at most `M` atoms.  Proposition 2.1 rules out a fixed positive response at
infinitely many depths.

A width-`H` window over an alphabet of size `m` has at most `m^H` states and
obeys the same conclusion if the new window is required to recover the old
one.  If instead the window shifts and drops its oldest symbol, then old
responses are no longer measurable from the current state; (1.8) is the
canonical loss.  Retaining the whole state history avoids forgetting, but
its prefix alphabet grows with depth and it is no longer a fixed finite-state
window.

---

## 3. Reversal, linear tails and blocking

### 3.1 Finite reversal is not a natural-prefix automorphism

Let the natural prefix map delete the final coordinate,

```text
pi_d(x_1,...,x_(d+1))=(x_1,...,x_d),
rev_d(x_1,...,x_d)=(x_d,...,x_1).                  (3.1)
```

Then

```text
rev_d pi_d(x_1,...,x_(d+1))=(x_d,...,x_1),
pi_d rev_(d+1)(x_1,...,x_(d+1))=(x_(d+1),...,x_2). (3.2)
```

These are different in general.  Depthwise reversal converts a prefix
system into a suffix system; it does not reparametrize one R-730 natural
branch.  At finite stage the word sum is commutative in its levels, but the
ordinary iterated endpoint limits and the old-response projection maps are
not reversed by that finite identity.

### 3.2 The linear tail is zero

Let

```text
H_N=closure span{f_n:n>=N}.                         (3.3)
```

For `j<N`, (2.2) gives the exact projection

```text
Proj_(H_N)f_j=rho^(N-j)f_N,
||Proj_(H_N)f_j||_2^2=r^(-(N-j)).                  (3.4)
```

Indeed `f_j-rho^(N-j)f_N` is orthogonal to every `f_n`, `n>=N`.
Therefore

```text
intersection_N H_N={0}.                            (3.5)
```

So a linear tail compactification cannot store any old flat response.  The
full nonlinear tail sigma-field is not determined by the Gram identities;
the recursive full-slab law could in principle contain a nonlinear secret.
Producing a tail-measurable reader with a positive protected response would
be a new source-adaptation theorem.  In the product Bernoulli specialization
the full tail is trivial, so no such theorem follows from the registered
face identities alone.

### 3.3 Fixed or variable blocks do not stop attenuation

Group `b` consecutive hierarchy levels into one superlevel.  Its arity is

```text
R=r^b.                                             (3.6)
```

On the block subsequence `(f_(bD))`, the Gram ratio is `R^(-1/2)`, and one
later block changes an old conditional energy by exactly

```text
R^(-1)=r^(-b).                                     (3.7)
```

Thus all of (1.8), (2.3) and (3.4) persist with `r` replaced by `R`.
Variable blocks replace `b` by the total number of intervening physical
levels; if that total tends to infinity, the old response still tends to
zero.  Anchoring blocks at the moving right endpoint can keep a current
window visually fixed, but its block boundaries change with `d` and do not
define natural projective prefixes.

---

## 4. Finite state compactifies labels, not natural endpoint indices

R-758 requires tightness on the countable natural legal prefix spaces, not
on the finite R-749 label alphabet.  The distinction has an exact elementary
form.

### Lemma 4.1 (finite-state fibre criterion)

Let `X` be countable, let `s:X->S` with `S` finite, and let `(mu_n)` be
probability measures on `X`.  The family `(mu_n)` is uniformly tight if and
only if for every `epsilon>0` there are finite sets

```text
F_sigma subset s^(-1){sigma},          sigma in S, (4.1)
```

such that

```text
sup_n sum_(sigma in S)
 mu_n(s^(-1){sigma}\F_sigma)<epsilon.              (4.2)
```

#### Proof

If (4.2) holds, the finite union of the `F_sigma` is a tightness set.
Conversely, intersect one finite tightness set with each fibre.  QED.

The pushforward laws on `S` are automatically tight.  Lemma 4.1 says that
lifting this compactness to physical endpoints requires exactly the missing
uniform tightness inside the state fibres.  A finite-state quotient removes
none of the natural-index problem.

For the R-760E rectangle laws, all pair indices at stage `n` may lie beyond
a threshold `M_n->infinity`.  Their finite labels still take values in one
fixed alphabet, while every finite subset of the first natural prefix is
eventually missed.  The fibre condition (4.2) fails even though the state
pushforwards are perfectly compact.

This explains the apparent mismatch between Sections 1 and R-760E:

```text
canonical sliding face:
  finite-state compactness available, old response lost by (1.8);

simultaneous endpoint rectangles:
  every old response retained, natural prefix rebuilt cofinally.
```

Combining the conclusions would require a new estimate inside the physical
state fibres, not another finite-state extraction.

---

## 5. The exact level-sorting and order-free loophole

There is a genuine finite symmetry which must not be discarded.  Before
taking endpoint limits, write the one-arm flat as

```text
B_m=r^(-1/2)sum_(a<r)U^(p_a(m)),
v_d(m_1,...,m_d)=B_(m_1)...B_(m_d)q.               (5.1)
```

All `B_m` are polynomials in the same Koopman operator and commute.  Hence a
simultaneous permutation of the coupled level pairs preserves both arm
flats, their fixed orbit-window quantization, and the current finite scalar:

```text
K_d(m_(sigma(1)),...,m_(sigma(d)))=K_d(m_1,...,m_d).
                                                               (5.2)
```

Thus sorting does preserve the **current** scalar.

Let `Sort_d` order coupled pairs by any fixed total order and let `pi_j`
select the first `j` natural levels.  For an old response,

```text
K_j pi_j Sort_n(m_1,...,m_n)                       (5.3)
```

is `K_j` evaluated on the `j` least pairs of the current tuple.  R-760E
controls instead

```text
K_j pi_j(m_1,...,m_n),                             (5.4)
```

the designated previously frozen first `j` pairs.  Symmetry of `K_j`
permutes one chosen `j`-set; it does not replace that set by a different
`j`-subset.  Hence (5.2) gives no equality between (5.3) and (5.4).

There is also an exact projective obstruction.  For ordinary sorting,

```text
pi_d Sort_(d+1)(m_1,...,m_(d+1))
 =Sort_d pi_d(m_1,...,m_(d+1))                    (5.5)
```

precisely when the appended pair is no earlier than every old pair (up to
ties and the chosen tie rule).  Independently sorting rebuilt rectangles
does not satisfy (5.5).  If their entries all exceed `M_n->infinity`, their
least order statistic also exceeds `M_n`, so sorting cannot create natural
prefix tightness.

One may symmetrize a stage-`n` rectangle and append every old `K_j` on every
`j`-subset to the finite determining catalogue.  This can strengthen the
already proved response-triangular mean, because only finitely many tests are
present at each stage.  It still leaves every order statistic in the same
cofinal rebuilt block and therefore leaves tightness unchanged.

To make (5.5) hold recursively, keep the old tuple and append every new block
after it.  The new task is then exactly

```text
fixed old natural prefix
 -> positive legal suffix means for unbounded future depths.  (5.6)
```

This is the R-760E conditional-suffix condition, not a consequence of level
symmetry.  Current symmetry makes the order of a **given** multiset
irrelevant; it does not show that a positive fresh multiset remains positive
after some of its elements are replaced by a prescribed old prefix.

An order-free compactification gives the same dichotomy.  Finite subsets
whose minimum tends to infinity converge locally to the empty set; after a
one-point compactification they converge to a point at infinity, not to an
infinite branch of natural R-730 scales.  A nonempty nested set limit requires
retaining old elements and is again (5.6).

---

## 6. Check against the R-749 chronology

The fixed **orbit-time** window in R-749 must not be confused with a fixed
hierarchy-depth window.  Its alphabet size is independent of `d`, but its
atom partition is computed from the already completed whole-depth flat.
There are no registered maps making the atoms at depth `d+1` refinements or
extensions of the atoms at depth `d`.

Suppose one replaces the completed label by a canonical prefix surrogate at
depth `k_d`.  If it retains energy at least `c`, (1.7) gives

```text
k_d>=d-C.                                          (6.1)
```

To be visible before the first grouped-to-interleaved exchange
`b_1<->a_2`, however, a canonical prefix label may depend only on the first
level:

```text
k_d<=1.                                            (6.2)
```

For `d>C+1`, (6.1) and (6.2) are incompatible.  Leaving a bounded suffix
`a_(k_d+1),...,a_d` unseen does not help: the near-full label already
depends on `a_2,...,a_(k_d)`, exactly the variables across which `b_1` must
move.

The direct rectangle route avoids claiming that the label was previsible.
At each finite depth it evaluates the common finite same-`T` scalar and
simultaneously diagonalizes all old fixed arrays.  That is why R-760E can
prove `ell_j->0`.  Its early natural indices, however, may be rebuilt beyond
every previous threshold.  Reversal, blocking, sorting and finite label
states do not turn those fresh indices into a tight prefix.

Therefore the exact remaining assertion is still an origin-sensitive
conditional-extension problem on the actual endpoint arrays.  Its weakest
scalar shadow is

```text
there is a tight positive-mass set of fixed natural prefixes p such that
limsup_(d->infinity)
 [best legal suffix mean of Re K_d after p]>0.       (6.3)
```

Condition (6.3) is necessary, but it is not sufficient and cannot simply be
intersected with the independently chosen R-760E rectangles.  It does not
say that the maximizing suffixes at different depths are compatible, tight,
or that they preserve the previously frozen means
`K_j o pi_(d_j)` simultaneously.

Here is the exact logical firewall.  Let a countably branching rooted tree
have level-`d` vertices

```text
x_(d,m)=(m,0,...,0),       m in N,
```

with the natural prefix maps, and put

```text
H_d(x_(d,m))=1_(m=d).                              (6.4)
```

From the empty fixed prefix, the best suffix has response one at every
depth: choose `x_(d,d)`.  But these positive vertices have pairwise
incompatible first children and their point masses escape every finite set
of first indices.  Every infinite branch fixes one first child `m`, so its
response is positive only at depth `m`.  Moreover, for `d>j`,

```text
H_j(pi_j x_(d,d))=0,       H_j(x_(j,j))=1.          (6.5)
```

Thus every fresh current maximizer destroys every old response coordinate:
the one-sided loss is one, not `o(1)`.  This abstract tree is not asserted
to be an R-730 graph stress; it shows exactly why the quantifiers in (6.3)
do not imply fusion.

The sufficient statement must produce, on the **same** legal laws, uniform
natural-prefix tightness, a uniform positive current mean, and simultaneous
preservation of the entire old-response vector with the R-760E one-sided
losses tending to zero.  That stronger response-triangular conditional
extension gives direct DER, and a direct DER branch gives it by taking its
fixed prefixes.  Calling a separately optimized suffix a window, tail,
block or sorted level set proves neither this joint statement nor (6.3).

---

## 7. Checker and scope

The accompanying checker verifies:

- exact canonical-face support counts and old-window attenuation;
- a binary majority label with constant current near-full response and the
  exact later loss;
- the `rho^|i-j|` Gram matrix, row-sum bound, innovations and zero linear
  tail;
- fixed and variable block attenuation;
- reversal/prefix noncommutation;
- finite-state fibre tightness and cofinal escape;
- current level-permutation invariance, sorting/prefix noncommutation, and
  escape of sorted minima;
- a countably branching tree where every depth has a positive best suffix
  but the positive vertices are incompatible, non-tight, and erase every
  frozen old response;
- scope guards separating the proved R-760E response triangularity from the
  still-open **joint** tight response-vector fusion.

The finite computations audit the displayed identities.  They do not prove
the open legal prefix-tight response-vector extension and do not identify
the abstract tree firewall with a separated nonproduct graph cluster.
