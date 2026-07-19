# Independent hostile audit of R-766B literal graph-origin reverse-`HA`

## 0. Verdict

**ACCEPT, WITH THE TRACKING-QUANTIFIER, CENTERED-RELATIVE-SQUARE, AND
OPEN-GATE FIREWALLS ESSENTIAL.**

The frozen primary does not prove `G_PG-HA`.  It gives an exact normal form
for the remaining reverse-`HA` scalar and proves that several natural
shortcuts do not close it.  After the corrections made during this audit,
the argument and its scope are sound.

For a literal separated matching-row cluster `kappa` and a loopless
surjective non-all-two incidence chart, choose a singleton `Q`-leaf.  The
tail is exactly

```text
J_n(kappa)
 =product_a int g_(a,n)dmu
  +<U^[q_w(n)]f_y,
     P_0 M_(f_*)V_kappa P_top h_n>.                (0.1)
```

The product term tends to zero and both vectors in the last pairing are
weakly null.  No valid step in the primary makes their synchronized pairing
tend to zero.  Thus the exact remaining assertion is still

```text
<U^[q_w(n)]f_y,
  P_0 M_(f_*)V_kappa P_top h_n> ->0.                (0.2)
```

The independently audited ledger is

```text
literal graph cluster + after-test selector
 -> a tracking diagonal of the original physical moments;       PROVED

product proper marginals + singleton chart
 -> exact leaf-weighted top coefficient (0.1);                   PROVED

P_0 M_f V_kappa P_top compact for one nonzero bounded f
 -> V_kappa P_top=0 -> kappa=mu^[r];                             PROVED

fixed-cylinder graph convergence
 -> orbit-uniform convergence for moving cylinder tensors;      FALSE

spectral disjointness U_0 vs U_0^[tensor(r-1)]
 -> productness of kappa;                                       PROVED
                                                               conditionally

mixing below r
 -> that spectral disjointness;                                 FALSE
                                                   in general (Bernoulli)

WAP of the decoupled table
 -> decay on its synchronized diagonal;                         FALSE

one direct Cauchy--Schwarz opening
 -> a licensed lower-order graph moment;                         NOT DERIVED

literal graph origin + loopless singleton chart
 -> G_PG-HA;                                                     OPEN.
```

No positive graph-origin counterexample, cycle-swap lemma, or
multiple-mixing theorem follows.

---

## 1. Frozen provenance and the diagonal selector

The audited primary is frozen at

```text
r766_graph_origin_reverse_ha_attack.md
  4c33ac3f80b22ae2d271fb980bd7a1c795da11c005bb636d14b917a25ddd3b27

verify_r766_graph_origin_reverse_ha_attack.py
  8464e6e7499241b9ebc38e29637b41698284a31f9c104d7047abfb49ad95d8e5

graph_origin_reverse_ha_attack_r766.sha256
  799c4dc664bbaa093361c569696646eed5626610754faf2960828f89af6683cd
```

Let `lambda_(m_j)->kappa` on every fixed bounded tensor test and write

```text
J_n(kappa)=lim_j F(m_j,n).                          (1.1)
```

For an arbitrary prescribed sequence `n_l->infinity`, the test at `n_l` is
fixed while `j_l` is selected.  Hence one may choose `j_l>j_(l-1)` so that

```text
|F(m_(j_l),n_l)-J_(n_l)(kappa)|<1/l.               (1.2)
```

This is an elementary but important order of quantifiers: `j_l` is chosen
after the current `n_l`.  An additional legality condition can be included
only when, for that fixed `n_l`, it is eventually true in the matching-row
variable.  The frozen primary now states precisely this restriction; it
does not claim one graph tail works uniformly for all moving tests.

Consequently `limsup |J_n|>0` is equivalent to a nondecaying tracking
diagonal of the original physical moment.  This preserves literal graph
provenance, but it does not reduce the synchronized `2r` occurrence lines
to an order controlled by the induction hypothesis.

---

## 2. Exact singleton-leaf normal form

Let the singleton occurrence be `x_*`, let `a_*` be its matching edge,
let `y` be its mate, and put `w=theta(y)`.  Looplessness gives `w!=v`.
After the common-shift normalization,

```text
g_(a_*,n)=f_* U^[q_w(n)]f_y.                       (2.1)
```

Every other matching edge avoids the singleton label `v`.  Against a fixed
bounded test its two moving factors form a separated three-point
correlation, so lower-order mixing gives weak convergence of its centered
quadratic payload to zero.  Therefore

```text
h_n=tensor_(a!=a_*)[g_(a,n)-int g_(a,n)dmu]
```

is bounded and weakly null in the remote product `L2` space.  The leaf
vector `x_n=U^[q_w(n)]f_y` is also weakly null.

Because every proper marginal of `kappa` is product, expanding all
coordinate functions into mean plus centered part leaves only the empty
face and the full top face.  Conditional expectation over the leaf
coordinate then gives exactly (0.1).  The scalar subtracted from the leaf
quadratic vanishes against the centered conditional top vector.  This
checks both the type and the centering projections in the claimed normal
form.

This step uses bounded centered payloads and the loopless singleton chart.
It does not turn either weak convergence into norm convergence.

---

## 3. Compactness-collapse theorem

The strongest positive theorem in the primary is correct.  Put

```text
K=P_0M_fV_kappa P_top,
R=U_0^[tensor(r-1)].                                (3.1)
```

Diagonal invariance gives the intertwining identity

```text
V_kappa R^k=U_0^kV_kappa.                           (3.2)
```

The simultaneous tensor representation `R` is mixing: the coefficient of
two elementary centered tensors is a product of ordinary centered mixing
coefficients, and density handles general vectors.

For `h` in the remote top space set `v=V_kappa h`.  Productness of the
remote proper marginal makes `v` centered.  If `K` is compact, then
`R^k h->0` weakly implies

```text
||K R^k h||_2->0.                                   (3.3)
```

On the other hand,

```text
K R^k h=P_0(fU^k v),

||P_0(fU^k v)||_2^2
 =int |f|^2U^k|v|^2dmu-|int fU^k v dmu|^2
 ->||f||_2^2||v||_2^2.                             (3.4)
```

The extension of mixing in (3.4) from bounded squares to `|v|^2 in L1`
is valid.  With `G_N=min(|v|^2,N)`, mixing applies to the `L2` pair
`|f|^2,G_N`, and the error is uniformly bounded by

```text
||f||_infinity^2 |||v|^2-G_N||_1.                  (3.5)
```

The scalar term tends to zero because `v` is centered.  Hence compactness
and nonzero `f` force `v=0` for every top `h`, so
`V_kappa P_top=0`.

Finally, product proper marginals already determine every proper centered
face.  The equality `V_kappa P_top=0` kills the only remaining full
centered tensor moment.  Bounded tensor tests determine the joining, so
`kappa=mu^[r]`.  Conversely the product joining makes the operator zero.
Thus

```text
P_0M_fV_kappa P_top compact
 <-> V_kappa P_top=0
 <-> kappa=mu^[r]                                  (3.6)
```

for every nonzero bounded `f`.  Compactness is therefore a sufficient
condition that already destroys the whole order-`r` defect; literal graph
origin does not provide it.

---

## 4. Bernoulli and spectral stresses

For the fair Bernoulli shift, the literal graph row

```text
lambda_m=(Id,T^m,...,T^[(r-1)m])_*mu               (4.1)
```

converges to product on every fixed cylinder tensor.  Let `chi_S` denote a
Walsh character and choose nonempty sets with empty symmetric difference:
all `S_a={0}` for even `r`, and for odd `r>=5`

```text
S_0={0}, S_1={1}, S_2={0,1}, S_a={2} (a>=3).       (4.2)
```

The moving tensor

```text
Phi_n=product_(a<r) U^[-an]chi_(S_a)               (4.3)
```

has graph expectation one at `n=m`.  For fixed `n`, its pulled-back Walsh
supports are pairwise disjoint for all sufficiently large `m`, so its graph
expectation is zero; its product expectation is always zero.  Thus fixed
cylinder convergence is not uniform over this moving orbit.  The stress is
not claimed to be the split-quadratic R-507 chart and its cluster is
product, so it does not refute `G_PG-HA`.

The spectral conditional route is also correctly scoped.  Spectral
disjointness of `U_0` and `U_0^[tensor(r-1)]` would kill the intertwiner in
(3.2), but mixing does not imply that disjointness.  In the bilateral
regular representation, each fixed-difference diagonal

```text
span{e_n tensor e_(n+d): n in Z}
```

is invariant under `lambda tensor lambda` and is itself a copy of
`lambda`.  Bernoulli Koopman representations contain the corresponding
Lebesgue overlap.  The frozen ledger therefore correctly marks
`mixing -> spectral disjointness` false in general.

---

## 5. WAP diagonal and direct Cauchy--Schwarz

After decoupling the synchronized indices,

```text
B(k,n)=<U^[q_w(k)]f_y,K h_n>                       (5.1)
```

is a bounded separated Hilbert table and hence WAP.  Each ordered iterated
limit is zero: fix one index and use weak convergence in the other.  The
desired scalar is the diagonal `B(n,n)`.  The Hilbert table
`<e_k,e_n>=delta_(kn)` has both iterated limits zero and diagonal one, so
WAP alone supplies no diagonal decay.  This example is only a
functional-analytic firewall, not a graph-origin counterexample.

For the direct Cauchy--Schwarz opening, the centered projection must be
retained.  The exact identity is

```text
<h,K^*K h>
 =int |f|^2|V_kappa h|^2dmu
  -|int fV_kappa h dmu|^2.                         (5.2)
```

The first term is the weighted relative square and the second is the
rank-one centering correction.  Dropping the nonnegative correction gives
the raw relative-square upper bound.  In that displayed expansion two
remote copies produce `4(r-1)` formal moving occurrences and the unique
linear leaf is absorbed into `|f|^2`.  This is an exact description of the
direct opening, not an impossibility theorem for every iterated
Cauchy--Schwarz, van der Corput, or cancellation argument.

Positivity of `K^*K` does not kill a weakly-null diagonal, and compactness
of `K^*K` is equivalent to compactness of `K`, already covered by (3.6).

---

## 6. Final scope

The frozen report succeeds in reducing the non-all-two reverse-`HA` corner
to one literal synchronized coefficient and in proving a sharp
compactness-collapse theorem.  It also correctly eliminates uniform fixed
cylinders, abstract spectral disjointness, WAP double limits, and one raw
Cauchy--Schwarz opening as automatic solutions.

What remains is precisely an origin-sensitive theorem ruling out a
nondecaying coefficient (0.2), equivalently its after-test
cluster-tracking diagonal.  That statement is `G_PG-HA` itself in this
sector, and it remains open.  The all-two cycle-swap gate and every later
fusion/release step lie outside this audit.
