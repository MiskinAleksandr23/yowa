# R-765C: transverse all-two cycle WAP audit

## 0. Verdict

The all-two branch in the frozen R-749 first-swap catalogue has three
different subcases.  They must not be conflated.

Let

```text
O=[r] times {0,1},       P=ker A,       Q=ker theta,
```

where `P` has `r` blocks of size two.  Saying that `theta` is all-two says
only that `Q` also has `r` blocks of size two.  Thus `P` and `Q` are two
perfect matchings; all-two does **not** imply `P=Q`.

1. If `P=Q` as partitions, each `P`-pair moves as a whole and R-046 is
   type-correct.
2. If `P!=Q` and the matchings share an edge, one `P`-pair is
   monochromatic under the nonconstant map `theta`; R-494 Proposition 2.1
   deletes the top term.
3. If `P meet Q=hat 0`, the matchings are edge-disjoint.  Their incidence
   graph is 2-regular and is a disjoint union of alternating cycles.  The
   connected case `P join Q=hat 1` is one alternating cycle through all
   `2r` occurrences.

The third case is not covered by R-046 or R-507's singleton leaf: every
fiber on both sides has size two, while clustering either matching first
leaves a split quadratic payload in every joining coordinate.

There are two registered all-two results, but neither is termwise enough
for an arbitrary frozen marked R-749 table.

* R-467 gives a Gram/class-trace formula and transpose symmetry for the
  **whole cycle-type aggregate** with its common payload.  An individual
  labeled graph is paired with its transposed graph, and arbitrary marks,
  functions, and response coefficients need not be transpose-invariant.
* R-499 gives exponential Hilbert--Schmidt decay for the **physical signed
  aggregate over all all-two histories at a depth**.  It uses the squared
  entries of one complete finite cochannel and explicitly makes no
  termwise assertion.  It is also a depth-asymptotic estimate, not the
  two-scale WAP statement for one frozen table.

Consequently the corrected missing lemma is the separate gate

```text
G_PG-cycle-swap(d):
every transverse all-two graph-origin table in the fixed frozen depth-d
catalogue has equal two iterated scale limits, or the exact fixed
response-weighted sum has that equality.                              (0.1)
```

No registered theorem proves (0.1), and no graph-origin counterexample is
known.  This is an additional first-swap gate alongside the non-all-two
`G_PG-HA` gate.  The old claim that every all-two term reduces to R-046 was
false.

---

## 1. Exact matching and cycle classification

Each occurrence `x in O` is incident to one `P`-block and one `Q`-block.
Regard occurrences as edges of the bipartite incidence multigraph

```text
Gamma_bip(P,Q),                                      (1.1)
```

whose left vertices are the `P`-blocks and whose right vertices are the
`Q`-blocks.  Every vertex has degree two.  Hence every component is an even
cycle.  A common matching edge gives two parallel incidence edges, the
length-two component.  Equivalently, on the occurrence vertex set the
union of the two colored matchings is a disjoint union of alternating even
cycles.

The partition identities are

```text
P meet Q=hat 0    iff there is no common matching edge,
P join Q=hat 1    iff the incidence graph is connected.         (1.2)
```

Under the first condition all incidence cycles have length at least four.
Under both conditions there is one cycle of length `2r`.

For example, at `r=5`, identify `O` with `{0,...,9}` and take

```text
P={{0,1},{2,3},{4,5},{6,7},{8,9}},
Q={{1,2},{3,4},{5,6},{7,8},{9,0}}.                  (1.3)
```

Then `P meet Q=hat 0`, `P join Q=hat 1`, and `P union Q` is one
alternating ten-cycle.  Relative to a fixed `P`, exactly `544` of the
`945=9!!` matchings on ten occurrences are edge-disjoint.  Their cycle
types are

```text
one 10-cycle:                         384,
one 6-cycle plus one 4-cycle:         160.           (1.4)
```

This is the literal connected all-two configuration omitted by the old
R-764W ledger.

---

## 2. Why the usual two reductions stop

The frozen polarized term is

```text
F_(A,theta,f)(a,b)
 =int_X product_(x in O)
   U^[c_x+p_(A(x))(a)+p_(theta(x))(b)] f_x dmu.      (2.1)
```

### 2.1 R-046 covers only the aligned matching

R-046 moves one joining coordinate as a whole.  In (2.1), this is
type-correct precisely when `theta` is constant on every `P`-block:

```text
P<=Q.                                                (2.2)
```

Because both partitions have `r` blocks, (2.2) implies `P=Q`.  For
edge-disjoint `P,Q`, each `P`-pair meets two different `Q`-blocks, so its
two factors move at different `b`-times.  Calling `Q` all-two does not
combine those factors into one fixed observable.

### 2.2 The singleton leaf is absent in both orders

R-507 Theorem 2.1 starts from a surjective non-all-two partition, whose
fiber sizes necessarily include a singleton.  Here both degree sequences
are

```text
(2,2,...,2).                                         (2.3)
```

Thus neither orientation has a leaf.  If the `P` row is clustered first,
one obtains a pure joining `kappa_P` and

```text
J_b(kappa_P)
 =int_(X^[r]) product_(B in P)
   [product_(x in B)U^[p_(theta(x))(b)+c_x]f_x(z_B)]
   d kappa_P.                                        (2.4)
```

Every bracket in (2.4) is a moving two-factor payload.  Clustering `Q`
first produces the same obstruction with `P,Q` interchanged.  There is no
proved zero Fubini order to which a one-sided tail lemma could be attached.

Disconnected cycles do not yield a lower-order product.  Although each
cycle uses a proper subset of the joining coordinates, a pure joining can
have a full-top component coupling all cycles.  R-467's ordered transfer
formula retains exactly that full `r`-coordinate top form.

---

## 3. Exact scope of the registered trace and HS statements

### 3.1 R-467: class trace, not a marked term

With one common centered observable `h`, R-467 alternately colors an
all-two incidence graph by two matchings `sigma,tau in S_r` and writes its
monomial as the Gram entry

```text
A_(sigma,tau)(a,b)=<H_sigma(a,b),H_tau(a,b)>_L2.     (3.1)
```

Summing every graph of a fixed cycle type `lambda` gives

```text
2^(r-c(lambda)) Tr(A(a,b)R_lambda).                 (3.2)
```

Physical one-`T` origin gives

```text
A_(sigma,tau)(a,b)
 =A_(sigma^(-1),tau^(-1))(b,a).                     (3.3)
```

The whole conjugacy class is closed under inversion, so the aggregate
(3.2) is symmetric in `a,b`.  For one labeled graph, (3.3) instead changes
the graph to its bipartite transpose.  A frozen R-749 term carries
arbitrary `(f_x,c_x)` and a response coefficient; after transposition it
need not be the same term with the same coefficient.  No certified ledger
shows that the exact response-weighted catalogue is a union of complete
transpose orbits.  Therefore (3.2)--(3.3) cannot be invoked termwise.

### 3.2 R-499: one-cochannel aggregate, not WAP of one table

At physical depth `d`, R-499 regards all scalar pair coefficients as
entries of one contraction

```text
B_d:ell_2(E_d)->ell_2(E_d)^(tensor(r-1)),
sum_e |c_d(e)|^2=||B_d||_HS^2<=|E_d|.               (3.4)
```

Cauchy--Schwarz over every oriented all-two history gives

```text
|D_d^A|<=C_r [sqrt((2r)!/2^r)/r^(r-1)]^d,           (3.5)
```

and the base is less than one for `r>=5`.  The sum in (3.5) is essential:
it uses the cardinality of the complete all-two history family against the
single global square budget (3.4).  It does not show that a selected entry,
a selected cycle type, or an arbitrarily weighted marked subfamily has a
separated Hilbert factorization in the two exposed scale variables.

In addition, (3.5) tends to zero as the hierarchy depth tends to infinity.
The R-764W first swap freezes `d` and asks for equality of two iterated
limits in `(a,b)`.  A depth-decaying complete aggregate cannot replace that
fixed-stage double-limit assertion.

### 3.3 No hidden individual-cycle Schatten theorem

R-664 exhibits the exact connected `r=5` matching pair (1.3) as a licensed
address history and proves that changing-match Schur/realignment maps have
joint spectral radius one.  Its scaled-polar tensors lack the simultaneous
physical cochannel identities and one-`T` graph provenance, so they are not
a dynamical counterexample.  They do show that the desired conclusion does
not follow from the cycle combinatorics plus a generic Schatten/common-norm
argument.

Thus the registry contains an aggregate class trace and an aggregate HS
budget, but no trace/Schatten factorization for an individual arbitrary
marked transverse cycle table.

---

## 4. Minimal corrected gate

### `G_PG-cycle-swap(d)`

Fix a completed R-749 depth `d`, its finite simple-cylinder/polarization
catalogue, and all rows except the adjacent scales `(a,b)`.  Let
`F_(A,theta,f)` be a retained full-top term (2.1) such that

```text
P=ker A and Q=ker theta are perfect matchings,
P meet Q=hat 0,                                      (4.1)
```

and both rows have literal separated one-`T` graph origin.  Then, whenever
the inner limits exist along the prescribed thinnings,

```text
lim_a lim_b F_(A,theta,f)(a,b)
 =lim_b lim_a F_(A,theta,f)(a,b).                    (4.2)
```

Only the finite frozen catalogue is required; all constants and Hilbert or
reflexive models may depend on `d`.  A weaker response-weighted form may
replace (4.2) by the same equality after summing the exact fixed
coefficients, provided the two-order cylinder transfer is established for
that sum.

The connected restriction of (4.2), where `P union Q` is one alternating
cycle, is the smallest irreducible test.  Proving only the connected case
does not automatically settle disconnected cycle unions, because their
full-top joining contribution need not factor.  Either the gate must cover
every cycle type, or a new theorem must reduce disconnected types to the
connected ones.

One concrete sufficient route is to prove that the exact frozen
response-weighted catalogue is closed under the R-467 transpose with equal
weights and correctly transposed payloads.  Another is a graph-origin
Hilbert factorization for each marked cycle table.  Neither route is
currently registered.

---

## 5. Corrected first-swap ledger

For every frozen full-top term:

```text
proper Hoeffding face;                              lower-order induction

all-two and P=Q;                                    R-046

P meet Q!=hat 0 and P!=Q;                           R-494 deletion

all-two and P meet Q=hat 0;                         G_PG-cycle-swap, OPEN

non-all-two and P meet Q=hat 0, AH order;            R-507 singleton leaf

non-all-two and P meet Q=hat 0, reverse HA order;    G_PG-HA, OPEN.
```

Therefore the conditional implication is

```text
G_PG-cycle-swap(d) + G_PG-HA(d)
+ two-order cylinder transfer
 -> G_first-stage-WAP(d)
 -> the first legal b_1 <-> a_2 swap.                (5.1)
```

R-467 can replace `G_PG-cycle-swap(d)` only after proving exact
transpose-orbit closure of the response-weighted marked catalogue.
R-499 cannot replace it termwise.

Status: the all-two classification error is repaired.  The transverse
cycle table is a separate open gate; the connected single cycle is already
a genuine unresolved subcase.  No multiple-mixing conclusion and no
graph-origin counterexample are claimed.
