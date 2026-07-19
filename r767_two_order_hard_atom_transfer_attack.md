# R-767B: two-order hard-atom transfer without whole-table uniformity

## 0. Verdict

The rectangular whole-table supremum used in R-765 is stronger than the
fixed-depth handoff actually needs.  For two already existing ordered
iterated response values, there is an exact two-law transfer theorem.

After clipping and truncating the finite fixed-depth state, pass to one
common pair of cofinal subsequences and represent the two orders by nested
**marked** cluster laws

```text
L_(ab)=int M Phi d Lambda_(ab),
L_(ba)=int M Phi d Lambda_(ba).                     (0.1)
```

Here `Z` is the compact flat-window state read by the atom, `Y` contains the
remaining bounded payload state, `M` is the hard atom coordinate, and `Phi`
is the bounded continuous response payload on `(Z,Y)`.  Put

```text
Gamma=Lambda_(ab)+Lambda_(ba),

delta_com^2
 =inf_(g in L2(sigma(Z),Gamma))
    int |M-g(Z)|^2 dGamma
 =int Var_Gamma(M|Z)dGamma.                        (0.2)
```

If `delta_com=0`, one continuous finite-cylinder surrogate `g(Z)`, and then
one finite flat polynomial surrogate, transfers **both** ordered values to
arbitrary accuracy.  No estimate uniform over all finite rows `(a,b)` is
used.  Consequently, if every such frozen polynomial response has equal
ordered values by the licensed graph/cycle gates, then the original hard
response has equal ordered values.

For a fixed hard R-749 atom, however, `delta_com=0` is not automatic.
Although every finite-row marked law is supported on

```text
M=1_B(Z),                                           (0.3)
```

weak convergence can split that graph over `partial B` in the `Z` space.
The compact exact stress

```text
s_(a,b)=sgn(b-a)/(a+b),       M_(a,b)=1_[0,infinity)(s_(a,b))
```

has hard ordered values `1` and `0`; both unmarked nested laws are
`delta_0`, while the marked laws are `delta_(0,1)` and `delta_(0,0)`.
Thus `delta_com^2=1/2` for the unnormalized sum in (0.2), and no one
continuous function of `Z` approximates both marks.  Choosing the value of
the indicator at zero can repair one order only.

Boundary-nullity for the hard cell under both projected nested laws is a
sufficient condition for `delta_com=0`.  Boundary-nullity only under the
completed grouped law is not.  Common `L2` approximation under the sum of
the two **unmarked** laws is likewise insufficient unless (0.1) is first
known to use the same Borel mark on those laws.

The freedom in the R-749 construction nevertheless closes the transfer
needed by the proof.  Fix the mesh/cardinality and any prescribed finite
family of fixed-depth swap chronologies and raw response catalogues.  Their
unmarked graph-law arrays do not depend on the threshold locations.  Extract
all countably many unmarked inner laws and the finitely many outer laws,
then choose every grid threshold outside the atoms of all their coordinate
marginals and of the grouped law.  Every grid cell is now a simultaneous
continuity set.  R-749's grouped reconstruction, rank, fourth-moment, and
rare-atom deletion estimates are uniform in the threshold locations at a
fixed mesh and label count.

This is an existential choice of one R-749 label and one family of
subsequences, not a reader which changes with `(a,b)`.  In the final witness
the grid, numerical weights, rare-atom catalogue, and its common surrogate
are frozen while the retained indices move.  The marked convergence follows
from the mapping theorem on the already extracted unmarked laws; it does not
invoke a convergence rate for a test selected from the current row.  Further
thinning preserves R-730 legality.

Thus the existential fixed-depth `G_flat-previsible-table` required for the
freely chosen R-749 witness is proved, simultaneously for any prescribed
finite family of swap orders.  The universal statement for an arbitrary
previously frozen hard atom is false as an inference from weak unmarked laws,
as the boundary stress shows.

The exact ledger is

```text
two ordinary ordered hard-response limits
 -> two nested marked cluster-law representations;             PROVED

zero common graph defect delta_com
 -> one cylinder/polynomial surrogate transfers both values;   PROVED

whole-table sup approximation
 -> the same two-value transfer;                                SUFFICIENT,
                                                               unnecessary

completed-law atom continuity
 -> zero common graph defect for physical nested laws;          NO ARROW

two unmarked nested laws alone
 -> representation of the hard ordered values;                  FALSE

adaptive generic grid after unmarked two-order extraction
 -> simultaneous boundary-null cells for a newly chosen label; PROVED
                                                               physically

that one freely chosen R749 label
 -> common two-order cylinder/polynomial transfer;              PROVED
                                                        at fixed depth

completed/unmarked weak-law data for a frozen hard atom
 -> zero common graph defect / two-order transfer;              FALSE
                                                    as an abstract inference

arbitrary actual previously frozen R749 atom
 -> zero common graph defect;                                   OPEN,
                                                               unnecessary

existential freely chosen R749 label at fixed d
 -> G_flat-previsible-table(d);                                 PROVED.
```

No graph-origin counterexample and no multiple-mixing theorem is obtained.

The frozen inputs used here are

```text
origin_secret_sharing_firewall_r749.md
  77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f

one_t_interleaved_lower_frame_attack_r730.md
  83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98

r765_previsible_wap_factorization_attack.md
  a674fe5284c7a9bc0f36399cd07ff25e74e4dfd19074dd4933e29ac757569739

r766_exact_response_cycle_transpose_attack.md
  c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0
```

---

## 1. Fixed-depth compact state and truncation

Fix one completed depth `d`, the finite orbit window, the finite word set
`W_d`, every prior physical choice, and the two active parameters
`a=a_2`, `b=b_1`.  The retained response is a finite linear combination of
hard atom readers times flat/payload products.  It is enough to treat one
summand

```text
H(a,b)=int M_(a,b) Phi_(a,b)dmu.                   (1.1)
```

The finite sum is recovered by adjoining its finitely many coordinates and
weights.

There is no hidden boundedness assumption on the original cell payload
`q in L2(mu)`.  With `N_d=|W_d|`, truncate it first at a fixed level `C`.
For every finite graph row and every choice of its times,

```text
||N_d^(-1/2)sum_(w in W_d)U^[t_w](q-q^[C])||_2
 <=sqrt(N_d)||q-q^[C]||_2.                         (1.2)
```

At fixed depth the response catalogue and the number of occurrences are
finite.  The retained atom weights are bounded by the fixed rare-atom
floor.  Hence (1.2) makes the total truncation error as small as desired in
both orders, uniformly in the active times.  After truncation, every flat
window lies in a compact box `K_0`; denote that atom state by `Z`.  Adjoin
separately all finitely many bounded payload and polarization coordinates
needed by (1.1), obtaining a compact factor `K_1` with state `Y`.  The full
unmarked state is `S=(Z,Y)` in `K=K_0 times K_1`.

The hard atom is one fixed Borel set `B subset K_0`; write

```text
M=1_B(Z).                                           (1.3)
```

The response payload can be taken to be one fixed continuous coordinate
function `Phi in C(K)` after the state has been enlarged.  Equivalently, put
the mark itself in a separate discrete coordinate and use the compact
marked space

```text
Ktilde=K times {0,1}.                               (1.4)
```

The finite-row marked law is the pushforward of the physical source by
`x ->(Z_(a,b)(x),Y_(a,b)(x),M_(a,b)(x))`.  It is supported on the Borel graph (1.3),
but that graph need not be closed.

---

## 2. One common nested extraction

The next lemma keeps the two orders on one pair of sequences.  This is
needed for a legitimate double-limit comparison.

### Lemma 2.1 (common two-order marked extraction)

For any array of probability laws `lambda~_(a,b)` on a compact metric space,
there are cofinal subsequences `A=(a_i)` and `B=(b_j)` such that

```text
for every i,   lambda~_(a_i,b_j) -> kappa~_(a_i)  as j->infinity,
               kappa~_(a_i) -> Lambda~_(ab)       as i->infinity,

for every j,   lambda~_(a_i,b_j) -> rho~_(b_j)    as i->infinity,
               rho~_(b_j) -> Lambda~_(ba)         as j->infinity.       (2.1)
```

#### Proof

First diagonalize in `b` over the countably many original `a` indices, so
every inner row law converges.  Pass in `a` so the resulting inner-limit laws
converge.  Inside that `a` subsequence, diagonalize over the retained
countable `b` indices so every reverse inner column law converges.  Finally
pass once more in `b` so those reverse inner laws converge.  Every later
pass is a subsequence of a sequence on which the earlier law already
converged, so all four convergences coexist.  Compactness of the probability
law space supplies each extraction.  QED.

Apply Lemma 2.1 to the marked physical laws on `Ktilde`, with every finite
response coordinate adjoined.  If the two ordered scalar limits of `H`
exist ordinarily, passage to `A,B` does not change them.  Since the marked
coordinate function `(S,M) -> M Phi(S)` is continuous on `Ktilde`, (2.1)
gives

```text
lim_i lim_j H(a_i,b_j)
 =int M Phi dLambda~_(ab),

lim_j lim_i H(a_i,b_j)
 =int M Phi dLambda~_(ba).                         (2.2)
```

This is the honest nested-law representation.  Extracting only the
unmarked laws on `K` does not justify (2.2) for a discontinuous atom.

The word *ordinary* is important.  If the original two iterated limits
exist on the whole declared cofinal sequences, every further subsequence has
the same values.  If one starts only with two chosen subsequential values,
Lemma 2.1 represents those values but does not upgrade them to ordinary
limits or to whole-table WAP.

Every R-730 tail-legality and separation requirement which is already
eventual on the declared sequences survives further cofinal thinning.  The
lemma does not license a row-dependent reader.

---

## 3. Exact common-surrogate criterion

Let `pi_0:Ktilde->K_0` be the atom-state projection and put

```text
Gamma=Lambda~_(ab)+Lambda~_(ba).                   (3.1)
```

The closure in `L2(Gamma)` of continuous functions pulled back through
`pi_0` is the whole subspace `L2(sigma(Z),Gamma)`.  Orthogonal projection of
the mark coordinate `M` onto this subspace is `E_Gamma(M|Z)`.  Therefore

```text
delta_com^2
 :=inf_(g in C(K_0)) int|M-g(Z)|^2dGamma
  =int|M-E_Gamma(M|Z)|^2dGamma
  =int Var_Gamma(M|Z)dGamma.                       (3.2)
```

The first equality uses regularity of finite Borel measures on compact
metric spaces: continuous functions are dense in `L2` of the projected
measure.  Formula (3.2) is the exact common graph defect.

### Proposition 3.1 (two-law transfer; no whole-table supremum)

Assume `delta_com=0`.  For every `epsilon>0` there is one bounded continuous
`g:K_0->[0,1]`, fixed independently of `a,b`, such that replacing `M` by
`g(Z)` changes each value in (2.2) by at most `epsilon`.

If the flat-window coordinate algebra separates points of `K_0`, the same is
true with `g` replaced by one finite polynomial/cylinder surrogate.  Hence,
if the two ordered values of every such frozen finite surrogate agree, the
two hard values in (2.2) agree.

#### Proof

By (3.2), choose `g` with

```text
||M-g(Z)||_(L2(Gamma))
 <epsilon/(1+||Phi||_infinity).                    (3.3)
```

For either `sharp in {ab,ba}`, Cauchy--Schwarz gives

```text
|int(M-g(Z))Phi dLambda~_sharp|
 <=||Phi||_infinity
   ||M-g(Z)||_(L2(Lambda~_sharp))
 <epsilon.                                         (3.4)
```

For fixed outer index, the inner laws in (2.1) integrate `g Phi`
continuously; their outer laws do the same.  Thus the ordered values of the
surrogate table along `A,B` are exactly

```text
int g(Z)Phi(Z,Y)dLambda~_(ab),
int g(Z)Phi(Z,Y)dLambda~_(ba).                     (3.5)
```

No finite-row error supremum occurs.  Stone--Weierstrass uniformly
approximates `g` on the compact clipped flat-window box by a finite polynomial in
the frozen coordinate algebra.  Its additional response error is bounded by
the uniform polynomial error times `||Phi||_infinity`.  If every finite
surrogate has equal values, (3.4), followed by `epsilon->0`, proves equality
for the hard response.  QED.

The proposition extends verbatim to the finite retained R-749 atom/payload
catalogue: put all mark coordinates in a finite vector and use the sum of
their squared errors with their fixed response weights.  It also permits a
countable weighted sum of inner and outer laws.  Such a sum can make one
surrogate accurate for every fixed inner law, but pointwise inner accuracy
alone does not control the outer limit.  The two final laws in (3.1) are
what directly control the two scalar values.

The theorem proves that R-765's rectangular whole-table norm is unnecessary
for this narrow handoff.  It does not prove `delta_com=0`.

---

## 4. When the mark graph survives

At every finite row, `M=1_B(Z)`.  Weak marked limits retain this identity
away from the topological boundary of `B`.  More precisely, any failure of

```text
M=1_B(Z)                                            (4.1)
```

under a marked cluster law is supported over `partial B`.  Consequently

```text
(pi_0)_*Lambda~_(ab)(partial B)
 =(pi_0)_*Lambda~_(ba)(partial B)=0                (4.2)
```

is sufficient for (4.1) under both laws and hence for `delta_com=0`.

Boundary-nullity is sufficient, not necessary.  Even if a projected law
charges the boundary, the marked lift might still choose the same Borel
representative deterministically.  In that case `M=1_B(Z)` still holds and
ordinary `L2` regularity approximates the Borel indicator under the sum law;
no boundary hypothesis is needed.  What is necessary and sufficient is the
zero conditional-variance statement (3.2).

R-749 chooses continuity-set representatives under its completed grouped
law.  The physical same-source graph rows, and their two nested cluster
laws, can be singular with respect to that law.  Therefore completed-law
boundary-nullity does not imply (4.2).  This is the exact place where the
proposed two-law argument can fail.

---

## 5. Exact moving-boundary stress

Let the compact atom state be `K_0=[-1,1]` and define, for positive
integers `a,b`,

```text
s_(a,b)= 1/(a+b),   b>a,
          0,         b=a,
         -1/(a+b),   b<a,

M_(a,b)=1_[0,infinity)(s_(a,b)).                   (5.1)
```

Take `Phi=1`.  For each fixed `a`, eventually `b>a`, whereas for each fixed
`b`, eventually `a>b`.  Hence

```text
lim_a lim_b M_(a,b)=1,
lim_b lim_a M_(a,b)=0.                             (5.2)
```

In both orders the unmarked atom state converges to zero at the inner and outer
stages.  Thus

```text
Lambda_(ab)=Lambda_(ba)=delta_0                   (5.3)
```

on `K_0`.  The marked laws remember the approach side:

```text
Lambda~_(ab)=delta_((0,1)),
Lambda~_(ba)=delta_((0,0)).                        (5.4)
```

For one common value `c=g(0)`, the squared error under their unnormalized
sum is

```text
(1-c)^2+c^2 >=1/2.                                 (5.5)
```

Thus `delta_com^2=1/2`.  Every continuous surrogate has both ordered limits
equal to `g(0)`, so it cannot approximate the two hard values simultaneously
to error below `1/2`.

Changing (5.1) to the open half-line makes the other order agree with the
chosen boundary representative; it still cannot make both orders agree.
Likewise, common `L2(delta_0)` approximation of the unmarked Borel function
sees only its declared value at zero and misses one marked limit.  This
directly refutes the step

```text
two unmarked final laws + L2 regularity
 -> transfer of two hard iterated values.           (5.6)
```

The stress is an exact compact quantifier model.  It is not asserted to be
a literal separated one-`T` R-749 graph row or a counterexample to multiple
mixing.  It identifies the missing graph-closure property which such an
origin theorem would have to supply.

The same table also shows why a whole-table supremum is stronger than two
value transfer in the opposite direction.  The diagonal table
`D(a,b)=1_(a=b)` has supremum one but both ordered iterated values zero.  A
two-order seminorm may ignore it even though uniform approximation cannot.

---

## 6. Adaptive-grid closure for the freely chosen R-749 label

There is a genuine measure-theoretic repair when the R-749 grid itself has
not yet been frozen.

Fix in advance the mesh, clipping, maximum label count, and any prescribed
finite family of fixed-depth adjacent-swap chronologies and raw response
catalogues.  Start with their unmarked compact laws and apply the common
extraction of Lemma 2.1 successively to that finite family.  Retain the
countable family consisting of

```text
the completed grouped law;
every forward inner law kappa_(a_i);
every reverse inner law rho_(b_j);
all of the finitely many ordered outer laws.        (6.1)
```

For one real flat-window coordinate, each law in (6.1) has at most countably
many atoms.  A countable family therefore has only countably many forbidden
thresholds.  Choose every threshold of the finite grid outside that union.
For a finite-dimensional window, do this coordinate by coordinate.  Every
grid-cell boundary is then null for every law in (6.1).

The thresholds may be perturbed inside an arbitrarily fine prescribed mesh.
Thus the clipping/grid quantization still approximates the time-zero flat
in grouped `L2`, and R-749's conditional-expectation lower bound remains
valid.  Rare-atom deletion is performed only after this grid is fixed; its
fourth-moment loss estimate depends on the label count and atom floor, not
on the exact threshold locations.

This proves the following scoped statement:

```text
unmarked common two-order thinning + freedom to choose a new R749 grid
 -> one new finite label whose cells are continuity sets for every
    nested law in both orders.                     (6.2)
```

For this newly designed label, the marked graph relation survives every
nested limit in the prescribed finite family.  Proposition 3.1 supplies one
common surrogate for the two orders of each swap without a whole-table
supremum.  Because the family of outer laws and retained atoms is finite, one
may sum them all when choosing the continuous approximation; one frozen
finite polynomial catalogue then works for the whole prescribed family.

### 6.1 Quantifier and chronology audit

The construction has the joint existential form

```text
there exist cofinal legal subsequences A,B and one grid G such that
all G-cell boundaries are null for all nested unmarked laws on A,B. (6.3)
```

The unmarked law arrays, their raw flat/payload coordinates, and the
legality of `A,B` are independent of `G`.  Hence extracting `A,B` before
discovering the threshold locations is proof-order dependence only.  Once
the witness triple in (6.3) is found, display the same existential witnesses
in the order

```text
fix G, its grouped weights and retained finite catalogue;
then let the active indices range through the already certified A,B tails.
                                                               (6.4)
```

No formula in `G` reads the current indices.  Marked convergence along the
tails follows from boundary-nullity and the mapping theorem, rather than
from applying R-730's rate-acceleration lemma to a future-selected test.
Every eventual arithmetic/separation condition survives the common
thinning.  Thus (6.4) meets the fixed-depth previsibility needed for the
two-order scalar handoff.

This does **not** prove transfer for an arbitrary atom frozen before the
unmarked laws are inspected.  The chosen grid changes its atoms `A_gamma`,
probabilities `p_gamma`, conditional means, and rare-atom subcatalogue.  The
scope is existential because R-749 itself is free to choose the quantizer
grid.  Its positive grouped lower frame survives: at fixed mesh and label
count the reconstruction error, projection-rank bound, and fourth-moment
rare-atom deletion estimate do not depend on the threshold locations.

Nor does the argument prove whole-table WAP or equality on arbitrary
unthinned sequences.  It transfers the prescribed finite family of ordered
values on the common legal witness tails, which is exactly the scoped
fixed-depth cylinder handoff.

---

## 7. Handoff

The correct fixed-depth target is weaker than R-765's product-tail sup norm.
Only the two final marked laws matter, and Proposition 3.1 gives the exact
response-weighted two-order transfer once their common graph defect vanishes.

For an arbitrary already frozen atom, the remaining statement is precisely:

```text
every two-order marked cluster pair generated by the actual retained
R749 atom satisfies

Var_(Lambda~_(ab)+Lambda~_(ba))(M|Z)=0.             (7.1)
```

Equivalently, the hard atom must not split over its boundary differently in
the two chronological orders.  A common boundary-null theorem for the two
physical nested flat laws is sufficient.  Completed-law continuity, an
unmarked weak limit, or common `L2` approximation under the projected laws
does not establish it.

If (7.1) is proved, that universal fixed-atom transfer closes without any
whole-table uniform estimate.  It is not needed for the existential R-749
construction: Section 6 chooses one grid for which (7.1) holds
simultaneously for the prescribed finite family of swap chronologies.

Accordingly the fixed-depth hard-atom transfer gate has the following final
scope:

```text
G_flat-previsible-table(d) for one freely chosen R749 witness
 and a prescribed finite family of ordered swap values;        PROVED

G_flat-previsible-table for every previously frozen hard atom
 or uniformly over the whole active table;                     NOT PROVED,
                                                               unnecessary.
```

The separate polynomial graph gates (`G_corner-transpose-defect`,
`G_PG-HA`, and the relevant cycle statements) are still needed to make the
surrogate ordered values equal.  R-767B removes the false table-uniformity
demand and closes the existential hard-reader transfer; it does not close
those graph gates, later row release, or the multiple-mixing theorem.
