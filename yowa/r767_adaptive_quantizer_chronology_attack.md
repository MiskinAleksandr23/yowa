# R-767C: adaptive boundary-null quantizer chronology

## 0. Verdict

**`G_flat-previsible-table` CLOSES in its exact fixed-depth, fixed-witness
scope.**  Fix one hierarchy depth and the concrete cofinal sequences used by
the two ordered limits (or any finite family of already specified adjacent
swap orders).  Before introducing a hard label, one may simultaneously thin
those sequences so that every required **unmarked** inner and outer graph law
exists.  The collection of resulting laws is countable.  A single translate
of a preassigned fine finite grid can then be chosen so that every grid cell
is a continuity set for every law in that collection.  After this choice the
label, its grouped atom masses, the retained rare-atom subcatalogue and all
response weights are frozen.  Portmanteau and one common continuous cutoff
then transfer the same label through both ordered limits.

This order is not circular and is not a source-previsibility violation:

```text
fixed witness sequences
 -> unmarked compact graph laws and a common thinning
 -> one deterministic boundary-null grid translate
 -> frozen marked catalogue
 -> marked inner and outer limits.                         (0.1)
```

The word "previsible" forbids a mark depending on the current finite row
index or on a random future source coordinate.  It does not require a
continuity set to be named before the deterministic limiting measure or the
subsequence used in a proof is known.  Once the grid in (0.1) is selected,
the same measurable cells are used at every remaining row.

The R-749 positive grouped response survives this order.  Its clipping error,
mesh reconstruction error, label-cardinality bound and projection trace bound
are uniform in the **location** of the grid thresholds.  The rare-atom loss
depends only on the cardinality bound and the fourth-moment constant.  Thus
the mesh and its cardinality bound may be fixed first, while only its translate
is selected after the unmarked laws.

The conclusion is deliberately narrower than a whole-table WAP theorem.  It
does not transfer a hard atom prescribed before the witness sequences are
known, and it does not produce one grid working for every witness sequence
which might be chosen later.  The exact stress

```text
s_(a,b)=t+sgn(b-a)/(a+b),       chi_t=1_[t,infinity)       (0.2)
```

has both unmarked ordered limits equal to `delta_t`, while the two hard-marked
ordered limits are `1` and `0`.  It proves

```text
one grid first -> every future witness family;                 FALSE
every fixed finite witness family -> a common grid later;      PROVED. (0.3)
```

Accordingly R-765's stronger graph-uniform product-tail approximation remains
unproved, and R-766's `G_corner-transpose-defect` and `G_PG-HA` remain open.
R-767C removes only `G_flat-previsible-table`.  No multiple-mixing theorem and
no graph-origin counterexample is claimed.

---

## 1. The unmarked compact state and the two orders

Freeze a depth `d`, all earlier hierarchy choices, the finite orbit window,
the clipping level and the finite response/polarization catalogue.  At this
fixed depth there are only finitely many word and payload occurrences.  Clip
the flat-window coordinates into a compact box and, when necessary, truncate
the finitely many `L2` payload occurrences before taking graph laws.  The
resulting unmarked state has values in a compact metrizable space `K`.

The truncation is harmless in the present scope.  Every occurrence is a
translate of one fixed `L2` payload and every graph row has the correct
one-coordinate marginal.  Cauchy--Schwarz therefore makes the total error of
the finite catalogue as small as desired, uniformly in the row parameters.
The truncation level may depend on `d`; no cross-depth bound is asserted.

Let `(a_n)` and `(b_m)` be the two concrete cofinal source sequences and let

```text
lambda_(n,m) in Prob(K)                                (1.1)
```

be the joint unmarked graph law needed for the response.  If several arms,
polarizations or adjacent swaps are required, put their finitely many compact
states into one finite product `K`.  Thus one law (1.1) carries the entire
finite catalogue.

### Lemma 1.1 (simultaneous two-order extraction)

After passing to common cofinal subsequences, there are laws

```text
lambda_n^B = lim_m lambda_(n,m),
Lambda_AB  = lim_n lambda_n^B,

lambda_m^A = lim_n lambda_(n,m),
Lambda_BA  = lim_m lambda_m^A.                       (1.2)
```

The same statement holds simultaneously for any finite family of active
swap orders.  If scalar iterated limits already existed on the original
witness sequences, their values are unchanged by this thinning.

#### Proof

`Prob(K)` is compact metrizable.  First choose a subsequence of `(b_m)` by a
diagonal argument so that `lambda_(n,m)` converges for every one of the
countably many fixed `n`.  From `(a_n)` choose a subsequence on which every
column indexed by the retained `m` converges.  Row convergence survives this
second thinning.  Thin `(a_n)` once more so that the row-limit laws have an
outer limit, and thin `(b_m)` once more so that the column-limit laws have an
outer limit.  All previously obtained convergences survive.

For finitely many swap orders and finitely many response states, repeat the
same diagonal argument on their finite product.  A subsequence preserves an
already existing ordinary or iterated scalar limit.  Pairwise separation and
all finite lower gap requirements are likewise preserved by cofinal thinning.
QED.

The laws which a hard grid must respect form the countable family

```text
M={lambda^grp, Lambda_AB, Lambda_BA}
  union {lambda_n^B:n>=1}
  union {lambda_m^A:m>=1},                            (1.3)
```

enlarged by only a countable union when finitely many adjacent swap orders are
handled together.  Here `lambda^grp` is the completed grouped law used by
R-749; in the physical grouped chronology it is the corresponding ordered
limit in (1.2).

---

## 2. One common boundary-null grid

Write the clipped flat-window part of `K` as a compact subset of `R^J`.
Fix a mesh `h>0` before choosing any threshold locations.  For
`tau=(tau_1,...,tau_J) in [0,h)^J`, use coordinate cuts

```text
x_j=tau_j+kh,                 k in Z.                (2.1)
```

Only finitely many of these cuts meet the compact box.

### Lemma 2.1 (countable simultaneous continuity grid)

There is a `tau` for which every cell of (2.1) is a continuity set for every
law in `M`.

#### Proof

For a probability measure `mu` and coordinate `j`, its marginal has at most
countably many atoms.  The bad values of `tau_j` are the residues modulo `h`
of those atoms.  Taking the union over the countable family `M`, the finitely
many coordinates and all integer cuts still gives a countable subset of
`[0,h)`.  Choose each `tau_j` outside it.

The relative boundary of a grid cell is contained in the union of its
coordinate cut hyperplanes.  Every such hyperplane has zero mass under every
`mu in M`, so every cell is a simultaneous continuity set.  QED.

This argument also permits a single scalar translate `tau` shared by all
coordinates: the union of the corresponding bad residues remains countable.
Allowing coordinatewise translates merely simplifies notation.

If `C` is a cell, `mu_k -> mu`, and `mu(partial C)=0`, then for every bounded
continuous payload `phi`,

```text
int_C phi dmu_k -> int_C phi dmu.                   (2.2)
```

This is the continuity-set form of Portmanteau, applied after approximating
`1_C phi` from above and below.  Because the boundary is null for every inner
and outer law in (1.3), equation (2.2) may be used at every stage of both
iterated limits.  No row-dependent atom approximation is introduced.

---

## 3. The R-749 lower frame is uniform in the grid translate

Let

```text
Z_d=(clip_K(U_d^ell v_d))_(|ell|<=H) in [-K,K]^J,  (3.1)
L_(d,tau)=Q_(h,tau)(Z_d),
P_(d,tau)=E(.|sigma(L_(d,tau))).                    (3.2)
```

Choose a representative value for the time-zero coordinate in each grid
cell.  Independently of `tau`, its distance from the clipped time-zero value
is at most `h` (or the Euclidean cell diameter if several coordinates are
reconstructed).  Hence

```text
||(I-P_(d,tau))v_d||_2
 <=||v_d-clip_K(v_d)||_2+h.                         (3.3)
```

Indeed the cell representative is `sigma(L_(d,tau))`-measurable and
conditional expectation is the best `L2` approximation.  R-438's registered
fourth-moment bound chooses `K` so that the first term is small uniformly in
the amplified depths.  Choosing `h` next gives a prescribed error `epsilon`
for **every** translate `tau`.

The number of cells satisfies

```text
m_(d,tau)<=m_0=m_0(K,h,J)<infinity,                (3.4)
```

again independently of `tau` and `d`.  With `N_d=r^d`, the R-749 projection
and trace estimates therefore give

```text
T_(d,tau)=<v_d,P_(d,tau)v_d>
          >=||q||_2^2-epsilon^2,

D_(d,tau)=N_d^(-1)sum_w||P_(d,tau)X_w||_2^2
          <=m_0||q||_2^2/N_d,                      (3.5)

E_(d,tau)^grp=T_(d,tau)-D_(d,tau)
          >=||q||_2^2-epsilon^2-m_0||q||_2^2/N_d. (3.6)
```

No threshold location occurs on the right side.

For atom masses `p_gamma` under `lambda^grp`, retain only
`p_gamma>=delta`.  Exactly as in R-749, the uniform fourth moment gives a
loss at most

```text
m_0 C_4^2 sqrt(delta).                              (3.7)
```

The retained weights satisfy `p_gamma^(-1)<=delta^(-1)`.  Thus one may choose
`epsilon`, `K`, `h`, `delta` and then a sufficiently large `d` using only the
translate-free bounds (3.3)--(3.7).  At that `d`, extract the unmarked laws,
choose `tau` by Lemma 2.1, and only then evaluate `p_gamma` and freeze the
retained atom list.  The lower bound remains

```text
E_(d,delta,tau)^grp
 >=||q||_2^2-epsilon^2-m_0||q||_2^2/N_d
   -m_0 C_4^2 sqrt(delta)>0.                        (3.8)
```

An atom whose mass happens to equal `delta` causes no instability: the
retained set is defined once from the grouped law and then kept fixed.  If a
strict separation from the cutoff is desired, `delta` can be chosen outside
the finite set of atom masses after the grid is fixed, without altering
(3.7).

---

## 4. One surrogate for both ordered values

Fix the boundary-null grid and the retained atom set from Section 3.  The
hard marked response is now a finite linear combination of terms containing
cell indicators.  Equation (2.2), first along every inner limit and then
along the corresponding outer limit, shows that both hard ordered values are
the evaluations of the same frozen cell formula under `Lambda_AB` and
`Lambda_BA`, respectively.

To obtain the continuous flat surrogate used in R-765--R-766, let `C_gamma`
be a retained grid cell.  Since

```text
(Lambda_AB+Lambda_BA)(partial C_gamma)=0,           (4.1)
```

regularity and Urysohn's lemma give continuous functions
`psi_(gamma,L)` in `[0,1]` converging to `1_(C_gamma)` in `L1` of both outer
laws.  There are finitely many retained atoms, and their weights are bounded
by `delta^(-1)`, so one common `L` makes the total response error in **both**
ordered values arbitrarily small.  Outer convergence in (1.2) gives the same
eventual control after the inner limits have been taken.

On the compact finite-coordinate range, Stone--Weierstrass replaces this
finite continuous list by one finite polynomial/pure-tensor list uniformly.
All its coefficients, truncation levels, occurrence colors and atom weights
are then frozen before either active parameter is sent farther out.  This is
precisely the two-order transfer requested by
`G_flat-previsible-table`.

Notice what was not used.  There is no uniform absolute continuity of all
finite graph rows with respect to the completed law and no uniform
approximation over a rectangular product tail.  Only the two specified
nested limits, and finitely many specified swap orders, are transferred.

---

## 5. Proof-order selection versus source-previsibility

The apparent conflict comes from reversing two different quantifiers.

### 5.1 Legal proof-order selection

Weak convergence of probability laws is already a statement for every
bounded continuous test.  Once its limiting law is known, Portmanteau also
applies to every continuity set of that law, even if that continuity set was
chosen after the law was identified.  One does not need to reselect the
finite rows to make this true.

Equivalently, if later finite-row approximations are desired, the chronology
is

```text
completed unmarked law -> boundary-null cells -> finite test catalogue
 -> choose still later row indices.                            (5.1)
```

This respects R-730's rule that the finite catalogue be fixed before those
later row indices are chosen.  The earlier subsequence used to identify the
unmarked law is not being evaluated with a moving test; it supplies the
measure from which one deterministic continuity grid is selected.

### 5.2 Forbidden source dependence

The following would still be invalid:

```text
tau=tau_(n,m),
C=C_(n,m),
Gamma_delta=Gamma_delta(n,m),                       (5.2)
```

or choosing a random mark from the completed future coordinate of the same
current source row.  In (5.2) there is no single test to which weak
convergence or mixing applies.  R-749's canonical prefix-face no-go also
continues to rule out a label which is required to be measurable in that
small source face.  The adaptive grid here is not claimed to factor through
that face; it is a deterministic test fixed on the whole finite source state.

### 5.3 No marked-witness circularity in the declared scope

The sequences in R-767C are the already specified source sequences defining
the two hierarchy orders.  They are selected and thinned using only unmarked
compact laws.  The eventual label is an existential choice in R-749, not a
hard atom fixed by the theorem statement.  Therefore redesigning its threshold
locations does not change a premise or a previously declared marked witness.

If instead one starts with a particular hard response table, chooses witness
sequences because that table fails WAP, and then changes the hard label after
seeing the witnesses, the new table need not have the same witnesses.  That
different quantifier order is not licensed here and is exactly what the next
stress separates.

---

## 6. Exact boundary and quantifier stress

Fix `t in R` and, for positive integers `a,b`, put

```text
s_(a,b)^t=t+sgn(b-a)/(a+b),
chi_t(x)=1_[t,infinity)(x).                          (6.1)
```

The diagonal value is irrelevant.  For every fixed `a`, eventually `b>a`, so

```text
lim_b s_(a,b)^t=t from above,
lim_b chi_t(s_(a,b)^t)=1.                           (6.2)
```

For every fixed `b`, eventually `a>b`, so

```text
lim_a s_(a,b)^t=t from below,
lim_a chi_t(s_(a,b)^t)=0.                           (6.3)
```

Consequently

```text
lim_a lim_b delta_(s_(a,b)^t)=delta_t
 =lim_b lim_a delta_(s_(a,b)^t),

lim_a lim_b chi_t(s_(a,b)^t)=1,
lim_b lim_a chi_t(s_(a,b)^t)=0.                     (6.4)
```

Thus equal unmarked outer laws do not transfer a **preassigned** hard mark
whose boundary carries their mass.  This is the exact fixed-hard-atom defect.

On the other hand, if a grid boundary `c` satisfies `c!=t`, then a whole
neighborhood of `t` lies in one grid cell.  Both inner tails in (6.2)--(6.3)
eventually enter that same cell, and the two cell-marked ordered values agree.
Choosing the grid after the fixed law `delta_t` simply avoids the one bad
residue `t mod h`.

Finally, if the grid is chosen **first**, an adversary may take `t` equal to
one of its boundaries and use (6.1).  Hence no grid is safe for every witness
family selected later.  The stress proves the precise quantifier separation

```text
forall fixed finite witness families, exists one safe grid;    TRUE
exists one grid, forall future witness families, it is safe;   FALSE. (6.5)
```

It does not contradict the R-767C construction, whose quantifiers are the
first line of (6.5).

---

## 7. Final ledger

```text
fixed finite family of source witness orders
 -> simultaneous unmarked nested cluster laws;                 PROVED

countable family of compact laws + fixed mesh
 -> one common boundary-null translate;                         PROVED

adaptive threshold locations
 -> loss of R-749 grouped lower frame;                           FALSE
    (mesh error, rank and rare-atom loss are location-uniform)

those laws + that frozen grid
 -> one common continuous/polynomial two-order surrogate;       PROVED

G_flat-previsible-table at fixed depth and fixed witnesses;     CLOSED

fixed hard atom with boundary charged by an outer law
 -> transfer from unmarked laws;                                FALSE

one grid fixed before every possible future witness family;    FALSE

graph-uniform rectangular product-tail approximation / WAP;    OPEN
G_corner-transpose-defect;                                      OPEN
G_PG-HA;                                                        OPEN.
```

The adaptive grid removes a genuine quantifier obstruction, but only the
one named here.  It supplies neither the remaining corner-mark symmetry nor
the reverse-HA graph-origin theorem, and it does not complete the full
chronology or the universal theorem.
