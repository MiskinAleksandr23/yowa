# Independent hostile audit of R-766A exact corner transpose

## 0. Verdict

**ACCEPT, WITH THE ROOT-COUNT FIREWALL ESSENTIAL.**  The revised primary's
finite corner involution, offset signs, natural coefficient symmetry of the
canonical full expansion, and negative offset-mark firewall are correct.
The main conclusion that the complete four-corner response is not formally
transpose closed is accepted.

The revision correctly enforces the decisive typing point.  With the
primary's incidence convention

```text
A(c)=k or 0,              theta(c)=i or 0,
r=s+1,                    i,k in {1,...,s},         (0.1)
```

an all-`10` catalogue never uses the root label `0`.  It therefore cannot
be a surjective full-top all-two sector on `r` labels.  Rerooting by a
common translation does not increase the number of distinct incidence
blocks.  The all-`10` symmetry is a correct finite identity on a nonroot,
at-most-`s`-coordinate subcatalogue, but it is lower-order/proper-face
relative to the hard `r=s+1` top corner.  The revised ledger now states
exactly this and does not use the algebraic symmetry as a hard-sector
closure.

In fact the root count gives a stronger exact statement.  In any
surjective all-two chart let `n_01` be the number of occurrences with both
active incidences equal to the root.  Since both root fibers have size two,

```text
n_00=n_11=2-n_01.                                  (0.2)
```

If `n_01=2`, the two root blocks of the matching partitions coincide, so
the chart is not fully transverse.  Hence every fully transverse
surjective all-two chart has

```text
n_01<=1,             n_00>=1,             n_11>=1. (0.3)
```

Thus the hard top cycle necessarily contains the side corners carrying
the possible offset defect.  The primary's `r=3` ledger is a valid local
template, and it extends explicitly to one connected alternating `2r`-cycle
for every relevant `r>=5`; that extension is supplied below.

The corrected ledger is

```text
exact corner map sigma and offset transport Delta;             PROVED

canonical natural-address weights, including polarization;
                                                                INVARIANT

all-10 natural subcatalogue
 -> exact finite transpose symmetry;                            PROVED,
                                              lower-coordinate only

all-10 natural subcatalogue
 -> surjective r-label full-top all-two sector;                 FALSE

surjective fully transverse all-two sector
 -> contains at least one 00 and one 11 occurrence;             PROVED

natural address symmetry
 -> marked active-parameter transpose symmetry;                 FALSE
                                             without offset/color closure

full frozen surrogate response
 -> equal first-swap limits;                                    OPEN as
                                      G_corner-transpose-defect

hard atom -> one previsible two-order surrogate;                OPEN as
                                      G_flat-previsible-table

non-all-two reverse HA graph tail;                              OPEN as
                                      G_PG-HA.
```

No blanket first-swap closure, graph counterexample, or multiple-mixing
theorem follows.

---

## 1. Independent corner and offset calculation

Write

```text
L_i=p_i(a_j),                 R_k=p_k(b_(j+1)),
t_(epsilon,i;eta,k)(a,b)
 =(1-epsilon)L_i+epsilon p_i(b)
  +(1-eta)p_k(a)+eta R_k.                           (1.1)
```

Directly exchanging the two active parameter values gives the following
complete table.

```text
c          t_c(b,a)             sigma(c)      t_(sigma c)(a,b)   Delta_c

10(i,k)   p_i(a)+p_k(b)         10(k,i)       p_k(b)+p_i(a)       0
01(i,k)   L_i+R_k               01(i,k)       L_i+R_k             0
00(i,k)   L_i+p_k(b)            11(k,i)       p_k(b)+R_i          L_i-R_i
11(i,k)   p_i(a)+R_k            00(k,i)       L_k+p_i(a)          R_k-L_k
                                                               (1.2)
```

Therefore

```text
t_c(b,a)=t_(sigma c)(a,b)+Delta_c,
Delta_(sigma c)=-Delta_c.                          (1.3)
```

The map is an involution and exchanges the incidence pair:

```text
(A(sigma c),theta(sigma c))=(theta(c),A(c)).       (1.4)
```

Adding `Delta_c` to the frozen offset of that same occurrence is exactly
the payload transport `f -> U^[Delta_c]f`.  With this transport the marked
map `hatsigma` satisfies

```text
F_(hatsigma q)(a,b)=F_q(b,a).                      (1.5)
```

The sign in every side row of (1.2) is therefore correct.  The Hermitian
arm swap only conjugates the scalar and interchanges the two response arms;
it does not implement (1.2).

Stationarity removes one **common** offset added to every occurrence in a
scalar moment.  It does not remove an offset vector merely because its
entries sum to zero.  The witness below has entries

```text
(R_1-L_1,0,L_1-R_1,0,...,0),                       (1.6)
```

which are nonconstant when `L_1!=R_1`.  An exact finite cyclic calculation
with one common payload gives different natural and transported moments;
so (1.6) is a real relative mark, not a rerooting artifact.

---

## 2. Root counting and the scope of the all-`10` identity

For a raw corner, the incidence pair is

```text
10(i,k): (k,i),          00(i,k): (k,0),
11(i,k): (0,i),          01(i,k): (0,0).            (2.1)
```

All `i,k` are nonroot roles.  Hence a catalogue made only of `10`
occurrences has

```text
0 notin image(A),             0 notin image(theta). (2.2)
```

It cannot be surjective onto `{0,1,...,s}`.  Subtracting one common active
time from the whole correlation only renames one of the existing incidence
values; it cannot increase `|image(A)|` or `|image(theta)|`.  Thus rerooting
does not repair (2.2).

Now suppose both maps are surjective and all-two.  Count occurrences by
their root pattern.  The `A=0` fiber consists precisely of the `01` and
`11` occurrences, while the `theta=0` fiber consists precisely of the
`01` and `00` occurrences.  Both fibers have cardinality two, giving

```text
n_01+n_11=2,              n_01+n_00=2,             (2.3)
```

and hence (0.2).  If `n_01=2`, exactly the same two occurrences form both
root blocks.  The perfect matchings then share an edge, so
`P meet Q!=hat 0`.  Full transversality proves (0.3).

This also shows why a fixed inactive factor cannot be silently absorbed to
turn the hard sector into all-`10`.  An exact absorption preserves the
number of distinct active incidence pairs.  The `00` and `11` occurrences
required by (0.3) each move under one active axis and cannot be replaced by
a color on a `10` occurrence without changing that pair.

The primary's all-`10` calculation is nevertheless algebraically correct:
`sigma` maps `10(i,k)` to `10(k,i)`, and every offset gap is zero.  It is a
sufficient zero-defect subcatalogue and is not claimed to be maximal; `01`
also has zero individual gap, and any complete marked `hatsigma`-orbit
closes.  The needed revision is solely its classification as a hard
surjective transverse all-two response sector.

---

## 3. A physical side-corner cycle for every `r>=5`

The six-occurrence `r=3` chart is not by itself in the least-failure range,
but it stabilizes without changing its side defect.  For arbitrary `r>=3`
put

```text
O={(i,e):0<=i<r, e in {0,1}},
A(i,e)=i,
theta(i,0)=i-1 mod r,
theta(i,1)=i.                                      (3.1)
```

The `A`-blocks and `theta`-blocks are perfect matchings.  Their union is the
connected alternating cycle

```text
A_0-Q_0-A_1-Q_1-...-A_(r-1)-Q_(r-1)-A_0,          (3.2)
```

up to reversing the displayed orientation.  Every coefficient pair
`(A(x),theta(x))` is distinct, so the matchings share no edge.

Use the following raw corners:

```text
(0,0): 11(r-1,1),              (0,1): 01(1,1),
(1,0): 00(1,1),                (1,1): 10(1,1),

(i,0): 10(i-1,i),              (i,1): 10(i,i)
                                      for 2<=i<r.   (3.3)
```

Every role in (3.3) lies in `{1,...,r-1}` and (2.1) recovers (3.1)
exactly.  Thus the ledger is physically typed after adjoining the formal
root, for every relevant `r>=5`; it is not a lower-order or non-all-two
chart.

Only two gaps are nonzero:

```text
Delta_(0,0)=R_1-L_1,
Delta_(1,0)=L_1-R_1.                               (3.4)
```

They sum to zero but are not a common translate.  The other `2r-2`
occurrences have zero gap.  The extension therefore proves exactly the
scope needed by the negative audit: the side-offset obstruction survives
inside a connected, fully transverse, surjective all-two top chart for all
least-failure orders under discussion.

It does not prove that the actual physical response coefficient of this
chart is nonzero.  The finite common-payload stress only refutes the formal
claim that stationarity or address relabeling identifies the two marked
moments.

---

## 4. Canonical coefficient and polarization audit

For the full Cartesian flat-polynomial expansion, one raw word occurrence
has a coefficient depending on its polynomial multiindex, arm,
conjugation flag, and equality/polarization datum, but not on the name of
the internal word address.  Applying `sigma` at the two active digit slots
is a bijection of the full word alphabet.  Therefore it preserves:

1. `u!=w` and every equality or collision partition of word addresses;
2. all block sizes, hence every partition-lattice/Moebius coefficient;
3. the response arm and conjugation flags, which are transported rather
   than recomputed from the corner name; and
4. the common factors `p_gamma^(-1)` and the polynomial coefficients.

Consequently the primary is correct that the **natural-address** canonical
coefficient is invariant.  In particular, on a complete all-`10`
subcatalogue,

```text
kappa_(sigma q)=kappa_q,
F_(sigma q)(a,b)=F_q(b,a).                         (4.1)
```

This conclusion would fail for a noncanonical convention which attaches a
sign to the literal label `00` rather than to transported polarization
data; the primary explicitly keeps that possibility inside the defect.

Natural coefficient invariance does not imply marked invariance for the
side corners.  The transformed word with its natural frozen color exists,
but (1.5) asks for the additionally shifted color.  This is exactly the
distinction encoded by `hatsigma`.

The statement “only all-`10` closes” should also not be inferred.  The
all-`10` family is one easy zero-gap orbit family; `01`, common-translation
orbits, and any complete coefficient measure invariant under `hatsigma`
give larger closed sectors.  The primary states this larger sufficient
condition, so no revision is needed on that point.

---

## 5. Defect identity and remaining firewalls

Extend the actual coefficient by zero to the complete marked term universe.
Since `hatsigma` is an involution, reindexing the swapped response gives
the exact identity

```text
H(a,b)-H(b,a)
 =Re sum_q [kappa_q-kappa_(hatsigma q)]F_q(a,b).    (5.1)
```

There is no missing factor of two and the sign is correct.  Thus
`G_corner-transpose-defect` is an honest remaining condition for the
side-corner part of a **chosen finite surrogate**.

No blanket closure survives the audit:

- natural word-address symmetry does not supply translated mark support;
- positivity and the Hermitian arm involution do not swap the active axes;
- completed-law polynomial approximation does not supply one surrogate
  chosen previsibly for both active graph orders;
- the surjective non-all-two sector is not covered by the all-two corner
  calculation.

Accordingly `G_flat-previsible-table` and `G_PG-HA` remain open exactly as
stated.  Even after correcting the all-`10` scope, one adjacent fixed-depth
symmetry supplies neither later swaps nor row release.

The revised primary is therefore accepted.  Its central negative
offset-defect diagnosis, the lower-coordinate scope of its algebraic
all-`10` identity, and all three remaining firewalls are now mutually
consistent.
