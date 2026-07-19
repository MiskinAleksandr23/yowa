# R-931: hostile audit of R-928 hexagon moving closure

## 0. Verdict

**PASS / THE THREE-ROW SIGNED COFACTOR FORMULAS AND ALL SIX LAST-ROW
REINDEXED READERS ARE EXACT / A LEGAL R-883 TRIANGULAR LIMIT PRODUCES
CONDITIONALLY IID COPIES OF ONE COMPLETE EVEN-PARITY VECTOR, NOT
INDEPENDENCE OF ITS THREE COORDINATES / EVERY CHOICE OF THE LAST ROW HAS
THE SAME ABSORBING-REPLICA TYPE / THE SIGNED SKELETON EXTRACTION, PRODUCT-
COORDINATE MOMENTS, EVEN-PARITY LIMIT, TV LIMIT `1/2`, AND THE UNIFORM
TWELVE-INTERVAL ENTROPY BOUND ARE CORRECT / THE FULL-RANK `s+1` COFACTOR
CYCLE ORIENTS INTO THE LAST REMOTE `s`-TUPLE, INCLUDING AFTER LAURENT
CANCELLATION AND THINNING / THE STATED TRANSVERSAL SPATIALIZATION IS A
SUFFICIENT, CORRECTLY TYPED NEW HYPOTHESIS, BUT R-883 DOES NOT PROVE IT /
NO `G_2`, NO `G_s`, AND NO UNIVERSAL MULTIPLE-MIXING RESULT IS PROVED.**

No frozen R-928 byte was changed.

## 1. Provenance and independent reproduction

The authoritative manifest `hexagon_moving_closure_attack_r928.sha256`
has SHA-256

```text
42f4fa8cc4319d4c60ba161bb31b3b8ad8b33d2173d28b9a7f3ff15be4fd32bc.
```

It freezes the report and checker at

```text
a83e8f3dc606d90346a401dea61ce646797a85783460168acba27980fec6dbb7
    r928_hexagon_moving_closure_attack.md
f8fc26e86bb18d9bd716f37c874c4d3ae67150cbbae75c8e8037f58e2c3d74ad
    verify_r928_hexagon_moving_closure_attack.py
```

All entries in that manifest and its two pinned input manifests pass.  The
independent R-931 checker uses different signed arrays and finite laws.  It
checks the Laurent cofactor syndromes both before and after cancellation,
all three choices of absorbing row, the six explicit graph/reindexed
factors, the moment and parity Fourier formulae, whole-vector replica
typing, interval counts, and finite recurrence shadows.

## 2. Hexagon algebra and the exact absorbing row

For row `j=(a_j,b_j)`, expansion of

```text
C_i=H_i(u+a_p+b_q)H_i(u+a_q+b_p)
```

and its two cyclic companions makes every colored physical endpoint occur
twice.  Thus `C_i C_p C_q=1`.  The two exponents in the `i`-cofactor differ
by

```text
(a_p+b_q)-(a_q+b_p)=d_q-d_p,
```

so the reported binomial factorization is correct with either harmless
choice of overall monomial.

With `y_1=T^(a_i)x`, `y_2=T^(b_i)x`, direct subtraction of `a_i` or `b_i`
from every one of the twelve colored reader sites gives exactly R-928
(2.2)--(2.4).  In particular, this verifies not only the two factors
formally assigned to row `i`, but also all four factors assigned to the
frozen rows `p,q`.  On arbitrary `(y_1,y_2)`, their remaining colored sites
pair as follows:

```text
F(y_1): a_p+b_q, a_q+b_p;     G(y_2): a_p+b_q, a_q+b_p;
G(y_1): b_p+b_q twice;         F(y_2): a_p+a_q twice.
```

Hence the product-one identity is internal to one remote pair, before any
limit is taken.

After `p,q` are frozen, `(c_i,c_p,c_q)` is one fixed vector-valued cylinder
of the later graph row.  R-883 therefore gives conditional iid copies of
that **whole vector**.  Conditional independence of its coordinates would
be a different assertion.  The law `(U,V,UV)` is an exact firewall: it is
even-parity internally, whereas a product taking one coordinate from each
of three iid copies is fair.

Permuting `i,p,q` proves the same statement for each possible last row.
No single triangular ordering can make all three cofactor blocks fixed in
their own row sigma-fields: the coefficient of each row depends on the
other two rows.  Moving a frozen skeleton after the first limit changes
the already frozen cylinder catalogue.  Separate triangular limits also
live in separate couplings and do not retain the common finite-stage
identity.  R-928's conclusion is therefore exactly about the scope of the
R-883 compiler; it does not rule out a genuinely new simultaneous moving-
cylinder theorem.

## 3. Signed skeleton, parity law, and entropy

Full physical separation gives `|d_j| -> infinity`.  Choose `p_k` late and
then `q_k` later with `|d_q|>|d_p|+k`.  This gives simultaneously

```text
|d_p|, |d_q|, |d_p-d_q| -> infinity,
```

with no positivity assumption.  For fixed `p,q`, mixing first sends the
last-row pair to `mu tensor mu`.  Translation invariance then gives

```text
E c_i = r_F(d_p-d_q) r_G(d_p-d_q),
E c_p = r_FG(d_p)^2,
E c_q = r_FG(d_q)^2.
```

All tend to zero in the skeleton-last limit.  Since the product is one,
each pair moment equals the complementary first moment.  These seven
nontrivial sign Fourier coefficients identify the limiting law as uniform
on the four even-parity triples.  Its marginals are fair and its total
variation distance from the uniform product law on eight triples is
exactly `1/2`; continuity gives the reported limiting statement for the
nonexact intermediate laws.

Each of the three reindexed blocks contains four single-reader translates,
so its complete vector name is measurable with respect to at most twelve
translated `N`-name intervals of `P=sigma(F,G)` on the two product
coordinates.  Subadditivity and invariance give

```text
H(C_[0,N)) <= 12 H(P_[0,N))=o(N).
```

Coincident translates only improve this bound.  It is uniform in all
signed centres; no unproved independence or entropy tensorization is used.

## 4. General cofactor orientation, including cancellation

Choose row `ell` last.  A determinant occurrence in the coefficient of
row `j` is a bijection from the `s` colors to the rows other than `j` and
has exponent `t=sum_a n_(a,sigma(a))`.

* If `j=ell`, color `a` is read from `y_a=T^(n_(a,ell))x` at fixed offset
  `t`, because every row in `t` is frozen.
* If `j!=ell`, the last row occurs exactly once, at a color `b`.  Every
  color `a` in the shifted packet is read from `y_b` at offset
  `n_(a,j)+t-n_(b,ell)`, a sum involving only frozen rows.

This accounts for every reader in every packet factor, not merely for one
representative color.  There are finitely many equality partitions of the
at most `s!` permutation exponents.  After thinning, the parity-surviving
classes and fixed representatives are constant, so the simplified cycle
is one fixed finite cylinder of `Y_ell`.

There is a useful extra consistency check.  If two equal exponent sums
place `ell` at different colors `b,c`, their equality fixes the within-row
difference `n_(b,ell)-n_(c,ell)` to a skeleton-dependent constant.  Such a
collision cannot persist on a fully separated last-row tail.  Equalities
that do persist have the same absorbing coordinate, and their even
multiplicities cancel after reindexing as well.  Alternatively, the weaker
argument used by R-928 is already sufficient: the fixed reindexed product
equals one at every graph stage, and hence on the one-row graph cluster.

The full cycle has at most `(s+1)s!` shifted packets and each packet has
`s` readers, proving the safe interval bound

```text
H(C_[0,N)) <= s(s+1)s! H(P_[0,N))=o(N).
```

This audit confirms only the stated full-rank cofactor orientation.  A
rank-deficient tail may use the shorter minor cycle from R-924; it does not
improve the missing transversal typing automatically.

## 5. Sufficiency and exact scope of `G_hex`

Under the three clauses of `G_hex-transversal-spatialization`, the blocks
are functions of three different conditionally independent row replicas.
Taking conditional expectation in their exact product gives

```text
1=product_j |E(C_j|root)|.
```

Every modulus is one, so each block has a root-point-mass conditional law.
The nonzero mobile cofactor is a translate of `1+z^L`, `L!=0`.  Identical
complete-row kernels transfer that deterministic increment to two iid
rows, and their ratio satisfies `R_(t+L)=R_t` at every time.  Clause 3 makes
this periodic ratio constant: this follows on the original mixing system,
or on a relatively weakly mixing fiber square over the mixing root.
Constant `-1` is impossible for two iid copies of one law; constant `+1`
makes the conditional complete-row kernel Dirac.  Its off-diagonal packet
Gram is then one, hence `theta=1`.

The typing is essential.  The internal vector produced in Section 2 does
not satisfy clause 2, and an abstract relative product need not satisfy
clause 3 because it may carry a finite-period phase.  Thus `G_hex` is a
correct sufficient lemma, not a consequence of the audited compactness.
Its `s=2` instance would address only `G_2`; all finite orders require the
corresponding cofactor spatialization separately for every fixed `s`.

