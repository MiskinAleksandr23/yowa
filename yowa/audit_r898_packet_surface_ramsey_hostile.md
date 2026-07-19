# R-901: hostile audit of the frozen R-898 packet-surface obstruction

## 0. Verdict

**PASS / THE PROJECTION LEMMA IS QUANTIFIER-CORRECT / SIGNED ESCAPE AND
REPEATED GAP VALUES CAUSE NO DEFECT / THE ORDERED-INDEX ARGUMENT WORKS FOR
EVERY `m>=2` / THE EXPLICIT ROW MODEL IS FULLY SEPARATED / ONLY DIRECT
ON-SURFACE EXTRACTION IS EXCLUDED, WHILE AMBIENT OFF-SURFACE PROPAGATION
REMAINS OPEN.**

R-898 proves a clean combinatorial obstruction.  Rooting a crossed
`s`-packet Gram at the first left reader gives a surface

```text
E={g(i,k):i<k} subset Z^(2s-1)
```

whose first coordinate is the left-row gap

```text
pi_1(g(i,k))=d_i=n_(2,i)-n_(1,i).
```

Full physical separation makes `(d_i)` escape every finite subset of `Z`.
After a legal row thinning, its range `D` has one sign and successive
magnitudes in ratio greater than three.  Every nonzero difference fibre in
`D x D` is then finite.  If an arbitrary admissible
`tilde-Sigma_m`, `m>=2`, were contained in the thinned surface, projection
would put all ordered sums of `m` escaping scalar generator sequences in
`D`.  Changing the first generator at two early indices and varying the last
generator gives infinitely many distinct pairs in one fixed nonzero
difference fibre.  This is impossible.

The proof quantifies over all possible embedded Ramsey generators, not only
the natural two packet directions.  No coefficient, support, sign, linearity,
or row-parametrization assumption is used after projection.

The conclusion has the scope claimed in the report.  It refutes the pure
geometric assertion that a fully separated selected packet surface must
itself contain an admissible Ramsey sum.  Under a hypothetical strict bad
tail, the same thinning retains tail badness and produces a bad selected
surface with no such subset.  It does not realize a strict bad tail, say that
the ambient bad correlation set is admissible-free, construct a mixing
counterexample, prove a gate `G_s`, or solve Rokhlin's problem.  An analytic
same-system propagation from the selected surface to bad configurations
outside it remains open.

No repair to the frozen R-898 files is required.

---

## 1. Frozen boundary and inherited theorem typing

The frozen primary manifest
`packet_surface_ramsey_attack_r898.sha256` has SHA-256

```text
480be623fa579852de1db245be2760281338ed7d1ead91209cfc8166d786c3eb.
```

It freezes

```text
fa2e92765c75924b808b01a4b3b9e14746d4dab4530292c7da72fbd0820112d5
  r898_packet_surface_ramsey_attack.md

70374281495907060440d72a04ee976d197483809a0216ff761f35f765ea43ec
  verify_r898_packet_surface_ramsey_attack.py
```

and pins the frozen R-888 and audited R-892 manifests:

```text
abc3f28515a50096bcb418d7154399bb9d389b6591221d2e9355e7f0f7314e71
  ramsey_almost_mixing_packet_attack_r888.sha256

e87a50cab10718d6c9c885d0875bfd1d5e56d82cdc663aaece63c1e118bbdba0
  audit_ramsey_almost_mixing_packet_r892.sha256
```

All three manifests, all three checkers, and Python compilation pass.

The R-888/R-892 typing needed here is exact.  For an ambient set in `Z^d`,
an admissible `tilde-Sigma_m` has vector generators

```text
v^(r)_k=(v^(r)_(k,1),...,v^(r)_(k,d)),  r=1,...,m,
```

and contains every sum with ordered indices `k_1<...<k_m`.  For every fixed
summand position `r`, each coordinate sequence escapes, and every pair of
coordinate sequences in that vector direction grows apart.  R-898 uses only
the first part: for any coordinate `t`, every scalar sequence
`v^(r)_(k,t)` escapes.  Projection is additive, so a contained vector Ramsey
sum would project to a scalar `Sigma_m` with the same ordered-index
quantifier.  The unused pairwise-coordinate condition only makes
admissibility stronger.

For a crossed `s`-packet Gram, `d=2s-1`; Bergelson--Zelada tests rank
`m=2s-1`.  R-898 proves noncontainment for every rank `m>=2`, and therefore
in particular for the required rank.

---

## 2. Exact rooted projection

Let the left and right rows be

```text
n_i=(n_(1,i),...,n_(s,i)),
n_k=(n_(1,k),...,n_(s,k)),  i<k.
```

Rooting at `n_(1,i)` leaves

```text
g(i,k)=
 (n_(2,i)-n_(1,i),...,n_(s,i)-n_(1,i),
  n_(1,k)-n_(1,i),...,n_(s,k)-n_(1,i)).                 (2.1)
```

Consequently

```text
pi_1(g(i,k))=d_i:=n_(2,i)-n_(1,i),                     (2.2)
```

independently of `k`.  For an infinite row sequence every `i` has a later
`k`, hence `pi_1(E)={d_i:i>=1}`, not merely a subset.

After selecting row indices `i_1<i_2<...`, the selected crossed surface is

```text
E'={g(i_r,i_t):r<t},
pi_1(E')={d_(i_r):r>=1}.                                (2.3)
```

This calculation is insensitive to repeated or zero coordinates in the
natural `p_i+q_k` decomposition.  More importantly, it applies to an
arbitrary subset of `E'` and arbitrary vector generators of such a subset.
There is no assumption that a hypothetical Ramsey set respects the visible
row parameters.

Full physical separation includes the within-row pair
`n_(2,i)-n_(1,i)`, so for every finite `F subset Z` there is `I` such that
`d_i notin F` for all `i>=I`.  Thus `(d_i)` escapes in the signed sense.

---

## 3. Signed thinning, duplicates, and difference fibres

Escape is stronger than mere unboundedness and handles all apparent edge
cases:

* `0` and every other fixed value occur only finitely often;
* the range is infinite even if early values repeat;
* at least one sign occurs infinitely often;
* within an infinite chosen sign, magnitudes are unbounded and arbitrarily
  large values occur at later indices.

Choose that sign `epsilon`.  Recursively, after `i_r`, choose a later
`i_(r+1)` of the same sign with

```text
|d_(i_(r+1))|>3|d_(i_r)|.
```

Writing `d_(i_r)=epsilon M_r` gives

```text
0<M_1<M_2<...,
M_(r+1)>3M_r.                                           (3.1)
```

For `c>0`, a solution `M_u-M_v=c` has `u>v`, hence

```text
c=M_u-M_v >= M_u-M_(u-1) > (2/3)M_u.
```

Therefore `M_u<3c/2`, leaving only finitely many `u` and hence finitely many
ordered pairs.  Negative `c` follows by swapping the pair; multiplying by
`epsilon` handles the negative chosen sign.  Thus

```text
F_c={(x,y) in D^2:x-y=c}
```

is finite for every `c!=0`.  The proof needs only finiteness.  Ratio greater
than three in fact gives uniqueness of each ordered nonzero difference: if
`M_u-M_v=M_p-M_q` and `u>p`, the left side is greater than
`(2/3)M_u` while the right side is less than `M_p<M_u/3`; hence `u=p` and
then `v=q`.  R-898 correctly avoids relying on this stronger observation.

---

## 4. Ordered scalar `Sigma_m`: the `m=2` and `m>2` cases

Suppose scalar sequences `a^(r)_k`, `r=1,...,m`, all escape, and suppose

```text
a^(1)_(k_1)+...+a^(m)_(k_m) in D
whenever k_1<...<k_m.                                   (4.1)
```

Because `a^(1)` has infinite range, choose indices `u,v` with

```text
c=a^(1)_u-a^(1)_v !=0.                                 (4.2)
```

For `m=2`, every `t>max(u,v)` makes both tuples `(u,t)` and `(v,t)` legal.
Set

```text
x_t=a^(1)_u+a^(2)_t,
y_t=a^(1)_v+a^(2)_t.
```

Then `x_t,y_t in D` and `x_t-y_t=c`.

For `m>2`, choose fixed indices

```text
max(u,v)<k_2<...<k_(m-1),
```

freeze

```text
C=a^(2)_(k_2)+...+a^(m-1)_(k_(m-1)),
```

and vary `t>k_(m-1)` in

```text
x_t=a^(1)_u+C+a^(m)_t,
y_t=a^(1)_v+C+a^(m)_t.                                 (4.3)
```

Both ordered tuples are legal.  Since the last generator escapes, the
translated sequence `(x_t)` has infinite range.  Thus (4.3) gives infinitely
many distinct ordered pairs in `F_c`, contradicting Section 3.  No escape or
distinctness of the frozen middle generators is needed at this step, though
admissibility supplies it anyway.

Now let an admissible vector `tilde-Sigma_m` lie in `E'`.  Applying `pi_1`
to every vector sum yields exactly (4.1), with

```text
a^(r)_k=pi_1(v^(r)_k).
```

Each of these scalar sequences escapes by admissibility.  The contradiction
therefore covers mixed signs, nonlinear generators, unbounded coefficients,
collisions in other coordinates, and all cancellations.  This proves the
projection obstruction for every `m>=2`.

---

## 5. Subsequence preservation and the hypothetical strict tail

A subsequence preserves every separation statement expressed as leaving a
finite set and every previously imposed eventual finite-circuit avoidance
condition.  It also preserves a tail-uniform Gram limit.  Explicitly, if

```text
for every delta>0 there is J such that
|C_(i,k)-theta|<delta whenever J<=i<k,
```

then, once `i_r>=J`,

```text
|C_(i_r,i_t)-theta|<delta whenever r<t.
```

Hence, inside the contradiction assumption `0<theta<1`, one may replace the
original selector by the ratio-three selector without losing strict badness
or physical separation.  The selected surface then has no admissible
`tilde-Sigma_m` of any rank `m>=2`.

This is enough to invalidate a proof step that tries to extract the Ramsey
set purely inside the chosen packet catalogue.  It is not an independently
realized strict tail: if no strict tail exists, the literal material
implication with that premise is vacuous.  R-898 protects this distinction by
calling the disproved statement the **pure surface-containment assertion**
and by explicitly saying that it constructs neither a correlation law nor a
mixing counterexample.  Its `FALSE` ledger entry is correctly read as the
failure of the proposed on-surface extraction within the hypothetical strict
case, not as a counterexample to multiple mixing.

---

## 6. Explicit `H_r=2^(r^2)` row model

For fixed `s>=2`, R-898 defines

```text
H_r=2^(r^2),
n_(a,j)=H_(s(j-1)+a).                                   (6.1)
```

The label map `(a,j) -> s(j-1)+a` is injective, so all physical times are
distinct.  Moreover

```text
H_(r+1)/H_r=2^(2r+1) ->infinity.                        (6.2)
```

Absolute times escape, and the difference between any two distinct late
physical labels is bounded below by an adjacent late gap
`H_(r+1)-H_r`, which tends to infinity.  Thus (6.1) has full signed physical
separation.

For any fixed post-grouping circuit size `L` and coefficient bound `C`, a
nonzero combination with largest distinct label `R` satisfies

```text
|sum_(ell=1)^q c_ell H_(r_ell)|
 >= H_R-C(L-1)H_(R-1) ->infinity.                       (6.3)
```

If coefficients were bounded before grouping repeated labels, replace `C`
by the still fixed grouped bound `LC`; the conclusion is unchanged.

The first gap in row `j`, with `r=s(j-1)+1`, is

```text
d_j=H_(r+1)-H_r,
d_(j+1)=H_(r+s+1)-H_(r+s).                              (6.4)
```

Clearly `d_j<H_(r+1)`.  Since `s>=2`, the smallest ratio in the desired
inequality occurs at the first allowed scales, and directly from (6.2)

```text
H_(r+s+1)-H_(r+s)>3H_(r+1)>3d_j.                       (6.5)
```

Thus the explicit unthinned gap set already has the finite-difference
property.  Its rooted packet surface contains no admissible
`tilde-Sigma_m`, `m>=2`.  The bounded-circuit estimate (6.3) certifies the
strong selector geometry, but the arbitrary-generator exclusion comes from
projection and the fixed-difference lemma, exactly as R-898 states.

---

## 7. Exact remaining logical scope

Let `Bad_epsilon` be the ambient bad set for the fixed bounded `2s` readers.
A strict tail yields only

```text
E'_tail subset Bad_epsilon.                             (7.1)
```

R-898 proves that `E'_tail` itself need not, and after legal thinning cannot,
contain an admissible Ramsey sum.  It does not prove that the larger
`Bad_epsilon` is admissible-free.  Consequently the only surviving Ramsey
bridge is an analytic statement of the form

```text
tail-uniform badness on E'
 ->Bad_epsilon contains an admissible tilde-Sigma_(2s-1)
   using configurations possibly outside E'.                            (7.2)
```

This is `G_Ramsey-off-surface-propagation(s)`.  Bergelson--Zelada would
contradict (7.2), but R-898 neither proves it nor provides a firewall against
all possible same-one-`T` analytic propagation mechanisms.

The final ledger is therefore:

```text
signed escaping first gap
 ->one-sign ratio-three row subsequence;                         PROVED

ratio-three gap range
 ->finite every nonzero-difference fibre;                        PROVED

finite nonzero-difference fibres
 ->no escaping scalar Sigma_m for every m>=2;                    PROVED

admissible vector tilde-Sigma_m in selected surface
 ->escaping scalar Sigma_m in its first projection;              PROVED

fully separated row selector
 ->subselector with no on-surface admissible tilde-Sigma_m;       PROVED

explicit rows n_(a,j)=2^((s(j-1)+a)^2)
 ->full separation and the same on-surface obstruction;          PROVED

pure on-surface Ramsey extraction from packet geometry;          FALSE

ambient off-surface propagation from strict packet badness;      OPEN

R-898 -> any strict gate G_s or universal multiple mixing;       NOT DERIVED
```

The frozen R-898 conclusion is accepted without repair.
