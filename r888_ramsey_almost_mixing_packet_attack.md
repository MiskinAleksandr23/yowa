# R-888: Ramsey almost-mixing misses synchronous packet directions

## 0. Verdict

**NO STRICT-GATE RELEASE / BERGELSON--ZELADA APPLIES ONLY TO ADMISSIBLE
MULTIDIRECTIONAL SUMS / PACKET GRAMS LIVE ON DEGENERATE LOW-PARAMETER
SURFACES / ONE ADMISSIBILIZATION GATE IS ISOLATED.**

Bergelson and Zelada prove that every strongly mixing action of a countable
abelian group is "almost" mixing of every order: for an `(ell+1)`-point
correlation, the good configurations form a `tilde-Sigma^*_ell` set and in
particular have uniform density one.  This is substantially stronger than a
plain density-one statement.

It still does not close the strict packet gates from R-870/R-875.  A crossed
Gram of two literal `s`-packets is a `2s`-point correlation, so the theorem
tests it against admissible sums with `2s-1` independent directions.  The
entire bad family supplied by the scalar normal form has only two row
parameters.  Worse, each row parameter moves one complete packet
synchronously and leaves repeated or zero coordinate directions in every
natural additive decomposition.  Those directions are explicitly
*degenerate* in the Bergelson--Zelada definitions.

For `s=2`, the exact time vector of a crossed Gram is

```text
(d_i, a_k-a_i, b_k-a_i)
 =(d_i,-a_i,-a_i)+(0,a_k,b_k),            d_i=b_i-a_i.    (0.1)
```

The first vector sequence has two identical coordinates; the second has a
zero coordinate.  Neither is an admissible direction.  The general `s`
formula has the same defect with `s` repeated coordinates in the first
direction and `s-1` zero coordinates in the second.

Tail-uniform badness over a superlacunary row selector does not repair this
dimension deficit.  Uniform-density-one good sets may miss a prescribed
density-zero surface, and the stronger `tilde-Sigma^*` conclusion forces an
intersection only after one has exhibited a genuine admissible
`tilde-Sigma_(2s-1)` subset of that surface.  The hypotheses do not presently
supply such a subset.

Thus the exact new sufficient gate is:

### `G_Ramsey-packet-admissibilization(s)`

> A strict tail of same-one-`T` `s`-packet Grams forces its bad `2s`-point
> configuration set to contain an admissible `tilde-Sigma_(2s-1)` set.

Bergelson--Zelada would contradict this gate immediately.  The gate itself is
not proved and is another formulation of the missing synchronous-packet
chronology.  R-888 proves neither `G_2`, any `G_s`, nor Rokhlin's implication.

---

## 1. The exact almost-mixing theorem used

Let `G` be a countable abelian group and let `T_g` be strongly mixing.  For
fixed measurable `A_0,...,A_ell` and `epsilon>0`, put

```text
R_epsilon={g=(g_1,...,g_ell) in G^ell:
 |mu(A_0 intersect T_(g_1)A_1 intersect ... intersect T_(g_ell)A_ell)
      -product_j mu(A_j)|<epsilon}.                       (1.1)
```

Theorem 1.21/3.1 of Bergelson--Zelada says that `R_epsilon` is a
`tilde-Sigma^*_ell` set.  Corollary 5.9 says it has uniform density one.

The definition contains the crucial qualification.  A
`tilde-Sigma_m` subset of `G^d` has the form

```text
{g^(1)_(k_1)+...+g^(m)_(k_m): k_1<...<k_m},              (1.2)
```

where every vector sequence `g^(r)_k` is nondegenerate coordinate by
coordinate and any two of its coordinate sequences grow apart.  Thus, within
each independent summand direction,

```text
g^(r)_(k,t) ->infinity,
g^(r)_(k,t)-g^(r)_(k,u) ->infinity       for t!=u.        (1.3)
```

Here `->infinity` means leaving every finite subset of the group; signed
escape is allowed.  A direction with one constant coordinate or two identical
coordinates is excluded.

For an `(ell+1)`-point correlation, the theorem guarantees good behaviour on
Ramsey sums with **ell** such directions.  It does not say that every
pairwise-separated one-parameter or low-parameter surface contains a good
point.  If it did, the original multiple-mixing problem would already be
solved.

---

## 2. Exact typing of a crossed packet Gram

Use the R-875 notation

```text
xi_j=d^(-1) product_(a=1)^s U^(n_(a,j))phi_a.             (2.1)
```

For late `i<k`, the crossed coefficient is

```text
C_(i,k)=d^(-2) integral product_(a=1)^s
             conjugate(U^(n_(a,i))phi_a)
             U^(n_(a,k))phi_a dmu.                       (2.2)
```

Translate every time by `-n_(1,i)` and use the first conjugate reader as the
root reader.  The remaining `2s-1` times, ordered as the other `i`-row roles
and then all `k`-row roles, are

```text
g(i,k)=
 (n_(2,i)-n_(1,i),...,n_(s,i)-n_(1,i),
  n_(1,k)-n_(1,i),...,n_(s,k)-n_(1,i)).                  (2.3)
```

They split exactly as

```text
p_i=(n_(2,i)-n_(1,i),...,n_(s,i)-n_(1,i),
     -n_(1,i),...,-n_(1,i))
                       \__________________/
                              s copies

q_k=(0,...,0,n_(1,k),...,n_(s,k)),
     \_____/
      s-1 zeros

g(i,k)=p_i+q_k.                                           (2.4)
```

Full physical separation makes the complete vector `g(i,k)` nondegenerate as
`i,k` go late in the selected order.  It does **not** make its two summand
directions admissible:

* `p_i` has `s` identical final coordinate sequences, so their differences
  are identically zero;
* `q_k` has `s-1` constant zero coordinate sequences.

Moreover, (2.4) uses two summand indices, whereas a
`tilde-Sigma_(2s-1)` test uses `2s-1` independent summand indices.  This is not
a cosmetic mismatch.  One row index is precisely what synchronizes the `s`
physical roles needed by the irreducible top cumulant.

For `s=2`, (2.3)--(2.4) reduce to (0.1).  The target is a four-point
correlation in `Z^3`, whose almost-mixing good set is
`tilde-Sigma^*_3`; the bad packet family is a degenerate two-index sum.

---

## 3. Changing the root does not create missing directions

One may avoid translating by inserting the constant reader at time zero and
keeping all `2s` packet times.  Then the two directions are

```text
(n_(1,i),...,n_(s,i),0,...,0),
(0,...,0,n_(1,k),...,n_(s,k)).                            (3.1)
```

They contain even more constant coordinates.  Adding a common translation
depending on `i` or `k` changes every time by the same amount and preserves
the correlation, but it cannot change pairwise differences between two
coordinates belonging to the other row.  Hence at least two coordinates in
one summand direction remain equal whenever `s>=2`.

Rerooting at another physical role only permutes this defect.  Treating a
whole packet as one observable would remove the repeated coordinates, but
that observable depends on the row's internal gaps and therefore changes with
the row index.  The almost-mixing theorem requires fixed readers before its
Ramsey limit.

Thus there is no legal coordinate choice that turns (2.2) into the admissible
multidirectional syntax of (1.2) without first proving an additional packet
decoupling statement.

---

## 4. Three-row Schur returns have the same deficit

The R-870/R-875 sufficient residual is

```text
R_(i,j,k)=C_(i,k)-C_(i,j)C_(j,k)/G_j.                    (4.1)
```

Each `C` in (4.1) is a separate `2s`-point correlation on a degenerate
two-row surface.  The product term is a product of two scalar correlations,
not one lower-order correlation to which (1.1) can be applied.

Packaging all three rows into a raw `3s`-point moment does not help.  After
one root is removed, almost-mixing tests `3s-1` admissible directions, whereas
the packet block has only the three row indices `i,j,k`.  Each index moves one
packet synchronously and leaves repeated coordinates in the other two
packets.  The same degeneracy therefore persists at the Schur level.

In particular, the theorem that the good set has uniform density one cannot
be combined with the tail-uniform scalar law

```text
R_(i,j,k)->theta(1-theta)>0                               (4.2)
```

unless one first shows that the selected three-row surface has positive
density or contains an admissible Ramsey-sum set.  Neither statement follows
from full pairwise separation.

---

## 5. Why density and Ramsey largeness do not hit a superlacunary selector

R-870 legally thins the packet gaps so that every fixed bounded-coefficient
finite overlap circuit disappears beyond a finite prefix.  Such a selector
can have zero density at every ambient polynomial scale.  A uniform-density-
one set may omit it completely.

The `tilde-Sigma^*` conclusion is stronger than density one, but its content
is still conditional: it intersects every **admissible** set of the form
(1.2).  It does not assert that an arbitrary sparse set contains such a set.
Indeed Bergelson--Zelada explicitly exclude degenerate directions such as
diagonals and coordinate hyperplanes; on those directions, several physical
readers behave as one composite moving reader and ordinary twofold mixing has
no higher-order leverage.

For each fixed late `i`, the slice

```text
{g(i,k): k>i}                                              (5.1)
```

is a translate of the `q_k` direction in (2.4), hence lies in a coset of the
coordinate subgroup whose first `s-1` coordinates are zero.  That subgroup is
nonadmissible.  The almost-mixing theorem therefore provides no good point on
this entire infinite slice.  Allowing `i` to vary makes a union of such
slices, but no theorem converts that union into a
`tilde-Sigma_(2s-1)` set.

This is the exact combinatorial firewall.  It does not say that the full bad
surface can never contain an admissible Ramsey set; it says that such
containment is a new assertion, not a consequence of the published almost-
mixing theorem or the existing selector.

---

## 6. The possible release and its scope

Define the bad set for the fixed readers in (2.2), at a tolerance smaller
than the strict limiting coefficient.  If one proved

```text
strict tail packet Gram
 ->bad set contains an admissible tilde-Sigma_(2s-1) set, (6.1)
```

then Theorem 3.1 would say that the same set contains a good point, an immediate
contradiction.  This is `G_Ramsey-packet-admissibilization(s)`.

A potentially stronger analytic version would extend the `R`-limit theorem
from coordinatewise admissible directions to synchronous blocks of `s`
coordinates while retaining fixed internal packet readers.  But for `s=2`
that extension already excludes a nonzero weak two-packet limit and therefore
contains the triple Rokhlin gate.  It cannot be imported as a routine Ramsey
lemma.

As throughout the direct route, `s=2` and `s>=3` remain separate.  Proving the
admissibilization gate at `s=2` would close the triple step only.  Full finite-
order mixing needs it, or some alternative strict release, for every `s>=2`.

---

## 7. Status ledger

```text
strong mixing
 ->good (ell+1)-point configurations are tilde-Sigma^*_ell
   and uniform-density one;                               PROVED

crossed s-packet Gram
 ->degenerate two-row additive surface in Z^(2s-1);       PROVED

full pairwise separation
 ->the two packet directions are coordinatewise
   admissible;                                            FALSE

tail-uniform bad packet surface
 ->contains tilde-Sigma_(2s-1);                           OPEN

Bergelson--Zelada + G_Ramsey-packet-admissibilization(s)
 ->G_s;                                                   VALID CONDITIONAL

G_2
 ->all G_s;                                               NOT DERIVED
```

R-888 closes a tempting false shortcut through density-one/almost-mixing
results.  It gives no proof or counterexample to the universal theorem.

