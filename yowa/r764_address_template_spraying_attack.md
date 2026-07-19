# R-764: address-template spraying and the relative-gap shape firewall

## 0. Verdict

The bounded finite-projective payload hypothesis does give an exact
translation normal form for each physical pair edge.  It does **not** give
one depth-uniform `O(1)` catalogue of common-translation templates.  This
negative statement must not be strengthened to a failure of qualitative
stagewise selection: after a depth and one completed row are fixed, the
number of templates is finite and may be handled with depth-dependent
constants and thresholds.

Let the completed pointwise R-730-legal row have distinct word times
`tau_u`, `u in W_d`, with

```text
N=|W_d|,       E_d=binom(W_d,2),       M=|E_d|.      (0.1)
```

Orient `e={u,v}` by `tau_u<tau_v` and put

```text
a_e=tau_u,       g_e=tau_v-tau_u>0.                 (0.2)
```

For a finite-projective symmetric pair payload `xi_d`, its literal
same-source edge copy has the exact form

```text
K_e xi_d=U^(a_e)F_(d,g_e),
F_(d,g)(x)=xi_d(x,T^g x).                            (0.3)
```

Thus common translation removes the root `a_e`; it cannot remove the
relative gap `g_e`.  Finite projective rank bounds the number of product
terms inside each `F_(d,g)`, not the number of gap-dependent functions.

The shape count is already forced to grow with depth before the protected
R-519 map is applied:

```text
D_d:=#{|tau_v-tau_u|:u!=v}>=N-1.                   (0.4)
```

This lower bound is sharp for arbitrary `N`-point integer sets.  R-730 gives
the independent flat-capacity estimate

```text
|O_g|<=N,
||Proj_(union_(g in Q)O_g)z_d||_2^2
 <=2|Q|/(N-1),                                     (0.5)
```

where `z_d` is the unit flat edge vector.  Hence a projection angle at least
`alpha` needs at least

```text
ceil[alpha^2(N-1)/2]                                (0.6)
```

relative-gap shapes.  In the legal balanced-base table with digit base
`B=2r+1`, the exact number is much larger:

```text
D_d=((2r-1)^d-1)/2.                                 (0.7)
```

There is a second, stricter obstruction in a complete arm coefficient.
Stationarity permits one common translation of the **whole** source
product, not an independent normalization of the currently released edge.
With the other arm factors collected in `H_alpha`,

```text
(U^(a_e)F_(d,g_e))H_alpha
 =U^(a_e)[F_(d,g_e) U^(-a_e)H_alpha].               (0.8)
```

The base reader is therefore

```text
f_(d,alpha,e)=F_(d,g_e) U^(-a_e)H_alpha,            (0.9)
```

which moves with both the internal gap and the placement of `e` relative
to the frozen tail.  This is the exact point where a proposed scalar
Blum--Hanson argument changes a fixed vector into a moving vector.

Even an `O(1)` template theorem would still need the correct normalization.
The physical unit edge flat has coefficient `M^(-1/2)` on each edge and
therefore coefficient `ell1` mass `sqrt(M)`; the `t`-edge arm flat has mass
`M^(t/2)`.  Blum--Hanson spraying uses nonnegative scalar weights of bounded
total mass, normally one.  A Hilbert-flat synthesis is not automatically a
convex power average.

The completed-row count is not the genuine fixed-stage obstruction.  Freeze
one depth but leave the next row parameter active.  Then the values
`g_e=g_e(a,b)` and the shifted-tail readers in (0.9) can run through an
infinite nonprecompact family before that parameter is selected.  The
registered inputs do not place this whole active cofinal table in a fixed
WAP/precompact family with the correct physical provenance.  Proving such a
stagewise statement would be enough; its catalogue and constants need not
be uniform in depth.

The exact outcome is therefore negative but scoped:

```text
fixed finite-projective payload + R-730 dominance
 -> exact gap-indexed translation normal form;                   PROVED

the preceding data
 -> depth-uniform O(1) common-translation templates;             NO SOFT
                                                                  ARROW

growth of the finite completed-row count D_d
 -> failure of qualitative per-depth row selection;              FALSE

actual active cofinal R-519 response table
 -> WAP/precompact readers fixed before row selection;           OPEN

actual protected R-519 map
 -> collapse of the growing gap/tail shapes to O(1) fixed
    inherited features;                                          OPEN

such a collapse + positive scalar bounded-mass spraying
 -> vanishing by Blum--Hanson;                                   PROVED
                                                                  conditionally

actual inherited marked response
 -> G_active-table, G_row-release, or the stronger spraying
    package;                                                      OPEN.
```

The Bernoulli calculation below proves exact noncompressibility in a
same-`T`, fixed-payload, R-730-legal finite-stage model.  It is not a
nonproduct R-519 graph hierarchy.  Thus no multiple-mixing theorem or
counterexample is claimed.

---

## 1. Exact one-edge translation normal form

Use the Koopman convention `U^n f=f o T^n`.  An R-733 role-pair payload has
the form

```text
xi_(i,d)(x,y)
 =sum_(q=1)^K c_(i,d,q)
   [f_(i,d,q)(x)g_(i,d,q)(y)
    +g_(i,d,q)(x)f_(i,d,q)(y)]/2,                  (1.1)

sum_q|c_(i,d,q)|<=B,
||f_(i,d,q)||_infinity,||g_(i,d,q)||_infinity<=B.  (1.2)
```

The factors are centered.  They may depend on the completed depth `d`, but
not on an ordinary row index which is still active inside that depth.

For an oriented edge (0.2), define

```text
F_(i,d,g)
 =sum_(q=1)^K c_(i,d,q)
   [f_(i,d,q) U^g g_(i,d,q)
    +g_(i,d,q) U^g f_(i,d,q)]/2.                   (1.3)
```

### Lemma 1.1 (edge orbit normal form)

At every finite same-`T` graph row,

```text
K_e xi_(i,d)=U^(a_e)F_(i,d,g_e).                   (1.4)
```

Moreover

```text
||F_(i,d,g)||_infinity<=B^3                        (1.5)
```

after harmlessly enlarging `B>=1`.

#### Proof

For one elementary term,

```text
f(T^(a_e)x)g(T^(a_e+g_e)x)
 =U^(a_e)[f U^(g_e)g](x).                          (1.6)
```

The reversed factor has the same form.  Sum (1.6) with the coefficients in
(1.1).  Equation (1.2) gives (1.5).  QED.

The normal form is exact but is not yet a centered Blum--Hanson input.  Put

```text
F_(i,d,g)=m_(i,d,g)1+F_(i,d,g)^circ.               (1.7)
```

Even though the one-cell factors are centered, `m_(i,d,g)` is a two-point
correlation and need not vanish at a finite gap.  Mixing makes it small for
one fixed pair of factors as `g->infinity`; it gives no uniform rate over
the completed-depth-moving factors permitted by R-733.  A previsible fixed
finite gap catalogue can be centered and controlled, and its size and
thresholds may depend on the frozen depth.  The count (0.4) therefore does
not by itself obstruct stagewise selection.  What cannot be inserted into
an earlier active row limit for free is the whole cofinal family obtained
when `g=g_e(a,b)` continues to move before that row value is selected.

If the payload factors are literally fixed across depths, the first
moving-payload issue disappears, but `U^g` in (1.3) still produces the
growing relative-shape family.

---

## 2. Exact relative-gap counts

Let `S={tau_u:u in W_d}` be any set of `N` distinct integers and let

```text
Delta^+(S)={tau_v-tau_u:tau_v>tau_u}.              (2.1)
```

### Lemma 2.1 (universal shape lower bound)

```text
|Delta^+(S)|>=N-1.                                  (2.2)
```

#### Proof

Order the times as `t_1<...<t_N`.  The `N-1` differences
`t_j-t_1`, `2<=j<=N`, are positive and distinct.  QED.

Equality is attained by an arithmetic progression.  Thus (2.2) is the
exact minimum over unrestricted `N`-point integer sets.  R-730 dominance
can force many more shapes, but never fewer.

For `g>0`, let

```text
O_g={{u,v}:|tau_v-tau_u|=g}.                        (2.3)
```

R-730 Theorem 3.2 gives `|O_g|<=N`.  Since the edge-address basis is
orthonormal before protected compression,

```text
z_d=M^(-1/2)sum_(e in E_d)delta_e                  (2.4)
```

obeys, for every set `Q` of gap values,

```text
||Proj_(span{delta_e:e in union_(g in Q)O_g})z_d||_2^2
 =|union_(g in Q)O_g|/M
 <=|Q|N/M=2|Q|/(N-1).                              (2.5)
```

This proves (0.5)--(0.6).  It is an address-flat theorem.  Applying the
protected contraction `K_d` can collapse or annihilate shape directions,
so (2.5) is not by itself a lower bound on the protected response.  Such a
collapse, if it retains the inherited mark, would be a new origin theorem.
Also, for each fixed completed depth the number of shapes in (2.5) is still
finite.  Its growth with `d` rules out a depth-uniform bounded catalogue,
not a depth-dependent qualitative argument.

### 2.1 An exact R-730-legal shape table

Fix arity `r>=3`, put `B=2r+1`, and take

```text
tau_w=L sum_(j=0)^(d-1)w_j B^j,
w in {0,...,r-1}^d.                                 (2.6)
```

The scale `L` may be chosen arbitrarily late.  At level `j`, the smallest
new difference between distinct digit-gap classes is `LB^j`, while the
diameter of all lower signed gaps is

```text
2L(r-1)sum_(ell<j)B^ell
 =L[(r-1)/r](B^j-1)<LB^j.                          (2.7)
```

Thus the table satisfies the strict R-730 dominance recursion.

A signed word gap is determined by its digit-difference vector

```text
delta in {-(r-1),...,r-1}^d.                       (2.8)
```

Indeed, the difference of two candidate vectors has coefficients bounded
by `2(r-1)`, and the largest nonzero digit dominates the sum of all lower
digits because `B=2r+1`.  Every vector in (2.8) is realizable.  Hence there
are exactly `(2r-1)^d` signed gaps, and sign reversal pairs every nonzero
one.  This proves (0.7).

The multiplicity of the gap vector `delta` is

```text
product_(j<d)(r-|delta_j|)<=r^d=N,                 (2.9)
```

matching the R-730 capacity theorem.

---

## 3. Exact common-orbit classifier on one Bernoulli shift

Let `T` be the two-sided fair Bernoulli shift with coordinate signs `x_n`
and take the one fixed pure pair payload

```text
xi(x,y)=x_0y_0.                                    (3.1)
```

At the address times `tau_u`,

```text
Y_e=x_(tau_u)x_(tau_v),       e={u,v}.              (3.2)
```

### Proposition 3.1 (relative gap is the exact orbit invariant)

For two edges `e,f`,

```text
Y_e=U^sY_f for some s in Z
 <=> |tau_u-tau_v|=|tau_(u')-tau_(v')|.            (3.3)
```

Distinct edge characters are orthonormal.  Consequently the number of
common-translation templates needed to represent the whole edge family is
exactly `D_d=|Delta^+(S)|`.

#### Proof

A Bernoulli Walsh character is determined by its finite coordinate support.
Translation adds `s` to both points of that support, so it preserves their
absolute difference.  Conversely, two two-point supports with the same
positive difference differ by a common translate.  Distinct supports give
distinct Walsh characters and are orthogonal.  QED.

Combining Proposition 3.1 with (2.2) proves an exact `N-1` template lower
bound in this fixed-payload same-`T` model; the legal table (2.6) has the
exact count (0.7).  The example lies in the one-term R-733 payload class and
can use arbitrarily separated pointwise R-730-legal times.

Its scope is the same as the R-754 identity-Gram stress.  The Bernoulli
vertex row has product fixed-arity limits, its completed-table mark is not
the inherited nonproduct JOINT mark, and no actual bad R-519 graph compiler
is obtained.  Proposition 3.1 therefore blocks a soft deduction from
fixed payload plus arithmetic geometry; it does not prove that the target
nonproduct origin cannot create a feature collapse.

### 3.1 The whole active table can move at one fixed depth

There is a different quantifier hidden by the completed-row count.  Fix
`r`, `d`, two distinct words, and their nonzero unscaled digit gap `h` in
(2.6), but leave the legal scale `L` cofinal.  After translating the root,
the corresponding Bernoulli base characters are

```text
F_(d,Lh)=x_0 x_(Lh).                               (3.4)
```

Along distinct positive scales `L`, these characters have distinct Walsh
supports and are mutually orthogonal.  Thus the family in (3.4) is not
norm precompact even though every one completed scale has only finitely
many edge shapes.  The scale can be taken arbitrarily late while preserving
the strict R-730 inequalities (2.7).

This is the relevant fixed-stage warning: a catalogue discovered only
after `L` is chosen cannot be inserted retroactively into the mixing limit
used to choose `L`.  A valid stagewise proof must control the entire active
cofinal family before making that choice, for example by WAP/reflexive
factorization or a physically previsible finite approximation.

The Bernoulli calculation still is not a nonproduct R-519 origin stress.
It proves that local projective rank and pointwise legality do not supply
active-table compactness as a soft implication; it does not prove that the
genuine inherited mark fails such compactness.

---

## 4. The full-arm tail makes the template move again

The one-edge formula (1.4) is still too optimistic for a protected
coefficient.  Consider one term in a full arm product and collect all
factors not belonging to the currently released edge into `H_alpha`.  Then

```text
[K_e xi_d]H_alpha
 =[U^(a_e)F_(d,g_e)]H_alpha
 =U^(a_e)[F_(d,g_e) U^(-a_e)H_alpha].              (4.1)
```

Only the last expression is one common translate of the entire source
test.  Its base vector is (0.9).  Even if two edges have the same internal
gap, different roots `a_e` place the fixed tail at different relative
offsets.  Applying stationarity separately to the edge while leaving the
tail fixed would be an illegal rolewise translation; stationarity moves
every factor on the source simultaneously.

For an internally injective tail using at most `2(t-1)` word vertices,
there remain at least `N-2(t-1)` available vertices for the released edge.
Their times alone have at least

```text
N-2(t-1)-1=N-2t+1                                  (4.2)
```

positive differences, whenever this number is positive.  Thus the shape
count still diverges with depth after a fixed tail is excluded.  At the
final pair split the tail is empty and the full `N-1` lower bound returns.
For one frozen completed row these are finite counts.  Before the active row
value is chosen, however, both `g_e(a,b)` and the placement
`U^(-a_e(a,b))H_alpha` in (4.1) can range through an infinite family; this
whole-table motion, rather than cross-depth counting alone, is the
stagewise compactness gate.

The actual protected vectors are `h_(d,bold e)=K_dv_(d,bold e)`.  Even if
one grants the strongest useful diagonal equivariance

```text
K_dU^a=U^aK_d,                                     (4.3)
```

equations (4.1)--(4.2) merely become translates of the growing family
`K_df_(d,alpha,e)`.  The R-758 origin-critical trace theorem gives

```text
sum_(bold e)||K_dv_(d,bold e)||_2^2=O(M^(t/2)),     (4.4)
```

but an upper trace bound supplies neither finite feature rank nor
precompactness of the normalized family in (4.1).  If (4.3) is unavailable
in one common typed Hilbert realization, the translate attack stops even
earlier.

---

## 5. Why finite projective rank and R-733 do not remove the shapes

The projective bound in (1.1)--(1.2) controls three quantities uniformly:
the number of elementary products, their coefficient `ell1` mass, and the
one-cell factor `L_infinity` norms.  After restriction to an orbit edge it
becomes

```text
f_q U^g g_q,
```

so the active relative gap is inside the base function.  No algebraic
identity turns all `U^g g_q` into a fixed finite catalogue.

R-733 is a uniform **upper endpoint** theorem once the physical occurrence
array already has this local projective typing.  It does not assert that
the protected images of different occurrence shapes are compact, equal, or
convex translates of one fixed feature.  Nor does it permit the one-cell
factors to depend on an ordinary row parameter which is still moving.

Thus there are two independent moving mechanisms:

```text
completed-depth motion:     f_(i,d,q),g_(i,d,q) may change with d;
completed-row shape motion:  U^(g_e) occurs even for literally fixed factors;
active-table motion:         g_e(a,b),a_e(a,b) move before row selection.
                                                               (5.1)
```

The second remains after the first is forbidden.  Its finite count at one
completed row only rules out a depth-uniform `O(1)` catalogue.  The third
is the possible fixed-stage obstruction: in the full coefficient the
shifted tail `U^(-a_e(a,b))H_alpha` adds placement dependence throughout
the active cofinal table.

---

## 6. The scalar spraying normalization firewall

The fixed-catalogue Blum--Hanson lemma has the following bounded-mass form.
Let `F_1,...,F_Q in L2_0` be fixed, `Q<infinity`, and

```text
S_d=sum_(q<=Q)sum_s a_(d,q,s)U^sF_q+r_d,
a_(d,q,s)>=0,
sup_d sum_(q,s)a_(d,q,s)<infinity,
max_s a_(d,q,s)->0 for every q,
||r_d||_2->0.                                       (6.1)
```

Then `||S_d||_2->0`.  The proof is the near/far correlation estimate of
R-763, applied to each of the finitely many catalogues; bounded total mass
replaces the normalization `sum_s a_s=1`.

Formula (6.1) is a convenient depth-uniform spraying package.  A qualitative
stagewise construction may be weaker: after freezing `d`, it may use a
finite catalogue of size `Q_d`, total-mass bounds, and correlation
thresholds depending arbitrarily on `d`, then choose the active row late
enough for the prescribed stage error.  The missing premise is that this
catalogue or WAP family must control the whole active cofinal table before
that row is selected.  The completed-row count does not decide this.

The canonical edge flat does not have (6.1).  Group (1.4) by its gap orbits,
write `m_g=|O_g|`, and suppress the bounded payload index.  Then

```text
M^(-1/2)sum_e U^(a_e)F_(d,g_e)
 =sum_g [m_g/sqrt(M)]
      {m_g^(-1)sum_(e in O_g)U^(a_e)F_(d,g)}.       (6.2)
```

There are three exact failures.

1. The outer coefficient mass is

   ```text
   sum_g m_g/sqrt(M)=sqrt(M),                       (6.3)
   ```

   and for the `t`-edge arm flat it is `M^(t/2)`, not `O(1)`.
2. Inside a fixed shape the largest convex atom is `1/m_g`, but R-730 gives
   only the upper bound `m_g<=N`.  It gives no lower bound; a shape may be a
   singleton and hence completely heavy.
3. If all edges are instead given the genuinely diffuse convex weights
   `1/M`, then the base vector changes from edge to edge through
   `F_(d,g_e)` and, in the full coefficient, through `f_(d,alpha,e)`.

Qualitative Blum--Hanson decay of each brace in (6.2), even when available,
cannot be multiplied by the growing coefficients in (6.3) without a rate.
Mixing transformations can have arbitrarily slow correlation decay.  The
physical `ell2` flat normalization is therefore not a disguised scalar
probability decomposition.  This is a genuine normalization firewall
against the direct bounded-mass lemma.  It is not, by itself, a proof that
all stagewise scalar arguments fail: once a finite family is physically
fixed before selection, a depth-dependent rate can be demanded by choosing
the row sufficiently late.

---

## 7. Comparison with the rank-one tower column template

The distinction from the Kalikow--Ryzhikov spraying mechanism is exact.

| Input | Mixing rank-one tower | General R-519 address flat |
|---|---|---|
| Common feature | One fixed tower-approximable test, up to a vanishing error | `F_(d,g)` and the shifted-tail reader `f_(d,alpha,e)` move |
| Scalar weights | Nonnegative column masses with bounded total mass, normalized to one | Hilbert-flat coefficients have `ell1` mass `sqrt(M)` or `M^(t/2)` |
| Diffuseness | Small-return lemma forces the largest relevant column mass to zero | R-730 only bounds a gap orbit from above and permits singleton shapes |
| Geometry | One generating rank-one column supplies scalar level offsets | At least `N-1` relative gaps; a legal table may have (0.7) shapes |
| Limit typing | Fixed tests are approximated before the tower level moves | The completed mark, gap product, and frozen tail can move with the active row |

Ryzhikov's recent exposition
[*Around Kalikow's theorem on multiple mixing*](https://arxiv.org/abs/2607.11852)
states the Blum--Hanson and small-return lemmas and applies them to spraying
light columns of a rank-one joining.  The classical theorem that mixing
rank-one transformations mix of every multiplicity uses precisely the
extra tower approximation structure; see
[*Mixing, rank, and minimal self-joining of actions with an invariant
measure*](https://www.mathnet.ru/eng/sm1042).

An ordinary Rokhlin lemma for a general aperiodic transformation supplies a
large finite tower after finitely many tests are fixed.  It does not supply
one nested generating column which simultaneously replaces the growing
family (0.9), turns the physical `ell2` coefficients into scalar joining
masses, and proves a small-return maximum-atom bound.

---

## 8. Exact handoff

The attempted origin attack has produced two differently quantified targets,
neither of which is `G_row-release` itself.

> **`G_address-spray`.**  On the same actual legal rows carrying the
> inherited JOINT response, compress the growing gap/tail family after the
> protected R-519 map into one depth-uniform fixed finite centered feature
> catalogue, with a vanishing `L2` remainder and nonnegative scalar shift
> weights of bounded total mass whose maximal atoms vanish.

`G_address-spray` implies vanishing of the protected response by (6.1).  It
is a strong alternative contradiction route, not a lower release theorem.
It is stronger than qualitative stagewise selection actually requires.

> **`G_active-table`.**  After freezing a depth and every earlier physical
> choice, put the entire remaining cofinal response table into a bounded
> reflexive/WAP or finitely approximable family whose readers and physical
> provenance are fixed before the active row value is selected.  The
> catalogue size, factorization constant, total finite mass, and mixing
> thresholds may depend arbitrarily on the frozen depth.

`G_active-table` would license row-by-row qualitative selection.  It does
not assert one catalogue across depths and is not contradicted by the growth
of `D_d`.  The fixed-scale Bernoulli orbit counts neither prove nor disprove
it; the moving-scale family (3.4) only shows that R-730/R-733 do not imply it
as a soft compactness statement.  The direct route may instead prove an
inherited reader and `G_row-release`.

The present inputs give neither.  In particular:

```text
R-730 gap dominance        -> upper orbit capacity, not spraying;
R-733 projective payload   -> local endpoint uniformity, not feature compactness;
R-758 protected trace      -> an upper Hilbert budget, not template collapse;
R-519 positivity/Markov    -> a Gram factorization, not scalar convex powers.
```

The shortest unresolved origin question remains whether the actual
nonproduct inherited mark and recursive same-`T` chronology prohibit the
gap/tail escape described above and force either an adapted normalized-flat
reader, a stagewise active-table WAP representation, or a bounded-mass
spraying representation.  No registered theorem answers it.

The corrected final ledger is

```text
one completed legal row
 -> exact finite gap/tail catalogue and the counts above;        PROVED

D_d->infinity across depths
 -> one depth-uniform O(1) template catalogue;                   FALSE

D_d->infinity across depths
 -> qualitative per-depth selection with depth-dependent data;  NO

whole active cofinal table at fixed depth
 -> previsible WAP/compact readers with physical provenance;     OPEN

actual inherited protected response
 -> G_active-table, G_address-spray, or G_row-release;           OPEN.
```

No result here proves or disproves multiple mixing, and no static or
Bernoulli stress is promoted to a bad off-diagonal graph hierarchy.
