# R-898: a superlacunary packet surface can contain no admissible Ramsey sum

## 0. Verdict

**THE PURE SURFACE-CONTAINMENT ASSERTION IS FALSE / ONE ESCAPING GAP
COORDINATE CAN BE THINNED TO HAVE FINITE NONZERO-DIFFERENCE FIBRES / SUCH A
COORDINATE SET CONTAINS NO `Sigma_m` FOR ANY `m>=2` / HENCE THE ROOTED
PACKET SURFACE CONTAINS NO ADMISSIBLE `tilde-Sigma_(2s-1)` / ONLY AN
OFF-SURFACE DYNAMICAL PROPAGATION GATE REMAINS.**

Let `s>=2`, put `m=2s-1`, and root the crossed Gram of rows `i<k` at
role `1`.  R-888/R-892 give

```text
g(i,k)=
 (n_(2,i)-n_(1,i),...,n_(s,i)-n_(1,i),
  n_(1,k)-n_(1,i),...,n_(s,k)-n_(1,i)) in Z^m.          (0.1)
```

Its first coordinate is

```text
pi_1(g(i,k))=d_i:=n_(2,i)-n_(1,i),                      (0.2)
```

independent of `k`.  Full physical separation says that `(d_i)` escapes
every finite subset of `Z`.  It can therefore be thinned to one sign with

```text
|d_(i_(r+1))|>3|d_(i_r)|.                               (0.3)
```

For the thinned set `D={d_(i_r)}`, every equation

```text
x-y=c,   x,y in D,   c!=0,                              (0.4)
```

has only finitely many solutions.

That elementary property excludes every `Sigma_m` sum with `m>=2` whose
scalar generator sequences escape.  Indeed, change one value of the first
generator, freeze all middle indices, and vary the last generator.  This
produces infinitely many distinct pairs in `D` with one fixed nonzero
difference, contradicting (0.4).

If an admissible `tilde-Sigma_m` lay in the packet surface, its first
coordinate would be exactly such a scalar `Sigma_m`: admissibility requires
the first coordinate of every vector generator to escape.  Consequently the
thinned packet surface contains no admissible `tilde-Sigma_m`.

This argument does not assume that an embedded Ramsey generator is assembled
from the natural `p_i` and `q_k`, has bounded coefficients, respects row
supports, or has a prescribed sign.  Projection handles all possible
generators and all cancellations at once.

Thus the caveat left open by R-888/R-892 has a negative answer for **direct
containment in the selected surface**.  A strict bad tail survives the legal
thinning, so Bergelson--Zelada cannot be activated merely by finding its
admissible set among the actual packet pairs.  What is not excluded is a new
analytic statement propagating badness from this admissible-free surface to
off-surface configurations.  Such propagation would still close the gate,
but it is not a pure Ramsey containment lemma.

R-898 proves neither a strict packet release, any `G_s`, nor the universal
multiple-mixing implication.

---

## 1. The exact projection of the rooted surface

For row times

```text
n_j=(n_(1,j),...,n_(s,j)) in Z^s,                       (1.1)
```

the crossed `s`-packet Gram has `2s` fixed readers.  Translating by
`-n_(1,i)` roots the first left reader at time zero and leaves the `m=2s-1`
times in (0.1).  Equivalently,

```text
g(i,k)=p_i+q_k,

p_i=(n_(2,i)-n_(1,i),...,n_(s,i)-n_(1,i),
     -n_(1,i),...,-n_(1,i)),

q_k=(0,...,0,n_(1,k),...,n_(s,k)).                      (1.2)
```

The repeated/zero directions in (1.2) were the obstruction isolated in
R-888.  The present argument needs less structure: from (0.1),

```text
pi_1(E) subset D_0:={d_i:i>=1},
E={g(i,k):i<k}.                                         (1.3)
```

In fact equality holds in (1.3), because every `i` has some `k>i`.

The physical pairwise-separation hypothesis includes

```text
d_i=n_(2,i)-n_(1,i) ->infinity in Z,                    (1.4)
```

where `->infinity` means leaving every finite subset and permits either
sign.  No monotonicity or chosen sign is implicit in (1.4).

If the row sequence is replaced by a subsequence `(i_r)`, its crossed surface
is

```text
E'={g(i_r,i_t):r<t},                                    (1.5)
```

and

```text
pi_1(E')=D:={d_(i_r):r>=1}.                             (1.6)
```

Full separation, every already imposed finite overlap-avoidance condition,
and a tail-uniform bad Gram estimate all pass to this subsequence.

---

## 2. Signed lacunary thinning and finite difference fibres

### Lemma 2.1 (one-sign lacunary thinning)

Let `(d_j)` be an integer sequence escaping every finite subset of `Z`.
There is a subsequence `(d_(i_r))` and a sign `epsilon in {+1,-1}` such that

```text
0<epsilon d_(i_1)<epsilon d_(i_2)<...,
|d_(i_(r+1))|>3|d_(i_r)|.                              (2.1)
```

#### Proof

Zero occurs only finitely often.  At least one of the positive and negative
half-lines contains infinitely many terms.  On that half-line the magnitudes
are unbounded: otherwise infinitely many terms would lie in one finite set,
contrary to escape.  Choose recursively a later term of the same sign whose
magnitude is more than three times the previous magnitude.  QED.

This explicitly tracks signed escape.  Multiplication by `epsilon` is only a
proof convenience and does not alter any difference multiplicity.

### Lemma 2.2 (finite nonzero-difference fibres)

Suppose

```text
D={epsilon M_r:r>=1},
0<M_1<M_2<...,
M_(r+1)>3M_r.                                           (2.2)
```

Then for every fixed `c!=0`,

```text
F_c={(x,y) in D^2:x-y=c}                                (2.3)
```

is finite.

#### Proof

Multiplying both coordinates and `c` by `epsilon`, assume `epsilon=1`.
For `c>0`, any solution is `(M_u,M_v)` with `u>v`, and

```text
c=M_u-M_v >= M_u-M_(u-1) > (2/3)M_u.                   (2.4)
```

Thus `M_u<3c/2`, which permits only finitely many `u`.  For `c<0`, swap the
two coordinates and apply the positive case to `-c`.  QED.

Only finiteness is needed below.  No uniqueness of digit expansions and no
bounded-coefficient hypothesis is being smuggled into the argument.

---

## 3. A finite-difference set contains no escaping `Sigma_m`

The next lemma is the whole combinatorial obstruction.

### Lemma 3.1 (two free summands already contradict finite fibres)

Let `m>=2`, let `D subset Z` satisfy

```text
for every c!=0, {(x,y) in D^2:x-y=c} is finite,          (3.1)
```

and let

```text
a^(r)_k in Z,       r=1,...,m, k>=1,                    (3.2)
```

be scalar sequences, each escaping every finite subset of `Z`.  Then it is
impossible that

```text
{a^(1)_(k_1)+...+a^(m)_(k_m):
  k_1<...<k_m} subset D.                                (3.3)
```

#### Proof

Because `a^(1)` escapes, it has infinite range.  Choose two indices `u,v`
with

```text
c:=a^(1)_u-a^(1)_v !=0.                                (3.4)
```

For `m=2`, let `t` range over all integers larger than `max(u,v)`.  For
`m>=3`, first choose fixed indices

```text
max(u,v)<k_2<...<k_(m-1),                               (3.5)
```

and then let `t>k_(m-1)`.  Write

```text
C=a^(2)_(k_2)+...+a^(m-1)_(k_(m-1))                    (3.6)
```

with `C=0` when `m=2`, and set

```text
x_t=a^(1)_u+C+a^(m)_t,
y_t=a^(1)_v+C+a^(m)_t.                                 (3.7)
```

Both index tuples in (3.7) are ordered, so (3.3) gives `x_t,y_t in D`, while

```text
x_t-y_t=c                                               (3.8)
```

for every such `t`.  Translation by the fixed constants in (3.7) preserves
escape.  Hence `(x_t)` has infinite range because `a^(m)` does, producing
infinitely many distinct pairs in the fibre `F_c`.  This contradicts (3.1).
QED.

The ordered-index quantifier is essential and has been used exactly: the two
first-generator indices are chosen before the frozen middle indices, and the
last-generator index is varied beyond all of them.  The proof works already
for `m=2`; no high-dimensional rectangle theorem is needed.

### Corollary 3.2 (projection obstruction for `tilde-Sigma_m`)

Let `A subset Z^d` and suppose one coordinate projection satisfies

```text
pi_t(A) subset D                                       (3.9)
```

for a set `D` with (3.1).  Then `A` contains no admissible
`tilde-Sigma_m` set for any `m>=2`.

#### Proof

An admissible `tilde-Sigma_m` subset has generators

```text
v^(r)_k=(v^(r)_(k,1),...,v^(r)_(k,d)) in Z^d           (3.10)
```

such that every coordinate sequence `v^(r)_(k,t)` escapes, and the coordinate
differences inside each fixed direction also escape.  If all ordered sums

```text
v^(1)_(k_1)+...+v^(m)_(k_m)                             (3.11)
```

lay in `A`, projection to coordinate `t` would give (3.3) with

```text
a^(r)_k=v^(r)_(k,t).                                   (3.12)
```

Lemma 3.1 contradicts this.  The additional pairwise-coordinate part of
admissibility is not even needed.  QED.

Corollary 3.2 quantifies over **all** admissible vector generators.  They may
have unbounded coefficients, nonlinear dependence on `k`, mixed signs,
support cancellations, or no visible relation to `p_i,q_k` in (1.2).

---

## 4. The packet-surface noncontainment theorem

### Theorem 4.1

For every `s>=2` and every fully separated infinite row sequence
`(n_(1,j),...,n_(s,j))`, there is a row subsequence such that its rooted
crossed-Gram surface

```text
E'={g(i_r,i_t):r<t} subset Z^(2s-1)                     (4.1)
```

contains no admissible `tilde-Sigma_m` set for any `m>=2`.  In particular it
contains no admissible `tilde-Sigma_(2s-1)` set.

#### Proof

By full separation, the first gap `d_j=n_(2,j)-n_(1,j)` escapes.  Apply
Lemma 2.1 and let `D={d_(i_r)}` be the resulting one-sign ratio-`3`
subsequence.  Lemma 2.2 gives finite nonzero-difference fibres for `D`.
Equations (1.5)--(1.6) give `pi_1(E')=D`.  Corollary 3.2 now excludes every
admissible `tilde-Sigma_m`, `m>=2`.  QED.

This is stronger than merely producing one exceptional row system: every
fully separated selector has a legal subselector with the obstruction.  It
does **not** say that the unthinned original surface never contains an
admissible set.  That stronger assertion is unnecessary for refuting a
subsequence-stable direct-containment mechanism.

For a strict tail of bad packet Grams, passage to `(i_r)` retains

```text
C_(i_r,i_t) -> theta>0       uniformly as r<t go late.   (4.2)
```

Thus a proof may assume from the outset that its entire selected bad packet
surface has the noncontainment property in Theorem 4.1.

---

## 5. An explicit superlacunary row construction

The abstract thinning proof already answers the containment question.  Here
is a standalone construction satisfying a strong finite-circuit form of
superlacunarity.

For fixed `s>=2`, define

```text
H_r=2^(r^2),                      r>=1,
rho(a,j)=s(j-1)+a,
n_(a,j)=H_(rho(a,j)),             a=1,...,s, j>=1.       (5.1)
```

All physical times are distinct and positive.  Since

```text
H_(r+1)/H_r=2^(2r+1) ->infinity,                         (5.2)
```

any two distinct physical times with both row labels late grow apart.  The
same estimate gives the usual bounded finite-circuit avoidance.  More
precisely, fix `L,C`.  After grouping equal physical labels, take any
nonzero sum of at most `L` distinct terms

```text
S=sum_(ell=1)^q c_ell H_(r_ell),
r_1<...<r_q,
0<|c_ell|<=C,
q<=L.                                                       (5.3)
```

Then

```text
|S| >= H_(r_q)-C(L-1)H_(r_q-1) ->infinity               (5.4)
```

as the largest label `r_q` goes to infinity.  Thus every fixed bounded-size,
bounded-coefficient overlap circuit disappears beyond a finite prefix unless
it cancels formally after equal labels are grouped.

The first rooted gaps are

```text
d_j=H_(s(j-1)+2)-H_(s(j-1)+1)>0.                        (5.5)
```

Writing `r=s(j-1)+1`, one has `d_j<H_(r+1)`, whereas

```text
d_(j+1)=H_(r+s+1)-H_(r+s)>3H_(r+1)>3d_j.                (5.6)
```

The first inequality in (5.6) follows immediately from (5.2); its weakest
case is already `s=2,r=1`, where the relevant scale ratio is far larger than
`3`.  Hence the unthinned explicit surface itself satisfies Lemma 2.2 in its
first coordinate and contains no admissible `tilde-Sigma_m`, `m>=2`.

This explicit model also shows why checking only bounded natural
`p/q`-circuits would have been too weak.  Formula (5.4) verifies that useful
superlacunarity, but the exclusion of arbitrary Ramsey generators comes from
Lemmas 3.1 and 3.2, not from (5.4).

---

## 6. Exact consequence for the R-888 bridge

Let `Bad_epsilon subset Z^(2s-1)` be the ambient bad set for the fixed
`2s` packet readers.  A strict scalar tail and a sufficiently small fixed
`epsilon` give only

```text
E'_tail subset Bad_epsilon.                              (6.1)
```

R-888 observed that Bergelson--Zelada would give a contradiction if
`Bad_epsilon` contained an admissible `tilde-Sigma_(2s-1)` set.  R-898 now
shows

```text
strict bad packet tail
 ->selected packet surface contains admissible
   tilde-Sigma_(2s-1)                                   FALSE. (6.2)
```

Indeed the tail can always be thinned so that its selected surface contains
no admissible `tilde-Sigma_m` of any rank `m>=2`.

There remains a logically different possible gate:

### `G_Ramsey-off-surface-propagation(s)`

> Tail-uniform bad crossed `s`-packet correlations on an admissible-free
> rooted surface force the **ambient** bad correlation set to contain an
> admissible `tilde-Sigma_(2s-1)` set, not necessarily made from packet-pair
> configurations.

Bergelson--Zelada plus this gate would still exclude the strict packet tail.
But the new gate must use analytic/dynamical structure such as positivity,
finite differences, van der Corput, or same-one-`T` graph identities to
propagate badness away from `E'`.  Neither the definition of
`tilde-Sigma`, tail uniformity, nor superlacunarity supplies it.

The distinction is important:

* R-898 disproves direct **on-surface containment**.
* It does not prove that `Bad_epsilon` itself is admissible-free.
* It does not build a positive-definite correlation law realizing arbitrary
  prescribed bad values on `E'`.
* It does not construct a mixing transformation or a counterexample to
  Rokhlin's problem.
* It does not release `G_2` or any higher `G_s`.

---

## 7. Status ledger

```text
fully separated first packet gap
 ->escaping scalar sequence;                                  PROVED

escaping scalar sequence
 ->one-sign ratio-3 subsequence;                              PROVED

ratio-3 scalar set
 ->finite fibres for every nonzero difference;                PROVED

finite nonzero-difference fibres
 ->no escaping Sigma_m for every m>=2;                        PROVED

admissible tilde-Sigma_m in rooted surface
 ->escaping Sigma_m in its first-coordinate projection;       PROVED

every fully separated packet selector
 ->a subsequence whose surface has no admissible
   tilde-Sigma_m for every m>=2;                              PROVED

explicit superlacunary rows (5.1)
 ->surface has no admissible tilde-Sigma_(2s-1);               PROVED

strict tail packet Gram
 ->its selected surface contains admissible
   tilde-Sigma_(2s-1);                                        FALSE

strict tail packet Gram
 ->ambient bad set contains an off-surface admissible
   tilde-Sigma_(2s-1);                                        OPEN

R-898 ->G_s or universal multiple mixing;                     NOT DERIVED
```

The exact remaining Ramsey route is therefore off-surface dynamical
propagation, not combinatorial extraction inside the packet-pair catalogue.
