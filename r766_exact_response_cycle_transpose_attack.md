# R-766A: exact response-weighted corner-transpose audit

## 0. Corrected verdict

The proposed transpose closure of the **whole** canonical flat-polynomial
response is false as a formal finite-stage inference.  The corner algebra is
exact on the homogeneous mixed-corner (`10`) subcatalogue, but that
subcatalogue omits the root fiber on both active incidence axes and is only a
proper-image/lower-order sector.  Every genuinely surjective transverse
all-two top cycle contains `00` and `11` side corners, so every such cycle
meets the frozen-offset defect below.

The literal retained grouped scalar is

```text
E_(d,delta)^int
 =r^(-d) sum_(u!=w,gamma)
   p_gamma^(-1)a_(gamma,u)conjugate(a_(gamma,w)).    (0.1)
```

After one canonical flat-window polynomial surrogate is frozen, its raw
word coefficients are address blind.  That fact proves equal weights for
the **natural address transpose**.  It does not prove equality of the
frozen occurrence marks needed to transpose the active parameters.

At adjacent levels put

```text
L_i=p_i(a_j),                 R_i=p_i(b_(j+1)),      (0.2)
```

where `L_i,R_i` are frozen while `b=b_j` and `a=a_(j+1)` move.  A raw local
corner `c=(epsilon,i;eta,k)` has time

```text
t_c(a,b)
 =(1-epsilon)L_i+epsilon p_i(b)
 +(1-eta)p_k(a)+eta R_k.                             (0.3)
```

There is an exact corner involution `sigma`:

```text
10(i,k) -> 10(k,i),
01(i,k) -> 01(i,k),
00(i,k) -> 11(k,i),
11(i,k) -> 00(k,i).                                 (0.4)
```

It swaps the two active incidence maps, but the exact time identity is

```text
t_c(b,a)=t_(sigma c)(a,b)+Delta_c,                  (0.5)

Delta_10=Delta_01=0,
Delta_(00(i,k))=L_i-R_i,
Delta_(11(i,k))=R_k-L_k.                            (0.6)
```

Thus the true transpose transports the occurrence payload by
`f -> U^[Delta_c]f` (equivalently, adds `Delta_c` to its frozen offset).
The complete flat catalogue contains the natural `sigma c` address with
its natural offset, not automatically this additionally translated mark.
Unless the marked coefficient measure is invariant under that transport,
the full response is not transpose closed.

The exact surviving positive statement is

```text
complete all-10 marked/colored subcatalogue
 -> exact response-weighted transpose closure;               PROVED
                                      algebraically, but proper-image /
                                      not the surjective all-two top sector

complete four-corner flat-polynomial cycle catalogue
 -> natural address closure alone;                            PROVED

natural address closure
 -> exact active-parameter transpose closure;                 FALSE
                                                    without offset-mark
                                                    invariance

surjective transverse all-two top incidence
 -> contains at least one 00 and at least one 11 corner;       PROVED

all-two top incidence
 -> every occurrence has corner 10;                           FALSE

full actual response
 -> equal first-swap iterated limits;                          OPEN as
                                      G_corner-transpose-defect

hard R-749 atom -> one common previsible surrogate in both orders;
                                                               OPEN as
                                      G_flat-previsible-table

surjective non-all-two reverse-HA sector;                      OPEN as
                                      G_PG-HA.
```

No multiple-mixing theorem and no graph counterexample is claimed.

---

## 1. Canonical flat expansion and coefficient provenance

There are two address layers which must not be identified.  The literal
R-749 endpoint uses its current old-word set

```text
W_d^old=[r]^d,                 N_d^old=r^d,          (1.1a)
```

and this is the source of the factor `r^(-d)` in (0.1).  One R-425
conditional-square lift starts with `r=s+1` roles and adjoins a new
replica-role digit in `{0,1} times [s]`, of cardinality `2s`.  The adjacent
corner map acts on two such **new role digits** inside the combined physical
address; it does not turn the old alphabet `[r]` into `{0,1} times [s]`.
When R-765 writes a pure iterated new-role flat its count is `(2s)^d`.

All coefficient arguments below use the appropriate cardinality
`N_d=|W_d|` of the flat actually being expanded.  They are unchanged by
the outer old-word factors, which are carried as frozen tail digits.  Thus
no equality `r=2s` and no equality of the two normalizations is assumed.
Write

```text
v_d=N_d^(-1/2)sum_(z in W_d)X_z.                    (1.1)
```

The retained R-749 atom is a real function of a finite clipped orbit
window of `v_d`.  At one frozen depth, first replace it by one bounded
continuous flat-window surrogate.

No boundedness of the original one-cell payload `q in L2` is assumed.
Before polynomial expansion, truncate the finitely many payload
occurrences at a level `B_d`.  For every finite graph row,

```text
||N_d^(-1/2)sum_z U^[t_z](q-q^[B_d])||_2
 <=sqrt(N_d)||q-q^[B_d]||_2.                       (1.2)
```

At fixed `d` there are only finitely many response and window occurrences,
so `B_d` can make their total Cauchy--Schwarz error arbitrarily small.  No
choice uniform in `d` is used.  The truncated window lies in a compact box,
on which the continuous surrogate has a uniform polynomial approximation:

```text
m_(gamma,L)
 =sum_alpha c_(gamma,alpha)
   product_(t<=ell_alpha)
      (U^[h_(alpha,t)]v_d^[B_d])^epsilon_(alpha,t). (1.3)
```

Reality is imposed by adjoining conjugate monomials.  Expanding every flat
in (1.3), an internal address tuple

```text
zbold=(z_1,...,z_(ell_alpha)) in W_d^(ell_alpha)    (1.4)
```

has coefficient

```text
c_(gamma,alpha)N_d^(-ell_alpha/2),                  (1.5)
```

independent of the named word addresses.  Inserting the expansion in both
arms of (0.1), one raw datum can be recorded as

```text
q=(gamma,u,w,alpha,beta,zbold,ybold,pi),             (1.6)
```

where `pi` records conjugation flags, the arm, equality/Hoeffding
partition, occurrence colors, corner types, and frozen offsets.  Its
coefficient has schematic exact form

```text
kappa_q
 =N_d^(-1)p_gamma^(-1)
   c_(gamma,alpha)conjugate(c_(gamma,beta))
   N_d^(-(ell_alpha+ell_beta)/2) epsilon_pi.         (1.7)
```

For the canonical full multinomial expansion, `epsilon_pi` is built from
partition-lattice/Moebius and polarization data.  A bijection of occurrence
addresses preserves the equality lattice; carrying the arm and conjugation
flags preserves the polarization type.  Hence this canonical coefficient
is invariant under the **natural** corner relabeling (0.4).  A convention
which attaches a sign to the name `00` rather than to its transported
polarization datum is not invariant; that possible failure belongs in the
coefficient defect of Section 5.

Address blindness is therefore a coefficient theorem.  It says nothing
about equality of the natural frozen offsets `L_i` and `R_i`.

---

## 2. Exact corner transpose

### 2.1 Active incidence ledger

Adjoin a formal root label `0` with active coefficient `p_0=0`.  For
`c=(epsilon,i;eta,k)` define

```text
A(c)=k if eta=0,       A(c)=0 if eta=1,
theta(c)=i if epsilon=1, theta(c)=0 if epsilon=0.    (2.1)
```

Here `A` is the `a`-axis incidence and `theta` the `b`-axis incidence.
The four corners have types

```text
10: both active,       00: a only,
11: b only,            01: neither active.          (2.2)
```

Direct substitution in (0.4) gives

```text
A(sigma c)=theta(c),       theta(sigma c)=A(c).      (2.3)
```

The map is an involution.  Applied at the two active levels of every full
word and leaving all other digits fixed, it is a bijection of the complete
word set.  Therefore it preserves `u!=w`, all full-word equalities and
inequalities, every collision partition, and the alternating cycle type.

### 2.2 Frozen-offset transport

Equations (0.5)--(0.6) follow by checking the four rows:

```text
10: p_i(a)+p_k(b)       =p_k(b)+p_i(a),
01: L_i+R_k             =L_i+R_k,
00: L_i+p_k(b)          =[p_k(b)+R_i]+(L_i-R_i),
11: p_i(a)+R_k          =[L_k+p_i(a)]+(R_k-L_k).    (2.4)
```

Moreover

```text
Delta_(sigma c)=-Delta_c.                           (2.5)
```

Consequently the **fully marked** transpose `hatsigma` is an involution:
apply `sigma` to the address and incidence data and add `Delta_c` to the
offset carried by that occurrence.  For a graph term

```text
F_q(a,b)
 =int product_(x in O_q)
   U^[c_(q,x)+p_(A_q(x))(a)+p_(theta_q(x))(b)]
      f_(q,x) dmu,                                  (2.6)
```

one has the exact finite identity

```text
F_(hatsigma q)(a,b)=F_q(b,a).                       (2.7)
```

This is an equality of integer-time expressions.  It assumes no symmetry
of a limiting joining.

The natural catalogue involution `sigma_nat` uses (0.4) but keeps the
frozen offsets dictated by the transformed physical word.  In general

```text
sigma_nat q != hatsigma q.                          (2.8)
```

They agree on every `10` or `01` occurrence.  They disagree at a `00` or
`11` occurrence unless the displayed frozen offset gap vanishes, or unless
all such gaps in one scalar integral are a common diagonal translation.

### 2.3 Hermitian arm involution is different

The ordered sum in (0.1) is closed under

```text
(gamma,u,w,alpha,beta,zbold,ybold,pi)
 ->(gamma,w,u,beta,alpha,ybold,zbold,pi^dagger).     (2.9)
```

It conjugates both the coefficient and scalar term.  This makes the full
off-word response real.  It neither swaps the active scales nor repairs
(2.8).  Positivity of `p_gamma^(-1)` likewise does not impose frozen-offset
invariance.

---

## 3. All-two does not select the `10` corner

The formal root in (2.1) is one of the `r=s+1` incidence labels.  Let

```text
P_0=A^(-1){0},          Q_0=theta^(-1){0},
t=|P_0 meet Q_0|.                                    (3.1a)
```

In an all-two top term both root fibers have size two.  The corner counts
are therefore exactly

```text
n_01=t,             n_00=2-t,             n_11=2-t. (3.1b)
```

If the two perfect matchings are transverse, they share no block.  Hence
`P_0!=Q_0`, so `t<=1`, and

```text
n_00>=1,                    n_11>=1.                 (3.1c)
```

This is the occurrence-selection lemma: it has the opposite conclusion
from the hoped-for all-`10` reduction.  Every surjective transverse all-two
top term contains both side corners.  An all-`10` term omits label zero from
both incidence maps and has image size at most `s=r-1`; it is a proper-image
or lower-order term, not the unresolved full top sector.

The following six-occurrence ledger is the smallest explicit obstruction.
Let `r=3`, `O={0,1,2,3,4,5}`, and define

```text
A fibers:      {0,1}, {2,3}, {4,5},
theta fibers:  {1,2}, {3,4}, {5,0}.                 (3.1)
```

Both maps are surjective and all-two.  Their perfect matchings share no
edge, and their union is one alternating six-cycle.  Assign raw corners
and nonroot roles as follows:

```text
x    (A(x),theta(x))    corner
0       (0,2)           11(2,1)
1       (0,0)           01(1,1)
2       (1,0)           00(1,1)
3       (1,1)           10(1,1)
4       (2,1)           10(1,2)
5       (2,2)           10(2,2).                   (3.2)
```

The notation `corner(i,k)` lists the level-`j` and level-`j+1` roles.
Equations (2.1) recover exactly the two maps in (3.1).  Thus this is a
fully transverse all-two top ledger containing side corners; it is not a
proper-face term and neither incidence map is non-all-two.

Its offset-transport vector contains

```text
Delta_0=R_1-L_1,       Delta_2=L_1-R_1,             (3.3)
```

and zeros on the other four occurrences.  When `L_1!=R_1`, (3.3) is not a
common diagonal translate.  Hence the natural address partner and the
true parameter-transpose partner are distinct marked terms.

This also answers the possible degree shortcut.  A side corner need not
create a singleton fiber: the inactive coefficient is the root member of
an all-two fiber.  Nor can it be declared lower order: every block of both
perfect matchings in (3.1) is present in the full-top form.

The construction is not a small-arity artifact.  For every `r>=3`, take a
bipartite incidence cycle with vertices `P_i,Q_i` (`i mod r`) and occurrence
edges

```text
(P_i,Q_i),                 (P_i,Q_(i-1)).            (3.4)
```

Declare `P_0,Q_0` to be the root vertices.  Then `(P_0,Q_0)` is `01`,
`(P_0,Q_(r-1))` is `11`, `(P_1,Q_0)` is `00`, and all remaining edges are
`10`.  Formula (3.4) is one connected alternating `2r`-cycle, so in
particular it gives the required physical incidence pattern at every
registered arity `r>=5`.  Choosing the same nonroot frozen role on the
`00/11` pair gives the nonconstant offset vector (3.3).

Terms with other degree profiles may of course fall into proper-face,
aligned, or non-all-two sectors.  The example proves that no such reduction
is available merely from the presence of `00/01/11`.

---

## 4. Algebraic all-`10` closure is lower order

Restrict algebraically to the complete canonical subcatalogue in which every
moving occurrence has raw corner `10`; inactive fixed factors may already
have been absorbed into a transported occurrence color only when this is an
exact algebraic absorption.

On this subcatalogue `Delta=0` occurrence by occurrence, so

```text
hatsigma=sigma_nat,
kappa_(hatsigma q)=kappa_q,
F_(hatsigma q)(a,b)=F_q(b,a).                       (4.1)
```

The first equality uses the full Cartesian flat sums and the canonical
corner-blind polarization described after (1.7).  Therefore, for the full
all-`10` transverse cycle aggregate,

```text
H_(10,cyc)(a,b)
 =Re sum_(q in C_(10,cyc))kappa_qF_q(a,b),

H_(10,cyc)(a,b)=H_(10,cyc)(b,a).                   (4.2)
```

Both existing iterated limits over the same two cofinal axes agree for this
subaggregate.  However, (3.1a)--(3.1c) show that it omits both root fibers.
It is therefore a proper-image/lower-order algebraic sector, not a positive
solution of any surviving transverse all-two **top** cycle.  Every genuine
surjective transverse top cycle lies in the side-corner defect of Section 5.

The same conclusion holds for a larger subcatalogue if every occurrence
offset vector is invariant under `hatsigma` modulo one common translation
per scalar integral and its polarization coefficient is invariant.  That
is an additional marked symmetry, not a consequence of flat address
blindness.

---

## 5. Exact minimal defect

Let the term universe include every address, color, conjugation flag,
corner, equality partition, and frozen offset.  Extend the actual response
coefficient `kappa_q` by zero to missing marked terms.  Since `hatsigma` is
an involution and (2.7) holds, the exact antisymmetric ledger is

```text
Def_(hatsigma)(q)=kappa_q-kappa_(hatsigma q),        (5.1)

H(a,b)-H(b,a)
 =Re sum_q Def_(hatsigma)(q)F_q(a,b).               (5.2)
```

For the canonical polynomial expansion the natural address coefficients
are equal.  In that case (5.2) is precisely an **offset/color support
defect**: the natural transformed word exists, but the additionally shifted
payload required by (0.6) need not exist with the same coefficient.

If a polarization convention is not transported as partition data, its
sign change is automatically included in (5.1).  For the canonical full
Moebius/polarization expansion, relabeling preserves the partition lattice
and its coefficients, so the side-offset defect (0.6) is the remaining
one.

The narrow replacement for blanket marked-cycle WAP is therefore:

### `G_corner-transpose-defect`

For the actual frozen response weights, both relevant iterated limits of
the right side of (5.2) vanish.

Equivalent sufficient versions are:

1. the actual marked coefficient measure is `hatsigma`-invariant;
2. every retained side-corner orbit has matching translated colors and
   equal coefficients;
3. the non-invariant side-corner sum has a whole-table separated/WAP
   expansion with zero antisymmetric limits.

The defect is identically zero on the all-`10` subcatalogue, but that
subcatalogue is proper-image by Section 3.  It is not automatic on any
genuine surjective transverse all-two top cycle: (3.1c) forces the side
corners which carry (0.6).

---

## 6. Remaining scope firewalls

Even a proof of `G_corner-transpose-defect` would concern a chosen finite
flat surrogate.  R-749 gives completed-law continuity-set approximation of
the hard atom.  To use one surrogate in both active orders one still needs
a choice made before `a,b` move whose replacement error is invisible in
both iterated response values:

```text
G_flat-previsible-table.                             (6.1)
```

Pointwise martingale convergence, completed-law `L2` approximation, or a
different surrogate chosen for every graph row does not prove (6.1).

The surjective non-all-two fully split sector also retains the reverse-HA
graph-origin gate `G_PG-HA`.  The corrected fixed-depth ledger is

```text
aligned all-two;                                    R046 CLOSED
all-10 algebraic subcatalogue;                      proper-image / lower order
surjective transverse all-two marked sector;       G_corner-transpose-defect OPEN
surjective non-all-two AH order;                    R507 CLOSED
surjective non-all-two reverse HA;                  G_PG-HA OPEN.       (6.2)
```

Finally, finite symmetry must be installed before unequal selector charts
or a final diagonal selection; R-726's opposite-order transpose warning
still applies.  One fixed-depth adjacent exchange does not construct all
compatible intermediate histories, a simultaneous R-730-legal point,
`G_row-release`, or the final collision contradiction.

---

## 7. Handoff

The first-swap cycle question has been narrowed, but not closed.  The
correct finite involution is the corner map (0.4) together with the
frozen-offset transport (0.6).  Complete flat sums guarantee the natural
address partner and equal raw coefficient; they do not guarantee the
translated occurrence mark.

The only zero-defect corner class, all-`10`, misses both root fibers and is
lower order.  Thus no genuinely surjective transverse all-two top cycle was
closed by the algebraic symmetry; every such cycle reaches the defect gate.

The next exact target is to show that the response-specific sum in (5.2)
vanishes in both iterated limits, or to derive a physical identity pairing
the `00` and `11` side-corner marks.  In parallel one still needs the hard
atom previsible-table transfer and the non-all-two reverse-HA graph tail.
