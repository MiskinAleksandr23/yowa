# R-712: exact list recovery for the fixed `GF(256)` MDS transport family

## 0. Verdict

Fix the AES field-coordinate identification

```text
F=GF(2)[T]/(T^8+T^4+T^3+T+1),
G=(F,+)=F_2^8,
L={0,1,2,4,8,16,32,64,128} subset G.               (0.1)
```

Here a byte is written in the polynomial basis
`1,T,...,T^7`, and `L` is the zero address together with the eight honest
nonreference address labels.  Let `A subset L^6` be the `168^2=28224`
address words of the frozen `r=3` crossed polynomial `V` from R-701/R-705.

For pairwise distinct slopes `s_0,...,s_5 in F`, consider the affine
two-syndrome transport

```text
sum_x y_x=sigma_0,
sum_x s_x y_x=sigma_1.                               (0.2)
```

This report proves the following uniform theorem.

### Theorem 0.1 (fixed-field MDS list bound)

Every restriction class of `A` on the homogeneous code in (0.2) has size
at most `15`.  Consequently, on every affine syndrome coset,

```text
E V^2 <=15*28224=423360,
E |V| <=sqrt(423360)=650.6612021... <729.            (0.3)
```

The same bound survives every nonnegative mixture whose density depends
only on the sixteen syndrome bits.  Thus the entire fixed-AES,
distinct-slope `GF(256)`-linear `[6,4]` MDS family is excluded as a
value-one relaxed transport at `r=3`.

The proof is an exact `81`-point list-recovery calculation, not a random
search.  After two slopes are normalized to `0,1`, one further slope gives
class size at most `15` except for six explicitly listed slope/translate
pairs, where it gives `19`.  Every fourth distinct slope cuts each of those
six exceptional sets to at most `12`.

The scope is deliberately sharp.

1.  The field law, polynomial basis, and common coordinate identification
    are fixed by (0.1).  Independent linear changes of the six symbol
    alphabets need not preserve the list `L` relative to field
    multiplication and are not covered.
2.  Coordinatewise nonlinear permutations, nonlinear MDS orthogonal arrays,
    quasigroup transports, and the more general adjacent-edge-only
    transports remain open.  Section 5 gives an exact reason the character-
    quotient proof does not extend to them.
3.  Equation (0.2) supplies a relaxed nonnegative `a`-sector law.  It does
    not construct an all-odd payload `b` satisfying the honest forward and
    adjoint `P/Q` face equations.
4.  The theorem is a family-specific primal exclusion.  It is not a dual
    cover for the unrestricted R-701 transport LP and does not repair the
    affine-energy wall of R-705.

---

## 1. The field, the adjoint action, and the MDS code

Bytes are multiplied modulo the irreducible AES polynomial `0x11B`.  For
`c in F`, let `M_c:G->G` be multiplication by `c`.  Relative to the bit-dot
pairing

```text
<xi,y>=sum_(j=0)^7 xi_j y_j mod 2,                   (1.1)
```

define

```text
ad_c=M_c^T,
<ad_c xi,y>=<xi,c y>.                                (1.2)
```

The field is commutative, so

```text
ad_c ad_d=ad_(cd),       ad_0=0,       ad_1=I.       (1.3)
```

For the homogeneous version of (0.2), its binary-character annihilator is

```text
C_s^perp={ (a+ad_(s_x)b)_(x=0)^5 : a,b in G}.       (1.4)
```

Indeed, a word on the right pairs with `y` as

```text
<a,sum_x y_x>+<b,sum_x s_x y_x>=0.
```

Conversely, the two independent field equations have binary codimension
`16`; the right side of (1.4) also has dimension `16` because two distinct
slopes recover `a,b`.  Hence there is equality.

If the six slopes are distinct, deleting any two coordinates leaves a
`2 by 2` coefficient matrix with determinant `s_i+s_j!=0`.  The two deleted
symbols are therefore determined uniquely.  Uniform measure on any affine
coset has every four-coordinate marginal uniform and has density
`256^2`.  In particular it is a genuine maximally dense point of the
relaxed deleted-edge primal.

---

## 2. Normalization and the exact `81`-point reduction

Choose any two sites and relabel them `0,1`.  Put

```text
delta=s_0+s_1 !=0,
t_x=(s_x+s_0)/delta.                                 (2.1)
```

Then `t_0=0`, `t_1=1`, and all six `t_x` remain distinct.  This
normalization does not transform the address list.  It merely
reparametrizes the same annihilator, since

```text
a'=a+ad_(s_0)b,
b'=ad_delta b
```

give, using (1.3),

```text
a+ad_(s_x)b=a'+ad_(t_x)b'.                           (2.2)
```

Fix an address word `rho in L^6`.  A second word `zeta in L^6` is in the
same restriction class precisely when

```text
zeta_x+rho_x=a+ad_(t_x)b.                            (2.3)
```

Set

```text
u=zeta_0 in L,              v=zeta_1 in L.
```

The equations at the normalized sites determine

```text
a=u+rho_0,
b=u+v+rho_0+rho_1.                                  (2.4)
```

For every other site, (2.3) becomes

```text
zeta_x=c_x+F_(t_x)(u,v),
F_s(u,v)=u+ad_s(u+v),
c_x=rho_x+rho_0+ad_(t_x)(rho_0+rho_1).               (2.5)
```

Thus the local requirement `zeta_x in L` is exactly

```text
F_(t_x)(u,v) in c_x+L.                               (2.6)
```

The pair `(u,v)` determines the whole candidate word uniquely.  Therefore
every restriction class injects into an intersection of subsets of the
fixed `81`-point set `L^2`.

---

## 3. Exact incidence ledger

For `s notin {0,1}` and `c in G`, define

```text
N_s(c)=#{(u,v) in L^2:F_s(u,v) in c+L}.              (3.1)
```

The checker evaluates this definition using only byte multiplication,
binary parity, and integer counters.  Equivalently, for each of the `81`
pairs `(u,v)` and each `z in L`, it increments the unique translate

```text
c=F_s(u,v)+z.                                        (3.2)
```

This gives all `254*256` incidences without iterating over code atoms.  The
complete distribution of the per-slope maximum is

```text
max_c N_s(c)       number of slopes s
       9                    66
      10                    66
      11                    30
      12                    50
      13                    12
      14                    18
      15                     6
      19                     6.                      (3.3)
```

There are no values `16,17,18`.  Moreover, `N_s(c)=19` occurs at precisely

```text
(s,c)=(0x02,0),(0x03,0),(0x8c,0),
      (0x8d,0),(0xf6,0),(0xf7,0).                   (3.4)
```

For each of these six `19`-point sets, the checker exhausts every fourth
slope `t notin {0,1,s}` and every translate `d`.  It proves

```text
#{(u,v):F_s(u,v) in L,
          F_t(u,v) in d+L} <=12.                    (3.5)
```

The constant `12` in this exceptional subledger is attained, for example,
at `(s,t,d)=(0x02,0x04,0)`.

Equations (3.3)--(3.5) constitute a small exhaustive proof: there are only
`254*81*9` increments for (3.3), followed by
`6*253*19*9` increments for (3.5).  No random seed, floating-point
operation, or unlisted field slope enters the result.

### Proposition 3.1 (uniform class cap)

For six distinct slopes, every restriction class in `L^6` has size at most
`15`.

#### Proof

Use the `0,1` sites to parametrize the class by `(u,v)`.  Apply any third
site.  If its pair `(s,c)` is not in (3.4), (3.3) leaves at most `15`
pairs.  If it is exceptional, any fourth site has a distinct slope and
(3.5) leaves at most `12`.  Further sites only decrease the set.  QED.

The proposition is stronger than needed in one respect: it applies to the
whole simplex product `L^6`, before the row/column history restrictions
defining `A` are imposed.

---

## 4. Collision energy and every affine coset

Let `n_q` be the sizes of the restriction classes of the `28224` history
characters.  Proposition 3.1 and character distinctness give

```text
sum_q n_q=28224,                 max_q n_q<=15.
```

Hence

```text
sum_q n_q^2 <=15 sum_q n_q
              =423360
              <729^2=531441.                         (4.1)
```

On an affine syndrome coset, all history characters in one class restrict
to one homogeneous-code character with individual unit phases.  Its
coefficient has magnitude at most `n_q`, while different classes remain
orthogonal.  Parseval and Cauchy--Schwarz give (0.3).

If a normalized nonnegative density depends only on the two field
syndromes, conditioning fair product measure on those syndromes expresses
it as a probability mixture of affine coset laws.  The same `sqrt(423360)`
bound survives averaging.  Numerically,

```text
sqrt(423360)/729=0.8925393719... .                   (4.2)
```

This closes every affine coset and every syndrome-measurable mixture in the
fixed family.  It does not bound a density which uses finer information
inside the syndrome fibres.

---

## 5. Nonlinear-coordinate and honest-face firewalls

### 5.1 Coordinate permutations destroy the quotient dichotomy

An arbitrary coordinatewise permutation of the `256` alphabet symbols
preserves every four-coordinate marginal of an MDS orthogonal array.  It
does not preserve additive support, so Walsh correlations need no longer be
zero or a coset phase.

There is an exact witness.  The honest history pair

```text
theta=(0,1,0,1,0,1),
eta  =(1,0,1,0,1,0)                                  (5.1)
```

belongs to `H_P times H_Q` and has six nonreference address labels,
alternating `0x01,0x04`.  Choose a nonzero annihilator word

```text
d_x=a+ad_(s_x)b
```

with all six entries nonzero; this is always possible because, for fixed
`b!=0`, at most six choices of `a` are forbidden.  Independent invertible
binary-linear relabellings of the six symbol alphabets can send the six
labels in (5.1) to the respective `d_x`.  In the resulting coordinatewise
linear image of the MDS array, that one honest history character is
identically one.

Now transpose two symbols of opposite sign for the first local address
character at site `0`, leaving the other `254` symbols fixed.  The array is
still an MDS orthogonal array.  If `f` is the pulled-back local sign, then
`f` differs from the original Walsh sign at exactly two of the `256`
uniform symbols.  The same six-site history character therefore has exact
expectation

```text
E chi f=(254-2)/256=63/64.                            (5.2)
```

This fractional value is neither annihilator value one nor orthogonal value
zero.  Thus the class-counting/Parseval argument of Sections 2--4 cannot be
applied after independent linear coordinate changes, nonlinear coordinate
permutations, or to general quasigroup OAs without a new theorem.  Equation
(5.2) is a scope firewall, not a value-one relaxed counterexample: the other
`28223` summands and `E|V|` are not controlled by it.

### 5.2 Relaxed `a` is not the honest payload

Uniform measure on (0.2) is a genuine positive maximally dense `a`-sector
law.  The relaxed optimizer would choose `b=a sign(V)` pointwise.  Nothing
in the MDS list calculation places that `b` in the forward `P`-row and
adjoint `Q`-column face subspaces or supplies the lower-face coefficient
linkages.  Hence R-712 produces neither an honest endpoint nor an honest
counterexample.

### 5.3 The unrestricted dual remains open

The bound (4.1) exploits the sigma-algebra generated by one fixed pair of
linear syndromes.  It is not a pointwise cover

```text
|V(y)|<=sum_e phi_e(y_(O\e))
```

on the full shape cube.  R-705 already shows that the simplest affine
conditional-energy potentials cannot have cost below `729`.  R-712 neither
reverses that wall nor excludes nonlinear potentials depending on the full
conditional cut matrices.  The unrestricted relaxed R-701 LP and the full
honest `P/Q` face LP remain open.

---

## 6. Exact frontier

```text
fixed AES GF(256), six distinct slopes,
all affine cosets and syndrome mixtures:       excluded, ratio <=0.89254;

independent coordinate basis changes:          open beyond the fixed list;
nonlinear coordinate permutations/MDS OAs:     open;
general adjacent-edge/quasigroup transports:   open;
unrestricted relaxed dual:                     open;
honest forward/adjoint b-face program:          open.                 (6.1)
```

The useful new fact is the uniform list cap `15`.  The missing theorem is
not another search over field slopes; it must control transports outside
this fixed linear syndrome geometry or exploit the honest face equations.
