# Independent hostile audit of R-712 (`mds_list_recovery_r712`)

## 0. Audit verdict

The frozen R-712 finite calculation is correct.  An independent
implementation reproduces all mandatory data:

```text
|H_P|=|H_Q|=168,              |A|=168^2=28224;
uniform restriction-class cap=15;
six and only six 19-point exceptions
  (s,c)=(02,0),(03,0),(8c,0),(8d,0),(f6,0),(f7,0);
every distinct fourth slope cuts those exceptions to at most 12;
M2<=15*28224=423360<729^2=531441;
sqrt(423360)/729=0.892539371965495249...;
one-symbol nonlinear-transposition correlation=63/64.       (0.1)
```

No mathematical correction to the frozen primary or checker is required.

The exclusion is family-specific.  It covers the normalized two-syndrome
codes

```text
sum_x y_x=sigma_0,       sum_x s_x y_x=sigma_1       (0.2)
```

with six distinct slopes in the fixed AES field coordinates, uniform laws
on their affine cosets, and nonnegative mixtures measurable only through
the two syndromes.  In coding terminology, “the fixed-AES distinct-slope
`[6,4]` MDS family” must be read as the explicitly normalized parity-check
family (0.2) with the same list `L` in all six coordinates.  General column
multipliers can be normalized to (0.2) only by coordinatewise symbol
scalings, which move the six copies of `L` differently and are not covered
by this list calculation.

R-712 does **not** exclude nonlinear/quasigroup orthogonal arrays,
coordinatewise linear or nonlinear relabelings, the unrestricted R-701
primal/dual, or the honest all-odd payload `b` with forward `P` and adjoint
`Q` face equations.  The exact `63/64` example is a firewall proving why
the zero-or-coset-phase character quotient is not invariant under such
relabelings; it is not a value-one counterexample.

---

## 1. Frozen-source integrity

The audited manifest is

```text
mds_list_recovery_r712.sha256
```

and records

```text
06cbe8f98402a22c149d3d5aab99a14df6698b5101a823f5477b4e4e556233e4
    mds_list_recovery_r712.md
f3df6626474a1835ec3bf9304b17299d35a6a776785819f515e00ee5b2614576
    verify_r712_mds_list_recovery.py.                 (1.1)
```

The hostile checker verifies both hashes before doing its own arithmetic.
This audit does not modify either frozen source.

---

## 2. AES field, adjoint, and the normalized MDS code

Let

```text
F=GF(2)[T]/(T^8+T^4+T^3+T+1),                       (2.1)
```

so polynomial reduction uses `0x11b`.  The independent checker multiplies
raw binary polynomials and reduces them afterwards; it does not reuse the
primary's shift-and-reduce routine.  All `255` nonzero bytes have inverses,
and the standard product `0x57*0x83=0xc1` is recovered.

For the bit-dot pairing, `ad_c=M_c^T` is characterized by

```text
<ad_c xi,y>=<xi,cy>.                                  (2.2)
```

Direct basis evaluation verifies

```text
ad_(c+d)=ad_c+ad_d,
ad_c ad_d=ad_(cd),
ad_0=0,                   ad_1=I.                    (2.3)
```

The annihilator of the homogeneous code in (0.2) is therefore exactly

```text
C_s^perp={(a+ad_(s_x)b)_(x=0)^5:a,b in F_2^8}.       (2.4)
```

Inclusion follows from (2.2).  The map `(a,b)` in (2.4) is injective once
two slopes differ, while the two field checks in (0.2) have binary rank
`16`; hence equality follows by dimension.

For any deleted sites `i!=j`, the unknowns obey

```text
y_i+y_j=A,       s_i y_i+s_j y_j=B.                 (2.5)
```

Because `s_i+s_j!=0`, (2.5) has the unique solution

```text
y_i=(B+s_j A)/(s_i+s_j),       y_j=A+y_i.            (2.6)
```

Thus every four-coordinate projection of a uniform affine coset is
uniform and the coset has `256^4` atoms, hence density `256^2` relative to
the sixfold product law.  This confirms the exact `[6,4]` MDS assertion for
the family (0.2).

### 2.1 Slope normalization

For two chosen distinct slopes, put

```text
delta=s_0+s_1,
t_x=(s_x+s_0)/delta,
a'=a+ad_(s_0)b,
b'=ad_delta b.                                       (2.7)
```

Then `t_0=0`, `t_1=1`, distinct slopes remain distinct, and (2.3) gives

```text
a'+ad_(t_x)b'
=a+ad_(s_0)b+ad_(t_x delta)b
=a+ad_(s_x)b.                                        (2.8)
```

No address symbol is transformed in (2.7); only the two annihilator
parameters are reparametrized.  This is why the same fixed list `L` remains
valid after normalizing slopes.  It is also why a genuine coordinatewise
symbol scaling is outside the argument.

---

## 3. Independent `81`-point list calculation

The fixed address list is

```text
L={0,1,2,4,8,16,32,64,128}.                         (3.1)
```

For a class representative `rho`, the values

```text
u=zeta_0 in L,           v=zeta_1 in L               (3.2)
```

determine the normalized annihilator parameters

```text
a=u+rho_0,
b=u+v+rho_0+rho_1.                                  (3.3)
```

At a further normalized slope `s`, membership `zeta_x in L` is equivalent
to

```text
F_s(u,v)=u+ad_s(u+v) in c_x+L.                       (3.4)
```

Thus every restriction class injects into the `81` pairs in `L^2`.

The hostile checker evaluates (3.4) directly for every

```text
s in F\{0,1},       c in F,       (u,v) in L^2,      (3.5)
```

rather than using the primary's translate-increment loop.  The reproduced
distribution is

```text
max_c N_s(c)       number of slopes
       9                  66
      10                  66
      11                  30
      12                  50
      13                  12
      14                  18
      15                   6
      19                   6.                        (3.6)
```

The complete set of pairs attaining count `19` is

```text
(02,0),(03,0),(8c,0),(8d,0),(f6,0),(f7,0).          (3.7)
```

There are no counts `16,17,18`.

For each `19`-point set in (3.7), the independent checker tests every
fourth slope

```text
t notin {0,1,s}                                      (3.8)
```

and every translate `d`.  The largest intersection is exactly `12`; the
advertised witness `(s,t,d)=(02,04,0)` attains it.

Now take six distinct slopes.  After two are normalized, a third site
leaves at most `15` pairs unless it is one of (3.7).  In the exceptional
case any fourth site has a slope satisfying (3.8) and leaves at most `12`.
The final two sites can only reduce the class.  Therefore

```text
every restriction class in L^6 has size <=15.        (3.9)
```

This applies before imposing the smaller history set `A`.

---

## 4. History count and collision energy

At `r=3`, each edge of either perfect matching receives one of the six
ordered unequal label pairs.  Of the `6^3=216` assignments, exactly `48`
have every label occurring twice and are excluded by the frozen history
rule.  Hence

```text
|H_P|=|H_Q|=216-48=168.                              (4.1)
```

The coordinate map

```text
(theta_x,eta_x) -> 3 theta_x+eta_x in {0,...,8}      (4.2)
```

is injective, so all pairs of histories give distinct address words:

```text
|A|=168^2=28224.                                     (4.3)
```

Let the restriction-class sizes of these distinct characters be `n_q`.
By (3.9),

```text
sum_q n_q=28224,                 n_q<=15,
sum_q n_q^2<=15*28224=423360.                         (4.4)
```

On a fixed affine coset, characters from different classes are
orthogonal.  Characters in one class differ only by individual unit
phases, so the magnitude of their combined coefficient is at most `n_q`.
Parseval and Cauchy--Schwarz give

```text
E_coset V^2<=423360,
E_coset |V|<=sqrt(423360)=650.661202162846... .       (4.5)
```

The target comparison is

```text
729^2=531441,
531441-423360=108081,
sqrt(423360)/729
 =0.89253937196549524925941918678... <1.             (4.6)
```

If a normalized nonnegative density is measurable with respect to the two
syndromes, disintegration over their values is a probability mixture of
the uniform affine-coset laws.  Averaging (4.5) preserves the same bound.

This last statement does not cover a density which varies inside a
syndrome fibre.  “Mixture” means a nonnegative probability weighting of
the uniform conditional coset laws, exactly as in the primary.

---

## 5. The nonlinear transposition firewall

The history pair

```text
theta=(0,1,0,1,0,1),
eta  =(1,0,1,0,1,0)                                  (5.1)
```

is honest and produces the six nonzero local labels

```text
(01,04,01,04,01,04).                                (5.2)
```

Choose `b!=0`.  For six distinct slopes, the values `ad_(s_x)b` are
distinct, so one can choose `a` outside them.  Then

```text
d_x=a+ad_(s_x)b !=0                                  (5.3)
```

is an annihilator word.  Since `GL(8,2)` is transitive on nonzero vectors,
independent invertible binary-linear coordinate changes can send each
label in (5.2) to its prescribed `d_x`.  The corresponding six-site
history character is identically one on the transformed MDS code.

At one site, transpose two alphabet symbols on which that local sign has
opposite values, leaving the other `254` symbols fixed.  The orthogonal
array property is unchanged because this is a coordinate permutation.
The old and pulled-back signs agree on `254` symbols and disagree on two,
so under the uniform one-site marginal

```text
E(old sign)(new sign)
 =(254-2)/256=252/256=63/64.                          (5.4)
```

All other five factors still cancel the old sign.  Hence the transformed
six-site history character has exact expectation `63/64`.

Equation (5.4) proves that after coordinate relabeling a history character
need be neither orthogonal to the code nor a unit coset phase.  It blocks
reuse of the class quotient, but proves no aggregate lower bound for `V`:
the other `28223` terms are uncontrolled.  It is therefore a method
firewall, not a relaxed transport counterexample.

---

## 6. Exact exclusion and exact noncoverage

R-712 excludes the following candidate class:

```text
fixed AES multiplication and polynomial basis;
the common nine-symbol list L at all six sites;
six distinct normalized columns (1,s_x);
uniform laws on every affine two-syndrome coset;
all nonnegative densities depending only on the two syndromes;
the relaxed objective tested by E|V|/729.             (6.1)
```

For every object in (6.1), the objective is at most
`0.892539371966`, so it cannot be a value-one relaxed optimizer.

The audit confirms all of the primary's noncoverage statements.

### 6.1 Independent coordinate changes and other linear MDS codes

An arbitrary full-rank `2 by 6` MDS parity-check matrix has projective
columns.  Making their first coordinates equal to one generally requires
six separate nonzero column scalings.  Those scalings send the common list
`L` to six different lists.  The incidence table (3.6) is not invariant
under that operation.  Independent `GL(8,2)` basis changes are even
broader.  Neither family is covered without a new list-recovery theorem.

### 6.2 Nonlinear and quasigroup orthogonal arrays

Coordinatewise symbol permutations preserve the MDS/OA marginal property
but destroy additive annihilator cosets, as (5.4) demonstrates.  Nonlinear
MDS OAs, quasigroup transports, and adjacent-edge-only transports have no
licensed reduction to (2.4).  They remain open.

### 6.3 Unrestricted relaxed primal/dual

The proof bounds uniform cosets and syndrome mixtures.  It does not give a
pointwise deleted-edge cover of `|V|`, nor a dual certificate on the full
shape cube.  It neither solves the unrestricted R-701 relaxed LP nor
repairs R-705's affine conditional-energy dual wall.

### 6.4 Honest `b` and face equations

The affine coset supplies a positive maximally dense relaxed `a`-sector.
The formal relaxed choice `b=a sign(V)` need not lie in the all-odd payload
sector, the forward `P`-row face spaces, or the adjoint `Q`-column face
spaces, and it need not have the required lower-face coefficient links.
R-712 constructs neither an honest endpoint nor an honest counterexample.

These are logical boundaries, not merely unsearched parameter ranges.

---

## 7. Independent reproducibility

The companion checker is

```text
verify_audit_r712_mds_list_recovery.py
```

It independently:

* verifies the frozen R-712 hashes;
* implements AES multiplication by raw polynomial product and reduction;
* verifies the adjoint, normalization, and all deleted-pair MDS solves;
* computes every `N_s(c)` by direct membership rather than the primary's
  translate-increment loop;
* exhausts the six exceptional fourth-slope intersections;
* reconstructs `H_P,H_Q,A` and the collision arithmetic;
* checks the high-precision normalized constant; and
* rebuilds the nonzero annihilator and `63/64` symbol-transposition ledger.

All finite certificates use exact integer/rational arithmetic; decimal
output is used only to print the already certified ratio.
