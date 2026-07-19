# R-792: positive-density phase sectors do not produce a bad finite-unions subsystem

## 0. Verdict

The first density extraction is valid and quantitative.  Let

```text
z_d(F)=<m,Y_d(F)>,       F subset {0,...,d-2},
|z_d(F)|<=B,
```

where `Y_d(F)` is the fixed-mark leaf on the literal complementary ternary
cube.  If, along infinitely many depths,

```text
|2^(-(d-1)) sum_F z_d(F)|>=delta,                 (0.1)
```

then after a subsequence there is one fixed phase `omega` such that the
sector

```text
A_d={F:Re(conjugate(omega)z_d(F))>=delta/4}        (0.2)
```

has density at least `delta/(4B)` at every retained depth.

The proposed next arrow is false:

```text
positive density on complementary cubes
 -> bad finite-unions/IP subsystem.                (0.3) FALSE
```

There are two separate quantifier failures.

1. The sets `A_d` form a triangular family because the complementary
   endpoint `C_d-x_F` changes with `d`.  A diagonal subsequence does give a
   pointwise limiting coloring of `FIN`, but levelwise density need not
   survive in that limit, and the associated physical row map is still not
   additive.  The mass can drift completely away from every fixed finite
   set.
2. Even if one grants a coherent fixed coloring, positive cube density does
   not prescribe the Hindman color.  The odd-cardinality sets have density
   `1/2` in every cube and contain no finite-unions pattern even of length
   two: the disjoint union of two odd sets is even.

R-236 therefore points in the opposite direction.  If a licensed fixed
mixing correlation and a root-proper block sequence had every nonempty
finite sum in (0.2), its modulus bad set would contain a root-proper IP set,
contradicting the no-bad-IP theorem.  Hindman's theorem may homogenize the
ambient finite-sums hull, but R-236 forces the resulting homogeneous color
to be the **good** one.  Neither theorem promotes the positive-density
level color to an idempotent.

An exact complement-cube stress makes the failure sharp.  Its marked scalar
is a finite-dimensional unitary coefficient and hence WAP, its leaf Gram
kernel is PSD, and it has an actual positive centered-square realization.
The cube average is fixed and nonzero, while its positive phase sector is
exactly odd parity and has no bad two-block finite-unions pattern.  The
stress uses a period-two compact mode and `Q=I`; it is not mixing and is not
a pairwise-separated graph-origin top channel.  Thus it refutes the soft
density/WAP/PSD implication, not the Rokhlin conjecture.

The density/block-IP packet-replacement route is therefore closed at its
present hypotheses.  Reopening it would require an origin-sensitive theorem
placing the actual phase sector, possibly after **one fixed** physical
translate, in an off-diagonal idempotent, or a block stability law that
excludes parity/coset attenuation.  Such a theorem is essentially the
missing diagonal-to-iterated transfer, not a consequence of positive
density.

No proof or counterexample to universal multiple mixing is claimed.

---

## 1. Exact fixed-phase density extraction

Write

```text
a_d=2^(-(d-1))sum_F z_d(F).
```

For each retained depth choose `omega_d` on the unit circle with

```text
Re(conjugate(omega_d)a_d)=|a_d|>=delta.           (1.1)
```

Compactness of the circle gives a subsequence on which `omega_d->omega`.
Since `|a_d|<=B`, after deleting finitely many depths,

```text
Re(conjugate(omega)a_d)>=delta/2.                 (1.2)
```

Put `X_d(F)=Re(conjugate(omega)z_d(F))`, so
`-B<=X_d(F)<=B`.  If `p_d` is the density of (0.2), then

```text
delta/2
 <=E_F X_d(F)
 <=p_d B+(1-p_d)delta/4.
```

Consequently

```text
p_d>=(delta/4)/(B-delta/4)>=delta/(4B).           (1.3)
```

This is the complete gain from the persistent fixed mark.  It selects one
phase, one positive threshold and one uniform level density.  It supplies
no closure of `A_d` under disjoint unions.

The argument also shows why taking a phase separately at every leaf would
be illegal: only the phase of the level average is chosen, then compactness
freezes one phase for the whole retained subsequence.

---

## 2. The triangular coherence failure

Hindman's finite-unions theorem colors one fixed semigroup

```text
FIN={empty !=F subset N:F finite},
```

with ordered union of disjoint blocks.  In R-786, however, a fixed address
`F` at depth `d` is read at the row

```text
r_d(F)=(x_F,C_d-x_F),
x_F=sum_(j in F)3^j.                              (2.1)
```

The second coordinate changes whenever the depth changes.  Thus (0.2) is
first a coloring of the pairs `(d,F)`.  Compactness can stabilize its value
on every fixed `F`, but it preserves neither the positive level density nor
the physical endpoint attached to that `F`.
More exactly,

```text
r_d(F)=b_d+sigma(F),
b_d=(0,C_d),
sigma(F)=sum_(j in F)(3^j,-3^j).                  (2.2)
```

The direction map `sigma` takes disjoint union to coordinatewise addition,
but the physical row map does not:

```text
r_d(F)+r_d(G)=2b_d+sigma(F union G)
             !=r_d(F union G)                    (2.3)
```

for disjoint `F,G`.  Recentring exposes an additive finite-unions cube only
at the cost of the base `b_d`, and that base escapes with the depth.  R-236
can handle one fixed graph translate of an IP system; it does not give a
uniform finite theorem for a new translate at every level.

The elementary drifting family

```text
D_n={F subset {0,...,n-1}:n-1 in F}               (2.2)
```

has density exactly `1/2` for every `n`, while every fixed finite `F` lies
in `D_n` for at most one `n`.  Its pointwise limit on `FIN` is empty.  Also,
two members of one `D_n` cannot be disjoint, so no level contains even the
base of a two-block finite-unions pattern.

This is only a quantifier firewall, not the final dynamical stress.  It
shows that a diagonal subsequence which stabilizes every fixed address may
lose all the level density.  A density theorem at each finite depth can
produce large finite configurations whose bases and blocks drift; R-236 is
an infinitary, fixed-threshold theorem and has no qualitative finite bound
with which to compactify those drifting configurations.  Evaluating every
`F` at its own terminal depth does not help: (2.3) then destroys the
semigroup homomorphism needed by the idempotent calculation.

---

## 3. Coherence still does not prescribe a Hindman color

Grant the stronger hypothesis that one fixed set `A subset FIN` satisfies

```text
|A intersection P({0,...,n-1})|/2^n>=p>0          (3.1)
```

along infinitely many `n`.  Take

```text
A_odd={F:|F| is odd}.                              (3.2)
```

Its density is `1/2` at every positive dimension.  If `F<G` and both are
in `A_odd`, then

```text
|F union G|=|F|+|G| is even.                       (3.3)
```

Therefore `A_odd` contains no two-generator finite-unions set and hence no
IP set.

It does contain affine cubes of every finite dimension.  Choose an odd
base `F_0` and pairwise disjoint even blocks `E_1,...,E_k`; then

```text
F_0 union union_(i in I)E_i in A_odd              (3.4)
```

for every `I subset {1,...,k}`.  In fact parity permits an infinite affine
cube if infinitely many even blocks are chosen.  Thus this example refutes
only the claim that density prescribes the **unbased** Hindman color; it
must not be used to refute a theorem which separately supplies one fixed
translated IP set.

The actual complementary packet supplies no such fixed translate: its base
is `b_d` in (2.2).  General density information gives finite translated
patterns of growing rank, but arbitrarily high finite affine cubes with
moving bases do not give one root-proper bad IP family with fixed
correlation data.

Now suppose, conditionally, that a fixed scalar correlation `c` to which
R-236 applies has been spatialized on a root-proper row map

```text
sigma(F)=sum_(j in F)v_j.                            (3.5)
```

Color `F` bad when

```text
Re(conjugate(omega)c(sigma(F)))>=eta.              (3.6)
```

Every bad node has `|c(sigma(F))|>=eta`.  If Hindman selected a bad block
subsystem, the modulus level set would contain a root-proper IP set,
contradicting R-236.  Hence any homogeneous subsystem licensed by these
hypotheses is good.  The finite-unions theorem does not prescribe the color,
and positive density of the original generators or cube nodes does not
change that conclusion.

The same annihilation also excludes a bad IP set after one fixed physical
translate `b`: an idempotent off-diagonal limit first sends the graph
joining to product, and the fixed action `R_b` leaves product invariant.
What is missing from the literal cube is precisely the replacement of the
moving `b_d` by one such fixed licensed translate.

For the R-789 full-top square, even the reduction to one fixed correlation
of the form required by R-236 must retain all replica and graph-origin data.
R-792 does not assume that extra spatialization silently.  The conclusion
here is that, **even after granting it**, density does not return the bad
block subsystem.

---

## 4. WAP/PSD complement-cube centered-square stress

For `n>=1`, set

```text
C_n^+=sum_(j=0)^n3^j,
x_F=sum_(j in F)3^j,
r_n(F)=(x_F,C_n^+-x_F),       F subset {0,...,n-1}. (4.1)
```

Let `H` have orthonormal real vectors `s,t` and define the unitary
representation of `Z^2`

```text
pi(a,b)s=s,
pi(a,b)t=(-1)^a t.                                 (4.2)
```

Put

```text
y_0=(s-t)/2,
Y_n(F)=pi(r_n(F))y_0
      =(s-(-1)^|F|t)/2,
m=s+t.                                             (4.3)
```

Here we used `3^j=1 mod 2`.  Directly,

```text
<m,Y_n(F)>=(1-(-1)^|F|)/2
           =1_(|F| odd),                           (4.4)

2^(-n)sum_F Y_n(F)=s/2,
<m,2^(-n)sum_FY_n(F)>=1/2.                         (4.5)
```

Thus one fixed mark sees a persistent nonzero complementary-cube
barycenter, and its positive phase sector has density `1/2` but no bad
two-block finite-unions pattern.

The scalar in (4.4) is a finite-dimensional unitary cross coefficient, so
it is Fourier--Stieltjes and WAP.  It is not asserted to be a
positive-definite scalar.  The relevant leaf Gram kernel is PSD:

```text
K((n,F),(e,G))=<Y_n(F),Y_e(G)>.                    (4.6)
```

Indeed for arbitrary real coefficients `c_i`,

```text
sum_(i,j)c_i c_j K(i,j)
 =||(sum_i c_i) s/2-(sum_i c_i(-1)^|F_i|)t/2||^2
 >=0.                                              (4.7)
```

There is also an exact centered-square realization.  On the four-point
space with independent fair signs `(s,t)`, let the period-two Koopman
operator fix `s` and send `t` to `-t`.  For `0<epsilon<1`, define

```text
q_n(F)=sqrt(1+epsilon Y_n(F)).                     (4.8)
```

The square root is well defined because `|Y_n(F)|<=1`, and, with the
positive unital channel `Q=I`,

```text
S(q_n(F))
 =q_n(F)^2-E q_n(F)^2
 =epsilon Y_n(F).                                  (4.9)
```

All data are fixed and uniformly bounded; only the literal cube row varies.
This makes positivity, WAP, a PSD Gram law and the centered-square operation
simultaneously exact.

The endpoint arithmetic is not the defect.  Uniformly over `F`,

```text
C_n^+-2x_F>=(3^n+1)/2,                             (4.10)
```

and for every fixed `L`, the proportion of addresses with `x_F<=L` is
`O_L(2^(-n))`.  Hence a random bad-parity leaf is fully separated with
probability tending to one.

The origin caveat is decisive.  The action in (4.2) has a nonconstant
invariant vector `s` and a period-two eigenvector `t`; it is not mixing.
The channel is the diagonal `Q=I`, and (4.8) is effectively a one-slot
compact orbit, not the fixed full-top pairwise-separated graph compiler.
The invariant `s/2` is exactly the common component which actual mixing
would have to exclude through the still-missing graph-origin transfer.
Therefore (4.1)--(4.10) are not a dynamical counterexample.

---

## 5. Final quantifier ledger

```text
persistent bounded complementary-cube average
 -> one fixed phase sector of uniform positive density;        PROVED

levelwise positive density
 -> one coherent coloring of FIN;                              FALSE
                                      drifting half-cubes

coherent positive cube density
 -> bad two-block finite-unions pattern;                       FALSE
                                      odd-parity sector

density configurations
 -> arbitrarily large translated affine cubes;                 POSSIBLE

arbitrarily large finite affine cubes
 -> one bad root-proper IP set;                                NO ARROW

Hindman refinement of a licensed root-proper correlation hull
 -> homogeneous bad color;                                    FALSE
                                      R-236 forces good color

WAP marked coefficient + PSD leaf Gram + centered squares
 -> bad finite-unions subsystem;                               FALSE
                                      compact parity stress

actual cofinal graph-origin phase sector
 -> membership in an off-diagonal idempotent;                  OPEN.
```

The last line would be a new origin-sensitive diagonal-to-iterated theorem.
It is not supplied by density and cannot be replaced by choosing more
Hindman blocks.

## Frozen inputs

```text
ip_idempotent_badsets_r236.md
r786_cantor_barycenter_weak_escape_attack.md
r790_adaptive_superincreasing_riesz_diagonal_attack.md
```
