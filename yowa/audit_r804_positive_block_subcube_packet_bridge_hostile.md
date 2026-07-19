# Independent hostile audit of R-804: positive block-subcube packet bridge

## 0. Verdict

R-804 passes independent hostile audit without a material repair.

The audited primary bundle is

```text
338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c  report
e6fe06e4f6f203a7b7293f320e1dea3932427dfdcc523918eed9f69d61585997  checker
1780f01ff9fc53203358dd45eaefaa39c5c2e1bfb67db8926427631b3c5ae650  manifest
```

The positive result is exact:

```text
random literal block subcube barycenter, averaged over the block law
 = the barycenter of the already compiled inherited packet.     (0.1)
```

It applies componentwise to a Hilbert-valued complete leaf and therefore
preserves the fixed mark, readers, response weights and collision catalogue.
The quantitative phase event has a uniform positive probability, and reverse
Fatou correctly supplies one coherent random block realization with good
prefixes at infinitely many depths.

The limitations are also correctly retained.

```text
arbitrary block pairs: literal original edges with one fixed defect;
complement block pairs: exact internal complement and R-794 append typing;
positive mark:           preserved on selected subcubes;
small current energy:    not proved;
good future spacer:      not forced to be a sparse complement generator.
                                                               (0.2)
```

The ternary `>4` dominance and the primitive-cube-root torsion calculation
are exact.  The latter shows norm at least `1/2` for arbitrary block pairs
and exactly `1/2` for complement pairs.  Jensen gives a lower, not upper,
bound on expected current subcube energy.

R-799 is used only at its licensed interface: after centered interchange it
kills the crossed source-tensor residual on every distinct induced packet
and then controls the Cesaro invariant for appending a future spacer.  R-804
does not identify this with the current phase-persistent subcube norm.

Independent audit status:

```text
PASS; POSITIVE MARK BRIDGE PROVED,
CURRENT-ENERGY / SPARSE-GOOD-CONTINUATION RELEASES REMAIN OPEN.  (0.3)
```

No universal multiple-mixing theorem and no graph-origin counterexample are
claimed.

---

## 1. Vector barycenter, probability, and coherent recurrence

### Exact vector disintegration

In one block, the hypothesis on `(a_i,b_i)` says that after an independent
fair selector `E_i`, the selected word `c_i(E_i)` is uniform on the whole
block cube.  Independence of the sampled pairs across disjoint blocks makes
the concatenated selected word uniform on `{0,1}^D`.  Hence, for every
finite-dimensional or Hilbert-valued leaf `F`, finite Fubini gives

```text
E_Z B_Z
 =E_(Z,epsilon)F(c_Z(epsilon))
 =2^(-D)sum_omega F(omega)=B_D.                    (1.1)
```

No convexity is used in (1.1), and no row or graph joining is averaged.  A
sampled `Z` selects an actual affine subcube of literal leaves; only the
external proof averages those subcube barycenters to obtain (1.1).

The complement law satisfies the required one-block uniformity because a
uniform word and its complement are both uniform.  The uniform law on all
ordered distinct word pairs also satisfies it: every word occurs equally
often in each endpoint slot.  Independence between the two endpoints of a
block is not required.

### Quantitative phase probability

Let

```text
X_Z=Re<m_0,B_Z>,       |X_Z|<=B,       E X_Z>=delta>0. (1.2)
```

For `p=P(X_Z>=delta/2)`, the good event contributes at most `pB` and its
complement contributes at most `(1-p)delta/2`.  Therefore

```text
delta<=pB+(1-p)delta/2,
p>=delta/(2B-delta)>0.                             (1.3)
```

The denominator is positive because `B>=delta`.  The use of `>=` in the
event means that a two-atom law with its lower atom exactly `delta/2` does
not literally attain the probability bound; sharpness is approached with
the lower atom tending to `delta/2` from below.  This affects only one
informal checker comment, not R-804's inequality or any report claim.

### Reverse Fatou

For one infinite product sampling of block pairs, all prefix events `E_m`
live on a common probability space and `0<=1_(E_m)<=1`.  Reverse Fatou for
this uniformly dominated sequence gives

```text
P(limsup_m E_m)
 =E limsup_m 1_(E_m)
 >=limsup_m E 1_(E_m)
 >=eta.                                             (1.4)
```

No independence of the events is needed.  Equation (1.4) says that at least
one sampled infinite block sequence is phase-good infinitely often.  It
does not say that all prefixes are good or that the same prefixes have small
physical norm.  R-804 states exactly this weaker conclusion.

---

## 2. Original-edge typing and necessity of complements

For a sampled block pair define

```text
q_i=sum_(j in B_i)a_(i,j)s_j,
g_i=sum_(j in B_i)(b_(i,j)-a_(i,j))s_j,
beta=sum_iq_i,                  G=sum_i g_i.        (2.1)
```

The affine start is `x_Z(epsilon)=beta+sum_i epsilon_i g_i`.  Direct
subtraction gives

```text
C_D-x_Z(epsilon)
 =Delta+x_Z(1-epsilon),

Delta=C_D-(2beta+G)
      =sum_(i,j)(1-a_(i,j)-b_(i,j))s_j.             (2.2)
```

Thus every arbitrary ordered-pair subcube still restricts literal inherited
edges.  The defect is fixed over all vertices and does not disturb the
barycenter identity.

The standard internal complement formula requires `Delta=0`.  Its
coefficients in the last sum of (2.2) lie in `{-1,0,1}`.  For a positive
superincreasing sequence, the largest nonzero coefficient cannot be
cancelled by all previous coordinates.  Hence

```text
Delta=0
 iff a_(i,j)+b_(i,j)=1 for every coordinate
 iff b_i=1-a_i in every block.                     (2.3)
```

This is necessity, not a convenient normalization.

The same check appears directly in the R-794 one-spacer recursion.  In one
block let

```text
T_i=sum_(j in B_i)s_j,
h_i=T_i-2q_i.                                      (2.4)
```

After removing the base `q_i`, the endpoint constant changes by `h_i` while
the start changes by `g_i`.  The one-parameter append identity needs
`h_i=g_i`, which is exactly the coordinatewise complement condition by
(2.2)--(2.3).  For arbitrary pairs these are two different macroparameters.

There is also no hidden mark invariance under rerooting.  Evaluating the
literal original subcube preserves the fixed marked test; translating by
the random base `-beta` to put it into standard packet coordinates can
change that test.  R-804 marks this implication false in its ledger.

---

## 3. Induced superincrease and the ternary `>4` estimate

For a nontrivial block let `r_i` be the largest coordinate where the two
words differ and orient the pair so that the coefficient of `s_(r_i)` in
`g_i` is `+1`.  Disjointness and superincrease give

```text
g_i>=s_(r_i)-sum_(j<r_i,j in B_i)s_j
   >sum_(h<i)|g_h|.                                (3.1)
```

After ordering by `r_i`, the induced generators are positive and
superincreasing.  Their subset sums are therefore distinct, exactly the
property used by the R-799 difference-count estimate.

For consecutive ternary blocks of common length `L>=2`, complement pairs
have every coefficient equal to `+1` or `-1`.  Orienting the top digit
positively yields, with `r_i=ell_i+L-1`,

```text
g_i>=3^(r_i)-sum_(j=ell_i)^(r_i-1)3^j
    =(3^(r_i)+3^(ell_i))/2.                        (3.2)
```

All earlier blocks lie below `ell_i`, so

```text
sum_(h<i)g_h<=(3^(ell_i)-1)/2.                     (3.3)
```

Since `L>=2`, the right side of (3.2) is at least `2*3^(ell_i)`, whereas
four times (3.3) is strictly less than `2*3^(ell_i)`.  Therefore

```text
g_i>4sum_(h<i)g_h.                                 (3.4)
```

The base and midpoint ledger is also exact.  Complementarity gives

```text
2q_i+g_i=T_i,
C_D=2beta+G,                                       (3.5)
```

and hence `M_D=beta+(G-epsilon)/2` with the same parity
`epsilon=C_D mod 2=G mod 2`.  Translating the addresses by `-beta` produces
the standard complement packet with generators `g_i`.  The strong bound
(3.4) makes both R-793 child shifts `g_d` and `g_d-2g_(d-1)` positive and
escaping.

Finally, `g_i=L mod 2`, because it is the sum of `L` odd signed powers of
three.  This confirms the midpoint parity statement for both even and odd
block lengths.

---

## 4. Primitive-cube-root torsion

Let `Wv=zeta v`, where `zeta` is a primitive cube root of unity.  The affine
Riesz mean is

```text
A_Z(W)v
 =W^beta product_i (I+W^(g_i))/2 v.                (4.1)
```

Every ternary coordinate `3^j` with `j>=1` is divisible by three.  In a
partition of the coordinates only the one block containing coordinate zero
can therefore have `g_i` nonzero modulo three.  For every other block the
factor in (4.1) has modulus one.  The exceptional factor, when nontrivial,
has modulus

```text
|(1+zeta)/2|=|(1+zeta^2)/2|=1/2.                  (4.2)
```

For arbitrary ordered block pairs the coordinate-zero bits may agree, in
which case the exceptional generator is also divisible by three and the
whole norm is `||v||`.  Otherwise it contributes the one factor `1/2`.
Thus

```text
||A_Z(W)v||>=||v||/2                               (4.3)
```

for arbitrary pairs.

For complement pairs the two coordinate-zero bits necessarily differ, so
exactly one generator is nonzero modulo three and

```text
||A_Z(W)v||=||v||/2.                               (4.4)
```

The full ternary-cube character stress has the same norm: the coordinate
zero factor has modulus `1/2`, while every later coordinate factor equals
one.  Hence a complement-block Riesz-good event below threshold `1/2` has
probability zero at every depth.  Also all but at most one of the characters
`zeta^(g_i)` equal one, so their ordinary generator average tends to one.

The parity comparison is consistent: an order-two eigenvector is killed by
odd block lengths and untouched by even block lengths, but changing parity
never removes the order-three obstruction.

This is an endpoint spectral implication firewall, not a graph-origin or
`P/Q` dynamical counterexample.

---

## 5. Jensen and the current-energy firewall

The vector identity (1.1) gives

```text
E_Z||b_Z||_2^2
 >=||E_Zb_Z||_2^2
 =||b_D||_2^2.                                     (5.1)
```

If the phase-fixed scalar has magnitude at least `delta`, Cauchy--Schwarz
further gives

```text
E_Z||b_Z||_2^2>=delta^2/||m_0||_2^2.               (5.2)
```

Thus positive disintegration cannot automatically make expected current
energy small.  It points in the opposite direction whenever the inherited
mark persists.

The expansion of the left side contains two selectors using the same
sampled pair in each block.  Under the complement law they coincide or are
complementary blockwise; under the independent endpoint law there remains a
half-diagonal/half-independent kernel.  These partial coincidence patterns
retain the complete top and are not reduced by proper-face productness.

Therefore an estimate

```text
||b_Z||_2^2=R_Z^fac+o(1)                           (5.3)
```

would be a new current-energy theorem, not an application of Jensen or the
block disintegration.

---

## 6. R-799 typing and packet chronology

For any induced subcube with distinct starts `X_Z`, R-799 applies after the
licensed centered interchange to

```text
R=V tensor V^(-1),
A_(X_Z)(R)=|X_Z|^(-1)sum_(x in X_Z)R^x.            (6.1)
```

The base `beta` contributes only a unitary factor.  A fixed difference has
at most `|X_Z|` representations in `X_Z-X_Z`, so the complete centered
source tensor tends uniformly to zero as the number of blocks grows.  This
proves

```text
licensed centered interchange + distinct induced starts
 -> R_Z^fac=o(1).                                   (6.2)
```

It does not prove (5.3).  The objects occur at different chronological
locations:

```text
b_Z:       current barycenter of the already selected subcube;
R_Z^fac:   crossed constant after the centered graph/Cesaro interchange;
E_Z^inv:   Cesaro invariant for appending a future spacer.      (6.3)
```

R-799 and R-803 conditionally identify the last two, not the first two.
Once the future-spacer invariant is small, nonnegative Cesaro selection
returns some ordinary large future spacer.  A density-one ordinary good set
can avoid an exponentially sparse set of complement-block generators, so
that selection does not force a phase-compatible block continuation.

The two remaining sufficient packet interfaces are consequently honest:

```text
G_block-subcube-current-energy-release:
    compare the current norm directly with the small residual;

G_complement-block-good-continuation:
    show that the sparse complement law meets the future good-spacer set
    while all literal graph data and the mark stay fixed.        (6.4)
```

Both are open, and both still need R-803 centered fusion unless a different
argument bypasses it.

---

## 7. Final independent ledger

```text
Hilbert-valued block disintegration E_Z B_Z=B_D;                 PASS

phase probability delta/(2B-delta);                             PASS

uniform prefix probability + reverse Fatou
 -> one coherent realization good infinitely often;            PASS

arbitrary pairs preserve literal opposite original edges;       PASS

arbitrary pairs give the standard one-spacer append recursion;   FALSE

superincrease + exact internal complement
 -> coordinatewise block complements are necessary;             PASS

consecutive ternary complement blocks, L>=2
 -> induced >4 dominance and midpoint ledger;                    PASS

arbitrary ternary block pairs on a zeta_3 eigenvector
 -> Riesz norm at least 1/2;                                    PASS

complement ternary block pairs on the same vector
 -> Riesz norm exactly 1/2;                                     PASS

positive block disintegration
 -> expected current energy tends to zero;                       FALSE / JENSEN

R-799 distinct-packet source tensor
 -> crossed residual after centered interchange tends to zero;  PASS

small crossed residual / future-spacer invariant
 -> current phase-persistent subcube norm is small;              OPEN

ordinary Cesaro-good future spacer
 -> sparse complement-block continuation is good;                OPEN

G_centered-four-row-cofinal-Fejer-fusion;                         OPEN R-803
G_block-subcube-current-energy-release;                           OPEN
G_complement-block-good-continuation;                             OPEN

universal multiple-mixing theorem;                               OPEN
dynamical graph-origin counterexample;                            NONE CLAIMED.
```

## Frozen primary bundle audited

```text
338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c  r804_positive_block_subcube_packet_bridge_attack.md
e6fe06e4f6f203a7b7293f320e1dea3932427dfdcc523918eed9f69d61585997  verify_r804_positive_block_subcube_packet_bridge_attack.py
1780f01ff9fc53203358dd45eaefaa39c5c2e1bfb67db8926427631b3c5ae650  positive_block_subcube_packet_bridge_r804.sha256
```
