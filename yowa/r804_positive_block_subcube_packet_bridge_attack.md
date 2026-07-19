# R-804: positive block-subcube disintegration preserves the mark but not the physical contraction

## 0. Verdict

There is an exact positive packet bridge which was missing from R-793.
Partition the coordinates of one inherited binary packet into disjoint
blocks and, independently in every block, choose a random two-point
configuration whose fair endpoint is uniform on that block.  Restrict the
original leaf map to the resulting affine subcube.  Then

```text
E_(subcube) [subcube barycenter] = full inherited barycenter. (0.1)
```

This is a literal disintegration of the already compiled packet.  It does
not average graph rows, replace the payload, or alter the fixed mark,
`P/Q` readers, response weights, tails, offsets, and target order.  If the
full barycenter has a phase-fixed scalar at least `delta`, a subcube with
scalar at least `delta/2` occurs with a fixed positive probability.  Hence
phase-persistent affine subcubes exist at every reached finite depth.  A
nested random construction even has one realization which is persistent
at infinitely many depths.

The bridge does **not** yet close the theorem.  There are two distinct
subcube notions.

1. For arbitrary block pairs `(a_i,b_i)`, every selected start is still
   paired with its original endpoint `C_D-x`.  Formula (0.1) is exact, and
   the starts and endpoints are opposite affine packets with one fixed
   terminal defect.
2. To identify the original endpoint with the complementary vertex of the
   same affine subcube, and hence use the one-parameter R-793/R-794 append
   recursion, one needs `b_i=1-a_i` in every block.  For superincreasing
   coordinates this is not a convenient normalization but a necessary
   condition.

For complement pairs the induced generators are again superincreasing,
and consecutive ternary blocks of length at least two give the strong
`>4` separation required by R-793.  However their endpoint Riesz products
have a sharp torsion obstruction.  For a primitive cube-root eigenvector,
all generators except possibly the one block containing coordinate zero
are divisible by three.  Every such affine Riesz mean has norm at least
`1/2`, and a complement-block mean has norm exactly `1/2`.  Thus a
Riesz-good event below that threshold has probability zero; ordinary
Cesaro density cannot force an intersection with these sparse candidates.

R-799 avoids this torsion **after** the licensed centered interchange:
the source tensor `V tensor V^(-1)` is mixing and its average is small for
every distinct induced subcube.  But R-799 controls the post-interchange
crossed residual and the Cesaro invariant for a **next** spacer.  It does
not identify that residual with the current physical norm of the random
subcube.  Indeed (0.1) and Jensen give the opposite universal bound

```text
E_Z ||b_Z||_2^2 >= ||E_Z b_Z||_2^2=||b_full||_2^2. (0.2)
```

The remaining packet gate is therefore precise: prove a block-law
current-energy release, or prove that the sparse complement-block
candidate law meets the R-799/R-803 good next-spacer set while retaining
the positive mark.  Neither follows from the frozen Cesaro statement.
R-803's centered four-row cofinal fusion also remains open.  No universal
multiple-mixing theorem and no graph-origin counterexample is obtained.

---

## 1. Exact positive disintegration

Fix one inherited packet depth `D`, with original positive
superincreasing coordinates

```text
s_0,...,s_(D-1),             C_D=sum_(j<D)s_j,     (1.1)
```

and let `F(omega)` be the actual compiled Hilbert-valued leaf at
`omega in {0,1}^D`.  The value `F(omega)` is allowed to contain, in a
finite direct sum, every fixed polarization, reader, response weight,
tail, collision color, and marked component.  Thus the argument below is
an identity for the complete leaf, not only for an unweighted toy packet.

Partition `{0,...,D-1}` into nonempty disjoint blocks
`B_1,...,B_m`.  In block `B_i` choose an ordered pair of binary words
`(a_i,b_i)` from a law satisfying

```text
if E_i is a fair bit independent of the pair, then
c_i(E_i)=a_i for E_i=0 and b_i for E_i=1
is uniform on {0,1}^(B_i).                          (1.2)
```

Choose the block pairs independently.  Two useful laws are:

```text
a_i uniform,                 b_i=1-a_i;             (1.3)

a_i,b_i independent uniform block words.           (1.4)
```

The first law is complement-closed; the second is not.  Equality of the
two words in (1.4) can be excluded by a symmetric reweighting if a genuine
two-point block is required.  Only (1.2), not independence of the two
endpoints inside one block, is used in the barycenter identity.

For a sampled collection `Z=((a_i,b_i))_i`, concatenate the selected block
words and write

```text
c_Z(epsilon)|_(B_i)=c_i(epsilon_i),
B_Z=2^(-m)sum_(epsilon in {0,1}^m)F(c_Z(epsilon)). (1.5)
```

By (1.2), a random pair followed by a fair selector produces a uniform
word in each block.  Independence across blocks therefore gives

```text
E_Z B_Z
 =E_(Z,epsilon)F(c_Z(epsilon))
 =2^(-D)sum_(omega in {0,1}^D)F(omega)=B_D.        (1.6)
```

This also works with a scalar leaf already containing signed response
coefficients.  Positivity refers to the law on subcubes; it does not
discard the signs already licensed inside `F`.

### Proposition 1.1 (quantitative phase persistence)

Fix a unit complex phase and a marked functional, and put

```text
X_Z=Re <m_0,B_Z>,       |X_Z|<=B,
Re <m_0,B_D>>=delta>0.                              (1.7)
```

Then

```text
P(X_Z>=delta/2)>=delta/(2B-delta)>0.                (1.8)
```

Indeed, if the probability on the left is `p`, then

```text
delta<=E X_Z<=pB+(1-p)delta/2.                     (1.9)
```

This proves (1.8).  A phase varying along depths may first be confined to
one fixed sector and a subsequence, exactly as in the frozen marked-scalar
extraction.

---

## 2. Finite, nonnested, and coherent persistence

For a contradiction which only needs arbitrarily large finite packets,
(1.8) is already enough: at every persistent inherited depth choose one
phase-good subcube.  These choices need not be nested.

If a single coherent realization is required, fix an infinite block
partition and sample all block pairs once from the product law.  Let `E_m`
be the phase-good event at the end of the first `m` blocks.  If the inherited
full barycenters obey the same lower bound along those depths, (1.8) gives

```text
P(E_m)>=eta:=delta/(2B-delta).                     (2.1)
```

No independence between the events is needed.  Reverse Fatou for bounded
indicators gives

```text
P(limsup_m E_m)>=limsup_m P(E_m)>=eta.             (2.2)
```

Thus one sampled endpoint sequence has phase-good prefixes at infinitely
many depths.  This is recurrence along one random block construction, not
the stronger assertion that every prefix is good.

The conclusion is deliberately only about the mark.  It does not yet say
that the same prefixes have small physical barycenter norm.

---

## 3. Affine starts, original endpoints, and the complement condition

For a fixed sampled subcube define

```text
q_i=sum_(j in B_i)a_(i,j)s_j,
g_i=sum_(j in B_i)(b_(i,j)-a_(i,j))s_j,
beta=sum_i q_i,                  G=sum_i g_i.       (3.1)
```

Its start address is

```text
x_Z(epsilon)=beta+sum_i epsilon_i g_i.             (3.2)
```

If the leaf is evaluated with its inherited original endpoint, then

```text
C_D-x_Z(epsilon)
 =(C_D-beta)-sum_i epsilon_i g_i
 =Delta+x_Z(1-epsilon),                            (3.3)

Delta=C_D-(2beta+G)
      =sum_i sum_(j in B_i)(1-a_(i,j)-b_(i,j))s_j. (3.4)
```

Consequently arbitrary pairs preserve a perfectly typed opposite affine
start/end packet with a fixed terminal defect `Delta`.  There is no
`epsilon`-dependent defect, and the original midpoint remains the fixed
number `C_D/2`.  This is all that (1.6) requires.

The standard internal complement identity is stronger:

```text
C_D-x_Z(epsilon)=x_Z(1-epsilon) for every epsilon. (3.5)
```

It is equivalent to `Delta=0`.  Under the superincrease assumption,
coefficients in (3.4) belong to `{-1,0,1}`, and the highest nonzero
coefficient cannot be cancelled by all earlier ones.  Hence

```text
Delta=0 iff a_(i,j)+b_(i,j)=1 for every i,j,
        iff b_i=1-a_i blockwise.                  (3.6)
```

The same necessity appears one block at a time in R-794.  In a new block
put

```text
T_i=sum_(j in B_i)s_j,      h_i=T_i-2q_i.          (3.7)
```

After removing the fixed base translation `q_i`, the total endpoint
constant changes by `h_i`, while the start digit changes by `g_i`.  The
one-parameter append formula requires `h_i=g_i`.  By (3.4)--(3.6), this is
equivalent to the complement condition.  For arbitrary pairs, `g_i` and
`h_i` are two different macroparameters.  A fixed terminal offset is
harmless for evaluating a finished original leaf, but it does not license
the R-793/R-794 recursive Cesaro selection.

This separates the two typings requested by the packet bridge:

```text
literal restriction to original edges:       arbitrary pairs allowed;
internal complement recursion / one spacer:  complement pairs necessary.
                                                               (3.8)
```

---

## 4. Induced separation, base, midpoint, and recursion

Assume each block pair is distinct.  Let `r_i` be the highest coordinate
on which `a_i` and `b_i` differ.  Swap the two words, if necessary, so the
coefficient of `s_(r_i)` in `g_i` is `+1`, and order the blocks by increasing
`r_i`.  Disjointness and superincrease give

```text
g_i>=s_(r_i)-sum_(j<r_i,j in B_i)s_j
   >sum_(h<i)|g_h|.                                (4.1)
```

Thus the positive induced generators are superincreasing, all `2^m`
affine subset sums in (3.2) are distinct, and `beta` is a fixed base for
the whole finite subcube.  The base may change with the sampled subcube or
with depth; it never depends on the vertex `epsilon`.

There is a useful strong ternary specialization.  Take `s_j=3^j` and
consecutive blocks

```text
B_i={ell_i,...,ell_i+L-1},             L>=2,       (4.2)
```

use complement pairs, and orient the top block digit positively.  With
`r_i=ell_i+L-1`,

```text
g_i=sum_(j in B_i)(1-2a_(i,j))3^j,
g_i>=(3^(r_i)+3^(ell_i))/2,                        (4.3)

sum_(h<i)g_h<=(3^(ell_i)-1)/2,
g_i>4sum_(h<i)g_h.                                 (4.4)
```

For complement pairs,

```text
2q_i+g_i=T_i,
C_D=2beta+G,                                       (4.5)
```

so translation by `-beta` produces the standard complement packet with
digits `(g_i)`.  If

```text
epsilon=C_D mod 2=G mod 2,
M_D=(C_D-epsilon)/2,                               (4.6)
```

then

```text
M_D=beta+(G-epsilon)/2.                            (4.7)
```

This is exactly the inherited midpoint reroot after the fixed base is
removed.  Applying R-793 to the induced digits gives child payload shifts

```text
g_d,                    g_d-2g_(d-1),              (4.8)
```

both positive and escaping by (4.4).

Removing `beta` here is an algebraic covariance operation, not a claim that
the marked test is translation invariant.  The physical subcube selected
in Sections 1--2 stays at its original base and is paired with the original
fixed mark.  Recentring it replaces that test by the corresponding
`V`-translate.  Norm estimates such as R-799 are insensitive to the common
unitary base, but a marked-scalar argument must either remain unrecentred or
carry this translated mark explicitly.  The random base is fixed within
one finite subcube; no frozen result makes it uniform across sampled
subcubes.

Parity is also exact.  Every coefficient `1-2a_(i,j)` and every `3^j` is
odd, hence

```text
g_i=L mod 2.                                       (4.9)
```

Therefore even block length makes every induced generator even; odd block
length makes every generator odd.  Equations (4.5)--(4.7) show that the
midpoint parity remains correct in either case.

---

## 5. Why direct expected current-energy decay is not available

Let `Y(omega)` denote the actual physical leaf and

```text
b_Z=2^(-m)sum_epsilon Y(c_Z(epsilon)),
b_D=2^(-D)sum_omega Y(omega).                      (5.1)
```

The vector version of (1.6) gives `E_Z b_Z=b_D`.  Convexity therefore
gives the exact firewall (0.2).  If the mark satisfies
`|<m_0,b_D>>=delta`, then

```text
E_Z||b_Z||_2^2>=delta^2/||m_0||_2^2.               (5.2)
```

Thus a proposed proof that `E_Z||b_Z||^2->0` is not a routine consequence
of the positive disintegration; together with persistence it would already
be the final contradiction.

Expanding the left side also shows why no hidden independence is present:

```text
E_Z||b_Z||^2
 =E_(Z,epsilon,epsilon')
   <Y(c_Z(epsilon)),Y(c_Z(epsilon'))>.             (5.3)
```

For the complement law, in each block the two words in (5.3) are equal
when `epsilon_i=epsilon'_i` and complementary when they differ.  Hence
(5.3) is a block noise-stability Gram average, not an independent-pair
average.  Partial block coincidences retain complete full-top information.
Even the independent endpoint law (1.4) produces a half-diagonal,
half-independent kernel in each block because the two vertices use the
same sampled pair.  No frozen proper-face identity controls all of these
partial coincidences.

R-799 concerns a different quantity.  After the centered same-row
interchange, it identifies the complete crossed constant as

```text
R_Z^fac=||S_Z-E S_Z||_2^2,                         (5.4)
```

and R-794 identifies that residual, up to the centered error, with the
Cesaro invariant of the family obtained by appending a **future** spacer.
Neither report states

```text
||b_Z||_2^2=R_Z^fac+o(1).                          (5.5)
```

Equation (5.5) is exactly the unproved current-energy release.  Replacing
the next-spacer invariant by the current norm would reverse the packet
chronology.

---

## 6. Sharp ternary torsion and parity obstruction

Let `zeta` be a primitive cube root of unity and suppose an endpoint
unitary has an eigenvector `v` with `Wv=zeta v`.  For any affine subcube,

```text
A_Z(W)v
 :=2^(-m)sum_epsilon W^(beta+sum_i epsilon_i g_i)v
 =W^beta product_i (I+W^g_i)/2 v.                 (6.1)
```

In a partition of ternary coordinates, every block except possibly the
one containing coordinate zero has

```text
3 divides g_i.                                    (6.2)
```

This holds for arbitrary ordered pairs, not only complements.  At most one
factor in (6.1) is therefore nontrivial on `v`.  Since

```text
|(1+zeta)/2|=|(1+zeta^2)/2|=1/2,                  (6.3)
```

one obtains

```text
||A_Z(W)v||>=||v||/2.                              (6.4)
```

For complement pairs the block containing coordinate zero always has
`g_i=+/-1 mod 3`, so equality holds in (6.4).  Consequently the probability
of a Riesz-good event with threshold strictly below `1/2` is zero for every
depth.  The corresponding generator character average obeys

```text
1/m sum_i zeta^g_i ->1,                            (6.5)
```

because all but at most one summand equal one.

The parity stress is weaker but useful for checking types.  If `Wv=-v`,
then even block length makes every factor in (6.1) equal one, while odd
block length makes every factor zero.  Choosing odd blocks removes the
order-two obstruction, but (6.2)--(6.4) survive for every block length.

There is also a complete finite scalar stress.  Put

```text
F(omega)=zeta^(sum_(j<D)omega_j3^j)v.              (6.6)
```

The full ternary-cube barycenter has norm `||v||/2`: coordinate zero gives
the factor in (6.3), and every later coordinate gives one.  Every
complement block-subcube barycenter has the same norm.  This is a spectral
implication firewall, not a graph-origin or `P/Q` counterexample.

Ordinary Cesaro selection does not bypass the firewall.  Later block
generators lie in increasingly divisible, exponentially sparse sets.  A
set of integers of Cesaro density one may omit every such candidate set.
Thus `E_d^inv=o(1)` only says that most ordinary candidate spacers are
good; it does not say that a complement-block generator is good.

---

## 7. What source-tensor mixing does salvage

R-799 contains a genuinely stronger post-interchange estimate.  For

```text
R=V tensor V^(-1),
A_X(R)=|X|^(-1)sum_(x in X)R^x,                   (7.1)
```

source mixing gives, for every centered fixed tensor `xi`, every `L`, and
every set `X` of `N` distinct integers,

```text
||A_X(R)xi||_2^2
 <=omega_xi(L)+(2L+1)||xi||_2^2/N.                (7.2)
```

Every induced packet satisfying (4.1) has `N=2^m` distinct starts.  Its
base `beta` only contributes the unitary factor `R^beta`.  Therefore the
complete R-799 crossed residual is deterministically small on every such
subcube, with no endpoint torsion and no probabilistic good event.

This result preserves the fixed finite polarized source tensor and hence
the already fixed reader/weight catalogue at the R-799 interface.  It is
not an estimate before conditional expectations or before the unbounded
physical diagonal.  In particular, the implications are

```text
licensed centered interchange + distinct selected starts
 -> R_Z^fac=o(1);                                   PROVED R-799

R_Z^fac=o(1)
 -> Cesaro invariant for a future spacer is o(1);  CONDITIONAL R-803

future-spacer Cesaro invariant is o(1)
 -> some ordinary adaptive continuation is good;  PROVED R-799

the same fixed selected subcube
 -> ||b_Z||_2=o(1);                                NOT PROVED. (7.3)
```

Thus source tensor mixing avoids the `zeta` obstruction only after the
very operation whose chronology cannot yet be pulled back to the current
phase-persistent subcube.

Two sufficient new interfaces are now isolated.

### `G_block-subcube-current-energy-release`

For the same literal selected original-edge subcube and complete fixed
catalogue, prove uniformly along a cofinal sequence that

```text
||b_Z||_2^2=R_Z^fac+o(1),                          (7.4)
```

or any nonnegative upper bound tending to zero.  Together with (1.8), this
would immediately contradict the persistent mark.  The frozen R-799
identity is instead for the next-spacer Cesaro invariant.

### `G_complement-block-good-continuation`

After freezing a phase-good prefix, prove that the conditional probability
that a new complement block generator belongs to the physical good-spacer
set tends to one, with all graph rows, readers, weights, and the mark kept
literal.  Then (1.8) and a union bound would give one subcube with both
properties.  Ordinary Cesaro density and endpoint Riesz contraction do not
prove this gate because of Section 6.

Either route would repair the R-793 persistence chronology.  Both still
need the centered cofinal graph-limit/Cesaro fusion isolated in R-803, or a
different argument which bypasses it.

---

## 8. Final ledger

```text
fair random endpoint in every disjoint block
 -> expected selected-subcube barycenter equals full barycenter; PROVED

persistent phase-fixed full scalar
 -> positive-probability phase-good finite subcube;              PROVED

uniform positive probability along coherent block prefixes
 -> one realization good infinitely often;                      PROVED

subcube restriction
 -> preserves literal leaves, P/Q readers, weights and tails;    PROVED

arbitrary ordered block pairs
 -> opposite affine original-edge packet with fixed defect;      PROVED

arbitrary ordered block pairs
 -> internal complement / R-794 one-spacer recursion;            FALSE

internal complement under superincrease
 -> b_i=1-a_i coordinatewise;                                   PROVED NECESSARY

oriented disjoint blocks of a superincreasing packet
 -> induced generators are superincreasing and subset sums distinct; PROVED

consecutive ternary complement blocks of length L>=2
 -> induced generators satisfy >4 dominance;                    PROVED

complement block base and midpoint
 -> C_D=2beta+G and exact R-793 recursion after translation;      PROVED

translation by the random base
 -> leaves the original fixed marked test unchanged;              FALSE

expected current subcube norm squared
 -> tends to zero;                                               FALSE / JENSEN

endpoint Riesz contraction on ternary block generators
 -> probability of goodness tends to one;                        FALSE
                                      primitive cube-root firewall

post-interchange source tensor on every distinct subcube
 -> crossed residual tends to zero;                              PROVED R-799

crossed residual of current subcube
 -> current physical barycenter norm tends to zero;              OPEN

ordinary next-spacer Cesaro goodness
 -> intersects sparse complement-block candidates;               OPEN / FALSE GENERICALLY

G_centered-four-row-cofinal-Fejer-fusion;                         OPEN R-803
G_block-subcube-current-energy-release;                           OPEN
G_complement-block-good-continuation;                             OPEN

global theorem;                                                   OPEN.
```

## Frozen inputs

```text
r784_recursive_antidiagonal_depth_attack.md
r786_cantor_barycenter_weak_escape_attack.md
r788_strict_cofinal_two_leaf_product_gate.md
r790_adaptive_superincreasing_riesz_diagonal_attack.md
r793_packet_replacement_bridge_audit.md
r799_crossed_partition_gram_variance_attack.md
r803_centered_four_row_cesaro_interchange_attack.md
```
