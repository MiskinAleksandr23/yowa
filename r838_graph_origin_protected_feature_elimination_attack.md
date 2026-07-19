# R-838: the three-reroot Schmidt cycle has identity diagonal and a strict crossed core

## 0. Verdict

**NEW EXACT THREE-REROOT CYCLE / UNIFORM EXTERIOR GAP / EXACT COMPLETE-GRAM
FIREWALL / GRAPH-ORIGIN RELEASE OPEN.**

Retain the zero-entropy attained finite-rank branch of R-823/R-830/R-835:
`T` is invertible and mixing,

```text
|a_j|, |b_j|, |a_j-b_j| ->infinity,                       (0.1)

||v(T^(a_j)x,T^(b_j)x)-f(x)||_2 ->0,                      (0.2)
```

where `f` is nonzero and centered and `v` is a bounded centered top tensor
of minimal Schmidt rank `R>=2`.  Choose a bounded Schmidt presentation

```text
v(y,z)=sum_(r=1)^R sigma_r conjugate(phi_r(y)) psi_r(z),

<phi_r,phi_s>=<psi_r,psi_s>=delta_(r,s),
sigma_r>0.                                               (0.3)
```

All coefficient functions are centered.  Put

```text
s=||f||_2^2=||v||_2^2=sum_r sigma_r^2,
theta_r=sigma_r^2/s,       Theta=diag(theta_1,...,theta_R). (0.4)
```

Thus every `theta_r` is positive and `sum_r theta_r=1`.

The two non-origin reroots have canonical finite coefficient-packet
operators.  With `d_j=b_j-a_j`, define

```text
Z_j=M_(U^(-b_j)f) U^(-d_j),
Y_j=M_(U^(-a_j)conjugate(f)) U^(d_j).                    (0.5)
```

They satisfy the exact one-transformation identities

```text
Y_j=Z_j^*,
Y_jZ_j=M_(U^(-a_j)|f|^2),
Z_jY_j=M_(U^(-b_j)|f|^2).                               (0.6)
```

The attained graph decoder and pair-product marginals give, for every
Schmidt coordinate,

```text
Z_j phi_r -> sigma_r psi_r       weakly,
Y_j psi_r -> sigma_r phi_r       weakly.                 (0.7)
```

Meanwhile ordinary twofold mixing gives the same-row compressed Grams

```text
s^(-1) P_(E_phi) Z_j^*Z_j |_E_phi -> I_R,
s^(-1) P_(E_psi) Y_j^*Y_j |_E_psi -> I_R                 (0.8)
```

in finite-dimensional operator norm.  Here
`E_phi=span{phi_r}` and `E_psi=span{psi_r}`.

For the nested crossed order, (0.7) instead gives

```text
s^(-1) P_(E_phi) Z_j^*Z_k |_E_phi ->Theta,
                         first k->infinity, then j->infinity. (0.9)
```

One can choose a diagonal `k=k(j)` for which (0.9) holds and all six
pairwise differences among the four literal times

```text
{-b_j, a_j-b_j, -b_(k(j)), a_(k(j))-b_(k(j))}           (0.10)
```

escape.  Thus (0.9) is a genuine all-separated same-one-`T` four-time
correlation, not a collision artifact.

The matrix `Theta` is the exact normalized reroot cycle.  Its eigenvalues
are the squared normalized Schmidt coefficients.  Hence

```text
Tr Theta=1,                     ||Theta||<1 for R>=2,       (0.11)
```

whereas the same-row limit has trace `R`.  This is a canonical scalar
defect of size `R-1`, obtained without choosing an arbitrary noisy feature
direction.

Exterior powers do not close the defect.  They quantify it:

```text
same-row:  wedge^q I_R,
crossed:   wedge^q Theta,

Tr(wedge^q Theta)=e_q(theta_1,...,theta_R)
 <=binom(R,q)R^(-q),                                    (0.12)

det Theta=product_r theta_r<=R^(-R).                     (0.13)
```

In particular the full exterior line has same-row Gram limit `1` and
crossed Gram limit at most `R^(-R)`.  But it is a **strict** one-dimensional
channel: the full exterior half-map has gain

```text
product_r sqrt(theta_r)<=R^(-R/2)<1.                    (0.14)
```

It is therefore not the attained rank-one phase branch excluded by R-823.
Renormalizing (0.14) to one inserts a noncontractive inverse and has no
conditional-expectation or unweighted graph realization.

There is an exact complete-Gram firewall.  For every positive contraction
`0<Theta<I`, there are arbitrarily many isometric packet embeddings `J_j`
such that

```text
J_j^*J_j=I,                 J_j^*J_k=Theta  (j!=k),       (0.15)
```

and hence every exterior identity in (0.12)--(0.13) holds.  Tensoring this
construction with an arbitrary weakly mixing unitary process preserves the
whole time-window Gram and polarization ledger.  The R-823 balanced
rank-two perfect-secret law realizes the channel core exactly with

```text
Theta=(1/2)I_2.                                         (0.16)
```

It also realizes all complete decoder process laws.  These firewalls are
not scalar-power graph clusters of their Bernoulli marginal.  Formulae
(0.5)--(0.10), by contrast, are literal one-`T` identities under the
standing graph hypothesis.  What is missing is precisely the implication
which releases their all-separated crossed Gram to the product carrier.

The sharpened residual is

### `G_graph-origin-Schmidt-cycle-release`

For a zero-entropy mixing literal scalar-power graph decoder satisfying
(0.1)--(0.3), prove that the all-separated packet Gram in (0.9) cannot
retain the nonzero trace-one core `Theta`; equivalently force one of its
fixed Schmidt-coordinate correlations to have the product-base limit zero,
or force the coefficient orbit into a fixed matrix autotopy/precompact or
R-487 compact/PID sector.

Such a release would contradict (0.9) immediately.  R-838 does not prove
it, exclude the fully lacunary decoder, prove multiple mixing, or construct
a graph-origin counterexample.  Its gain is that three reroots and every
exterior minor have now been reduced to one explicit probability vector
`(theta_r)` and one exact diagonal-versus-crossed discontinuity.

---

## 1. Bounded Schmidt normalization

Minimality of the finite tensor gives linearly independent finite left and
right slice spaces.  Apply singular-value decomposition to the associated
finite-rank Hilbert--Schmidt operator.  This gives (0.3), with positive
Schmidt coefficients and orthonormal coefficient families.  The new
coefficient functions remain bounded because they are finite linear
combinations of the original bounded coefficient functions.  Top
centering keeps every `phi_r,psi_r` centered.

The `(y,z)` marginal of the limiting joining is `mu^2`, and the attained
identity is

```text
f(x)=v(y,z)                              lambda-a.s.       (1.1)
```

Therefore

```text
||f||_2^2=||v||_(L2(mu^2))^2=sum_r sigma_r^2=s.          (1.2)
```

Minimality is used a second time here: every `sigma_r` is strictly
positive.  Consequently `(theta_r)` in (0.4) is a probability vector with
full support.  For `R>=2`, every `theta_r<1`, although no dimension-only
upper bound below one exists for `max_r theta_r`.

The complete section-law privacy from R-830 gives the familiar constant
second moments

```text
int |v(y,z)|^2 dmu(z)=s              for a.e. y,
int |v(y,z)|^2 dmu(y)=s              for a.e. z.          (1.3)
```

In Schmidt coordinates these are ellipsoid identities involving the
pointwise vectors `(sigma_r phi_r)` and `(psi_r)`.  They are not needed to
type the packet adjoint below, but they identify its total norm and make
the reverse loss exact.

---

## 2. The two reverse conditional readers

Let `K_z` be conditional expectation from `(x,y)` onto `z` in `lambda` and
`K_y` the analogous map from `(x,z)` onto `y`.  Pairwise independence and
(1.1) give, for each `r`,

```text
K_z(f(x)phi_r(y))
 =int v(y,z)phi_r(y)dmu(y)
 =sigma_r psi_r(z),                                      (2.1)

K_y(conjugate(f(x))psi_r(z))
 =int conjugate(v(y,z))psi_r(z)dmu(z)
 =sigma_r phi_r(y).                                      (2.2)
```

No reverse **deterministic** decoder is claimed.  Equations (2.1)--(2.2)
are vector-valued conditional readers with strict loss.

Multiplication by `f` is a scaled isometry on either independent pair:

```text
||f(x)u(y)||_2^2=s||u||_2^2,
||conjugate(f(x))h(z)||_2^2=s||h||_2^2.                  (2.3)
```

Thus the normalized half-cycle

```text
T_z:E_phi->E_psi,
T_z phi_r=sigma_r/sqrt(s) psi_r                          (2.4)
```

is a contraction with adjoint

```text
T_y=T_z^*,
T_y psi_r=sigma_r/sqrt(s) phi_r.                         (2.5)
```

Its singular values are `sqrt(theta_r)`.  The normalized full reroot cycle
is

```text
T_yT_z=Theta on E_phi,
T_zT_y=Theta on E_psi.                                   (2.6)
```

This supplies a clean rank dichotomy.

```text
R=1:  Theta=1; the reverse cycle is norm one and the phase/compact route
      of R-823 becomes available.

R>=2: every reverse singular value is strictly below one, their squares
      sum to one, and the cycle is strict in every direction.             (2.7)
```

The R-823 statement that finite rank need not give a reverse reader is
therefore quantitatively exact: minimal rank at least two forces the
canonical finite reverse readers to be strict, not absent.

Diagonal invariance applies (2.1)--(2.2) at every ordinary time.  Hence the
whole coefficient orbit processes have the corresponding shifted reverse
identities.  This does not make `E_phi` or `E_psi` Koopman invariant; the
time-window spans can grow indefinitely.

---

## 3. Literal graph packets and conjugation ledger

Set `d_j=b_j-a_j`.  Acting on bounded functions, define `Z_j,Y_j` by
(0.5).  For `u in E_phi` and `h in E_psi`,

```text
(Z_ju)(r)=f(T^(-b_j)r)u(T^(-d_j)r),
(Y_jh)(r)=conjugate(f(T^(-a_j)r))h(T^(d_j)r).            (3.1)
```

These are exactly the old-`z` and old-`y` rerooted coefficient packets.
The adjoint calculation is literal:

```text
Z_j^*
 =(M_(U^(-b_j)f)U^(-d_j))^*
 =U^(d_j)M_(U^(-b_j)conjugate(f))
 =M_(U^(-a_j)conjugate(f))U^(d_j)
 =Y_j.                                                    (3.2)
```

Here `d_j-b_j=-a_j`.  Multiplying in the two orders gives (0.6).  No weak
limit, graph restriction, or complex-conjugation convention is hidden in
this step.

To prove the first half of (0.7), test against a bounded `w` and change
variables `r=T^(b_j)x`:

```text
<w,Z_jphi_r>
 =int conjugate(w(T^(b_j)x)) f(x)phi_r(T^(a_j)x)dmu(x).
                                                               (3.3)
```

Graph convergence sends this to the corresponding `lambda` moment, and
(2.1) gives `sigma_r<w,psi_r>`.  Density extends the weak convergence to
all `w in L2`.  Equivalently, one may substitute the translated strong
decoder error directly as in (3.6): every centered coefficient remainder
then vanishes against `w` by ordinary twofold mixing, while the error term
is `o(1)` by bounded multiplication.  This second derivation avoids any
implicit extension of graph convergence beyond fixed bounded tests.  The
proof for `Y_j` is the old-`y` reroot and (2.2).

On the fixed finite coefficient spaces, (0.6) and ordinary mixing give

```text
<u,s^(-1)Z_j^*Z_jv>
 =s^(-1)int conjugate(u)v U^(-a_j)|f|^2 dmu
 -><u,v>.                                                (3.4)
```

All functions here are bounded and fixed.  There are finitely many matrix
entries, so convergence is in matrix/operator norm.  The `Y_j` statement
uses `|b_j|->infinity` identically.  This is the legal finite-dimensional
compression in (0.8).  It does **not** say that

```text
s^(-1)M_(U^(-a_j)|f|^2) ->I                              (3.5)
```

strongly on all of `L2`; (3.5) is generally false unless `|f|` is constant.

There is also an explicit fixed-kernel form of the escaping part.  The
translated decoder relation gives, for each `r`,

```text
Z_jphi_r
 =sigma_r psi_r
   +sum_t sigma_t U^(-d_j)(phi_r conjugate(phi_t)-delta_(r,t))psi_t
   +o_(L2)(1).                                           (3.6)
```

The middle term is the graph pullback of one fixed bounded top kernel.  It
is weakly invisible to the fixed coefficient space but retains exactly the
missing same-row norm.  This is the concrete moving defect represented by
the abstract firewall in Section 6.

---

## 4. Same row, crossed rows, and all six escaping differences

Use the orthonormal bases in (0.3) and define the `R by R` compressed cross
Gram

```text
C_(j,k)(r,t)=s^(-1)<Z_jphi_r,Z_kphi_t>.                  (4.1)
```

Equation (3.4) says

```text
C_(j,j)->I_R.                                            (4.2)
```

For fixed `j`, first send `k` late in (0.7), then send `j` late.  This gives

```text
lim_j lim_k C_(j,k)(r,t)
 =s^(-1)<sigma_rpsi_r,sigma_tpsi_t>
 =theta_r delta_(r,t).                                   (4.3)
```

Thus the crossed limit is exactly `Theta`.

This iterated limit has a literal all-separated diagonal realization.
The four times occurring in one entry of (4.1) are

```text
t_1=-b_j,       t_2=-d_j,
t_3=-b_k,       t_4=-d_k.                                (4.4)
```

Within each row, `|t_1-t_2|=|a_j|` and
`|t_3-t_4|=|a_k|`.  For fixed `j`, as `k->infinity`, both `b_k` and `d_k`
escape every fixed integer, so all four cross differences can be made as
large as desired.  Diagonalize over the finitely many Gram entries and the
six pairwise differences.  This yields `k(j)>j` with

```text
min_(r!=t)|t_r-t_t|->infinity,
C_(j,k(j))->Theta.                                       (4.5)
```

The cross entry is a four-time correlation.  Ordinary mixing controls two
fixed blocks separated by one shift; it does not force (4.5) to vanish.
Asserting its product limit is precisely a fourfold/same-sequence release,
not an application of the assumed twofold mixing.

There are now three distinct carriers:

```text
same row:            C_(j,j)->I_R;

nested graph rows:   C_(j,k(j))->Theta,  Tr Theta=1;

independent product packets with every coefficient centered:
                     cross Gram ->0.                     (4.6)
```

The protected scalar decoder accounts for the nonzero crossed core, while
the other `R-1` units of trace escape into the moving defect (3.6).  This is
the three-reroot refinement of the one protected `R^2` feature direction
in R-835.

---

## 5. Exterior powers and the exact release criterion

Apply the Hilbert exterior functor to the finite packet embeddings
`s^(-1/2)Z_j|E_phi`.  Functoriality gives

```text
(wedge^q Z_j)^*(wedge^q Z_k)
 =wedge^q(Z_j^*Z_k)                                     (5.1)
```

after restriction to `wedge^qE_phi`, with the corresponding power of `s`
in the normalization.  Continuity in finite dimension and (4.2)--(4.3)
give the two limits in (0.12).

The eigenvalues of `wedge^qTheta` are the products
`theta_(i_1)...theta_(i_q)`.  Their sum is the elementary symmetric
polynomial `e_q(theta)`.  Maclaurin's inequality, using `sum theta_r=1`,
gives

```text
e_q(theta)<=binom(R,q)R^(-q).                            (5.2)
```

For `q=R`, this is the arithmetic--geometric-mean estimate (0.13).
All inequalities are strict relative to the same-row trace when `R>=2`.

This does not turn the problem into the excluded rank-one branch.  The full
exterior **half-channel** has norm

```text
||wedge^R T_z||=product_r sqrt(theta_r)<1.               (5.3)
```

The one-dimensional exterior line is therefore a strict noisy response,
not a deterministic phase.  Dividing by (5.3) is the same noncontractive
polar normalization rejected in R-825.

There is also a typing distinction between two notions of determinant.
The determinant in (5.1) is an exterior Gram of `R` vectors in a Hilbert
space; it is representable using independent Cartesian copies in the
usual Gram-determinant formula.  A pointwise wedge of the single vector
`(Z_jphi_r(r))_r` is zero above degree one and is not the same object.
Identifying these two constructions would either insert independent roots
or restrict them to a singular common diagonal.

A sufficient release lemma is now very small:

### Lemma 5.1 (conditional closure)

If the literal graph hypotheses imply that the all-separated selector in
(4.5) has the product-packet limit on the scalar trace

```text
sum_r <Z_jphi_r,Z_(k(j))phi_r> ->0,                      (5.4)
```

then no attained finite-rank decoder exists.

Indeed, (4.3)--(4.5) make the normalized left side tend to
`Tr Theta=1`.  The contradiction needs only the fixed finite Schmidt
catalogue; arbitrary moving tests or a uniform estimate over all bounded
functions are unnecessary.  What remains unproved is exactly (5.4).

The determinant alternative is stronger quantitatively but not easier
analytically: its graph limit is the positive number `det Theta`, which can
be arbitrarily small as the minimal Schmidt presentation becomes ill
conditioned.  The trace-one certificate is the best uniform scalar mark.

---

## 6. Exact Gram and process firewalls

The diagonal/crossed table is compatible with Gram positivity for every
number of rows.  Let `0<Theta<I_R` and take

```text
K=C^R direct-sum direct-sum_(j>=1) C^R.                  (6.1)
```

Define isometries `J_j:C^R->K` by

```text
J_ju=Theta^(1/2)u
      direct-sum [the j-th copy of (I-Theta)^(1/2)u].     (6.2)
```

Then exactly

```text
J_j^*J_j=I,
J_j^*J_k=Theta                         for j!=k.          (6.3)
```

Equivalently, for a finite list `(u_j)`, the block-Gram quadratic form is

```text
sum_j <u_j,(I-Theta)u_j>
 +<sum_j u_j,Theta sum_j u_j> >=0.                        (6.4)
```

Thus arbitrarily many rows, every polarization, all principal Gram minors,
and all exterior powers coexist with the strict crossed core.  The common
component `Theta^(1/2)u` is the conditional/root information; the mutually
orthogonal components are the moving graph defects.

For a complete-process version, tensor every space in (6.1)--(6.3) with a
Hilbert space carrying any weakly mixing unitary `V`, and let `V` act
identically on the common and every defect copy.  The `J_j` then intertwine
the time action and (6.3) holds simultaneously on every finite time window.
Choosing a bilateral shift gives a mixing unitary model with no finite
dimensional Koopman recurrence.  The row label is still an independent
multiplicity label, not a scalar power of that unitary.  This last
distinction is exactly the graph-origin gate.  This tensor construction is
a complete **Gram/polarization** firewall only; it does not purport to
realize all higher process laws.  The finite balanced law below is the
separate complete-process-law firewall.

The R-823 balanced rank-two law makes the channel numbers concrete.  With

```text
G_0=(1,0), G_1=(0,1), G_2=(-1,0), G_3=(0,-1),
H_0=(1,-1), H_1=(1,1), H_2=(-1,1), H_3=(-1,-1),          (6.5)
```

one has `C_G=(1/2)I_2`, `C_H=I_2`, `s=1`.  Conditional on the third role,

```text
R_z G_r=(1/2)H_r,
R_y H_r=G_r,                                             (6.6)
```

so the normalized cycle on `E_G` is

```text
R_yR_z=(1/2)I_2=Theta.                                   (6.7)
```

Both reverse half-maps have singular values `1/sqrt(2)` and the full
exterior half-gain is `1/2`.  The iid time lift satisfies complete process
privacy and every shifted version of (2.1)--(2.2).  It has positive entropy
and is not a separated graph cluster of its Bernoulli marginal.

The abstract dilation and the balanced law do not construct a
same-one-`T` graph-origin counterexample.  They prove that finite Gram
positivity, all process moments, three reroot conditional readers, and
exterior minors cannot by themselves perform the release in Lemma 5.1.

---

## 7. Routes tested and stopped

### 7.1 Three reroots

The old-`x` decoder is norm one.  The old-`y` and old-`z` coefficient
readers are the adjoint strict half-maps (2.4)--(2.5).  Their same-index
finite operators compose as (0.6), but their crossed weak limits compose
as `Theta`.  Replacing the former by the latter is precisely the illegal
synchronized/iterated exchange.  The third reroot exposes the cycle; it
does not make weak-operator multiplication jointly continuous.

### 7.2 Minimal rank

Minimality makes every `theta_r` positive, hence makes every exterior
minor nonzero.  It supplies no lower bound on `min theta_r`, no recurrence
of `E_phi` or `E_psi`, and no fixed `GL_R` action.  The finite coefficient
orbit can remain a mixing zero-entropy process on a compact alphabet.

### 7.3 Trace and determinant

Trace gives the uniform cross certificate `1`; determinant gives the
uniform same-versus-cross upper separation (0.13) but can be arbitrarily
small on the crossed side.  The exact dilation (6.2) realizes both for
infinitely many rows.  Positivity cannot upgrade either scalar into a
product-base identity.

### 7.4 Exterior rank one

The full exterior space is one-dimensional, but its physical gain is
strict as in (5.3).  Treating it as an attained phase forgets the factor
`product sqrt(theta_r)`.  Restoring unit gain requires a forbidden inverse.

### 7.5 Complete process laws

All time translates of (2.1)--(2.2) are legal.  They protect the same
coefficient process under shifted copies of the strict channel.  They do
not make the finite time-zero spaces Koopman invariant, and common-root
replication can amplify them only by leaving the pair-product face class,
as in R-825.  The process-tensored dilation shows that time polarization
alone leaves the diagonal/crossed gap intact.

---

## 8. Final ledger

```text
bounded orthonormal Schmidt presentation;                     PROVED

canonical reverse conditional readers
f phi_r ->sigma_r psi_r and conjugate(f)psi_r->sigma_rphi_r; PROVED

literal reroot operators Y_j=Z_j^*;                           PROVED

same-index products are multiplication by shifted |f|^2;     PROVED

finite coefficient same-row Gram ->I_R;                       PROVED

nested/all-six-separated crossed Gram ->Theta;                 PROVED

Theta has positive spectrum, trace one and norm <1 for R>=2;  PROVED

exterior trace/determinant bounds (0.12)--(0.14);              PROVED

full exterior line is an attained rank-one decoder;            FALSE

Gram positivity or all exterior minors force release;          FALSE
                                                   exact dilation firewall

complete process polarization forces release;                  FALSE
                                            process Hilbert firewall

balanced rank-two law realizes Theta=(1/2)I_2;                 PROVED

balanced/process firewall has scalar-power graph origin;        FALSE

all-separated Schmidt trace has product-base limit zero;        OPEN

fixed GL_R autotopy / packet precompactness / compact descent;   OPEN

fully lacunary attained finite-rank decoder;                     OPEN

multiple mixing theorem;                                        OPEN

graph-origin counterexample;                                    NONE.
```

R-838 therefore replaces the vague hope that “three reroots or a wedge
should identify the coefficient packets” by an exact finite-dimensional
cycle.  The same row is the identity, the crossed graph core is the
Schmidt probability matrix `Theta`, and the product core is zero.  The only
unresolved arrow is the one-transformation release from the second carrier
to the third.

---

## 9. Frozen provenance

```text
2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237  r823_attained_graph_decoder_reroot_attack.md
0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75  r830_finite_rank_section_law_rigidity_attack.md
729b24819f5192e608b0e846956b88109d3894b7319e61447af9163126060c7d  r835_finite_rank_moving_graph_identifiability_attack.md
d33bcd81072772a653fd5827af5bc3b2da395b3cab1f00aeab08d746cc663da6  verify_r835_finite_rank_moving_graph_identifiability_attack.py
d08c7df7582b560ef0caf2231c70a3ccbf4e42b6d01de16b7370bb7754d81e88  finite_rank_moving_graph_identifiability_r835.sha256
```
