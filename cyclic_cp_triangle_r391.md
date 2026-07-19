# R-391 — The cyclic CP defect triangle, computable Gram edges, and the odd-cycle gap

## 0. Outcome

Let `f,g,h` be fixed real bounded centered functions and suppose, after a
subsequence,

```text
c_m=int f U^(a_m)g U^(b_m)h dmu ->c!=0,
|a_m|,|b_m|,|a_m-b_m|->infinity.                       (0.1)
```

The correctly oriented three sandwiched operators are

```text
F_m=U^(-a_m)M_fU^(b_m),
G_m=U^(a_m-b_m)M_gU^(-a_m),
H_m=U^(b_m)M_hU^(a_m-b_m).                             (0.2)
```

They obey

```text
<g,F_mh>=<h,G_mf>=<f,H_mg>=c_m.                        (0.3)
```

After one simultaneous WOT extraction write their limits as `F,G,H`.
R-387 applies separately to each, but one finite-stage row gives
substantially more joint information.

### The fixed CP edge triangle

For every `k in Z`, the following three `2 by 2` operator matrices are the
values at `U^k` of fixed completely positive maps:

```text
Psi_(f,g)(U^k)=
 [ c_f(k)U^k, |U^k g><U^(-k)f| ;
   |U^k f><U^(-k)g|, c_g(k)U^k ],                      (0.4)

Psi_(g,h)(U^k),             Psi_(h,f)(U^k)             (0.5)
```

with the evident cyclic substitutions and
`c_f(k)=<f,U^kf>`.  More precisely,

```text
Psi_(f,g)(B)
 -[ FBF*, FBG ; G*BF*, G*BG ]                          (0.6)
```

is completely positive, and cyclically.  This is a joint constraint, not
three unrelated scalar spectral overlaps.

All three edge channels have a common ambient Stinespring representation

```text
pi(U)=U tensor U.                                      (0.7)
```

The `(f,g)` edge uses the two embeddings

```text
R_f xi=xi tensor f,          L_g eta=g tensor eta;      (0.8)
```

the other edges use `(R_g,L_h)` and `(R_h,L_f)`.  Thus every role appears
once as a right embedding and once as a left embedding.  In this natural
diagonal-tensor realization the three obvious role columns cannot be
identified consistently around the odd cycle: six labelled left/right
occurrences are used.  This is not a claim that an arbitrary abstract
Stinespring realization must have six minimal columns.

At `k=0`, the saturated edge kernels give the exact finite-stage and limit
identities

```text
F_m* g=G_m f,       G_m* h=H_m g,       H_m* f=F_m h,
F* g=G f,           G* h=H g,           H* f=F h.      (0.9)
```

Consequently the three fixed response vectors

```text
r_f=Hg=G*h,
r_g=Fh=H*f,
r_h=Gf=F*g                                            (0.10)
```

satisfy

```text
<f,r_f>=<g,r_g>=<h,r_h>=c.                             (0.11)
```

Each response has the same convolution domination from its two displayed
representations; commutativity of convolution makes the two bounds
identical rather than transverse.  The triangle therefore gives three
cyclic overlap conditions, not a common spectral band.

### Cyclic words retained without multiplying WOT limits

The exact finite words are

```text
F_mG_mH_m=M_(z_(g,m)),
G_mH_mF_m=M_(z_(h,m)),
H_mF_mG_m=M_(z_(f,m)),                                 (0.12)
```

where

```text
z_(f,m)=f U^(a_m)g U^(b_m)h,
z_(g,m)=g U^(-a_m)f U^(b_m-a_m)h,
z_(h,m)=h U^(a_m-b_m)g U^(-b_m)f.                     (0.13)
```

These products are **not** replaced by `FGH,GHF,HFG`.  Instead put each
word into a fixed positive Gram block before taking the limit.  If
`z_(i,m)->z_i` weak-star, then

```text
[ ||f||_2^2 M_(g^2), M_(z_g) ; M_(z_g)^*, ||h||_2^2 I ]>=0,
                                                                  (0.14)
```

and cyclically.  Moreover

```text
z_f=f r_f,           z_g=g r_g,           z_h=h r_h,   (0.15)
```

and all three have integral `c`.  Thus the same-index top word survives as
a response multiplier in the moment kernel; it is not converted into a
product of the three WOT operators.

### Exact failure of the hoped-for rigidity

The computable triangle does not exclude the R-387 rank-one stress.  The
stationary iid noisy-parity joining of three Bernoulli shifts gives, for
the time-zero signs and `|rho|<=1`,

```text
F=G=H=rho P,             P=|e_0><e_0|,
r_f=rho f, r_g=rho g, r_h=rho h,
z_f=z_g=z_h=rho 1.                                    (0.16)
```

Here the sign cyclic subspace is the bilateral regular representation.
The triple passes the separate two-sided CP constraints, all three joint
edge channels, the vector triangle (0.9), root transience, and the cyclic
Gram blocks (0.14).  It has a non-Dirac response for `0<|rho|<1`.  It is a
proper-product invariant joining, not a separated off-diagonal cluster of
one Bernoulli automorphism.

The full six-column finite-stage CP kernel has the three computable
principal edges above, but crucial remaining chords are not determined by
twofold mixing.  For example

```text
G_mF_m
 =M_[(U^(a_m-b_m)g)(U^(-a_m-b_m)f)]U^(-a_m),          (0.17)
```

whose matrix coefficients involve the additional affine forms
`a_m+b_m` and `2a_m-b_m`.  These may collide on rows such as `b_m=2a_m` or
escape on superlacunary rows, where evaluating the chord requires an
uncontrolled four-point limit.  Filling the unknown chords with the
canonical tensor Gram completion is not justified: the actual finite-stage
kernel can have a different completion.

Thus the strongest joint CP triangle is rigorous but insufficient.  The
next missing statement would have to classify the **completion** selected
by the common-power multiplication words, or show that its cyclic response
corner cannot be nonzero.  Computing either the first physical cutoff or
the first unknown chord already asks for the original threefold or a
higher-order correlation.  No order descent is obtained.

---

## 1. Correct orientations and exact finite-stage algebra

For readability write `a=a_m`, `b=b_m` temporarily.  In multiplication--
shift normal form, (0.2) becomes

```text
F_m=M_(U^(-a)f)U^(b-a),
G_m=M_(U^(a-b)g)U^(-b),
H_m=M_(U^b h)U^a.                                     (1.1)
```

Equation (0.3) follows directly.  For example,

```text
<g,F_mh>
 =<U^a g,M_fU^b h>
 =int f U^a g U^b h dmu.                              (1.2)
```

Rerooting the integral by `-a` and `-b` proves the other two equalities.
No positivity of `a,b`, and no ordering of the three times, is used.

### 1.1 Pair words with exact cancellation

The three cyclic pair products simplify to

```text
F_mG_m=M_[(U^(-a)f)g]U^(-a),
G_mH_m=M_[(U^(a-b)g)h]U^(a-b),
H_mF_m=M_[(U^b h)f]U^b.                               (1.3)
```

For fixed test vectors `p,q`, ordinary mixing gives

```text
F_mG_m ->|g><f|,
G_mH_m ->|h><g|,
H_mF_m ->|f><h|                         in WOT.         (1.4)
```

For instance,

```text
<p,F_mG_mq>
 =int overline(p)g U^(-a)(fq)dmu
 -><p,g><f,q>.                                        (1.5)
```

The same cancellation survives insertion of one fixed spectral power.

### Lemma 1.1 (all cyclic spectral edge limits)

For every fixed `k in Z`,

```text
F_mU^kG_m ->|U^k g><U^(-k)f|,
G_mU^kH_m ->|U^k h><U^(-k)g|,
H_mU^kF_m ->|U^k f><U^(-k)h|             in WOT.       (1.6)
```

#### Proof

Using (1.1),

```text
F_mU^kG_m
 =M_[(U^(-a)f)(U^k g)]U^(k-a).                        (1.7)
```

Therefore

```text
<p,F_mU^kG_mq>
 =int overline(p)U^k g U^(-a)(f U^kq)dmu
 -><p,U^k g><U^(-k)f,q>.                              (1.8)
```

The other two formulas are cyclic copies, using respectively
`|a-b|->infinity` and `|b|->infinity`.  QED.

### 1.2 Exact vector triangle

Direct multiplication, before any limit, gives

```text
F_m*g
 =U^(-b)f U^(a-b)g
 =G_mf,                                                (1.9)

G_m*h
 =U^a g U^b h
 =H_mg,                                                (1.10)

H_m*f
 =U^(-a)f U^(b-a)h
 =F_mh.                                                (1.11)
```

WOT convergence passes each equality to (0.9).  In contrast, WOT
convergence does not pass any product such as `F_mG_m` to `FG`; (1.4)
records the correct same-index limit.

### 1.3 Complete pair and three-letter word table

The multiplication rule

```text
(M_A U^p)(M_B U^q)=M_[A U^p(B)]U^(p+q)               (1.12)
```

gives all six ordered pair words:

```text
FG=M_[(U^(-a)f)g]U^(-a),
GF=M_[(U^(a-b)g)(U^(-a-b)f)]U^(-a),

GH=M_[(U^(a-b)g)h]U^(a-b),
HG=M_[(U^b h)(U^(2a-b)g)]U^(a-b),

HF=M_[(U^b h)f]U^b,
FH=M_[(U^(-a)f)(U^(2b-a)h)]U^b.                     (1.13)
```

The first word in each pair is the mixing-computable cyclic edge (1.3).
The reverse word contains new affine forms.  Since the total shift of
`F,G,H` is zero, every ordered three-letter word using each letter once is
a multiplication operator.  The cyclic words are those in (0.12).  The
three anticyclic words are

```text
FHG=M_[(U^(-a)f)(U^a g)(U^(2b-a)h)],
GFH=M_[(U^(a-b)g)(U^(-a-b)f)(U^(b-a)h)],
HGF=M_[(U^b h)(U^(2a-b)g)(U^(-b)f)].                (1.14)
```

Their integrals are all the single doubled-row correlation

```text
d_m=int f U^(2a_m)g U^(2b_m)h dmu.                  (1.15)
```

Indeed the three multipliers in (1.14) are rerootings of the integrand in
(1.15).  The tuple `(0,2a_m,2b_m)` remains pairwise separated, but
twofold mixing does not determine `d_m`.  Testing the multiplication
operators in (1.14) against an arbitrary multiplier introduces a fourth
site, so their WOT limits are likewise unavailable.  Thus the complete
length-three table exposes a second, doubled copy of the same top-order
problem rather than an additional computable compatibility.

---

## 2. The three joint CP edge channels

For the first edge define

```text
Psi_(f,g),m(B)=
 [ F_mBF_m*, F_mBG_m ;
   G_m*BF_m*, G_m*BG_m ].                              (2.1)
```

It is completely positive from `B(H)` to `M_2(B(H))`, since it has the
column form

```text
[F_m;G_m*] B [F_m*,G_m].                              (2.2)
```

Restrict to `C*(U)`.  R-387's diagonal calculation and Lemma 1.1 give the
point-WOT limit (0.4).  Positivity at every matrix amplification shows that
`Psi_(f,g)` is completely positive.  Define `Psi_(g,h)` and `Psi_(h,f)`
cyclically.

### Theorem 2.1 (joint residual CP compatibility)

Let `F_m->F`, `G_m->G`, `H_m->H` simultaneously in WOT.  Then (0.6) and
its two cyclic analogues are completely positive maps on `C*(U)`.

#### Proof

For the first edge put

```text
R_(F,m)=F_m-F,             R_(G,m)=G_m-G.              (2.3)
```

The column

```text
[R_(F,m);R_(G,m)*]                                        (2.4)
```

defines a completely positive map as in (2.2).  Expanding its four
entries, every term with exactly one residual converges WOT to zero.  Its
point-WOT limit is precisely (0.6).  The argument works in every matrix
amplification.  The other edges are identical.  QED.

At `B=I`, the full edge kernel is

```text
Psi_(f,g)(I)=
 [ ||f||_2^2 I, |g><f| ;
   |f><g|, ||g||_2^2 I ].                              (2.5)
```

The vector `(g,-f)` lies in its kernel.  The finite column quadratic form
on this vector is

```text
||F_m*g-G_mf||_2^2,                                   (2.6)
```

which is already exactly zero by (1.9).  This explains both the saturation
and the first vector identity in (0.9); the other two edges are cyclic.

### 2.1 One common ambient Stinespring representation

On `H tensor_2 H`, put `pi(U)=U tensor U` and define, for each role vector
`r`,

```text
R_r xi=xi tensor r,              L_r xi=r tensor xi.   (2.7)
```

Then, with all adjoints displayed,

```text
R_f^*pi(U^k)R_f=c_f(k)U^k,
L_g^*pi(U^k)L_g=c_g(k)U^k,                            (2.8)

R_f^*pi(U^k)L_g=|U^k g><U^(-k)f|.                    (2.9)
```

Thus `(R_f,L_g)` dilates `Psi_(f,g)`.  Since a nontrivial mixing
automorphism is aperiodic, its Koopman operator has full unit-circle
spectrum (Rokhlin towers give approximate eigenvectors for every point of
the circle); hence `U -> U tensor U` does define a representation of
`C*(U)`.  Alternatively all displayed identities can first be read on
trigonometric polynomials and extended through the already constructed CP
map.

The next edges use `(R_g,L_h)` and `(R_h,L_f)`.  All six embeddings lie in
the same diagonal tensor representation.  The occurrences `L_r` and
`R_r` are distinct in this realization: the flip commutes with
`U tensor U` but changes which physical vector is the free input.  The
naive identification of the two occurrences of each role would require
the corresponding finite-stage operator to be simultaneously starred and
unstarred at adjacent edges.  This is the precise odd-cycle obstruction
for the canonical left/right construction.

There is a canonical positive completion of the partial six-column kernel,
namely the Gram matrix of

```text
R_f,L_f,R_g,L_g,R_h,L_h.                               (2.10)
```

But the actual full six-column kernel comes from

```text
F_m,F_m*,G_m,G_m*,H_m,H_m*.                            (2.11)
```

The three cyclic principal edges and all six diagonals are identified
uniformly; nothing permits replacing the crucial unknown chords by the
canonical tensor completion.

### 2.2 The largest common block obtained from the three orientations

Order the six finite-stage row operators as

```text
C_m=(F_m,G_m*,G_m,H_m*,H_m,F_m*)^t.                  (2.12)
```

For every `B in B(H)`,

```text
Theta_m(B)=C_m B C_m*                                (2.13)
```

is one `6 by 6` completely positive block.  Its principal coordinate
pairs `(1,2)`, `(3,4)`, and `(5,6)` are exactly
`Psi_(f,g),m`, `Psi_(g,h),m`, and `Psi_(h,f),m`.
After a diagonal extraction on the countable set of powers `U^k`, followed
by uniform extension, `Theta_m` has a point-WOT CP cluster map `Theta` on
`C*(U)`.  Its six diagonal entries are the corresponding maps
`c_r(k)U^k`; its three displayed principal edges are (0.4)--(0.5).

The canonical tensor completion replaces the adjoint columns of (2.12) by

```text
(R_f,L_g,R_g,L_h,R_h,L_f).                            (2.14)
```

It has exactly the same diagonal entries and the same three principal
edges.  It need not equal `Theta`: equality would additionally prescribe
all the chords between distinct principal pairs.  In particular the
entry in `Theta_m(I)` joining the row `G_m` to the row `F_m*` is
`G_mF_m`, the unknown chord calculated in Section 5.

---

## 3. Fixed response vectors and what the spectral triangle says

Define the responses by (0.10).  At finite stage they are weak limits of

```text
r_(f,m)=H_mg=G_m*h=U^a g U^b h,
r_(g,m)=F_mh=H_m*f=U^(-a)f U^(b-a)h,
r_(h,m)=G_mf=F_m*g=U^(a-b)g U^(-b)f.                  (3.1)
```

Their pairings give (0.11).  Applying R-387's Stinespring domination to
both representations of each response gives

```text
sigma_(r_f)<=sigma_h*sigma_g,
sigma_(r_g)<=sigma_f*sigma_h,
sigma_(r_h)<=sigma_g*sigma_f.                          (3.2)
```

The two derivations for each line have the same right side.  Thus the
triangle does not intersect two different wave cones at one response.
Nonzero (0.11) yields the cyclic overlap requirements

```text
sigma_f not perpendicular sigma_g*sigma_h,
sigma_g not perpendicular sigma_h*sigma_f,
sigma_h not perpendicular sigma_f*sigma_g.             (3.3)
```

These are necessary and give valid special singularity criteria, but do
not force an absolutely continuous component or a common spectral band.

Even if a common Hilbert spectral band were obtained, the projection onto
it need not be positive, unital, closed under multiplication, or closed
under absolute values.  Hence it need not equal `L2` of a measurable
factor.  The contractions in Section 2 are Hilbert intertwiners, not
Markov/factor maps.  No spatial conditional expectation is produced.

---

## 4. Cyclic three-letter words encoded before the limit

Multiplying (1.1) in the cyclic order proves (0.12)--(0.13).  For example,

```text
F_mG_mH_m
 =M_[(U^(-a)f)g U^(b-a)h].                            (4.1)
```

The three functions `z_(i,m)` are uniformly bounded.  Extract weak-star
limits `z_i in L-infinity`.  Since `int z_(i,m)dmu=c_m`,

```text
int z_f dmu=int z_g dmu=int z_h dmu=c.                 (4.2)
```

Also, multiplication by a fixed bounded function is weakly continuous on
`L2`, so (3.1) gives (0.15).

### Proposition 4.1 (positive cyclic word blocks)

The following three block matrices are positive:

```text
K_g=
 [ ||f||_2^2 M_(g^2), M_(z_g) ;
   M_(z_g)^*, ||h||_2^2 I ],                           (4.3)

K_h=
 [ ||g||_2^2 M_(h^2), M_(z_h) ;
   M_(z_h)^*, ||f||_2^2 I ],                           (4.4)

K_f=
 [ ||h||_2^2 M_(f^2), M_(z_f) ;
   M_(z_f)^*, ||g||_2^2 I ].                           (4.5)
```

#### Proof

Before the limit, use the positive Gram blocks

```text
[ F_mG_mG_m*F_m*, F_mG_mH_m ;
  H_m*G_m*F_m*, H_m*H_m ],                             (4.6)
```

and its cyclic copies.  From (1.3),

```text
F_mG_mG_m*F_m*
 =M_[(U^(-a)f)^2 g^2]
 ->||f||_2^2 M_(g^2)                   in WOT,         (4.7)
```

by twofold mixing.  Also `H_m*H_m->||h||_2^2I` by
`|a-b|->infinity`, and the off-diagonal is (4.1).  WOT limits preserve
positivity.  The other blocks are cyclic.  QED.

Schur complements of (4.3)--(4.5) give

```text
|z_g|^2<=||f||_2^2||h||_2^2 g^2,
|z_h|^2<=||g||_2^2||f||_2^2 h^2,
|z_f|^2<=||h||_2^2||g||_2^2 f^2                     (4.8)
```

almost everywhere.  These are exact response Cauchy--Schwarz bounds.  They
allow nonzero soft responses; for sign functions they reduce to
`|z_i|<=1`.

The construction deliberately does not assert

```text
M_(z_g)=FGH.                                           (4.9)
```

Equation (4.1) is stored as an off-diagonal Gram moment before the limit,
which is the only authorized passage.

### 4.1 A full positive moment kernel with unknown entries

For the finite word list

```text
W_m={I,F_m,F_m*,G_m,G_m*,H_m,H_m*,
     (F_mG_m)*,(G_mH_m)*,(H_mF_m)*},                  (4.10)
```

the block matrix

```text
[W_(i,m)*W_(j,m)]_(i,j)                                (4.11)
```

is positive.  After a diagonal WOT extraction it gives one common
operator-valued moment kernel.  Sections 2 and 4 identify its diagonal,
cyclic-edge, and cyclic-three-word entries.  Positivity alone permits many
values for the remaining entries.  The noisy-parity model below passes
every explicitly isolated principal constraint, but it is not asserted to
fill this entire same-row kernel; compatibility of the uncomputed entries
is exactly the unresolved completion question.

---

## 5. The first unknown chord and the affine-shape audit

The reverse product is

```text
G_mF_m
 =M_[(U^(a-b)g)(U^(-a-b)f)]U^(-a).                   (5.1)
```

Consequently

```text
<p,G_mF_mq>
 =int overline(p)
      U^(a-b)g U^(-a-b)f U^(-a)q dmu.                 (5.2)
```

Besides the original forms `a,b,a-b`, the difference table contains

```text
a+b,            2a-b.                                 (5.3)
```

They are not controlled by pairwise separation of `(0,a,b)`.

* If `b=2a`, the `g` and `q` sites in (5.2) collide.
* If `b=-a`, the `f` and `p` sites collide.
* If `|b|/|a|->infinity`, all four sites in (5.2) are separated, so a WOT
  evaluation for arbitrary `p,q` asks for a fourfold correlation.

The other missing six-column chords have cyclic versions of the same
affine forms.  Passing to a subsequence can fix which forms are bounded and
which escape, but it does not evaluate the escaping higher correlation.
Setting an unknown chord equal to its canonical tensor-dilation value would
therefore replace the actual finite-row completion by a different positive
completion.

The three-letter cyclic corner is no easier: its multiplier `M_(z_i)` is
the original top response.  Positivity bounds it but supplies no sign or
vanishing mechanism.  Thus neither completion theory nor a Schur
complement has lowered the order.

---

## 6. Noisy parity is a full joint-triangle stress

Let the three coordinate systems be binary Bernoulli shifts and put at
each time, independently over time,

```text
P(X=x,Y=y,Z=z)=1/8(1+rho xyz),       |rho|<=1.          (6.1)
```

Every pair of processes is independent.  Let `f,g,h` be their time-zero
signs.  For arbitrary `xi(Y),eta(Z)`, integrating first over the entire
`X` process gives

```text
E[f(X)overline(xi(Y))eta(Z)]
 =rho <xi,g><h,eta>.                                   (6.2)
```

Thus the three conditional slice operators are

```text
F=rho|g><h|,
G=rho|h><f|,
H=rho|f><g|.                                           (6.3)
```

After identifying the three Bernoulli copies and writing
`e_0=f=g=h`, these are the common rank-one operator

```text
rho P,        P=|e_0><e_0|.                            (6.4)
```

The cyclic subspace `span{U^ne_0:n in Z}` is the bilateral regular
representation.  Its channel is

```text
Phi(U^k)=1_(k=0)U^k.                                   (6.5)
```

The diagonal-difference coisometry

```text
R(e_n tensor e_n)=e_n,
R(e_i tensor e_j)=0             for i!=j              (6.6)
```

on the reducing regular subspace, extended by zero on its orthogonal
complement, intertwines `U tensor U` with `U`.  Scaling it by `rho`
realizes (6.4) as a CP-subordinate Kraus corner for all three edges
simultaneously.  On the pair Stinespring space,

```text
R(R_(e_0)xi+L_(e_0)eta)=Pxi+Peta,                     (6.7)
```

so the complete residual edge maps in (0.6) remain CP for `|rho|<=1`.

The response vectors and cyclic multipliers are

```text
r_f=rho f,       r_g=rho g,       r_h=rho h,
z_f=z_g=z_h=rho 1.                                    (6.8)
```

Hence every block in Proposition 4.1 becomes

```text
[I,rho I;rho I,I]>=0.                                  (6.9)
```

For `0<|rho|<1`, the conditional kernel is non-Dirac.  This model has the
common regular rank-one CP triangle which the proposed edge compatibility
was meant to exclude, and (6.8)--(6.9) give a simultaneous positive
realization of every displayed cyclic principal block.  This does **not**
claim a completion of the full word matrix (4.11): in the static slice
model the literal operator product is `FGH=rho^3 P`, whereas the retained
same-index cyclic moment is `M_(z_g)=rho I`.  It is not an off-diagonal
cluster of the Bernoulli shift; actual separated Bernoulli graph rows
converge to product.

Thus the joint CP edge triangle and each presently computable principal
same-row moment block do not distinguish the off-diagonal-origin subset
from an abstract proper-product joining.  A possible distinction can only
live in compatibility with the uncomputed chords of the common kernel.

---

## 7. Remaining stress and quantifier checks

### 7.1 Actual Bernoulli rows

For fixed Bernoulli cylinders, the supports of
`f,U^(a_m)g,U^(b_m)h` are eventually disjoint, so `c_m=0` exactly.  Yet the
edge limits (1.4) and CP kernels (0.4) remain nonzero: all their rank-one
mass sits in the residual block when `F=G=H=0`.  Therefore the existence of
the joint edge triangle is not itself evidence of a top defect.

### 7.2 Lebesgue and singular Rajchman spectra

Lebesgue spectrum admits the regular stress in Section 6 and makes every
convolution overlap in (3.3) automatic.  Singular Rajchman types may also
overlap their convolutions; the triangle proves no absolute continuity.
Arbitrarily slow Rajchman decay prevents a uniform frequency cutoff.  Even
a common absolutely continuous Hilbert band would not be a measurable
factor without positivity and lattice closure, neither of which follows
from the CP edge contractions.

### 7.3 Negative, affine, and superlacunary rows

All orientations in (0.2) use signed powers and every mixing limit uses
absolute escape.  The affine rows `b=2a` and `b=-a` test the extra chord
collisions in Section 5.  On superlacunary rows the extra forms escape, but
the missing chord becomes a fourfold limit rather than a known zero.  No
arithmetic-progression or positive-chamber assumption is inserted.

### 7.4 Multiplying WOT limits

The argument never uses

```text
WOT-lim(F_mG_m)=FG
```

or its three-letter analogue.  Pair words are evaluated directly by
mixing; cyclic words are off-diagonal entries of positive finite-stage Gram
blocks; residual CP maps come from residual finite-stage columns before
the limit.  Every same-index operation has therefore been explicitly
authorized.

### 7.5 Higher orders

An `r`-cycle would require left/right copies of every role and a much larger
partial Gram graph.  Already the order-three unknown chord contains an
uncontrolled order-four correlation and the cyclic top corner retains the
original defect.  There is no order-three descent to induct.  No assertion
for all `r` is inferred from the formal existence of larger CP moment
kernels.

---

## 8. Exact frontier

The route establishes

```text
one bad finite-stage row
 => three jointly oriented WOT defects
 => a fixed cyclic family of CP edge channels in one U tensor U dilation
 => exact cyclic response-vector identities
 => positive same-index three-word Gram corners.        (8.1)
```

The new information over R-387 is the rank-valued cross channel (0.4), the
residual joint CP compatibility (0.6), and the response triangle (0.9)--
(0.11).  Noisy parity realizes all these edge constraints and the displayed
cyclic principal blocks with a nonzero soft rank-one triangle; no claim is
made that it completes the full same-row word kernel.  The actual
six-column completion contains unknown affine chords;
computing them needs the original triple or a higher correlation, while
the cyclic response corner is the original defect stored without an
illegal WOT product.

A successful reopening must find an additional identity satisfied by
finite scalar-power graph rows which links those unknown chords or forces a
spatial positive completion, and must prove that identity before taking the
limit.  Merely choosing the canonical tensor Gram completion, multiplying
`F,G,H`, or turning a Hilbert spectral band into a factor would be
unjustified.

**Status.**  Completed orientation, pair-word, spectral-edge, joint-CP,
common-Stinespring, vector-triangle, cyclic-word Gram, affine-chord,
rank-one/noisy-parity, Bernoulli, spectral-spatial, negative-time,
superlacunary, WOT-product, and higher-order audits.  The joint CP triangle
is strictly stronger than three separate defect operators but does not
force the top response to vanish.  No order descent is claimed.
