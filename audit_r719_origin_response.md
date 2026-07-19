# Independent hostile audit of R-719

Frozen primary artifacts:

```text
origin_to_response_audit_r719.md
SHA-256 7ac26c384c56eb019d7a1af4a81bfc4cb10ab1714ce99094b69ae880eac1b4f5

verify_r719_origin_response.py
SHA-256 cff4d4fe981537b406a66b19a951f4156ef6a3e23b2c7bb71f4951713b30b139
```

The repaired primary manifest and primary checker passed before this audit
was frozen.

## Verdict: ACCEPT in the corrected origin-sensitive scope

R-719 correctly identifies a missing implication rather than a remaining
collision estimate.  Starting from one nonzero marked coproduct, R-445
produces a fixed bounded response and a depth-uniform lower bound in the
full Hoeffding sector of the remote **role slabs**.  R-457 tests one fixed
quadratic pair direction.  R-478 removes its repeated-address sectors, and
R-516 removes its complete-injective sector.  None of these results supplies
a lower angle between the R-445 role-top vector and the fixed physical pair
direction tested by R-457/R-516.

Thus the two conclusions

```text
inf_d ||Pi_role-top H_d||_2>0,

D_d^inj(h)->0 for each fixed bounded pair payload h                 (0.1)
```

are compatible.  The inequalities in R-457 have the direction

```text
response^2 <= posterior energy,
response^2 <= conditional-square energy,                            (0.2)
```

and cannot be reversed merely from positivity.  Likewise, the positive
R-510/R-519 square remains on a repeated-address diagonal and does not enter
the `2r`-word complete-injective endpoint.

One scope overclaim was found during hostile review and repaired before the
present freeze.  The finite-state Markov construction realizes one isolated
prescribed time shape and defeats finitely many **freely separated** later
tests.  It does not realize the escaping nonproduct cluster hypothesis and
does not defeat an arbitrary finite origin-compatible catalogue with forced
additive, sum-grid, or repeated-row relations.  The frozen primary now says
this explicitly.

No remaining falsification was found inside the corrected scope.  In
particular, R-719 does not claim that B0 is false.  It concludes that B0 is
still open and isolates the missing input as an origin-sensitive
lower-frame/localization theorem.

---

## 1. Exact direction and grading of R-445

From `calC_0!=0`, density gives fixed bounded centered coordinate tests
`f,g_1,...,g_s` with

```text
y=calC_0 f,              tau=||y||_2>0,
<y,g_1 tensor ... tensor g_s>!=0.                    (1.1)
```

This fixes the scalar witness once; it does not select a cell-level pair
payload or a persistent address cut.

In R-445 notation,

```text
X_d=A_[d]f,              Y_d=B_[d]y,
E(X_d | all remote role slabs)=Y_d.                  (1.2)
```

For one fixed clipping level

```text
L>=2sqrt(3)||f||_4^2/tau,                            (1.3)
```

put `Z_d` for the centered clipped target regression residual and
`H_d=E(Z_d|Y_d)`.  Proper-product role marginals make `Z_d` full
Hoeffding-top.  Therefore

```text
||H_d||_2^2
 =<Z_d,Pi_role-top H_d>
 <=||Z_d||_2 ||Pi_role-top H_d||_2.                  (1.4)
```

The clipping estimate gives exactly

```text
||H_d||_2>=tau/2,
||Pi_role-top H_d||_2>=tau^2/(4||f||_2).             (1.5)
```

The projection in (1.5) is graded by the `s` complete remote slabs, not by
the number of source cells used inside a slab.  It neither says that `H_d`
is itself top nor gives a uniformly finite expansion in cell-Walsh degree.
Consequently it does not select the flat two-cell word appearing later.

The parity calculation is an exact firewall.  For independent signs
`R_(j,l)`, let

```text
S_l=product_(j=1)^s R_(j,l),
Y_N=rho N^(-1/2)sum_l S_l,

D_Ny=rho product_(j=1)^s
       [N^(-1/2)sum_l R_(j,l)].                     (1.6)
```

Conditioning first on the entire syndrome `(S_l)` leaves only common cell
labels across all roles:

```text
E[product_j sum_l R_(j,l) | (S_l)_l]=sum_l S_l.     (1.7)
```

The right side is already measurable with respect to `Y_N`, so normalization
gives

```text
E(D_Ny|sigma(Y_N))=N^((1-s)/2)Y_N.                  (1.8)
```

Hence a bounded nonlinear role-top secret can persist while its projection
onto the independent-word direction tends to zero.  The independent checker
enumerates (1.7) for several `s,N` and recovers squared attenuation
`N^(1-s)` exactly.

---

## 2. R-457 supplies a fixed quadratic probe, not a lower selector

For one fixed bounded centered payload `h`, R-457 expands

```text
S_d=A_dh,                 q_d=S_d^2-||h||_2^2.       (2.1)
```

The one-cell component has norm `O(N^(-1/2))`.  The other component is the
normalized flat vector over unordered two-cell addresses.  With `z_d` that
unit flat vector,

```text
K_d=(c_N||h||_2^2)^r omega_d+O_(r,h)(N^(-1/2)),
omega_d=<CalC_(a,d)z_d,z_d^(tensor s)>.              (2.2)
```

Writing `M=binom(N,2)`, the fully matched address contribution is

```text
omega_d^diag
 =M^(1-r/2) Delta_lambda(h,...,h)^2/||h||_2^(2r).   (2.3)
```

After restoring the physical normalization this is proportional to

```text
2^(r-1)(N-1)N^(1-r)=O_r(N^(2-r)),                   (2.4)
```

so it decays for the relevant `r>=5`.

Cauchy--Schwarz gives

```text
|omega_d|^2<=<z_d,CalP_(a,d)z_d>,
|omega_d|^2<=chi_d.                                  (2.5)
```

These are upper certificates for a response already known to be nonzero.
Positive posterior or square energy does not imply a positive value of
`omega_d`.  The rank-one positive contraction

```text
P=(1/2)[[1,-1],[-1,1]],
w=(1,-1),                 x=(1,1)                   (2.6)
```

has

```text
w^*Pw=2,                   x^*Px=0.                 (2.7)
```

Thus a posterior may retain inherited response energy while annihilating
the flat direction exactly.  Positivity, contractivity, and a nonzero
response sector do not provide the missing angle.

---

## 3. Exact R-478/R-516 collision typing

A quadratic pair coefficient has `2r` labeled source-word occurrences.  Let
`v` be the number of distinct source addresses.  The certified division is

```text
R-478:       2<=v<2r,       every fixed collision aggregate tends to zero;
R-516:       v=2r,          the chronological complete-injective endpoint
                             tends to zero.                         (3.1)
```

R-516 pairs the whole finite address mask with one already completed
physical depth-`d` pair cochannel.  Its first-separation decomposition does
not exchange row limits.  The result applies to each fixed bounded pair
payload and, by polarization, to each fixed finite role-dependent payload
family.

The quantifiers matter.  Neither theorem gives uniform decay for an
arbitrary depth-dependent entangled test, nor a uniform frame estimate over
a moving or growing payload dictionary.  Accordingly, the frozen phrase
that R-478/R-516 close every fixed quadratic sector is valid in their
physical pair-payload/finitely polarized class.  It must not be read as a
claim about every conceivable depth-dependent quadratic kernel.

The positive R-457 matched diagonal lies at the opposite end of (3.1): all
role edges reuse the same pair, so there are only two source words.  More
general Gram diagonals still repeat address data and remain in `v<2r`.
Collision removal therefore eliminates precisely the sector in which the
conditional-square positivity is directly visible.

The signed disjoint mask is not positive.  It contains principal blocks

```text
[[0,1],[1,0]],                                        (3.2)
```

whose quadratic form takes both signs.  Adding all collision entries gives
the positive completion

```text
U_d=<x_d,P_d^arm x_d> >=0.                           (3.3)
```

R-478 makes the added collision aggregate vanish and R-516 makes the
disjoint aggregate vanish, hence `U_d->0`.  Equation (2.7) shows why this is
fully compatible with nonzero inherited posterior energy elsewhere.

---

## 4. R-510/R-519: the square misses the injective endpoint

At amplified arity `R=2t`, an absolute-square diagonal reuses the same
unordered address edge in the two conditional replicas.  Each corresponding
four-occurrence arm pair therefore uses at most two source words.  In total,

```text
an absolute square has at most R distinct words among 2R occurrences,
the R-516 endpoint requires exactly 2R distinct words.               (4.1)
```

Repeating the lift duplicates the newest remote address configuration again;
it never converts the box diagonal into fresh addresses.  The scalar energy

```text
beta_(n+1)=||Q_nF_n||_2^2>=beta_n^2>0               (4.2)
```

is genuine, but it lives in a different normalization and incidence sector
from the flat endpoint.

There is also an independent chronology obstruction.  If `a_j,b_j` are the
old replica indices selected at level `j`, the actual amplified hierarchy is
interleaved:

```text
a_1,b_1,a_2,b_2,...,a_d,b_d.                         (4.3)
```

Squaring a completed old hierarchy groups the limits:

```text
a_1,a_2,...,a_d,b_1,b_2,...,b_d.                    (4.4)
```

Already at depth two, (4.3)--(4.4) swap the moving indices `b_1` and `a_2`.
This is not a harmless relabeling.  The bounded table

```text
F(b_1,a_2)=1_{b_1<a_2}                               (4.5)
```

has the two iterated limits

```text
lim_(a_2) lim_(b_1) F=0,
lim_(b_1) lim_(a_2) F=1.                             (4.6)
```

Ordinary weak convergence against each fixed test gives no estimate uniform
in the other moving row index.  Multiplication is likewise not weak-operator
continuous.  Thus the grouped square cannot be inserted into the interleaved
physical hierarchy without a new theorem.

Restricting to replica histories coherent across all `d` levels also loses
the required normalization.  With `s` old labels per replica, there are

```text
(2s)^d total words,          2s^d coherent words,
coherent fraction=2^(1-d).                               (4.7)
```

The squared norm of the flat pair projection is

```text
binom(2s^d,2)/binom((2s)^d,2),                        (4.8)
```

so its norm is asymptotic to the same factor `2^(1-d)`.  Coherent-history
restriction cannot repair (4.1) or (4.6).

---

## 5. Exact finite-state Markov stress and its boundary

Fix one finite scalar shape

```text
D=(0=d_0<d_1<...<d_(r-2)<d_(r-1)=K),
0<|theta|<1.                                         (5.1)
```

For a memory state `x=(x_0,...,x_(K-1))` of signs, append `z` with

```text
P(z|x)=(1/2)[1+theta z product_(j=0)^(r-2)x_(d_j)]. (5.2)
```

Both allowed append probabilities lie in `(0,1)` and sum to one.  This does
not mean that every pair of `K`-block states is joined in one step: the
one-step state matrix has the usual de Bruijn zeros.  It does mean that all
de Bruijn edges are positive.

The uniform law on `K`-blocks is stationary.  For a target block `y`, its
two predecessors differ only in the oldest sign `a`.  Because `d_0=0`, the
perturbation in (5.2) is odd in `a`, and hence

```text
sum_(a=+-1) 2^(-K) P(y_(K-1)|(a,y_0,...,y_(K-2)))
 =2^(-K).                                             (5.3)
```

Starting from any state `x`, append the `K` signs of any target state `y`.
Every factor along this path is positive and after `K` steps the state is
exactly `y`.  Thus `P^K(x,y)>0` for all `x,y`.  The all-plus state has a
positive self-loop, so the chain is irreducible and aperiodic, hence
primitive.  Its stationary two-sided finite-state Markov shift is mixing of
all orders.

Take the fixed observable to be the first coordinate of the moving block,
so it reads the stationary sign process `X_n`.  Summing unused state
coordinates in (5.2) gives exactly

```text
P(X_(d_0)=a_0,...,X_(d_(r-1))=a_(r-1))
 =2^(-r)[1+theta product_(j=0)^(r-1)a_j].            (5.4)
```

Summing out any one selected sign kills the perturbation, so every proper
marginal is fair product; multiplying by the full sign product and summing
shows that the pure-top coefficient is exactly `theta`.

This is a valid same-source stress for one isolated shape.  Because the
single primitive system is mixing, any previously fixed finite collection
of later tests can be made small when its new scalar gaps are free to move
beyond the mixing scale.

It is not a counterexample to the R-719 hypothesis.  Within this fixed
Markov system, an escaping tail of time shapes converges to product; the
memory and transition may also change when a different isolated shape is
prescribed.  Moreover, freely placing later gaps does not model a finite
origin-compatible catalogue whose additive/sum-grid relations or repeated
approximations of one marked row are forced.  Such a catalogue may still
encode the missing origin mechanism.

The original draft overstated this firewall as excluding arbitrary finite
catalogues.  Hostile review identified the quantifier error.  The frozen
primary now restricts the conclusion to

```text
one isolated top coefficient + positivity + stationarity + mixing
+ freely chosen later separated tests
does not imply a response lower bound.                              (5.5)
```

---

## 6. What remains open

The certified chain has no logical route from the role-top norm in (1.5) to
a fixed complete-injective response.  A successful B0 argument must add an
origin-preserving statement of one of the following forms:

```text
<x_d(h),P_d^arm x_d(h)> >=Psi_r(beta)>0              (6.1)
```

for one payload and cut fixed independently of `d`, or

```text
||Pi_role-top H_d||_2^2
 <=C_r max_(h in H_fixed)|D_(d,a)^inj(h)|+o(1)       (6.2)
```

for one fixed finite dictionary and one fixed cut.  Either estimate would
conflict with R-516.  Neither is a generic consequence of proper marginals,
positivity, conditional squaring, or ordinary weak convergence.

The exact final status is therefore:

```text
nonzero marked coproduct                 retained;
fixed bounded role-top response          retained uniformly;
fixed quadratic collision sectors        decay;
fixed complete-injective pair endpoint   decays;
origin-sensitive lower frame             absent;
B0 contradiction                         not proved.                (6.3)
```

The independent checker freezes the primary hashes and verifies the logical
direction stress, exact parity conditioning, complete collision-sector
partition, grouped/interleaved countertable, coherent-history loss, and the
Markov law, stationarity, primitivity, proper marginals, and pure-top
coefficient.
