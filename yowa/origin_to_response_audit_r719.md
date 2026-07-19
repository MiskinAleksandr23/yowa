# R-719: hostile B0 audit--from one nonzero marked coproduct to a fixed complete-injective response

## 0. Verdict

Start with only

```text
calC_0!=0                                             (0.1)
```

for one marked PI off-diagonal row of a mixing transformation, with
ordinary signed separation and its literal same-`T` ordered hierarchy.
The chain

```text
R-445 bounded regression/full role-top mass
 -> R-457 quadratic pair decomposition
 -> R-478 collision removal
 -> R-516 complete-injective endpoint decay          (0.2)
```

does **not** force a contradiction.

The exact reason is a grading and direction mismatch.

* R-445 gives a depth-uniform lower bound in the full Hoeffding sector
  with respect to the `r-1` **role slabs**.  That sector contains
  diagonal secrets of arbitrarily high and moving cell degree.
* R-457 projects one particular fixed quadratic statistic onto the
  two-cell sector in every role.  Its Cauchy--Schwarz and conditional-square
  formulas are upper bounds, not lower bounds.
* R-478 removes every source-address collision sector.  The positive
  conditional-square and matched-pair mass lies precisely in those
  collision sectors.
* R-516 proves that the remaining signed complete-injective flat endpoint
  tends to zero for every fixed bounded pair payload.  It does not say
  that the role-top mass from R-445 had a nonzero projection there.

The two surviving statements are therefore compatible:

```text
inf_d ||Pi_role-top H_d||_2 >0,

D_d^inj(h)->0 for every fixed physical pair payload h.          (0.3)
```

The R-510/R-519 positive conditional-square energy does not bridge them.
An absolute square duplicates the same address tuple in its two replicas,
so at amplified arity `R` it uses at most `R` distinct source words
among the `2R` occurrences.  The R-516 endpoint requires all `2R`
words distinct.  Moreover, squaring a completed old depth-`d` hierarchy
groups the replica limits, while the actual hierarchy of the amplified
row interleaves them level by level.  Exchanging those two orders is not
licensed by ordinary weak convergence.

No new origin-preserving lower bound follows from the certified
identities.  The exact missing inequality can be written either as a
lower angle for the physical arm posterior,

```text
<x_d,P_d^arm x_d> >=Psi_r(beta)>0                    (0.4)
```

for one fixed payload/cut, or as a fixed-dictionary localization

```text
||Pi_role-top H_d||_2^2
 <=C_r max_(h in H_fixed)|D_(d,a)^inj(h)|+o(1).      (0.5)
```

Here `beta` is a fixed nonzero coefficient of `calC_0`, `x_d` is
the normalized flat internally-disjoint pair vector, `P_d^arm` is the
literal physical posterior, `a` is one fixed oldest cut, and
`H_fixed` is a fixed finite family of bounded cell-Walsh payloads.
Either (0.4) or (0.5), with a positive right scale depending only on the
base witness, would contradict R-516 and close B0.  Neither is proved;
both are false under the origin-free hierarchy identities.

The isolated-shape finite-prefix boundary is also recorded below.  A primitive
finite-state Markov shift, hence one all-orders-mixing `Z`-system, can
realize any one prescribed separated scalar `r`-shape with an exact
nonzero pure-top coefficient and fixed symbol observable.  Finitely many
later tests whose scalar gaps are freely chosen can then be made arbitrarily
small by placing them beyond the mixing scale.  This is not a nonproduct
cluster sequence, so it does not refute an origin theorem using repeated
marked-row approximations in one fixed `T`.  It only rules out a deduction
from one isolated coefficient plus stationarity, qualitative mixing, and
freely chosen later gaps.  It says nothing about an arbitrary finite
origin-compatible catalogue whose additive/sum-grid relations are forced.

Thus B0 remains exactly an origin-sensitive localization problem:

```text
nonzero marked cluster coproduct
 -> one fixed physical cut and one fixed cell payload
 -> nondecaying complete-injective response.         (0.6)
```

The first arrow to a fixed bounded coordinate witness is easy.  The last
two arrows are not contained in R-445/R-457/R-478/R-516.

---

## 1. What nonzero `calC_0` supplies

Let `r=s+1>=5`; after R-510 amplification the application has fixed even
`r>=6`.  Since bounded functions and algebraic tensors are dense, (0.1)
allows fixed bounded centered tests

```text
f, g_1,...,g_s
```

such that, with `y=calC_0 f`,

```text
tau=||y||_2>0,
beta=<y,g_1 tensor...tensor g_s>!=0.                 (1.1)
```

This already fixes an ordinary scalar witness; it does not drift with the
row index.  The R-510 conditional-square lift reuses the same fixed
coordinate tests in both arms and turns the coefficient into the positive
quantity `||QF||_2^2`.

The question in B0 is stronger.  It asks for a fixed **cell-level pair
payload and address response** after iterating the hierarchy.  A fixed
coordinate witness in (1.1) does not determine

* a quadratic two-cell direction in every role;
* one oldest cut/PQ state;
* a complete-injective address mask carrying positive mass; or
* a lower bound uniform in depth.

Finitely many cut states can be pigeonholed only after a nondecaying total
response has been produced.  Pigeonholing cannot create that response.

---

## 2. The exact R-445 output and its scope

Use R-445 notation

```text
X_d=A_[d]f,                  Y_d=B_[d]y,
E(X_d|all remote slabs)=Y_d.                         (2.1)
```

For

```text
L>=2sqrt(3)||f||_4^2/tau,                            (2.2)
```

one fixed clipping function works at every depth.  Put

```text
Z_d=E(clip_L(X_d)-E clip_L(X_d)|all remote slabs),
H_d=E(Z_d|Y_d)
   =E(clip_L(X_d)-E clip_L(X_d)|Y_d).                (2.3)
```

then R-445 proves

```text
||H_d||_2>=tau/2,
||Pi_role-top H_d||_2>=tau^2/(4||f||_2).             (2.4)
```

This is a genuine, uniform, fixed-nonlinearity lower bound in the literal
physical hierarchy.

It is not a cell-degree statement.  `Pi_role-top` only says that every
remote role slab participates.  One source address may participate in
all roles, and a bounded role-top secret may use an increasing number of
cells inside each slab.  The role-top subspace is not spanned with a
uniform frame bound by the fixed quadratic complete-injective vectors
used later.

The exact noisy-parity calculation makes the mismatch quantitative.  For
`N` Cartesian copies and

```text
S_l=product_(j=1)^s R_(j,l),
Y_N=rho N^(-1/2)sum_l S_l,

D_Ny=rho product_(j=1)^s
       [N^(-1/2)sum_l R_(j,l)],                     (2.5)
```

the whole sigma-field of `Y_N` is role-top, but

```text
E(D_Ny|sigma(Y_N))=N^((1-s)/2)Y_N.                  (2.6)
```

Thus the optimal common-diagonal-to-independent-word projection can tend
to zero while every bounded nonlinear regression remains a full role
secret.  Boundedness alone gives no low-cell-degree tightness: parity is
bounded.

---

## 3. What R-457 adds, and the direction of every estimate

For one fixed bounded centered base payload `h`, put

```text
S_d=A_dh,              q_d=S_d^2-||h||_2^2.          (3.1)
```

R-457 decomposes `q_d` orthogonally into a one-cell term of norm
`O(N^(-1/2))` and the flat two-cell vector.  After normalization,

```text
K_d=(c_N||h||_2^2)^r omega_d+O_(r,h)(N^(-1/2)),

omega_d=<CalC_(a,d)z_d,z_d^(tensor s)>.              (3.2)
```

The forced matched-address part is

```text
omega_d^diag
 =binom(N,2)^(1-r/2)
   Delta_lambda(h,...,h)^2/||h||_2^(2r),             (3.3)
```

and therefore tends to zero.  The only possible nondecaying contribution
would have to come from off-diagonal pair-address coherences.

The posterior and conditional-square estimates are

```text
|omega_d|^2
 <=<z_d,CalP_(a,d)z_d>,

|omega_d|^2<=chi_d.                                  (3.4)
```

Both arrows point from a hypothetical nondecaying quadratic coefficient
to positive energy.  Neither positive energy nor `calC_0!=0` lower-bounds
`omega_d`.

There is no implication from (2.4) to nondecay of `K_d`:

* the guaranteed clipped regression need not have a quadratic component;
* for a sign target, the square is constant even though the linear
  response is nonzero;
* projection onto `sigma(Y_d)` may keep all its mass in a diagonal
  perfect-secret sector; and
* choosing a quadratic or Walsh component separately at every depth gives
  a moving payload, not the fixed payload required by B0.

Hard/noisy parity gives the exact compatible normalization

```text
K_d(rho)
 =rho^2 2^(r-1)(N-1)N^(1-r)
 =O_r(N^(2-r)).                                      (3.5)
```

It has a nonzero, even hard, base coproduct and nevertheless its entire
tested quadratic mass lies on the matched collision diagonal and decays.

---

## 4. R-478 and R-516 remove, rather than expose, the positive sector

Write the pair coefficient by the number `v` of distinct source
addresses among its `2r` occurrences.

R-478 proves

```text
b_(d,v)->0                   for every v<2r.          (4.1)
```

The only remaining pair sector is

```text
v=2r,                                                (4.2)
```

where all role edges are mutually disjoint.  At this critical
normalization there is no counting gain.

R-516 then treats exactly (4.2), with the full chronological mask and one
completed physical pair cochannel.  For every fixed bounded payload
(and by polarization every fixed finite role-dependent family),

```text
D_d^inj(h)->0.                                       (4.3)
```

Together, (4.1)--(4.3) close the quadratic endpoint.  They prove the next
Gaussian moment consequence of a hypothetical marked PI row; they do not
prove that the original row was product.

The only positive partial trace in R-457 has all pair addresses equal:

```text
e_0=e_1=...=e_(r-1).                                (4.4)
```

It uses two source words, not `2r`.  More general Gram diagonals still
repeat address data and remain in `v<2r`.  Hence collision removal
deletes exactly the sector where conditional-expectation positivity is
visible.

The disjoint mask itself is not positive.  In an arm flattening it has
zero diagonal and nonzero off-diagonal entries, including principal
blocks

```text
[[0,1],[1,0]].                                       (4.5)
```

Adding collision entries completes it to

```text
U_d=<x_d,P_d^arm x_d>
   =||(P_d^arm)^(1/2)x_d||_2^2>=0.                  (4.6)
```

R-478 makes the added collision aggregate vanish, and R-516 makes the
disjoint part vanish, so

```text
U_d->0.                                              (4.7)
```

This is compatible with `P_d^arm` being nonzero on an inherited response
sector.  A positive contraction can be nonzero and annihilate the moving
flat vector exactly:

```text
P=(1/2)[[1,-1],[-1,1]],
w=(1,-1),                 x=(1,1),

w^*Pw>0,                  x^*Px=0.                  (4.8)
```

No lower angle between `w` and `x` follows from positivity,
contractivity, proper faces, or a Hilbert--Schmidt budget.

---

## 5. Mandatory R-510/R-519 collision and chronology audit

### 5.1 The positive square is a collision diagonal

Let an amplified row have arity `R=2t`.  The protected arm Gram diagonal
uses the same unordered edge `e_i` in roles `(0,i)` and `(1,i)`.
After orienting the edges, each four-occurrence arm pair uses at most two
source words.  Therefore an absolute square has

```text
at most R distinct words among 2R occurrences.       (5.1)
```

It is disjoint from the complete-injective `v=2R` endpoint.  Repeating
the R-510 lift repeats the whole newest remote configuration in the two
replicas; it does not turn those repeated words into fresh addresses.

The base box coefficient remains genuinely positive:

```text
beta_(n+1)=||Q_nF_n||_2^2>=beta_n^2>0.               (5.2)
```

But in hard/noisy parity its physically normalized matched pair aggregate
is

```text
2^(R-1)(N-1)N^(1-R) beta_n^2,                        (5.3)
```

which tends to zero.  Nonzero scalar energy and nonzero flat endpoint mass
are different normalizations.

### 5.2 Grouped and interleaved limits are different

Let the two old replica indices used by R-510 at hierarchy level `j` be
`a_j,b_j`.  The actual depth-`d` hierarchy of the amplified row takes
limits in the levelwise order

```text
(a_1,b_1),(a_2,b_2),...,(a_d,b_d).                  (5.4)
```

Squaring the already completed old depth-`d` hierarchy would group them
as

```text
(a_1,...,a_d),(b_1,...,b_d).                        (5.5)
```

Already at depth two, passing from (5.4) to (5.5) swaps `b_1` past
`a_2`.  The test at that step depends on the other moving row index.
Ordinary weak convergence on a fixed determining algebra gives no
uniform moving-test estimate, and multiplication is not WOT continuous.

Consequently

```text
one fixed coefficient -> its licensed conditional square
```

does not imply

```text
the completed depth-d coefficient field
 -> entrywise absolute squares in the next physical hierarchy.          (5.6)
```

Restricting to histories for which one global replica bit remains coherent
at every level does not help.  Their exact cell fraction is

```text
2^(1-d),                                             (5.7)
```

and the flat pair-vector projection loses the same factor asymptotically
per physical role.

Thus neither relabeling nor an exchange of grouped/interleaved limits can
move (5.2) into (4.2).

---

## 6. The precise missing response-weighted inequality

Let `beta` be the fixed base coefficient in (1.1).  In the amplified
arm orientation, let `w_d` denote its inherited collision/box witness
and `x_d(h)` the flat internally-disjoint pair vector built from one
fixed bounded cell payload `h`.  The known facts have the form

```text
<w_d,P_d^arm w_d> >0,

<x_d(h),P_d^arm x_d(h)> ->0.                         (6.1)
```

The first line says only that the positive contraction is nonzero on an
inherited response sector.  Across repeated amplification the rooted
coefficient may shrink as in (5.2), while at every fixed stage it remains
nonzero.  What B0 requires is an origin-specific spreading estimate such
as

```text
<x_d(h),P_d^arm x_d(h)>
 >=Psi_r(beta,||f||,||g_i||)>0                       (6.2)
```

for all sufficiently large `d`, after fixing `h` and the cut once.
Equivalently, one could prove

```text
||Pi_role-top H_d||_2^2
 <=C_r <x_d(h),P_d^arm x_d(h)>+o(1).                 (6.3)
```

Or, in signed endpoint form, it would suffice to find a fixed finite
dictionary `H_fixed` and one fixed cut `a` with

```text
limsup_d max_(h in H_fixed)|D_(d,a)^inj(h)|
 >=Psi_r(beta)>0.                                    (6.4)
```

R-478 and R-516 would then give the desired contradiction.

Equations (6.2)--(6.4) are not generic Hilbert-space inequalities.  They
assert that the same-`T` origin structure spreads a fixed inherited
diagonal secret into the moving flat complete-injective vector with a
uniform angle.  The parity calculation (2.6), the matrix (4.8), and the
R-519 positive-completion calculation refute every origin-free version.

Every certified inequality in R-457 points in the opposite direction:

```text
response^2 <= posterior energy,
response^2 <= conditional-square energy.             (6.5)
```

Reversing either inequality is exactly the missing lower-frame theorem,
not a consequence of Cauchy--Schwarz.

---

## 7. An isolated-shape same-source finite-prefix stress

The following construction keeps one scalar `Z`-orbit and one fixed
symbol observable.  It is stronger than an abstract joining stress but
deliberately weaker than an infinite bad cluster sequence.

Fix

```text
D={0=d_0<d_1<...<d_(r-2)<d_(r-1)=K},
0<|theta|<1.                                         (7.1)
```

On sign states `x=(x_0,...,x_(K-1)) in {+-1}^K`,
append `z in {+-1}` with transition probability

```text
P(z|x)
 =(1/2)[1+theta z product_(j=0)^(r-2)x_(d_j)].       (7.2)
```

All transitions are strictly positive.  The uniform law on the
`K`-symbol state is stationary: when the oldest predecessor `x_0` is
summed, the perturbation in (7.2) cancels.  The de Bruijn state graph is
strongly connected and has a self-loop, so the finite-state chain is
primitive.  Its two-sided shift is mixing of all orders.

Under the stationary path law, the selected symbols have the exact
proper-product pure-top distribution

```text
P((X_(d_j))=a)
 =2^(-r)[1+theta product_(j<r)a_j].                  (7.3)
```

Thus the fixed coordinate sign has top coefficient `theta` on the
literal scalar time shape `D`, and every proper marginal is fair product.
The gaps in `D` may be made arbitrarily large.

Because this one system is all-orders mixing, after fixing any finite
collection of later tests whose new scalar gaps remain free, those gaps can
be chosen so large that all tested correlations have modulus below an
arbitrary `epsilon>0`.  Hence an isolated coefficient, together with
stationarity and qualitative mixing, cannot lower-bound a freely placed
later flat endpoint.

This construction does **not** satisfy the R-719 starting hypothesis:
`theta` is attached to one isolated finite shape, while an escaping tail
of shapes in this fixed Markov shift converges to product.  The memory and
transition may also change when a different isolated shape is requested.
Its exact conclusion is the limited finite-prefix firewall:

```text
one isolated top coefficient + positivity + stationarity
+ qualitative mixing + freely chosen later separated tests
does not imply the response lower bound (6.2).                       (7.4)
```

The construction does **not** test a finite origin-compatible catalogue
containing forced additive/sum-grid relations or repeated approximations
of the same marked row.  Such a finite catalogue could in principle supply
the missing lower bound.  The stress therefore identifies one inadequate
use of the origin tag; it does not prove that only an infinite-recurrence
argument can work.

---

## 8. Dependency table

| Input | Exact output | What it does not supply |
|---|---|---|
| `calC_0!=0` | Fixed bounded coordinate witness and nonzero top coefficient | Fixed quadratic cell payload, cut, or address localization |
| R-445 | Fixed clipping and uniform role-top norm (2.4) | Low cell degree, one Walsh atom, or overlap with the independent-word statistic |
| R-457 | Exact one-cell/two-cell split; matched diagonal formula; posterior and square upper bounds | A lower bound for `omega_d` from `calC_0` or from conditional-square energy |
| R-478 | Every `v<2r` collision aggregate tends to zero | Positivity of the `v=2r` signed mask |
| R-516 | Every fixed-payload complete-injective quadratic endpoint tends to zero | Uniform decay for arbitrary entangled depth-dependent tests; productness of the original joining |
| R-510 | Same-`T` ordinary arity lift and positive fixed coefficient square | Fresh source addresses in the square diagonal |
| R-519 | Positive arm completion and exact collision/chronology ledger | A uniform angle between the inherited box sector and the moving flat vector |

---

## 9. Reopen criterion and final status

A successful B0 theorem must add one genuinely new origin-sensitive
mechanism.  It may use infinite recurrence, or a finite forced
additive/sum-grid/repeated-row identity absent from the present chain.
Sufficient forms include:

1. a response-weighted lower-frame estimate (6.2);
2. a compactness theorem placing the R-445 role-top vectors uniformly in
   one fixed finite cell-Walsh dictionary, followed by (6.4); or
3. a same-`T` chronological identity which transfers grouped box energy
   to interleaved complete-injective histories without exchanging moving
   limits.

Any such theorem must exclude both diagonal parity secrets and orthogonal
positive-posteriors while retaining the ordinary signed-row provenance.

The present chain proves none of these.  Its exact outcome is:

```text
nonzero coproduct                    retained;
bounded role-top nonlinear response retained uniformly;
all fixed quadratic collision sectors removed;
all fixed quadratic injective endpoints decay;
contradiction                        absent.          (9.1)
```

**R-719 status.**  B0 remains open.  The obstruction is not a missing
collision estimate--R-478/R-516 already close every fixed quadratic
sector.  It is the absence of an origin-sensitive lower-frame/localization
inequality sending the nonzero role-top response into one fixed
complete-injective payload and cut.
