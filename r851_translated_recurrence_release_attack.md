# R-851: translated recurrences close finite homogeneous PIJ and repeated-gap rows, but lacunary typed rows survive

## 0. Verdict

**EXACT ALL-ANCHOR LEDGER / FINITE HOMOGENEOUS PIJ EXCLUSION /
REPEATED-GAP AND FIXED-GAP-DIFFERENCE RIGIDITY / LACUNARY OVERLAP
FIREWALL / GENERAL RELEASE OPEN.**

Retain the attained finite-rank branch of R-838.  Thus `T` is invertible,
mixing and of zero entropy,

```text
|a_j|, |b_j|, |a_j-b_j| -> infinity,

F_j(x):=v(T^(a_j)x,T^(b_j)x) -> f(x)                 (0.1)
```

strongly in `L2`, where `f` is nonzero and centered and

```text
v(y,z)=sum_(r=1)^R sigma_r conjugate(phi_r(y)) psi_r(z),
sum_r sigma_r^2=||f||_2^2=:s.                         (0.2)
```

Put `d_j=b_j-a_j` and `epsilon_j=||F_j-f||_2`.

The apparently stronger assertion that (0.1) holds at every time anchor is
the exact identity

```text
F_(j,n):=v(T^(a_j+n)x,T^(b_j+n)x)=U^nF_j,
||F_(j,n)-U^nf||_2=epsilon_j                         (0.3)
```

for every `n`.  It is useful, but it is not a new independent family of
errors.  For a finite anchor set `W`,

```text
sum_(n in W)||F_(j,n)-U^nf||_2^2=|W|epsilon_j^2.      (0.4)
```

R-851 obtains four exact conclusions.

1. Every continuity-set finite quantization of `f` has a two-parent
   finite predictor obtained by quantizing the Schmidt coefficient fields.
   Fano's inequality gives a rate-free conditional-entropy bound.  This
   localizes the translated rule in the Pinsker algebra, but the standing
   system is already zero entropy.  It supplies no contradiction and no
   uniform independence for windows growing with the row span.
2. There is a genuine positive subcase.  If the same finite factor occurs
   in all three roles and the limiting coordinatewise decoder is a finite
   quasigroup, the translated rows produce a finite-alphabet PIJ process.
   Its block laws are uniform and its entropy is either at least `log 2`
   or it is supported on finitely many periodic trajectories.  Mixing plus
   zero entropy therefore makes the factor trivial.
3. An infinite sequence of row pairs with both indices tending to infinity
   and with equal parent gaps is impossible unless the paired literal row
   shapes are exact duplicates.  More generally, if `d_k-d_j=h` is fixed
   along such late row pairs, aligning their first parents transfers the
   root autocorrelation to the fixed weighted Schmidt
   autocorrelation

   ```text
   int conjugate(f) U^(a_k-a_j)f
     ->sum_r sigma_r^2 int conjugate(psi_r) U^(-h)psi_r. (0.5)
   ```

   There is a symmetric `phi` identity after aligning the second parents.
   This excludes any fixed `h` for which the two sides have incompatible
   limits.  It does not exclude rows whose gap differences all escape.
4. The escape is not cosmetic.  Every sequence satisfying (0.1) has a
   subsequence for which the directed difference signatures

   ```text
   Delta_j={+/-a_j,+/-b_j,+/-(b_j-a_j)}               (0.6)
   ```

   are mutually farther and farther apart.  Two translates of the
   three-point shapes `{0,a_j,b_j}` from different retained levels then
   meet in at most one site, and the same remains true for slowly growing
   anchor windows.  Thus a two-level overlap circuit, a repeated-gap
   argument, or a fixed adjacent phase cannot be forced from the bare
   quantifiers.

In the balanced rank-two coarse code, translating the anchor advances both
parents in time and does not rotate either selector value.  The desired odd
phase remains the internal quarter-turn from R-845, not an anchor translate.
The translated-recurrence attack therefore closes the homogeneous finite
Latin endpoint and a strict nonlacunary geometry, but leaves the typed,
non-Latin, fully lacunary Schmidt trace release open.  It proves neither
threefold mixing nor the full theorem and constructs no mixing zero-entropy
graph-origin counterexample.

---

## 1. What all translated anchors give exactly

Equation (0.3) is just equivariance:

```text
U^nF_j(x)=F_j(T^nx)
         =v(T^(a_j+n)x,T^(b_j+n)x).                   (1.1)
```

Since `U` is an isometry, its error is independent of `n`.  In particular,
for two levels,

```text
||F_(j,n)-F_(k,n)||_2<=epsilon_j+epsilon_k             (1.2)
```

for every anchor.  Summing (1.2) over anchors does not create orthogonal
errors: all terms are translates of the same two functions.  Any use of
orthogonality among a growing collection would require a mixing estimate
uniform in the moving functions, which ordinary twofold mixing does not
provide.

There is nevertheless a clean finite-quantization statement.  Let
`P={P_1,...,P_q}` be a finite Borel partition of the bounded range of `f`
such that

```text
mu[f in union_l boundary(P_l)]=0.                      (1.3)
```

The coefficient vectors `Phi=(phi_r)_r` and `Psi=(psi_r)_r` have bounded
range.  Quantize their ranges by sufficiently fine finite nets and evaluate
the fixed bilinear polynomial (0.2) at the net representatives.  This gives
a finite decoder `q_P` from the two quantized coefficient alphabets to the
`P`-label.  For every `eta>0`, the nets may be chosen so that

```text
p_j:=P[P(f(x)) != q_P(Q_Phi(T^(a_j)x),Q_Psi(T^(b_j)x))]
 <=mu[dist(f,boundary P)<eta]+4epsilon_j^2/eta^2.      (1.4)
```

Here a harmless change of `eta` absorbs the uniform net error.  First fix
`eta`, then send `j` to infinity, and finally send `eta` to zero.  More
precisely: for every `delta>0` there are fixed finite parent quantizers for
which `limsup_j p_j<delta`; equivalently one may choose a nested catalogue
and a diagonal quantizer index tending slowly to infinity.  A single fixed
finite rectangular quantization need not have `p_j->0`.

Stationarity makes the same prediction at every anchor.  For an interval
`W=[0,N)`, Fano and the chain rule give

```text
H(P(f)_W | Q_Phi_(a_j+W),Q_Psi_(b_j+W))
 <=N [h_2(p_j)+p_j log(q-1)].                          (1.5)
```

The union bound also says that the whole `N`-block rule is correct with
probability at least `1-Np_j`.  Hence one may choose `N_j->infinity` slowly
enough that `N_jp_j->0`.

This is the precise gain from all anchors.  It does **not** make the two
parent blocks independent at the same growing `N_j`.  Mixing says that two
fixed finite blocks become independent as their gap escapes; its mixing
threshold can grow arbitrarily fast with the block length.  A further
diagonal choice can make both assertions true on some slowly growing
windows, but the result is exactly the stationary pairwise-independent
joining already obtained from the graph limit.  Since every finite factor
of the standing system has entropy rate zero, (1.5) creates no entropy gap.

---

## 2. A positive theorem: homogeneous finite quasigroup rows are impossible

The typed Schmidt decoder does not normally use one common finite factor.
When it does, the translated viewpoint closes the branch completely.

### Theorem 2.1 (finite homogeneous PIJ closure)

Let `A` be finite, let `q:A times A->A` be a quasigroup on the essential
alphabet, and let

```text
Z_n(x)=pi(T^nx)                                         (2.1)
```

be a stationary finite factor.  Suppose

```text
P[Z_0 != q(Z_(a_j),Z_(b_j))] ->0                       (2.2)
```

and the three gaps in (0.1) escape.  Then either

```text
h(T,pi)>=log 2                                         (2.3)
```

or the process `Z` is supported on finitely many periodic trajectories.
Consequently, if `T` is mixing and has zero entropy, `pi` is trivial.

#### Proof

Take a subsequential joining limit of

```text
x |-> (x,T^(a_j)x,T^(b_j)x).                           (2.4)
```

All pair marginals are product by twofold mixing.  Equations (0.3) and
(2.2) imply that the three projected complete processes `(X,Y,Z)` obey

```text
X_n=q(Y_n,Z_n)                  for every n             (2.5)
```

almost surely.  They have the same stationary law and are pairwise
independent as complete processes.

Let `L_N` be the support of the length-`N` word law and let `p_N(w)` be a
word probability.  For any supported `a,b` and `c=q(a,b)` coordinatewise,
pairwise independence gives

```text
p_N(a)p_N(b)=p_N(a)p_N(c),                              (2.6)
```

so `p_N(b)=p_N(c)`.  Given arbitrary `b,c in L_N`, independence of the
second and output words makes `(b,c)` occur, and coordinatewise quasigroup
division produces a supported `a` with `q(a,b)=c`.  Hence every word in
`L_N` has probability `1/|L_N|`.

Every length-`N` word therefore has the same integer number

```text
r_N=|L_(N+1)|/|L_N|                                    (2.7)
```

of right extensions.  Extensions after a longer context form a subset of
those after its suffix, so `r_(N+1)<=r_N`.  The positive integers `r_N`
eventually stabilize at `r`.  It follows that

```text
h(T,pi)=lim_N log|L_N|/N=log r.                         (2.8)
```

If `r>=2`, (2.3) holds.  If `r=1`, the word supports eventually have
constant size and the process is supported on finitely many periodic
paths.  A finite factor of a mixing system is mixing; a mixing finite
permutation factor is trivial.  `QED`

The quasigroup divisions and the identical role law are essential.  A
typed map from two four-symbol selector processes to a binary output has
neither property, so (2.6) cannot be cancelled in the R-839 coarse code.

---

## 3. Exact geometry of translated-row overlaps

Write

```text
S_j={0,a_j,b_j},
Delta_j=(S_j-S_j)\{0}={+/-a_j,+/-b_j,+/-d_j}.          (3.1)
```

### Lemma 3.1 (double-overlap criterion)

For `j!=k`, two translates `n+S_j` and `m+S_k` have at least two common
sites if and only if

```text
Delta_j intersection Delta_k is nonempty.              (3.2)
```

Indeed, two common sites give the same nonzero directed difference inside
both shapes.  Conversely, equality of two directed differences lets one
translate their initial points together, after which their terminal points
also agree.

### Lemma 3.2 (lacunary signature thinning)

Every sequence satisfying (0.1) has a subsequence `(j_l)` such that

```text
dist(Delta_(j_l),Delta_(j_m)) ->infinity
as max(l,m)->infinity, l!=m.                            (3.3)
```

More concretely, it can be chosen so that for `l>m`, every element of
`Delta_(j_l)` is at distance greater than `l` from every element of
`Delta_(j_m)`.

#### Proof

Every one of the six integer sequences in (3.1) escapes in absolute value.
After finitely many indices, all six are farther than any prescribed
radius from a fixed finite set.  Choose `j_l` recursively so that the six
new signature values are farther than `l` from the finitely many retained
signature values.  `QED`

By Lemma 3.1, distinct retained row levels have no exact double overlap.
The quantitative form says more.  If anchors are thickened to windows of
radius `N_l` with `N_l=o(l)`, two different retained shapes still cannot
have two window-overlaps.  Thus the finite-window version of a two-row
diamond may always be removed by thinning.

Dense translates within one fixed row level remain; they are exactly what
produces (1.5).  Their constraint graph is amenable and its span grows with
`j`.  A derivation which turns those constraints into a fixed recurrence
must pay its circuit/support load.  Qualitative `epsilon_j->0` has no
relation to that moving load.  This is the same sharp load boundary as the
all-translate companion stresses of R-488.

---

## 4. What a genuine nonlacunary coincidence does force

Although arbitrary rows can be thinned as above, repeated or nearly
repeated gaps give legal fixed-function identities.

### Proposition 4.1 (fixed gap-difference spectral transfer)

Let `(j_l,k_l)` be row pairs with both indices tending to infinity and

```text
h=d_(k_l)-d_(j_l)                                      (4.1)
```

fixed.  Put

```text
c_l=a_(k_l)-a_(j_l).                                   (4.2)
```

Then

```text
int conjugate(f) U^(c_l)f
 ->sum_r sigma_r^2 int conjugate(psi_r) U^(-h)psi_r.   (4.3)
```

If instead `c'_l=b_(k_l)-b_(j_l)=c_l+h`, then

```text
int conjugate(f) U^(c'_l)f
 ->sum_r sigma_r^2 int phi_r conjugate(U^hphi_r).      (4.4)
```

#### Proof

Align the first parents.  Since

```text
U^(c_l)F_(j_l)
 =v(T^(a_(k_l))x,T^(b_(k_l)-h)x),                     (4.5)
```

strong attainment and Koopman isometry give

```text
int conjugate(F_(k_l)) U^(c_l)F_(j_l)
 -int conjugate(f)U^(c_l)f ->0.                        (4.6)
```

Expand (0.2).  The common first-parent factor is
`phi_r conjugate(phi_t)`.  The two second-parent times differ by the fixed
`h`, while their whole cluster is separated from the first parent by
`|d_(k_l)|->infinity`.  Ordinary twofold mixing, applied to these two fixed
bounded functions, gives

```text
int conjugate(F_(k_l)) U^(c_l)F_(j_l)
 ->sum_(r,t)sigma_rsigma_t
   int phi_r conjugate(phi_t)
   int conjugate(psi_r)U^(-h)psi_t
 =sum_r sigma_r^2 int conjugate(psi_r)U^(-h)psi_r.     (4.7)
```

This proves (4.3).  Aligning the second parents instead gives (4.4).
No moving-test or higher-order mixing is used because `h` is fixed before
the escaping parent cluster is released.  `QED`

### Corollary 4.2 (repeated gaps are excluded)

There do not exist late row pairs with

```text
d_(k_l)=d_(j_l)                                        (4.8)
```

whose literal shapes are distinct, apart from finitely many pairs.

For `h=0`, the right side of (4.3) is `s`.  Equivalently, the stronger
finite-stage identity is already visible:

```text
F_(k_l)=U^(c_l)F_(j_l).                                (4.9)
```

If `(c_l)` is bounded and nonzero, pass to a constant integer `c!=0`;
attainment gives `U^cf=f`, impossible for a nonzero centered vector of a
mixing transformation.  If `|c_l|->infinity`, mixing makes
`int conjugate(f)U^(c_l)f->0`, contradicting (4.3).  The only remaining
case `c_l=0` makes both `a` and `b` identical, so the two row shapes are
exact duplicates.

For a fixed nonzero `h`, (4.3) is also a strict conditional exclusion.  If
`|c_l|->infinity`, the weighted `psi` autocorrelation on its right must be
zero.  If `c_l=c` is fixed, it must equal the displayed spectral
coefficient of `f`.  A nonzero or mismatched coefficient rules out that
row geometry.  No claim is made that these weighted autocorrelations are
nonzero for every `h`; a mixing system may have zeros, and a lacunary gap
sequence need repeat no fixed difference at all.

---

## 5. Why translated anchors do not expose the adjacent rank-two phase

For the balanced circulant code of R-839/R-845, write

```text
B(i,j)=s(j-i),             s=(1,1,-1,-1),
v_0(i,j)=s(j-i),           v_1(i,j)=s(j-i-1).          (5.1)
```

With the two-dimensional coefficient packets `G,H` and the quarter-turn
`R`, one has

```text
v_0=G^T H,                 v_1=G^T R^T H,
v_0v_1=-(-1)^i(-1)^j.                                  (5.2)
```

An anchor translation gives

```text
v_0(I_(n+a_j),J_(n+b_j))=U^nF_j.                       (5.3)
```

It advances both selector paths by `n`; it does not replace `H` by `R^TH`
at a fixed time.  Comparing two row levels with fixed gap difference `h`
only gives the scalar trace (4.3).  Turning that trace into the strong
packet identity

```text
U^(-h)H=R^TH                                            (5.4)
```

would be an unjustified equality case.  In fact R-845 proves that neither
a fixed Koopman time nor an escaping sequence of Koopman times can converge
strongly to this quarter-turn in a nonzero finite packet of a mixing
system.  Thus the translated recurrence neither supplies the adjacent
decoder nor contradicts its absence.  The unresolved step remains
joining equivariance, a noncontractive cyclic compiler, or norm-one
adjacent response.

---

## 6. Exact firewalls and the sparse-scale order of limits

The all-anchor property by itself is compatible with a literal mixing
one-`T` model.  Let

```text
Omega=((Z/4Z) times (Z/4Z))^Z
```

with iid uniform coordinates, let `T` be the shift, and call the two
coordinate paths `I,J`.  For arbitrary fixed `a,b`, define

```text
K_n=s(J_(n+b)-I_(n+a)).                                (6.1)
```

Then (6.1) is an exact translated rank-two recurrence at every anchor.
The complete path `K` is iid fair and is independent of the complete path
`I`, and separately of `J`, because every row and column of the coarse
matrix is balanced and the unused selector path is iid.  This is a genuine
same-shift realization of one row and all its translates.  It has positive
entropy and its fixed root observable depends on the chosen row, so it is
not an infinite fixed-`f` graph counterexample.

At the other endpoint, R-834 gives exact complete coarse privacy and zero
entropy with a periodic, nonmixing selector process.  These two examples
separate the two hypotheses which would have to be combined by a general
proof.

There is also no rate-free correction of approximate translated rules.
The stationary fair two-state Markov chain which flips with probability
`eta` is mixing and satisfies the rule `X_(n+1)=X_n` with error `eta` at
every anchor.  For every `eta>0` its stationary `bar-d` distance from the
exact constant-sequence recurrence is `1/2`.  Long companion recurrences
have the same propagation phenomenon.  Hence a small syndrome density
does not make a process close to an exact recurrence independently of its
span.

The word "sparse" therefore has two different roles:

```text
anchors n:       dense, by equivariance;
row scales j:    arbitrarily lacunary, with no convergence rate.        (6.2)
```

Dense anchors give (1.5).  The sparse row scales control the circuit load,
the mixing threshold for growing windows, and the availability of overlap
signatures.  Neither `epsilon_j->0` nor twofold mixing compares those three
moving quantities.  This is why the translated formulation does not evade
the existing entropy and replica firewalls.

---

## 7. Final ledger

```text
all-anchor recurrence and uniform per-anchor L2 error;       PROVED

finite quantization -> two-parent prediction and Fano bound; PROVED

translated prediction alone -> positive entropy;            FALSE
                                           already h=0-compatible

homogeneous finite quasigroup decoder -> PIJ dichotomy;      PROVED

nontrivial mixing zero-entropy homogeneous finite PIJ;       IMPOSSIBLE

two translated shapes double-overlap iff signatures meet;    PROVED

every escaped row sequence admits separated signatures;      PROVED

fixed gap-difference -> weighted spectral transfer;          PROVED

infinitely repeated nonduplicate parent gap;                 IMPOSSIBLE

all gap differences must contain a fixed repeated h;         FALSE
                                           lacunary firewall

anchor translation -> internal adjacent selector phase;      FALSE

balanced rank-two typed coarse branch;                       OPEN

G_graph-origin-Schmidt-cycle-release;                        OPEN

threefold/multiple-mixing theorem;                           OPEN

mixing zero-entropy graph-origin counterexample;              NONE.
```

The translated-recurrence viewpoint is therefore useful exactly where
there is a fixed finite division law or a recurrent row geometry.  In the
remaining branch, the role alphabets are typed, the coarse decoder hides a
binary phase, and the row signatures may be fully lacunary.  Releasing the
R-838 trace still requires an invariant which survives that thinning.
