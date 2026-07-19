# R-367 — Simultaneous causal Latin codes and the atom-floor obstruction

## 0. Outcome

Fix `r>=3`.  Let

```text
(X_i,B_i,mu_i,R_i),                  0<=i<r,
```

be nontrivial mixing zero-entropy standard automorphisms, and let `eta` be
an invariant joining such that

```text
eta_I=product_(i in I)mu_i       for every proper I subset [r],       (0.1)
F_i subset join_(j!=i)F_j        modulo eta, for every i.             (0.2)
```

Thus every complete role process is measurably recovered from all the
others.  This is the terminal typed full-division problem `ML_r` isolated
in R-298.  No finite memory, common alphabet, pointwise operation, role
symmetry, or topological model is assumed.

The general atomless problem is not closed here.  No nontrivial example
satisfying all of (0.1)--(0.2), mixing, and zero entropy is constructed.
Such an example would itself be a counterexample to `ML_r`.  The new
content is an exact quantitative description of the only way finite
causal approximations can evade the already proved finite Latin theorem.

Choose finite generators `P_i`.  At a common block scale `n`, write

```text
Z_i^(n)=P_i^[-n,n],
p_n=min{eta(Z_0^(n)=z_0,...,Z_(r-1)^(n)=z_(r-1)):
        eta(Z_0^(n)=z_0,...,Z_(r-1)^(n)=z_(r-1))>0}.       (0.3)
```

The minimum is over the finitely many positive joint block atoms.  Let
`e_i(n)` be the optimal probability of error in predicting `Z_i^(n)` from
the other `Z_j^(n)`, and put

```text
c_i(n)=H(Z_i^(n)|Z_(-i)^(n)).                            (0.4)
```

The main new atom-floor theorem is

```text
for every n, some i satisfies
e_i(n)>=p_n,
c_i(n)>=2 p_n log 2.                                    (0.5)
```

Indeed, below either threshold the corresponding coarse parastrophe is
already exact on every positive joint atom.  If this happened in all
orientations at one nontrivial scale, the block-name processes would form
an exact finite coordinatewise full-Latin joining.  Its block laws are
uniform, its extension degree is an eventually constant integer, and its
entropy is `log d`.  Zero entropy makes `d=1`; mixing then makes the finite
factor trivial, contradicting the nontrivial generator block.

This is stronger than the fixed-target convergence of R-298 and identifies
its missing diagonal quantitatively:

```text
c_i(k,n)->0 for fixed k and n->infinity
```

cannot be evaluated at `k=n` unless the error beats the moving atom floor
`p_n`.  Neither zero entropy nor Shannon--McMillan gives a useful lower
bound on the smallest positive atom.  In an atomless system it can be made
arbitrarily small by a finite refinement.  Thus (0.5) is exact but does not
force triviality.

There is also a simultaneous causal-span theorem.  If blocks carrying
`M_k` bits of one or more target roles are decoded from common coalition
windows with block-Fano loss `o(M_k)`, and all involved times lie in an
interval of length `L_k`, then

```text
M_k=o(L_k).                                              (0.6)
```

The sharper intermediary is that the target information is bounded by the
pure top block defect `Delta(J_k)`, not merely by the total entropy of the
coalition.  Exact zero-entropy tail determinism gives simultaneous future,
past, or two-sided approximations of every finite family of parastrophes,
but (0.6) says that their physical span per recovered bit diverges.  It
does not assert that an exact measurable division is finitary.

Finally, literal role permutations do not supply the hoped-for finite
centralizer shortcut.  If `eta` is not role symmetric, the canonical
`S_r` action exists only on the finite bundle of permuted joining laws; the
type label is invariant under time, so that bundle is not ergodic.  If
`eta` is symmetric, coordinate permutations do form a finite centralizer,
but finite centralizers occur already on every product `R^r` of a mixing
zero-entropy system and force neither a finite factor nor triviality.  The
sharp Latin evaluation maps, not the abstract finite group action, would
have to do the missing work.

After a genuine Latin chart is aligned on one role space, time does
normalize its translation family: `T L_a T^(-1)=L_(Ta)`.  This exact
relation gives conjugation invariance, not the right-invariance of a
section law used in compact medial rectification.  Simultaneous causal
codes provide neither a weak-metric finite net nor equicontinuity, so they
do not upgrade the normalized translation group to a compact group.

All results hold for arbitrary `r>=3`, typed alphabets, and completed
atomless probability algebras.  Every finite decoder below is chosen only
after its target partition and accuracy have been fixed.

---

## 1. Exact process and tail setup

Let `F_i` be the completed coordinate algebra of role `i`.  Standardness
turns (0.2) into equivariant measurable maps

```text
D_i:product_(j!=i)X_j -> X_i,
x_i=D_i(x_(-i))                         eta-a.s.          (1.1)
```

after one finite intersection of invariant conull sets.  Deleting role
`i` is therefore a mod-zero isomorphism

```text
(X^r,eta,product_i R_i)
  congruent
(product_(j!=i)X_j,product_(j!=i)mu_j,product_(j!=i)R_j).  (1.2)
```

Consequently the full joining system is mixing and has entropy zero.  If
one role is trivial, all roles are trivial, so a putative nontrivial
candidate is atomless in every coordinate.

Choose a finite generator `P_i` for every role; Krieger's theorem applies
because each nontrivial ergodic role has entropy zero.  For a finite time
set `A`, write

```text
P_i^A=join_(t in A)R_i^(-t)P_i,
H_i(A)=H(P_i^A).                                         (1.3)
```

Proper complete-process independence gives, for every finite `A`,

```text
Delta(A)
 =sum_i H_i(A)-H_eta(join_i P_i^A)
 =I(P_i^A;P_(-i)^A)                         for every i. (1.4)
```

It is relative entropy of the full block law from the product of its role
marginals and is monotone under enlarging `A`.  For intervals `J` of length
`L`, stationarity and zero entropy give

```text
0<=Delta(J)<=min_i H_i(J)=o(L).                         (1.5)
```

### 1.1 Simultaneous remote causal approximation

For a finite zero-entropy generator,

```text
sigma(P_i(t):t>=N)=F_i=sigma(P_i(t):t<=-N)             (1.6)
```

for every signed integer `N`.  Indeed the entropy-rate identity makes the
present symbol measurable from the one-sided future, and shifting plus
induction recovers every coordinate; reverse time gives the past version.

### Lemma 1.1 (all parastrophes, one finite approximation stage)

Fix finitely many target role partitions `alpha_i subset F_i`, an error
`epsilon>0`, and, separately for each input role, either a prescribed
remote-future cutoff, a remote-past cutoff, or both.  There are finite
windows beyond the prescribed cutoffs and deterministic decoders of every
`alpha_i` from the selected windows of all complementary roles such that
the sum of all decoder errors is below `epsilon`.

#### Proof

By (1.1), `alpha_i` is measurable in `F_(-i)`.  Replace each complementary
algebra in that join by either remote half-line from (1.6).  The finite
cylinder algebras in the selected half-lines increase to the same complete
join.  Martingale approximation gives one finite cylinder decoder for the
fixed target and error.  There are only finitely many targets and
orientations, so take the finite union of all selected windows and split
the error budget among them.  QED.

Lemma 1.1 is simultaneous but not finitary.  It says

```text
for each fixed finite target and epsilon, there is a finite window.     (1.7)
```

It does not say that one sample has an almost surely finite coding radius,
that the radii have a common tail, or that a limiting measurable decoder
equals one finite block code.

---

## 2. A simultaneous causal-span inequality

The next estimate works for arbitrary finite time shapes and typed
alphabets.

### Theorem 2.1 (pure-top information pays for every decoder)

Fix a role `i`, finite time sets `A,B`, and a deterministic decoder

```text
d:P_(-i)^B -> P_i^A                                  (2.1)
```

with actual block error

```text
epsilon=P{d(P_(-i)^B)!=P_i^A}.
```

Let `K_i(A)` be the number of positive atoms of `P_i^A`, and put
`F=A union B`.  Then

```text
H_i(A)-h_2(epsilon)-epsilon log(K_i(A)-1)
 <=I(P_i^A;P_(-i)^B)
 <=Delta(F).                                           (2.2)
```

The term `epsilon log(K_i(A)-1)` is omitted when `K_i(A)=1`.

#### Proof

Fano's inequality gives

```text
H(P_i^A|P_(-i)^B)
 <=h_2(epsilon)+epsilon log(K_i(A)-1).                  (2.3)
```

Subtract from `H_i(A)` for the first inequality.  Both displayed
partitions are restrictions of `P_i^F` and `P_(-i)^F`; data processing and
(1.4) give the second.  QED.

### Corollary 2.2 (superlinear physical span per recovered bit)

For every `k`, suppose finitely many role targets `P_i^(A_(i,k))` are
decoded from complementary time sets, and all target and input times lie
in one interval `J_k` of length `L_k`.  Let

```text
M_k=max_i H_i(A_(i,k)).                                (2.4)
```

If `M_k->infinity` and every relevant Fano loss in (2.2) is `o(M_k)`, then

```text
M_k=o(L_k).                                            (2.5)
```

#### Proof

Choose a role attaining `M_k`.  Theorem 2.1 and monotonicity give

```text
M_k-o(M_k)<=Delta(J_k).                                (2.6)
```

The right side is `o(L_k)` by (1.5), proving (2.5).  QED.

Exact measurability permits the Fano loss to be made `o(M_k)` after each
finite target is fixed; Lemma 1.1 makes the finitely many choices
simultaneous.  Corollary 2.2 then says that the common causal window must
carry its recovery over a span whose ratio to the recovered target entropy
diverges.

When the target itself is a long interval block, (2.5) is compatible with
`H_i(A)=o(|A|)` and need not force extra geometric overhead.  The statement
is nevertheless exact for arbitrary fine finite targets and arbitrary
remote windows.  No bound on `L_k/M_k` depending only on entropy exists
without a quantitative rate for the particular block defect `Delta`.

---

## 3. The joint-atom floor at one common block scale

Fix arbitrary nontrivial finite partitions `Q_i subset F_i`; the block
choice `Q_i=P_i^[-n,n]` will be used afterward.  Put

```text
Z_i=the Q_i-label,
q(z)=eta(Z_0=z_0,...,Z_(r-1)=z_(r-1)),
p(Q)=min{q(z):q(z)>0}.                                  (3.1)
```

The minimum is positive because the joint label set is finite, even though
the underlying completed probability spaces are atomless.

Let

```text
e_i(Q)=min_d P{d(Z_(-i))!=Z_i},
c_i(Q)=H(Z_i|Z_(-i)).                                   (3.2)
```

### Lemma 3.1 (positive ambiguity has an atom-sized cost)

For every `i`, exactly one of the following holds.

```text
Z_i is a function of Z_(-i),
```

or

```text
e_i(Q)>=p(Q),
c_i(Q)>=2 p(Q) log 2.                                  (3.3)
```

#### Proof

A MAP decoder exists because the alphabets are finite.  If its error is
positive, at least one positive full joint atom is not the chosen target
value above its complement label.  That losing atom has mass at least
`p(Q)`, proving the error bound.

If the conditional entropy is positive, some complement label `u` has at
least two target values of positive joint masses `a,b>=p(Q)`.  Write `s`
for the total mass above `u`.  The contribution of this fiber to the
conditional entropy is

```text
sum_z q(z,u) log(s/q(z,u)).                            (3.4)
```

Discarding all but the two selected positive terms and using `s>=a+b`
bounds (3.4) below by

```text
(a+b) h_2(a/(a+b)).                                   (3.5)
```

If `c=a+b` and `x=min(a,b)/c`, then `c>=2p(Q)`,
`0<x<=1/2`, and `cx>=p(Q)`.  The elementary inequality

```text
h_2(x)/x >=2 log 2                   (0<x<=1/2)       (3.6)
```

gives (3.5) at least `2p(Q)log 2`.  Conditional entropy zero is equivalent
to deterministic recovery.  QED.

The minimum full joint atom is essential.  The complement atom can contain
one overwhelmingly likely target label and a second label of arbitrarily
small positive conditional mass.  Shannon entropy alone supplies no
uniform floor for that exceptional mass.

---

## 4. Exact same-scale divisions force a finite Latin factor

We record the finite process argument because it is what turns Lemma 3.1
into a rigidity statement for every arity.

### Lemma 4.1 (finite typed coordinatewise Latin entropy)

Let finite-alphabet stationary role processes `Y_i` satisfy:

1. every proper complete-role family has product law;
2. for every `i`, there is a map `d_i` with

   ```text
   Y_i(t)=d_i((Y_j(t))_(j!=i))       a.s. for every t. (4.1)
   ```

After deleting zero-mass letters, every length-`m` role-block law is
uniform on a support of one common size `N_m`.  Moreover

```text
d_m=N_(m+1)/N_m                                      (4.2)
```

is a positive integer, `d_(m+1)<=d_m`, and every role entropy rate equals

```text
h(Y_i)=log d,
```

where `d_m` is eventually the constant `d`.  If the processes have entropy
zero and are mixing, they are all trivial.

#### Proof

For each `m`, (4.1) makes the finite block relation full Latin: every
supported tuple of `r-1` role blocks has exactly one supported completion.
Proper process independence makes every such `(r-1)`-block marginal the
product of its role-block marginals.  If `p_j(y_j)` is the marginal mass of
a role block, comparison of one supported full tuple through the marginals
obtained by deleting `i` and `k` gives

```text
product_(j!=i)p_j(y_j)=product_(j!=k)p_j(y_j),
                    hence p_i(y_i)=p_k(y_k).          (4.2a)
```

Fix `i,k` and a third role `ell`.  Keep `y_i` and all blocks outside
`{k,ell}` fixed.  As `y_ell` ranges over its support, Latin division makes
the completing `y_k` range bijectively over the support of role `k`.
Equation (4.2a) therefore makes every role-`k` block have the same mass
`p_i(y_i)`.  Varying the roles shows that all atoms in every role support
are uniform and that all support sizes have one common value `N_m`.

The prefix map from supported `(m+1)`-blocks onto supported `m`-blocks has
constant fiber size `d_m=N_(m+1)/N_m`, hence `d_m` is an integer.  Uniformity
gives

```text
H(Y_i[0,m))=log N_m,
H(Y_i(m)|Y_i[0,m))=log d_m.                            (4.3)
```

Conditional entropies decrease with the length of the conditioned past,
so `d_m` is nonincreasing.  It stabilizes at an integer `d`, and (4.3)
gives entropy rate `log d`.  If it is zero, `d=1` and `N_m` is eventually
constant.  The two-sided path support is then finite.  A mixing
transformation on a finite probability space is trivial.  QED.

### Theorem 4.2 (same-scale atom-floor rigidity)

In a nontrivial candidate satisfying (0.1)--(0.2), take any finite role
partitions `Q_i` such that at least one factor process

```text
Y_i(t)=Q_i(R_i^t x_i)                                  (4.4)
```

is nontrivial.  With `p(Q)` as in (3.1), there is a role `i` for which

```text
e_i(Q)>=p(Q),
c_i(Q)>=2p(Q)log 2.                                   (4.5)
```

In particular, for nontrivial generator blocks `Q_i=P_i^[-n,n]`, (0.5)
holds for every `n`.

#### Proof

If (4.5) failed for every role, Lemma 3.1 would make every `Z_i` an exact
function of `Z_(-i)`.  Stationarity makes these identities hold at every
integer time after a countable conull intersection.  The factor processes
(4.4) would satisfy Lemma 4.1.  They have zero entropy and are mixing as
factors of the roles, so all would be trivial, contrary to the choice of
the partitions.  QED.

### Corollary 4.3 (the exact hostile diagonal)

For block generators define

```text
c_i(k,n)=H(P_i^[-k,k]|P_(-i)^[-n,n]).                 (4.6)
```

Whole-process division gives `c_i(k,n)->0` for fixed `k`.  It does not give
the diagonal estimate needed for finite standardization.  At every common
scale `n`, Theorem 4.2 forces

```text
max_i c_i(n,n)>=2p_n log 2.                            (4.7)
```

Thus any successful diagonal argument must prove that all simultaneous
conditional entropies fall below the moving full-joint atom floor.  A
bound of the form `c_i(n,n)=o(1)` is not enough unless it is compared with
`p_n`.

The atom floor has no useful entropy lower bound.  On an atomless role one
may refine a finite partition by cutting off a set of arbitrarily small
positive mass.  The resulting finite joint refinement has a positive atom
no larger than that mass.  This operation changes no KS entropy and is
available in every mixing zero-entropy system.  Therefore neither
`h=0`, block Shannon entropy, nor atomlessness licenses replacing `p_n` by
a fixed or subexponential threshold.

---

## 5. Why the canonical `S_r` centralizer does not materialize

Let `sigma in S_r` permute role coordinates and write `sigma_*eta` for the
permuted joining law.  Coordinate permutation always gives an isomorphism

```text
(X^r,eta,product_i R_i)
 ->(X^r,sigma_*eta,product_i R_(sigma i)),             (5.1)
```

with the obvious typed interpretation.  It is an automorphism of the
original joining system only when the typed systems have been identified
and `sigma_*eta=eta`.

### Proposition 5.1 (the parastrophe bundle has an invariant type label)

Let `O={sigma_*eta:sigma in S_r}` be the finite orbit of joining laws and
form the canonical disjoint bundle

```text
Omega_tilde=disjoint_union_(rho in O)(X^r,rho),       (5.2)
```

with uniform weight on the distinct components.  Role permutations act on
this bundle and commute with diagonal time.  Diagonal time fixes the
component label `rho`.  Hence if `|O|>1`, the bundle has a nontrivial finite
invariant factor and is not ergodic, much less mixing.

#### Proof

Diagonal invariance of each joining law makes each component in (5.2)
time invariant.  Coordinate permutations merely permute those components.
The component label is therefore a finite invariant random variable.
QED.

Thus parastrophe symmetrization does not produce an `S_r` subgroup of the
centralizer of one mixing component.  It either assumes the missing role
symmetry or exits the mixing category.

If `eta` is role symmetric, the literal permutations do give a finite
centralizer.  That fact alone remains too weak.

### Proposition 5.2 (exact mixing zero-entropy finite-centralizer stress)

Let `(W,nu,S)` be any nontrivial mixing zero-entropy automorphism and let
`m>=2`.  On

```text
(W^m,nu^m,S^(times m)),                                (5.3)
```

the full coordinate-permutation group `S_m` is a finite subgroup of the
centralizer.  The product system and its quotient by `S_m` are mixing and
zero entropy, and the quotient is nontrivial and atomless.  Every finite
generator has the same complete remote-past and remote-future property
used in Lemma 1.1.

#### Proof

Coordinate permutations preserve product measure and commute with the
diagonal product action.  Finite products of mixing systems are mixing,
and entropy adds to zero.  A factor of a mixing zero-entropy system has the
same two properties.  The invariant algebra of `S_m` is nontrivial: for a
set `A` of measure strictly between zero and one, the event that at least
one coordinate lies in `A` is permutation invariant and has probability
strictly between zero and one.  Atomlessness follows from nontrivial
mixing.  The tail statement is the zero-entropy identity (1.6) in each
coordinate.  QED.

This stress has no full-Latin sharp evaluation map and is not offered as a
counterexample to `ML_r`.  It proves the precise negative point: a finite
parastrophe-like centralizer, simultaneous causal determinism of the
coordinate tails, mixing, and zero entropy do not force a finite quotient
or triviality.  Any useful `S_r` argument must use how the additional Latin
shears act on the coordinate factor algebras, not merely the existence of
the finite group.

### 5.3 Time normalizes genuine Latin translations, but not compactly

There is one exact normalizer relation which should not be confused with
the finite role-permutation issue.  Suppose first that a binary deletion
chart has been aligned on one probability space and is represented by a
measurable measure-preserving Latin operation

```text
Q:X times X -> X,
Q(Ta,Tx)=TQ(a,x).                                     (5.4)
```

For almost every `a`, put `L_a(x)=Q(a,x)`.  As an equality in the Polish
weak automorphism group,

```text
T L_a T^(-1)=L_(Ta).                                  (5.5)
```

Consequently conjugation by `T` preserves the row law
`kappa=(a|->L_a)_*mu`, its essential support, and both closed groups

```text
K_L=closure(<L:L in supp kappa>),
D_L=closure(<L M^(-1):L,M in supp kappa>).            (5.6)
```

For an `s`-ary chart the same formula holds with the row parameter
`a in X^(s-1)` and `Ta` replaced by `T^(times(s-1))a`.  Before typed roles
are identified, the precise statement is only the torsor covariance

```text
S_out L_a S_in^(-1)=L_(S_par a),                     (5.7)
```

not conjugation inside one automorphism group.

Relations (5.5)--(5.7) still do not give compactness.  A probability law
on a Polish automorphism group is tight, but its closed support need not be
compact and the group generated by that support need not be locally
compact.  More specifically, covariance gives **conjugation invariance**
of `kappa`; the compactness proof in the medial/interchange endpoint uses
the much stronger **right invariance** of a section law under every
displacement.  Right invariance plus a compact set of mass greater than
one half traps the whole displacement group in `C^(-1)C`; (5.5) supplies
no such trap.

Nor do the simultaneous codes of Lemma 1.1 supply it.  They approximate
each fixed finite observable in measure after its accuracy has been fixed.
They give no uniform weak-metric net for all `L_a`, no equicontinuity, and
no control of compositions of two decoder stages.  The decoder rule and
window may change at every target scale.  Thus total boundedness of
`ess supp(kappa)` cannot be read from causal approximation.

The two exact stresses of R-327 locate the unresolved conjunction.  Its
hard atomless equivariant Latin law has nonprecompact rows but positive
entropy; its mixing zero-entropy noncompact conjugation law lacks sharp
Latin evaluation.  Hence neither `sharp evaluation` nor `mixing plus zero
entropy` may be dropped, while their conjunction remains exactly the open
`ML_r` boundary.  Compact medial rectification requires the additional
interchange identity.  Expansive/shadowing conclusions require a continuous
topological model and uniform pseudo-orbit control, neither of which is
present in (0.1)--(0.2).

---

## 6. Block-code and information-cocycle interpretation

For every deletion chart in (1.2), changing the omitted role gives a
measure-preserving transition between two products of `r-1` role systems.
These transitions commute with time and satisfy the pair-groupoid
identities of chart changes.  They need not form an `S_r` action on one
chart: role permutation changes the joining law unless the symmetry in
Section 5 is separately proved.

For finite windows, Theorem 2.1 is the exact information cocycle carried by
such a chart transition.  A target block of entropy `M` which is nearly
transported through a finite complementary window charges at least
`M-o(M)` to `Delta` on the union of the two windows.  Since `Delta=o(L)` on
an interval of length `L`, no family of increasingly informative chart
transitions can have bounded information cost per physical unit.

This does not produce an autonomous finite-state cocycle.  The block code
used for target scale `k` may have a different radius and a different
finite rule at every `k`.  Composing two approximate parastrophes changes
both their input partitions and their errors.  Lemma 3.1 shows why merely
making the absolute error small does not close this refinement ladder: the
next full joint partition can have a still smaller atom floor.

In particular, none of the following is proved or used:

```text
the measurable divisions are finitary almost surely;
their coding radii have a common distribution or finite mean;
one sequence of block codes implements all parastrophes exactly;
the parastrophe section range is precompact;
the chart groupoid has a nontrivial finite quotient.                   (6.1)
```

Any one of the last two conclusions, together with the sharp evaluation
identities of R-327/R-336 and the extra closure law required in R-306,
would move toward the compact/finite endpoints.  The causal estimates here
do not supply them.

---

## 7. Exact strongest conclusion and reopen criterion

The terminal measurable-Latin package now yields

```text
all fixed finite parastrophes have simultaneous remote block codes;
successful finite recovery is paid for by the pure-top defect Delta;
recovery of M growing bits needs physical span omega(M);
at every common block scale, some orientation remains above the
  full-joint atom floor;
role symmetrization either assumes symmetry or creates a nonmixing bundle;
time normalizes aligned Latin translations but gives no compactness.
                                                               (7.1)
```

The following additional statements would close or materially advance the
endpoint.

1. Prove, for one nontrivial finite generating family, a common-scale bound

   ```text
   max_i c_i(n,n)<2p_n log 2                            (7.2)
   ```

   at some `n`.  Theorem 4.2 then gives an exact finite Latin factor and a
   contradiction.
2. Replace the smallest-atom threshold by a valid typical-set stability
   theorem whose exceptional mass is controlled under all parastrophes.
   Ordinary Shannon entropy does not provide such control.
3. Prove a genuine role-symmetric Latin shear action inside one mixing
   deletion chart and an origin-specific relation beyond the tautological
   finite coordinate permutations of Proposition 5.2.
4. Prove a common compact range for the actual sharp section fields, not
   merely for a finite type label or an arbitrary centralizer subgroup.

No item follows from qualitative mixing, zero entropy, remote-tail
determinism, or finite role permutations alone.  The general `ML_r`
assertion therefore remains open at the atomless infinite-memory boundary.

---

## 8. Quantifier, arity, and completion audit

1. Every decoder target and accuracy is fixed before its finite input
   window is chosen.  No moving block code is inserted into one use of
   mixing.
2. Lemma 1.1 uses exact whole-process measurability and the zero-entropy
   equality of each remote half-line with the complete role algebra.  It
   does not assert finitary coding.
3. Theorem 2.1 uses block error, not per-site error.  Fano's alphabet term
   is retained and must be `o(M_k)` before Corollary 2.2 is applied.
4. Proper independence is required for every proper complete-role family.
   Pairwise independence is not substituted when `r>3`.
5. The atom floor is the least positive atom of the **full joint** finite
   block law.  Marginal atom bounds do not control rare top-order atoms.
6. Lemma 3.1 discards null atoms before taking the minimum.  It is therefore
   valid on completed atomless standard spaces.
7. Exact same-scale division is obtained only when conditional ambiguity
   is literally zero.  Approximate divisions are not called finite Latin
   laws.
8. Lemma 4.1 is typed and valid for every `r>=3`; no reduction to a
   three-role grouping is made.
9. Coordinate permutations are centralizer elements only after the role
   systems and joining law are invariant under those permutations.  The
   finite parastrophe bundle otherwise has an invariant type label.
10. Proposition 5.2 is an exact mixing zero-entropy stress to the abstract
    finite-centralizer/tail argument.  It deliberately lacks sharp Latin
    evaluation and is not called an `ML_r` counterexample.
11. Translation covariance gives only conjugation invariance in a weak
    automorphism group.  No continuity, equicontinuity, expansiveness,
    shadowing, uniform decoder radius, or medial interchange is assumed.
12. No off-diagonal graph provenance, compactness theorem, random-priority
    construction, or finitary coding theorem is used in this note.

## 9. Status

The new proved results are the simultaneous remote approximation lemma,
the pure-top causal-span inequality (2.2)--(2.5), the joint-atom ambiguity
floor (3.3), the same-scale rigidity theorem (4.5)--(4.7), and the exact
parastrophe-bundle/finite-centralizer/translation-normalizer audit in
Section 5.

They do not prove or refute the general atomless mixing zero-entropy
measurable-Latin assertion.  They reduce every same-scale finite
standardization attempt to the explicit moving threshold `p_n` and show
why qualitative causal approximation and an abstract `S_r` centralizer do
not cross that threshold.
