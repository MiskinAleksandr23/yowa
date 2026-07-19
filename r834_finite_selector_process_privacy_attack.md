# R-834: finite selector privacy lifts through Latin sections, but rank two can hide a path bit

## 0. Verdict

**TWO POSITIVE FINITE-ALPHABET SUBCASES / EXACT DYNAMIC FIREWALL / RESIDUAL OPEN.**

Retain the zero-entropy attained finite-rank branch of R-823/R-830 and add
the hypothesis that the minimal coefficient fields have finite essential
ranges.  Write

```text
G(x)=g_(alpha(x)),             H(x)=h_(beta(x)),            (0.1)
```

where `alpha:X->A`, `beta:X->B` have finite alphabets, and put

```text
kappa(a,b)=g_a^*h_b.                                      (0.2)
```

For independent copies `Y,Z`, let

```text
I=(alpha(T^nY))_(n in Z),
J=(beta(T^nZ))_(n in Z),
K=(kappa(I_n,J_n))_(n in Z).                              (0.3)
```

R-830 complete-process privacy says that `K` is independent of `I` and of
`J`.  This report proves the following exact results.

1. Complete privacy is equivalent to a finite-window balanced-section
   ledger: for every finite `F subset Z`, every selector word `i` in the
   support of `Law(I_F)` pushes `Law(J_F)` through the coordinate section
   code to the same output law.  The dual statement holds for every `j`.
   Time-zero row/column balance is only the `|F|=1` member of this ledger.
2. If every row section `b->kappa(a,b)` is bijective, equality of output
   section laws **does** lift to invariance of the vector selector law under
   the corresponding relative pathwise permutations.  If the support of
   `I` contains enough single-site switch pairs to generate a transitive
   permutation group on `B`, then `J` must be iid uniform.  Hence

   ```text
   h(J)=log|B|>0,                                          (0.4)
   ```

   contradicting `h(T)=0`.  The column-bijective dual is identical.
3. A second positive subcase needs no switch-richness.  If `kappa` is
   isotopic to addition on a finite abelian group, complete privacy makes
   the three selector-process laws Haar measures on cosets of one common
   closed shift-invariant path subgroup.  Mixing and zero entropy force that
   subgroup to be trivial by the compact abelian theorem frozen in R-487;
   centered minimal coefficients then give a contradiction.
4. Neither conclusion follows for a noninjective incidence matrix.  For the
   rank-two balanced matrix of R-823, this report gives explicit period-eight
   selector processes of entropy zero for which `K` is independent of both
   **complete** selector paths, yet the relative pathwise row permutation
   does not preserve the law of `J`.  The two-to-one row code erases exactly
   the information needed for the lift.

The period-eight construction is ergodic but not mixing, and is not a
scalar-power graph cluster.  It is an exact dynamic firewall against the
formal implication

```text
finite range + complete section privacy
       => pathwise vector-law invariance.                              (0.5)
```

The remaining finite-selector gate is

### `G_finite-selector-coarse-mixing-rigidity`

For mixing zero-entropy selector factors and a noninjective balanced
incidence code such as the rank-two matrix below, prove that the complete
finite-window ledger forces positive entropy, an abelian/Haar sector, a
Latin refinement, or triviality.  R-834 proves this under bijective
switch-rich sections and under finite-abelian affine typing.  It does not
prove it for a general coarse rank-two code, close the attained branch, or
construct a graph-origin counterexample.

---

## 1. Exact finite-window form of complete process privacy

Let `P,Q,R` be the laws of `I,J,K` on `A^Z,B^Z,C^Z`, where `C` is the
finite range of `kappa`.  For finite `F subset Z` and `i in A^F`, define

```text
kappa_i:B^F->C^F,
(kappa_i(j))_n=kappa(i_n,j_n).                            (1.1)
```

Define `kappa^j:A^F->C^F` dually.

### Proposition 1.1 (selector-path section ledger)

The process `K` is independent of the complete process `I` if and only if
for every finite `F` and every `i in supp(P_F)`,

```text
(kappa_i)_*Q_F=R_F.                                      (1.2)
```

It is independent of the complete process `J` if and only if, for every
`j in supp(Q_F)`,

```text
(kappa^j)_*P_F=R_F.                                      (1.3)
```

**Proof.**  Conditional on the whole path `I=i`, the randomness in `K_F`
comes only from the independent path `J`, and its law is
`(kappa_(i|F))_*Q_F`.  Independence makes this conditional law equal to
`R_F`, proving necessity.  Conversely, (1.2) makes the conditional law of
every finite output window constant given the complete `I` path.  Cylinder
sets generate `C^Z`, so a monotone-class argument gives independence of the
two complete processes.  The proof of (1.3) is symmetric.  `QED`

Because the alphabets are finite, `supp(P_F)` means exactly the words of
positive probability.  No almost-everywhere selection ambiguity remains.
The full statement contains arbitrarily long temporal correlations.  A
balanced incidence matrix at time zero asserts only (1.2)--(1.3) for
singletons and cannot replace the complete ledger.

---

## 2. Bijective sections turn privacy into pathwise permutation invariance

Assume in this section that every row map

```text
kappa_a:B->C,             kappa_a(b)=kappa(a,b),           (2.1)
```

is bijective.  Fix `a_0 in A`; identify `C` with `B` through
`kappa_(a_0)`, and put

```text
pi_a=kappa_(a_0)^(-1) o kappa_a in Sym(B).                (2.2)
```

For a word `i in A^F`, let `Pi_i` act on `B^F` coordinatewise by
`(Pi_i j)_n=pi_(i_n)j_n`.

### Lemma 2.1 (the Latin lift)

If (1.2) holds, then for any `i,i' in supp(P_F)`,

```text
(Pi_(i')^(-1) Pi_i)_*Q_F=Q_F.                             (2.3)
```

**Proof.**  Coordinatewise application of the fixed bijection
`kappa_(a_0)` gives

```text
kappa_i=kappa_(a_0)^F o Pi_i.                             (2.4)
```

Equality of the two output laws in (1.2), followed by the inverse fixed
bijection and then by `Pi_(i')^(-1)`, gives (2.3).  `QED`

The injectivity in (2.1) is exactly what allows cancellation of the output
code.  It is not a cosmetic Latin assumption.

To turn (2.3) into entropy, use the topological support of `P` in `A^Z`.
Call a set `S subset Sym(B)` **realized by single-site switches** if for
every `gamma in S` there are `i,i' in supp(P)` which agree at every
coordinate except zero and obey

```text
gamma=pi_(i'_0)^(-1)pi_(i_0).                            (2.5)
```

### Theorem 2.2 (transitive switch-rich Latin sections force iid entropy)

Suppose the row sections are bijective, (1.2) holds, and a single-site
switch set `S` generates a group `Gamma<=Sym(B)` which acts transitively on
`B`.  Then `Q` is the iid uniform law on `B^Z`.  In particular, if
`|B|>=2`, this is impossible when `J` is a factor of a zero-entropy system.

**Proof.**  Shift the support pair in (2.5) to any site `n`.  Restricting
the two support paths to an arbitrary finite window `F` containing `n`
gives two positive-probability words to which Lemma 2.1 applies.  They agree
off `n`, so `Q_F` is invariant under `gamma` acting only at coordinate `n`.
Composing these invariances shows that `Q_F` is invariant under `Gamma^F`.
Transitivity of `Gamma` makes the product action transitive on `B^F`; hence
`Q_F` is uniform on all of `B^F`.  This holds for every finite `F`, so `Q`
is iid uniform and has entropy `log|B|`.  Entropy cannot increase under a
factor map, contradicting `h(T)=0`.  `QED`

The column-bijective theorem follows after exchanging `I` and `J`.  One may
also replace transitivity by an orbit ledger; independent group actions
then make the selector conditionally uniform at each site inside its orbit.
The clean transitive version is the exact positive subcase used here.

Mixing alone does not imply the single-site support property.  A mixing
measure can live on a symbolic support with no homoclinic pair differing at
one coordinate.  Thus Theorem 2.2 does not silently settle the unrestricted
finite-selector branch.

---

## 3. Finite abelian affine sections give a Haar path factor

There is a different positive route when the whole incidence operation has
group typing.  Suppose there is a finite abelian group `L` and bijections
`a:A->L`, `b:B->L`, `c:C->L` such that

```text
c(kappa(i,j))=a(i)+b(j).                                  (3.1)
```

Apply these bijections coordinatewise to the processes and write the new
path variables as bold `A,B,C` in the compact abelian group `L^Z`.  Then

```text
bold C=bold A+bold B,                                     (3.2)
```

and complete privacy says that the three laws are pairwise independent.

The common Haar-coset lemma proved in R-823 applies verbatim in `L^Z`:
there are a closed subgroup `M<=L^Z` and three cosets such that the laws of
bold `A,B,C` are Haar measures on those cosets.  Stationarity makes `M`
shift invariant.  Each selector process is a factor of `T`, so the affine
coset shifts are mixing and have entropy zero.  Taking the difference of
two independent copies of one coset gives the linear Haar shift on `M` as
a mixing zero-entropy factor.

R-487's compact abelian entropy theorem forces `M` to be trivial.  The
selector path laws are then point masses; stationarity makes their paths
constant.  In the minimal top-tensor presentation this would make every
component of one finite coefficient field constant, and centering makes it
zero.  Thus a nonzero attained decoder cannot satisfy (3.1).

This theorem includes finite abelian addition and every coordinatewise
isotope obtained by the three bijections in (3.1).  It does not classify a
general finite quasigroup, and a noninjective rank-two incidence matrix is
not of this type.

---

## 4. Exact rank-two zero-entropy process firewall

Return to the balanced rank-two matrix from R-823,

```text
B=
 [ 1  1 -1 -1
  -1  1  1 -1
  -1 -1  1  1
   1 -1 -1  1 ].                                         (4.1)
```

Equivalently, on `Z/4Z`,

```text
B(i,j)=s(j-i),             s=(1,1,-1,-1).                 (4.2)
```

Every row and column is balanced and `rank(B)=2`, but every row section has
two-point fibers.  It therefore fails the cancellation used in Lemma 2.1.

The failure persists at the complete process level.  Let

```text
u=(1,1,0,2,3,3,2,0),
w=(3,0,2,1,1,2,0,3)                                     (4.3)
```

be period-eight words in `Z/4Z`.  Choose independent uniform phases
`R,S in Z/8Z` and define the stationary selector paths

```text
I_n=u_(n+R),               J_n=w_(n+S),
K_n=B(I_n,J_n).                                            (4.4)
```

Indices in (4.4) are modulo eight.  Both words are primitive, and each
symbol of `Z/4Z` occurs twice, so `I_0,J_0` are uniform.  Conditional on any
one of the eight `I` phases, the law of the complete `K` path is the same
multiset:

```text
(--------) twice,       (++++++++) twice,
(-++--++-) once,        (++--++--) once,
(+--++--+) once,        (--++--++) once.                 (4.5)
```

The identical multiset occurs conditional on every `J` phase.  Hence `K`
is independent of the complete path `I` and of the complete path `J`, not
merely of their time-zero coordinates.

Nevertheless the vector-law lift is false.  In (4.2) the row permutation
is `pi_i(j)=j-i`.  Compare phase zero and phase one of the `I` path.  Their
relative pathwise permutation adds

```text
rho=(0,3,2,1,0,3,2,1)                                   (4.6)
```

to a `J` path.  Applying it to the phase-one shift of `w` gives

```text
(0,2,1,1,2,0,3,3)+rho
 =(0,1,3,2,2,3,1,0),                                    (4.7)
```

which is not a cyclic shift of `w`.  Thus the transformation in (4.6)
does not preserve `Law(J)`, even though the two corresponding output
section laws are equal by (4.5).  The coarse map `s^Z` has erased the
distinction.

The two selector systems in (4.4) are transitive eight-cycles.  They are
ergodic and have entropy zero, but their eighth powers are the identity, so
they are not mixing.  The construction is not claimed to satisfy the
one-`T` scalar-power graph origin, the attained row equations, or the mixing
hypothesis.  It is a dynamic noninjectivity firewall, not a counterexample
to the theorem.

For comparison, iid uniform selector paths also satisfy complete privacy
for (4.1), but have positive entropy.  The examples mark the two easy ends:
fresh coordinate randomness gives entropy, while global periodic structure
gives a compact nonmixing factor.  Excluding every mixing zero-entropy
coarse-code process between these ends is precisely the residual gate.

---

## 5. Relation to the attained graph problem

Finite coefficient range gives a genuine finite-alphabet factor of `T`,
but it does not make the decoded process equal to either selector process.
Even a zero-window code reconstructs only the output factor `K`; the
same-process finite-width PIJ theorem from R-487 therefore does not apply
without additional identification of the three process laws.

Theorem 2.2 wins when injective sections and selector-support switches turn
privacy into independent coordinate symmetries.  Section 3 wins when the
operation already descends to a compact abelian path group.  Matrix (4.1)
evades both mechanisms:

```text
four selector values --two-to-one row--> one output sign.                 (5.1)
```

Complete output moments see the sign path, not the hidden point in each
two-element fiber.  Recovering that hidden selector information from the
literal moving graph identities would be an origin-sensitive strengthening,
not a consequence of finite-alphabet disintegration.

---

## 6. Scope ledger

### Proved here

1. Complete finite-selector privacy is exactly the all-window section
   ledger (1.2)--(1.3).
2. Bijective row sections lift equal output laws to relative pathwise
   permutation invariance of the full selector law.
3. Transitive single-site switch richness forces an iid uniform selector
   process and positive entropy.
4. Finite-abelian affine incidence forces a common Haar-coset path law and
   is incompatible with mixing zero entropy.
5. The rank-two matrix (4.1) admits exact entropy-zero complete-process
   privacy without the vector-law lift.

### Not proved here

1. `G_finite-selector-coarse-mixing-rigidity` for a general noninjective
   balanced incidence matrix under mixing and zero entropy.
2. That mixing supplies single-site switch pairs, a Latin refinement, or a
   compact group action.
3. Exclusion of the full rank-at-least-two attained branch, moving-graph
   identifiability, threefold/multiple mixing, or productness.
4. A mixing zero-entropy or separated scalar-power graph counterexample.

Thus finite ranges make the open step combinatorial and process-theoretic,
but do not remove it: injective sections can be cancelled and are rigid;
coarse rank-two sections can conceal a complete selector-path degree of
freedom.
