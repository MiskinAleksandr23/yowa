# R-841: hostile audit of finite-selector process privacy

## 0. Verdict

**ACCEPTED UNCHANGED / FULL-PATH CONDITIONING, LATIN ENTROPY, HAAR SCOPE,
AND THE PERIOD-EIGHT FIREWALL ALL PASS.**

R-834 is a conditional finite-alphabet theorem plus a narrowly scoped
dynamic firewall.  It does not claim that mixing supplies homoclinic
single-site switches, that a two-to-one incidence code has a Latin lift, or
that its periodic example has scalar-power graph origin.  The hostile audit
found no required primary repair.

The main typing conclusions are:

```text
complete selector privacy
  <=> every finite section pushforward is constant on supported words;

bijective sections + actual full-support single-site switch pairs
  => independent transitive coordinate actions => iid uniform entropy;

finite-abelian isotopy
  => the R-823 common Haar-coset lemma applies on the whole path group;

the period-eight rank-two law
  => exact both-sided complete-path privacy but no relative vector-law lift.
```

The remaining statement is still

### `G_finite-selector-coarse-mixing-rigidity`

for a mixing zero-entropy selector factor and a noninjective balanced code.
Neither R-834 nor this audit proves it, closes the attained finite-rank
branch, proves multiple mixing, or constructs a graph-origin counterexample.

---

## 1. Frozen provenance

The audited bundle is frozen by
`finite_selector_process_privacy_r834.sha256`:

```text
aebd6b8a4239914460136b12046cccf3bb3d633370d7e94b375fbce906b70052
  r834_finite_selector_process_privacy_attack.md

58243a35d3deb5c35720f39346125dd8657f49563e9bb35b6c6c57a95d427eda
  verify_r834_finite_selector_process_privacy_attack.py
```

The manifest has SHA-256

```text
7dd07c18c0a2eaf805d7b62519304850032e98a6aa7fcff298a9feb9d23a44c1.
```

The primary also pins the relevant R-823, repaired/audited R-830, and R-487
artifacts.  R-841 did not edit any primary artifact.

---

## 2. Complete privacy really is the all-window section ledger

Under `mu^2`, the complete selector paths

```text
I=(alpha(T^nY))_n,             J=(beta(T^nZ))_n           (2.1)
```

are independent random variables in the finite-alphabet path spaces.  For
a finite time set `F`,

```text
K_F=kappa_(I_F)(J_F).                                    (2.2)
```

Consequently the regular conditional law is the literal finite formula

```text
Law(K_F | sigma(I))
   =(kappa_(I_F))_* Q_F.                                 (2.3)
```

It depends on the whole conditioning path only through `I_F`; no temporal
independence inside `I` or `J` is assumed.  Since the alphabets are finite,
every word in `supp(P_F)` is a positive-probability atom.  Thus

```text
K independent of I
 <=> (kappa_i)_*Q_F=R_F
     for every finite F and every i in supp(P_F).         (2.4)
```

Necessity follows by conditioning (2.3) on `I_F=i`.
Conversely (2.4) makes every output cylinder conditionally constant given
the complete `I` path.  A monotone-class argument first gives independence
of every output cylinder from `sigma(I)` and then independence of the two
complete processes.  The column statement is identical.

This argument uses independence of the two full input paths, which comes
from the product `(y,z)` marginal in R-823/R-830.  It would be false for
arbitrary correlated selector paths merely having independent time-zero
coordinates.  R-834 has the required full-path independence.

The all-window quantifier is essential.  Singleton row and column balance
only fixes `Law(K_0|I_0)` and `Law(K_0|J_0)`; it says nothing about temporal
words in `K_F`.  The period-eight example audits exactly this stronger
level rather than inferring it from its balanced matrix.

---

## 3. Latin cancellation and the single-site entropy theorem

Assume each row section `kappa_a:B->C` is bijective.  With a base row
`a_0`, define

```text
pi_a=kappa_(a_0)^(-1) o kappa_a.                         (3.1)
```

For a supported selector word `i`, its section code factors as

```text
kappa_i=kappa_(a_0)^F o Pi_i,                            (3.2)
```

where `Pi_i` applies `pi_(i_n)` independently at each coordinate.  Equality
of two output pushforwards may therefore be cancelled by the fixed
bijection `kappa_(a_0)^F`, giving

```text
(Pi_(i')^(-1)Pi_i)_*Q_F=Q_F.                            (3.3)
```

Both injectivity and surjectivity are correctly typed.  Without
injectivity, equality after a coarse output map cannot be cancelled.  The
period-eight example exploits exactly this failure.

R-834's switch-rich hypothesis is also strong enough and no stronger than
advertised.  A pair `i,i'` belongs to the **topological support of the full
path law**, agrees at every coordinate except zero, and realizes a relative
permutation `gamma`.  Therefore every finite restriction of either path
has positive probability.  Shift stationarity moves the switch to any
site `n`.  Applying (3.3) on an arbitrary finite `F` shows that `Q_F` is
invariant under `gamma` at that site and the identity elsewhere.

If the realized switches generate a transitive group `Gamma<=Sym(B)`,
composition gives invariance under the product action `Gamma^F`.  This
action is transitive on `B^F`, so the only invariant probability is uniform:

```text
Q_F=uniform(B^F)                         for every F.      (3.4)
```

The compatible finite marginals are exactly the iid uniform process, whose
entropy is `log|B|`.  Since `J` is a factor of the zero-entropy system, this
is impossible for `|B|>=2`.

Mixing does not manufacture the hypothesis.  There are mixing subshifts
whose topological supports contain no pair differing at one site.  The
primary states this explicitly, so Theorem 2.2 is not used to close the
coarse or unrestricted branch.

---

## 4. Finite-abelian Haar-coset import is legitimate

Suppose the incidence operation is isotopic through three bijections to
addition in a finite abelian group `L`.  Coordinatewise application puts
the complete selector paths in the compact metrizable abelian group
`L^Z` and gives

```text
bold C=bold A+bold B.                                    (4.1)
```

The paths `bold A,bold B` are independent because the remote input
processes are independent.  Complete output privacy makes `bold C`
independent of each input.  Thus the hypotheses of R-823 Lemma 4.1 are met
on the **whole path group**, not just at time zero: independent `A,B`,
their sum `C`, and pairwise independence of `A,B,C`.

That lemma yields a common closed subgroup `M<=L^Z` and Haar laws on three
cosets.  The subgroup is the translation stabilizer of any one of the laws,
so stationarity under the path shift makes `M` shift invariant and makes
the relevant cosets invariant as affine systems.

Every selector path law is a factor law of `T`; the decoded output law is
the `f`-process law from R-823.  Hence the affine coset systems are mixing
and have zero entropy.  Take two independent copies of one coset process.
Their difference is Haar on `M`, and the difference map intertwines the
two affine shifts with the linear shift on `M`.  The product of two mixing
zero-entropy factors remains mixing and zero entropy, so the Haar shift on
`M` has both properties.

The R-487 theorem used here has exactly this scope: a nontrivial compact
metrizable abelian Haar automorphism cannot be both mixing and zero entropy.
The shift restricted to the closed invariant subgroup `M` is a continuous
group automorphism.  Therefore `M` is trivial.

When `M` is trivial, stationarity makes each point-mass path shift-fixed,
hence constant in time.  In particular one finite coefficient field is
constant almost surely; every component was centered, so the field is zero,
contradicting minimality of the nonzero Schmidt presentation.  No theorem
about nonabelian compact groups or general quasigroups is imported.  Thus
Section 3 uses both R-823 and R-487 within their frozen scope.

---

## 5. Exact period-eight rank-two firewall

Let

```text
B(i,j)=s(j-i),        s=(1,1,-1,-1),       i,j in Z/4Z, (5.1)
```

and take the primitive period-eight words

```text
u=(1,1,0,2,3,3,2,0),
w=(3,0,2,1,1,2,0,3).                                   (5.2)
```

Uniform independent phases `R,S in Z/8Z` give complete paths
`I=shift^R u`, `J=shift^S w`.  Primitivity makes each path identify its
phase, and phase independence makes `I,J` independent as complete paths.

Exact enumeration gives, conditional on **every** `I` phase, the same
multiset of eight output paths:

```text
--------                         multiplicity 2,
++++++++                         multiplicity 2,
-++--++-, ++--++--,
+--++--+, --++--++              multiplicity 1 each.     (5.3)
```

The same multiset, with the same multiplicities, occurs conditional on
every `J` phase.  Therefore the joint laws factor on the finite complete
path spaces:

```text
Law(I,K)=Law(I) tensor Law(K),
Law(J,K)=Law(J) tensor Law(K).                           (5.4)
```

This is stronger than checking all finite windows and proves both-sided
complete privacy directly.  The matrix has balanced rows and columns and
real rank two.

The natural row permutation is `pi_i(j)=j-i`, for which
`B(i,j)=B(0,pi_i(j))`.  Between phases zero and one of `u`, the relative
coordinatewise permutation adds

```text
rho=(0,3,2,1,0,3,2,1).                                  (5.5)
```

It sends the phase-one shift of `w` to

```text
(0,1,3,2,2,3,1,0),                                      (5.6)
```

which is not in the eight-path cyclic orbit of `w`.  Thus this relative
permutation does not preserve `Law(J)`, even though the corresponding
coarse sign-output laws agree.  Because a row has two-point fibers, the
output map has erased the distinction and cannot be cancelled.

The failure of this natural lift is exactly the negation being tested.  It
does not say that no arbitrary permutation of the hidden fibers happens to
preserve some marginal; R-834 needs no such stronger assertion.

The selector shifts are transitive permutations of eight atoms.  They are
ergodic and entropy zero, but their eighth powers are the identity, so they
are not mixing.  The construction is not an attained scalar-power graph
cluster and is not claimed to share the one-`T` origin.  It refutes only

```text
finite range + complete coarse output privacy
  => cancellation to the corresponding pathwise selector permutation.  (5.7)
```

It is therefore a valid dynamic firewall and not a counterexample to the
theorem.

---

## 6. Final audit ledger

```text
full input paths I,J are independent under the product remote marginal; PASS

all-window section ledger iff complete output privacy;             PASS

Latin relative-permutation cancellation;                           PASS

single-site support switches + transitivity => iid uniform law;    PASS

entropy contradiction uses only factor monotonicity;               PASS

finite-abelian path typing meets R-823 Haar-coset hypotheses;       PASS

R-487 is applied only to a compact abelian Haar automorphism;       PASS

period-eight words are primitive and uniform at time zero;         PASS

period-eight output multiset is row- and column-independent;       PASS

both-sided complete-path privacy;                                  PASS

relative natural row permutation fails to preserve Law(J);        PASS

period-eight firewall is mixing;                                   FALSE

period-eight firewall has scalar-power graph origin;               FALSE

general noninjective mixing zero-entropy rigidity;                  OPEN

finite-selector attained branch excluded;                          OPEN

multiple mixing theorem;                                           OPEN

graph-origin counterexample;                                       NONE.
```

R-834 is accepted unchanged.  Its two positive theorems are correctly
conditional, its imports are properly scoped, and its firewall isolates
exactly the information lost by a noninjective rank-two section code.
