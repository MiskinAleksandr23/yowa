# Independent hostile audit of R-695 — positive-mass cocycle rigidity

## 0. Verdict

```text
CENTRAL CLASSIFICATION:  ACCEPTED
SIGNED / VECTOR SCOPE:   ACCEPTED
UNIFORM TARGET LAW:      ACCEPTED
AFFINE-RANK-ONE STRESS:  ACCEPTED
READER NO-GO:            ACCEPTED ONLY IN THE EXPLICITLY LISTED ARCHITECTURES
UNIVERSAL MIXING CLAIM:  NOT PROVED, AND R-695 CORRECTLY SAYS SO
```

I found no theorem-level defect in the main R-695 result.  For a measurable
`Z^s`-valued cocycle over one invertible mixing `Z`-action, a positive exact
atom along any signed escaping sequence does force a vector homomorphism plus
one measurable vector coboundary.  The endpoint-difference asymptotic is
uniform in a moving target, and a fixed positive atom therefore has only
finitely many offsets from the homomorphic drift.  Bundling simultaneous
tracks before applying the theorem is legitimate and gives the asserted
affine-rank-one target geometry.

There are two scope guards, neither fatal because Sections 4 and 10 of the
primary report already state the precise version.

1. The sentence in Section 0 that “arbitrary separated rows do not have this
   form” must mean that a general arbitrary row **need not** have the form.
   It cannot mean every separated row: `(0,m,2m)` is separated and affine rank
   one.  The displayed signed polynomial family is a correct counterfamily to
   a compiler promised for all separated rows.
2. “The positive-mass cocycle compiler is closed” is an architecture-specific
   no-go.  The report rules out the exact-atom/common-clock compiler together
   with the compact/profinite, fixed orthogonal countable-label,
   independent-product, and actual-graph readers it analyzes.  It does not
   rule out every conceivable non-graph fixed mixing reader.  Section 10
   explicitly lists that case as unproved.

The branch is therefore a rigorous no-go and classification lemma, not a
proof of the unrestricted twofold-to-all-orders implication.

---

## 1. Frozen inputs and independent source check

The audited primary artifacts were

```text
positive_mass_cocycle_r695.md
  SHA256 5d76f025075f5abe745ef11533f65b37c1216b2d1cbd663f81ba53d999e0b728

verify_r695_positive_mass_cocycle.py
  SHA256 803df17deb7614ed18c54c0e6b2b30d76c18156c2be155338cd81ae56c6205da
  LEDGER_SHA256 dbad715778071f62dc93934d4f3bc9f4b4158fa819debf6783473e92e50a6b45
```

Both primary files match `positive_mass_cocycle_r695.sha256`, and the primary
checker passes from a clean invocation.

I independently downloaded the official IMPAN PDF of Klaus Schmidt,
*Dispersing cocycles and mixing flows under functions*, Fundamenta
Mathematicae 173 (2002), 191--199, DOI `10.4064/fm173-2-6`:

```text
https://www.impan.pl/shop/en/publication/transaction/download/product/88373
downloaded PDF SHA256
ce6d371d8a99bb37bdd23c7c1093099120d1d86df0639842fde36e83e3746dcc
```

The official article page is

```text
https://www.impan.pl/en/publishing-house/journals-and-series/fundamenta-mathematicae/all/173/2/88373/dispersing-cocycles-and-mixing-flows-under-functions
```

The source comparison is as follows.

| Source item | Exact role in R-695 | Audit |
|---|---|---|
| Definition 1.1 and (1.4), pp. 192--193 | Dispersion is uniform decay over translated compact sets as the group element leaves finite sets | Match |
| Theorem 1.2, p. 193 | For a mixing p.m.p. action of a countable abelian group and an lcsc abelian target, nondispersion is equivalent to triviality after quotient by a compact subgroup | Match |
| Proposition 1.3, p. 193 | Weak mixing plus graph-joining convergence and one fixed positive amount of mass in a translated compact fiber imply the same quotient-trivial conclusion | Match |
| Cohomology convention (1.1), pp. 191--192 | `c(g,x)=c'(g,x)+b(T^g x)-b(x)` | The sign in R-695 is correct |

No integrability, boundedness of the generator, probability-one atom, or
higher-order mixing assumption occurs in this application.

---

## 2. Exact specialization to `G=Z`, `A=Z^s`

Let `C(n,omega)=A_n(omega)`.  A hypothesis

```text
nu{A_(q_m)=b_m} >= delta,             |q_m| -> infinity,
```

is Proposition 1.3(2) with compact set `{0}`, center `alpha_m=b_m`, and
`epsilon=delta`.  Mixing of `R` gives

```text
(R^(q_m) times Id)_* nu_Delta -> nu times nu
```

for every sequence with `|q_m|->infinity`, including one alternating between
positive and negative integers.  It also gives the weak mixing required in
Proposition 1.3.  Equivalently, the same atom sequence directly violates
Theorem 1.2's dispersion condition.

The discrete group `Z^s` is locally compact and second countable.  A compact
subset of a discrete group is finite; a finite subgroup of torsion-free
`Z^s` is `{0}`.  Thus Schmidt's possible compact subgroup vanishes.  Finally,
every homomorphism `Z -> Z^s` is `n |-> n c`.  The exact conclusion is

```text
A_n(omega)=n c+f(R^n omega)-f(omega).
```

This validates the forward implication of Theorem A in the primary report.
For the converse, mixing of the countable endpoint partition gives

```text
nu{f o R^n=f} -> sum_z p(z)^2 > 0.
```

The final quantity is positive because a probability distribution on a
countable set has at least one positive atom.  Hence the equivalence, not
only the forward rigidity statement, is correct.

---

## 3. Bilateral sign audit

With the primary convention

```text
A_n=-sum_(j=n)^(-1) a o R^j,            n<0,
```

and `a=c+f o R-f`, write `n=-k<0`.  Direct telescoping gives

```text
A_(-k)
 =-[k c+f-f o R^(-k)]
 =-k c+f o R^(-k)-f
 =n c+f o R^n-f.
```

Thus neither inversion of `R` nor replacement of `c` by `-c` is needed.
The cocycle identity and the boundary identity used on graph joinings also
hold for all signed integers.  The independent checker exhausts this formula
for three cyclic algebra models, many base points, vector drifts, and signed
times spanning several windings.

---

## 4. Uniform-in-target endpoint law

Set `p(z)=nu{f=z}` and let `J_n(u,v)` be the joint law of
`(f,f o R^n)`.  Mixing gives cellwise convergence

```text
J_n(u,v) -> p(u)p(v).
```

The primary report correctly upgrades this to `ell_1`: choose finite `K`
carrying all but `epsilon` of `p`; both coordinates of `J_n` have the fixed
marginal `p`, so the mass of both `J_n` and `p times p` outside `K times K`
is uniformly small.  Convergence on the finite square handles the remainder.
No uniform mixing theorem for a moving partition is being assumed.

Pushforward under `(u,v)|->v-u` contracts total variation.  Therefore

```text
sup_d |nu{f o R^n-f=d}-kappa(d)| -> 0,
kappa(d)=sum_z p(z)p(z+d).
```

Substitution `d=b-nc` makes this uniform over every moving target `b`.  This
also works for `n->-infinity`, since invertible mixing is bilateral.

If `nu{A_(q_m)=b_m}>=delta`, uniformity yields

```text
kappa(b_m-q_m c) >= delta/2
```

eventually.  Since `kappa` is one probability mass function, the set of
atoms at least `delta/2` is finite (indeed it has size at most `2/delta`).
An infinite pigeonhole subsequence fixes one offset `d`.  The finite-offset
claim is therefore exact, not a pointwise-limit/subsequence interchange.

---

## 5. Simultaneous tracks and affine rank one

The vector step is valid under the hypothesis actually written in R-695:
there must be **one joint event** of mass at least `delta` on which all track
equalities hold.  Bundling the generators gives one cocycle with target
group `Z^r`; applying the theorem once supplies one vector drift, one vector
transfer, and one joint difference law.  Separate positive atoms in each
coordinate would not suffice, but the primary report does not make that
mistake.

After a subsequence fixes the finite role permutation and the finite offset,
subtracting two target coordinates gives

```text
n_(sigma(i))(m)-n_(sigma(j))(m)
 =q_m(c_i-c_j)+(d_i-d_j).
```

For a pairwise-separated row, equal slopes are impossible because they would
leave the corresponding difference constant on this subsequence.

For the signed polynomial stress

```text
(0,-m,m^2,-m^3,...,(-1)^(r-1)m^(r-1)),    r>=3,
```

the nonconstant coefficient vectors of the anchored differences have rank
`r-1`, for every anchor and role permutation.  In contrast, eliminating one
scalar sequence `q_m` from two affine target equations forces every pair of
coefficient vectors to be proportional: after multiplying by the two
integer slope differences, their cross-difference is constant at infinitely
many unbounded integers and hence is a constant polynomial.  Rank would be
at most one.  Since `r-1>=2`, the contradiction is valid for all `r>=3`, all
signs, all common translations, all role permutations, and every infinite
subsequence.

This proves that not every separated arithmetic row is programmable by the
architecture.  It does not say that no separated row is programmable, nor
that the displayed row occurs as a genuine bad mixing row.

---

## 6. Reader and common-source scope

The scalar gauge sign is correct:

```text
(omega,x) |-> (omega,T^(-f(omega))x)
```

changes the fiber exponent `c+f o R-f` to `c`.  Thus the skew is conjugate
to `R times T^c`; for a nontrivial mixing fiber it is mixing when `c!=0` and
has an identity factor when `c=0`.  A persistent compact character of the
cocycle therefore does not by itself prove that a mixing integer-fiber skew
is nonmixing.  The constant-cocycle stress in the primary report correctly
exposes that distinction.

For an actual common-source graph bundle, equality of conditional graph
measures forces equality of every relative power.  A nontrivial mixing
transformation is aperiodic, so two different relative integers cannot give
the same off-diagonal graph joining.  Invariance consequently gives

```text
a_i-a_j=(Q_i-Q_j) o R-(Q_i-Q_j).
```

Combining this with vector constant-plus-coboundary form would make
`c_i-c_j` an integer coboundary.  Endpoint differences of a fixed
probability-distributed transfer are uniformly tight, while the sums of a
nonzero constant drift escape, so `c_i=c_j`.  This is incompatible with the
distinct slopes required for a separated affine program.  The actual-graph
no-go is sound.

The compact/profinite and fixed orthogonal countable-label discussions are
also sound within their stated models: residues do not identify an exact
integer displacement, and fixed square-summable weights vanish along
distinct escaping labels.  These arguments are not an exhaustion theorem
for arbitrary joining-valued or nonorthogonal readers.  R-695 appropriately
leaves a non-graph fixed mixing reader open in Section 10.

---

## 7. Logical frontier

The audited implications are

```text
positive joint exact cocycle atom on a common signed clock
  => vector homomorphism plus measurable coboundary
  => finite-offset affine-rank-one targets.
```

What is absent is the converse compiler from an arbitrary least-bad
off-diagonal row to such a cocycle and reader.  In particular, R-695 proves
neither that every genuine bad row is affine rank one nor that genuine bad
rows do not exist.  Its conclusion is therefore compatible with either
truth value of the universal multiple-mixing question.  Registry entries
should preserve this exact no-go scope.

---

## 8. Independent reproducibility

Run

```bash
python3 -m py_compile verify_audit_r695_positive_mass_cocycle.py
python3 verify_audit_r695_positive_mass_cocycle.py
```

The checker is independent of the primary checker and uses only exact
integer/rational arithmetic from the Python standard library.  It verifies
bilateral vector telescoping, the vector endpoint-difference profile and
moving targets, finite heavy offsets, the joint-versus-coordinate
distinction, signed polynomial rank for every anchor through `r=8` and every
permutation through `r=7`, actual-graph relative telescoping, and nonzero
drift escape.  Its frozen output is

```text
R-695 independent audit checks: PASS
LEDGER_SHA256 20e050553595b9f3fb46aa6e71b661226e77b622a0773f1ad7c2e2cdcb2f9211
```

The checker SHA256 is

```text
62743eaa5da9b8c5f3c553c93631558b27a6359060924339cf0c03bc5513f2b2
```
