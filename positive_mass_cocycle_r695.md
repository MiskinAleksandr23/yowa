# R-695 — Positive-mass integer cocycles are affine coboundaries, and the fixed-reader route closes

## 0. Scope and verdict

Let `(Omega,nu,R)` be an invertible mixing probability system, let

```text
a:Omega -> Z^s
```

be measurable, and let `A_n` be its bilateral cocycle sums.  The proposed
order-descent route asks for escaping clock times `q_m`, deterministic target
vectors `b_m`, and events of one fixed positive mass on which

```text
A_(q_m)=b_m.                                             (0.1)
```

The positive-mass question has a complete answer.

### Theorem A (exact positive-concentration classification)

The following are equivalent.

1. There are `|q_m|->infinity`, `b_m in Z^s`, and `delta>0` such that

   ```text
   nu{A_(q_m)=b_m} >= delta                              (0.2)
   ```

   for every `m` after taking a subsequence.
2. There are one vector `c in Z^s` and one measurable
   `f:Omega->Z^s` such that

   ```text
   a=c+f o R-f,                                         (0.3)
   A_n=n c+f o R^n-f        for every signed n.          (0.4)
   ```

This is the discrete specialization of Klaus Schmidt's dispersing-cocycle
theorem.  Sections 1--2 give the exact hypothesis dictionary and a
specialized proof ledger, including the nontrivial cohomological descent.

The conclusion is sharp.  Positive mass does **not** force `a` itself to be
constant: a nonconstant integer transfer `f` in (0.3) gives

```text
nu{A_n=n c} -> sum_z nu(f=z)^2 >0.                       (0.5)
```

It does, however, force much more structure than a finite mixture.  If `p`
is the law of `f` and

```text
kappa(d)=sum_(z in Z^s) p(z)p(z+d),                     (0.6)
```

then, uniformly over every moving `b in Z^s`,

```text
nu{A_n=b}=kappa(b-nc)+o(1),       |n|->infinity.         (0.7)
```

Consequently (0.2) forces

```text
b_m=q_m c+d_m                                           (0.8)
```

with `d_m` in one fixed finite set; on a further subsequence `d_m=d` is
constant.  For simultaneous tracks this is a vector statement, not a
coordinatewise heuristic.

Modulo a common translation and a fixed role permutation, every programmable
row is therefore affine rank one:

```text
n_(sigma(i))(m)-n_(sigma(j))(m)
 =q_m(c_i-c_j)+(d_i-d_j).                               (0.9)
```

Arbitrary separated rows do not have this form.  The signed/interlaced rows

```text
(0,-m,m^2,-m^3,...,(-1)^(r-1)m^(r-1)),    r>=3,         (0.10)
```

fail (0.9) after every common translation, role permutation, and
subsequence.

There are then two independent reader obstructions.

* A compact or profinite reader retains only congruence information and its
  character extension is not mixing.  It cannot identify an exact integer
  displacement.
* A countable exact reader has vanishing atom/`ell_2` weight along escaping
  labels.  An independent-product skew can be mixing, but it destroys the
  common-source diagonal needed for the original `r`-point coefficient.
  An invariant bundle of actual common-source graphs forces all relative
  cocycles to be coboundaries and hence forbids the distinct drifts required
  by a separated row.

Thus the positive-mass cocycle compiler is closed.  This does **not** prove
the universal twofold-to-all-orders implication: a bad off-diagonal row has
not been shown to generate the cocycle architecture (0.1), and the theorem
here says that an arbitrary row generally cannot do so.

---

## 1. Bilateral conventions and the imported theorem

For every `n in Z`, put

```text
A_n(omega)= sum_(j=0)^(n-1) a(R^j omega),              n>0,
A_0=0,
A_n(omega)=-sum_(j=n)^(-1) a(R^j omega),               n<0.       (1.1)
```

Then for all signed `p,q`,

```text
A_(p+q)=A_p+A_q o R^p.                                  (1.2)
```

Comparing `(p,q)=(1,n)` and `(n,1)` gives the signed boundary identity

```text
A_n o R-A_n=a o R^n-a.                                  (1.3)
```

No ordering or positivity of the selected times is used below.

### Schmidt's theorem, with full hypotheses

K. Schmidt, *Dispersing cocycles and mixing flows under functions*,
Fundamenta Mathematicae **173** (2002), 191--199, Theorem 1.2,
DOI `10.4064/fm173-2-6`, proves the following.

Let a countable abelian group `G` act mixingly and probability-preservingly
on a standard probability space.  Let `H` be a locally compact second
countable abelian group, and let `C:G times Omega->H` be a Borel cocycle.
The cocycle is nondispersing precisely when there is a compact subgroup
`H_0` of `H` such that its quotient in `H/H_0` is cohomologous to a
homomorphism `G->H/H_0`.  Here dispersing means that, for every compact
`K subset H`,

```text
sup_(h in H) nu{C(g,.)-h in K} ->0       as g->infinity in G.   (1.4)
```

The exact dictionary for Theorem A is:

```text
G                 = Z,
the action         = n |-> R^n,
H                 = discrete Z^s,
C(n,omega)        = A_n(omega),
K                 = {0},
g->infinity       = |n|->infinity.                       (1.5)
```

After making the escaping `q_m` distinct, define the arbitrary centering
map in (1.4) by `alpha(q_m)=b_m` and define it arbitrarily elsewhere.
Hypothesis (0.2) violates (1.4).  Every compact subgroup of the discrete
torsion-free group `Z^s` is finite and hence is `{0}`.  Every homomorphism
`Z->Z^s` is `n|->nc` for one `c in Z^s`.  Schmidt's cohomology convention
therefore gives exactly

```text
A_n=nc+f o R^n-f,                                       (1.6)
```

and setting `n=1` gives (0.3) with the displayed sign.  This proves the
forward implication of Theorem A for arbitrary measurable, unbounded vector
cocycles.  It also covers negative `q_m` without inversion or a sign change.

Conversely, if (1.6) holds, mixing applied to the countable partition
`{f=z}` gives

```text
nu{A_n=nc}=nu{f o R^n=f}->sum_z p(z)^2>0,               (1.7)
```

because every probability law on a countable set has an atom.  This proves
the reverse implication.

---

## 2. Specialized proof ledger and cohomological descent

This section records the mechanism of the imported result in the exact
discrete case.  It is included to audit that no probability-one, tightness,
integrability, or higher-mixing hypothesis was silently inserted.

### 2.1 Graph joinings and a surviving invariant fiber measure

Let

```text
nu_m=(R^(q_m) times Id)_* nu_Delta                       (2.1)
```

be the graph joining on `Omega^2`.  It is invariant under `R times R`, and
mixing says

```text
nu_m -> nu times nu.                                    (2.2)
```

On the graph `(R^(q_m)omega,omega)`, define

```text
B_m(R^(q_m)omega,omega)=A_(q_m)(omega)-b_m.             (2.3)
```

For the difference generator

```text
bar a(x,y)=a(x)-a(y),                                   (2.4)
```

identity (1.3) is exactly

```text
B_m(Rx,Ry)-B_m(x,y)=bar a(x,y)                          (2.5)
```

on that graph.  Hence the probability measure supported on the graph of
`B_m` in `Omega^2 times Z^s` is invariant under

```text
(x,y,k) |-> (Rx,Ry,k+bar a(x,y)).                       (2.6)
```

Moreover its mass on fiber `k=0` is at least `delta`.

The standard vague-limit lemma used in Schmidt's Proposition 1.3 now gives
a nonzero finite invariant limit `rho`.  Its projection `lambda` to
`Omega^2` satisfies

```text
lambda <= nu times nu.                                  (2.7)
```

Indeed one first tests against a compact fiber cutoff, passes to the graph
joining limit (2.2), and then increases the cutoff to all of `Z^s`.
The mass at zero prevents total escape.  Since `R times R` is ergodic,
(2.7) makes `lambda` a scalar multiple of `nu times nu`.  Normalizing `rho`
therefore gives an invariant probability over (2.6) whose base projection
is exactly `nu times nu`.

For full measurable precision, Schmidt realizes the standard system on a
compact metrizable model, takes the vague limit, and checks invariance on a
generating ring of compact continuity sets; this is the technical content
of Proposition 1.3.  Thus the preceding paragraph is a proof ledger for,
not a replacement of, that published measurable compactness argument.

### 2.2 A discrete invariant fiber probability gives a coboundary

Disintegrate the normalized invariant probability as

```text
rho=integral rho_(x,y) dnu(x)dnu(y),                    (2.8)
```

where every `rho_(x,y)` is a probability law on `Z^s`.  Invariance gives

```text
rho_(Rx,Ry)=translation_(bar a(x,y)) rho_(x,y).         (2.9)
```

Every probability on a countable set attains its largest atom, and it has
only finitely many atoms attaining that maximum.  Choose the
lexicographically least maximizing atom.  This is a Borel,
translation-equivariant center.  Calling it `F(x,y)` in (2.9) yields

```text
F(Rx,Ry)-F(x,y)=a(x)-a(y).                              (2.10)
```

This is where discreteness of `Z^s` removes Schmidt's possible compact
subgroup.  There is no finite-mixture remainder.

### 2.3 Difference-coboundary descent

The remaining descent is elementary but essential.  Define on three
independent base coordinates

```text
D(x,y,z)=F(x,y)+F(y,z)-F(x,z).                          (2.11)
```

Equation (2.10) makes `D` invariant under `R times R times R`.  Mixing
implies weak mixing, hence every finite Cartesian power is ergodic.  Thus

```text
D(x,y,z)=d                                               (2.12)
```

for one constant vector `d in Z^s` almost everywhere.  Fubini permits a
fixed `y_0` in (2.12), giving

```text
F(x,z)=F(x,y_0)+F(y_0,z)-d=u(x)+v(z).                   (2.13)
```

Absorb `d` into either summand.  Substitute (2.13) into (2.10):

```text
[u(Rx)-u(x)-a(x)]+[v(Ry)-v(y)+a(y)]=0.                 (2.14)
```

A function of `x` plus a function of independent `y` can vanish almost
everywhere only when both are opposite constants.  Hence, for one
`h in Z^s`,

```text
u(Rx)-u(x)-a(x)=h,
a(x)=-h+u(Rx)-u(x).                                    (2.15)
```

Put `c=-h` and `f=u`.  This is precisely (0.3).  The constant is integral
because every term in (2.15) is `Z^s`-valued.  Telescoping (0.3) with the
bilateral convention (1.1) proves (0.4) for every positive and negative
integer `n`.

This ledger also shows exactly where the assumptions enter: twofold mixing
gives (2.2), weak mixing gives ergodicity of the square and cube, and
countability/discreteness supplies the equivariant fiber center.  No
higher-order mixing limit of moving functions is used.

---

## 3. Uniform atom asymptotics

Let `p(z)=nu{f=z}`.  Under (0.4),

```text
nu{A_n=b}=nu{f o R^n-f=b-nc}.                           (3.1)
```

Let `J_n(u,v)` be the joint law of `(f,f o R^n)`.  Mixing gives pointwise

```text
J_n(u,v)->p(u)p(v).                                     (3.2)
```

This convergence is in `ell_1`, not merely pointwise.  Given `epsilon>0`,
choose finite `K subset Z^s` with `p(K)>1-epsilon`.  The sum of the errors
on finite `K times K` tends to zero.  Both `J_n` and `p times p` have mass
at most `2 epsilon` outside `K times K`, because their two marginals are
`p`.  Therefore

```text
||J_n-p times p||_(ell_1) ->0.                          (3.3)
```

Pushforward by `(u,v)|->v-u` contracts total variation, so (3.3) gives

```text
sup_(d in Z^s)
 |nu{f o R^n-f=d}-kappa(d)| ->0.                        (3.4)
```

Equations (3.1) and (3.4) prove the uniform-in-`b` formula (0.7), including
arbitrary moving targets and both signs of `n`.

The function `kappa` is itself a probability mass function on `Z^s`.
Hence for every `eta>0`,

```text
D_eta={d:kappa(d)>=eta}                                 (3.5)
```

is finite.  If (0.2) holds, then for all large `m`,
`kappa(b_m-q_mc)>=delta/2`, which proves (0.8).  This is the promised
finite-offset statement.  It is also sharp: for every fixed `d` with
`kappa(d)>0`,

```text
nu{A_n=nc+d}->kappa(d).                                 (3.6)
```

In particular,

```text
lim_(|n|->infinity) sup_b nu{A_n=b}=sup_d kappa(d).      (3.7)
```

---

## 4. Simultaneous tracks and the affine-rank-one obstruction

For finitely many integer cocycles, bundle their generators into

```text
a=(a_0,...,a_(r-1)):Omega->Z^r.                         (4.1)
```

If one event of mass at least `delta` satisfies all target equations, then
the vector equality (0.2) holds.  Theorem A gives one vector drift and one
vector transfer:

```text
a_i=c_i+f_i o R-f_i,
A_i(q_m)=q_m c_i+f_i o R^(q_m)-f_i.                     (4.2)
```

There is no loss from applying a scalar theorem track by track, and no
extra independence assumption: (4.2) and `kappa` are genuinely joint in
`Z^r`.

Suppose targets arise from a row after a common translation `tau_m` and a
role permutation `sigma_m`.  There are finitely many permutations, so take
a subsequence with `sigma_m=sigma`.  The common translation disappears on
subtracting coordinates, and after fixing the finite offset `d` one gets
(0.9).  If the original row is pairwise separated, then all `c_i` are
distinct; equal slopes would leave the corresponding difference constant.
This statement uses only absolute separations and covers negative,
interlaced, and reordered rows for every finite `r`.

For (0.10), regard the row entries as polynomials in `m`.  Their affine span
modulo constants has dimension `r-1`: the nonconstant coefficient vectors
are the distinct monomial basis vectors.  If (0.9) held with an arbitrary
scalar sequence `q_m`, choose one nonzero slope difference as reference.
Every other polynomial difference would be a fixed rational multiple of
that reference plus `O(1)`.  Cross-multiplication would make a nonconstant
polynomial bounded, so all nonconstant coefficient vectors would have rank
at most one.  This contradicts `r-1>=2`.  The affine span is unchanged by
translation, anchoring at another role, or permutation.

This arithmetic stress does not assert that (0.10) is a bad row for some
mixing transformation; doing so would prejudge the original conjecture.  It
proves that a compiler advertised for **arbitrary** separated input rows is
false.  A route restricted to actual bad rows would need the new theorem
that every such row has an affine-rank-one subsequence.  No such theorem is
supplied here.

---

## 5. What a fixed endpoint reader can and cannot isolate

There is a useful sharp positive statement.  After (0.8), pass to a fixed
`d` with `kappa(d)>0`.  Some `u in Z^s` satisfies

```text
p(u)p(u+d)>0.                                           (5.1)
```

The fixed endpoint cells

```text
C={f=u},             D={f=u+d}                          (5.2)
```

have the property

```text
C intersect R^(-q_m)D subset {A_(q_m)=q_m c+d},
nu(C intersect R^(-q_m)D)->p(u)p(u+d)>0.                (5.3)
```

Thus the **full equality event** has a fixed positive-weight subreader.  In
a scalar skew

```text
S(omega,x)=(R omega,T^(a(omega))x),                     (5.4)
```

fixed observables `1_C h` and `1_D g` obey the exact identity

```text
<1_C h,(1_D g) o S^(q_m)>
 =nu(C intersect R^(-q_m)D)
   <h,g o T^(q_m c+d)>.                                 (5.5)
```

There are no moving tests or vanishing atom weights in (5.5).

This does not read an arbitrary moving carrier
`E_m subset {A_(q_m)=b_m}`.  Such a carrier may select different remote
information at every stage.  Positive mass of `E_m` gives the
classification because the full equality event is at least as large, but
it does not make `1_(E_m)` a fixed endpoint product.  Any argument needing
additional signal stored specifically on `E_m` still has a moving-event
gap.

More importantly, if `T` is mixing, the centered fiber coefficient in
(5.5) tends to zero whenever `|q_m c+d|->infinity`.  A fixed reader has
successfully detected the event but has recovered only an ordinary
two-point coefficient, not the original common-source `r`-point defect.

---

## 6. Mixing of the skew and the gauge audit

For (0.3), the coordinate change

```text
(omega,x) |-> (omega,T^(-f(omega))x)                    (6.1)
```

conjugates (5.4) exactly to

```text
R times T^c.                                            (6.2)
```

Indeed the transformed fiber exponent is

```text
-f(Romega)+[c+f(Romega)-f(omega)]+f(omega)=c.           (6.3)
```

Consequently, for nontrivial mixing `T`:

* if `c!=0`, the skew is mixing and `|A_n|->infinity` in probability;
* if `c=0`, it is conjugate to `R times Id` and is not mixing.

The escape assertion follows directly from (0.4), since
`f o R^n-f` is uniformly tight while `nc` escapes.

For a product of independent fibers and vector tracks, the same gauge gives

```text
R times product_i T_i^(c_i).                            (6.4)
```

It is mixing when every nontrivial fiber has `c_i!=0`; a zero-drift
nontrivial coordinate leaves an identity factor.  This proves the needed
all-time mixing criterion in the only positive-concentration case, rather
than inferring it from selected times.

But product measure makes all fiber coordinates independent.  Its fixed
coefficients factor into ordinary two-point coefficients.  It does not
retain the common source `x` in

```text
int_X product_i G(T^(n_i(m))x)dmu(x).                   (6.5)
```

That missing diagonal is an independent obstruction.

---

## 7. Compact, profinite, and exact countable readers

### 7.1 The Parseval diagnostic

For a scalar cocycle let

```text
p_n(k)=nu{A_n=k},
phi_n(t)=E exp(i t A_n).                                 (7.1)
```

Normalized Haar Parseval gives

```text
integral_T |phi_n(t)|^2 dt=sum_k p_n(k)^2
                         >=(sup_k p_n(k))^2.             (7.2)
```

If the maximal atom is at least `delta` along `q_m`, bounded reverse Fatou
gives

```text
integral_T limsup_m |phi_(q_m)(t)|^2 dt >=delta^2.       (7.3)
```

Thus a positive-measure set of fixed characters has a nondecaying twisted
coefficient.  In the classified case, the twisted Koopman operator

```text
V_t h=exp(i t a) h o R                                  (7.4)
```

has the explicit eigenfunction `exp(-i t f)` with eigenvalue `exp(i t c)`.
The corresponding compact circle extension is not weakly mixing.

This diagnostic does **not** show that (5.4) with a mixing transformation
`T` is nonmixing.  The constant cocycle `a=1` is the simplest audit:
`p_n=delta_n` and every compact character persists, while (5.4) is the
mixing product `R times T`.  The exact atom itself escapes to infinity, where
all centered matrix coefficients of a mixing `T` vanish.

### 7.2 Finite and profinite residues are not exact integers

A fixed mod-`q` reader sees only

```text
A_n=b mod q,                                             (7.5)
```

which includes every lift `b+q ell`.  There is no identity equating the
responses of `T^b` and `T^(b+q ell)` for an arbitrary mixing `T`.  Hence a
residue coefficient cannot be substituted for the exact displacement in
(6.5).

Passing through all moduli changes the category but not the reader.  Haar
measure on a profinite completion assigns zero mass to each exact embedded
integer, and a fixed finite-level character still sees only its congruence
class.  A persistent compact character is precisely the nonmixing behavior
in (7.4), not a mixing exact-`Z` router.

### 7.3 Exact countable labels have vanishing fixed weight

In a probability reader with countably many exact labels, the masses of
distinct labels tend to zero.  In an orthogonal Hilbert reader, for every
fixed vector `v`,

```text
||P_(b_m)v|| ->0                                        (7.6)
```

when the distinct labels `b_m` escape, because the squared norms are
summable.  The regular `Z` shift says the same thing as the `c_0` property
of matrix coefficients of fixed `ell_2(Z)` vectors.  Uniform amplification
would violate boundedness or finite `L2` norm.  Thus a countable exact point
reader cannot pursue infinitely many moving atoms with nonvanishing fixed
weight.

---

## 8. The common-source graph-bundle obstruction

Try to retain one source `x` by putting over `omega` the actual graph law

```text
gamma_(Q(omega))
 =(T^(Q_0(omega)),...,T^(Q_(r-1)(omega)))_*mu.           (8.1)
```

Let the coordinate skew use generators `a_i`.  Equality of two actual
off-diagonal graph measures for a nontrivial mixing `T` is equality of all
relative powers.  Invariance of (8.1) therefore forces

```text
a_i-a_j=(Q_i-Q_j) o R-(Q_i-Q_j)                         (8.2)
```

for every pair `i,j`.  Summing bilaterally makes every relative cocycle sum
a stationary endpoint coboundary and hence uniformly tight.

Under the positive-concentration classification (4.2), equation (8.2)
would also make the constant `c_i-c_j` a measurable integer coboundary.
That is impossible unless `c_i=c_j`: otherwise its `n`-th sum is the
deterministic escaping value `n(c_i-c_j)`, whereas endpoint differences of
one probability-distributed transfer are uniformly tight.  A separated
programmable row, however, requires all slopes `c_i` distinct.  Thus:

```text
mixing independent-product skew  ==> loses common source;
invariant actual common-source graph ==> loses relative drift.          (8.3)
```

Fixed orbit monomials do not evade (8.3).  Two fixed endpoint observables
provide only two orbit clusters of tight internal diameter.  For `r>=3`,
two roles land in the same cluster, contradicting full pairwise separation.
Countable graph multiplexes return to the vanishing weights of (7.6).

---

## 9. Comparison after the independent derivation

Only after deriving Theorem A and the reader audit above were the nearby
branches compared.

* **R-358.**  It treats concentration with probability tending to one and
  concludes that the generator is constant.  Theorem A is the sharp
  positive-mass extension: the generator is constant plus an arbitrary
  measurable coboundary.  If the atom probability tends to one, (0.7)
  forces a difference of two independent copies of `f` to be deterministic;
  symmetry makes that difference zero and independence makes `f` constant.
  Thus R-358 is recovered exactly, but its conclusion cannot be reused at
  fixed `delta<1`.
* **R-158.**  It derives the same integral affine-coboundary conclusion from
  persistent returns in every dyadic quotient.  Exact positive
  concentration implies a deep return to a moving coset, not necessarily
  the zero coset used there.  Schmidt's nondispersion theorem handles the
  arbitrary moving centers directly and avoids a modulus/subsequence
  interchange.  A finite profinite reader still does not recover an exact
  integer exponent.
* **R-159.**  Its actual-graph relative-coboundary and two-anchor barriers
  agree with Sections 7--8.  R-695 adds that even before that barrier, every
  positive-mass vector program has affine-rank-one target geometry.

No conclusion in this comparison imports probability-one rigidity into the
positive-mass proof.

---

## 10. Exact logical status relative to the universal target

The positive-concentration classification is a theorem from twofold mixing
and cocycle algebra alone.  It is strictly auxiliary and does not contain
the multiple-mixing conjecture.

The proposed universal compiler would assert an additional arrow

```text
arbitrary least-bad separated row
  -> one mixing base, fixed Z^s cocycle, positive exact target mass,
     and one fixed common-source reader.                 (10.1)
```

Theorem A makes the middle of (10.1) possible only for affine-rank-one rows,
and Sections 7--8 close the stated reader architectures.  Therefore (10.1)
is not an equivalent reformulation of the target and is not a missing weak
lemma: it is a stronger construction demand and is false for arbitrary
separated arithmetic rows.

If one restricts (10.1) to rows that actually arise from a failure of
multiple mixing, proving that all such rows are affine rank one would be a
new order-descent theorem.  The universal target would make that conditional
statement vacuous because no bad rows would exist; the converse would not
rule out bad affine-rank-one rows.  Hence it is not equivalent to the target
either.

The correct branch verdict is:

```text
PROVED:
  positive exact atom along an escaping sequence
    <=> vector constant drift plus one measurable coboundary;
  uniform-in-target atom profile and finite-offset rank-one geometry;
  signed/all-r arithmetic obstruction;
  exact skew gauge/mixing dichotomy;
  compact/profinite versus exact-reader separation;
  invariant common-source graph relative-coboundary obstruction.

NOT PROVED (and not supplied by this route):
  an arbitrary least-bad row canonically produces such a cocycle;
  a non-graph fixed mixing reader preserving its common-source top defect;
  the unrestricted twofold-to-all-finite-orders implication.             (10.2)
```

---

## 11. Reproducibility

Run the exact checker with

```bash
python3 -m py_compile verify_r695_positive_mass_cocycle.py
python3 verify_r695_positive_mass_cocycle.py
```

It uses only the Python standard library and exact rational arithmetic.  It
checks bilateral vector telescoping, endpoint difference profiles, the
nonconstant positive-mass coboundary stress, affine target identities,
every role permutation of signed polynomial rows through `r=7`, all anchors
through `r=8`, finite Parseval collision, residue ambiguity, graph-bundle
relative telescoping, and gauge arithmetic.  Its frozen deterministic
ledger is

```text
LEDGER_SHA256 dbad715778071f62dc93934d4f3bc9f4b4158fa819debf6783473e92e50a6b45
```

The manifest `positive_mass_cocycle_r695.sha256` freezes this report and the
checker after their final successful run.  The finite checker certifies the
displayed algebraic ledgers; the infinite measurable classification is
certified by Schmidt's theorem with the exact specialization in Section 1,
and audited structurally in Section 2.
