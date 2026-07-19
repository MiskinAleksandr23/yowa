# R-298 — Measurable typed full division at zero entropy

## 0. Question and verdict

Fix `r>=3`.  Let

```text
(X_i,B_i,nu_i,S_i),                 0<=i<r,
```

be invertible stationary standard probability processes.  Let `eta` be an
invariant joining on `X=product_i X_i`.  Write `F_i` for the completed
coordinate algebra.  The hypotheses audited here are

```text
eta_I=product_(i in I)nu_i              for every proper I subset [r], (0.1)
F_i subset join_(j!=i)F_j               modulo eta, for every i,          (0.2)
h_(nu_i)(S_i)=0 and S_i is mixing.                              (0.3)
```

Thus every role is an equivariant measurable function of the other `r-1`
**complete process states**.  No finite memory, continuous operation,
common alphabet, common role law, or finite quotient is assumed.

The general atomless problem is **not resolved** by the present hypotheses.
I found neither a valid proof that all roles are trivial nor a rigorously
verified nontrivial mixing zero-entropy example.  The precise surviving
object is an invariant atomless measured orthogonal array, or equivalently a
typed measurable `r`-ary Latin circuit, whose parastrophes have unbounded
memory and no nontrivial finite Latin quotient.

There are, however, sharp unconditional conclusions.

1. The full joining system is isomorphic to the product of any `r-1` roles.
   It is therefore itself mixing and zero entropy.
2. For finite generating names, the full block total correlation `Delta_n`
   is a pure top-order quantity satisfying

   ```text
   Delta_n=I(P_i^[-n,n];P_(-i)^[-n,n])     for every i,
   Delta_n increasing to infinity,
   Delta_n/(2n+1) ->0.                                  (0.4)
   ```

   Thus exact recovery creates unbounded information, but only at zero
   density.
3. Zero entropy moves every decoder to every remote future.  After shifting
   such a decoder back to the origin, it is weakly null, retains nonzero
   norm, and has no norm-precompact subsequence.  In particular every
   accurate finite-window decoder has escaping width.
4. Exact whole-process divisions give block-code approximations and hence
   `bar d` approximations, but do not give an exact finite Latin law.  The
   target block length, decoder radius, and error occur in the hostile order

   ```text
   for every target k,  lim_(n->infinity) error(k,n)=0,  (0.5)
   ```

   with no licensed diagonal conclusion at `k=n`.
5. The endpoint is excluded if one adds any of the usual hardening
   hypotheses: a nontrivial finite/countable coordinatewise Latin quotient,
   an exact finite-width finite-alphabet PIJ law in the known three-role
   setting, or a compact-group/Haar XOR realization.  Those additions are
   not consequences of (0.1)--(0.3).

For `r=2` the assertion is false for a trivial reason: take two diagonal
copies of any nontrivial mixing zero-entropy system.  The only proper
subfamilies are singletons, and each copy determines the other.  Everything
below uses `r>=3`.

The status is theorem-strength for the deterministic endpoint, but it is
not itself Rokhlin's multiple-mixing conjecture.  A counterexample here need
not be an off-diagonal cluster.  Conversely, a least-order off-diagonal
cluster need not satisfy the full-division hypothesis.

---

## 1. Product normal form and pure synergy

Let

```text
R=product_i S_i
```

on `(X,eta)`.  Standardness permits (0.2) to be represented by equivariant
measurable maps

```text
D_i:product_(j!=i)X_j ->X_i,
x_i=D_i(x_(-i))                         eta-a.s.       (1.1)
```

after intersecting finitely many conull invariant sets.

### Lemma 1.1 (every deletion is a product presentation)

For every `i`, deletion of coordinate `i` is a mod-zero isomorphism

```text
pi_(-i):(X,eta,R) ->
 (product_(j!=i)X_j, product_(j!=i)nu_j, product_(j!=i)S_j).  (1.2)
```

#### Proof

The marginal assertion is (0.1).  Equation (1.1) supplies the measurable
inverse

```text
x_(-i) |-> (D_i(x_(-i)),x_(-i)).                       (1.3)
```

Equivariance holds because the graph relation is invariant.  QED.

Consequences of (1.2) are

```text
(X,eta,R) is mixing,
h_eta(R)=sum_(j!=i)h_(nu_j)(S_j)=0                    (1.4)
```

for every `i`.  Also, for `i notin J` and `|J|<=r-2`,

```text
F_i independent join_(j in J)F_j,
F_i intersect join_(j in J)F_j = {emptyset,X} mod 0.  (1.5)
```

The second statement follows because an event in both independent algebras
is independent of itself.

If one role is trivial, then all are trivial.  Indeed, deleting that role
shows that the remaining `r-1` roles have their full product law; (1.1) then
makes each role both independent of, and measurable from, the others.
Accordingly a nontrivial candidate has every role nontrivial.  Mixing then
makes every role atomless and aperiodic.

The information is therefore genuinely `r`-way: no proper coalition has a
common datum, while every all-but-one coalition determines the omitted
role.

---

## 2. Conditional parastrophes and the moving-section cocycle

The typed roles need not be aligned.  What the divisions do give is a
measurable family of measure-space isomorphisms between every pair of role
spaces.

Fix distinct `i,k` and put

```text
J=[r] setminus {i,k},       A=X_J,       S_A=product_(j in J)S_j. (2.1)
```

Disintegrate `eta` over `a=x_J`.  Proper independence gives

```text
Law(x_i|a)=nu_i,       Law(x_k|a)=nu_k                  (2.2)
```

for `nu_J`-almost every `a`.  Division in coordinate `k` defines

```text
phi_a(x_i)=D_k(a,x_i),                                (2.3)
```

and division in coordinate `i` gives its inverse.

### Lemma 2.1 (random parastrophe isomorphisms)

For `nu_J`-almost every `a`, `phi_a` is a mod-zero measure-space
isomorphism

```text
phi_a:(X_i,nu_i)->(X_k,nu_k),                         (2.4)
```

and the field obeys the exact cocycle equation

```text
phi_(S_A a) o S_i = S_k o phi_a                       (2.5)
```

for `nu_J tensor nu_i`-almost every `(a,x_i)`.

#### Proof

Conditioned on `a`, the full law on `X_i times X_k` is supported both on the
graph of (2.3) and on the graph of its division inverse.  Its two marginals
are (2.2), so the maps are inverse and measure preserving modulo null sets.
Apply invariance of `eta` to the graph identity to obtain (2.5).  QED.

Equation (2.5) is a random conjugacy transported by the auxiliary product
system.  It is not a fixed conjugacy between `S_i` and `S_k`: fixing one
atomless auxiliary point is a null-set substitution.

There is at least a sharp finite-range exclusion.

### Lemma 2.2 (the section field cannot have finite range)

In a nontrivial candidate, the essential range of `a |->phi_a` modulo
equality almost everywhere is infinite.

#### Proof

If the range were finite, (2.5) would make its label a factor of the mixing
system `S_A`, on which time acts by a permutation.  A mixing finite factor
is trivial, so `phi_a=phi` almost surely for one fixed map.  The pair
`(x_i,x_k)` would then be supported on the graph of `phi`.  But `{i,k}` is a
proper role set, so its marginal is `nu_i tensor nu_k`.  An independent
pair with one coordinate a function of the other is trivial, contradicting
the nontriviality established after (1.5).  QED.

Thus even the most elementary attempt to freeze an auxiliary section must
fail.  A useful positive theorem would have to derive compactness or a
finite quotient from the simultaneous field of all parastrophes; neither
mixing nor zero entropy does so individually.

---

## 3. Exact finite-partition information identities

For arbitrary finite partitions `alpha_i subset F_i`, proper independence
gives

```text
H_eta(join_(i in I)alpha_i)=sum_(i in I)H_(nu_i)(alpha_i)
                                      for every proper I.       (3.1)
```

Define their total correlation

```text
Delta(alpha_0,...,alpha_(r-1))
 =sum_i H(alpha_i)-H(join_i alpha_i).                  (3.2)
```

Using (3.1) after deleting role `i` gives the useful balanced-synergy
identity

```text
Delta(alpha_0,...,alpha_(r-1))
 =I(alpha_i;join_(j!=i)alpha_j)
 =H(alpha_i)-H(alpha_i|join_(j!=i)alpha_j)             (3.3)
```

for **every** `i`.  The same scalar defect is visible from every
orientation.  This is an exact identity, not an entropy-rate statement.

### 3.1 Finite generators and the block defect

Assume the candidate is nontrivial.  Each role is mixing, hence ergodic, and
nontrivial mixing makes it aperiodic.  Since `h(S_i)=0<log 2`, Krieger's
finite-generator theorem applies separately to every role; one may take a
binary generating partition `P_i`.  No nonergodic or infinite-entropy use of
Krieger's theorem occurs.  Put

```text
P_i^(n)=join_(|t|<=n)S_i^(-t)P_i,
H_i(n)=H_(nu_i)(P_i^(n)),
Delta_n=sum_i H_i(n)-H_eta(join_i P_i^(n)).            (3.4)
```

Then (3.3) says, simultaneously for all roles,

```text
Delta_n=I_eta(P_i^(n);P_(-i)^(n)).                    (3.5)
```

It is also the finite-block relative entropy

```text
Delta_n=D_KL( Law_eta((P_i^(n))_i)
                    || product_i Law_(nu_i)(P_i^(n))). (3.6)
```

Hence data processing makes `Delta_n` nondecreasing.

Zero entropy supplies

```text
0<=Delta_n<=min_i H_i(n)=o(n),
Delta_n/(2n+1)->0.                                    (3.7)
```

Exact recovery supplies the opposite, unbounded conclusion.

### Theorem 3.1 (unbounded zero-rate pure-top information)

For every nontrivial candidate,

```text
Delta_n -> infinity,
Delta_n/(2n+1)->0.                                    (3.8)
```

More quantitatively, for every role `i`, target radius `k`, and
`epsilon>0`, all sufficiently large `n` satisfy

```text
Delta_n >= H_i(k)-epsilon.                            (3.9)
```

#### Proof

As `n->infinity`, `P_(-i)^(n)` increases to `F_(-i)`.  By (0.2),

```text
H(P_i^(k)|P_(-i)^(n)) -> H(P_i^(k)|F_(-i))=0.         (3.10)
```

Data processing and (3.5) give

```text
Delta_n
 >=I(P_i^(k);P_(-i)^(n))
 =H_i(k)-H(P_i^(k)|P_(-i)^(n)),                       (3.11)
```

which proves (3.9).  The increasing generating partitions `P_i^(k)`
generate an atomless probability algebra, so `H_i(k)->infinity`; otherwise
their limit would have finite Shannon entropy and be purely atomic.  This
proves divergence.  Equation (3.7) proves the zero rate.  QED.

There is a measure-level version.  Let `pi=product_i nu_i`.  The graph in
(1.1) has `eta`-measure one.  Under `pi`, conditioning on `x_(-i)` leaves an
independent atomless `x_i`, so that graph has measure zero.  Therefore

```text
eta perpendicular pi.                                 (3.12)
```

The divergence in (3.8) is the finite-block martingale manifestation of
this singularity.  The important point is that singularity has zero
specific relative entropy.

No Shannon or non-Shannon inequality contradicts (3.8): every entropy rate
appearing in (3.3) is `0=0`, while the nonnormalized defect is permitted to
grow arbitrarily slowly.

---

## 4. What finite-window approximation actually gives

For target radius `k` and input radius `n`, define

```text
c_i(k,n)=H(P_i^(k)|P_(-i)^(n)).                       (4.1)
```

Equation (3.10) is precisely

```text
for every fixed k,       c_i(k,n)->0 as n->infinity.  (4.2)
```

Equivalently, for every fixed `k` and `epsilon>0`, there is a deterministic
finite-window decoder

```text
d_(i,k,epsilon):product_(j!=i) A_j^[-n,n]
                         ->A_i^[-k,k]                 (4.3)
```

whose error is below `epsilon`.  A common refinement makes the finitely many
role decoders simultaneous.  Nothing gives a bound on `n=n(k,epsilon)`.

For a one-symbol decoder of error `e_i(n)`, stationarity and a union bound
give a length-`m` block decoder from the enlarged coalition window with

```text
P{some decoded site is wrong} <=m e_i(n),             (4.4)
H(P_i^[0,m)|P_(-i)^[-n,m-1+n]) <=m c_i(0,n).          (4.5)
```

These are the strongest rate-free block statements.  Sending the error to
zero first changes the decoder radius; sending the block length to infinity
first makes the error term extensive.

### 4.1 Why this is not a finite Latin law

The output in (4.3) is a `k`-block while the input labels are `n`-blocks.
Even if all finite input partitions are replaced by a common refinement,
the refined labels themselves are not decoded at that same level.  Closing
under their divisions requires a still finer level, producing an infinite
refinement ladder.

The exact support-counting proof for a finite Latin process begins with:

> every positive-probability proper tuple of `m`-blocks has exactly one
> positive-probability completion at the same block scale.

Nothing in (4.2) implies that assertion.

If an approximate decoder fails on a set of mass `epsilon` and `C` is an
input cylinder of probability `p_C`, the only general conditional estimate
is

```text
P{decoder fails | C} <=epsilon/p_C.                   (4.6)
```

Accordingly the exact extension comparison

```text
P(B)P(C)<=P(A)P(C)                                    (4.7)
```

degrades to

```text
P(B)P(C)<=P(A)P(C)+epsilon,
P(B)<=P(A)+epsilon/P(C).                              (4.8)
```

Long zero-entropy cylinders have no uniform positive mass.  Shannon--
McMillan only says that typical cylinder masses are `exp(-o(m))`; it does
not relate that `o(m)` to the radius required to achieve a prescribed
decoder error.  Choosing `epsilon` after fixing `m` changes `n(m,epsilon)`
and does not close the same-scale extension count.

### 4.2 A static quantization warning

Let `X,Y` be independent Haar points on the circle and `Z=X+Y mod 1`.
Every two determine the third and all pairs are independent.  Partition all
three circles into `q` equal intervals.  Conditional on the input interval
labels, the two fractional remainders are independent uniform variables;
their sum falls in each of the two possible output intervals with
probability `1/2`.  Thus equal-resolution quantization has no deterministic
completion with success exceeding `1/2`, for any `q`.

One can make the error small by quantizing the inputs much more finely than
the output.  That is exactly the asymmetric refinement in (4.3), not an
exact finite quotient.  The circle example is not mixing and is not offered
as a counterexample to (0.1)--(0.3); it isolates the invalid finite-
quantization step.

---

## 5. Remote decoders exist and necessarily escape

Zero entropy strengthens (4.2) to remote prediction.  For a finite
stationary zero-entropy generator `P_j`,

```text
sigma(P_j(t):t>=N)=F_j=sigma(P_j(t):t<=-N)             (5.1)
```

for every integer `N`.  Indeed

```text
H(P_j(0)|P_j[1,infinity))=h(S_j,P_j)=0,               (5.2)
```

and shifting followed by downward induction recovers every coordinate from
every remote half-line.  The past statement follows by reversing time.

Combining (0.2) and (5.1), any fixed finite role observable is measurable
from the joint coalition window beginning after an arbitrary cutoff `N`.
Finite martingale approximation gives the following.

### Theorem 5.1 (remote decoder and noncompact normalization)

Let `f in L2_0(F_i)` be nonzero and bounded.  For every sequence
`N_m->infinity` and every `epsilon_m->0`, there are finite `L_m>=N_m` and

```text
d_m in join_(j!=i)sigma(P_j(t):N_m<=t<=L_m)           (5.3)
```

such that

```text
||d_m-f||_2<=epsilon_m.                               (5.4)
```

After shifting the decoder window back to the origin,

```text
v_m=U^(-N_m)d_m,
||v_m-U^(-N_m)f||_2<=epsilon_m,                       (5.5)
v_m ->0 weakly,
||v_m||_2 ->||f||_2>0.                                (5.6)
```

Consequently `(v_m)` has no norm-precompact subsequence.

#### Proof

Equations (0.2) and (5.1) put `f` in the increasing union closure of the
finite algebras in (5.3), proving (5.4).  Equation (5.5) is unitary
invariance of the norm.  The full system is mixing by Lemma 1.1, so
`U^(-N_m)f->0` weakly.  This and (5.5) give weak convergence in (5.6), while
the norm convergence is immediate.  A norm-convergent subsequence would
have weak limit zero and norm limit zero, a contradiction.  QED.

For a fixed nontrivial finite target symbol and any success threshold
strictly better than the best constant guess, the widths

```text
L_m-N_m ->infinity                                    (5.7)
```

along every sufficiently accurate family.  Otherwise the shifted decoders
belong to a finite library of maps on a fixed finite window and are norm
precompact, contradicting Theorem 5.1.  Equivalently, ordinary mixing tests
the finitely many fixed maps and bounds their remote success by the largest
target atom.

Full division in all orientations creates `r` such escaping decoder
families.  Substituting one into another only recreates the static Latin
circuit and moves the scale again; it does not leave a fixed decoder for a
proper coalition.

---

## 6. Ornstein-metric audit

For finite generators, every equivariant measurable decoder in (1.1) is a
limit in probability of sliding block codes.  If `Phi_i^(n)` is a block
code from the coalition process and

```text
P{Phi_i^(n)(Y_(-i))_0 !=Y_i(0)}<=epsilon_n,            (6.1)
```

then the displayed stationary coupling proves

```text
bar-d(nu_i,Law(Phi_i^(n)(Y_(-i))))<=epsilon_n.         (6.2)
```

For a `q`-symbol output, entropy continuity gives

```text
|h(nu_i)-h(Law(Phi_i^(n)(Y_(-i))))|
 <=h_2(epsilon_n)+epsilon_n log(q-1).                  (6.3)
```

In fact the block-code output is already a factor of the zero-entropy
coalition and hence has entropy zero.  Thus (6.3) is `0=0`; it provides no
uniform positive entropy increment.  Proper-role independence is also only
approximate after replacing a role by its block-code prediction.

There is no general `bar d` compactness hidden in zero entropy.  If `Y` is
any nontrivial finite coding of a mixing zero-entropy process and

```text
Gamma_m=Law((Y_t,Y_(t+m))_(t in Z)),
c_P=1-sum_a P(Y_0=a)^2>0,                              (6.4)
```

then

```text
Gamma_m ->nu tensor nu weakly,
h(Gamma_m)=h(nu tensor nu)=0,
bar-d(Gamma_m,nu tensor nu)>=c_P/2.                    (6.5)
```

The last inequality follows because every graph sample obeys
`Y_m^(1)=Y_0^(2)`, whereas under the product law those symbols disagree with
probability `c_P`; a stationary joining with time-zero mismatch `epsilon`
must have `c_P<=2epsilon`.

This graph test is not a Latin counterexample.  It proves that weak
finite-block convergence, equality of entropy rates, mixing, and exact
whole-track recovery do not yield the copying compactness needed to pass
from (6.2) to one exact finite operation.

---

## 7. Exact model tests

### 7.1 Coordinatewise finite quasigroups: mixing forces positive entropy

Let `A_i` be finite (or countable with positive atoms), let
`Q subset product_i A_i` be a full typed Latin relation, and suppose

```text
(Y_0(t),...,Y_(r-1)(t)) in Q       for every t         (7.1)
```

under a stationary joining with all proper complete-process marginals
product.  For a block length `m`, every supported proper tuple of blocks has
exactly one supported completion.  Comparing the joint block probability
after deleting two different roles makes every role block law uniform, with
a common support size `N_m`.  Prefix maps have constant fiber size

```text
d_m=N_(m+1)/N_m in {1,2,...},
d_(m+1)<=d_m.                                         (7.2)
```

Thus `d_m` stabilizes at `d` and

```text
h(Y_i)=log d                    for every i.           (7.3)
```

If `d>=2`, entropy is positive.  If `d=1`, all role laws have finite
two-sided support; mixing makes them trivial.  This is the exact typed
finite Latin theorem.  It applies only after (7.1) has been proved, not to
the approximate decoders of Section 4.

Consequently any nontrivial candidate for (0.1)--(0.3) has no nontrivial
finite or countable coordinatewise Latin quotient.

### 7.2 Bernoulli and periodic endpoints show both hypotheses are needed

Choose a prime `q>r` and nonzero coefficients `c_i in F_q` with

```text
sum_i c_i=0.                                          (7.4)
```

For example take `c_0=...=c_(r-2)=1` and
`c_(r-1)=-(r-1)`.  At every time choose `r-1` independent uniform symbols
and solve

```text
sum_i c_iY_i(t)=0.                                    (7.5)
```

Independently over time, this gives Bernoulli role processes of entropy
`log q`; every proper role family is independent and every coordinate is
recovered pointwise from the others.  Thus mixing plus full division is
consistent at positive entropy.

Alternatively choose one phase vector satisfying (7.5) and put

```text
Y_i(t)=Y_i(0)+t.                                      (7.6)
```

Equation (7.4) makes the relation stationary.  The role processes have zero
entropy and all divisions, but are `q`-periodic and nonmixing.  Thus zero
entropy plus full division is consistent without mixing.

### 7.3 Independent-track XOR collapses to Haar

Let `K` be a compact metrizable abelian path group, let `X,Y` be independent
with a common law `mu`, and put `Z=X+Y`.  If `X` and `Z` are independent,
then for `mu`-almost every `x`,

```text
Law(Z|X=x)=x+mu=mu*mu.                                (7.7)
```

Hence `(x-x')+mu=mu` for `mu^2`-almost every `(x,x')`.  If `H` is the closed
subgroup generated by these differences, `mu` is `H`-invariant and is
supported on one coset of `H`; therefore `mu` is Haar measure on that coset.
The typed unequal-law version gives the same common Haar-coset structure
after using all pair independences.

If the path shift preserves the coset, its marginal process is an affine
compact-group system.  A nontrivial mixing automorphism of a compact
metrizable abelian group with Haar measure has positive entropy by
Rokhlin's compact-group entropy theorem; a finite Haar system is nonmixing
unless trivial.  Thus independent-track XOR or compact-group one-time pads
cannot realize (0.1)--(0.3).

For a generic mixing zero-entropy binary coding, coordinatewise XOR of two
independent copies therefore fails complete-process independence.  One-site
uniformity is irrelevant: temporal Fourier coefficients retain the input
law unless that law is Haar on an invariant path subgroup.

Finite nonassociative quasigroups give the Bernoulli and periodic tests
above.  They do not evade (7.3).  What remains is specifically an atomless,
infinite-memory measured quasigroup with no finite Latin quotient.

### 7.4 All-noise exact recovery is not a counterexample

Let `X` be a stationary binary zero-entropy process, let `E` be iid BSC
noise with nonzero mean `a`, independent of `X`, and set `Y=XE`.  The
posterior-square argument gives an equivariant measurable decoder

```text
X=d_a(Y)                         almost surely         (7.8)
```

for every `a!=0`.  Finite decoder windows can nevertheless diverge as
`a->0`; exact global recovery has no local-memory bound.

This does not produce Latin roles.  If `X` and `Y` were independent, then
`sigma(X) subset sigma(Y)` and independence would make `X` trivial.
Moreover `Y` determines both `X` and `E=XY`, so

```text
h(Y)=h(X,E)=h(E)>0                                    (7.9)
```

for a nondegenerate BSC.  All-noise recovery is therefore a sharp warning
against finite quantization, not a zero-entropy proper-independent
counterexample.

---

## 8. The exact unresolved assertion

The remaining statement can be isolated without any off-diagonal language.

> **Measurable Latin zero-entropy rigidity (`ML_r`).**  For `r>=3`, every
> invariant joining of mixing zero-entropy standard processes satisfying
> (0.1) and (0.2) is trivial.

This statement is **not claimed proved** here; it is the exact open endpoint
left by the audit.

For `r=3` and identical finite-alphabet laws, an exact finite-width decoder
is the classical PIJ setting: the known theorem gives periodicity or
positive entropy.  `ML_3` removes precisely the finite-width assumption and
allows typed laws.  The finite-width theorem cannot be applied to the
approximations (4.3).

A proof can succeed through any one of the following genuinely new
statements.

```text
(A) finite standardization:
    produce a nontrivial exact finite/countable Latin quotient;

(B) compact parastrophe rigidity:
    turn the moving section field (2.5) into a finite or compact factor;

(C) positive information density:
    prove Delta_n>=c n along one common block scale;

(D) simultaneous decoder compactness:
    use all divisions together to defeat the escape in Theorem 5.1.       (8.1)
```

None follows from the individual hypotheses.  Section 4 blocks (A), Lemma
2.2 identifies the first obstruction to (B), Theorem 3.1 gives only
`Delta_n->infinity` with `Delta_n=o(n)` instead of (C), and Theorem 5.1
proves that individual decoder families violate (D).

The most concise exact gap is the missing diagonal estimate

```text
c_i(k,n)->0 for fixed k and n->infinity
       does not imply
c_i(n,n)=o(H_i(n)),                                    (8.2)
```

nor any bounded-ratio replacement.  Proving an estimate strong enough to
close (8.2) from simultaneous full division would be essentially `ML_r`,
not a routine entropy-continuity lemma.

### Relation to the R-292 internal circuit

R-292 produces same-point inclusions

```text
B_i subset join_(j!=i)B_j
```

under an internal law `kappa`, while proper-product marginals are presently
known for a different external law `eta`.  Theorems 1.1--5.1 apply to
`kappa` if, and only if, its proper marginals are also product.  Divisions
under `kappa` cannot be combined with proper independence under `eta` in
(3.1).  If the missing law-identification bridge were proved, R-298 would
place that internal endpoint exactly in `ML_r`; it would still not supply a
finite Latin quotient.

### Strength relative to the main conjecture

Proving `ML_r` would close the exact atomless deterministic endpoint once a
least-order construction has actually produced external divisions.  It
would not eliminate a soft nondeterministic top channel.  A counterexample
to `ML_r` would be an abstract invariant joining and would not refute
multiple mixing unless it additionally came from separated powers of one
fixed automorphism.  Thus `ML_r` is a theorem-strength side classification,
neither a proved consequence nor an equivalent reformulation of Rokhlin's
conjecture.

---

## 9. Quantifier and circularity audit

1. Every use of a finite decoder fixes the target partition and accuracy
   before choosing its input window.  No decoder moves inside an application
   of ordinary mixing.
2. Proper independence is used for complete role processes.  Pairwise
   independence alone is insufficient when `r>3`.
3. The full joint system is declared mixing only after the exact product
   presentation (1.2), not from mixing of its one-coordinate factors.
4. Krieger's theorem is used separately on each nontrivial role.  It does
   not align the typed generators or make the division finite-memory.
5. `Delta_n` is monotone because it is relative entropy under nested local
   projections.  Its divergence does not imply positive specific relative
   entropy.
6. Remote-tail equality (5.1) is an exact zero-entropy identity for each
   fixed finite generator.  Finite approximation of that tail is not
   uniform in the cutoff.
7. The compact-group exclusion is invoked only after an actual Haar XOR
   structure has been proved.  It is not applied to a general measured
   quasigroup.
8. The circle, Bernoulli, periodic, graph-`bar d`, and BSC models are each
   labeled by the hypothesis they fail.  None is called a counterexample to
   `ML_r`.
9. No public search for a solution of Rokhlin's conjecture was made.

## 10. Registry summary

The strongest proved package is

```text
proper complete-process independence
+ exact equivariant full divisions
+ mixing zero-entropy roles

=> the joint system is every (r-1)-role product
=> random measure-preserving parastrophe cocycles
=> Delta_n increases to infinity but Delta_n=o(n)
=> exact remote decoders with weak-null, noncompact normalized templates
=> no deduction of an exact finite Latin quotient.                   (10.1)
```

The general atomless infinite-memory endpoint remains open.  Reopen this
branch only with a simultaneous-division theorem producing a finite/compact
quotient, a common-scale positive information density, or a compact decoder
family not contradicted by Theorem 5.1.
