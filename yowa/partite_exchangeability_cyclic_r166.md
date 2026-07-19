# R-166: partite Ramsey replicas, cyclic orbit identities, and Sidon local models

## 0. Result and scope

Let `r=s+1>=3` be a least failed mixing order.  After the homogeneous
reduction of R-141, suppose that `T` is mixing through order `r-1`, that

```text
G:X->{-1,1},                 E G=0,
A_m={0,a_1(m),...,a_s(m)},   gap(A_m)->infinity,
E chi_(A_m)->rho!=0,                                      (0.1)
```

where `chi_E=product_(n in E) G o T^n`.  This note studies the idea of
putting many cofinal copies of (0.1) into an `s`-partite array, applying
partite Ramsey/exchangeability, and then independently rematching the role
labels.

There are three exact conclusions.

1. A triangular choice of cofinal rows gives an ordinary limit array in
   which a top row indexed by `ell:[s]->N` has coefficient `rho` when
   `ell` is constant and coefficient zero when it is not.  The vanishing
   uses only mixing through order `r-1`: the last equality block has at
   most `r-2` roles and is mixed against one fixed previous block.  The
   conditional-iid refinement of R-108 is exactly a noisy-parity row
   kernel, and all its partite moments are classified by the equality
   pattern of source labels.
2. Common translation is the only universal finite correlation identity
   supplied by a single `Z`-orbit.  More precisely, for finite integer
   sets `A,B`, equality of their homogeneous correlations for every
   invertible mixing finite-state Markov shift and every one-coordinate
   sign observable holds if and only if `B=A+h`.  The converse is proved
   by Walsh orbit sums on a large finite cycle and an aperiodic lazy-cycle
   perturbation.  Consequently an independent role rematching is not an
   affine identity of one-generator provenance.  In the extracted bad
   array, a nonconstant hybrid cannot even be a common translate of a
   matched row at infinitely many stages, since that would equate limits
   `0` and `rho`.
3. This absence is not a weakness of the separation choice.  For every
   finite number of rows, every requested gap, and every accuracy, there
   is an invertible mixing finite-state Markov `Z`-system with one fair
   sign whose sampled times are a scalar Sidon set and whose finite array
   is arbitrarily close to a Frobenius simplex sunflower.  After iid site
   noise, every matched row has one fixed soft coefficient `theta^r`,
   every nonconstant role-label hybrid has coefficient zero in the ideal
   law, and every set of fewer than `r` sampled cells is product.  Thus no finite collection
   of integer-affine diagrams, no universal gap modulus, and no finite
   partite Ramsey identity can promote common-label exchangeability to
   independent-role exchangeability.

The local Markov systems in item 3 vary with the finite diagram.  They do
not form a counterexample in one fixed system with one fixed observable.
The result instead locates the remaining possible input precisely: a
cross-stage identity using the same fixed `(T,G)` for an unbounded family
of rows.  Common translation, finite affine functoriality, Ramsey
canonicalization, and qualitative mixing at each finite stage do not
supply such an identity.

All times below are arbitrary integers.  Normalization by a common
translation is valid for negative and interlaced tuples as well.

---

## 1. A triangular complete family of remote rows

The first lemma isolates the exact lower-order calculation behind the
partite construction.  It is deliberately stated before any de Finetti
representation.

For indices `m_1,...,m_k` and a map `ell:[s]->[k]`, put

```text
C_ell(m_1,...,m_k)
 = E G product_(i=1)^s (G o T^(a_i(m_(ell(i))))).       (1.1)
```

### Lemma 1.1 (iterated equality-pattern limit)

Take iterated limits in increasing label order, so that the largest used
label tends to infinity first.  Then

```text
C_ell -> { rho,  ell constant,
           0,    ell nonconstant. }                    (1.2)
```

#### Proof

If `ell` is constant, (1.1) is one of the original row correlations in
(0.1), independently of all unused indices, and its limit is `rho`.

Suppose that `ell` is nonconstant.  Let `j` be its largest used label and

```text
B={i in [s]:ell(i)=j}.                                  (1.3)
```

Because another label is used, `1<=|B|<=s-1=r-2`.  Freeze all earlier
indices and write the product of the anchor and their cells as one bounded
observable `H`.  The inner limit in `m_j` is

```text
E H product_(i in B) G o T^(a_i(m_j)).                  (1.4)
```

The times in (1.4), together with the fixed time of `H`, are pairwise
separated as `m_j->infinity`.  Mixing of order `|B|+1<=r-1` gives

```text
(1.4) -> (E H) product_(i in B) E G =0.                 (1.5)
```

Every subsequent outer limit remains zero.  No order-`r` assertion has
been used.  QED.

The word "fixed" in the preceding proof is important.  Earlier rows are
held fixed while the newest row tends to infinity.  Only after (1.5) is
obtained are their indices allowed to move.

### Lemma 1.2 (ordinary triangular diagonalization)

There are cofinal maps

```text
sigma_j:N->N,                 j=1,2,...,                 (1.6)
```

such that, for every fixed `k` and every `ell:[s]->[k]`,

```text
C_ell(sigma_1(M),...,sigma_k(M))
 -> { rho, ell constant,
      0,   ell nonconstant }                            (1.7)
```

as the single ordinary parameter `M->infinity`.  They may simultaneously
be chosen so that every two distinct marked cells in any fixed number of
rows are separated from one another and from zero.

#### Proof

Enumerate the countable family of expressions (1.1).  At stage `M`, first
choose `sigma_1(M)` beyond `M`.  Having chosen the first `j-1` indices,
choose `sigma_j(M)` far enough out that all of the first `M` iterated-limit
requirements whose largest used label is `j` are within `1/M` of their
inner limits.  This is possible by Lemma 1.1.  Also require

```text
min_i |a_i(sigma_j(M))|
 > M + max_(h<j,i) |a_i(sigma_h(M))|,                  (1.8)
```

and require the within-row gaps to exceed `M`.  The first condition is
available because every `|a_i(m)|->infinity`; the second follows from
(0.1).  Continue up to label `M`.

A standard nested choice handles the fact that an inner tolerance may
depend on the already fixed earlier indices.  Each fixed expression occurs
among the first `M` requirements for all sufficiently large `M`, proving
(1.7).  Condition (1.8) and the within-row gap condition prove the claimed
cross-separation.  QED.

Define the stage-`M` partite array

```text
X_(i,j)^(M)=G o T^(a_i(sigma_j(M))),
1<=i<=s, 1<=j<=M.                                     (1.9)
```

Every cell is a literal translate of the same fixed sign by the same fixed
transformation.  Passing to a further diagonal subsequence gives all
finite-dimensional laws of `(G,(X_(i,j))_(i,j))`.  Formula (1.7) says
exactly that its anchored top coefficient remembers whether all role
labels are equal.

### Conditional-iid refinement

The audited relative-replica theorem of R-108 permits the choice in Lemma
1.2 to be refined so that, conditional on the literal anchor point `x`,
the row vectors

```text
Y_j=(Y_(1,j),...,Y_(s,j))                              (1.10)
```

are iid with a kernel `eta_x`, and every proper role marginal of `eta_x`
is the fair product law.  On the sign factor, Fourier expansion on
`{-1,1}^s` then forces the exact formula

```text
eta_x(y)=2^(-s)(1+Q(x) product_(i=1)^s y_i),
|Q(x)|<=1.                                             (1.11)
```

Indeed, every nonempty proper Walsh coefficient vanishes, leaving only
the constant and full coefficients.  The original defect is

```text
E[G(x)Q(x)]=rho.                                       (1.12)
```

For a finite cell set `V subset [s] times N`, let

```text
I_j={i:(i,j) in V}.                                    (1.13)
```

Conditional independence and (1.11) give

```text
E[product_((i,j) in V) Y_(i,j) | x]
 = { Q(x)^k, every nonempty I_j=[s], with k used labels,
     0,       some nonempty I_j is proper. }           (1.14)
```

Thus this is literally an equality-pattern noisy-parity array.  Formula
(1.14) is stronger than the single-row calculation (1.7), but it adds no
independent-role symmetry: the common source label is the entire carrier
of the top coefficient.

---

## 2. What partite reindexing actually changes

Let `tau_i:N->N` be injections, one for each remote role, and set

```text
Z_(i,j)=Y_(i,tau_i(j)).                                (2.1)
```

For one output row, (1.11) gives the pointwise conditional identity

```text
E[product_i Z_(i,j)|x]
 = { Q(x), tau_1(j)=...=tau_s(j),
     0,    otherwise. }                               (2.2)
```

For several output rows the complete answer is the incidence condition
in (1.14): every source label must receive either no cells or all `s`
roles.  It is not enough that each role map is injective, that their ranges
have equal density, or that the resulting array is separately
spreadable.

There are two consequences which do not use an average common-label
density.

* If an output diagonal is genuinely rematched at even one role, its top
  conditional coefficient is exactly zero.
* Retaining the top coefficient on an infinite set `J` of output rows
  forces

  ```text
  tau_1(j)=...=tau_s(j)                 for every j in J. (2.3)
  ```

  On `J` the reindexing is a common-label reindexing, not an independent
  role reindexing.

Partite Ramsey extraction can make colors canonical separately on each
equality type.  It cannot identify two different equality types.  Passing
to disjoint role ranges produces a separately exchangeable product array,
but (2.2) shows that it has discarded the defect.  Passing to the same
range in every role retains the defect but gives only common permutation
symmetry.  This is a structural fork before any finite-density estimate is
made.

One could still hope that the fact that the cells in (1.9) are powers of
one `T` supplies an exact affine map implementing the independent role
permutations.  The next section classifies all universal finite identities
of that form.

---

## 3. Universal finite identities of one stationary orbit

For a finite set `A subset Z`, a stationary process `(Z_n)` and a bounded
one-coordinate observable `g`, write

```text
M_A(g)=E product_(a in A) g o T^a.                     (3.1)
```

### Theorem 3.1 (translation is the only universal pattern identity)

For finite sets `A,B subset Z`, the following are equivalent.

1. `M_A(g)=M_B(g)` for every two-sided irreducible aperiodic finite-state
   Markov shift and every sign observable depending on its state at time
   zero.
2. `B=A+h` for some `h in Z`.

The systems in item 1 are invertible and mixing.

#### Proof

If `B=A+h`, invariance of the measure gives the equality.

Conversely, suppose that `A` and `B` are not translates.  Choose `L` so
large that their reductions modulo `L` are not translates in `Z/LZ`.
This is possible because the two sets are finite: for `L` larger than all
relevant integer differences, a modular translation equality would lift
to an integer translation equality.

For a sign word `w in {-1,1}^(Z/LZ)`, define the cyclic orbit sums

```text
Phi_A(w)=L^(-1) sum_(t mod L) product_(a in A) w_(t+a),
Phi_B(w)=L^(-1) sum_(t mod L) product_(b in B) w_(t+b). (3.2)
```

These are Walsh polynomials.  The Walsh support of `Phi_A` is the
translation orbit `{A+t:t in Z/LZ}`, and the support of `Phi_B` is the
corresponding orbit of `B`.  The two orbits are disjoint.  Orthogonality of
Walsh characters therefore implies `Phi_A!=Phi_B`; choose a word `w` on
which their values differ.

Now take the Markov chain on `Z/LZ` with transition matrix

```text
P_epsilon(q,q+1)=1-epsilon,
P_epsilon(q,q)=epsilon,             0<epsilon<1.       (3.3)
```

Its stationary law is uniform.  It is irreducible because forward steps
go around the cycle, and it is aperiodic because every state has a
self-loop.  Its two-sided stationary shift is consequently invertible and
mixing.  Put `g(omega)=w_(omega_0)`.

As `epsilon->0`, every fixed finite two-sided path converges in law to a
uniform random phase followed by deterministic unit rotation.  Hence

```text
M_A(g)->Phi_A(w),             M_B(g)->Phi_B(w).         (3.4)
```

For all sufficiently small positive `epsilon` the two correlations remain
different.  This contradicts item 1 and completes the proof.  QED.

The theorem includes patterns with negative times; the two-sided reversed
chain converges to deterministic backward rotation on the negative side.
It also shows why an integer formula `n|->cn+h` with `c!=1` is not a
licensed identity.  It produces a new finite pattern, and unless that
pattern happens to be a common translate, some mixing finite-state process
distinguishes it.  Invertibility does not imply time-reversal invariance,
and replacing `T` by `T^c` does not preserve a fixed correlation.

### Corollary 3.2 (no cyclic implementation of a nonconstant hybrid)

Let the triangular array be as in Lemma 1.2.  Fix a matched row label `j`
and a nonconstant `ell:[s]->[k]`.  Set

```text
D_(j,M)={0,a_1(sigma_j(M)),...,a_s(sigma_j(M))},
H_(ell,M)={0,a_1(sigma_(ell(1))(M)),...,
              a_s(sigma_(ell(s))(M))}.                 (3.5)
```

Then `H_(ell,M)` cannot be a common translate of `D_(j,M)` for infinitely
many `M`.

#### Proof

If `H_(ell,M)=D_(j,M)+h_M`, stationarity and commutativity of the sign
product give

```text
E chi_(H_(ell,M))=E chi_(D_(j,M)).                    (3.6)
```

Along an infinite such subsequence the right side tends to `rho`, whereas
Lemma 1.2 makes the left side tend to zero.  Since `rho!=0`, this is
impossible.  QED.

Thus the literal one-orbit tag rules out, rather than creates, an exact
translation from a matched row to a rematched hybrid in the extracted
array.  Any proposed comparison must be asymptotic and must use more than
the finite orbit algebra.  Qualitative mixing gives no continuity metric
on two distinct large integer patterns; Section 5 makes this failure
uniformly sharp.

---

## 4. A Sidon Frobenius sunflower in the simplex field

Fix `s=r-1>=2`, a row count `N`, and an integer `M_0>=2`.  Put

```text
q_j=2^(M_0 j),       1<=j<=N,
F={0} union {q_j e_i:1<=i<=s,1<=j<=N} subset Z^s.     (4.1)
```

Let `lambda_P` be Haar measure on the binary algebraic field

```text
Omega_P={x in F_2^(Z^s):
 x_v+sum_(i=1)^s x_(v+e_i)=0 for every v},            (4.2)
P=1+u_1+...+u_s.                                      (4.3)
```

Write `H_v=(-1)^(x_v)`.

### Lemma 4.1 (exact hard-parity sunflower)

The restriction of `lambda_P` to `F` is uniform subject exactly to the `N`
independent equations

```text
H_0 product_(i=1)^s H_(q_j e_i)=1,
1<=j<=N.                                               (4.4)
```

Equivalently, conditional on `H_0`, the `N` remote rows are independent
and each is uniform subject to having product `H_0`.

#### Proof

In characteristic two,

```text
P^(q_j)=1+sum_(i=1)^s u_i^(q_j),                       (4.5)
```

so (4.4) holds.  It remains to show that these are all character
relations supported on `F`.

Let

```text
C=c_0+sum_(j=1)^N sum_(i=1)^s c_(i,j)u_i^(q_j)        (4.6)
```

and suppose `P|C`.  In the quotient by `P`, substitute

```text
u_s=1+sum_(i<s)u_i.                                    (4.7)
```

Using the Frobenius identity gives

```text
C mod P
 =c_0+sum_j c_(s,j)
  +sum_(j,i<s)(c_(i,j)+c_(s,j))u_i^(q_j).             (4.8)
```

All displayed monomials are distinct.  Therefore (4.8) vanishes exactly
when `c_(i,j)=c_(s,j)` for all `i,j` and
`c_0=sum_j c_(s,j)`.  This says precisely

```text
C=sum_j c_(s,j)P^(q_j).                               (4.9)
```

Haar duality proves the assertion.  QED.

### Lemma 4.2 (the lattice sample is Sidon)

Every nonzero oriented difference of two points of `F` has a unique
ordered representation.

#### Proof

First, the set `Q={0,q_1,...,q_N}` has unique nonzero oriented
differences.  For positive differences between nonzero powers,

```text
q_a-q_b=2^(M_0 b)(2^(M_0(a-b))-1),       a>b,          (4.10)
```

and the second factor is odd.  The 2-adic valuation determines `b`, after
which the odd factor determines `a`.  A difference `q_a-0=q_a` cannot
equal `q_c-q_d` with `d>=1`, since that would require
`2^(M_0(c-d))-1=1`, impossible for `M_0>=2`.

A difference of two points on distinct coordinate axes has one positive
and one negative nonzero coordinate, which identify both axes and both
elements of `Q`.  A difference on one axis reduces to the preceding
one-dimensional calculation.  A difference involving zero has only one
nonzero signed coordinate.  These cases are disjoint, proving uniqueness.
QED.

The spacing `M_0>=2` is necessary for this convenient proof: consecutive
powers contain the arithmetic progression `0,2^a,2^(a+1)`.

---

## 5. Mixing cyclic approximants with scalar Sidon times

We now retain both the sunflower law and the Sidon geometry inside finite
orbit diagrams of mixing `Z`-systems.

### Theorem 5.1 (mixing cyclic local universality)

Fix `r>=3`, `N`, `R>0`, and `epsilon>0`.  There exist

* an invertible mixing finite-state Markov shift `(Sigma,mu,T)`;
* one fair sign observable `G` depending on the state at time zero;
* integers `b_(i,j)`, `1<=i<=r-1`, `1<=j<=N`;

such that

1. `S={0} union {b_(i,j)}` has all nonzero oriented differences distinct
   and every two distinct points of `S` are more than `R` apart;
2. for every `ell:[r-1]->[N]`,

   ```text
   |E G product_i G o T^(b_(i,ell(i)))
     - theta^r 1_(ell constant)| <epsilon             (5.1)
   ```

   for any preassigned `0<theta<1` (the construction of `G` uses
   `theta`);
3. every correlation on a nonempty proper subset of one displayed row has
   absolute value below `epsilon`.

The same system approximates, in total variation within `epsilon`, the
entire finite site-noised sunflower law on the cells in `S`.

#### Proof

Start with the finite lattice diagram `F` of Section 4.  The cyclic
substitution argument of R-134 is recalled here because the extra Sidon
requirement is finite and can be built into the same choice.

For every binary character polynomial `C` supported on `F`, reduce it
modulo `P` by eliminating `u_s`, and clear its Laurent monomial
denominator.  There are only finitely many such `C`.  Choose positive
integers

```text
B_1<<B_2<<...<<B_s                                  (5.2)
```

successively so that Kronecker substitution

```text
u_i |-> z^(B_i)                                       (5.3)
```

sends every nonzero reduced numerator in this finite list to a nonzero
one-variable polynomial of degree below `B_s`.  Include in the finite list
all binomials corresponding to two distinct elements of

```text
(F-F)-(F-F).                                          (5.4)
```

The choice can also make every nonzero substituted difference larger than
`R`.  Consequently the homomorphism

```text
L(v)=sum_i B_i v_i                                    (5.5)
```

is injective on `F-F`; it separates distinct members of `F-F`, and hence
`L(F)` is a scalar Sidon set.  Multiplying the initial scale and then
continuing the superincreasing choice supplies the requested gap.

Put

```text
P_B(z)=1+sum_i z^(B_i).                                (5.6)
```

The reduction and degree choice give, simultaneously for every character
supported on `F`,

```text
P|C  iff  P_B|C(z^(B_1),...,z^(B_s)).                 (5.7)
```

Therefore the uniform binary sequence satisfying the deterministic
recurrence

```text
z_(t+B_s)=z_t+sum_(i<s)z_(t+B_i)                      (5.8)
```

has at the sampled times `L(F)` exactly the Haar law of Lemma 4.1.

Replace (5.8) by

```text
z_(t+B_s)=z_t+sum_(i<s)z_(t+B_i)+xi_t,                (5.9)

```

where the `xi_t` are iid Bernoulli(`p`), `0<p<1`.  The `B_s`-bit state has
the uniform stationary law.  For each fixed innovation value the state
update is an affine permutation.  The controllability vectors of the new
bit are triangular and span the state space, so the chain is irreducible;
the zero state has a zero-innovation self-loop, so it is aperiodic.  Its
two-sided shift is invertible and mixing.  As `p->0`, every fixed sampled
law converges in total variation to the deterministic law (5.8).  Choose
`p` so small that the error on all cells of `L(F)` is below a tolerance to
be fixed at the end.

Independently adjoin iid signs `(E_t)` with `E E_t=theta` and define

```text
G_t=(-1)^(z_t) E_t.                                   (5.10)
```

The product is again a mixing finite-state Markov shift, and `G_t` is fair
because every `z_t` is a uniform bit.  In the ideal `p=0` law, Lemma 4.1
and independence of the site noises give

```text
E G_0 product_i G_(L(q_(ell(i))e_i))
 =theta^r 1_(ell constant).                           (5.11)
```

Indeed, the underlying binary character belongs to the span in (4.9) if
and only if all labels `ell(i)` coincide; if they do, it is one row check.
Every nonempty proper subset of a row is outside that span and has zero
moment.  Total-variation approximation transfers all these finitely many
moments with a common error below `epsilon`.  Set

```text
b_(i,j)=L(q_j e_i).                                   (5.12)
```

The Sidon and gap assertions were enforced above.  QED.

### Remarks on the stress model

1. Taking `theta^r` strictly between zero and one makes the retained
   coefficient genuinely soft.  The finite Markov recurrence can be as
   close to the ideal law as desired while all sampled gaps are as large
   as desired.  Therefore there is no rate-free finite-gap estimate which
   makes a matched row close to an independently rematched row uniformly
   over mixing systems.
2. Site-noising the hard sunflower gives exactly the one-row
   equality-pattern moments (5.11).  Its higher multirow visible moments
   are not asserted to equal those of the conditional-iid kernel (1.11):
   the hidden anchor noise can correlate several complete rows.  This does
   not weaken the finite rematching audit, whose proposed identity already
   fails on the one-row moments.  It prevents an incorrect claim that the
   local model realizes the whole R-108 directing kernel.
3. The system, recurrence length, sampling homomorphism, and observable in
   Theorem 5.1 depend on the finite row count and accuracy.  Diagonalizing
   these models into one fixed system with one fixed sign while retaining
   a uniform coefficient would be a different, theorem-strength task.

---

## 6. Consequence for the proposed partite-Ramsey bridge

The mechanism can now be audited without an appeal to the familiar
`N^(1-s)` density calculation.

* Lemma 1.1 shows that lower-order mixing itself canonicalizes a hybrid by
  its equality partition.  It does not identify the all-equal partition
  with any nonconstant partition.
* Formula (2.2) shows that separate role reindexing destroys each
  individual rematched diagonal unless the role labels remain literally
  tied.  This is an exact conditional statement, not an averaged loss.
* Theorem 3.1 proves that single-`Z` stationarity contributes only common
  translation identities at finite level.  An integer-affine role map is
  not an additional symmetry of a general orbit process.
* Corollary 3.2 shows that even a fortuitous common translation cannot map
  matched rows to a fixed nonconstant hybrid infinitely often in the
  actual bad extraction.
* Theorem 5.1 shows that arbitrarily large separation, scalar Sidon
  geometry, finite affine diagrams, and mixing of every finite
  approximating system still permit the matched/rematched discrepancy to
  be arbitrarily close to a fixed soft value.

This also explains the precise relation with the earlier grid tests.
R-104's tensor-code completion already shows that static all-dimensional
partite symmetry does not create fresh role noise.  R-137 retains literal
shared cells and every finite face orientation but still lacks the
fixed-source cyclic equation.  R-138 shows that empirical selector
symmetrization deletes the synchronized diagonal and that keeping it uses
a moving test.  Theorem 3.1 identifies the finite cyclic content which
those static models omit, while Theorem 5.1 shows that this finite content
is locally approximable by mixing `Z`-systems.  Therefore none of the three
static-to-dynamic bridges becomes valid merely after a Ramsey thinning.

Thus a successful rematching theorem must use an unbounded coherent family
inside the same fixed `(T,G)`.  It cannot be a consequence of partite
Ramsey alone, of a finite integer-affine map, of a universal mixing modulus,
or of any fixed list of orbit identities.  A conclusion that the
cross-stage coherence itself makes the all-equal color equal to the
nonconstant color, without a new intermediate invariant or estimate, is
equivalent to eliminating the original least-order defect.

---

## 7. Quantifier and circularity audit

1. In Lemma 1.1 the newest equality block has at most `r-2` cells, and it
   is mixed against one fixed earlier observable.  The invoked order is
   at most `r-1`, never `r`.
2. Lemma 1.2 converts iterated limits to one ordinary deterministic outer
   sequence.  It does not substitute a Cesaro, density-one, or ultrafilter
   limit.
3. The anchor is normalized by a common translation.  All estimates use
   absolute gaps, so negative and interlaced original times are allowed.
4. Theorem 3.1 uses only mixing finite-state two-sided Markov shifts in
   the separating direction.  The periodic cycle appears only as the
   `epsilon->0` comparison law; every actual separator has
   `epsilon>0` and is mixing.
5. The scalar Sidon property in Theorem 5.1 is imposed by injectivity on
   `F-F`; no multidimensional group action is substituted for the final
   one-dimensional Markov shift.
6. Theorem 5.1 is a finite-diagram local-realizability theorem.  It is not
   used as a `Z` counterexample, and no limit of its varying systems is
   declared mixing.
7. No independent role permutation is called a power of `T`.  The only
   exact orbit symmetry used is common translation, whose universal scope
   is classified by Theorem 3.1.

## 8. Registry diagnosis

**Mechanism.**  Extract a partite array of globally separated replicas,
canonically color its top rows by equality pattern, and seek an
independent-role rematching furnished by the fact that all cells belong to
one cyclic orbit.

**Strongest proved lemmas.**  The triangular equality-pattern theorem
(Lemmas 1.1--1.2), the exact conditional noisy-parity formula (1.11)--
(1.14), the classification of universal finite cyclic identities (Theorem
3.1), and the scalar-Sidon mixing Markov local-universality theorem
(Theorem 5.1).

**Exact unresolved step.**  Derive a new fixed-test consequence from the
coherence of all growing rows inside one fixed `(T,G)` which compares the
all-equal label type with a nonconstant type.  It must not be a finite
affine identity or a uniform-in-system gap estimate, since Theorems 3.1
and 5.1 exclude those possibilities.

**Strength.**  Merely asserting equality of those two types would kill the
least-order defect and is equivalent in strength to the target order-`r`
statement.  A useful next lemma must expose a weaker cross-stage invariant,
compactness mechanism, or summable capacity estimate peculiar to the fixed
generator and fixed observable.

**Adversarial examples.**  The exact R-108 noisy-parity directing kernel,
the Frobenius simplex sunflower, scalar global-Sidon schedules, mixing
noisy companion recurrences, and the lazy-cycle Markov separators of
nontranslate finite patterns.

**Status.**  Partite Ramsey plus finite cyclic rematching is blocked at the
stated cross-stage step.  Reopen only with a genuinely unbounded
fixed-`(T,G)` identity; common-label density estimates, another finite
affine grid, or an unlicensed time reflection do not address the boundary.
