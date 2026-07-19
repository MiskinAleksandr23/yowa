# R-435: inner proper slabs versus outer recursive faces in the fourth-law hierarchy

> **R-438 update.**  The orientation diagnosis below remains correct for
> arbitrary complete outer-face tests and for the full-space R-405 model.
> It is not an obstruction to the special *uniform complete-grid average*.
> At finite scales that statistic is a composition of commuting normalized
> Koopman polynomials.  R-438 evaluates the literal innermost limit against
> a fixed outer-scale observable and proves the physical common/independent
> fourth-law gap without outer proper-block independence or a limit
> exchange.  References below to the physical fourth law as unavailable are
> superseded for this restricted statistic only.

## 0. Verdict

The fourth-law branches R-418/R-422/R-423 conflated two distinct directions
in the ordered one-`T` face hierarchy.

* The `r` blocks whose every proper family has product law are the
  **oldest innermost slabs**.  They are the roles across which the
  cochannel `C_d` is defined.
* The embeddings

  ```text
  J_(d,a):H_(d-1)->H_d,       a in [r],                       (0.1)
  ```

  for which the full dynamic identities

  ```text
  C_dJ_(d,a)=J_(d,a)^(tensor s)C_(d-1),
  C_d^*J_(d,a)^(tensor s)=J_(d,a)C_(d-1)^*                 (0.2)
  ```

  hold are the **newest outer faces**.  R-151 explicitly says that the
  newly adjoined outer slabs need not be product as complete systems.
  Even full-space pairwise orthogonality of their pullbacks is not
  certified: R-394's cross operators may be nonzero on new-layer vectors.
  Orthogonality is available on the persistent base-cell word sectors.

No direction currently certified by R-151/R-394/R-405 has both properties.
Consequently:

1. The scalar cumulant formulas, finite-rank Gaussian/chaos gap, full-top
   `L4` extension, and Jensen obstruction in R-418/R-423 are correct as
   **abstract theorems** for a recursively proper-block hierarchy.
2. The outer-proper-block proof did not apply to the actual common-word
   averages

   ```text
   B_[d]y=r^(-d/2)sum_(w in [r]^d)J_w^(tensor s)y,
   D_[d]y=(A_[d]^(tensor s))y                              (0.3)
   ```

   from outer independence alone.  The `J_w` in (0.3) are composites of outer-face
   embeddings, for which neither proper-family productness nor full-space
   pairwise orthogonality is known.  Persistent base-word copies are
   pairwise orthogonal, but that does not control their higher products.
   R-438 later proved the displayed uniform-average moment laws by unfolding
   the full sum into commuting finite-scale Koopman polynomials; it did not
   alter this verdict about the face algebras.
3. R-422's coefficient and countermodel audit survives, but its provenance
   verdict is reversed: it correctly proved that pairwise independence is
   insufficient, then incorrectly assigned the innermost proper-slab law
   to the outer `J_(d,a)` blocks.
4. R-405's full-space direct-limit construction is itself abstract
   conditional: its assumption `J_a^*J_b=0` on all of `H_(d-1)` is
   stronger than the physical ledger.  R-407 remains a correct audit of
   that abstract algebra and its stress models, not a proof of physical
   provenance.
5. R-426 Sections 1--3 and 5--6 survive unchanged: their Hilbert angles,
   root switches, residual decomposition, and selector costs use only
   orthogonality of persistent base-word copies and the forward/adjoint
   identities.  Its
   Section 4 quantitative `L4` no-go was initially conditional on the
   missing proper-block hypothesis; R-438 now supplies its moment premises
   physically for the uniform word statistics.
6. R-430's coefficientwise base-word amplification survives.  Its proof by
   outer child productness remains abstract, but R-438 independently
   restores physical fixed-moment Gaussianization and the imported R-423
   gap for uniform word averages.
7. The R-425/R-429 conditional-square lift remains fully valid.  It gives
   a genuine one-`T` proper-product cluster of arity at least five, but a
   high-arity base row does not exchange the two ordered limits or make
   its newest outer face algebras jointly product.

At the time of this audit the apparent frontier had two independent gaps:

```text
inner PI slabs  --missing compatible direction-->  outer C-recursion,
common words    --missing positive alignment----->  independent words.
                                                                  (0.4)
```

R-438 subsequently bypassed the first arrow for the uniform complete-grid
statistic by commuting its finite-scale averages, while leaving the general
outer-face statement false or unproved.  The positive
common-to-independent alignment arrow remains.

---

## 1. Canonical orientation ledger

Write the axes of `eta_d` from newest to oldest.  R-151's finite graph step
adjoins a new outer coordinate:

```text
G_m:Omega_(d-1)->Omega_d,
G_m z=(S_(d-1)^(p_i(m))z)_(i in [r]),

eta_d=lim_m (G_m)_*eta_(d-1).                            (1.1)
```

The outer zero face satisfies `pi_0G_m=id`.  More generally, fixing the
new outer label `a` gives a face map whose pullback is `J_(d,a)`.

The cochannel at the next level is not defined across these outer faces.
Regard `eta_(d+1)` instead as an `r`-joining of its **oldest innermost
slabs**.  Each slab has law `eta_d`; every proper family of those slabs is
product.  If

```text
C_d:H_d->H_d^(tensor s),       H_d=L2_0(eta_d),          (1.2)
```

then `C_d` is conditional expectation of one innermost slab given the
other `s=r-1` innermost slabs.

### 1.1 Why the cochannel recursion uses the outer face

At a finite outer graph stage, the map `G_m` acts separately on every
innermost slab:

```text
(z_0,...,z_s) mapsto (G_mz_0,...,G_mz_s).              (1.3)
```

This transverse action is exactly what proves the no-leakage identities

```text
C_dJ_(d,a)=J_(d,a)^(tensor s)C_(d-1),                  (1.4)

C_d^*J_(d,a)^(tensor s)=J_(d,a)C_(d-1)^*.              (1.5)
```

For the zero face, R-151 proves these as (3.3) and (3.5), then obtains
`P_dJ_d=J_dP_(d-1)` for `P_d=C_d^*C_d`.  Role rerooting supplies the other
outer labels without changing the chronological depth direction.

Static face consistency alone gives only a compression.  R-151 records
the possible leakage term

```text
J_d^*P_dJ_d=P_(d-1)+L_d^*L_d.                           (1.6)
```

The dynamic outer graph calculation is what proves `L_d=0`.  No analogous
reducing theorem has been proved for an innermost-face embedding used as
the interlevel map.

### 1.2 What is known for the outer siblings

R-405 assumed on the full centered spaces that

```text
J_(d,a)^*J_(d,b)=1_(a=b)I       on H_(d-1).             (1.7)
```

For `a!=b`, this would be full-space pairwise orthogonality of the two
outer face algebras.  It is sufficient for the isometries

```text
A_d=r^(-1/2)sum_aJ_(d,a),
B_d=r^(-1/2)sum_aJ_(d,a)^(tensor s),                    (1.8)
```

and for the exact Hilbert intertwining `C_dA_d=B_dC_(d-1)`.

The physical hierarchy does not prove (1.7) on all of `H_(d-1)`.  Its
actual cross operator is

```text
R_(ab)^[d-1]=J_(d,a)^*J_(d,b),                          (1.9)
```

and R-394 allows this operator to be nonzero.  At the base,
`R_(ab)^[0]=0` on `H_0` by twofold mixing.  The interlevel reductions then
make cross operators kill persistent base-face copies.  Consequently
composite word embeddings satisfy

```text
J_u^*J_v=1_(u=v)I       on copies of H_0,               (1.10)
```

which is the word-sector orthogonality used safely in R-426/R-430.  New
martingale-layer vectors can have nonzero cross-face pairing, so the
full-space direct-limit maps in R-405 are not physically certified.

Even the hypothetical full-space (1.7) would not say that three or four
complete outer face algebras are product.  R-151 Section 1 states the
stronger boundary explicitly:

```text
the newly adjoined outer slabs need not be product as complete systems.
                                                                  (1.11)
```

R-394's provenance ledger likewise includes proper-slab products only in
certified directions, excludes axis exchangeability, and treats the outer
cross-face operators

```text
R_(ab)^[d]=J_(d+1,a)^*J_(d+1,b)                         (1.12)
```

through positivity, adjoints, commutativity, and interlevel reductions,
not through a joint product law for all outer siblings.

### 1.3 Direction table

| candidate direction | every proper block family product | full forward/adjoint interlevel recursion | status |
|---|---:|---:|---|
| oldest innermost slabs | yes | no corresponding reducing embedding theorem | certified only for privacy |
| newest outer `J_(d,a)` faces | no; only persistent word-sector orthogonality is known | yes, (1.4)--(1.5) | certified only for response transport |
| arbitrary axis permutation | not licensed | not licensed | exchanges ordered weak limits |
| reverse nested-limit hierarchy | outer products can be obtained | not the same dynamic recursion/law | different object |

There is therefore no certified common entry with two “yes” columns.

---

## 2. The ordered-limit obstruction is literal

At depth two, suppressing tests, the actual hierarchy has the order

```text
eta_1=lim_(m_1)Delta_(p(m_1)),
eta_2=lim_(m_2)Gamma_(p(m_2))_*eta_1.                    (2.1)
```

Unfolding an `eta_2` moment gives

```text
lim_(m_2) lim_(m_1)
 int product_(i,a)
 f_(i,a)(T^(p_i(m_1)+p_a(m_2))x)dmu(x).                (2.2)
```

For fixed `m_1`, the functions carried by the `a`-blocks are fixed when
`m_2` tends to infinity.  Lower-order mixing can then factor a proper
family of those outer blocks.  But that evaluates

```text
lim_(m_1) lim_(m_2),                                    (2.3)
```

the reverse of (2.2).  To use the result in the actual hierarchy one would
need a uniform mixing estimate for the moving `m_1`-block functions or a
double-limit commutation theorem.  Qualitative mixing supplies neither.

Conversely, in (2.2) the `m_1` limit is taken while the outer stage is
fixed.  This is the order which preserves the old innermost proper-slab
law and, after the `m_2` graph step, yields the transverse cochannel
identity (1.4).  The price is that the new outer blocks are not proved
jointly product.

Relabelling the axes cannot fix the order.  R-151 notes that permuting
outer coordinate positions exchanges nested weak-limit scales and is not
a symmetry of the full ordered channel.  R-394 permits role relabelling
inside one marked row, but explicitly does not include axis
exchangeability of successive depth limits.

Thus the missing compatibility is not terminological.  It is the equality
of two ordered iterated limits, precisely the operation the hierarchy was
designed not to assume.

---

## 3. What the fourth-law calculation actually assumes

The cumulant calculation itself is elementary and correct.  Suppose at
each level one has identically distributed blocks

```text
X_(d,0),...,X_(d,r-1)                                    (3.1)
```

such that every proper family of their complete sigma algebras is product.
For

```text
Z_d=r^(-1/2)sum_(a<r)X_(d,a),                            (3.2)
```

every cumulant of order `k<r` is multiplied by

```text
r^(1-k/2).                                               (3.3)
```

At `r>=5`, the fourth moment therefore satisfies

```text
E Z_d^4
 =3(EZ_0^2)^2+r^(-d){EZ_0^4-3(EZ_0^2)^2}.              (3.4)
```

The vector Wick calculation, common-word fourth law, independent-role
decoupled-chaos limit, full-top `L4` density argument, and Jensen no-go all
follow under the same recursively proper-block hypothesis.

### 3.1 Pairwise orthogonality is insufficient even at one level

Let `r=5`, take independent fair signs `A,B,C,D`, and put

```text
X_0=A,       X_1=B,       X_2=C,
X_3=ABC,     X_4=D.                                      (3.5)
```

The five variables have the same centered sign law and every pair is
independent.  Thus their centered pullbacks satisfy even the stronger
scalar analogue of R-405's full-space `J_a^*J_b=0`.  But

```text
E X_0X_1X_2X_3=1.                                      (3.6)
```

Consequently

```text
E[5^(-1/2)sum_(a<5)X_a]^4=89/25,                       (3.7)
```

whereas the recursively product formula would give

```text
3+(1-3)/5=13/5=65/25.                                  (3.8)
```

The missing four-label term contributes exactly `24/25`.  Hence neither
isometry of the normalized outer-face sum nor pairwise word orthogonality
controls the fourth law.

This stress is not claimed to realize the complete marked one-`T`
hierarchy.  Its exact purpose is to refute the inference from the property
postulated in R-405, (1.7), to the proper-block premise required by (3.4).
The physical hierarchy does not even supply (1.7) on all new layers.

### 3.2 Correct abstract theorem

The surviving R-418/R-423 statement may be formulated as follows.

> Let `(Omega_d,nu_d)` be a probability hierarchy with pullback embeddings
> `J_(d,a)` such that, for every `d`, every proper family of the `r`
> complete `J_(d,a)` block algebras is product.  Suppose the normalized
> common and independent averages are formed by these same embeddings.
> Then the R-423 full-top fourth-law theorem and its Jensen obstruction hold
> exactly as written.

This theorem does not require one-`T` provenance.  Conversely, the present
one-`T` provenance supplies (1.4)--(1.5) on the full spaces and (1.10) on
persistent base-word copies, not the displayed proper-family hypothesis.
Calling the abstract theorem “physical” or applying it to the literal
outer-word response is the invalid step.

---

## 4. File-by-file correction ledger

### 4.1 R-418

The following parts survive unchanged under the abstract hypothesis:

* Proposition 1.1 and its vector form;
* the exact coefficients and uniform constants in Propositions 2.1--2.3;
* fourth-order Wick convergence in Theorem 3.1;
* the finite-rank Gaussian/decoupled-chaos gap in Theorem 4.1;
* Jensen's orientation in Corollary 4.2;
* independent-copy cumulant scaling.

The false scope claim is that the `J_(d,a)` appearing in the common-word
recursion are the certified proper slabs of the actual hierarchy.  They
are outer faces.  R-418 must therefore be labelled an abstract conditional
theorem, not a physical least-order theorem.

### 4.2 R-422

R-422 correctly proved:

```text
pairwise face orthogonality != proper-block independence.              (4.1)
```

Its finite enumerations, coefficient checks, small-arity formulas,
finite-rank range caveat, and Jensen orientation remain valid.  The audit
then made the exact identification its own stress forbids: it assigned
R-394's proper-slab law to the outer `J_(d,a)` blocks in R-405.  Statements
that Theorem 4.1 “survives for the physical hierarchy” must be replaced by
the abstract conditional theorem of Section 3.2.

### 4.3 R-423

The density of bounded finite tensors in the `L4` top sector, the uniform
operator bounds under recursively proper blocks, construction of the
infinite-rank decoupled Gaussian chaos, and strict inequality

```text
E Z_y^4>3||y||_2^4                                      (4.2)
```

are mathematically correct.  What fails is the opening assertion that the
physical common and independent outer-word averages satisfy the needed
recursion.

For a base proper-product joining, the literal response

```text
y=C_0f                                                   (4.3)
```

is indeed a bounded full-top vector.  Base top-sector membership alone does
not prove the moment laws for `B_[d]y,D_[d]y`, so the outer-block proof in
R-423 Section 6 did not apply to the actual cochannel hierarchy.  R-438
subsequently proved the same uniform-word conclusion by finite-scale
commutation, without changing the outer-face verdict.

### 4.4 R-426

R-426 Sections 1--3 are orientation-safe.  They use only:

```text
J_u^*J_v=1_(u=v)I,                                      (4.4)

C_(a,d)J_u=L_(a,u)C_(a,0),
C_(a,d)^*L_(a,u)=J_uC_(a,0)^*.                         (4.5)
```

Thus all of the following survive:

* common and independent maps are Hilbert isometries;
* their exact angle and distance;
* parastrophic root-switch invariance of the common sector;
* the common-plus-residual decomposition on independent input;
* orthogonality of the residual to one-cell blocks.

Sections 5--6 likewise use fixed orbit powers, twofold mixing, address
counting, and the same Hilbert identities.  They survive.

Only Section 4 and outcome item 4 import R-423's physical moment gap.  The
quantitative inequality

```text
liminf_d||P_dB_[d]y-D_[d]y||_4>0                       (4.6)
```

was initially conditional if only the abstract fourth laws were used.
R-438 establishes the two required fourth limits for the actual uniform
outer-word hierarchy, so this quantitative conclusion is now physical in
that scope.

### 4.5 R-430

R-430 Section 1 is pure Hilbert amplification from (4.4)--(4.5) and
survives.  Its type/cotype warning and finite-group secret-sharing stress
also survive.  Section 2 incorrectly treats the newly adjoined outer
`J_(d,a)` children as a proper family; that derivation remains abstract.
R-438 gives fixed-moment Gaussianization of the physical source and common
response by a different commuting-average argument and thereby restores
Section 3's uniform-statistic R-423 import.

### 4.6 R-405/R-407 and the earlier provenance notes

R-151 already states the correct distinction.  R-394's P-ledger also
distinguishes certified slabs, outer face channels, and cross-face Gram
operators, and explicitly rejects axis exchangeability.

R-405's algebra is correct under its abstract assumption (1.7), but its
physical sentence claiming (1.7) for all `H_(d-1)` is unsupported.  The
full-space isometries `A_d,B_d,D_d`, their direct limits, angle, and partial
isometry must therefore be read as abstract conditional constructions.
On the actual hierarchy, their restrictions to persistent base-word
sectors retain the corresponding finite-depth Hilbert formulas.

R-407 correctly audits the abstract R-405 algebra, its positivity boundary,
and its hard stress models.  It likewise does not restore full-space
one-`T` outer-face orthogonality; its claims about the original physical
hierarchy must be given the same conditional scope.

---

## 5. Why the high-arity conditional square does not repair the hierarchy

R-425/R-429 prove the genuine lift

```text
r mapsto2(r-1),       3->4->6,       4->6.              (5.1)
```

The output is an ordinary separated one-`T` cluster and every proper
individual-coordinate marginal is product.  Thus at one level it has an
exact full-top response at arity at least five.

However, the ambient transformation retains the original lower-order bad
row.  More importantly, restarting the ordered face hierarchy on the new
row again produces the orientation table of Section 1: the oldest inner
slabs inherit proper products, while the newest outer embeddings carry the
dynamic response recursion.  The base arity does not commute
`lim_(m_2)lim_(m_1)` with `lim_(m_1)lim_(m_2)`.

Therefore the lift removes the small-arity obstruction for a single marked
cluster but does not supply recursively proper outer blocks.  R-438 shows
that those blocks are not needed for the uniform `B_[d],D_[d]` moment
calculation: the lift supplies `r>=5`, and finite-scale commutativity
supplies the physical fourth law.  It and the orientation correction are
fully compatible.

---

## 6. Exact reopen criteria

There are three logically distinct ways to restore a physical fourth-law
argument.

### 6.1 Outer proper-block theorem

Prove, from the marked one-`T` origin, that for every depth `d` and proper
`I subsetneq[r]`,

```text
Law((outer face a)_(a in I))
 =eta_(d-1)^(tensor I),                                 (6.1)
```

for the very outer face maps whose pullbacks satisfy (1.4)--(1.5).  This
is an ordered double-limit theorem; pairwise mixing proves only `|I|=2`.

### 6.2 Inner response recursion

Construct embeddings in the certified innermost proper-slab direction and
prove both forward and adjoint no-leakage identities for them, with one
fixed response transported coherently through depth.  Static face
compression is insufficient because of the possible positive leakage
term in (1.6).

### 6.3 A new statistic linking the two directions

Keep inner proper slabs for Gaussianization and outer embeddings for
response transport, but build a positive, uniformly controlled map between
the corresponding statistics.  Such a map must solve both the ordered
direction mismatch and the common-word/independent-word alignment.  It is
strictly stronger than the Markov bridge previously sought only after
assuming the physical R-423 gap.

R-438 realizes the moment part of this criterion for the uniform complete
grid sum.  It does not build the positive map requested above: Jensen in
fact shows that an exact state-preserving map in the common-to-independent
direction is impossible once the moment gap holds.  The remaining task is
therefore a different nonattenuating physical bridge or a mechanism turning
its impossibility into vanishing of the response.

---

## 7. Quantifier and correction audit

1. No axis has been renamed across depth.  Role permutation inside one
   marked row is allowed; chronological axis permutation is not.
2. The proper-product statement is about complete block sigma algebras,
   not only selected centered functions or Hilbert orthogonality.
3. The forward and adjoint identities are retained exactly in their
   proven outer-face orientation.
4. The fourth-law formulas are not declared false as abstract probability
   statements.  They are reclassified because their hypothesis is not
   established for the physical `J_(d,a)` blocks.
5. The pairwise sign stress (3.5) checks the first missing fourth-order
   coefficient; it is not advertised as a one-`T` counterexample.
6. R-405/R-407 remain valid abstract Hilbert/probability stress theorems;
   their full-space direct limits are not assigned to the one-`T`
   hierarchy.
7. R-442 proves that R-426's former residual sector is actually zero:
   parastrophic rerooting annihilates every nonconstant persistent word
   tuple, leaving only the aligned diagonal and the exact coefficient
   `beta_d`.  R-438 independently restores the physical `L4` lower bound
   for the uniform word statistics; it does not change this exact
   diagonal-support algebra.
8. R-425/R-429's high-arity cluster is unaffected; the failure occurs when
   one iterates a fixed-direction face hierarchy.
9. A positive common-to-independent comparison remains missing even in the
   abstract recursively proper setting.  Correcting the direction issue
   would restore that earlier frontier, not finish order descent.

**Updated status.**  Orientation audit completed.  No currently certified
hierarchy direction simultaneously has proper independence of every
proper family and the full forward/adjoint cochannel recursion.  Full-space
outer orthogonality assumed in R-405/R-407 is also not physically
certified; only persistent word-sector orthogonality is.  R-438 nevertheless
proves the R-418/R-423 Gaussian/chaos gap for the actual *uniform* outer-word
statistics by a special commuting-average argument.  It does not validate
general outer-face product claims.  R-426's word-sector/root-switch and
fourth-law no-go results therefore both apply physically to their uniform
statistics; the nonattenuating positive bridge remains unresolved.
