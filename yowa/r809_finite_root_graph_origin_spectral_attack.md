# R-809: scalar compact torsion reduces exactly to the invariant literal-origin gate

## 0. Verdict

Finite-order torsion is not a separate literal-origin obstruction.  There
is an exact reduction, retaining every graph-provenance tag, from a scalar
eigenmode to an invariant pure full top on a finite Cartesian power of the
same mixing source.

Indeed, if a literal graph cluster `lambda` has a normalized pure-full-top
eigenfunction `F` with `U_lambda F=zeta F`, then on

```text
S=T times T,     Lambda=R_*(lambda tensor lambda),               (0.1)
```

the independently replicated function

```text
F tensor conjugate(F)                                      (0.2)
```

is invariant, norm one, and still pure full top after the two replicas are
regrouped role by role.  Moreover `Lambda` is literally the same-time graph
cluster of `S` along the original graph times.  No complex-conjugation or
origin license is missing.  This works for every scalar point eigenvalue,
not only roots of unity.  If `zeta` has order `s`, the alternative
`F^(tensor s)` is invariant as well.

Consequently the finite-root gate is subsumed, at the theorem-class level,
by the already open `lambda=1` literal full-top origin gate for finite
Cartesian powers of mixing systems.  This is a reduction, not an exclusion:
the class of mixing systems is closed under finite Cartesian products, but
no frozen theorem rules out the resulting invariant literal graph cluster.

There are two further exact positive statements about the fixed-block
physical route.

1. For consecutive complement blocks of one fixed length `L`, write

   ```text
   q=3^L,
   g_i=c_i q^i,                 c_i in C_L,         (0.3)
   ```

   where `C_L` is the finite nonzero balanced-digit set produced by the
   oriented block words.  Then

   ```text
   p_N(z)=product_(i<N)(1+z^(g_i))/2               (0.4)
   ```

   tends to zero at every `z` which is not a root of unity.  Consequently
   `p_N(W)` converges strongly to a vector supported only on root-of-unity
   eigenspaces of `W`.  Continuous spectral mass, even if it accumulates
   arbitrarily close to finite roots or to `1`, contributes zero for every
   one fixed spectral vector.  The primitive-cube-root obstruction in R-804
   is therefore the sharp point-spectrum obstruction for this fixed-block
   Riesz law, not evidence of a continuous spectral residual.
2. If a typed bounded source reader `J` satisfies `JW=VJ` and `V` is the
   Koopman operator of a mixing source, then every finite product of bounded
   endpoint eigenfunctions is killed after source centering:

   ```text
   P_0J(u_1...u_k)=0.                               (0.5)
   ```

   Indeed its eigenvalue is `lambda_1...lambda_k`; a nontrivial value has
   zero source image, while eigenvalue one has constant source image and is
   removed by `P_0`.

Together, (0.3)--(0.5) show that a completed fixed-block complement Riesz
average has no **spectral** obstruction after a licensed bounded physical
transfer except possible root atoms, and those atoms are annihilated
termwise by the centered intertwining reader.

The missing license is material.  The actual physical channel contains a
diagonal multiplication/conditional-square reader and a moving terminal
slot.  Strong convergence before that reader does not provide the uniform
tail bound needed to pass the whole root spectrum or the continuous error
through it.  This is the R-790 physical-diagonal boundary.

At the joining level, a nontrivial finite-order eigenvalue still cannot be
excluded from literal graph origin by the frozen identities.  If a graph
cluster has a pure full-top eigenfunction `F` with

```text
U_lambda F=zeta F,                 zeta^s=1, zeta!=1, (0.6)
```

then bounded finite rectangle approximations pull back along late literal
graph rows to norm-nonvanishing approximate `zeta`-eigenvectors of the one
mixing source.  Their `s`-th iterates are approximate invariant vectors for
the mixing transformation `T^s`.  Mixing permits weakly-null approximate
eigenvectors, so this is not a contradiction.

Finite graph multiplicativity, the order-`s` cycle, and all reroots transport
the mode exactly but delete no role.  The pointwise power `F^s` can collapse
to a constant.  The independent tensor powers (0.1)--(0.2), by contrast,
retain graph origin and pure-full-top orthogonality and give the exact
reduction to the invariant gate.

Two firewalls show the sharp scope.

* An invariant periodic-secret self-joining of mixing Bernoulli marginals
  has every strict process marginal product and a fixed-color pure full-top
  eigenfunction of any prescribed finite order.  It is not an off-diagonal
  graph cluster.
* In one fixed mixing Bernoulli product transformation, finite-valued
  Rokhlin tower colors give literal pairwise-separated graph rows carrying
  pure-full-top approximate `zeta` modes of fixed multiplicative degree.
  The palette is fixed, but the color functions change with the tower
  height.  Thus this is not a fixed-color cofinal graph counterexample.

The formerly separate finite-root origin statement is

### `G_finite-root-literal-fixed-color-dispersion`

No fixed finite color/polarization catalogue pulled back along one cofinal
pairwise-separated same-sequence graph family can retain a norm-nonvanishing
approximate eigenmode at a nontrivial root of unity in the pure full-top
sector.

For an **exact cluster eigenmode**, this gate reduces by (0.1)--(0.2) to
`G_no-full-top-relative-compact-secret`, the invariant literal-origin gate
already isolated in R-803/R-806, on the product source `T times T`.  For
moving approximate row modes it reduces to the R-806 near-invariant gate,
either by conjugate tensoring on `T times T` or, at order `s`, by passing to
`T^s` and applying finite Fourier phase filters.  Mixing permits the
resulting weakly-null approximate invariant family, so finite order supplies
no new soft uniformity theorem.

Thus R-809 exactly absorbs every scalar point-eigenmode branch into the
invariant literal-origin branch and also obtains a fixed-block spectral
localization lemma plus a finite-point-mode reader release.  It does not
prove invariant literal graph exclusion or the uniform physical-diagonal
transfer.  R-803 centered fusion and the R-804 packet/current-energy
chronology remain open.  No universal multiple-mixing theorem and no
graph-origin counterexample is claimed.

---

## 1. Pullback of a hypothetical graph-cluster eigenmode

Let

```text
Gamma_j(x)=(T^(n_(1,j))x,...,T^(n_(r,j))x),
lambda_j=(Gamma_j)_*mu ->lambda,                   (1.1)
```

where all pairwise time differences escape and the rows come from one fixed
cofinal graph sequence.  Let `U_lambda` be the diagonal Koopman action on
`L2(lambda)`.  The finite graph pullback is an exact unital star
homomorphism and exact intertwiner:

```text
Gamma_j^*(PQ)=(Gamma_j^*P)(Gamma_j^*Q),
Gamma_j^*(conjugate(P))=conjugate(Gamma_j^*P),

Gamma_j^*U_lambda=T Gamma_j^*.                     (1.2)
```

Suppose `U_lambda F=zeta F`, `||F||_2=1`, and `zeta^s=1`; assume also that
`F` belongs to the pure full-top
sector:

```text
E_lambda(F | every strict original-role face)=0.   (1.3)
```

Fix `epsilon>0`.  Choose one bounded finite rectangle polynomial

```text
P=sum_(ell=1)^R a_ell product_(i=1)^r f_(i,ell)(x_i) (1.4)
```

with

```text
||P-F||_(L2(lambda))<epsilon.                      (1.5)
```

The color list in (1.4) is finite and fixed before the graph row is sent
late.  Since `U_lambda` is unitary,

```text
||U_lambda P-zeta P||_2<=2epsilon,
||P||_2>=1-epsilon.                                (1.6)
```

Put `P_j=Gamma_j^*P`.  The squared norms in (1.6) expand into one fixed
finite rectangle catalogue.  Literal graph convergence therefore gives,
for all sufficiently late rows,

```text
||TP_j-zeta P_j||_2<=3epsilon,
||P_j||_2>=1-2epsilon.                             (1.7)
```

The same fixed finite catalogue transports every prescribed proper-face
test.  From (1.3) and conditional-expectation contraction,

```text
||E_lambda(P | face)||_2<=epsilon.                 (1.8)
```

Thus face leakage is `O(epsilon)` in the limiting catalogue; it does not
release the norm-one full top.

If `epsilon_k->0` and rows are chosen diagonally, (1.7) yields normalized
approximate `zeta`-eigenvectors in the source.  Every weak cluster point is
a genuine source `zeta`-eigenvector and hence zero by mixing.  The sequence
may remain norm one while converging weakly to zero.

For `zeta^s=1`, telescoping gives

```text
||T^sP_j-P_j||_2
 <=s||TP_j-zeta P_j||_2.                           (1.9)
```

Thus finite-order approximate torsion is a near-invariant family for the
mixing map `T^s`.  Rokhlin towers show that mixing does not forbid such
families.

The approximation polynomial may change when `epsilon` changes.  If the
cluster eigenfunction itself is one fixed finite rectangle polynomial, the
colors in (1.7) remain fixed for the whole cofinal sequence; excluding that
case is already the new gate stated above.  No frozen theorem proves it.

---

## 1A. Exact scalar-point reduction to the invariant origin gate

The preceding approximate-eigenvector discussion is not the sharpest
statement available at the cluster level.  There the scalar point mode can
be made invariant without losing literal origin.

Let

```text
R:(X^r)^2 -> (X^2)^r,
R((x_1,...,x_r),(y_1,...,y_r))
   =((x_1,y_1),...,(x_r,y_r))                     (1.10)
```

be role-by-role regrouping, put `S=T times T`, and define

```text
widetilde Gamma_j(x,y)
 =(S^(n_(1,j))(x,y),...,S^(n_(r,j))(x,y)).         (1.11)
```

Then the following identity is literal at every finite row:

```text
widetilde Gamma_j=R o (Gamma_j times Gamma_j),
(widetilde Gamma_j)_*(mu tensor mu)
 =R_*(lambda_j tensor lambda_j).                  (1.12)
```

Because products of weakly convergent probability measures converge,
(1.12) gives

```text
(widetilde Gamma_j)_*(mu tensor mu)
 -> Lambda:=R_*(lambda tensor lambda).             (1.13)
```

Thus `Lambda` is a same-sequence, same-time, pairwise-separated literal
graph cluster of the mixing system `S`; no independent row sequence was
introduced.  If every strict role marginal of `lambda` is product, then for
every strict `I subsetneq {1,...,r}`,

```text
Lambda_I
 =R_*((lambda_I) tensor (lambda_I))
 =(mu tensor mu)^(tensor |I|),                    (1.14)
```

so the proper-face provenance is retained as well.

### Proposition 1.1 (conjugate-tensor invariant reduction)

Suppose `U_lambda F=zeta F`, `||F||_2=1`, and

```text
E_lambda(F | sigma(x_i:i in I))=0
for every strict role face I.                     (1.15)
```

On the coordinates in (1.10), put

```text
H((x_1,y_1),...,(x_r,y_r))
 =F(x_1,...,x_r) conjugate(F(y_1,...,y_r)).        (1.16)
```

The product Koopman action gives, with no convention-dependent extra
phase,

```text
U_Lambda H
 =(zeta F) tensor conjugate(zeta F)
 =zeta conjugate(zeta) H=H.                       (1.17)
```

Moreover `||H||_2=1`, and tensor-product conditional expectation gives

```text
E_Lambda(H | sigma((x_i,y_i):i in I))
 =E_lambda(F|I) tensor conjugate(E_lambda(F|I))
 =0.                                               (1.18)
```

Hence `H` is a nonzero invariant pure full top of the literal cluster
`Lambda`.  In particular it cannot be a constant.  This argument applies
to every scalar unit-circle eigenvalue.  For `zeta^s=1`, one may instead
use `S=T^(times s)`, `Lambda=lambda^(tensor s)` after role regrouping, and
`H=F^(tensor s)`; its eigenvalue is `zeta^s=1` and (1.18) again factors.
The latter is an independent tensor power, not the possibly constant
pointwise power `F^s`.

The same calculation has an approximate finite-row form.  If
`||TP_j-zeta P_j||_2<=delta_j` and `||P_j||_2<=B`, then

```text
||S(P_j tensor conjugate(P_j))
      -P_j tensor conjugate(P_j)||_2
 <=2B delta_j.                                    (1.19)
```

Thus fixed-color approximate scalar modes become fixed-color approximate
invariants with the same graph times.  They may still be weakly null, so
(1.19) is a reduction to the R-806 near-one gate, not a contradiction.

Proposition 1.1 is an exact implication between gate classes:

```text
no invariant pure-full-top literal graph cluster
for every finite Cartesian power of every mixing source
 -> no scalar point-eigenmode pure full top
    in any literal graph cluster.                 (1.20)
```

Finite products of mixing systems are mixing, so (1.20) stays inside the
ambient theorem class.  It does not prove the premise and therefore does
not prove multiple mixing.

---

## 2. Fixed-block torsion localization

Take consecutive ternary complement blocks of one fixed length `L>=1`.
After orienting the top digit positively, every induced generator is

```text
g_i=3^(iL) c_i=q^i c_i,
q=3^L,

c_i=sum_(t=0)^(L-1) epsilon_(i,t)3^t,
epsilon_(i,L-1)=1,
epsilon_(i,t) in {-1,1}.                           (2.1)
```

The coefficient `c_i` belongs to one finite set `C_L` and is nonzero; in
fact the positive top digit dominates all lower digits.

### Lemma 2.1 (finite-state torsion localization)

Let `q>=2`, let `C` be a finite subset of `Z\{0}`, and let
`g_i=c_iq^i` with `c_i in C`.  Then

```text
limsup_(N->infinity)
 |product_(i<N)(1+z^(g_i))/2|>0
 -> z is a root of unity.                          (2.2)
```

**Proof.**  Write `z=e^(2pi i theta)`.  The absolute values of the partial
products decrease.  If their limit is positive, the individual factors
have modulus tending to one.  Since

```text
|(1+e^(2pi it))/2|=|cos(pi t)|,                    (2.3)
```

this gives

```text
dist(c_iq^i theta,Z)->0.                            (2.4)
```

Put `x_i=q^i theta mod 1` and

```text
D=union_(c in C){k/|c| mod 1:0<=k<|c|}.            (2.5)
```

Equation (2.4) says `dist(x_i,D)->0`.  Choose the nearest `d_i in D` for
all large `i`.  The set of nonzero transition gaps

```text
dist(qd-d',Z),                    d,d' in D         (2.6)
```

is finite and has a positive minimum.  Since `x_(i+1)=qx_i mod 1`, the
errors tending to zero force, eventually,

```text
d_(i+1)=q d_i mod 1.                               (2.7)
```

After choosing the small circle lifts, the remaining errors obey exactly

```text
e_(i+1)=q e_i.                                     (2.8)
```

They cannot tend to zero unless they are eventually zero.  Hence
`q^i theta=d_i` modulo one for some large `i`.  The right side is rational,
so `theta` is rational and `z` is a root of unity.  `QED`

For a root of unity, either the product tends to zero or (2.4) becomes exact
eventually, so the remaining factors equal one.  Therefore the pointwise
limit

```text
p_infinity(z)=lim_N p_N(z)                         (2.9)
```

exists for every `z` and is supported on the countable set of roots of
unity.

### Corollary 2.2 (strong spectral localization)

For every unitary `W` and vector `xi`, the spectral theorem and dominated
convergence give

```text
p_N(W)xi -> p_infinity(W)xi,                       (2.10)
```

and the limit belongs to the closed sum of root-of-unity eigenspaces of
`W`.  On the continuous spectral subspace the limit is zero.  No uniform
spectral gap near the roots is needed; a continuous measure assigns zero
mass to their countable set.

For `L>=2`, R-804's `>4` dominance is simultaneously available.  At
`zeta^3=1`, every block after the coordinate-zero block has `3|g_i`, so all
later factors equal one and the first nontrivial factor has modulus `1/2`.
This exactly realizes a surviving root atom in (2.10).

The lemma depends on a fixed block length, hence on one fixed base `q` and
one finite coefficient set `C_L`.  Arbitrary growing block lengths or an
unrestricted adaptive packet require a separate finite-state audit.

---

## 3. Exact centered reader annihilation of point modes

Let `W` be the endpoint Koopman unitary, `V` the Koopman unitary of the
mixing source, and let

```text
J:L2(endpoint)->L2(source),             JW=VJ       (3.1)
```

be the typed bounded Markov reader.  Let `P_0` remove source constants.

### Lemma 3.1 (finite point-mode release)

For bounded endpoint eigenfunctions

```text
Wu_i=lambda_i u_i,                    1<=i<=k,      (3.2)
```

put `u=u_1...u_k` and `Lambda=product_i lambda_i`.  Multiplicativity of the
endpoint Koopman operator gives

```text
Wu=Lambda u,
VJ(u)=J(Wu)=Lambda J(u).                            (3.3)
```

If `Lambda!=1`, source mixing has no such nonzero eigenfunction, so
`J(u)=0`.  If `Lambda=1`, `J(u)` is source invariant and hence constant, so
`P_0J(u)=0`.  Therefore

```text
P_0J(u_1...u_k)=0.                                 (3.4)
```

General Koopman eigenfunctions may be truncated on the invariant sets
`{|u_i|<=N}`; the truncations retain their eigenvalues.  Passing products of
those truncations to a limit still requires the integrability/dominating
bound of the expression in question.  R-809 invokes (3.4) only for bounded
finite polarized point modes, where no such passage is needed.

Combining Corollary 2.2 with Lemma 3.1 removes every finite root-eigenspace
term after a **bounded licensed** reader: `P_0J` vanishes on each eigenspace
and hence, by continuity, on their closed sum.  This includes the
finite-order equal-eigenvalue tensor sectors isolated in R-790.

It does not license

```text
P_0J Delta^*(moving terminal slot) p_N(W)Xi
 ->0                                                       (3.5)
```

without a uniform bound on the diagonal multiplication/reader and its root
tail.  Strong convergence in the enlarged endpoint tensor space is not
preserved by an unbounded or depth-moving `Delta^*`.  Formula (3.5) is the
remaining physical-diagonal transfer, not a spectral torsion question.

---

## 4. Why graph cycles and reroots do not delete the mode

At every finite graph row, (1.2) transports all polynomial relations
exactly.  If `P_j` has defect `delta_j=||TP_j-zeta P_j||_2`, then

```text
||T^sP_j-P_j||_2<=s delta_j.                       (4.1)
```

For bounded `P_j`, multiplicativity also gives

```text
||T(P_j^s)-P_j^s||_2
 <=s||P_j||_infinity^(s-1)delta_j.                 (4.2)
```

The new object repeats every original role `s` times.  It is an invariant
full top, not a term with one original role missing.  If the eigenfunction
is root-valued, `F^s=1`; the cycle collapses to the constant sector, which
centering kills but which yields no contradiction at the joining level.

This last collapse concerns the pointwise power in one copy only.  The
independent replica tensor `F tensor conjugate(F)` in Proposition 1.1 is
always norm one and pure full top, and its product joining retains literal
graph origin.  It therefore converts the scalar compact branch exactly to
the invariant compact branch without claiming a deleted role.

Rerooting at role `k` subtracts `n_(k,j)` from every graph time and applies
one common source translate.  Norms and the defect in (1.7) are unchanged.
All rerooted modes remain copies of the same full-top approximate
eigenvector.  Multiplying different reroots adds occurrences; it does not
create an independent replica or a deleted face.

The finite Fourier filters make the equivalence with the near-one gate
explicit.  If `omega_k=e^(2pi ik/s)`, put

```text
Q_k=1/s sum_(t=0)^(s-1) omega_k^(-t)T^t.           (4.3)
```

Then

```text
TQ_k-omega_kQ_k=omega_k/s (T^s-I),
sum_(k=0)^(s-1)Q_k=I.                              (4.4)
```

Hence a norm-nonvanishing approximate invariant for `T^s` has at least one
norm-nonvanishing approximate finite-root component, while a `zeta` mode
gives a `T^s` near-invariant by (4.1).  Excluding finite-root modes uniformly
is therefore the fixed-color spectral-dispersion problem for the mixing
map `T^s`, not a consequence of the finite cycle itself.

---

## 5. Fixed-color periodic-secret joining firewall

Fix an order `s>=2`, let `zeta=e^(2pi i/s)`, and let each marginal be the
Bernoulli shift on `s`-th roots of unity.  Choose a global uniform root `C`
and `r-1` independent Bernoulli root-valued processes

```text
X^(1),...,X^(r-1).
```

Define

```text
X^(r)_t=C zeta^t product_(i=1)^(r-1)(X^(i)_t)^(-1). (5.1)
```

The resulting law is an invariant `r`-fold self-joining.  Under one common
time shift the effective secret changes from `C` to `zeta C`, which has the
same uniform law.

Every strict subcollection of the coordinate **processes** has the product
Bernoulli law.  If the last process is absent this is immediate.  If it is
present, at least one free process is absent; for every fixed `C`, solving
(5.1) for that process is a coordinatewise bijection of product Haar
measure.  The resulting strict marginal is independent of `C`.

The fixed-color top character

```text
F_top(x_1,...,x_r)=product_(i=1)^r x_i(0)=C        (5.2)
```

satisfies

```text
U_lambda F_top=zeta F_top.                         (5.3)
```

It is centered, norm one, and its conditional expectation on every strict
process face is zero because `C` remains uniform after any coordinate is
omitted.  The constraint description is symmetric in the roles, so all
coordinate reroots/permutations and multiplication identities are
consistent.

Thus mixing marginals, fixed finite-valued colors, every proper face,
finite-order cycles and abstract reroot consistency do not algebraically
exclude a finite-root full top.

This joining is nonergodic over the periodic secret and is not claimed to be
a pairwise-separated off-diagonal graph cluster.  Promoting it to one would
construct precisely a forbidden higher-order graph limit and is not done.

---

## 6. Literal finite-row moving-color firewall

The remaining soft inference can be stressed inside actual graph rows,
while keeping its missing tag explicit.

Fix one mixing Bernoulli shift `S`, an order `s`, and tower heights `L`
which are multiples of `2s`.  Choose Rokhlin bases `B_L` with disjoint
levels through `L-1` and tower measure tending to one.

Define the root color

```text
g_L(x)=zeta^t       on S^tB_L, 0<=t<L,
       0             outside the tower.             (6.1)
```

The geometric sum over the levels is zero, so `g_L` is centered,
`||g_L||_infinity<=1`, and `||g_L||_2^2->1`.  The relation
`Sg_L=zeta g_L` fails only at the top and entry boundary, giving the safe
bound

```text
||Sg_L-zeta g_L||_2^2<=8/L.                        (6.2)
```

For the remaining lanes use the finite-valued centered half-tower color

```text
h_L=+1 on the first L/2 levels,
    -1 on the second L/2 levels,
     0 outside.                                    (6.3)
```

Then `||h_L||_2^2->1`, `||h_L||_infinity<=1`, and a boundary count gives

```text
||Sh_L-h_L||_2^2<=9/L.                             (6.4)
```

Fix `D` and take `T=S times ... times S` on `D` independent lanes.  On the
first lane use `g_L`, and on the others use `h_L`.  For arbitrary
pairwise-separated graph times `n_1,...,n_D`, put

```text
H_(L,mathbf n)
 =(g_L o S^(n_1)) product_(d=2)^D(h_L o S^(n_d)),  (6.5)
```

with each factor read from its own lane.  Lane independence gives a norm
bounded away from zero, uniformly in the graph times.  Product telescoping
gives

```text
||TH_(L,mathbf n)-zeta H_(L,mathbf n)||_2
 <=[sqrt(8)+3(D-1)]/sqrt(L).                       (6.6)
```

Every factor is centered.  Indexing the `D=4m` lanes by the four endpoint
groups and the `m` original roles makes the product a pure full top: deleting
one original role integrates out four centered independent factors.

For each `L`, (6.5) is the pullback of one finite-valued rectangle color
through a literal graph row of powers of the one mixing `T`.  Every finite
graph multiplication, common-translation, cycle and reroot identity holds
exactly.  The graph times may be chosen in one cofinal pairwise-separated
array.

The color functions `g_L,h_L` change with `L`.  Only their finite palette is
fixed.  Therefore (6.5) is a finite-catalogue/moving-color firewall, not a
counterexample to `G_finite-root-literal-fixed-color-dispersion`.  It proves
that source mixing, finite order, fixed degree, finite range, proper faces
and all finite graph identities cannot provide the missing uniformity unless
the **same fixed colors across the cofinal rows** are used quantitatively.

---

## 7. Remaining gates and final ledger

The fixed-block Riesz lemma improves the spectral ledger:

```text
fixed complement block length
 -> continuous endpoint spectrum killed strongly;              PROVED

same Riesz law
 -> only root-of-unity point modes can survive;                 PROVED

one bounded finite product of surviving point modes
 + typed centered intertwining source reader
 -> zero physical source image;                                PROVED

scalar point eigenmode in a literal graph cluster
 -> invariant pure-full-top mode in a literal graph cluster
    of the product mixing source T times T;                     PROVED
                                      conjugate tensor, same graph times

finite-order scalar mode of order s
 -> same invariant reduction on T^(times s);                   PROVED
                                      independent tensor, no conjugates
```

What remains is not a mysterious continuous torsion sector.  It is the
license to move these strong/pointwise conclusions through the actual
depth-dependent physical diagonal, plus literal graph spectral uniformity
if one tries to exclude the modes before that reader.

```text
hypothetical pure-top finite-root cluster eigenfunction
 -> late literal approximate root modes with fixed colors
    at each frozen accuracy;                                   PROVED

source mixing
 -> those norm-nonvanishing approximate modes cannot exist;    FALSE

root order s
 -> approximate invariance for mixing T^s;                     PROVED

finite graph multiplicativity + order-s cycle + all reroots
 -> deletion of one original role;                             FALSE

all strict product faces + fixed finite colors abstractly
 -> no finite-root full-top eigenfunction;                      FALSE
                                      periodic-secret joining

literal finite graph rows + moving finite-valued colors
 -> approximate finite-root pure full tops;                    PROVED
                                      Rokhlin firewall

same fixed colors along one cofinal literal graph sequence
 -> approximate finite-root spectral dispersion;               OPEN

exact-cluster scalar point branch
 -> G_no-full-top-relative-compact-secret
    on a finite product mixing source;                          REDUCED EXACTLY

G_finite-root-literal-fixed-color-dispersion
 for approximate moving rows;                                  OPEN / NOT SEPARATE

G_no-full-top-relative-compact-secret;                          OPEN R-803/R-806

fixed-block strong Riesz convergence before Delta^*
 -> convergence after the moving physical diagonal;            OPEN R-790

G_centered-four-row-cofinal-Fejer-fusion;                       OPEN R-803

block current-energy / good-continuation bridge;                OPEN R-804

universal multiple-mixing theorem;                              OPEN
graph-origin counterexample;                                    NONE CLAIMED.
```

## Frozen inputs

```text
r759_graph_homomorphism_firewall.md
r769_literal_origin_packet_reverse_attack.md
r785_finite_depth_graph_cycle_infinite_consistency_firewall.md
r790_adaptive_superincreasing_riesz_diagonal_attack.md
r799_crossed_partition_gram_variance_attack.md
r803_centered_four_row_cesaro_interchange_attack.md
r804_positive_block_subcube_packet_bridge_attack.md
r806_fixed_complexity_near_invariant_descent_attack.md
```
