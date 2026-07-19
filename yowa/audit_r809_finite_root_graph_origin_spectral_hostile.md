# Hostile audit of R-809: exact scalar-mode reduction passes with one ergodicity correction

## 0. Audit verdict

**PASS WITH MINOR CORRECTION.**  Every central algebraic and spectral claim
in frozen R-809 survives independent audit:

1. a cluster eigenmode pulls back to norm-nonvanishing approximate modes
   on late literal rows with the correct finite-catalogue quantifiers;
2. fixed-block Riesz products localize strongly to root-of-unity point
   spectrum;
3. a bounded typed centered reader annihilates every finite product of
   endpoint point modes;
4. conjugate tensoring turns **any** scalar cluster eigenmode into a
   nonconstant invariant pure full top on a literal same-time graph cluster
   of `T times T`;
5. for a root of order `s`, the independent `s`-copy tensor gives the same
   reduction without conjugates;
6. the periodic-secret and moving-Rokhlin-color examples have the stated
   proper-face and fixed/moving-color scope.

One sentence in Section 5 is false as written.  The frozen report calls the
periodic-secret joining “nonergodic over the periodic secret.”  In its own
coordinates the diagonal action is

```text
(C,X^(1),...,X^(r-1))
 ->(zeta C, shift X^(1),...,shift X^(r-1)).         (0.1)
```

Because `zeta` is primitive of order `s`, `C->zeta C` is one transitive
cycle on the `s` roots and is ergodic.  The product Bernoulli shift is weakly
mixing, and a weakly mixing system times an ergodic system is ergodic.
Therefore the joining is **ergodic but not weakly mixing**: its nonconstant
eigenfunction `F_top=C` has eigenvalue `zeta`.  It has a nontrivial finite
compact factor, not a nontrivial invariant sigma algebra.

This correction strengthens rather than weakens the firewall.  Even an
ergodic joining of mixing marginals with all strict process marginals
product can carry the finite-root pure-full-top eigenmode.  The correction
does not affect invariance of the joining law, the eigenfunction equation,
proper-face productness, or the statement that no off-diagonal graph
counterexample was constructed.

The primary bundle is frozen and is not edited.  Any downstream summary
must use “ergodic but not weakly mixing, with a finite cyclic compact
factor,” and must not repeat the frozen word `nonergodic` as a mathematical
conclusion.

---

## 1. Frozen-bundle integrity

The audited primary hashes are

```text
b06da9801397978e4270244278fa7acb0dc4f61c8b860658bf627b00bb6212fc
  r809_finite_root_graph_origin_spectral_attack.md

c0ee53b75c2d2118ef05635ebf280f6c11e43ee2ac26bc9f4d381769e80d4d06
  verify_r809_finite_root_graph_origin_spectral_attack.py

98a734b0cb70e7b83abf6e3bf1820e906fe9382f1c00bdfedf762b10e8f080f5
  finite_root_graph_origin_spectral_attack_r809.sha256
```

The manifest verifies all eight frozen report dependencies.  The primary
checker runs successfully and, after its pre-freeze repair, actually calls
the exact conjugate-origin/pure-face test.  It does not test the erroneous
ergodicity adjective; the audit checker does.

---

## 2. Pullback of cluster eigenmodes

For a literal graph row

```text
Gamma_j(x)=(T^(n_(1,j))x,...,T^(n_(r,j))x),        (2.1)
```

pullback is exactly a unital star homomorphism and intertwines diagonal
translation:

```text
Gamma_j^*(PQ)=Gamma_j^*P Gamma_j^*Q,
Gamma_j^*(conjugate P)=conjugate(Gamma_j^*P),
Gamma_j^*U_lambda=T Gamma_j^*.                     (2.2)
```

Let `U_lambda F=zeta F`, `||F||_2=1`, and approximate `F` by one bounded
finite rectangle polynomial `P` with error `epsilon`.  Unitarity gives

```text
||U_lambda P-zeta P||_2<=2epsilon,
||P||_2>=1-epsilon.                                (2.3)
```

Both squared norms in (2.3) expand into one finite fixed rectangle
catalogue.  Weak convergence of the literal graph joinings therefore gives
on every sufficiently late row

```text
P_j=Gamma_j^*P,
||TP_j-zeta P_j||_2<=3epsilon,
||P_j||_2>=1-2epsilon.                             (2.4)
```

The row can also exceed an arbitrary prescribed cutoff.  Choosing
`epsilon_k downarrow 0` produces normalized approximate eigenvectors.
Mixing forces every weak cluster point to zero but does not force their
norms to vanish.

If `zeta^s=1`, telescoping is exact:

```text
T^sP_j-P_j
 =sum_(a=0)^(s-1)zeta^(s-1-a)T^a(TP_j-zeta P_j),

||T^sP_j-P_j||_2<=s||TP_j-zeta P_j||_2.           (2.5)
```

Thus the approximate finite-root branch reduces to a near-invariant family
for the mixing transformation `T^s`.  The finite Fourier filters in R-809
correctly give the converse phase decomposition.  Neither direction is a
uniform exclusion theorem.

The polynomial `P` may change with accuracy.  Only when the cluster mode is
already represented by one fixed finite polynomial are the same colors
frozen for the entire cofinal row sequence.  R-809 records this quantifier
boundary honestly.

---

## 3. Fixed-state Riesz localization

For fixed block length `L`, the induced spacers have

```text
g_i=c_iq^i,                  q=3^L,
c_i in C_L subset Z\{0},                            (3.1)
```

with `C_L` finite.  More generally take any `q>=2` and finite nonzero
coefficient set `C`.

If

```text
p_N(z)=product_(i<N)(1+z^(c_iq^i))/2              (3.2)
```

has `limsup |p_N(z)|>0`, monotonicity of the absolute partial products
makes their limit positive.  Hence every factor modulus tends to one and,
for `z=e^(2pi i theta)`,

```text
dist(c_iq^i theta,Z)->0.                           (3.3)
```

The expanding orbit `x_i=q^i theta mod 1` approaches the finite rational
state set

```text
D=union_(c in C){k/|c|:0<=k<|c|}.                 (3.4)
```

False transitions between states of `D` have a positive minimum circle
distance from `d->qd`.  Thus all sufficiently accurate transitions are
exact:

```text
d_(i+1)=q d_i mod 1.                              (3.5)
```

Small signed errors then obey `e_(i+1)=q e_i`; convergence to zero forces
eventual zero.  Therefore `theta` is rational and `z` is torsion.

At a torsion point, the factors take finitely many values.  Either factors
of modulus strictly below one occur infinitely often, forcing the product
to zero, or eventually every factor equals one.  Hence `p_N(z)` converges
for every `z`; off the countable root set it converges to zero.  Dominated
spectral convergence proves

```text
p_N(W)xi ->p_infinity(W)xi                        (3.6)
```

strongly for each fixed vector, with the limit in the closed sum of the
root-of-unity eigenspaces.  No uniform spectral gap near roots is used.

This statement depends on one fixed `q` and finite `C`; growing block
lengths are outside its scope.  It also occurs before the depth-moving
physical diagonal, exactly as the primary verdict says.

---

## 4. Centered reader release and its boundary

Let `JW=VJ`, where `V` is the Koopman unitary of a mixing source, and let
bounded endpoint eigenfunctions satisfy

```text
Wu_i=lambda_i u_i.                                 (4.1)
```

Their product `u=product_i u_i` is an eigenfunction with eigenvalue
`Lambda=product_i lambda_i`.  Intertwining gives

```text
VJ(u)=Lambda J(u).                                 (4.2)
```

If `Lambda!=1`, mixing has no such source eigenfunction, so `J(u)=0`.  If
`Lambda=1`, `J(u)` is invariant and therefore constant; source centering
kills it.  Thus

```text
P_0J(product_i u_i)=0.                             (4.3)
```

Truncating an eigenfunction on the invariant sets `{|u_i|<=N}` preserves
its eigenvalue.  Whenever the finite product is in the required `L2`
space, the truncated products converge by dominated convergence.  The
bounded finite calculation is therefore legitimate.

This is a termwise release.  A root spectral projection can contain an
infinite point-mode sum, and the actual physical map contains diagonal
multiplication and a moving terminal slot.  R-809 correctly refuses to
pass (3.6) through that unbounded/depth-dependent operation without a
uniform tail estimate.

---

## 5. Exact two-copy literal-origin reduction

Regroup two independent copies role by role:

```text
R((x_1,...,x_r),(y_1,...,y_r))
 =((x_1,y_1),...,(x_r,y_r)).                      (5.1)
```

For `S=T times T`, define

```text
widetilde Gamma_j(x,y)
 =(S^(n_(1,j))(x,y),...,S^(n_(r,j))(x,y)).         (5.2)
```

At every finite row,

```text
widetilde Gamma_j=R o (Gamma_j times Gamma_j).     (5.3)
```

Therefore its graph joining converges to

```text
Lambda=R_*(lambda tensor lambda),                 (5.4)
```

with exactly the same graph times.  No independently selected row sequence
is introduced.  Pairwise separation is unchanged, and `S` is mixing.

If every strict role face of `lambda` is product, then every strict grouped
face of `Lambda` is

```text
R_*[(mu^(tensor |I|)) tensor (mu^(tensor |I|))]
 =(mu tensor mu)^(tensor |I|).                    (5.5)
```

For **any** scalar point eigenvalue `zeta`, put

```text
H((x_i,y_i)_(i<=r))
 =F(x_1,...,x_r)conjugate(F(y_1,...,y_r)).         (5.6)
```

Then

```text
U_Lambda H=zeta conjugate(zeta)H=H,
||H||_2=1.                                         (5.7)
```

Conditional expectation on a strict grouped face factors:

```text
E_Lambda(H|I)
 =E_lambda(F|I) tensor conjugate(E_lambda(F|I))=0. (5.8)
```

Taking the empty face in (5.8) also gives `E H=0`.  Thus `H` is nonconstant,
invariant, norm one, and pure full top.  The scalar point branch is reduced
exactly to the invariant literal-origin branch on a product mixing source.

For approximate source modes `P_j`, the simple-tensor identity and triangle
inequality give

```text
||S(P_j tensor conjugate(P_j))-P_j tensor conjugate(P_j)||_2
 <=2||P_j||_2||TP_j-zeta P_j||_2.                 (5.9)
```

This retains the same graph times and fixed colors, but an approximate
invariant family may remain weakly null.

---

## 6. Exact independent s-copy reduction

If `zeta^s=1`, take `s` independent copies and regroup the same role across
copies.  The source is `T^(times s)`, still mixing, and the graph times are
unchanged.  Put

```text
H_s=F tensor ... tensor F.                         (6.1)
```

Then

```text
U H_s=zeta^sH_s=H_s,
||H_s||_2=1,                                       (6.2)
```

and for every strict grouped role face

```text
E(H_s|I)=E(F|I)^(tensor s)=0.                     (6.3)
```

Again the empty face gives zero mean, so `H_s` is nonconstant.  This is an
independent tensor power; it is not the pointwise power `F^s`, which may be
constant.

---

## 7. Periodic-secret firewall: corrected ergodicity

Let the marginal alphabet be the `s`-th roots, choose a uniform secret
`C`, take `r-1` free Bernoulli lanes, and set

```text
X_t^(r)=C zeta^t product_(i<r)(X_t^(i))^(-1).      (7.1)
```

The parametrization by `(C,X^(1),...,X^(r-1))` is bijective mod null sets.
Under the common time shift it becomes exactly (0.1).  The free-lane
product is Bernoulli and hence weakly mixing.  The finite rotation
`C->zeta C` is one ergodic cycle.  Consequently their product, and hence
the joining, is ergodic.

It is not weakly mixing because

```text
F_top=product_(i=1)^r X_0^(i)=C,
U F_top=zeta F_top                                (7.2)
```

is a nonconstant eigenfunction.  Every strict process subcollection is
product: if the last coordinate is included, at least one free Bernoulli
lane is omitted and absorbs the constraint by a coordinatewise Haar
bijection.  The secret remains uniform after conditioning on any strict
face, so `F_top` is pure full top.

This corrected firewall is stronger than the erroneous adjective in the
primary.  It still is not a pairwise-separated off-diagonal graph cluster,
and no graph counterexample follows.

---

## 8. Moving-color literal-row firewall

For tower height `L` divisible by `2s`, the root color on the Rokhlin tower

```text
g_L(S^tB_L)=zeta^t                                (8.1)
```

is centered and has norm tending to one.  Only entry and top boundary
levels contribute to `Sg_L-zeta g_L`; each pointwise defect is at most two,
so

```text
||Sg_L-zeta g_L||_2^2<=8/L.                       (8.2)
```

The centered half-tower color changes only at entry, midpoint, and exit,
giving the safe bound

```text
||Sh_L-h_L||_2^2<=9/L.                             (8.3)
```

On `D` independent mixing lanes, one root factor and `D-1` half-tower
factors have product norm bounded away from zero.  Telescoping gives

```text
||TH_(L,n)-zeta H_(L,n)||_2
 <=[sqrt(8)+3(D-1)]/sqrt(L).                       (8.4)
```

Indexing the lanes by four endpoint groups and the original roles makes
the product pure full top: deleting one role integrates four independent
centered factors to zero.  Every finite row has literal graph provenance
and exact multiplication/reroot identities.

The functions `g_L,h_L` change with `L`.  Only their finite range is fixed.
Therefore this is not a fixed-color cofinal graph counterexample and does
not refute the stated dispersion gate.

---

## 9. Corrected scope ledger

```text
cluster finite-root mode -> late literal approximate modes;       PASS
fixed-block Riesz law -> only torsion point spectrum survives;     PASS
bounded finite point-mode product + centered typed reader ->0;     PASS

any scalar cluster point mode
 -> invariant nonconstant pure full top on same-time graph cluster
    of T times T;                                                  PASS

order-s cluster mode
 -> invariant nonconstant pure full top on same-time graph cluster
    of T^(times s);                                                PASS

periodic-secret joining has all strict process faces product;      PASS
periodic-secret joining is ergodic;                                CORRECTED TRUE
periodic-secret joining is weakly mixing;                           FALSE
periodic-secret joining is nonergodic;                              FALSE

moving finite-palette Rokhlin colors
 -> fixed-color cofinal graph counterexample;                       FALSE

G_finite-root-literal-fixed-color-dispersion;                       OPEN
G_no-full-top-relative-compact-secret;                              OPEN R-803/R-806
uniform moving physical-diagonal transfer;                         OPEN R-790
block current-energy / continuation bridge;                        OPEN R-804

universal multiple-mixing theorem;                                 OPEN
graph-origin counterexample;                                       NONE CLAIMED.
```

Except for the corrected ergodicity sentence, the frozen R-809 scope is
accurate.  The audit proves no new exclusion theorem.

