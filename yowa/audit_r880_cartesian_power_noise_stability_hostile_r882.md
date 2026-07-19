# R-882: hostile audit of R-880 Cartesian-power/noise-stability attack

## 0. Verdict

**PASS / PRODUCT GRAPH-CHANNEL PROVENANCE EXACT / CENTERED HGR NORM
TENSORIZES WITHOUT GAIN / FINITE POWERS DO NOT CREATE NORM ATTAINMENT /
BOOLEAN RANK AND NOISY-PARITY FIREWALL CORRECT / STRICT SAME-`T` GATE
REMAINS OPEN.**

The frozen R-880 survives independent hostile audit.  For every fixed finite
Cartesian power, the row joining really is the independent tensor power of
the original row joining and its remote-to-root conditional channel is
`K^(tensor m)`.  The centered product channel has operator norm exactly the
one-copy centered norm `q`; this follows from the full Hoeffding decomposition,
not from a heuristic iid analogy.  If `q=1` is not attained in one copy, no
finite tensor sector and hence no finite centered product channel attains it.

The remaining calculations also pass.  A synchronized pure role tensor has
squared response `theta^m`, an orthogonal one-copy catalogue retains `theta`,
and a packet-output hardening has exact role-flattening rank equal to its
nonconstant Walsh support.  Odd majority therefore has rank `2^(m-1)`.  The
noisy-parity model realizes the claimed strict channel and all proper-face
products, while being honestly excluded as a positive-entropy, non-graph
firewall.  Letting the number of copies vary with the graph row does not
produce the one fixed system and fixed bounded pure-role reader required by
the norm-one exclusion.

The important `q=1` qualification is correctly retained.  R-880 does not
claim that an already existing norm-one reader outside the bounded pure-role
syntax is ruled out; nor does it claim that its selected strict response
equals the full HGR norm.  It establishes a no-go for independent-copy
amplification, not the same-one-`T` strict Schur release.

Accordingly R-880 proves neither `G_s`, the least-order induction step,
universal multiple mixing, nor Rokhlin's theorem.

---

## 1. Frozen provenance and audited input

The primary manifest
`cartesian_power_noise_stability_attack_r880.sha256` has SHA-256

```text
f122b1aed577baff009977e959606f9afd2281af8a7b4836b1411acb76a49b3c.
```

It freezes

```text
7e0cfde531f0a1f3339be0d663d11b31da934ee6e1d8cd9086a25aa87860f22c
  r880_cartesian_power_noise_stability_attack.md

66c1ce3ce96518fec9f763b025277ab6b648092bf9f3c2ebaa1827728026914b
  verify_r880_cartesian_power_noise_stability_attack.py
```

and pins the audited R-865, R-870, R-871 and R-875 inputs.  Every manifest
entry and the primary checker pass.  The relevant one-row data are

```text
lambda_j=(id,T^(n_(1,j)),...,T^(n_(s,j)))_*mu ->lambda,
Kf=E_lambda[f(x_1,...,x_s)|x_0],
v=phi_1 tensor ... tensor phi_s,
0<theta=||Kv||_2^2/||v||_2^2<1.                         (1.1)
```

Every proper marginal of `lambda` is product, so the remote marginal is
`mu^s`.  Thus `K:L2(mu^s)->L2(mu)` is a positive bistochastic contraction,
maps constants identically, and maps centered functions to centered
functions.  Since `v` is centered and has nonzero response,

```text
0<sqrt(theta)<=q:=||K_0||<=1.                            (1.2)
```

Nothing in (1.2) identifies the selected ratio with `q`; R-880 explicitly
warns against that identification.

---

## 2. Cartesian graph provenance is exact

Fix one finite `m` and set `S=T^(x m)` on `(X^m,mu^m)`.  Before any limit,
the `(s+1)`-fold graph row of `S` is

```text
((x_l)_(l<=m),
  (T^(n_(1,j))x_l)_(l<=m),...,
  (T^(n_(s,j))x_l)_(l<=m))_*mu^m.                        (2.1)
```

Permuting coordinates from role-major to copy-major order identifies (2.1)
with `lambda_j^(tensor m)`.  Weak convergence of probability measures is
preserved by a fixed finite product, hence

```text
lambda_j^(tensor m)->lambda^(tensor m).                  (2.2)
```

The conditional expectation of a pure copy tensor
`f_1 tensor ... tensor f_m` under (2.2) factors into
`Kf_1 tensor ... tensor Kf_m`.  Density gives the full conditional channel
`K^(tensor m)`.  This is not a fiber product over one shared root: the roots
`x_1,...,x_m` are independent.

The time-separation quantifier is unchanged because every copy uses the same
integer row.  Standard cylinder approximation verifies, for fixed finite
`m`,

```text
T mixing through order s  =>  T^(x m) mixing through order s,
h(T^(x m))=m h(T)=0.                                      (2.3)
```

Therefore the finite-power experiment remains within the zero-entropy
least-failed-order class.  No unlicensed change of chronology occurs.

---

## 3. Centered HGR tensorization and nonattainment

Write

```text
L2(mu^s)=C1 direct-sum H_0,
L2(mu)=C1 direct-sum G_0,
K=1 direct-sum K_0.                                      (3.1)
```

The `m`-copy domain is the orthogonal sum of copy-Hoeffding sectors

```text
H_A=(tensor_(l in A)H_0) tensor
    (tensor_(l notin A)C1),       A subset [m].           (3.2)
```

The corresponding target sectors are mutually orthogonal, and on `H_A`
the product channel is `K_0^(tensor |A|)`.  Hilbert tensor-product norms
multiply, so for `A!=emptyset`

```text
||K_0^(tensor |A|)||=q^|A|.                              (3.3)
```

Taking the maximum over the finitely many centered sectors gives exactly

```text
||(K^(tensor m))_0||=max_(1<=r<=m)q^r=q.                 (3.4)
```

Equation (3.4) applies to any nonlinear hardening after that hardening has
been regarded as one centered element of the remote `L2` space.  Hence if
`q<1`, a nonzero centered hardening cannot equal its root conditional
expectation and cannot be an exact decoder.

### 3.1 The `q=1` nonattainment edge

Suppose `q=1` but `K_0` has no norm-attaining unit vector.  Let

```text
A=K_0^*K_0,       0<=A<=I,       ker(I-A)={0}.            (3.5)
```

For positive contractions `A,B`,

```text
I-A tensor B=(I-A) tensor I+A tensor(I-B).                (3.6)
```

Both summands on the right are positive.  A vector in the kernel of the
left side must lie in the kernel of `(I-A) tensor I`.  Since `I-A` is
injective, so is `(I-A) tensor I`; this follows directly from the spectral
theorem (no closed-range assumption is needed).  Induction gives

```text
ker(I-A^(tensor r))={0}                                  (3.7)
```

for every finite `r`.  Equality in the finite orthogonal sum (3.2) would
force equality in every nonzero component, so the whole centered product
channel also fails to attain norm one.

This argument says only that finite powering cannot create *attainment from
nonattainment*.  If `K_0` already attains one on a reader outside the fixed
bounded pure-role theorem, R-880 labels the case `OPEN / NOT LICENSED`.
That restriction is essential and is present in the frozen report.

---

## 4. Pure powers and orthogonal catalogues

Regrouping `v^(tensor m)` by graph role gives

```text
v^(tensor m)=tensor_(a=1)^s
  (tensor_(l=1)^m phi_a).                                 (4.1)
```

Each grouped role reader is fixed, bounded, nonzero and centered.  The
channel response factors copy by copy, whence

```text
||K^(tensor m)v^(tensor m)||_2^2/||v^(tensor m)||_2^2
  =theta^m.                                               (4.2)
```

Thus the one amplification that preserves literal rank one moves away from
the norm-one edge.

Alternatively, let `v_l` put `v` in copy `l` and constants in every other
copy.  Global centering makes distinct `v_l` orthogonal; centering of `Kv`
makes their responses orthogonal.  Therefore for arbitrary coefficients,

```text
||K^(tensor m) sum_l c_l v_l||_2^2
  /||sum_l c_l v_l||_2^2=theta.                           (4.3)
```

Across the split `role 1 | roles 2,...,s`, both families of factors indexed
by `l` are nonzero and orthogonal.  The matrix flattening of (4.3) therefore
has rank equal to the number of nonzero `c_l`.  Since flattening rank is a
lower bound for CP rank and the displayed decomposition gives the matching
upper bound, the claimed CP rank is exact.

---

## 5. Boolean hardening and exact majority rank

In the sign-valued subcase set

```text
H_l=product_(a=1)^s phi_a(x_(a,l)).                       (5.1)
```

Under the remote reference law, the roles and copies are independent fair
signs.  For centered `F:{-1,1}^m->R`, its Walsh expansion becomes

```text
F(H_1,...,H_m)=sum_(A!=emptyset) hat F(A)
  tensor_(a=1)^s product_(l in A)phi_a(x_(a,l)).          (5.2)
```

For each role, characters indexed by distinct sets `A` are orthogonal.
Flattening (5.2) across `role 1 | remaining roles` is consequently a
diagonal operator with one nonzero diagonal entry for every nonzero Walsh
coefficient.  Hence

```text
flattening rank=CP rank=#{A!=emptyset:hat F(A)!=0}.        (5.3)
```

For odd majority on `m=2n+1` signs, the coefficient on every set of size
`2j+1` is

```text
(-1)^j [binom(n,j)/binom(2n,2j)]
       [binom(2n,n)/2^(2n)],                              (5.4)
```

and all even coefficients vanish.  Every displayed odd coefficient is
nonzero.  Summing the odd levels yields

```text
rank(Maj_m(H_1,...,H_m))=2^(m-1).                         (5.5)
```

Thus packet-wise majority abandons the one-pure-role syntax exponentially.
Role-wise hardening retains that syntax, but is still subject to (3.4); R-880
does not conflate these two operations.

---

## 6. Noisy-parity firewall

Let `X,Y_1,...,Y_(s-1)` be independent fair signs, let `B` be independent
with `E B=rho`, and set

```text
Y_s=X B product_(a<s)Y_a,
H=product_(a=1)^sY_a=XB.                                 (6.1)
```

The joint density relative to the uniform law on the `s+1` physical signs
is

```text
1+rho X product_a Y_a.                                   (6.2)
```

Summing out any one coordinate kills the parity term, so every proper role
face is product.  Conditional expectation gives

```text
E[H|X]=rho X.                                             (6.3)
```

All remote Walsh characters except the complete packet are killed; hence
the centered channel has norm exactly `q=rho` and
`theta=rho^2`.  In `m` independent copies,

```text
E[chi_A(H)|X_1,...,X_m]=rho^|A| chi_A(X),                 (6.4)
```

so Parseval gives, for every centered `F`,

```text
||E[F(H)|X]||_2^2
 =sum_(A!=emptyset)rho^(2|A|)|hat F(A)|^2
 <=rho^2||F||_2^2.                                       (6.5)
```

Parity has squared ratio `theta^m`; odd majority with `m>=3` has positive
higher-level Fourier mass and therefore ratio strictly below `theta`.
Subtracting a large constant component does not change this centered bound.

This firewall repeats the root as well as the noisy observation.  A model
with many observations sharing one root is a different fiber joining and is
not `lambda^(tensor m)`.  The iid-time realization of (6.2) is Bernoulli and
has positive entropy; it is not a graph cluster of the fixed zero-entropy
transformation in the target theorem.  R-880 uses it only to delimit tensor
algebra, never as a counterexample.

---

## 7. Fixed-system and fixed-observable quantifiers

For each fixed `m`, `T^(x m)` is a legal single system.  Choosing
`m=m_j->infinity` simultaneously with the graph-row index instead changes
the system and the reader with `j`.  The closed `theta=1` argument requires
one fixed bounded pure-role tensor, exact conditional variance zero, and
strong convergence of its graph pullbacks.  A moving sequence of approximate
majorities, parities or ranks supplies none of these data.

Embedding all finite powers into a countable product does not fix the issue.
Finite-coordinate functions are dense, and for `q<1` the centered
conditional-expectation inequality extends by continuity with the same
constant `q`.  Meanwhile the proposed majority readers still move and their
role ranks still diverge.  R-880 correctly draws no conclusion about a
different shared-root construction; that is outside independent Cartesian
powering.

---

## 8. Audited scope ledger

```text
fixed finite Cartesian graph cluster = lambda^(tensor m);          PROVED
centered product-channel norm equals q;                            PROVED
q=1 nonattainment persists through finite powers;                  PROVED
pure synchronized response theta^m;                               PROVED
orthogonal one-copy catalogue response theta;                     PROVED
packet-majority role rank 2^(m-1);                                PROVED
noisy-parity proper faces and exact noise response;                PROVED

selected sqrt(theta)=full HGR norm q;                              NOT CLAIMED
q=1 attained outside bounded pure-role syntax is excluded;        OPEN / NOT LICENSED
same-one-T zero-entropy strict s-packet Schur release G_s;         OPEN
least-order induction / universal multiple mixing;                OPEN
Rokhlin's theorem;                                                 OPEN.
```

R-880 is therefore accepted unchanged.  Its negative conclusion is exact:
independent Cartesian copies alone do not convert the strict scalar witness
into the fixed exact pure-role decoder already excluded at `theta=1`.
