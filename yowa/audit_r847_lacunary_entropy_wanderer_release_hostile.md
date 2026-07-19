# R-853: hostile audit of the lacunary-entropy wanderer release bundle

## 0. Verdict

**PASS / ACCEPTED UNCHANGED.**

The frozen R-847 bundle survives the requested independent audit.  In
particular:

```text
quantized common-secret mutual information                 PASS
maximal entropy on a prescribed-sparsity selector          PASS
infinite binary orthogonal-array firewall                  PASS
full weak-operator packet limit                            PASS
legal three-row / all-fifteen-differences selector         PASS
moving-range Schur complement Theta-Theta^2                PASS
constant-modulus relative-unitary compression              PASS
nonconstant moving-modulus carrier                         PASS
firewall and graph-origin scope                            PASS
```

No primary artifact was edited.  R-847 proves exact information and
three-row operator certificates, but explicitly leaves the scalar-power
graph-origin release open.  It proves neither multiple mixing nor a
same-one-`T` counterexample.

---

## 1. Frozen provenance and audit boundary

The primary manifest `lacunary_entropy_wanderer_release_r847.sha256` has
SHA-256

```text
fd10213cfb1f29283384f79d4a722b76dc2729ec3a4614b1b769a69e1c170c87
```

at audit time.  It pins the R-847 report and checker as

```text
8e30468df6f36416b71d73f49770eea251899123132f691555ee3f7114c03abd
  r847_lacunary_entropy_release_attack.md

b5ce01d338e66be4093e4232eb4fc92550bd753186e0b15e578fcd56f708e072
  verify_r847_lacunary_entropy_release_attack.py
```

and also pins its audited R-838 and frozen R-844 inputs.  The primary
manifest and primary checker both pass unchanged.  This audit checks only
what R-847 claims; it does not promote either of its open release gates to a
theorem.

The standing attained branch supplies a bounded finite-rank decoder

```text
F_j=v(T^(a_j)x,T^(b_j)x) ->f(x) strongly in L2,
|a_j|, |b_j|, |a_j-b_j| ->infinity,

v(y,z)=sum_r sigma_r conjugate(phi_r(y))psi_r(z),
s=||f||_2^2=sum_r sigma_r^2,
Theta=diag(sigma_r^2/s).
```

Boundedness of `f`, used for uniform packet bounds, follows from the
bounded decoder `v` and its strong `L2` limit.  Minimal rank gives
`0<theta_r<1` when `R>=2`.

---

## 2. Quantized common-secret information

Because all decoder rows converge to the same random variable on the same
probability space,

```text
||F_j-F_k||_2 <=||F_j-f||_2+||F_k-f||_2 ->0
```

whenever both indices tend to infinity.  Thus their scalar inner product
tends to `||f||_2^2=s`.

The finite-alphabet sharpening is also valid.  A nonzero centered `f` is
nonconstant.  One of its real or imaginary components is nonconstant, and
a continuity threshold for that component gives a Borel set `D` with

```text
0<P(f in D)<1,       P(f in boundary D)=0.
```

The continuous-mapping lemma for convergence in probability then yields

```text
alpha_j=1_D(F_j) ->alpha=1_D(f) in probability.
```

For two late rows, the union bound makes
`P((alpha_j,alpha_k)!=(alpha,alpha))` tend to zero.  Their joint laws
therefore converge in total variation on the four-point alphabet to the
diagonal law `(alpha,alpha)`.  Finite-alphabet entropy is continuous, so

```text
I(alpha_j;alpha_k) ->I(alpha;alpha)=H(alpha)>0.
```

This remains true after a diagonal choice making the four row times
pairwise separated.  For fixed `j`, both times in row `k` escape every
fixed integer; the within-row differences already escape by hypothesis.
Consequently the information certificate is a genuine moving-block
correlation.  Twofold mixing of individual fixed observables does not set
it to zero.

---

## 3. Exact quantifiers in the sparse entropy lemma

Fix a finite partition `P` and an arbitrary positive summable sequence
`(epsilon_l)`.  At stage `l`, after `n_1,...,n_(l-1)` are fixed, the join

```text
Q_(l-1)=join_(i<l) T^(-n_i)P
```

is one fixed finite partition.  Mixing, applied to the finitely many pairs
of atoms of `Q_(l-1)` and `P`, makes their joint probability vector tend to
the product vector as `n->+infinity`.  Continuity on the finite simplex
therefore gives

```text
I(Q_(l-1);T^(-n)P)<epsilon_l
```

for every sufficiently large `n`.  One may simultaneously require
`n-n_(l-1)>l`, so the selected sequence is increasing and
`n_l-n_(l-1)->infinity`.

The entropy chain rule gives exactly

```text
H(join_(i<=l)T^(-n_i)P)
 >=l H(P)-sum_(i<=l)epsilon_i.
```

The reverse bound `H(join)<=lH(P)` is subadditivity.  Since the prescribed
error sum is finite, division by `l` squeezes the normalized entropy to
`H(P)`.  The construction works for every finite `P` in every mixing
system, including a mixing system whose Kolmogorov--Sinai entropy is zero.

There is no hidden uniformity claim: the next mixing threshold depends on
the already constructed join.  R-847 also correctly says that these freely
chosen sparse times need not coincide with the decoder rows.

---

## 4. Infinite binary orthogonal array

Write the independent seed as the coefficient vector `(S,R_1,R_2,...)`
over `F_2`.  For the nonzero finite vector `ell_t`, the two catalogue
variables have coefficient vectors

```text
Y_t : (0,ell_t),          Z_t : (1,ell_t).
```

Every catalogue vector is nonzero and no two displayed vectors coincide.
Over `F_2`, two distinct nonzero vectors are linearly independent.  Hence
every two individual variables in `{Y_t,Z_t:t>=1}` are independent fair
bits, including the two variables in one row.  At the same time

```text
Y_t+Z_t=S
```

for every row.

Enumerating `ell_t` as the binary expansion of the positive integer `t`
makes the first `N` forms span exactly

```text
m_N=floor(log_2 N)+1=ceil(log_2(N+1))
```

seed coordinates.  The first `N` row pairs recover `S` from any row and
recover the `m_N` seed coordinates from the spanning `Y` forms.  Thus the
seed-to-catalogue map is injective and

```text
H((Y_t,Z_t)_(t<=N))=1+m_N.
```

For two distinct rows, `ell_t` and `ell_u` are linearly independent; the
joint row pair is generated by the three independent forms
`S,Y_t,Y_u`.  Each row has entropy two, their joint entropy is three, and
their mutual information is exactly one bit.  This proves the claimed
infinite strength-two orthogonal-array firewall and its logarithmic total
entropy.

Its label `t` is a static seed catalogue, not a scalar-power orbit.  Making
the catalogue shift stationary while preserving the exact same `S` would
retain an invariant secret.  R-847 uses the example only to refute a
Shannon counting inference and does not call it a dynamical counterexample.

---

## 5. Full weak-operator limit

With `d_j=b_j-a_j`, change variables `r=T^(b_j)x` in a bounded matrix
coefficient:

```text
<w,Z_j u>
 =int conjugate(w(T^(b_j)x)) f(x)u(T^(a_j)x)dmu(x).
```

The attained graph joining and `f(x)=v(y,z)` on that joining send this to

```text
int conjugate(w(z))v(y,z)u(y)dmu(y)dmu(z)=<w,Au>,

(Au)(z)=int v(y,z)u(y)dmu(y).
```

Pairwise independence of the `(y,z)` marginal is exactly what replaces it
by `mu tensor mu`.  The Schmidt convention gives
`A phi_r=sigma_r psi_r`.

Moreover `||Z_j||<=||f||_infinity` uniformly.  Approximate arbitrary
`u,w in L2` by bounded functions and use this uniform operator bound on
both error terms.  The bounded-test convergence therefore extends to

```text
Z_j ->A in the full weak operator topology on L2.
```

No strong convergence of the multiplication operators, and no
multiplication of weak limits, is used here.

---

## 6. Legal three-row selector

For fixed `i`, full WOT convergence gives the matrix limit

```text
L_i=lim_(k->infinity) C_(i,k).
```

Sending `i` to infinity afterwards and testing its finitely many entries
gives

```text
L_i ->s^(-1)A^*A|_E=Theta.
```

Given `eta_l->0`, choose `i_l` late enough that `L_(i_l)` is
`eta_l`-close to `Theta`.  Choose `j_l>i_l` late enough that
`C_(i_l,j_l)` is close to `L_(i_l)` and `L_(j_l)` is close to `Theta`.
Finally choose `k_l>j_l` so that both `C_(i_l,k_l)` and
`C_(j_l,k_l)` are close to their respective `L` limits.  These are only
finitely many scalar conditions at each stage.

The packet times in row `m` are `-b_m` and `-d_m`.  Both escape every fixed
integer, while their difference has absolute value `|a_m|`.  At each of
the three selections one can therefore also impose that the new two times
avoid an `l`-neighborhood of every previously selected time and that their
own difference exceeds `l`.  This proves, with the exact order
`i_l<j_l<k_l`, that all

```text
binom(6,2)=15
```

time differences escape and simultaneously

```text
C_(i_l,j_l), C_(j_l,k_l), C_(i_l,k_l) ->Theta,
C_(j_l,j_l)->I.
```

The construction is triangular.  It does not assert convergence along an
arbitrary synchronized triple and does not multiply WOT limits.

---

## 7. Moving-range projection and the Schur return

Set `J_j=s^(-1/2)Z_j|_E` and `G_j=J_j^*J_j=C_(j,j)`.  Since `G_j->I`, it
is positive definite for every sufficiently late row.  The standard
finite-rank formula

```text
Pi_j=J_j G_j^(-1)J_j^*
```

is exactly the orthogonal projection onto `ran J_j`; it does not require
`J_j` itself to be an isometry.  Direct multiplication gives

```text
J_i^*(I-Pi_j)J_k
 =C_(i,k)-C_(i,j)G_j^(-1)C_(j,k).
```

Along the legal selector, inversion is continuous at `I`, so the limit is

```text
Theta-Theta^2=diag(theta_r(1-theta_r)).
```

Minimal rank at least two gives `0<theta_r<1` for every `r`; hence this
operator is strictly positive on `E`.  Its trace is exactly

```text
sum_r theta_r(1-theta_r)=1-Tr(Theta^2)=1-p.
```

The primary checker verifies a diagonal nonisometric shadow.  The hostile
checker below also verifies the projection formula for noncommuting
rational right-hand deformations of an explicit common-plus-wanderer Gram
dilation.

---

## 8. Constant and nonconstant modulus ledgers

If `|f|^2=s`, then `V_j=s^(-1/2)Z_j` is unitary on all of `L2`, because
both `V_j^*V_j` and `V_jV_j^*` are the identity.  With
`R_(i,j)=V_i^*V_j`, one has the literal cocycle identity

```text
R_(i,j)R_(j,k)=R_(i,k).
```

Let `P` project onto the fixed coefficient space `E` and put `Q=I-P`.
Inserting `P+Q` in the exact cocycle yields

```text
PR_(i,k)P
 =(PR_(i,j)P)(PR_(j,k)P)+PR_(i,j)Q R_(j,k)P.
```

The first three compressed relative operators are precisely the crossed
Grams and tend to `Theta`; the `Q` term consequently tends to
`Theta-Theta^2`.  Thus exact multiplication of the full unitaries is fully
compatible with failure of multiplicativity after finite-dimensional
compression.

For general modulus,

```text
V_jV_j^*=s^(-1)M_(U^(-b_j)|f|^2),
```

so exact relative composition instead reads

```text
R_(i,j)R_(j,k)
 =V_i^*[s^(-1)M_(U^(-b_j)|f|^2)]V_k.
```

The bracket has weak limit `I` against fixed tests, because its mean is
one.  Here both outer vectors move with the selected rows.  Replacing the
bracket by `I` is therefore an unproved higher-order same-sequence release,
not a consequence of ordinary mixing.  The general moving-range projection
calculation in Section 7 remains exact and does not need this replacement.

---

## 9. Scope verdict

The audited implications are exactly

```text
strong common decoder
  -> positive all-separated moving-row mutual information;       PROVED

mixing
  -> selectors with asymptotically maximal partition entropy;    PROVED

abstract strength-two rows + one shared secret
  -> logarithmic total row entropy is possible;                  PROVED

three triangularly selected graph packets
  -> positive return Theta-Theta^2 around the middle range;      PROVED

zero entropy or twofold mixing
  -> that moving return vanishes;                                NOT PROVED

literal one-T graph origin
  -> Schmidt-cycle / wanderer release;                            OPEN

twofold mixing
  -> mixing of all finite orders;                                OPEN

same-one-T graph-origin counterexample;                           NONE.
```

Accordingly the R-847 verdict is **PASS**, not `REPAIR` or `FAIL`.  Its
firewalls rule out several proposed proof shortcuts but do not settle the
universal Rokhlin implication.
