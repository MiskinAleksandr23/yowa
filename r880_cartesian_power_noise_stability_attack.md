# R-880: Cartesian powers do not amplify the strict scalar gate to an exact decoder

## 0. Verdict

**NO STRICT-GATE RELEASE PROVED / EXACT MAXIMAL-CORRELATION
TENSORIZATION / PURE POWERS DECAY / BOOLEAN HARDENING EITHER STAYS STRICT OR
LEAVES THE RANK-ONE SYNTAX / FIXED-OBSERVABLE QUANTIFIER FIREWALL.**

Fix `s>=2` and the strict branch of the repaired R-865/R-871 reduction.  On
the one-row graph cluster there is a bistochastic Markov operator

```text
K:L2(mu^s)->L2(mu),                                         (0.1)
```

and one fixed bounded centered nonzero pure role tensor

```text
v=phi_1 tensor ... tensor phi_s,
rho_v=||Kv||_2/||v||_2=sqrt(theta),       0<theta<1.         (0.2)
```

The tempting amplification is to replace `T` by a Cartesian power
`S=T^(x m)`, use `m` independent copies of (0.2), and harden their packet
outputs by a sum, parity, majority, or another bounded Boolean function.
This is a legal operation for each **fixed finite** `m`: `S` is mixing,
has zero entropy, preserves the already known lower orders of mixing, and
its graph-row cluster is the product joining.  Nevertheless it does not
turn (0.2) into the exact norm-one pure-role decoder used in the closed
`theta=1` branch.

The exact obstruction is as follows.  Let

```text
K_0:L2_0(mu^s)->L2_0(mu),
q=||K_0||,                 sqrt(theta)<=q<=1.               (0.3)
```

Then for every finite `m`, after constants are removed,

```text
||(K^(tensor m))_0||=q.                                    (0.4)
```

Thus maximal correlation does not increase under independent Cartesian
copies.  In particular, if `q<1`, every centered hardening `F` satisfies

```text
|| E[F(remote copies) | root copies] ||_2
       <=q ||F||_2,                                        (0.5)
```

so no hardening can have zero conditional variance or yield an exact
decoder.  The most literal pure amplification is worse:

```text
V_m=v^(tensor m),
||K^(tensor m)V_m||_2^2/||V_m||_2^2=theta^m.               (0.6)
```

An orthogonal sum of one-copy packets keeps the squared ratio equal to
`theta`; it does not raise it.  A Boolean hardening of the **whole packet
outputs** expands into synchronized Walsh monomials.  Each monomial is a
pure tensor across the `s` roles, but their sum generally is not.  For odd
majority on `m` signs its exact role-flattening rank is `2^(m-1)`.  Hence
hardening consumes precisely the fixed rank-one multiplicative syntax
needed by the current arbitrary-arity Haar exclusion.

There is one important logical qualification.  The selected strict number
`sqrt(theta)` need not equal `q`.  If `q=1`, (0.4) alone does not exclude
other almost-decoders.  But finite tensor powers still do not manufacture
attainment:

* if norm one is not attained by `K_0`, it is not attained by any finite
  product channel on its centered space;
* if it is attained only by a non-product or unsuitable unbounded reader,
  the present rank-one Haar theorem does not apply;
* if it is already attained by a fixed bounded pure role tensor, that is
  exactly the old `theta=1` branch, and no amplification was needed.

Therefore the strongest valid conclusion is a no-go for the proposed
amplification, not a proof that the actual graph channel has `q<1`.

An exact noisy-parity model realizes every formula above.  It has all
proper role faces product, yet majority is strictly less informative after
centering and parity decays exponentially.  That model is Bernoulli and
has positive entropy; it is not a graph counterexample.  It proves only
that tensor algebra, independent repetition, lower-face information and
Boolean hardening cannot by themselves close the zero-entropy same-`T`
gate.

The remaining lemma is unchanged:

### `G_zero-entropy-same-T-s-packet-2s-cumulant-Schur-release(s)`

> For one fixed mixing zero-entropy transformation `T`, already mixing
> through order `s`, exclude a fully separated tail of fixed centered
> literal `s`-packets whose normalized crossed Gram tends to one strict
> number `0<theta<1`.  Equivalently, force a legal late three-row Schur
> release, or rule out the coherent nonzero pure `2s`-cumulants identified
> in R-875.

R-880 proves neither this lemma, the least-order induction step, universal
multiple mixing, nor Rokhlin's theorem.

---

## 1. Why each fixed Cartesian power is legal

Let the selected graph rows be

```text
lambda_j=(id,T^(n_(1,j)),...,T^(n_(s,j)))_*mu
          ->lambda.                                        (1.1)
```

For `S=T^(x m)` on `(X^m,mu^m)`, the same signed row times give, after
regrouping copy coordinates,

```text
(id,S^(n_(1,j)),...,S^(n_(s,j)))_*mu^m
       =lambda_j^(tensor m)
       ->lambda^(tensor m).                                (1.2)
```

The associated conditional Markov operator is therefore exactly
`K^(tensor m)`.  No timing is gained or lost: every full-separation
condition on the integers `n_(a,j)` is the same condition as before.

For finite `m`, standard product facts give

```text
S is invertible and mixing,
h(S)=m h(T)=0,
T mixing through order s  =>  S mixing through order s.    (1.3)
```

The last implication follows first on rectangular cylinder readers by
factorization over the `m` copies, then for bounded readers by finite
linear approximation.  Thus using one fixed `m` does remain inside the
least-failed-order setup.

What is not legal is to choose `m=m_j->infinity` while taking the graph-row
limit and then call the result a fixed-observable graph cluster.  That
changes the system and the observable with `j`.  The exact decoder and
strong graph-convergence argument in the `theta=1` branch requires one
fixed system and fixed bounded readers before the row index tends to
infinity.

---

## 2. Exact tensorization of the centered operator norm

Write the domain and target decompositions

```text
L2(mu^s)=C1 direct-sum H_0,
L2(mu)  =C1 direct-sum G_0.                                (2.1)
```

Because `K` is bistochastic, it preserves constants and integrals.  Hence

```text
K=1 direct-sum K_0.                                        (2.2)
```

The `m`-copy domain has the orthogonal Hoeffding decomposition

```text
L2((mu^s)^m)
 = direct-sum_(A subset [m]) H_A,
H_A=(tensor_(ell in A) H_0) tensor
    (tensor_(ell notin A) C1).                             (2.3)
```

The constant sector is `A=emptyset`; all other sectors are centered.  The
product channel preserves each label `A` and its restriction there is

```text
K_0^(tensor |A|),
||K_0^(tensor |A|)||=q^|A|.                                (2.4)
```

Orthogonality of the target sectors then gives

```text
||(K^(tensor m))_0||
 =max_(1<=r<=m) q^r=q,                                    (2.5)
```

since `0<q<=1`.  This proves (0.4)--(0.5), including for nonlinear
hardenings: after a bounded hardening is regarded as one element of the
remote `L2_0` space, linearity is applied only to conditional expectation,
not to the hardening itself.

This is the Hilbert-space form of tensorization of Hirschfeld--Gebelein--
Renyi maximal correlation.  No finite independent repetition of a strict
channel raises its centered maximal correlation.

### 2.1 The norm-one nonattainment edge

Suppose `q=1` but `K_0` has no norm-attaining unit vector.  Put

```text
A=K_0^*K_0,        0<=A<=I,        ker(I-A)={0}.            (2.6)
```

On a sector of size `r`, equality for `K_0^(tensor r)` would put a nonzero
vector in `ker(I-A^(tensor r))`.  For positive contractions,

```text
I-A tensor B=(I-A) tensor I + A tensor (I-B),              (2.7)
```

and both terms are positive.  Iterating (2.7) shows that equality at one
on a tensor sector requires equality at one in every active one-copy
factor.  Thus `ker(I-A^(tensor r))={0}`.  The orthogonal direct sum (2.3)
cannot attain one either.

This does not settle the alternative in which `K_0` already attains norm
one on some vector not covered by the bounded pure-role decoder theorem.
It isolates it: Cartesian powering creates no new attainment mechanism.

---

## 3. The three elementary amplification attempts

Normalize only for notation; the identities below do not require
`||v||_2=1`.

### 3.1 Pure synchronized tensor power

Across copies, take `V_m=v^(tensor m)`.  Regrouping first by graph role
instead of by product copy gives

```text
V_m=tensor_(a=1)^s Phi_a,
Phi_a=tensor_(ell=1)^m phi_a.                              (3.1)
```

Every `Phi_a` is fixed, bounded, centered and nonzero on `X^m`.  Thus
`V_m` has exactly the desired pure rank-one form across all graph roles.
But

```text
K^(tensor m)V_m=(Kv)^(tensor m),
||K^(tensor m)V_m||_2/||V_m||_2=rho_v^m,
squared ratio=theta^m.                                    (3.2)
```

For `0<theta<1` this moves away from the norm-one edge.

### 3.2 Orthogonal catalogue or average

Let `v_ell` place `v` in copy `ell` and constants in all other copies.
The vectors `v_ell` are mutually orthogonal, as are their responses.  For
arbitrary coefficients,

```text
W=sum_(ell=1)^m c_ell v_ell,
||K^(tensor m)W||_2^2/||W||_2^2=theta.                    (3.3)
```

So averaging independent packets preserves the strict coefficient.
Moreover, for `s>=2`, the displayed sum has exact role-flattening and CP
rank equal to the number of nonzero `c_ell`: the one-copy centered factors
are orthogonal on either side of the split `role 1 | roles 2,...,s`.

### 3.3 Role-wise hardening versus packet-wise hardening

There are two different operations which must not be conflated.

* Choosing centered bounded functions
  `Phi_a=F_a(phi_a(x_1),...,phi_a(x_m))` separately in each role keeps
  `tensor_a Phi_a` pure across the `s` graph roles.  It is therefore legal
  rank-one syntax, but it is still one vector in the domain of
  `K^(tensor m)` and is bounded by (0.5).  When `q<1`, it cannot decode.
* Applying a nonlinear function to the complete packet signs
  `H_ell=product_a phi_a(x_(a,ell))` couples the graph roles.  Its Walsh
  expansion is a sum of pure synchronized monomials, normally of growing
  rank.  The current Haar exclusion does not accept that sum as one
  multiplicative role decoder.

Thus retaining rank one does not beat maximal correlation, while the most
familiar hardenings that combine packet decisions abandon rank one.

---

## 4. Exact Walsh rank of packet-output hardening

Assume here that every one-copy role reader is a centered nonconstant sign,
and write

```text
H_ell=product_(a=1)^s phi_a(x_(a,ell)).                    (4.1)
```

For a centered function `F:{-1,1}^m->R`,

```text
F(H_1,...,H_m)
 =sum_(emptyset != A subset [m]) hat F(A) product_(ell in A)H_ell
 =sum_(A != emptyset) hat F(A)
      tensor_(a=1)^s [product_(ell in A)phi_a(x_(a,ell))]. (4.2)
```

For a fixed role, the bracketed readers indexed by distinct `A` are
orthogonal: a coordinate in the symmetric difference contributes the mean
of one centered sign.  They are nonzero.  The same holds for the tensor of
roles `2,...,s`.  Consequently the flattening of (4.2) across

```text
role 1 | roles 2,...,s                                    (4.3)
```

has singular values `|hat F(A)|` up to the harmless factor norms.  Hence

```text
Schmidt flattening rank = CP rank
 =#{A:hat F(A)!=0}.                                       (4.4)
```

This is not merely a loose upper bound from one expansion.

For odd majority with `m=2n+1`, symmetry and a direct binomial sum give,
when `|A|=2j+1`,

```text
hat Maj_m(A)=(-1)^j
 [binom(n,j)/binom(2n,2j)]
 [binom(2n,n)/2^(2n)],                                    (4.5)
```

and all even coefficients vanish.  Every number in (4.5) is nonzero, so

```text
rank(Maj_m(H_1,...,H_m))
 =sum_(j=0)^n binom(m,2j+1)=2^(m-1).                      (4.6)
```

Every fixed `m` gives finite rank, but only `m=1` gives rank one.  Sending
`m` to infinity therefore does not converge to a fixed finite-rank
decoder; it makes the mismatch with the current exclusion theorem grow
exponentially.

---

## 5. A sharp noisy-parity firewall

Fix `0<rho<1`.  In one copy choose independent signs

```text
X, Y_1,...,Y_(s-1) fair,
B independent with E B=rho,
Y_s=X B product_(a=1)^(s-1)Y_a.                            (5.1)
```

Then the complete remote packet sign is

```text
H=product_(a=1)^s Y_a=XB,                                 (5.2)
```

while every proper collection of at most `s` among the `s+1` physical
signs has product law.  Equivalently, the one-row density is

```text
2^(-(s+1)) [1+rho X product_a Y_a].                       (5.3)
```

The centered channel has exactly one nonzero synchronized Walsh singular
value, `rho`; hence `q=rho` and the one-copy squared packet response is
`theta=rho^2`.

Take `m` independent copies.  For every Walsh character
`chi_A(H)=product_(ell in A)H_ell`,

```text
E[chi_A(H)|X_1,...,X_m]=rho^|A| chi_A(X).                 (5.4)
```

Therefore every centered `F` obeys the exact identity

```text
||E[F(H)|X]||_2^2
 =sum_(A != emptyset) rho^(2|A|) |hat F(A)|^2
 <=rho^2 sum_(A != emptyset)|hat F(A)|^2
 =theta ||F||_2^2.                                        (5.5)
```

Equality is possible only with Fourier support on level one.  Parity uses
only the top level and has squared response `theta^m`.  Odd majority for
`m>=3` has nonzero Fourier mass on higher odd levels by (4.5), and therefore
has squared response **strictly below** `theta`, not closer to one.

This also closes a common normalization loophole.  A hardening can have
high raw agreement merely by being almost constant.  The constant part is
irrelevant to a mixing obstruction; after subtracting the mean and
normalizing the variance, (5.5) still applies.

The firewall has independent fresh root signs `X_ell`.  Repeated noisy
observations of one shared secret could indeed be majority-decoded with
vanishing error, but that is a different joining.  A fiber product in
which all copies share the same root is not `lambda^(tensor m)` and is not
the graph cluster generated by the Cartesian power `T^(x m)`.  Cartesian
powers repeat the entire experiment, secret included.

The iid-time version of (5.3) is Bernoulli and has positive entropy.  It
does not satisfy the same-one-`T`, zero-entropy graph-origin hypothesis.
Accordingly (5.5) is a sharp algebraic firewall, not a counterexample to
the remaining lemma or to multiple mixing.

---

## 6. Why `m->infinity` does not repair the argument

There are three separate failures.

1. **No numerical amplification.**  Pure powers give `theta^m`, averages
   give `theta`, and arbitrary centered hardenings are bounded by `q^2` in
   squared norm.  In the exact firewall, majority is strictly worse than
   one copy.
2. **No fixed reader.**  A sequence of majorities or parities on the first
   `m` coordinates changes with `m`.  The graph limit cannot use that
   moving family as the fixed observable required by multiple mixing or
   by the attained-decoder theorem.
3. **No fixed finite rank.**  Packet-output majority has rank `2^(m-1)`.
   Embedding all finite powers into a countable product does not turn this
   moving sequence into one fixed bounded finite-rank role tensor.  On the
   channel side, finite-coordinate sectors remain dense and the same
   maximal-correlation bound persists when `q<1`.

Even a sequence of response ratios tending to one would not be enough for
the existing `theta=1` closure.  That closure uses exact equality in
conditional Pythagoras, hence exact conditional variance zero, followed by
one fixed decoder and strong graph convergence.  Approximate decoders whose
systems, coordinates, functions, or ranks vary do not supply that datum.

---

## 7. Dependency ledger and exact remaining scope

The route now reads

```text
bad least order s+1
 ->one fixed bounded centered pure s-role packet v with Kv!=0;       PROVED
 ->fully separated scalar tail Gram theta in (0,1];                  PROVED

theta=1
 ->exact bounded pure-role decoder
 ->zero-entropy Haar-coset contradiction;                            PROVED

0<theta<1
 ->pure 2s-cumulant tail + positive three-row Schur residual;        PROVED
 ->Cartesian powers / parity / averaging / majority
 ->exact decoder;                                                    REJECTED

fixed finite product channel
 ->centered maximal correlation remains q;                           PROVED
q<1
 ->no centered finite-copy hardening can decode exactly;             PROVED
q=1 but not attained
 ->finite products do not create norm attainment;                    PROVED
q=1 attained only outside fixed bounded pure-role syntax
 ->current Haar exclusion;                                           OPEN / NOT LICENSED

same-one-T zero-entropy chronology
 ->strict s-packet 2s-cumulant Schur release;                         OPEN
least-order induction step / universal multiple mixing;              OPEN
Rokhlin's theorem;                                                    OPEN.
```

The product/noise-stability attack therefore terminates cleanly.  Any
successful continuation must use information absent from an independent
product channel: the literal chronology of all packets inside one fixed
zero-entropy transformation, or a genuinely stronger exclusion theorem
for norm-one readers beyond the present bounded pure-role case.  R-880
does not establish either one.
