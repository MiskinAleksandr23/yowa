# R-133: soft replica secrets, product-singular decoders, and the Latin extraction boundary

## 0. Outcome

Let `s>=2` and let the nonconstant equivariant kernel

```text
x |-> eta_x in Prob(Y_1 x ... x Y_s)
```

be the directing kernel furnished by the R-108 relative-replica theorem.
Write `nu=product_i nu_i` for its barycenter, and assume as there that every
proper marginal of `eta_x` is the corresponding fixed product marginal.
There are two different probability laws on the infinite role bundles:

```text
P=integral eta_x^N dmu(x),       Q=nu^N=product_i nu_i^N.       (0.1)
```

The law `P` is the actual common-anchor replica law, while `Q` is the law of
independent inputs to which a Latin operation and the R-128 iid matrix
identity would have to apply.  If the base is ergodic and the kernel is
nonconstant, then

```text
                              P perpendicular Q.                (0.2)
```

Indeed, the empirical row measure is `eta_x` under `P` and is `nu` under
`Q`.  Ergodicity says that `eta_x=nu` has measure zero unless the kernel is
constant.  Consequently the exact infinite-replica decoder from R-115 is
defined on a `Q`-null carrier.  Its values, its section maps, and every
iterated identity can be changed arbitrarily `Q`-almost everywhere without
altering the recovered secret `P`-almost surely.  Thus exact tail recovery
does not even produce a product-a.e. operation, before Latin invertibility
or mediality is considered.

This is not merely a nonmixing pathology.  The noisy-parity sunflower gives,
for every `s`, a Bernoulli (hence mixing-of-all-orders) full role joining in
which a nontrivial equivariant Bernoulli secret is exactly recoverable from
the full infinite coalition and independent of every proper coalition.  The
same decoder is constant under `Q`, and the two laws are singular.

There is a second, logically independent obstruction.  Even if one starts
with genuinely independent finite shares and a deterministic exact perfect
secret, coalition privacy gives only measure-preserving coordinate sections,
not invertible sections.  An explicit `4 x 4 x 4` binary perfect-secret
tensor below has no Latin square in its `1`-color.  In particular it admits
neither a binary rolewise Latin quotient nor a four-symbol Latin refinement
on the same shares.  After division by two it is a line-stochastic tensor
which is not a convex combination of Latin incidence tensors.  This gives a
self-contained audit of the multistochastic-versus-Latin step; no higher
Birkhoff theorem is assumed.

Hence a route from the soft replica secret to R-128 requires three new,
separate conclusions: product-space descent of the decoder, simultaneous
Latin invertibility (or a compatible dilation), and the iid medial matrix
identity.  None is supplied by directing-law recovery, proper-coalition
privacy, Hellinger singularity, specified-anchor amplification, or replica
exchangeability.

## 1. The replica law is singular to the independent-role law

Let `(X,B,mu,T)` be an ergodic standard probability-preserving system.  For
`i=1,...,s`, let `(Y_i,C_i,nu_i,S_i)` be standard systems, put

```text
Y=product_i Y_i,       nu=product_i nu_i,       S=product_i S_i, (1.1)
```

and let `x |-> eta_x` be a measurable kernel satisfying

```text
eta_(Tx)=S_*eta_x,
(eta_x)_I=nu_I=product_(i in I)nu_i       (I proper [s]),
integral eta_x dmu(x)=nu.                                  (1.2)
```

On `Omega=Y^N` define

```text
P(E)=integral eta_x^N(E)dmu(x),       Q=nu^N.              (1.3)
```

The regrouping map

```text
Y^N -> product_i Y_i^N,
((y_1^a,...,y_s^a))_a |-> ((y_i^a)_a)_i                 (1.4)
```

is a standard-Borel isomorphism.  Under it, `Q` is exactly the product of
the `s` role-bundle laws.  For every proper `I`, (1.2) also gives

```text
P_I=Q_I=product_(i in I)nu_i^N.                            (1.5)
```

### Theorem 1.1 (product-singularity of a nontrivial replica kernel)

If `x |-> eta_x` is nonconstant modulo `mu`, then

```text
                              P perpendicular Q.              (1.6)
```

More precisely, there is a Borel empirical directing map

```text
Emp:Omega -> Prob(Y)                                         (1.7)
```

(with an arbitrary default value off its convergence set) such that

```text
Emp=eta_x       for mu(dx)eta_x^N(domega)-a.e. (x,omega),
Emp=nu           for Q-a.e. omega.                            (1.8)
```

Consequently

```text
B={omega:Emp(omega)!=nu}                                    (1.9)
```

is Borel and satisfies `P(B)=1`, `Q(B)=0`.

#### Proof

Choose a Polish realization of `Y` and a countable bounded Borel
measure-determining family `(h_j)_(j>=1)`.  For every row sequence `omega`
for which all the limits exist, record

```text
ell_j(omega)=lim_(N->infinity) N^(-1)sum_(a=1)^N h_j(omega_a).
                                                                    (1.10)
```

The existence and value of each limit are Borel conditions.  The map
`p |-> (integral h_j dp)_j` is an injective Borel map from the standard
Borel space `Prob(Y)` into a countable product of intervals; its inverse on
its image is Borel.  This defines `Emp` on the set on which the vector in
(1.10) belongs to that image, and we set `Emp=nu` elsewhere.  Conditional
on `x`, the simultaneous strong laws give `Emp=eta_x`.  Under `Q=nu^N`
they give `Emp=nu`.  This proves (1.8).

It remains only to show that `eta_x=nu` has zero `mu`-measure.  The set

```text
C={x:eta_x=nu}                                             (1.11)
```

is measurable because equality in `Prob(Y)` is Borel.  It is `T`-invariant:
`S_*nu=nu` and equivariance in (1.2) give
`eta_(Tx)=nu` exactly when `eta_x=nu`, modulo the common invariant conull
set.  Ergodicity gives `mu(C) in {0,1}`.  If `mu(C)=1`, the kernel is the
constant kernel `nu`; hence nonconstancy forces `mu(C)=0`.  The first line
of (1.8) now gives `P(B)=1`, while the second gives `Q(B)=0`.  QED.

### Corollary 1.2 (the exact decoder has no product-space content)

Let `Z=zeta(eta_x)` be a finite or standard-Borel factor of the directing
kernel.  Then

```text
F_0(omega)=zeta(Emp(omega))                                  (1.12)
```

recovers `Z` exactly under the joint replica law, but

```text
F_0(omega)=zeta(nu)                  for Q-a.e. omega.         (1.13)
```

In particular, if `Z` is nonconstant, `F_0` does not push `Q` to the law of
`Z`; it cannot be a measure-preserving section of a Latin operation.

There is a stronger representative obstruction.  Let `F_P` be any decoder
defined `P`-almost surely and let `G:Omega->K` be any Borel map to the same
standard Borel output.  On the separating set (1.9), put

```text
H(omega)=F_P(omega) on B,          H(omega)=G(omega) on B^c.  (1.14)
```

After choosing Borel versions, `H=F_P` `P`-almost surely and `H=G`
`Q`-almost surely.  Therefore no `Q`-almost-everywhere section, division,
Latin, medial, or iterated-composition identity is determined by exact
recovery under `P`.

The privacy assertion remains exact but does not repair this mismatch.  If
`Z=zeta(eta_x)`, then for every proper role set `I`, conditional replication
and (1.2) give

```text
Law(Z,(y_i^a)_(i in I,a>=1))
 =Law(Z) tensor product_(i in I)nu_i^N.                       (1.15)
```

Thus the secret is private from every proper coalition under the actual
joint law.  Equation (1.15) contains no statement about the full product law
`Q`, because the full coalition is precisely the singular face.

### Remark 1.3 (why R-117 does not remove the singularity)

R-117 may write each one-row kernel as

```text
eta_x=c nu+(1-c)zeta_x.                                      (1.16)
```

Theorem 1.1 depends on whether `eta_x` equals `nu`, not on whether it has a
positive `nu` component.  For every `eta_x!=nu`, infinitely many rows
identify the empirical measure exactly, including when `0<c<1`.  Thus a
one-row common component does not create an absolutely continuous bridge
between the infinite full-coalition law and `Q`.

## 2. A mixing equivariant sunflower with an exact private tail secret

Fix `0<rho<1`.  Let `(A_t)_(t in Z)` be iid fair signs.  Conditional on
`A`, and independently over `(a,t) in N x Z`, choose

```text
(Y_(1,t)^a,...,Y_(s,t)^a) in {+-1}^s
```

with law

```text
P{Y_(i,t)^a=y_i for all i | A_t}
 =2^(-s)(1+rho A_t product_i y_i).                           (2.1)
```

Put `W_i=(Y_(i,t)^a)_(a,t)`, and let time translate the `t` coordinate.

### Proposition 2.1

This construction has the following properties.

1. Every `W_i` is a fair Bernoulli role process, and every proper family of
   roles has the corresponding product law and is independent of `A`.
2. The full role law `P=Law(W_1,...,W_s)` is a Bernoulli shift over the
   standard one-time alphabet `({+-1}^N)^s`; in particular it is mixing of
   all orders.
3. The equivariant secret process `A` is exactly measurable from the full
   role coalition.  Namely, with

   ```text
   C_t^a=product_i Y_(i,t)^a,
   D_t(W)=sign(lim_(N->infinity)N^(-1)sum_(a=1)^N C_t^a),     (2.2)
   ```

   and `sign(0)=1`, one has `D_t=A_t` for every `t` on one `P`-conull
   invariant set.
4. Under the independent-role law `Q=product_i Law(W_i)`, the limit in
   (2.2) is zero for every `t` on one `Q`-conull invariant set.  Hence
   `D_t=1` for all `t`, `Q`-almost surely, and `P perpendicular Q`.

#### Proof

Summing (2.1) over any omitted role kills the top character.  All retained
signs are therefore fair independent signs, independent of `A`; doing this
simultaneously over `(a,t)` proves item 1.  The variables consisting of
`A_t` and the entire countable row array at time `t` are independent over
`t`.  After forgetting `A_t`, the full role vector is still iid over `t`,
which proves item 2.

Conditional on `A_t`, the signs `C_t^a` are iid with mean `rho A_t`.
The simultaneous strong laws for countably many `t` prove item 3.  Under
`Q`, the `C_t^a` are iid fair signs for each `t`, so the same argument gives
limit zero simultaneously in `t`.  The shift-invariant event that the
absolute limit equals `rho` for every `t` has `P`-measure one and
`Q`-measure zero; this also proves singularity directly.  QED.

This model is not asserted to be an off-diagonal cluster of powers of one
transformation.  Its role is sharper and limited: mixing, equivariance,
same-law roles, all proper product marginals, exact full-coalition recovery,
and perfect privacy do not identify a product-a.e. operation.  Literal
cyclic graph origin would have to supply the missing bridge.

## 3. An exact independent-share secret with no Latin refinement

The preceding obstruction occurs because the recovered decoder is supported
on the singular full-coalition law.  The next example shows that even if
this issue is removed by postulating independent shares and an exact
product-space decoder, privacy still does not imply Latinness.

Let `U,V,W` be independent uniform variables in `{0,1,2,3}`.  Define
`f(U,V,W) in {0,1}` by declaring `f(x,y,z)=1` exactly when `z` belongs to
the entry in the following table:

```text
             y=0    y=1    y=2    y=3
x=0          {0,2}  {1,3}  {2,3}  {0,1}
x=1          {2,3}  {0,2}  {0,1}  {1,3}
x=2          {0,1}  {1,3}  {0,2}  {2,3}
x=3          {1,3}  {0,2}  {1,3}  {0,2}.                    (3.1)
```

Write `A_(xyz)=1_{f(x,y,z)=1}`.

### Proposition 3.1 (balanced but non-Latin)

The tensor in (3.1) has the following properties.

1. Every axis-parallel line contains two zeros and two ones.  Hence
   `D=f(U,V,W)` is a fair exact secret independent of every proper coalition
   of the three independent shares.
2. There is no Latin square `L:{0,1,2,3}^2->{0,1,2,3}` whose graph lies in
   the support of `A`, i.e.

   ```text
   A_(x,y,L(x,y))=1                         for every x,y.     (3.2)
   ```
3. There is no ternary Latin operation

   ```text
   G:{0,1,2,3}^3->{0,1,2,3}                              (3.3)
   ```

   and no balanced map `pi:{0,1,2,3}->{0,1}` such that

   ```text
   f=pi o G.                                               (3.4)
   ```

4. The line-stochastic tensor `B=A/2` is not a convex combination of Latin
   square incidence tensors.

#### Proof

Each displayed set has size two.  For a fixed `x`, direct inspection of its
four entries shows that every symbol `z` occurs twice; for a fixed `y`, the
four vertical entries likewise contain each symbol twice.  Thus every line
sum of `A` is two.  Conditional on any two shares, averaging over the missing
uniform share makes `D` fair, proving item 1.

For item 2, a supported Latin row must be a permutation selecting one entry
from each displayed set.  For `x=0,1,2`, respectively, the complete lists
of possible rows are

```text
x=0:       0321, 2130,
x=1:       2013, 3201,
x=2:       0123, 1302.                                    (3.5)
```

Among a row from the first line and a row from the second, columnwise
distinctness leaves only

```text
(0321,2013),             (2130,3201).                        (3.6)
```

Neither row `0123` nor row `1302` is columnwise distinct from the first
pair in (3.6), and neither is columnwise distinct from the second pair.
Thus the first three Latin rows already cannot be chosen.  This proves
item 2 without an enumeration beyond the six displayed permutations.

Suppose (3.3)--(3.4) held.  Since `G` sends uniform inputs to a uniform
output and `f` is fair, `pi^{-1}(1)` has two elements.  Choose one of them,
say `a`.  For every `(x,y)`, let `L(x,y)` be the unique `z` satisfying
`G(x,y,z)=a`.  Uniqueness uses Latinness in the third coordinate.  For fixed
`x`, two equal values `L(x,y)=L(x,y')` would make the `y`-section of `G`
take the value `a` twice; hence every row of `L` is a permutation.  The same
argument with `x` and `y` interchanged proves that every column is a
permutation.  Thus `L` is a Latin square, and (3.4) puts its graph inside
`A=1`, contradicting item 2.  This proves item 3.

Finally, a Latin incidence tensor has entries zero or one and exactly one
one on every line.  If

```text
B=sum_j alpha_j P_(L_j),       alpha_j>0,       sum_j alpha_j=1, (3.7)
```

then every zero entry of `B` must be zero in every `P_(L_j)`.  Hence the
graph of every `L_j` with positive weight would lie inside `A=1`, again
contradicting item 2.  This proves item 4.  QED.

### Corollary 3.2 (no binary rolewise Latin quotient)

There do not exist maps `q_i:{0,1,2,3}->{0,1}` and a ternary binary Latin
operation `ell` such that

```text
f(x,y,z)=ell(q_1(x),q_2(y),q_3(z)).                         (3.8)
```

Indeed, privacy and fair output force each `q_i` to be balanced, and every
ternary binary Latin operation is

```text
ell(a,b,c)=a+b+c+epsilon                  in F_2.             (3.9)
```

Choose bijections `{0,1,2,3}->F_2^2` whose first coordinates are the
`q_i`.  Taking (3.9) in the first output coordinate and the sum of the three
second coordinates in the second output coordinate gives a ternary Latin
operation `G` on four symbols whose first output coordinate is `f`.  This
contradicts Proposition 3.1(3).

The example rules out deterministic refinement on the same shares.  It also
rules out any independent-latent mixture of base Latin squares whose
averaged incidence tensor is `B`: that would be exactly the forbidden convex
decomposition in Proposition 3.1(4).  An
arbitrary enlargement of every input share is a different, stronger
dilation problem; the example does not silently identify it with a convex
decomposition.  Such an enlargement would still have to carry the same
operation in every coordinate and preserve the medial identity, neither of
which follows from the secret axioms.

## 4. Exact hypothesis ledger for invoking R-128

R-128 applies to a map `F:Z^s->Z` under the following product-space
statements.

1. `F` is defined modulo `theta^s`, where its inputs are independent.
2. Every coordinate section is an invertible measure-preserving map modulo
   null sets, with jointly measurable two-sided divisions.
3. On an iid `s x s` matrix, row-first and column-first application of `F`
   agree almost surely.

The soft-secret construction supplies none of these three conclusions.

* R-108/R-115 define the exact decoder modulo `P`, while Theorem 1.1 shows
  `P perpendicular Q`.  Moving to `Q` is not a change of representative
  inside one measure class.
* If an exact decoder were separately supplied under independent inputs,
  proper-coalition privacy would imply only that almost every coordinate
  section pushes its input law to the secret law.  Proposition 3.1 shows
  that simultaneous invertibility, a common role quotient, and even a
  same-share Latin refinement do not follow.
* Permuting conditionally iid replica labels gives exchangeability of rows.
  It does not identify a deterministic operation on iid role inputs, and it
  gives no equality obtained by applying that same operation twice to the
  rows and columns of an iid matrix.  Because of (1.14), an identity true on
  the actual replica carrier cannot be transferred to the product carrier.

Thus a quotient/dilation continuation needs, at minimum, a new
origin-sensitive theorem proving all of the following:

```text
(a) rolewise factors q_i for which the full pushforward of P is product
    while a nontrivial directing factor remains jointly recoverable;
(b) a simultaneous invertible, measure-preserving completion of all
    coordinate sections on one common output space;
(c) preservation of the iid medial matrix identity by that completion.
                                                                    (4.1)
```

Proving only individual measure-preserving dilations of one-coordinate
sections is insufficient: those dilations may use incompatible auxiliary
coordinates, and R-128's parastrophic shears require one common operation
and all of its divisions.

## 5. Audits and scope

1. **Standard-Borel and conull audit.**  The empirical map is constructed
   from a countable determining family.  The separating carrier `B` is one
   Borel set, and all countably many time-coordinate strong laws in Section
   2 are intersected before equivariance is asserted.
2. **No absolute-continuity substitution.**  A `P`-class is never evaluated
   as a `Q`-class.  Equation (1.14) records exactly why this is impossible.
3. **No multistochastic Birkhoff assumption.**  Proposition 3.1 explicitly
   proves that `A/2` is line-stochastic and outside the Latin convex hull.
4. **No hidden finite-entropy or periodic hypothesis.**  Section 2 is a
   Bernoulli mixing model on standard alphabets.  Section 3 is deliberately
   a static finite countermodel only for the algebraic extraction step.
5. **No claimed counterexample to Rokhlin.**  Neither stress model is
   asserted to be a separated cyclic off-diagonal limit of one mixing
   automorphism.  The surviving possible source of (4.1) is precisely that
   narrower provenance.
6. **Relation to R-125.**  R-125 shows that infinite replicas recover only
   the directing-law component of a specified anchor witness.  The present
   note starts with a genuine nontrivial factor of that directing law and
   shows that even its exact recovery occurs in the wrong measure class for
   Latin extraction.

The strongest proved conclusion of this branch is therefore Theorem 1.1,
the mixing exact-secret realization in Proposition 2.1, and the finite
non-Latin tensor in Proposition 3.1.  The route can be reopened only with a
cyclic-origin mechanism that proves one of the concrete productization,
simultaneous-dilation, or medial-compatibility statements in (4.1).
