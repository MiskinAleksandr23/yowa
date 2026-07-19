# R-823: an attained graph decoder rules out rank one and recurrent row differences, but reroots still move

## 0. Verdict

**TWO POSITIVE SUBCASES / RESIDUAL OPEN.**  Let `T` be an invertible mixing
probability-preserving transformation, let `U f=f o T`, and let

```text
|a_j|, |b_j|, |a_j-b_j| -> infinity.                        (0.1)
```

Put `A=L-infinity(mu) intersect L2(mu)` and `H=L2_0(mu)`.  Assume the
strongest attained branch left by R-817/R-819: there are

```text
0!=v in (A intersect H) algebraic-tensor (A intersect H),
0!=f in H,
e_j(x)=v(T^(a_j)x,T^(b_j)x)-f(x),
||e_j||_2 ->0.                                              (0.2)
```

The bounded admissible tensor hypothesis in (0.2) is essential.  Literal
pullback to the singular finite graphs is not defined for an arbitrary
`L2(mu^2)` equivalence class.

This report obtains four exact conclusions.

1. The scalar equality in (0.2) canonically generates a nontrivial binary
   perfect-secret factor

   ```text
   Phi:X->Z,                 D:X times X->Z,
   D(y,z)=Phi(x)                         lambda-a.s.,         (0.3)
   ```

   where `D(Ty,Tz)=S D(y,z)`, `D_*mu^2=Phi_*mu`, and the whole output
   process is independent of either input process.  Its time-zero generator
   is the fixed finite-Schmidt-rank tensor `v`.  This is a genuine
   strengthening of a merely nonzero Markov response, but it lands exactly
   on the R-487 perfect-secret/PID frontier.
2. All six `S3` reroot formulas are explicit translates of the same error.
   The two non-origin roots output

   ```text
   U^(-a_j)f,             U^(-b_j)f,                         (0.4)
   ```

   not fixed copies of `f`.  Since `T` is mixing and `f` is centered and
   nonzero, both moving outputs converge weakly to zero while retaining
   norm `||f||`.  They have no norm-convergent, finite-dimensional, or
   fixed-phase subsequence.  Rerooting therefore does not supply reverse
   decoders.
3. Same-origin comparison of two rows gives an exact unequal-power identity
   on a **moving singular base**.  If

   ```text
   nu_k=(T^(a_k),T^(b_k))_*mu,
   p_(j,k)=a_j-a_k,       q_(j,k)=b_j-b_k,                   (0.5)
   ```

   then

   ```text
   ||v o (T^p_(j,k) times T^q_(j,k))-v||_(L2(nu_k))
        <=||e_j||_2+||e_k||_2.                              (0.6)
   ```

   If a fixed nonzero difference `(p,q)` occurs for infinitely many late
   row pairs, the integrand in (0.6) is fixed, `nu_k->mu^2` transfers the
   identity legally, and weak mixing forces `v=0`, a contradiction.  Thus
   attained decoders are impossible on every recurrent/bounded-increment
   row branch.  This is an origin-sensitive positive exclusion.
4. In the residual lacunary branch one may choose row pairs with
   `|p|,|q|->infinity`.  On the product base,

   ```text
   ||v o (T^p times T^q)-v||_(L2(mu^2))^2 ->2||v||_2^2,    (0.7)
   ```

   while (0.6) tends to zero on `nu_k`.  Hence the desired contradiction is
   exactly a uniform moving-base release.  Ordinary convergence
   `nu_k->mu^2` does not apply to the moving integrand in (0.6).

There is one further positive theorem in the zero-entropy branch.  If

```text
v(y,z)=g(y)h(z)                                            (0.8)
```

has Schmidt rank one and `h(T)=0`, then (0.2) is impossible.  Privacy first
forces `|g|,|h|,|f|` to be constant.  The three orbit phase processes then
have pairwise-independent laws and satisfy `F=G H`.  A compact-group
stabilizer lemma makes their laws Haar measures on cosets of one closed
shift-invariant subgroup of `(S1)^Z`.  The resulting affine compact
abelian factor is mixing and has zero entropy, contradicting the compact
abelian entropy theorem frozen in R-487.

The rank-one proof does not extend formally to finite rank at least two.
Constant laws of the scalar sections

```text
z |-> sum_r g_r(y)h_r(z)                                   (0.9)
```

do not turn the vector fields `(g_r)` and `(h_r)` into phases or unitary
group orbits.  An iid finite-alphabet rank-two model below has every pair
product, a fixed hard decoder, and no reverse decoder.  It is an ambient
joining firewall, not a separated scalar-power graph cluster; its base is
Bernoulli and hence mixing of all orders.

The exact remaining input is therefore

### `G_attained-decoder-moving-base-release`

For a literal zero-entropy mixing graph sequence satisfying (0.2), transfer
the same-origin identity (0.6) from its moving graph carrier `nu_k` to the
product carrier, or otherwise force the finite-rank secret into a special
R-487 sector.  R-823 proves this gate for rank one and for fixed nonzero row
differences.  It does not prove it for rank at least two on a fully
lacunary row, does not prove threefold mixing, and constructs no graph-origin
counterexample.

---

## 1. A bounded attained tensor gives an autonomous perfect secret

Let `lambda_j=(Id,T^(a_j),T^(b_j))_*mu` and pass to the cluster `lambda`
used to obtain (0.2).  R-819 gives

```text
v(y,z)=f(x)                            lambda-a.s.            (1.1)
```

and every pair marginal of `lambda` is `mu^2`.

Choose `M` with `|v|,|f|<=M`; conditional expectation gives such a bound
for `f`.  On the compact sequence space

```text
Z={z in C^Z:|z_n|<=M}
```

with its product Borel structure and left shift `S`, define

```text
Phi(x)=(f(T^n x))_(n in Z),
D(y,z)=(v(T^n y,T^n z))_(n in Z).                          (1.2)
```

Both maps are measurable and equivariant:

```text
Phi(Tx)=S Phi(x),          D(Ty,Tz)=S D(y,z).                (1.3)
```

Diagonal invariance of `lambda` and a countable intersection of the
translates of (1.1) give

```text
D(y,z)=Phi(x)                            lambda-a.s.          (1.4)
```

Put `eta=Phi_*mu`.  Since the `(y,z)` marginal is `mu^2`, (1.4) gives
`D_*mu^2=eta`.  Since the `(x,y)` marginal is product, the joint law of
`(D(y,z),y)` under `mu^2` equals the joint law of `(Phi(x),y)` under
`lambda`, hence

```text
(D,pr_y)_*mu^2=eta tensor mu.                              (1.5)
```

The same argument holds with `z`.  Thus `D` is independent of either input
coordinate, not merely at time zero but as a complete process.  Because
`f!=0` is centered, `eta` is nontrivial.  This proves (0.3).

The time-zero coordinate of `D` is the fixed finite tensor `v`.  This does
not make `D` a finite-state factor or a fixed-window code in a finite
generator of `T`: the individual functions in the tensor expansion may
depend on the complete state.  Nor does finite Schmidt rank make `D`
factor through `Phi(y)` and `Phi(z)`.  These two distinctions block the
finite-width and Latin no-go theorems in R-487.

The strong finite-row statement has a process version.  For every fixed
window `[-N,N]`,

```text
sum_(|n|<=N) ||
 v(T^(a_j+n)x,T^(b_j+n)x)-f(T^n x)||_2^2
 =(2N+1)||e_j||_2^2 ->0.                                  (1.6)
```

There is no uniformity in a window whose width grows before `j`.

---

## 2. The complete `S3` reroot ledger

For any integer `c`, invariance of `mu` gives the exact translated residual

```text
v(T^(a_j-c)r,T^(b_j-c)r)-U^(-c)f(r)=U^(-c)e_j(r).           (2.1)
```

Let `v^tau(s,t)=v(t,s)`.  Swapping the two inputs in (2.1) gives the other
orientation.  The six coordinate orders are therefore represented by:

| root | normalized input exponents | output | swapped orientation |
|---|---:|---:|---:|
| old `x`, `c=0` | `(a_j,b_j)` | `f` | `(b_j,a_j)` through `v^tau` |
| old `y`, `c=a_j` | `(0,b_j-a_j)` | `U^(-a_j)f` | `(b_j-a_j,0)` through `v^tau` |
| old `z`, `c=b_j` | `(a_j-b_j,0)` | `U^(-b_j)f` | `(0,a_j-b_j)` through `v^tau` |

Every error in the table has norm exactly `||e_j||_2`.  Every normalized
row remains separated because its nonzero differences belong to

```text
{+/-a_j,+/-b_j,+/-(b_j-a_j)}.                              (2.2)
```

Only the old-`x` line outputs a fixed observable and uses the two remote
roles.  In the old-`y` line one input is the new root itself and the output
is `U^(-a_j)f`; the old-`z` line is analogous.  A coordinate permutation
therefore changes the labelled limiting joining to the corresponding
permuted joining.  It does not assert that `lambda` is cyclically invariant.

Mixing now makes the loss of a fixed reverse reader quantitative.  For
every fixed `w in L2(mu)`,

```text
<w,U^(-a_j)f> ->0,       <w,U^(-b_j)f> ->0,                 (2.3)
```

while both norms equal `||f||>0`.  Multiplying by arbitrary scalar phases
does not change (2.3).  Projection onto every fixed finite-dimensional
subspace tends strongly to zero.  After thinning so that the differences
between distinct `a_j` values escape,

```text
||U^(-a_j)f-U^(-a_k)f||_2^2 ->2||f||_2^2,                  (2.4)
```

and similarly for `b`.  Thus finite-palette orbit compactness cannot turn
the moving outputs into a fixed reverse decoder.

There is also a simple affine incidence obstruction.  Translating (0.2)
by an arbitrary `t_j` gives

```text
v(T^(a_j+t_j)x,T^(b_j+t_j)x) approximately U^(t_j)f(x).    (2.5)
```

To recover the old-`y` observable `U^(a_j)f(x)` from the other two old
roles at times `{0,b_j}` by one use of the same decoder would require

```text
{2a_j,a_j+b_j}={0,b_j},                                   (2.6)
```

whose two matchings force respectively `a_j=0` or `a_j=b_j=0`; both are
impossible under (0.1).  The analogous old-`z` equation is equally
impossible.  Iterating `v` is not a legal repair: `v` accepts
two variables of type `X` and outputs a scalar, or after (1.2) an element
of `Z`.  No map `Z->X` or fiber-preserving section was proved.

If one added cyclic invariance `lambda=(x,y,z -> y,z,x)_*lambda`, then
(1.4) would indeed also give fixed identities

```text
D(z,x)=Phi(y),                 D(x,y)=Phi(z).               (2.7)
```

Graph rerooting supplies the permuted laws, not this invariance.  Even
(2.7) would not make a Latin operation on `Z` unless `D` additionally
factored through `Phi times Phi`; balanced fibers do not imply that descent.

---

## 3. Comparing two rows: the exact moving-base identity

For a row index `k`, put

```text
R_kx=(T^(a_k)x,T^(b_k)x),          nu_k=(R_k)_*mu.          (3.1)
```

For indices `j,k`, set `p=a_j-a_k`, `q=b_j-b_k`.  The one-source graph
identity is literal:

```text
(T^p times T^q)R_kx=R_jx.                                 (3.2)
```

Consequently

```text
[v o (T^p times T^q)-v](R_kx)=e_j(x)-e_k(x),               (3.3)
```

which proves (0.6).  This is the strongest unequal-power composition
provided by the attained graph decoder.  Its carrier is `nu_k`, not
`mu^2`.

### Theorem 3.1 (fixed nonzero row differences are impossible)

Suppose there are `j_l,k_l->infinity`, `j_l!=k_l`, and fixed integers
`p,q`, not both zero, such that

```text
(a_(j_l)-a_(k_l),b_(j_l)-b_(k_l))=(p,q).                    (3.4)
```

Then (0.2) is impossible.

**Proof.**  The bounded finite tensor

```text
w=v o (T^p times T^q)-v                                   (3.5)
```

is fixed.  Its squared modulus is again a bounded finite tensor expansion.
Since `|b_(k_l)-a_(k_l)|->infinity`, twofold mixing gives
`nu_(k_l)->mu^2` on this fixed test.  Equations (3.3)--(3.4) yield

```text
||w||_(L2(mu^2))^2
 =lim_l ||w||_(L2(nu_(k_l)))^2=0.                          (3.6)
```

Thus `(U^p tensor U^q)v=v`.  If `p,q` are both nonzero,
`T^p times T^q` is ergodic because `T` is weakly mixing, so `v` is
constant and its top centering makes it zero.  If exactly one exponent is
zero, ergodicity of the other nonzero power makes `v` independent of that
coordinate, again incompatible with the full top sector unless `v=0`.
This contradicts (0.2).  `QED`

At the process level, (3.6) says

```text
D(T^p y,T^q z)=D(y,z)                    mu^2-a.s.          (3.7)
```

This is the fixed unequal-power identity of R-487 Theorem 9.1 with output
power zero.  The direct proof above shows that no entropy hypothesis is
needed for this subcase.

In particular, if the set of nonzero differences between arbitrarily late
row points `(a_j,b_j)` is bounded, a fixed difference occurs by the integer
pigeonhole principle and attainment is impossible.  This does not settle
the general case: every cofinal row sequence can be thinned so that all
differences between distinct retained row points escape.

### Proposition 3.2 (maximal product-base gap in the lacunary branch)

Choose `j_l,k_l->infinity` so that

```text
|p_l|,|q_l| ->infinity,
p_l=a_(j_l)-a_(k_l),       q_l=b_(j_l)-b_(k_l).             (3.8)
```

For the finite top tensor `v`, mixing in the two product coordinates gives

```text
<v,(U^p_l tensor U^q_l)v> ->0.                             (3.9)
```

Therefore

```text
||v o (T^p_l times T^q_l)-v||_(L2(mu^2))^2
 =2||v||_2^2-2 Re <v,(U^p_l tensor U^q_l)v>
 ->2||v||_2^2.                                             (3.10)
```

At the same time, choose both row errors small; (3.3) makes the identical
moving function have norm tending to zero under `nu_(k_l)`.  Although
`nu_(k_l)->mu^2`, weak convergence tests one fixed bounded finite tensor at
a time.  The functions in (3.10) move with `l`.  Transferring (3.3) to
(3.10) is exactly `G_attained-decoder-moving-base-release`, a same-sequence
four-time mixing assertion rather than an application of ordinary mixing.

The same calculation is invariant under every `S3` reroot: the transforms

```text
(p,q), (q-p,-p), (-q,p-q)                                 (3.11)
```

and their swapped versions are the row-difference ledgers in the three
roots.  Thinning can make all nonzero signed entries in (3.11) escape, so
no reroot supplies a fixed test in the residual branch.

---

## 4. Rank-one attained tensors are impossible at zero entropy

This section adds the standing hypothesis

```text
h(T)=0.                                                     (4.1)
```

Assume `v=g tensor h` in (0.2), with centered nonzero `g,h`.  The factors
may be taken bounded: if the nonzero product `g(y)h(z)` is essentially
bounded on `mu^2`, fixing a nonzero value of either factor bounds the other,
up to an immaterial scalar rescaling.
Equation (1.1) is

```text
f(x)=g(y)h(z)                         lambda-a.s.            (4.2)
```

Since the `(x,y)` marginal is product, conditional expectation of squared
moduli given `y` gives

```text
||f||_2^2=|g(y)|^2||h||_2^2                  a.e. y.        (4.3)
```

Similarly,

```text
||f||_2^2=||g||_2^2|h(z)|^2                  a.e. z.        (4.4)
```

Thus `|g|=c_g`, `|h|=c_h`, and (4.2) also gives
`|f|=c_gc_h` almost everywhere.  Normalize to unit phases

```text
G=g/c_g,        H=h/c_h,        F=f/(c_gc_h).               (4.5)
```

Let bold `G,H,F` denote their complete orbit processes in the compact
abelian path group

```text
K=(S1)^Z.                                                   (4.6)
```

They obey

```text
bold F=bold G bold H,                                      (4.7)
```

and their three laws are pairwise independent: this is a direct
consequence of the three pair-product role marginals.

### Lemma 4.1 (pairwise-independent product laws are common Haar cosets)

Let `A,B` be independent random variables in a compact metrizable abelian
group `K`, put `C=AB`, and suppose `C` is independent of both `A` and `B`.
Then there are a closed subgroup `L<=K` and cosets `aL,bL,abL` such that
the laws of `A,B,C` are their Haar measures.

**Proof.**  Independence of `A,C` says that the conditional law

```text
delta_a * law(B)=law(C)                                    (4.8)
```

is constant for `law(A)`-almost every `a`.  Hence differences of two
points in a conull subset of the support of `A` lie in the closed
translation stabilizer `L_B` of `law(B)`, and `law(A)` is supported on one
coset of `L_B`.  Symmetrically, `law(B)` is supported on a coset of the
stabilizer `L_A` of `law(A)`.

Translations in `L_A` preserve the support of `law(A)`, which lies in one
`L_B` coset, so `L_A<=L_B`.  The symmetric argument gives the reverse
inclusion.  Put `L=L_A=L_B`.  Each law is `L`-invariant and supported on
one `L` coset, hence is the unique Haar probability on that coset.  Their
product law is Haar on the product coset.  `QED`

Apply the lemma to (4.7).  The shift preserves each stationary law and
therefore maps the common subgroup `L` to itself and each relevant coset to
itself.  On a coset, the shift is an affine Haar automorphism with linear
part the compact abelian automorphism `S|L`.

This affine system is a factor of `T` through the bold `G` process.  Hence
it is mixing and has entropy zero.  Its Cartesian square is also mixing
and zero entropy, and the difference map from the two coset copies has
`(L,Haar,S|L)` as a factor.  Thus `S|L` is a mixing zero-entropy continuous
automorphism of a compact metrizable abelian group.  The compact-group
entropy theorem recorded in R-487 forces `L` to be trivial.

If `L` is trivial, the bold `G` process is deterministic, so its time-zero
coordinate `G` is a constant unit phase.  But `g` is centered.  This
contradiction proves:

### Theorem 4.2 (rank-one exclusion)

Under (0.1)--(0.2) and `h(T)=0`, an attained bounded top tensor cannot have
Schmidt rank one.

Without (4.1), this conclusion is false at the abstract joining level:
Bernoulli group shifts carry pairwise-independent product/XOR phase
joinings.  Those joinings are not separated graph clusters of their
Bernoulli marginal.

---

## 5. Finite rank does not automatically give a reverse reader

The rank-one proof uses the scalar factorization in (4.2) twice: conditional
second moments make each factor a phase, and phase multiplication lives in
a compact abelian group.  For

```text
v(y,z)=sum_(r=1)^R g_r(y)h_r(z),           R>=2,            (5.1)
```

privacy says that the scalar law of (5.1), with either one of `y,z` fixed,
is constant.  It does not say that the vector `(g_r(y))` has constant
direction, that different sections are related by one unitary group, or
that `D` factors through `Phi(y),Phi(z)`.

Here is a finite exact firewall.  Let one role alphabet be

```text
E={-1,+1} times {0,1,2,3}                                  (5.2)
```

with uniform law.  Write a letter `(s,u)` and put `f(s,u)=s`.  Let

```text
B=
 [ + + - -
   - + + -
   - - + +
   + - - + ],                                             (5.3)
```

viewed as a `+/-1` matrix.  Every row and column is balanced and the real
matrix rank is two.  Given independent uniform `Y=(s_y,u_y)` and
`Z=(s_z,u_z)`, set

```text
s_x=B(u_y,u_z)                                             (5.4)
```

and choose `u_x` independently and uniformly.  Then `X=(s_x,u_x)` is
uniform, all three role pairs are independent, and

```text
f(X)=B(u_y,u_z)=v(Y,Z).                                    (5.5)
```

The matrix expansion of `B` gives a centered top tensor of Schmidt rank
two.  Nevertheless `f(Y)=s_y` is independent of `(X,Z)` and cannot be
decoded from it; the secret construction never used `s_y`.

Taking iid copies of this one-time law over `Z` makes the diagonal joining
Bernoulli and mixing.  The time-zero decoder is finite-alphabet and
zero-window, but only the binary **factor** of the third eight-symbol
process is decoded, not the whole third process.  Hence the same-process
finite-width PIJ theorem in R-487 does not apply.  The eight-symbol
Bernoulli marginal is mixing of all orders, so its licensed separated
scalar-power graph rows converge to product.  The model is not a graph
counterexample.

A diffuse finite-rank version is obtained from independent uniform vectors
`Y,Z` on a sphere: `v(Y,Z)=<Y,Z>` has constant conditional law by rotational
invariance, and one can sample `X` from the sphere conditional on
`X_1=<Y,Z>`.  Then `X` is individually independent of `Y,Z`, while a
generic slice leaves positive conditional variance in `Y_1` given `(X,Z)`.
This confirms that finite rank alone supplies neither phases nor Latin
divisions.  It is again only an ambient one-time construction, or after iid
time replication a positive-entropy Bernoulli joining; it has neither the
zero-entropy hypothesis nor separated scalar-power graph origin.

---

## 6. Exact relation to the R-487 exclusions

The attained graph decoder reaches one special form of the R-487 package:
a binary perfect-secret factor with a bounded finite-Schmidt-rank orbit
generator.  The following additional structures are not produced.

1. **Fixed reverse/Latin reader.**  Rerooting gives (0.4) on permuted
   joinings.  It does not give (2.7) in the original joining, and even
   (2.7) would still require fiber descent through `Phi times Phi`.
2. **Finite-width same-process PIJ.**  Finite tensor rank is not finite
   symbolic window width, and `D` reconstructs an output factor rather than
   the entire input system.
3. **Unequal-power autotopy on product measure.**  Diagonal equivariance
   gives only

   ```text
   D(T^n y,T^n z)=S^nD(y,z).                               (6.1)
   ```

   A fixed nonzero recurrence gives (3.7) and is excluded.  In the residual
   case the exponents and the carrier both move, so R-487 scalar-power
   rigidity cannot be invoked.
4. **Compact/medial law.**  Rank one supplies a compact phase law and is
   excluded at zero entropy.  No simultaneous unitary, quasigroup, medial,
   or compact-hypergroup structure follows from a general finite-rank
   section law.
5. **Typed iteration.**  The output of `D` lies in `Z`, not `X`; no
   equivariant lift `Z->X` or fiber-preserving action on decoder inputs is
   available.

The smallest direct extra input is the moving-base release

```text
||w_l||_(L2(nu_(k_l)))->0,    nu_(k_l)->mu^2,
w_l=v o (T^p_l times T^q_l)-v
       ==> ||w_l||_(L2(mu^2))->0.                           (6.2)
```

For the fully separated choice, (3.10) says the conclusion of (6.2) is
impossible unless `v=0`.  Proving (6.2) from literal scalar-power origin is
therefore exactly the desired contradiction, but weak convergence of
carriers cannot prove a statement uniform over the moving catalogue
`w_l`.

---

## 7. Scope ledger

**Proved here**

1. An attained bounded admissible finite tensor yields a complete
   equivariant perfect-secret factor with finite-Schmidt-rank time-zero
   generator.
2. All six reroot formulas have moving outputs; mixing makes the two reverse
   output families weakly escaping and noncompact.
3. Two attained rows give the exact moving-carrier identity (0.6).
4. Any fixed nonzero difference between infinitely many late row pairs is
   incompatible with attainment.
5. On fully separated row pairs the product-base norm has the maximal gap
   (0.7).
6. Under `h(T)=0`, Schmidt-rank-one attainment is impossible.

**Not proved here**

1. In the zero-entropy branch, exclusion of an attained finite tensor of
   rank at least two on a lacunary row.  Without zero entropy, even the
   rank-one graph-origin branch is not closed here.
2. Moving-base release (6.2), a fixed reverse reader, fiber descent, Latin
   divisions, finite symbolic width, or a new unequal-power identity.
3. Productness of the threefold cluster, threefold mixing, or multiple
   mixing.
4. Any separated graph-origin counterexample.
