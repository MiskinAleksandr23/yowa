# R-146: constant-diagonal replica identities and a homogeneous binary stress model

## 0. Scope and outcome

Use the homogeneous reduction of R-141.  Thus, at a least failed order
`r=s+1`, there are one fixed mixing automorphism `T`, one fixed centered
sign `G`, and normalized separated rows

```text
(0,p_1(m),...,p_s(m))
```

such that

```text
int G product_(i=1)^s T^(p_i(m))G dmu -> rho!=0.       (0.1)
```

This note records the complete extra package forced by the fact that `G`
is a literal constant-diagonal element under every cofinal reindexing.  In
a stable cross-separated replica extraction, conditional expectation onto
the standard diagonal annihilates every hybrid which contains a proper
piece of a row; a union of `k` complete rows has conditional moment exactly
`Q^k`, where `Q` is the original top channel.  Replica permutations fix the
standard algebra pointwise, complete rows are conditionally iid over it,
and their centered parts are relatively orthogonal.

None of these conclusions forces `Q=0`.  For every `r>=3` there is one
explicit homogeneous **binary** probability model with:

* one fixed standard origin algebra and one fixed sign `G`;
* commuting automorphisms taking that same `G` to every role and replica;
* conditional-iid rows over the origin;
* all proper role families product and a strict full-support top
  coefficient;
* row permutation and injection covariance, the exact fixed algebra, and
  an ordinary commuting Bernoulli time action.

The sole missing property is that its role maps are independent directions
of a free abelian group, not powers of the ordinary time automorphism.  In
combination with R-142 this gives a sharp two-by-two boundary:

```text
R-146: fixed standard G, but extra role directions;
R-142: one fixed standard T, but a moving/nonstandard G.
```

All conditional-expectation, tensor, reindexing, and finite multiplication
identities occur on both sides.  A proof must use the simultaneous fixed-`T`
and fixed-`G` origin.

---

## 1. Constant diagonal and canonical conditional expectation

Let `A=L^infinity(X,mu)`, let `A^omega` be a tracial ultrapower, and let
`D` denote the constant copy of `A`.  There is a unique trace-preserving
conditional expectation

```text
E_D:A^omega -> D.                                      (1.1)
```

For a bounded sequence `(f_m)`, it is characterized weakly by

```text
int a E_D([(f_m)]) dmu
 =lim_(m->omega) int a f_m dmu,       a in A.          (1.2)
```

Put

```text
X_i=[(T^(p_i(m))G)_m],                1<=i<=s,
H=product_(i=1)^s X_i,
Q=E_D(H).                                               (1.3)
```

### Lemma 1.1 (pure top over the standard diagonal)

For every nonempty proper `J subsetneq [s]`,

```text
E_D(product_(i in J)X_i)=0,                            (1.4)
```

whereas

```text
<G,Q>_(L2(mu))=rho.                                    (1.5)
```

In particular `Q!=0`.

#### Proof

Test (1.4) against a bounded `a in A`.  The defining integral has the
fixed anchor test `a` at time zero and `|J|<=s-1` remote copies of the
centered `G`.  These `|J|+1<=s<r` times are pairwise separated.  Minimality
of `r` gives their product limit, which is zero because every remote factor
has mean zero.  Density gives (1.4).  Testing `Q` against `G` and using
(0.1) gives (1.5).  QED.

The same statement holds with different fixed bounded role functions;
homogeneity is used below only to compare all role embeddings of the same
named sign.

---

## 2. Cofinal replicas and the complete-row formula

Apply the audited R-108 extraction.  There are cofinal reindexings
`sigma_a`, `a=1,2,...`, such that all marked times belonging to distinct
named cells are mutually separated and, for every fixed number of rows,
their ordinary joint limit is conditionally iid over `D`.  Write

```text
X_(a,i)=[(T^(p_i(sigma_a(m)))G)_m],
H_a=product_(i=1)^s X_(a,i).                           (2.1)
```

The one-row conditional law at anchor point `x` is denoted `eta_x`.
Every proper role marginal of `eta_x` is product, and

```text
Q(x)=int product_(i=1)^s G(y_i) d eta_x(y).            (2.2)
```

### Theorem 2.1 (complete-row conditional expectation formula)

Let `B` be a finite set of replica labels and choose subsets
`J_a subseteq [s]`.  Then

```text
E_D(product_(a in B) product_(i in J_a) X_(a,i))
 = { Q^k,  if every nonempty J_a equals [s],
     0,    if some J_a is nonempty and proper, }       (2.3)
```

where `k=|{a:J_a=[s]}|`.

#### Proof

Conditional iid replication gives

```text
E_D(product_(a in B) product_(i in J_a)X_(a,i))
 =product_(a in B) q_(J_a),                            (2.4)
```

with

```text
q_J(x)=int product_(i in J)G(y_i)d eta_x(y).
```

Here `q_empty=1`, every nonempty proper `q_J=0` by the proper-product
marginal and centering of `G`, and `q_[s]=Q` by (2.2).  Substitution in
(2.4) proves (2.3).  QED.

Several exact consequences will be used in audits.

1. For distinct `a,b`,

   ```text
   E_D((H_a-Q)(H_b-Q))=0.                              (2.5)
   ```

2. For every `k`,

   ```text
   E_D(H_1...H_k)=Q^k.                                 (2.6)
   ```

3. A hybrid which selects role `i` from row label `ell(i)` has zero
   conditional expectation unless `ell` is constant.  Indeed, if at least
   two labels occur, each nonempty label fiber is a proper role subset.
4. Averaging matched rows converges conditionally to `Q`, whereas
   independently averaging each role and then multiplying retains only a
   diagonal label set of relative size `N^(1-s)`.  This is the exact
   multiplication discontinuity, not a failure of (2.3).

### Reindexing covariance

In the Frechet reduced sequence algebra, every cofinal reindexing fixes
`D`, and

```text
R_sigma[(T^(h_m)G)_m]=[(T^(h_(sigma(m)))G)_m].         (2.7)
```

The weak standard-part map and the extracted `D`-valued channel satisfy

```text
W R_sigma(H)=W(H)=Q.                                   (2.8)
```

Finite permutations of the selected replica labels fix `D` pointwise and
permute the `H_a`.  In the probability algebra generated by `D` and these
rows, conditional Hewitt--Savage gives

```text
Fix(finite replica permutations)=D.                    (2.9)
```

Equations (2.3)--(2.9), together with standard-time equivariance
`Q(Tx)` for commonly shifted rows, are all genuine consequences of the
literal constant representative.  Since the probability algebra is
abelian, generic central-sequence language adds no further commutator
constraint; in the crossed product the orbit multipliers are not forced to
commute asymptotically with the implementing Koopman unitary.

---

## 3. A homogeneous binary fixed-origin model

We now realize every identity above without a cyclic role generator.

Let

```text
Gamma=direct-sum_(a>=1,1<=i<=s) Z e_(a,i).             (3.1)
```

On `F_2^Gamma` take the compact subgroup

```text
K={h: h_g+sum_(i=1)^s h_(g+e_(a,i))=0
       for every g in Gamma and every a}.              (3.2)
```

Its dual module is

```text
M=F_2[u_(a,i)^(+-1)]/
   (1+sum_i u_(a,i):a>=1).                             (3.3)
```

Solving for `u_(a,s)` in every row identifies `M` with the localization

```text
F_2[u_(a,i)^(+-1), i<s;
    (1+sum_(i<s)u_(a,i))^(-1), a>=1],                 (3.4)
```

so it is a nonzero domain.  Haar measure on `K` is therefore well defined.

### Lemma 3.1 (all named relations are row stars)

For a finite set of row labels `B`, the linear relations among the named
coordinates

```text
{0} union {e_(a,i):a in B,1<=i<=s}                    (3.5)
```

are generated exactly by

```text
delta_0+sum_(i=1)^s delta_(e_(a,i)),       a in B.    (3.6)
```

Consequently every at-most-`s` named coordinates are Haar independent and,
conditional on `h_0`, the complete remote stars for distinct `a` are iid.

#### Proof

Suppose

```text
c_0+sum_(a,i)c_(a,i)u_(a,i)=0                         (3.7)
```

in (3.4).  Substitute
`u_(a,s)=1+sum_(i<s)u_(a,i)`.  Algebraic independence of the remaining
variables gives

```text
c_(a,i)=c_(a,s)       (i<s),
c_0=sum_a c_(a,s).                                    (3.8)
```

These are precisely the combinations of (3.6).  Haar duality gives all
probabilistic conclusions.  QED.

Take independent copies of this Haar field at ordinary times `t in Z`.
Write

```text
A_g(t)=(-1)^(h_g(t)).                                  (3.9)
```

Independently take signs `E_g(t)` which are iid over `(g,t)` with

```text
E E_g(t)=epsilon,                0<|epsilon|<1,
```

and define the observed binary field

```text
Z_g(t)=A_g(t)E_g(t).                                   (3.10)
```

Let `S` shift ordinary time.  For every `(a,i)`, lattice translation by
`e_(a,i)` on both `A` and `E` defines a probability automorphism
`theta_(a,i)`.  All these automorphisms commute with one another and with
`S`.

Define the fixed origin algebra and the fixed sign

```text
D_0=sigma(A_0(t),E_0(t):t in Z),
G=Z_0(0)=A_0(0)E_0(0) in D_0.                          (3.11)
```

Every role is the same named observable under an automorphism:

```text
theta_(a,i)G=Z_(e_(a,i))(0).                           (3.12)
```

### Theorem 3.2 (binary homogeneous soft replica model)

The model has the following exact properties.

1. `S` is Bernoulli and mixing of all orders.
2. For every row `a`, every proper subfamily of

   ```text
   (G,theta_(a,1)G,...,theta_(a,s)G)
   ```

   is iid fair, while

   ```text
   E[G product_i theta_(a,i)G]=epsilon^r!=0.           (3.13)
   ```

   The full row law has strictly positive density on `{+1,-1}^r`.
3. Conditional on `D_0`, the remote row processes

   ```text
   (theta_(a,1)D_0,...,theta_(a,s)D_0),       a>=1,
   ```

   are iid.  Their top channel at time zero is

   ```text
   Q_0=E[product_i theta_(a,i)G | D_0]
      =epsilon^s A_0(0).                              (3.14)
   ```

4. The complete-row formula (2.3), relative orthogonality (2.5), hybrid
   vanishing, and every power identity (2.6) hold with `Q=Q_0`.
5. Finite permutations of row labels are automorphisms, fix `D_0`
   pointwise, and conjugate the `theta_(a,i)` in the natural way.  In the
   named algebra their fixed algebra is exactly `D_0`.  Row injections give
   measure-preserving factor maps.

#### Proof

Ordinary-time coordinates are iid, proving (1).  Relation (3.2) says in
sign notation

```text
A_g product_i A_(g+e_(a,i))=1.                         (3.15)
```

Lemma 3.1 gives every proper hidden marginal as iid fair.  Independent
binary channels preserve these marginals, and the full top moment is the
product of the `r` noise means, proving (2).  Since `|epsilon|<1`, Fourier
inversion gives the full row law

```text
2^(-r)(1+epsilon^r product_j z_j),                    (3.16)
```

which has full support.

Lemma 3.1 across several rows gives conditional iid hidden remote stars
over the entire origin process; all remote noise fields are independent.
The remote hidden product equals `A_0(0)` and the remote noise expectation
is `epsilon^s`, proving (3).  Conditional iid and proper-product marginals
give (4) exactly as in Theorem 2.1.  Permuting or injecting the free row
generators preserves (3.2); on the dual localization it is respectively an
automorphism or an injective homomorphism, and dualization gives the claimed
probability maps.  Conditional Hewitt--Savage proves the fixed-algebra
statement in (5).  QED.

This binary observation construction removes the prime-divisor and complex
character restrictions of the earlier affine-twist stress model.  It works
unchanged for every finite `r>=3` and uses one homogeneous sign in all
roles.

---

## 4. What constant standardness adds, and what it does not

The comparison is now exact.

| Property | Actual constant-diagonal row | Theorem 3.2 |
|---|---:|---:|
| one fixed standard origin algebra | yes | yes |
| one fixed binary sign in every role | yes | yes |
| proper product marginals | yes | yes |
| nonzero soft top channel | assumed | yes |
| conditional-iid cross-separated replicas | yes | yes |
| complete-row formula and hybrid vanishing | yes | yes |
| row reindexing fixed algebra | standard diagonal | `D_0` |
| ordinary commuting mixing time action | `T` | Bernoulli `S` |
| role maps commute with ordinary time | yes | yes |
| all role maps are powers of that time action | **yes** | **no** |

Thus invariance of `G` under outer cofinal reindexing is not enough: the
fixed sign and the whole fixed origin algebra occur literally in Theorem
3.2.  Conditional expectation onto that algebra is not enough: its entire
finite tensor moment table is (2.3).  Relative orthogonality, central
averaging, and fixed-point identification are not enough: they are exact in
the model.

The remaining clause is the coordinatewise internal-power covariance

```text
R_sigma Theta_h=Theta_(h o sigma)R_sigma,
Theta_h=[(T^(h_m))],                                  (4.1)
```

with the **same standard `T` and the same standard `G` simultaneously**.
Theorem 3.2 replaces `Theta_(p_i o sigma_a)` by independent translations
`theta_(a,i)`.  R-142 makes all maps moving powers of one fixed standard
`T`, but replaces constant `G` by an orthogonal sequence of factor signs.

No assertion in Sections 1--3 couples these two missing halves.  In
particular, abstractly naming a free-abelian action, or even retaining all
of its standard integer word identities, does not make its generators
powers of `S`.  Conversely, an ultrapower element need not have a constant
standard representative merely because every internal map is a power of
one `T`.

---

## 5. Exact frontier and circularity audit

A useful constant-diagonal descent theorem would have to start from (4.1),
use both literal constants at once, and conclude something strictly more
concrete than `Q=0`, for example a fixed lower-order standard correlation or
a strong standard approximation of `Q` by a bounded-complexity role
coalition.  Theorem 3.2 refutes such a conclusion from the
conditional-expectation/reindexing package alone.  R-142 refutes it from
cyclic operator functional calculus for arbitrary ultrapower witnesses.

The remaining assertion is not proved here.  Its direct conclusion
`Q=0` is exactly homogeneous order-`r` mixing and, by R-141, the original
least-order step.

Quantifiers are as follows.

1. Every role test in Sections 1--2 is the one fixed sign `G`; only integer
   row indices are reindexed.
2. Conditional iid replication is invoked only after the ordinary stable
   extraction of R-108; (2.3) is an exact limit identity for each fixed
   finite number of rows.
3. The proper-row vanishing in Lemma 1.1 uses only already-known orders
   below the least failed `r`.
4. The stress model is one standard Bernoulli probability system and all
   displayed automorphisms are honest measure-preserving maps.
5. It is not a `Z` counterexample: the explicit failure is the last row of
   the table in Section 4.

