# Hostile audit of R-823: attained decoder reroot and finite-rank boundary

## 0. Audit verdict

**PASS.  NO PRIMARY REPAIR REQUIRED.**

The frozen R-823 bundle survives the requested hostile checks.

1. Every literal graph pullback is confined to a bounded admissible finite
   tensor.  The row-comparison function and its squared modulus remain in a
   fixed bounded finite tensor algebra whenever the row difference is fixed.
2. The time-zero decoder extends by a countable intersection to an
   equivariant process decoder.  Pair-product marginals imply independence
   of the **whole decoded process** from either whole input state/process,
   not merely independence of three time-zero observables.
3. All six normalized `S3` exponent rows and the outputs
   `f,U^(-a_j)f,U^(-b_j)f` are correct.  The primary table compresses the
   six full coordinate rows into three roots and two decoder orientations;
   the expanded ledger is recorded below.
4. A fixed nonzero row difference produces one fixed bounded test on the
   moving carrier.  Its transfer through `nu_k->mu^2` is legal and gives a
   genuine invariant top tensor, hence zero.  For escaping differences the
   test moves, so the transfer is correctly left open.
5. The rank-one Haar-coset stabilizer lemma does not assume equal laws.
   Stationarity and a two-copy difference map produce a mixing zero-entropy
   compact **linear** automorphism, which is exactly the object to which the
   frozen R-487 entropy theorem applies.
6. The rank-two matrix firewall has exact real rank two, balanced rows and
   columns, uniform pair marginals, a hard one-way decoder, and no reverse
   reader.  Its iid time lift verifies process-level pair independence.  It
   is positive-entropy and non-graph, exactly as scoped.

The adjective "binary" in the primary opening can only mean a two-input
secret construction; the decoded factor `Z` need not be two-valued.  The
primary immediately defines `Z` as a bounded complex sequence space, so no
argument relies on a finite or binary-valued output.

R-823 proves neither the moving-base release nor exclusion of rank at least
two in the lacunary zero-entropy graph branch.  It proves no productness,
threefold/multiple mixing theorem, or graph-origin counterexample.

---

## 1. Frozen bundle and integrity

The audited primary hashes are

```text
r823_attained_graph_decoder_reroot_attack.md
  2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237

verify_r823_attained_graph_decoder_reroot_attack.py
  2caa8d2af4e3150f215f281f0a29d8c8f1bf5ad94c050a74f184cfd793ea53bd

attained_graph_decoder_reroot_r823.sha256
  03931f93423b223fca7018a0299f20aecd4d70c2d5c5660bb9231fb92c3f7a68
  manifest check: PASS
```

The primary checker passes.  The hostile checker additionally tests an
`L2`-but-not-`L4` graph-domain stress, expands the six full normalized rows,
checks process independence on a two-time rank-two model, exhausts weighted
rational Haar-coset laws on small cyclic groups, and rechecks the exact
balanced-matrix rank and reverse-reader failure.

---

## 2. Bounded finite-tensor domains

The hypothesis is

```text
v=sum_(r=1)^R g_r tensor h_r
 in (L-infinity intersect H) algebraic-tensor
    (L-infinity intersect H),
e_j(x)=v(T^(a_j)x,T^(b_j)x)-f(x),
||e_j||_2->0.                                           (2.1)
```

Thus every literal pullback in (2.1) is bounded and belongs to `L2(mu)`.
In the cluster, `f=E_lambda[v(y,z)|x]`, so

```text
||f||_infinity<=||v||_infinity.                         (2.2)
```

This justifies the compact bounded sequence space used for the process
factor.

For a fixed row difference `(p,q)`, the comparison function is

```text
w(y,z)=v(T^p y,T^q z)-v(y,z).                          (2.3)
```

It is again a bounded finite tensor: every shifted factor remains bounded,
and subtraction only doubles the finite catalogue.  Moreover

```text
|w|^2=sum_(r,s) G_(r,s)(y)H_(r,s)(z)                   (2.4)
```

with finitely many bounded coordinate factors.  Hence weak convergence of
the graph carrier may legally test `|w|^2` when `(p,q)` is fixed.

The restriction is essential.  On an atomless probability space choose
`g in L2\L4`.  For one fixed graph row choose
`h=U^(a_j-b_j)g`.  Then `g tensor h` belongs to `L2(mu^2)`, but its graph
pullback is `(U^(a_j)g)^2`, which is not in `L2`.  Thus neither R-823 nor
this audit interprets literal graph restriction as a bounded map on all of
`L2(mu^2)`.

In the lacunary branch `p_l,q_l` move.  Every individual `w_l` remains
bounded, but there is no fixed finite catalogue on which
`nu_(k_l)->mu^2` is uniform.  The primary correctly refuses that exchange.

---

## 3. The decoder is a process secret

Let `lambda` be the cluster and use

```text
v(y,z)=f(x)                           lambda-a.s.       (3.1)
```

For every `n in Z`, diagonal invariance gives

```text
v(T^n y,T^n z)=f(T^n x)               lambda-a.s.       (3.2)
```

A countable intersection makes (3.2) simultaneous in all `n`.  Therefore

```text
Phi(x)=(f(T^n x))_(n in Z),
D(y,z)=(v(T^n y,T^n z))_(n in Z)                       (3.3)
```

are measurable equivariant maps and

```text
D(y,z)=Phi(x)                         lambda-a.s.        (3.4)
```

Put `eta=Phi_*mu`.  Since the `(y,z)` marginal is `mu^2`,

```text
D_*mu^2=eta.                                            (3.5)
```

For bounded process tests `A` and state tests `B`, (3.4) and the product
`(x,y)` marginal give

```text
int A(D(y,z))B(y)dmu(y)dmu(z)
 =int A(Phi(x))B(y)dlambda
 =int A d eta int B dmu.                               (3.6)
```

A monotone-class argument proves

```text
(D,pr_y)_*mu^2=eta tensor mu,                           (3.7)
```

and similarly for `z`.  Because one role state contains its complete orbit
name, (3.7) is independence from the entire input process.  No finite-window
or cylinder-only inference is being made.  Since `f` is centered and
nonzero, `Phi` is not almost surely constant.

For a fixed window `[-N,N]`, invariance gives exactly

```text
sum_(|n|<=N)||U^n e_j||_2^2=(2N+1)||e_j||_2^2->0.      (3.8)
```

There is correctly no uniform statement for `N=N(j)->infinity`.

---

## 4. Expanded `S3` exponent and output ledger

Write the original coordinate times as

```text
t_x=0,       t_y=a,       t_z=b.                        (4.1)
```

For an ordered triple with first coordinate `r`, subtract `t_r` from all
three times.  The six full rows are

| coordinate order | normalized full row |
|---|---:|
| `(x,y,z)` | `(0,a,b)` |
| `(x,z,y)` | `(0,b,a)` |
| `(y,x,z)` | `(0,-a,b-a)` |
| `(y,z,x)` | `(0,b-a,-a)` |
| `(z,x,y)` | `(0,-b,a-b)` |
| `(z,y,x)` | `(0,a-b,-b)` |

The decoder always uses the old `y,z` coordinates, whose normalized times
are

```text
(a-t_r,b-t_r),                                          (4.2)
```

in the `v` orientation and the reverse pair in the `v^tau` orientation.
The decoded old-`x` observable, expressed on the new root, is

```text
U^(-t_r)f.                                              (4.3)
```

Thus the three root cases are exactly

```text
root x: arguments (a,b),       output f;
root y: arguments (0,b-a),     output U^(-a)f;
root z: arguments (a-b,0),     output U^(-b)f.          (4.4)
```

Substituting `r=T^c x` in the original residual gives

```text
v(T^(a-c)r,T^(b-c)r)-U^(-c)f(r)=U^(-c)e_j(r),          (4.5)
```

so every reroot error has norm exactly `||e_j||_2`.  Every pairwise
difference in the six rows belongs to

```text
{0,+/-a,+/-b,+/-(b-a)},                                (4.6)
```

and separation is preserved.

Since `a_j,b_j` escape and `f` is centered, mixing gives

```text
U^(-a_j)f ->0 weakly,       U^(-b_j)f ->0 weakly,       (4.7)
```

with constant nonzero norm.  A norm-convergent subsequence would have weak
limit zero and norm limit zero, a contradiction.  Scalar phases and fixed
finite-dimensional projections cannot repair this weak escape.

The affine one-use test is also exact.  A translate whose output is at time
`a` reads times `{2a,a+b}`.  Equality with the available old roles
`{0,b}` forces `a=0` (and in the crossed matching `a=b=0`).  The analogous
`z` equation has the same obstruction.  No reverse decoder is hidden in a
coordinate permutation.

---

## 5. Fixed differences transfer; moving differences do not

For row `k`, set

```text
R_kx=(T^(a_k)x,T^(b_k)x),
nu_k=(R_k)_*mu.                                         (5.1)
```

If `p=a_j-a_k` and `q=b_j-b_k`, then

```text
(T^p times T^q)R_kx=R_jx                               (5.2)
```

and hence

```text
[v o (T^p times T^q)-v](R_kx)=e_j(x)-e_k(x).           (5.3)
```

Suppose a fixed `(p,q)!=(0,0)` recurs along late pairs.  The function `w`
in (2.3) is then fixed, and (2.4) is a legal bounded finite test.  Since
`|b_k-a_k|->infinity`, ordinary twofold mixing gives

```text
int |w|^2 dnu_k ->int |w|^2 dmu^2.                     (5.4)
```

The right side of (5.3) tends to zero in `L2`, so (5.4) yields

```text
(U^p tensor U^q)v=v.                                   (5.5)
```

If both exponents are nonzero, `T^p times T^q` is ergodic because `T` is
mixing.  Thus `v` is constant and top centering kills it.  If one exponent
is zero, invariance makes `v` independent of the other coordinate, again
orthogonal to `H tensor H`.  This proves the fixed-difference exclusion.

The zero difference is deliberately excluded: it gives only the identical
row tautology.  The primary bounded-difference corollary is read as a
branch with an actually recurring **nonzero** difference; divergence of
the row itself prevents an eventually fixed row from being a cofinal
alternative.

For chosen pairs with

```text
|p_l|,|q_l|,|p_l-q_l|->infinity,                       (5.6)
```

finite-tensor mixing on the product carrier gives

```text
<v,(U^p_l tensor U^q_l)v>->0,
||v o(T^p_l times T^q_l)-v||_(L2(mu^2))^2
   ->2||v||_2^2.                                       (5.7)
```

The same functions have norm tending to zero on the moving `nu_(k_l)` by
(5.3).  Because `w_l` moves, (5.4) cannot be used.  This is exactly the
declared `G_attained-decoder-moving-base-release`, not a missed application
of mixing.

---

## 6. Rank-one Haar cosets and the entropy contradiction

Assume now `h(T)=0` and `v=g tensor h`.  From

```text
f(x)=g(y)h(z)                         lambda-a.s.        (6.1)
```

condition on `y`.  Productness of `(x,y)` and `(y,z)` gives

```text
||f||_2^2=|g(y)|^2||h||_2^2.                           (6.2)
```

Conditioning on `z` gives the symmetric formula.  Hence the three nonzero
functions have constant modulus and can be normalized to unit phases
`F,G,H`.  Their complete orbit processes satisfy

```text
bold F=bold G bold H                                    (6.3)
```

in the compact metrizable abelian group `(S1)^Z`; all three pairs are
independent by the pair-product role marginals.

### 6.1 Hostile check of the common-stabilizer lemma

Let `alpha,beta,gamma` be the laws of independent compact-group variables
`A,B,C=AB`, with `C` independent of both inputs.  Independence of `(A,C)`
gives

```text
delta_a*beta=gamma                for alpha-a.e. a.      (6.4)
```

Therefore differences of points in a conull subset of `supp(alpha)` lie
in `L_beta=Stab(beta)`, and `alpha` is supported on one `L_beta` coset.
Symmetrically, `beta` is supported on one `L_alpha` coset.

If `l in L_alpha`, translation by `l` preserves `supp(alpha)`.  Since that
support lies in one `L_beta` coset, `l in L_beta`.  The symmetric argument
gives

```text
L_alpha=L_beta=:L.                                      (6.5)
```

Both measures are `L`-invariant and supported on a single `L` coset, hence
are Haar measures on their cosets; their convolution is Haar on the product
coset.  No same-law assumption is used.

Stationarity maps each support coset to itself.  The subgroup is the
translation stabilizer of that coset law, so `S(L)=L`.  The phase factor is
an affine Haar system on a coset of `L`.  It is mixing and zero entropy as
a factor of `T`.

The frozen compact-group entropy theorem is applied only after removing the
affine translation.  Take two independent copies of the coset factor.  The
difference map is a factor of their Cartesian square and has law Haar on
`L`; its action is the continuous group automorphism `S|L`.  It is mixing
and zero entropy.  Rokhlin's compact-abelian theorem therefore forces `L`
to be trivial.  Then the entire `G` path is deterministic, contradicting
the centered nonzero time-zero phase.  The rank-one exclusion is valid
exactly under `h(T)=0`.

---

## 7. Exact rank-two firewall

Let each role alphabet be

```text
E={-1,+1} times Z/4Z                                  (7.1)
```

with uniform law, and let

```text
B=
 [  1  1 -1 -1
   -1  1  1 -1
   -1 -1  1  1
    1 -1 -1  1 ].                                     (7.2)
```

Rows three and four are the negatives of rows one and two, while the first
two rows are independent.  Thus

```text
rank_R(B)=2.                                           (7.3)
```

Every row and every column sums to zero.  Draw independent uniform
`Y=(s_y,u_y),Z=(s_z,u_z)`, set

```text
s_x=B(u_y,u_z),                                        (7.4)
```

and choose `u_x` independently and uniformly.  Row balance makes `(X,Y)`
product, column balance makes `(X,Z)` product, and `(Y,Z)` was product by
construction.  The decoded sign is

```text
f(X)=s_x=B(u_y,u_z)=v(Y,Z).                            (7.5)
```

Balance puts `v` in the full top sector.  Repeating rows and columns over
the unused sign coordinates leaves matrix rank exactly two, so the Schmidt
rank on the full eight-state role space is exactly two.

For fixed `(X,Z)`, the sign `s_y` was never used and remains a fair sign;
therefore it is not a function of `(X,Z)`.  Symmetrically, `s_z` is not a
function of `(X,Y)`.  Thus (7.5) is a hard one-way secret with no reverse
reader.

Taking iid copies over time makes all three role processes Bernoulli and
keeps every pair process marginal product.  The hostile checker verifies
the full decoded two-time process is independent of either two-time input
process, not only the one-time counts.  The resulting joining is
positive-entropy and is not a separated scalar-power graph cluster of its
Bernoulli marginal.  It refutes only a finite-rank-to-Latin inference.

---

## 8. Hostile conclusion

```text
primary checker and manifest;                                  PASS

bounded admissible graph pullback domain;                       PASS

arbitrary algebraic L2 tensor graph pullback;                   NOT CLAIMED
                                                       generally false

complete process decoder and either-input independence;         PASS

all six full S3 normalized exponent rows;                       PASS

old-y/old-z outputs are fixed reverse readers;                  FALSE
                                                       they move weakly

fixed nonzero row-difference transfer;                          PASS

escaping moving-base transfer;                                 OPEN

rank-one constant-modulus reduction;                            PASS

common Haar-coset stabilizer without same-law assumption;       PASS

compact linear difference-factor entropy contradiction;         PASS
                                                       only when h(T)=0

rank-two matrix rank/balance/pair-product ledger;                PASS

rank-two reverse decoder;                                       NONE

rank-at-least-two lacunary zero-entropy graph branch;            OPEN

threefold/multiple mixing theorem;                              OPEN

graph-origin counterexample;                                    NONE.
```

R-823 is a rigorous two-subcase result and a precise moving-base reduction.
Its residual gate remains genuinely open.
