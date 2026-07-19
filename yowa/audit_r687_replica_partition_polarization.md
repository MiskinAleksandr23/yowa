# Independent adversarial audit of R-687

## 0. Verdict

The core R-687 result survives: for a finite `r`-law `P` whose every
proper marginal equals the corresponding marginal of the product law `Q`,
every finite rolewise replica recombination has `P^K-Q^K` response supported
exactly on the constant replica-index maps.  The nonlinear analogue also
survives: a finite adaptive transcript has identical laws until it first
completes all roles of one replica, and its output total variation is at
most the actual completion probability.

The frozen draft contained one false quantitative corollary.  It claimed
that `N` fresh random recombination rounds complete a replica with
probability at most `N K^(1-r)`.  Queries accumulate across rounds, so for
`K=2,r=3,N=2` the exact probability is

```text
46/64 > 2*2^(-2)=1/2.
```

The report and primary checker have been repaired.  If every role receives
an iid uniform label in each of `N` rounds, the correct union bound is

```text
c <= K[1-(1-1/K)^N]^r <= N^r K^(1-r).                       (A.1)
```

The exact adaptive theorem was already stated in terms of the actual `c`
and is unaffected.

Two norm/scope phrases were also narrowed.  The Rademacher projection is
contractive in the ambient sign-cube supremum norm.  Artificial sign flips
do not preserve a general nonuniform two-point alphabet, so the same proof
does not give physical `L^infinity` contractivity there.  Also, the finite
forbidden-difference construction excludes unwanted collisions between
distinct replicas; it does not alter internal separations inside one
replica.  Neither correction promotes the result's scope.

After these local repairs, all exact algebra, all total-variation constants,
the `r=3,4` tables, the general partition-lattice formula, the finite-row
error estimate, the legal quantifier order, and the physical-radius claims
pass independent checks.  The package remains a localization theorem, not
a proof of multiple mixing.

## 1. Pure-top laws and exact replica localization

Let `P,Q` be finite laws on `A_1 x ... x A_r` and assume

```text
P_S=Q_S                         for every proper S subset [r]. (A.2)
```

Let the replicas `X^1,...,X^K` be iid, with either law `P` or law `Q`.
For coordinate readers `f_i` and a map `alpha:[r]->[K]`, set

```text
M_alpha=product_i f_i(X_i^(alpha(i))).                       (A.3)
```

For a used replica label `a`, put `B_a=alpha^(-1)(a)`.  Replica
independence gives, with no centering assumption,

```text
E_(P^K) M_alpha
 =product_(a:B_a nonempty) E_P product_(i in B_a)f_i(X_i).   (A.4)
```

If `alpha` is nonconstant, it has at least two nonempty fibers and every
fiber is a proper subset of `[r]`.  Each factor in (A.4) is therefore
unchanged on replacing `P` by `Q`.  If `alpha` is constant, (A.4) is the
single full-role moment.  Hence

```text
E_(P^K)M_alpha-E_(Q^K)M_alpha
 = { E_P product_i f_i-E_Q product_i f_i,  alpha constant;
     0,                                    alpha nonconstant. } (A.5)
```

This proves exact localization and does not use the false principle that
arbitrary pairwise-independent laws are products.

For a centered finite bad row, let

```text
epsilon=max_(empty != B proper [r])
                 |E product_(i in B)X_i| <=1.                (A.6)
```

Every nonconstant assignment has at least two proper fibers.  Its
expectation is a product of at least two quantities bounded by `epsilon`,
so its modulus is at most `epsilon^2`.  Thus, for

```text
Phi_w=sum_alpha w_alpha M_alpha,
W_off=sum_(alpha nonconstant)|w_alpha|,                      (A.7)
```

the iid finite-row off-diagonal error is at most
`epsilon^2 W_off`.  This remains valid for a coefficient table growing
with `K`, provided that the finite table is chosen before the row is sent
far enough to make `epsilon` small.

### Biased-marginal adversarial model

The independent checker did not rely only on fair parity.  It used biased
Bernoulli product marginals `p_i` and

```text
Q(x)=product_i p_i^(x_i)(1-p_i)^(1-x_i),
P(x)=Q(x)[1+product_i(x_i-p_i)].                             (A.8)
```

All masses are positive for the tested probabilities
`(1/4,2/5,3/7)`.  Summing the correction over any omitted coordinate kills
it because `E_Q(X_i-p_i)=0`; hence all proper marginals agree.  Exhaustive
enumeration for `K=2,3`, with noncentered and non-symmetric readers,
verified (A.5) for every `alpha`.  Thus localization is not an artifact of
uniform parity or of centered sign readers.

Hard/soft parity and additive quasigroup laws remain valid additional
stress models.  Their proper marginals are products because deleting one
coordinate leaves a bijective parametrization, and smaller marginals
follow by further projection.

## 2. Adaptive transcripts, repeated queries, and exact TV constants

Fix the external random seed of a finite adaptive decision tree.  At a
noncompleting leaf, let `S_a` be the set of distinct roles queried in
replica `a`.  Repeated queries introduce no new role.  The probability of
the complete transcript at that leaf is

```text
product_a P_(S_a)(x_(S_a)).                                 (A.9)
```

Every `S_a` is proper, so (A.2) makes (A.9) identical under `P^K` and
`Q^K`.  Any output measurable with respect to seed and transcript therefore
also has identical law on the noncompletion branch.

For the completion statement, take the cutset of nodes immediately before
the first query which supplies the last missing role of some replica.
Those boundary events are disjoint, and every boundary history is still
proper in every replica.  Their total mass is consequently the same for
`P^K` and `Q^K`; call it `c`.  The two transcript laws share the entire
noncompletion submeasure of mass `1-c`.  Their residual submeasures each
have mass `c`, whence, for the convention
`d_TV=sup_A|nu(A)-nu'(A)|`,

```text
d_TV(Law_P(output),Law_Q(output)) <= c,                     (A.10)
|E_P H-E_Q H| <=2c ||H||_infinity.                          (A.11)
```

Convexity of total variation permits averaging over the external seed.
The independent checker exercised a biased law, an adaptive branch, an
explicitly repeated query, and a randomized mixture of completing and
noncompleting trees.  It verified equality of the completion probabilities
and (A.10) exactly.

### The repaired multi-round calculation

In `N` iid uniform labeling rounds, a fixed role visits a fixed replica
with probability

```text
u=1-(1-1/K)^N.
```

Independence across roles makes the fixed-replica completion probability
`u^r`; a union bound over the `K` replicas proves the first inequality in
(A.1), and `u<=N/K` proves the second.  The previously stated linear-in-`N`
bound counts only a completion contained wholly within one round.

For the smallest useful countercheck, each of three roles makes two iid
choices from two replicas.  A fixed replica is completed with probability
`(3/4)^3=27/64`.  Both replicas are completed exactly when every role used
both labels, an event of probability `(1/2)^3=8/64`.  Inclusion-exclusion
therefore gives

```text
2*(27/64)-8/64=46/64,                                       (A.12)
```

whereas the old bound was `1/2`.  The repaired union bound gives `54/64`.
This correction actually strengthens the audit: adaptive/randomized
schemes can reach a full replica sooner than the draft claimed, but every
advantage is still confined to paths that really touch a full moving row.

## 3. Partition lattice, V/U statistics, and Möbius coefficients

Order the partition lattice `Pi_r` by refinement.  For `pi` with `b`
blocks, expanding `F_pi` assigns one of `K` labels to every `pi`-block.
If the kernel of that block-labeling is `sigma>=pi`, there are exactly
`(K)_(|sigma|)` labelings with this kernel.  Therefore

```text
E F_pi=K^(-b) sum_(sigma>=pi)(K)_(|sigma|)
                            product_(C in sigma)c_C.         (A.13)
```

The collision-free statistic `G_pi` restricts the labels of distinct
`pi`-blocks to be distinct, and so

```text
E G_pi=product_(B in pi)c_B.                                (A.14)
```

Pointwise, with `A_pi=K^b F_pi` and
`B_pi=(K)_b G_pi`,

```text
A_pi=sum_(sigma>=pi)B_sigma.                                (A.15)
```

The interval Möbius coefficient is

```text
mu(pi,sigma)=product_(C in sigma)
                (-1)^(b_C-1)(b_C-1)!,                      (A.16)
```

where `b_C` counts `pi`-blocks inside `C`.  An independent restricted-growth
partition generator verified the defining convolution

```text
sum_(pi<=sigma<=tau)mu(pi,sigma)=1_(pi=tau)                 (A.17)
```

for every interval through `r=5`, rather than assuming (A.16).

For the finest partition, the audited Möbius coefficient types are:

| `r` | block sizes of `sigma` | `mu(bottom,sigma)` |
|---|---|---:|
| 3 | `1+1+1` | `1` |
| 3 | `2+1` | `-1` |
| 3 | `3` | `2` |
| 4 | `1+1+1+1` | `1` |
| 4 | `2+1+1` | `-1` |
| 4 | `2+2` | `1` |
| 4 | `3+1` | `2` |
| 4 | `4` | `-6` |

These are exactly the coefficients in the displayed `r=3,4` identities.
Independent assignment enumeration, using generic rational proper moments,
verified every one of the 5 and 15 expectation tables.

If all nonempty proper centered moments vanish and `c_[r]=rho`, only
`sigma=top` survives in (A.13).  Hence

```text
E F_pi=K^(1-|pi|)rho,
E G_pi=0  (pi<top),          E G_top=rho.                    (A.18)
```

For `K>=r`, the unbiased cumulant estimator

```text
sum_pi (-1)^(|pi|-1)(|pi|-1)! G_pi                         (A.19)
```

therefore sees the pure-top law only through `G_top`, which is the aligned
full-row average.

### Coefficient normalization and `K` growth

There is no hidden bounded recovery in the V-statistic normalization.
Multiplying a `b`-block `F_pi` by `K^(b-1)` restores its pure-top mean, but
at the all-one sign-cube point `F_pi=1`; its supremum norm is therefore at
least `K^(b-1)`.  The powers of `K` in Möbius inversion similarly encode
the collision multiplicities explicitly.  In contrast, every normalized
`G_pi` is an average of bounded monomials, but the sole responsive one is
`G_top`, which reads every role of an aligned replica.  The number and
absolute size of the cumulant coefficients depend on fixed `r`, not on
`K`; they do not delete that full-row term.

## 4. Rademacher/Hadamard diagonal projection

For real coefficients `w_alpha` on the ambient sign cube, multiply roles
`j<r` in replica `a` by independent signs `epsilon_(j,a)` and multiply the
last role by their product.  The multiplier of the monomial indexed by
`alpha` is

```text
product_(j<r) epsilon_(j,alpha(j))epsilon_(j,alpha(r)).      (A.20)
```

Its sign average is one exactly when every `alpha(j)=alpha(r)`, and zero
otherwise.  Thus the average is the diagonal projection

```text
D Phi_w=sum_a w_(a,...,a) product_i x_i^a.                  (A.21)
```

Every fixed sign multiplication is a bijection of the sign cube, so

```text
||D Phi_w||_(sign cube)<=||Phi_w||_(sign cube).              (A.22)
```

The diagonal products for different `a` can be assigned signs
independently.  For real coefficients this gives

```text
||D Phi_w||_(sign cube)=sum_a|w_(a,...,a)|.                 (A.23)
```

Exhaustive odd/even checks for `(r,K)=(3,2),(4,2)` verified (A.20)--(A.23)
for every sign-cube input and every auxiliary sign array.

The norm qualification matters.  A centered `Bernoulli(1/10)` reader has
physical alphabet `{-1/10,9/10}`, which is not stable under sign flips.  A
single three-role diagonal coefficient equal to one has physical supremum
`(9/10)^3=729/1000`, while its raw coefficient `ell^1` norm is one.  Thus
(A.23) cannot simply be relabeled as a physical-alphabet norm identity.
This does not affect exact localization (A.5), and any actual bounded
statistic still satisfies ordinary expectation/TV bounds; it only prevents
an unjustified transfer of the sharp sign-cube contraction.

## 5. Approximate replicas and legal limit order

For a finite partition fixed after freezing row `m`, twofold mixing can be
applied successively.  At stage `k`, mix every atom of the finite algebra
generated by the first `k-1` translates against every atom of the new
partition.  Finitely many table errors can be made to have arbitrarily
small total sum, while finitely many forbidden shift differences are
avoided.  Induction and the triangle inequality in total variation give an
`eta`-approximation to `P_m^K`.  This uses only two-set mixing for fixed
sets at each finite stage.

With `d_TV=sup_A`, a statistic bounded by `M` obeys

```text
|E_actual Phi-E_(P_m^K)Phi|<=2 eta M.                       (A.24)
```

The factor two is sharp: move mass `eta` from a point where `Phi=-M` to a
point where `Phi=M`.  Combining (A.24) with (A.6)--(A.7) yields exactly

```text
|E_actual Phi_w-c_([r],m)sum_a w_(a,...,a)|
 <=epsilon^2 W_off+2 eta||Phi_w||_infinity.                 (A.25)
```

The checker used a valid positive Fourier sign law with nonzero small
proper moments and a signed coefficient table to verify the first term,
and a sharp two-point TV model for the second.

The only legal triangular order is:

```text
finite K and coefficient table
 -> sufficiently late row m (pay epsilon^2 W_off)
 -> freeze its whole finite partition P_m
 -> choose replica shifts (pay 2 eta ||Phi||).               (A.26)
```

Since every scale in (A.26) is finite when the next qualitative choice is
made, coefficients growing with the already fixed `K` cause no limit
exchange.  Choosing shifts first and then replacing the row would lose the
mixing threshold and is not used.

## 6. Replica-index versus scalar-time collision

For root times `t_i`, common shifts `q_a`, local offsets `u`, and role-index
assignment `alpha`, the physical address is

```text
t_i+q_(alpha(i))+u.                                         (A.27)
```

With integer recentering and symmetric radius `R`, centers `a_i` have
minimal enclosing radius

```text
R+ceil((max_i a_i-min_i a_i)/2).                            (A.28)
```

For constant `alpha`, the common `q_a` cancels, so (A.28) is

```text
R+ceil((max_i t_i-min_i t_i)/2),                            (A.29)
```

which diverges along a pairwise-separated row.  Equality of replica labels
therefore preserves the full row diameter; it does not create a scalar
collision.

If role `i` in replica `a` at local offset `u` collides with role `j` in
replica `b` at local offset `v`, the exact equation is

```text
q_b-q_a=t_i-t_j+u-v.                                        (A.30)
```

The sign in (A.30), (A.28), and (A.29) was independently checked on a
signed interlaced root tuple.  After a row is frozen, close cross-replica
collisions can be excluded by forbidding the finite set

```text
{t_i-t_j+u-v+d: i,j,u,v fixed finite ranges, |d|<=H}.       (A.31)
```

Both orientations of a replica difference are excluded by ranging over
ordered `(i,j,u,v)` or, equivalently, by adjoining the negative set.  This
does not change same-replica internal gaps.  Conversely, deliberately
enforcing (A.30) prescribes a row-dependent replica difference.  The free
sparse extraction theorem gives no uniform whole-packet mixing estimate at
that moving prescribed difference.

The typed Bernoulli and primitive finite-state one-shape compilers remain
valid stress tests of this distinction.  Their readers or memory depend on
the frozen shape, so they do not supply fixed readers across infinitely many
bad rows and do not purport to be counterexamples.

## 7. Strongest surviving lemma and exact frontier

The strongest result which survived the audit is the following combined
finite theorem.

> **Replica diagonal/proper-stop theorem.** Let finite laws `P,Q` on an
> `r`-fold product agree on every proper marginal.  For any finite `K`,
> every rolewise multilinear recombination of `P^K-Q^K` is supported on
> the constant replica-index assignments, exactly as in (A.5).  Moreover,
> every finite randomized adaptive transcript whose every path remains
> proper in each replica has identical law under `P^K,Q^K`; in general its
> output TV is at most its probability of first completing a replica.
> Along an approximate least-bad dynamical row, the corresponding
> multilinear error is bounded by (A.25), with the legal order (A.26).

Partition inversion, cumulants, V/U statistics, and sign-cube polarization
all refine this same theorem: they either delete the response or retain an
aligned full-role replica.  Every retained aligned term has radius (A.29).

The exact unresolved frontier is therefore still

```text
moving aligned full-row response
   ==> a nonzero bounded fixed proper-role reader.           (A.32)
```

Nothing in R-687 proves (A.32).  The package supplies no tightness or
fixed-reader compactness across rows, and its one-shape compilers explain
why rowwise finite algebra alone cannot manufacture that compatibility.
Thus the missing step is theorem-strength and is not hidden in a TV
constant, a Möbius coefficient, a parity cancellation, or an illegal limit
exchange.

## 8. Reproducibility

Corrected primary files audited:

```text
replica_partition_polarization_r687.md
SHA-256 77f1c0a101e22da614faddd749092176c6d00be1400fddbc526971f464fabf62

verify_r687_replica_partition_polarization.py
SHA-256 ef71e86219efc940a1eac50bbee75dda42276693d57e9c6eaa4442016c16c0d6
```

Independent checker before its final formatting audit:

```text
verify_audit_r687_replica_partition_polarization.py
SHA-256 4ac1981bebb94a7aced40cffe3e93d4e824a7f1a239caea5cf9196f1da55e570
```

Run:

```bash
python3 verify_r687_replica_partition_polarization.py
python3 verify_audit_r687_replica_partition_polarization.py
python3 -m py_compile verify_r687_replica_partition_polarization.py
python3 -m py_compile verify_audit_r687_replica_partition_polarization.py
```

The independent checker covers biased proper-marginal models,
randomized/adaptive/repeated transcripts, the exact cross-round correction,
all partition intervals through `r=5`, the complete `r=3,4` coefficient
types, cumulant/V/U normalization growth, odd/even Hadamard projection,
the `epsilon^2 W_off` term, the sharp `2 eta M` constant, signed/interlaced
radii, and cross-replica collision equations.
