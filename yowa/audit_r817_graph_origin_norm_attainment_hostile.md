# Hostile audit of R-817: marked saturation, attainment, and the random-swap firewall

## 0. Audit verdict

**PASS.  No primary repair is required.**

The frozen R-817 report and checker have the declared hashes.  The positive
and negative halves survive independent reconstruction:

1. A bounded approximate equality sequence for a contraction cannot weakly
   escape if one fixed output functional remains nonzero on those same
   vectors.  Every weak cluster point lies in the equality space, and the
   mark makes that cluster point nonzero.
2. Under product remote marginal and independence of the source from every
   strict remote coalition, a uniformly bounded low-defect pure-top input
   has a quantitative pure-top lift of its centered output square.  The
   constants `2^(s+1)C` and `2^(2s+2)C^2` are valid.
3. A positive marked leaf barycenter and vanishing average carre-du-champ
   select one leaf carrying both a persistent marked linear or quadratic
   response and vanishing defect.  The two branches both satisfy the first
   item.
4. The stationary hard-core adjacent-swap construction is mixing, has
   product strict role faces, has `||QP_top||=1`, and has no nonzero
   pure-top equality vector.  Its majority extremizers use one binary orbit
   palette but weakly escape.
5. The independent noisy lane carries the asserted fixed marked covariance
   while remaining orthogonal to those majority modes.  It therefore
   refutes only the inference from an **unrelated** mark and norm one to
   marked approximate extremizers.
6. The firewall is not a scalar-power graph cluster.  Its site-dependent
   hidden permutation changes internal word geometry, and the Bernoulli
   marginal has product limits along separated scalar graph rows.

The exact logical conclusion is therefore unchanged:

```text
marked average saturation
 -> nonzero attained pure-top equality;                         VERIFIED

current R-804/R-810 marked response
 -> marked average saturation;                                 OPEN

finite palette + norm one + unrelated fixed mark
 -> attainment / marked hard modes;                            FALSE

attainment
 -> contradiction to mixing at the R-487/PID frontier;         OPEN.
```

The primary does not claim saturation, a scalar graph realization of the
firewall, the PID contradiction, or universal multiple mixing.

---

## 1. Frozen provenance and audit method

The primary bundle verifies without modification:

```text
fcfab6f79d34274b3ee48f900c4e479c3478f3dc5741dc8b7405e9ccfe85063d  r817_graph_origin_norm_attainment_attack.md
273d29969fecc3be8dd9ce812b7075db9889e542282febe5ade3f206d82328b0  verify_r817_graph_origin_norm_attainment_attack.py
```

The hostile checker independently tests:

* a diagonal norm-one/nonattained contraction and weak escape from every
  fixed finite mark;
* the exact Hoeffding square lift on a rational noisy-parity block;
* the weighted low-defect/marked-leaf selection inequality, including the
  zero-average-defect edge case;
* hard-core involutive permutations with nonuniform positive environment
  weights;
* strict role-face productness by exact enumeration;
* the majority boundary estimate and cutoff scale;
* finite-cylinder rigidity under swaps with fresh outside coordinates;
* the independent noisy mark identity; and
* all scope and provenance statements.

The random-swap infinite-system claims are also audited analytically below;
a finite cyclic block alone would not prove equality-space triviality,
because finite permutation invariants can depend on the number of plus
signs.  R-817 correctly uses the infinite iid finite-permutation invariant
sigma-field instead.

---

## 2. Marked approximate equality really attains

Let `Q:H->K` be a contraction, `M<=H` closed, and

```text
D=(I-Q^*Q)^(1/2).                                   (2.1)
```

For bounded `h_n in M`, weak compactness gives a subsequence
`h_n -> h` weakly.  If `||Dh_n||->0`, boundedness of `D` gives
`Dh_n -> Dh` weakly, while strong convergence to zero forces `Dh=0`.
Closed subspaces are weakly closed, so `h in M`.  Finally,

```text
Re<m,Qh_n> >=delta
```

passes to the limit through the fixed functional `Q^*m`, giving
`Re<m,Qh> >=delta`; hence `h!=0`.  The identity

```text
||Dh||^2=||h||^2-||Qh||^2                         (2.2)
```

proves equality.  No compact orbit or strong convergence of `h_n` is
used.

The corollary on weak escape is also exact.  If the equality space in `M`
is zero, every weak cluster point of an approximate equality sequence is
zero.  Boundedness plus uniqueness of the weak cluster point implies the
whole sequence converges weakly to zero.  It therefore loses every fixed
input mark and, by intertwining with `Q^*`, every fixed output mark.

The modulus variant is harmless: rotate each complex vector, or pass to a
phase subsequence, without changing `||Dh_n||`.  The primary does not use
this phase step to identify a moving response mark with a fixed one.

This proves the sharp quantifier distinction:

```text
one fixed mark on the same approximate equality sequence;       ENOUGH
one fixed mark on a different response sequence;                 NOT ENOUGH.
```

---

## 3. The pure-top square lift

Let `lambda` couple a source `X` to remote roles `Y_1,...,Y_s`.  Assume the
remote marginal is the role product and `X` is independent of `Y_I` for
every proper `I`.  For `h=P_top h`, put

```text
r=Qh,
d=E_lambda |h(Y)-r(X)|^2,
a=E|r|^2,
s=|r|^2-a,
k=P_top(|h|^2).                                    (3.1)
```

If `||h||_infinity<=C`, the Markov bound also gives `||r||_infinity<=C`,
and therefore

```text
|||h(Y)|^2-|r(X)|^2||_2 <=2C sqrt(d).              (3.2)
```

For every proper role set `I`, source/proper-face independence gives

```text
E(|r(X)|^2 | Y_I)=a.                               (3.3)
```

Projecting (3.2) to `Y_I` yields

```text
||E_I|h|^2-a||_2<=2C sqrt(d).                      (3.4)
```

There are `2^s-1` proper Hoeffding terms.  Adding (3.2) to their total
error gives exactly the safe bound

```text
||k(Y)-s(X)||_2
 <=[1+(2^s-1)]2C sqrt(d)
 =2^(s+1)C sqrt(d).                                (3.5)
```

Conditional expectation to `X` proves the same bound for `Qk-s`.
Conditional variance is the squared distance to the source subspace, so

```text
int Gamma_Q(k)
 <=||k(Y)-s(X)||_2^2
 <=2^(2s+2)C^2 d.                                  (3.6)
```

Also `||k||_infinity<=2^sC^2`, since the Hoeffding formula has `2^s`
conditional-expectation terms.  Thus a fixed mark on `s` transfers to
`Qk` with `o(1)` error, while `k` remains a uniformly bounded pure-top
approximate equality vector.  Lemma 1.1 applies.

No illegal statement that `|h|^2` itself is top is made.  The proper-face
independence is used precisely to remove its lower Hoeffding projections.

---

## 4. Selecting the same marked low-defect leaf

Let probability weights `w_x` obey

```text
bar d=sum_x w_x d_x ->0,
sum_x w_x y_x >=delta,
d_x>=0,                    |y_x|<=M.               (4.1)
```

For `bar d>0`, put `tau=sqrt(bar d)`.  The bad mass is at most
`sqrt(bar d)`.  If every good leaf had `y_x<delta/2`, then

```text
sum_x w_xy_x
 <=delta/2+M sqrt(bar d)<delta                     (4.2)
```

for large depth, a contradiction.  Hence one leaf has

```text
d_x<=sqrt(bar d),                 y_x>=delta/2.     (4.3)
```

If `bar d=0`, every positive-weight leaf already has `d_x=0`, and the
positive average supplies a marked one directly.  This is the trivial edge
case implicit in R-817.

The marked leaf response is the sum of a linear scalar and a quadratic
scalar.  From a sum at least `delta/2`, at least one summand is at least
`delta/4`; no positivity of either summand is assumed.  Passing to one of
the two branches on a subsequence is legitimate.

In the linear branch,

```text
u=2Re(conjugate(c)h),
Qu=2Re(conjugate(c)Qh),
E|u-Qu|^2<=4|c|^2d.                                (4.4)
```

The real part remains pure top because conditional expectations commute
with conjugation.  In the quadratic branch, Section 3 supplies `k`.
Uniform boundedness of the finite R-791 catalogue bounds `M`, `c`, `h`,
and `k`.  Both branches therefore satisfy the marked attainment lemma on
the **same selected leaves**.

This validates the primary implication

```text
persistent fixed-phase marked R-791 leaf-square barycenter
+ average leaf Gamma ->0
 -> nonzero attained pure-top equality.             (4.5)
```

R-791, R-804 and R-810 do not supply the second premise.  R-817 states that
gap explicitly rather than deriving it from positivity.

---

## 5. Finite palette and spectral escape

Intertwining immediately closes only bounded relative word patterns.  If

```text
h_n=U^(a_n)h,
```

then the defect is independent of `n`; a vanishing defect was exact from
the start.  A finite list of rerooted vectors reduces to this case after a
subsequence.

An escaping relative gap is different.  One Bernoulli coordinate already
has an orthonormal orbit.  Odd majority windows from that one binary
palette satisfy

```text
||Uf_L-f_L||_2^2=O(L^(-1/2)),       f_L ->0 weakly. (5.1)
```

Each fixed `f_L` is a centered cylinder; its correlations vanish outside a
finite lag range, so its spectral measure is absolutely continuous.  The
densities nevertheless concentrate near frequency one as `L` grows.
Pointwise Rajchman decay is therefore not uniform over the moving word
catalogue.

Banach--Saks or Mazur convexifies a weakly null sequence toward zero.  It
does not produce a nonzero literal graph row, and normalizing the small
convex block discards the estimate being transported.  If one fixed mark
prevents weak escape on the same modes, Section 2 already gives attainment.

---

## 6. The hard-core random-swap joining

### 6.1 Stationarity, mixing and marginals

The environment chain has transitions

```text
0 ->1 with p,       0->0 with 1-p,       1->0 with 1,
0<p<1.                                                (6.1)
```

Its stationary version is irreducible and aperiodic and has no adjacent
ones.  Marked edges are disjoint, so the local rule `pi_S` swaps every
marked adjacent pair, fixes the other sites, is involutive and commutes
with the shift.  It is a finite-radius function of `S`.

Conditional on `S`, permuting an iid parity lane leaves its law iid and
independent of `S`.  Conditional on the iid noise signs `Z`, multiplying a
second iid fair lane coordinatewise also leaves it iid and independent of
`Z`.  Hence the source is a two-lane Bernoulli process with the required
marginal.  The full joining is a finite-radius factor of a product of a
mixing finite-state Markov shift and Bernoulli shifts, hence is mixing.

### 6.2 Strict role faces

If remote role `j` is omitted, condition additionally on `S`, `Z`, and all
retained roles.  In lane one the missing iid role process is read through a
coordinate permutation; in lane two it is multiplied by a fixed sign
sequence.  Both operations preserve the fair product law.  The two missing
lanes are independent, so the conditional source law is the two-lane fair
product and does not depend on the retained data.  Thus the source is
independent of every proper remote coalition.  Remote roles were iid from
the start.  Every strict role face is product.

This argument works for the stationary Markov weights, not only for the
uniform finite hard-core patterns used by the primary checker.  The hostile
checker repeats the finite face enumeration with deliberately nonuniform
positive environment weights.

### 6.3 Norm one on pure top

After projecting the remotes to their two parity processes, lane one is

```text
(Kf)(u)=E_S f(u o pi_S).                            (6.2)
```

For an interval of odd length `L`, internal swaps preserve the interval;
only its two boundary edges can exchange sites.  Hence the symmetric
difference from its image has at most four sites, and majority can change
only when its sum has absolute value at most four.  The central-binomial
bound gives

```text
P(f_L o pi_S !=f_L)=O(L^(-1/2)),
||Kf_L-f_L||_2=O(L^(-1/4)).                        (6.3)
```

The majority is centered and, as a function of the full role parity,
conditions to zero on every proper role coalition.  Thus it is pure top.
The contraction has approximate unit vectors and

```text
||QP_top||=1.                                       (6.4)
```

The growing window length is essential.  The colors come from one fixed
binary orbit palette, but the translated word span is not finite
dimensional or norm precompact.

### 6.4 Nonattainment and multiplicative domain

The Jensen variance identity for lane one says

```text
E_S||f o pi_S-Kf||_2^2=||f||_2^2-||Kf||_2^2.      (6.5)
```

Equality forces `f o pi_S` to be independent of `S`.  On the positive
event that the two neighboring hard-core bits vanish, both values of the
central edge bit have positive conditional probability.  The corresponding
permutations differ by exactly that adjacent transposition, after a common
disjoint permutation.  Thus equality forces invariance under every adjacent
coordinate transposition and hence every finite coordinate permutation.
The invariant sigma-field of an infinite iid sequence is trivial, so the
lane-one equality functions are constants.

On lane two, both noise signs have positive probability at every site.
Equality forces invariance under every finite coordinate sign flip.  This
is the iid tail invariant sigma-field and is also trivial.  Before these two
channel tests, equality through the first conditional expectation forces a
remote function to depend only on the two parity processes.  Hence every
equality function for the full `Q` is constant:

```text
||Qg||_2=||g||_2  => g is constant.                (6.6)
```

Constants have zero pure-top projection, so the norm-one restriction has
no nonzero equality vector.  Pointwise multiplicative-domain equality
implies the integrated norm equality, and therefore the Markov
multiplicative domain is exactly `C1`.

This infinite iid argument is necessary.  In a finite cyclic block,
permutation-invariant functions of the total number of plus signs remain;
the primary does not make the invalid finite-block inference.

---

## 7. The unrelated marked lane and graph-origin scope

Split the remote roles into nonempty proper sets `I,I^c` on noisy lane two:

```text
F=product_(i in I)A_i,
G=product_(i notin I)A_i,
m=U,
U=(FG)Z,                 EZ=rho.                   (7.1)
```

The missing-role mask gives `QF=QG=0`, while binary Bayes/noise gives

```text
Q(FG)=rho m.                                        (7.2)
```

Consequently the fixed covariance is `c=rho m`, with marked scalar `rho`
and energy `rho^2`.  The majority extremizers use lane one, so their images
are independent of `m` and

```text
<m,Qf_L>=0.                                         (7.3)
```

The construction therefore separates “a fixed mark exists somewhere in
the response” from “the same mark sees the approximate equality modes.”
It does not refute the marked saturation theorem.

Finally, the firewall's map `t->pi_S(t)` has site-dependent displacement.
A scalar graph row translates every word site by one common integer and
preserves all internal differences.  The firewall changes a word pattern
at boundary-crossing swaps.  Its hidden environment is averaged inside the
joining rather than selected as one scalar cofinal row.  For the Bernoulli
base, separated scalar-power graph clusters are product by mixing of all
orders.  Thus the firewall is not a graph-origin counterexample.

Scalar chronology does rule out this particular mechanism, but it does not
prove the missing average-Gamma saturation.  That same-sequence diagonal/
offdiagonal comparison remains open exactly as stated in R-817.

---

## 8. Hostile implication ledger

```text
bounded approximate equality + fixed mark on the same modes
 -> nonzero attained equality;                                  ACCEPTED

proper-product faces + uniform L_infinity + small Gamma(h_n)
 -> pure-top square lift with small Gamma;                       ACCEPTED

positive marked average + small average Gamma
 -> one same marked low-defect leaf;                             ACCEPTED

finite orbit palette
 -> finite-dimensional/precompact translated word span;         REJECTED

hard-core random-swap joining
 -> stationary mixing proper-independent joining;               ACCEPTED

its pure-top channel
 -> norm one with no nonzero equality vector;                    ACCEPTED

independent noisy lane
 -> fixed covariance mark on the majority extremizers;          REJECTED
                                                    mark is orthogonal

random-swap firewall
 -> separated scalar-power graph cluster;                        REJECTED

R-804/R-810 current mark
 -> average-Gamma saturation;                                   NO ARROW

R-817 Theorem 3.1
 -> unconditional attainment for the actual compiler;           NO

universal multiple mixing theorem;                               OPEN
graph-origin counterexample;                                     NONE CLAIMED.
```

The independent audit therefore accepts R-817 without qualification beyond
the scope already written in the primary: saturation, not compactness, is
the remaining entrance to attainment.

---

## 9. Frozen primary inputs

```text
fcfab6f79d34274b3ee48f900c4e479c3478f3dc5741dc8b7405e9ccfe85063d  r817_graph_origin_norm_attainment_attack.md
273d29969fecc3be8dd9ce812b7075db9889e542282febe5ade3f206d82328b0  verify_r817_graph_origin_norm_attainment_attack.py
d26fd2360b3e71de0f58c44dc1cd0ce58d8fd20dac100e564fcc1ca39587453e  r791_carre_du_champ_multiplicative_domain_attack.md
694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff  r798_uniform_spectral_exclusion_graph_origin_attack.md
338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c  r804_positive_block_subcube_packet_bridge_attack.md
59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2  r810_current_energy_crossed_variance_comparison_attack.md
514c42ffc007d4ba8cb5f93ed350b30ff52eb91cf12e8cd4f438c4fc7926b530  r813_finite_color_cluster_ergodicity_direct_attack.md
cea149184237f4ee7beb4c7a7cdc548690385c38e57564c63e1abac3ccf80726  r815_hard_response_equality_pid_frontier_attack.md
179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee  zero_entropy_secret_factor_r487.md
```
