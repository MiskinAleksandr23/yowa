# R-212: the prescribed-difference homoclinic group and a rank-one stress

This note audits the following possible route.  Given one separated time
array, intersect the strong homoclinic groups along all of its difference
sequences, pass the resulting symmetries to an off-diagonal cluster joining,
and try to deduce ergodicity of that group from twofold mixing.  The first
passage is valid.  The proposed ergodicity consequence of mixing is not: a
mixing rank-one automorphism and the arithmetic-progression array already
give a trivial prescribed-difference group.

The last sentence is a stress on a *structural lemma*, not a counterexample
to multiple mixing.  Mixing rank-one automorphisms are themselves known to
be multiply mixing.  Consequently the stress rules out only an argument
which tries to obtain homoclinic-group ergodicity from mixing and separation
alone.

## 1. Exact group attached to a time array

Use

```text
C_n(S)=T^n S T^(-n),    S in Aut(X,mu).                (1.1)
```

Let

```text
a(m)=(a_0(m),...,a_(r-1)(m))                           (1.2)
```

have pairwise differences tending to infinity in absolute value.  Define
the all-differences group

```text
G_a(T)={S: C_(a_i(m)-a_j(m))(S)->Id strongly
             for every ordered pair i!=j}.             (1.3)
```

All ordered pairs are imposed so that every possible anchor is available.
With a one-sided convention, (1.6) below is available only for anchors whose
required oriented differences were included.  Replacing `T` by `T^(-1)`
reverses all orientations simultaneously; it cannot repair an arbitrary
mixed choice of pair orientations.  Strong operator convergence of Koopman
unitaries is stable under multiplication and inversion, so (1.3) is a
group.

For the graph joining

```text
lambda_m=(T^(a_0(m)),...,T^(a_(r-1)(m)))_*mu,           (1.4)
```

change the base point from `x` to `Sx`.  This gives the exact identity

```text
(C_(a_0(m))(S),...,C_(a_(r-1)(m))(S))_*lambda_m
 =lambda_m.                                             (1.5)
```

Translate all times by `-a_q(m)`.  This leaves `lambda_m` unchanged up to
the common measure-preserving change of base variable and makes the `q`th
coordinate time zero.  If `S in G_a(T)`, (1.5) and strong convergence in
all other coordinates imply, for every rectangle cluster limit `lambda`,

```text
(Id,...,Id,S,Id,...,Id)_*lambda=lambda,                 (1.6)
```

with `S` in coordinate `q`.

Here is the complete passage, including the fact that `lambda_m` is usually
singular.  For bounded `f_i`, telescope the difference between the two
rectangle integrands.  The term changing coordinate `i` is at most

```text
prod_(j!=i)||f_j||_infinity
 ||f_i o C_(a_i(m)-a_q(m))(S)-f_i||_(L1(mu)),           (1.7)
```

because every one-coordinate marginal of `lambda_m` is `mu`.  Strong `L2`
convergence makes (1.7) tend to zero.  Rectangle convergence and a monotone
class argument prove (1.6).  Thus no absolute continuity of the cluster
joining is being assumed.

If `G_a(T)` acts ergodically, (1.6) for one coordinate makes that coordinate
independent of the rest.  At a least failed mixing order all proper
marginals are product, hence `lambda=mu^r`.  This is the valid
sequence-specific Gordin mechanism.

Notice that the anchor group

```text
G_(a,q)(T)={S: C_(a_i(m)-a_q(m))(S)->Id for all i!=q}   (1.8)
```

already suffices for (1.6).  The all-pair group (1.3) is smaller and asking
it to be ergodic is therefore an even stronger requirement.

There is a further exact consequence which uses all coordinate invariances,
not ergodicity.  Let

```text
F_a={A in B:S^(-1)A=A mod 0 for every S in G_a(T)}.    (1.9)
```

The group `G_a(T)` is normalized by `T`, since conjugating `S` by a fixed
power of `T` conjugates every limit in (1.3) by that same fixed power.
Therefore `F_a` is a `T`-factor.  Moreover, (1.6) in every coordinate gives

```text
int product_i f_i(x_i) dlambda
 =int product_i E(f_i|F_a)(x_i) dlambda                (1.10)
```

for all bounded `f_i`.  To replace coordinate `q`, hold the other tests
fixed.  The resulting signed measure on `x_q` is absolutely continuous
with respect to `mu`; its density is fixed by every `S in G_a(T)` and hence
is `F_a`-measurable.  Pairing against this density replaces `f_q` by
`E(f_q|F_a)` without changing the integral.  Repeat over all coordinates.

Consequently, in a threshold-minimal bad factor of R-202, the factor
`F_a` retains the *entire fixed defect*, not merely a lower bound.  Minimality
forces `F_a=B`.  Thus every member of `G_a(T)` fixes every measurable set,
so

```text
G_a(T)={Id}                                             (1.11)
```

inside any threshold-minimal counterexample package.  This origin-specific
descent is stronger than the rank-one stress below: a minimal bad model, if
one exists, is forced onto the homoclinically trivial side of the dichotomy.
It does not itself contradict mixing, since Section 2 shows that mixing
systems with trivial relevant homoclinic groups exist.

## 2. Mixing does not force this group to be ergodic

Let `R` be a mixing rank-one probability automorphism on a nontrivial
standard nonatomic probability space.  Such automorphisms exist (for
example, standard mixing staircase/rank-one constructions).  Take, already
for `r=3`,

```text
a(m)=(0,m,2m),    m=1,2,... .                          (2.1)
```

This is pairwise separated since its positive differences are `m` and
`2m`.  The group in (1.3), or the version using only positive differences,
is contained in

```text
H^+(R)={S: C_m(S)->Id strongly as m->infinity}.         (2.2)
```

Define the weakly homoclinic group in the same orientation by

```text
WH^+(R)={S: (1/N)sum_(m=1)^N V_(C_m(S))->I strongly}.  (2.3)
```

The inclusion

```text
H^+(R) subset WH^+(R)                                 (2.4)
```

is elementary and uses only the valid pointwise-to-Cesaro direction.  For
each fixed `f in L2`, individual strong convergence gives

```text
||(1/N)sum_(m=1)^N(V_(C_m(S))-I)f||_2
 <=(1/N)sum_(m=1)^N||(V_(C_m(S))-I)f||_2 ->0.          (2.5)
```

Ryzhikov's rank-one theorem has the exact hypotheses and conclusion:

> If a probability-preserving automorphism is mixing and has rank one,
> then its weakly homoclinic group is trivial.

The paper uses conjugates `R^(-m)SR^m`, whereas (1.1) uses the opposite
orientation.  Apply the published theorem specifically to `R^(-1)`, which
is again mixing and rank one.  Hence

```text
WH^+(R)={Id},   H^+(R)={Id},   G_a(R)={Id}.             (2.6)
```

The identity group is not ergodic on a nontrivial nonatomic probability
space.  Therefore

```text
mixing + pairwise separation
  does not imply ergodicity of the prescribed-difference group.          (2.7)
```

The same stress works for every finite `r>=2` with
`a_i(m)=im`, since one of the difference sequences is the complete sequence
`m=1,2,...`.

No mean-to-pointwise inference occurs here.  Ryzhikov gives triviality of
the *larger averaged group*; (2.5) puts the individual strong group inside
it.  The invalid reverse implication, from (2.3) to individual convergence
on a prescribed sequence, is never used.

## 3. What the named Gordin--Ryzhikov theorems actually say

The hypotheses relevant to this route are as follows.

1. Gordin's original result concerns the ordinary one-sided strong
   homoclinic group

   ```text
   H(T)={S:T^n S T^(-n)->Id strongly as n->infinity}.
   ```

   Ergodicity of `H(T)` implies mixing of `T`.  It is a sufficient
   hypothesis; it is not asserted to follow from mixing.

2. Ryzhikov's Theorem 4.1 in *Ergodic Homoclinic Groups, Infinite Sidon
   Constructions and Poisson Suspensions* strengthens the conclusion:
   a probability automorphism with ergodic `H(T)` is mixing of every finite
   order.  Its proof uses individual strong convergence of each conjugate,
   exactly as in (1.7), followed by ergodicity.  No Cesaro convergence is
   substituted.

3. For an infinite set `P subset Z`, Ryzhikov defines

   ```text
   H_P(T)={S:T^(-n)ST^n->Id strongly as n in P,
                |n|->infinity}.                        (3.1)
   ```

   His sequence induction theorem assumes both that `H_P(T)` is ergodic
   and that the already-known lower-order correlation convergence holds for
   the indicated sequences with all their time values in `P`.  It then adds
   one anchor set.  It does not assert ergodicity of `H_P(T)` from mixing.

4. Ryzhikov's rank-one theorem (Theorem 8 in the Russian body of
   *Weakly Homoclinic Groups of Ergodic Actions*; restated in its English
   summary) assumes a mixing probability automorphism of rank one and
   concludes `WH(T)={Id}`.  The elementary inclusion `H(T) subset WH(T)`
   then also gives

   ```text
   H(T)=WH(T)={Id}.                                    (3.2)
   ```

   The rank-one assumption is used here only to falsify the proposed
   universal structural implication (2.7), never as an assumption in the
   original multiple-mixing problem.

Primary sources checked:

* V. V. Ryzhikov, *Ergodic Homoclinic Groups, Infinite Sidon
  Constructions and Poisson Suspensions*, arXiv:1404.0361, Theorem 4.1 and
  Lemma 4.2.
* V. V. Ryzhikov, *Homoclinic Invariants of Ergodic Actions*,
  arXiv:1611.09166, definition of `H_P(T)` and Theorem 5.
* V. V. Ryzhikov, *Weakly Homoclinic Groups of Ergodic Actions*,
  arXiv:1901.09028, Theorem 8 (rank-one triviality).

## 4. Exact boundary of the stress

The array (2.1) is not bad for the chosen `R`: mixing rank-one
automorphisms are known by other methods to be mixing of all orders.  Thus
the example does **not** refute the logically narrower assertion

```text
if a separated array has a nonproduct off-diagonal cluster,
then its prescribed-difference group is ergodic.        (4.1)
```

But (4.1), combined with Section 1, immediately eliminates every least
failed order and therefore proves the full conjecture.  It is not a
standard consequence of Gordin's or Ryzhikov's theorems; it is a
theorem-strength new assertion about the special origin of a bad
off-diagonal limit.

For a genuinely sparse difference set `P`, triviality of `WH(T)` also does
not imply triviality of `H_P(T)`: convergence on a zero-density subsequence
need not control the Cesaro average over all integers.  The arithmetic
progression stress was deliberately chosen so that one difference runs
through every positive integer and (2.5) applies.  Any later use on an
arbitrary hypothetical bad array must supply a new origin-specific reason,
not a density or averaging shortcut.

**Outcome.**  The graph-invariance half of the sequence-specific
homoclinic route is exact.  Ergodicity of the relevant group cannot be
deduced from mixing and separation alone, even in a well-understood mixing
class.  The only viable reopening is to derive additional homoclinic
structure specifically from a nonproduct off-diagonal cluster, or to obtain
one-coordinate invariance directly without asserting ergodicity of the
whole group.
