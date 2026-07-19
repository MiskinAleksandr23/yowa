# Directional Ellis remainders: exact Hilbert region and a nilpotent audit model

This note separates two facts.  On the closed set of joinings whose remote
pair marginal is already product, the coordinate-shift action has a genuine
Hilbert-space model and every directional remainder is the product map.  On
the full joining compactum the first singular-to-product transition is not
covered by that model.  A sparse-marker system shows that positivity,
affinity, commutativity, and two-step annihilation alone do not repair this
loss.

## 1. The Hilbert model after one pair marginal is product

Let `C_12` be the set of diagonal-`T`-invariant probability measures `eta`
on `X^3` whose `(x_1,x_2)` marginal is `mu tensor mu`.  Put

```text
H=L^2(mu),       K=L^2(mu tensor mu).
```

For `eta in C_12`, define the contraction

```text
V_eta:K -> H,
V_eta F = E_eta(F(x_1,x_2) | x_0).
```

Rectangle integrals show that `eta -> V_eta` is injective and is a
homeomorphism from the joining topology on `C_12` to the relative weak
operator topology on its image.  For

```text
R_(p,q) eta=(Id x T^p x T^q)_* eta
```

one has, up to the harmless sign convention for the Koopman operator,

```text
V_(R_(p,q) eta)=V_eta (U^p tensor U^q).                 (1)
```

If `|p_i|,|q_i| -> infinity`, mixing gives

```text
U^p_i tensor U^q_i -> Theta tensor Theta
```

in the weak operator topology.  Composing on the left with the fixed bounded
operator `V_eta` and using (1) proves

```text
R_(p_i,q_i) eta -> mu^3                               (2)
```

for every `eta in C_12`.  Thus a directional Ellis remainder is already the
constant product map on `C_12`.  A possible nonproduct value can occur only
when the remainder is first applied outside this Hilbert region, notably to
the diagonal joining, whose remote marginal is singular.

This identifies the precise continuity failure: the domain Hilbert space of
conditional expectation changes from `L^2` of a graph marginal to
`L^2(mu^2)`.  There is no single bounded multiplication/diagonal operator
that makes (1) continuous across that transition.

## 2. A compact sparse-marker system with a nonzero square-zero remainder

Let `A={N_j:j>=1}` be a strictly increasing set of positive integers such
that

```text
N_(j+1)-N_j -> infinity
```

and let `x=1_A in {0,1}^Z`.  Let `S` be the two-sided shift, let `e` be the
configuration with a single `1` at the origin, and let `0` be the zero
configuration.  Set

```text
Y=closure{S^k x:k in Z}.
```

Then exactly

```text
Y={S^k x:k in Z} union {S^k e:k in Z} union {0}.       (3)
```

Indeed, for a sequence of shifts `t_l`, either `t_l` is eventually fixed;
its distance from `A` is bounded with an eventually fixed signed offset, in
which case the growing gaps leave one marker in every fixed window; or its
distance from `A` tends to infinity, in which case every fixed window is
eventually zero.  These give respectively the three kinds of points in (3).

After choosing the sign convention so that `S^N x` reads the window around
the marker at `N`, one has pointwise on all of `Y`

```text
S^N_j -> p,
p(S^k x)=S^k e,
p(S^k e)=0,
p(0)=0.                                                (4)
```

Consequently `p` is nonconstant but

```text
p o p = c_0,                                           (5)
```

the constant map to `0`.  More generally, every cluster map of powers
`S^n` with `|n|->infinity` sends the orbit layer of `x` into the singleton
marker layer or to zero, and sends the singleton layer to zero.  Hence the
composition of any two such remainder maps is `c_0`.

Pass to the compact convex simplex `Prob(Y)`.  Pushforward by `S` is an
affine homeomorphism preserving positivity and total mass.  Bounded
convergence applied to every continuous test function in (4) gives

```text
(S^N_j)_* -> p_*
```

pointwise on `Prob(Y)`, and `p_*` is a nonconstant affine positive map with
`p_*^2` equal to the constant map `nu |-> delta_0`.  If desired, make this a
`Z^2` action by letting `(a,b)` act as `S^a`; every directional net has
`|a|->infinity`, so the same two-step-null conclusion holds.

Thus the following collection of properties does not force a directional
remainder to be constant:

- a compact metrizable convex phase space;
- an abelian action by affine homeomorphisms;
- positivity on the probability simplex;
- equivariance of cluster maps with every fixed group element;
- the fact that every product of two directional remainders is constant.

Any successful diagonal promotion must use additional structure of actual
self-joinings and the three linked pair-marginal maps, not an abstract Ellis
or positive-affine argument.

## 3. A valid idempotent-ultrafilter consequence, and its limitation

The cone

```text
C={(p,q) in Z^2:0<p<q}
```

is an additive semigroup and contains configurations arbitrarily far from
the three collision lines.  Its Stone--Cech closure contains idempotents.
Every idempotent ultrafilter supported cofinally in this cone gives a
directional idempotent remainder.  The two-step annihilation lemma therefore
forces that remainder to be the product map.

This proves only an IP/idempotent form of multiple mixing.  A prescribed bad
sequence need not belong to any idempotent ultrafilter: a sparse set of
configurations need not be IP-large or piecewise syndetic.  The sparse-marker
model realizes exactly such a transient sequence.  Promoting this fact to
ordinary convergence would require a separately proved largeness or
recurrence property of every nonzero higher-correlation level set; no such
property follows from compactness alone.
