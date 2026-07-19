# R-141: homogeneous-sign reduction by a mixing cyclic root

## 0. Result

Let `r>=3`, and suppose that `T` is mixing of every order below `r` but is
not mixing of order `r`.  Then there is another invertible mixing
probability-preserving transformation `R`, one centered sign observable

```text
G:Y->{-1,1},              integral G dnu=0,             (0.1)
```

and a pairwise-separated sequence of `r`-tuples `N_i(m)` such that

```text
integral product_(i=0)^(r-1) G o R^(N_i(m)) dnu
```

does not tend to zero.  More precisely, `R` can be taken as a Bernoulli
extension of a cyclic root of `T^(times L)` for any sufficiently large
integer `L`.

Thus a least-order counterexample may be assumed to have one homogeneous
balanced sign in every role.  The construction preserves ordinary limits,
arbitrary signed/interlaced times, and the exact failed order.  It does not
prove that a homogeneous soft sign defect vanishes; it makes the Laurent,
common-stationary-law, and symmetric-cube mechanisms applicable without a
typed-observable loophole.

## 1. Centered typed witnesses at a least failed order

Choose bounded real functions `f_0,...,f_(r-1)` and integer times `n_i(m)`
whose pairwise differences escape, so that the order-`r` correlation defect
does not vanish.  Expanding every `f_i` into its mean plus its centered part,
all terms supported on fewer than `r` roles have the product limit by the
minimality of `r`.  After a subsequence there are therefore centered bounded
real functions `u_i` and a number `c!=0` such that

```text
integral product_i U_T^(n_i(m))u_i dmu ->c.            (1.1)
```

Scale the `u_i` so that `||u_i||_infinity<=1`.  No order or sign assumption
on the times is made.

## 2. A mixing cyclic root with an aperiodic residue pattern

Choose `L>2r` and distinct residues

```text
s_i=i,                    0<=i<r.                      (2.1)
```

The subset `S={s_0,...,s_(r-1)}` has trivial translation stabilizer in
`Z/LZ`: if `S+k=S`, then `k=0`.  For example, it is a proper interval of
length `r<L/2` in the cyclic group.

On `Y_0=X^L` with measure `nu_0=mu^L`, define

```text
C(x_0,...,x_(L-1))=(T x_(L-1),x_0,...,x_(L-2)).       (2.2)
```

Then

```text
C^L=T^(times L).                                      (2.3)
```

The Cartesian power on the right is mixing because `T` is mixing: the
two-point correlation of two measurable rectangles factors into `L`
two-point correlations for `T`, and approximation by finite unions of
rectangles gives the assertion for all measurable sets.  Hence `C` is
mixing.  Indeed, write every escaping integer as `Lq+a`, where
`0<=a<L`.  On each of the finitely many residue classes, `|q|` tends to
infinity and mixing of `C^L` applies after precomposing one fixed observable
with `C^a`.  This proves the full limit, not merely a residue-subsequence
limit, and works in both time directions.

More generally, the same rectangle argument shows that if `T` mixes through
order `k`, then `T^(times L)` does too.  After fixing the finitely many
residues of a separated `k`-tuple modulo `L`, its quotient tuple remains
pairwise separated.  Thus `C`, and later `C times B`, mix through every
order below `r`; the constructed failure really has least order `r`.

The coordinate formula used below, valid for every integer `n` (positive or
negative) and all `0<=a,s<L`, is

```text
(C^(Ln+s)x)_a
   = T^(n+1_[a<s]) x_(a-s mod L).                    (2.3a)
```

It follows directly from `C^(Ln+s)=C^s(C^L)^n`; hence no Euclidean-division
argument restricted to nonnegative powers is hidden here.

For a real parameter vector `z=(z_0,...,z_(r-1))`, put

```text
F_z(x)=sum_j z_j u_j(x_(s_j)),
N_i(m)=L n_i(m)+s_i.                                  (2.4)
```

Every pairwise difference of the `N_i(m)` escapes in absolute value.

## 3. Exact monomial isolation

Consider the degree-`r` polynomial

```text
P_m(z)=integral product_i U_C^(N_i(m))F_z dnu_0.       (3.1)
```

Expand first over all maps

```text
j:{0,...,r-1}->{0,...,r-1}.
```

For the term indexed by `j`, the factor selected at slot `i` is `u_(j(i))`
and, using (2.2)--(2.4), it lies on source track

```text
k_i=s_(j(i))-s_i mod L                                (3.2)
```

at time `n_i(m)+epsilon_i`, where `epsilon_i` is either zero or one and is
fixed by the two residues.  Explicitly,

```text
epsilon_i=1_[s_(j(i))<s_i].                           (3.2a)
```

Product measure across the `L` source tracks
factorizes the term into one correlation for every level set of the map
`i |-> k_i`.

If this map has at least two nonempty level sets, every level set has size
strictly below `r`.  Its times remain pairwise separated after the fixed
zero/one offsets.  Mixing of that lower order makes its correlation tend to
the product of the means, hence to zero.  (For a singleton this is already
the exact centered mean zero.)

If all `k_i` equal one value `k`, then translation by `k` sends each of the
`r` distinct residues `s_i` to the residue `s_(j(i))` in `S`.  Hence it is
an injection from `S` into `S`, and therefore a permutation of `S`.  Thus

```text
s_(j(i))=s_i+k  for all i,       hence S+k=S.           (3.3)
```

Triviality of the stabilizer gives `k=0`, and distinctness of the residues
then gives `j(i)=i` for every `i`.  For the chosen interval this can be
checked at its two boundary points after representing `k` with
`|k|<=L/2`: if `0<|k|<r`, a positive `k` moves `r-1` out and a negative
`k` moves `0` out; if `r<=|k|<=L/2`, the translate of `0` is outside the
interval.  The inequality `L>2r` excludes wraparound from repairing these
failures.  This sole surviving assignment is the original correlation
(1.1).  All other assignments, including all assignments producing repeated
monomials, tend to zero.  Consequently the entire finite polynomial has the
coefficientwise (and locally uniform) limit

```text
P_m(z) -> c product_j z_j.                             (3.4)
```

In particular no further coefficient subsequence or choice outside a
polynomial zero set is needed.  Take `z_j=1/r` for every `j`.  Then the one
fixed centered observable

```text
F=(1/r)sum_j u_j(x_(s_j)),       ||F||_infinity<=1
```

satisfies

```text
integral product_i U_C^(N_i(m))F dnu_0 ->c/r^r!=0.     (3.5)
```

This is an ordinary order-`r` failure for the mixing transformation `C`.
No assertion about a coefficient depending on `m` is used after `z` is
chosen.

## 4. Exact balanced-sign lift

Let `(Omega,beta,B)` be the iid `[0,1]^Z` Bernoulli shift, independent of
`(Y_0,nu_0,C)`, and put

```text
R=C times B.                                           (4.1)
```

It is invertible and mixing.  For completeness, correlations of rectangles
factor into correlations for `C` and for `B`, and finite-union
approximation gives mixing on the product sigma-algebra.  Define

```text
G(x,omega)=+1  if omega_0<=(1+F(x))/2,
             -1  otherwise.                           (4.2)
```

Then `E(G|x)=F(x)` and `E G=0`.  At every finite stage the integers
`N_0(m),...,N_(r-1)(m)` are distinct, so the Bernoulli coordinates used in
the `r` factors are conditionally independent.  Therefore the identity

```text
integral product_i U_R^(N_i(m))G d(nu_0 tensor beta)
 =integral product_i U_C^(N_i(m))F dnu_0              (4.3)
```

holds exactly for every `m`.  Combining (3.5) and (4.3) proves the result.

To spell out the return to the set formulation, put
`D={(x,omega):G(x,omega)=1}`.  Then `nu(D)=1/2` and
`G=2 1_D-1`.  Since `R` mixes through every lower order, expansion gives

```text
nu(intersection_i R^(-N_i(m))D)-2^(-r)
 =2^(-r) integral product_i G o R^(N_i(m)) dnu+o(1).
```

Thus (4.3) is an ordinary measurable-set failure, with no weakening of the
definition.

## 5. Quantifier and convergence audit

1. `r` is chosen as the least failed order, so every level set of size
   below `r` in Section 3 is covered by a proved mixing order; no induction
   beyond the hypothesis is inserted.
2. The residues `s_i` and the root length `L` are fixed before `m` tends to
   infinity.  The offsets `epsilon_i` are fixed, while all original time
   differences escape in absolute value.
3. Negative times cause no problem: (2.3) and the coordinate formula hold
   for every integer power because `C` and `T` are invertible.
4. The track argument isolates the identity among all `r^r` assignments,
   not merely among permutations.  Hence the whole polynomial converges to
   `c product_j z_j`, and the fixed choice `z_j=1/r` gives the observable;
   there is no moving parameter or extra coefficient subsequence.
5. The Bernoulli lift uses independent noise coordinates at the distinct
   physical times and is an equality at each stage, not an averaged or
   asymptotic randomized rounding.
6. Passing from set witnesses to centered bounded real functions and back
   to a sign uses finite expansions and the exact identity (4.3).  It does
   not impose finite entropy, rank, spectrum, or a rate of mixing on `T`.

## 6. Consequence and remaining step

The typed-support objection to homogeneous Laurent arguments is removed at
the cost of replacing `T` by the mixing system `R`.  Since a proof of the
universal conjecture must apply to every mixing transformation, it is enough
to exclude a homogeneous balanced-sign defect of the form (4.3).

This reduction does not itself exclude such a defect.  The exact constraint
case collapses by the Laurent PID argument, and bounded-certificate soft
families collapse by the already audited union-bound argument.  For a
general soft coefficient, the shortest binomial multiplier of the moving
row polynomial can have unbounded weight, while qualitative mixing gives no
uniform control of the corresponding product.  Thus the remaining problem
is the common homogeneous soft-parity compatibility, now without the
additional role-typing gap.
