# R-560: catalytic posterior rematching and the leave-one-layer identity

## 0. Verdict

Persistent replica layers can identify a planted matching, but they cannot
be used as a state-preserving catalyst which splits the matching in one
held-out layer.  Two exact facts locate the obstruction.

1. For every auxiliary register, every positive unital scalar alignment of
   the held-out coherent statistic with the fully rematched statistic still
   has the sharp selector ceiling `N^((1-s)/2)`.  This is an `L_infinity`
   statement and is unaffected by posterior recovery.
2. In the hard-XOR replicated experiment, the leave-one-layer-out Gibbs
   projection satisfies the exact identity

   ```text
   E[D_0 | A]=N^((1-s)/2) E[B_(H,0) | A]                 (0.1)
   ```

   for every number of auxiliary layers.  When the auxiliaries recover the
   matching and its edge signs, both sides become large, but their ratio is
   still the selector factor.  Resampling the matching conditional on the
   full data instead leaves `D_0` fixed and returns a posterior-weighted
   coherent statistic, not `D_0`.

Thus a catalyst preserves or recovers coherence; it does not turn one
coherent address into independent role addresses.  The theorem below even
grants an arbitrary external auxiliary probability space and arbitrary
state-preserving Markov kernels, so the negative conclusion is independent
of the additional one-`T` provenance issue.

## 1. Hypermatching statistics with an arbitrary catalyst

Fix `s>=2` roles and `N>=2` addresses.  Gauge an `s`-partite perfect
matching by

```text
H=(id,pi_2,...,pi_s),
e_b=(b,pi_2(b),...,pi_s(b)),              1<=b<=N.    (1.1)
```

On a held-out role array `z=(z_(i,a))`, let `f_i` be real scores with
essential range containing both endpoints `-1,1`.  Put

```text
F_e(z)=product_(i=1)^s f_i(z_(i,e_i)),

B_H(z)=N^(-1/2)sum_(e in H)F_e(z),

D(z)=product_(i=1)^s [N^(-1/2)sum_(a=1)^N f_i(z_(i,a))]
    =N^(-s/2)sum_(e in [N]^s)F_e(z).                 (1.2)
```

Let `(Omega,P)` be any probability space carrying `H,z` and an arbitrary
auxiliary register `A`.  No conditional independence is assumed in the
next theorem.

### Theorem 1.1 (catalyst-independent scalar ceiling)

Let `K:L_infinity(Omega)->L_infinity(Omega)` be positive and unital.  If

```text
K B_H=cD                                                   (1.3)
```

almost surely and the all-positive and all-negative endpoint
configurations lie in the essential support needed to attain the norms in
(1.2), then

```text
|c|<=N^((1-s)/2).                                          (1.4)
```

More generally, without the endpoint-support wording one has the exact
norm bound

```text
|c|<=||B_H||_infinity/||D||_infinity.                      (1.5)
```

The same conclusion holds when `K` is a state-preserving Markov operator,
when it acts jointly on arbitrarily many replica layers, and when the
auxiliary register determines `H` with probability one.

#### Proof

Positivity and unitality imply the order inequality
`-|g|_infinity 1<=Kg<=|g|_infinity 1`; hence `K` is an
`L_infinity` contraction.  Equation (1.3) gives (1.5).  Under the endpoint
hypothesis,

```text
||B_H||_infinity=sqrt(N),
||D||_infinity=N^(s/2),                                (1.6)
```

which gives (1.4).  The proof never refers to the auxiliary coordinates.
QED.

For an approximate equality
`||KB_H-cD||_infinity<=epsilon`, the same proof gives

```text
|c|<=N^((1-s)/2)+epsilon N^(-s/2).                    (1.7)
```

Thus a small uniform error cannot hide an amplified scalar.

## 2. Exact hard-XOR replicated law

Let `H` be uniform on the matching space and let `X_1,...,X_N` be iid fair
signs.  For replica layers `k=0,...,K`, conditionally on `(H,X)`, choose the
role arrays independently over `(b,k)` subject to

```text
product_(i=1)^s Z_(i,e_(b,i),k)=X_b.                    (2.1)
```

Equivalently, choose `s-1` signs freely on every matching edge and set the
last one by (2.1).  Layer zero is the held-out layer and

```text
A=sigma(Z_(i,a,k):k>=1)                                (2.2)
```

is the replica catalyst.  Define `B_(H,0)` and `D_0` by (1.2) with
`f_i(z)=z`.

### Proposition 2.1 (leave-one-layer Gibbs identity)

For every `K>=0`,

```text
E[D_0|A]=beta E[B_(H,0)|A],
beta=N^((1-s)/2).                                      (2.3)
```

The stronger identity already holds conditional on `(H,X)`:

```text
E[B_(H,0)|H,X]=N^(-1/2)sum_b X_b,
E[D_0|H,X]=N^(-s/2)sum_b X_b.                         (2.4)
```

#### Proof

The first formula in (2.4) is (2.1).  Expand `D_0` over all `N^s`
role-address tuples.  A selected tuple which is not an edge of `H` meets
at least two matching blocks and takes a nonempty proper subset of the
signs in each block it meets.  In each such block at least one freely
chosen fair sign occurs to the first power, so its conditional expectation
is zero.  A matching edge has conditional product `X_b`.  Exactly the `N`
matching edges remain, proving the second formula.  Their ratio is `beta`.
Taking conditional expectation first over `(H,X)` given `A` proves (2.3).
QED.

The reversible block-Gibbs update which resamples `(H,X,Z_0)` conditional
on `A` has Markov operator `P_A=E[.|A]`.  Proposition 2.1 says

```text
P_A D_0=beta P_A B_(H,0).                             (2.5)
```

If many replicas identify `(H,X)`, then
`P_A B_(H,0)` approaches `N^(-1/2)sum_bX_b`; simultaneously
`P_A D_0` approaches its `beta` multiple.  Calling (2.5) an inverse
coefficient `beta^(-1)` would merely replace the desired target `D_0` by
the already attenuated conditional target `P_A D_0`.

## 3. Posterior matching updates and group averaging

At `K=0`, the held-out array is product and independent of the uniform
matching.  A direct incidence count gives

```text
E_H[B_H(z)]=beta D(z).                                 (3.1)
```

Indeed a fixed `s`-tuple belongs to a uniform matching with probability
`N^(1-s)`.  Formula (3.1) is exactly the independent-permutation selector,
not an approximation.

With auxiliaries, a Gibbs update `H->H'|Z,A` while keeping the data fixed
maps `B_H` to the posterior average

```text
sum_G P(H'=G|Z,A)B_G(Z).                              (3.2)
```

When the posterior is flat, (3.2) is `beta D`; when the replicas recover
the matching, it is close to `B_H`.  In the latter regime it has retained
the planted coherence and is not the invariant statistic `D`.  Any
simultaneous relabelling of the data and `H` is a genuine symmetry, but it
again carries the matching with the data.  Relabelling a held-out role
while leaving the persistent matching of the auxiliary layers fixed does
not preserve (2.1).

On the enlarged hard-XOR latent space this last point is also a support
statement: the stationary law is supported on one common matching used by
all layers.  Every state-preserving kernel keeps that support conull.  It
cannot output a state in which the held-out and auxiliary matching
registers differ.  Noisy full-support variants remove this literal support
argument, but not Theorem 1.1.

## 4. Provenance and scope

For each fixed finite number of layers, the conditional stars used to
motivate the experiment can be formed by successive frozen-row limits of
one transformation.  Hidden matching labels, posterior Gibbs kernels, and
role permutations are external finite Markov operations unless separately
realized as graph joinings.  Theorems 1.1 and 2.1 grant those operations
anyway and still obtain the selector ceiling, so provenance cannot improve
this particular mechanism.

The result is scalar.  It does not decide whether a row/column or
operator-space instrument can retain the total squared energy of all
matching coefficients; that is the separate R-557 question.  It also does
not infer any multiple-mixing conclusion.

**Status.** Completed as an exact no-catalysis theorem for scalar posterior
rematching.  The strongest surviving identities are (1.4) and (2.3).
