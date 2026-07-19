# R-060: sign sunflowers and the Gram-capacity bound

This note records a small origin-sensitive criterion which is useful for
auditing amplification proposals.  It is not a construction of the required
sunflowers.

## 1. Exact bound

Let `(X,mu)` be a probability space.  For each outer index `m`, let

```text
C_m, Z_(1,m),...,Z_(M,m) in L^2(mu),
||C_m||_2<=1,  ||Z_(j,m)||_2<=1.
```

Assume, after multiplying the `Z_(j,m)` by fixed phases if necessary, that

```text
liminf_m Re <C_m,Z_(j,m)> >= c>0                 (1.1)
```

for every `j`, and that

```text
limsup_m Re <Z_(j,m),Z_(k,m)> <= epsilon          (1.2)
```

for `j!=k`.  Then

```text
c^2 <= 1/M+(1-1/M)epsilon.                        (1.3)
```

Indeed,

```text
M c <= liminf Re <C_m,sum_j Z_(j,m)>
      <= limsup ||sum_j Z_(j,m)||_2,
```

whereas (1.2) gives

```text
limsup ||sum_j Z_(j,m)||_2^2
 <= M+M(M-1)epsilon.
```

Squaring proves (1.3).  In particular, if the off-diagonal inner products
tend to zero, then `M<=c^(-2)`.

## 2. Mixing sunflower criterion

Let `T` be mixing and let `z_1,...,z_M` be fixed centered observables of norm
at most one.  Suppose `a_(j,m)` satisfy

```text
|a_(j,m)-a_(k,m)| -> infinity                    (2.1)
```

for every `j!=k`.  Put `Z_(j,m)=U^(a_(j,m))z_j`.  Twofold mixing gives
(1.2) with `epsilon=0`.  Therefore there cannot be common-core observables
`C_m` of norm at most one for arbitrarily large fixed `M` such that all
correlations in (1.1) retain one uniform `c>0`.

For sign rows the hypothesis has the literal sunflower form

```text
Y_(j,m)=C_m Z_(j,m),
E Y_(j,m)>=c,
```

because the common sign core cancels from
`Y_(j,m)Y_(k,m)=Z_(j,m)Z_(k,m)`.

The quantifiers are important: first choose an arbitrary finite `M`, then
let `m` tend to infinity, and only afterward let `M` grow.  No uniform mixing
rate is used.

## 3. Exact frontier

The original separated `r`-sets can be thinned to a Delta-system with the
anchor as a one-vertex core.  Its petals have `r-1` sites, so their pair
products have `2r-2` moving factors and twofold/lower-order mixing does not
give (1.2).  The useful criterion requires either a core of at least
`(r+1)/2` vertices (so the symmetric-difference petals have order below
`r`) or a different construction making each petal one translate of a fixed
observable.

The cyclic-root homogenization of R-056 produces one fixed homogeneous
observable without loss of the target coefficient.  It does not by itself
produce arbitrarily many rows with one common core and pairwise-null
single-observable petals.  Linear or threshold multiplexing of `M`
orthogonal petals must obey (1.3), so its coefficient necessarily dilutes at
least on the `M^(-1/2)` scale.  Thus the Gram lemma is a sharp test for a new
sunflower construction, not a completion of the minimal-order induction.

Concrete stress tests are the Hilbert vectors
`C=M^(-1/2)sum_j e_j`, `Z_j=e_j`, which attain (1.3), and the noisy XOR/MDS
arrays, whose apparent common syndrome is carried by multi-site petals and
therefore does not satisfy the single-translate premise.
