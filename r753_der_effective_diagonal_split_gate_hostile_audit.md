# Hostile audit of R-753 DER/effective-diagonal split gate

## Verdict

**ACCEPT, with one nomenclature clarification.**  The factor-free grouping,
all `sqrt(M)` partition exponents, the conditional R-733 closure, and the
lifted R-752 edge stress are correct.  The checker passes and its exact
finite enumerations agree with the report.

The clarification is only that R-751 names `(DER)` as positivity of the
already deleted endpoint scalar `I_d=T_d-D_d`.  In that notation `(DER)`
alone gives the common-edge coefficient.  If `DER` is instead used for the
flat term `T_d>=tau`, then the extra hypothesis `D_d=o(1)` in this memo is
needed.  Equations (1.1)-(1.4) themselves are unambiguous and correct.

No edit to the frozen source artifacts is requested.

---

## 1. Factor-free common-edge grouping

For `e_N=N^(-1/2)1`,

```text
T_N-D_N=N^(-1)sum_(u!=v)Re B(u,v).
```

With

```text
gamma_{u,v}=1/2 Re(B(u,v)+B(v,u)),
M=binom(N,2),
Q_all=M^(-1/2)sum_(u<v)gamma_{u,v},
```

one has exactly

```text
T_N-D_N=(2sqrt(M)/N)Q_all,
2sqrt(M)/N=sqrt(2(N-1)/N).                          (A.1)
```

Thus `T_N>=tau` and `D_N=o(1)` imply
`Q_all>=tau/c_N-o(1)` and `liminf Q_all>=tau/sqrt(2)`.
No feature factorization, Hilbert--Schmidt representation, or independent
left/right word index is used.  Symmetrization loses no real off-diagonal
mass.

If one starts with R-751 `(DER)`, namely
`Re I_d=Re(T_d-D_d)>=c_0`, then (A.1) directly gives
`Q_all>=c_0/c_N`; the diagonal hypothesis has already been absorbed into
the definition of `I_d`.

---

## 2. Partition normalization

For a partition with `k` blocks,

```text
Q(pi)=M^((R-k)/2)S(pi).
```

At step `j`, `pi_j` has `j+1` blocks.  Therefore

```text
Q_(j+1)-Q_j
 =M^((R-j-2)/2)[S_(j+1)-sqrt(M)S_j].               (A.2)
```

All exponents in the memo follow:

- one normalized split requires the raw new sum to equal `sqrt(M)` times
  the old sum at error `o(M^(-(R-j-2)/2))`;
- equality of raw sums gives `Q_(j+1)=M^(-1/2)Q_j`;
- all-common to pair uses `t-1` splits and raw amplification
  `M^((t-1)/2)`;
- pair to discrete uses `t` splits and amplification `M^(t/2)`;
- all-common to discrete uses `R-1=2t-1` splits and amplification
  `M^((R-1)/2)`.

The rank-one cumulative-vector stress has overlap `M^(-j/2)` after `j`
splits and conditional-expectation energy `M^(-j)`, so an `M^(-1)` loss at
one split is genuinely compatible with positivity and CE structure.

The conditional closure is also correct: since `R=2t` is fixed,
`sum_j|Q_(j+1)-Q_j|=o(1)` transports a positive real part to the discrete
node.  Under the separately assumed common R-733 bounded
cell-projective compiler, collision removal plus the complete-injective
endpoint theorem makes that discrete coefficient `o(1)`.  The statement is
conditional and does not claim that the rematching estimate is registered.

---

## 3. Lifted R-752 edge stress

At one time let `xi_(j,w)` be independent fair signs,

```text
F_w=product_(j=1)^t xi_(j,w),
S=sum_w F_w,
G=sigma(S_n:n in Z).
```

For a tuple of role edges, conditioning first on the full column products
`(F_w)` leaves, in each word column, zero expectation for every proper
nonempty subset of role signs.  Hence the product `H_(a_1,...,a_t)` survives
if and only if every role uses the same edge `a={u,v}`.  In that case it is
`F_uF_v`, and exchangeability gives

```text
E(F_uF_v|S)=(S^2-N)/(N(N-1))=:A_N(S).              (A.3)
```

The Walsh characters `(F_uF_v)_(u<v)` are orthonormal, so

```text
||A_N(S)||_2^2=1/M.                                 (A.4)
```

It follows exactly that

```text
||R_G x_all||_2^2=1,
M^(-1)sum_a||R_GH_(a,...,a)||_2^2=1/M,
||R_Gx_pair||_2^2=M^(1-t),
R_Gx_CI=0.                                          (A.5)
```

The factor is invariant because the full orbit `(S_n)` is used.  The
R-752 one-time-pad proof applies unchanged to its factor-relative square:
every proper subset of the `2t` roles leaves at least one replica
incomplete, and a missing role makes that replica's entire factor process
independent of the observed roles.  Thus all proper physical-role faces are
product.

---

## 4. Graph and origin scope

The stress has the exact static response, diagonal, positivity,
conditional-expectation, invariance, and proper-face properties asserted.
It does **not** have the graph origin needed by the theorem:

- its marginal is Bernoulli and hence mixing of all finite orders, so every
  pairwise-separated graph row converges to product;
- its nonproduct factor-relative square therefore cannot be such a graph
  cluster;
- its word tracks are independent alphabet tracks, not powers of one fixed
  payload and not yet the persistent embeddings with the registered
  one-`T` multiplication/address history.

Accordingly the stress closes only the soft implication

```text
DER/D + positivity + CE + invariance + proper faces -> G_split
```

without a graph tag.  The genuine origin-sensitive normalized rematching
law remains `G_split OPEN`, exactly as stated.  There is no multiple-mixing
claim or counterexample.

---

## 5. Checker

`verify_r753_der_effective_diagonal_split_gate.py` runs successfully and
checks:

1. exact unordered-edge grouping for rational nonsymmetric kernels;
2. every squared `sqrt(M)` normalization exponent;
3. cumulative rank-one partition losses;
4. `||A_N||_2^2=1/M` by enumeration;
5. the role-edge incidence firewall and CI exclusion; and
6. direct conditional means on a finite three-role/three-word model.

Its scope guards correctly leave graph provenance and `G_split` unproved.
