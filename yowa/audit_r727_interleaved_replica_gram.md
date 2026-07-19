# Hostile audit of frozen R-727: interleaved replica-bit Gram optimization

## 0. Audit verdict

**ACCEPT, with one harmless reading qualification.**  The frozen R-727
report proves exactly the two finite statements it advertises:

```text
Tier 0: fixed PSD constant-history block + otherwise free global Gram PSD
        -> exact minimum flat energy 0 for every d >= 2;

Tier 1: zero-mean unit history vectors + a conditional residual-PSD law
        on every cube edge
        -> raw directed-edge average <= 1-2/d
        -> kappa <= 1-1/d,
```

and the Walsh construction attains both Tier-1 bounds simultaneously.
The proof does not promote the conditional edge law to a theorem about one
transformation.

The short table label `max edge inner` must be read in the sense defined in
(2.3), namely the **maximum directed-edge average**.  It is not a bound on
the largest individual edge inner product.  The theorem statement,
derivation, and checker all use the correct averaged quantity, so this is a
wording qualification rather than a mathematical defect.

The audited frozen inputs are

```text
e39019dc8425257358fc28e6e2f630bab22f00d78db4f6427fa43a86582da91a  interleaved_replica_gram_r727.md
bdfda74620cf2e49a2141a03df1c95ff066acca5599fb78699ee1781b7d3e71e  verify_r727_interleaved_replica_gram.py
fc01da494c6d674af90c802637991aee0df72029c7b4f752e586235bf70d4ce4  interleaved_replica_gram_r727.sha256
```

No frozen R-727 file was modified.

---

## 1. Tier-0 completion survives the boundary attacks

Let the prescribed block be

```text
K = [[a,c],[c,b]] >= 0,
N = 2^d,                  m = N-2.
```

Choose a Hilbert realization `K=Gram(u,v)` and assign

```text
x_(0^d)=u,                x_(1^d)=v,
x_h=-(u+v)/m              on every other history.       (1.1)
```

Then the full matrix is literally `B K B^T`; hence it is PSD even when
`K` is singular, has negative off-diagonal `c`, or has rank zero.  Moreover,

```text
sum_h x_h = u+v-m(u+v)/m = 0,                          (1.2)
```

so its normalized flat energy is zero.  Conversely every PSD Gram has
nonnegative quadratic form on the flat vector.  These two observations give
the exact minimum; no compactness, inverse of `K`, or unstated strict
positivity is being used.

The diagonal restriction is also exact.  If `a,b<=1`, PSD gives
`|c|<=sqrt(ab)` and therefore

```text
||u+v||^2=a+b+2c
            <=(sqrt(a)+sqrt(b))^2<=4.
```

For `d>=2`, `m>=2`, so every new diagonal is at most `4/m^2<=1`.
The hostile boundary probes include

```text
K=J_2:                  mixed vectors equal -u at d=2;
K=[[1,-1],[-1,1]]:     u+v=0 and all mixed vectors vanish;
K=diag(0,1):           a zero prescribed endpoint;
K=0:                   the entirely degenerate Gram.
```

All pass.  At `d=1`, `m=0`, there is no completion freedom and the energy
is `(a+b+2c)/2`, exactly as R-727 separately states.

---

## 2. Tier-1 normalization and sharp spectrum

Write `h^(q)=h+e_q` for the bit flip and let `E` be uniform expectation on
the `2^d` vertices.  With the R-727 directed convention there are `d 2^d`
terms; every geometric edge occurs twice.  For the vector-valued Walsh
expansion

```text
x_h = sum_(S subset [d]) xhat_S chi_S(h),
```

zero mean says `xhat_empty=0`, and Parseval gives

```text
sum_q E ||x_h-x_(h^(q))||^2
 =4 sum_(S nonempty) |S| ||xhat_S||^2
 >=4 sum_(S nonempty) ||xhat_S||^2
 =4 E||x_h||^2.                                         (2.1)
```

Thus the cube spectral gap in the report is `4` under its difference-form
normalization.  When every vector is unit and

```text
r_bar=(1/d) sum_q E <x_h,x_(h^(q))>,
```

the left side of (2.1) is exactly `2d(1-r_bar)`.  Hence

```text
r_bar <= 1-2/d.                                         (2.2)
```

Using undirected edges would divide both the energy sum and the edge count
by two and produce the same average and the same bound.  There is no hidden
factor-of-two error.

For one edge with inner product `r`, the conditional block is

```text
[[1,r],[r,1]] - kappa J_2.
```

Its anti-flat and flat eigenvalues are respectively

```text
1-r,                    1+r-2 kappa.                   (2.3)
```

Consequently edge PSD implies `r>=2 kappa-1`; averaging and using (2.2)
gives `kappa<=1-1/d`.  The agreement score `(1+r)/2` therefore has the
same numerical threshold `1-1/d`, while the raw inner product has threshold
`1-2/d`.  R-727 keeps these conventions separate.

For

```text
x_h=d^(-1/2)((-1)^h_1,...,(-1)^h_d),
```

the mean is zero, each norm is one, and every edge has
`r=1-2/d`.  At `kappa=1-1/d`, (2.3) becomes

```text
2/d,                    0,
```

so both bounds are attained at every depth.  This also confirms the
depth-two through depth-six table.

---

## 3. Provenance firewall

The firewall is sound and necessary.

* R-724 supplies nine mixed-anchor cross Gram forms in one fixed
  inner-then-outer sum-grid chronology.  It does not supply a residual-PSD
  block for every one of the `d 2^(d-1)` coordinate edges of an arbitrary
  depth-`d` replica cube.
* R-726 explicitly leaves the same-order `01`/`10` identification open:
  finite transpose swaps the nesting order, and grouping would move one
  diagonal index past another moving limit.  Therefore R-724 cannot be
  iterated levelwise to justify R-727 (0.4) without a new interleaved limit
  theorem.
* The Tier-0 completion and Walsh embedding are finite Hilbert-space Gram
  models.  Gram feasibility is a necessary static constraint, not a
  realization by powers of one transformation or even by one stationary
  sign process.

R-727 labels Tier 1 conditional before using it, repeats the warning after
the finite calculation, and ends with physical provenance open.  It makes
no claim of a one-`T` counterexample, a moving-limit exchange, failure of
B0, or a solution of the multiple-mixing problem.

---

## 4. Reproducibility disposition

The upstream checker and manifest both pass unchanged.  The independent
checker `verify_audit_r727_interleaved_replica_gram.py` additionally:

1. pins all three frozen SHA-256 values;
2. reconstructs Tier 0 through the exact coefficient factorization
   `G=B K B^T`, including singular and negative-`c` probes;
3. audits the directed-edge count and the Walsh eigenvalues `4|S|` on the
   Boolean cube;
4. checks the two residual-block eigenvalues, the raw/agreement conversion,
   and the exact table for depths two through six; and
5. requires the conditional and physical-scope markers in the frozen text.

Final disposition: **R-727 accepted as an exact finite optimization with a
correct physical provenance firewall.**
