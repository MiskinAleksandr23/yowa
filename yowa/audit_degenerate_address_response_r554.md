# R-554 independent finite positivity audit

## Verdict

For

```text
M=binom(N,k),
C=M^(-1/2)sum_(|S|=k)product_(a<=s,w in S)X_(a,w),
Z_a=M^(-1/2)sum_(|S|=k)product_(w in S)X_(a,w),
D=product_aZ_a,
```

the independent audit obtained the following exact conclusions.

1. Independent role permutations give `PC=M^((1-s)/2)D`.  For every
   bounded nonzero pure tensor this is optimal by the exact
   `L^infinity` norms

   ```text
   ||C||_infinity=sqrt(M)product_a||X_a||_infinity^k,
   ||D||_infinity=M^(s/2)product_a||X_a||_infinity^k.
   ```

   This includes fair signs, hard/noisy XOR, and asymmetric centered
   two-point factors.

2. The R-549 row-sum rotation annihilates `C` for every `k>=2`.  After
   rotation every squarefree subset retains a centered residual coordinate.
   Thus the response deleted by degeneration is exactly the response which
   supported the original `N^(-1/2)` map.

3. For Gaussian inputs and every even `p`,

   ```text
   ||C||_p>=M^(1/p-1/2)||g||_p^(sk).
   ```

   The retained terms repeat one `k`-subset `p` times.  Collision deletion
   moves the high-moment spike from one address to one subset.

4. Gaussian positivity can exceed the bounded selector.  At `N=3,k=2`,

   ```text
   c_*(C,D)=1/sqrt(3)                         if s=2,
   c_*(C,D)=3^((s-1)/2)2^(-s)                if s>=3.
   ```

   In particular `c_*=3/8>1/3` at `s=3`.  A Gaussian orthogonal rotation
   followed by Haar averaging over the quadratic target stabilizer attains
   the coefficient; the polynomial-tail norm ratio proves optimality.
   This is an external Gaussian Markov operation, not a one-`T` graph map.

5. Address-Hoeffding, Wick, and jackknife projections are signed
   orthogonal projections.  They may define observables but cannot be
   treated as positive postprocessings.  For example

   ```text
   (x_1+x_2)^2>=0,
   Pi_{ {1,2} }(x_1+x_2)^2=2x_1x_2,
   ```

   and the projected function takes negative values.

## Exact quadratic checks

For Gaussian coordinates and `M=binom(N,2)`, incidence-graph enumeration
gives

```text
E C^3=6binom(N,3)/M^(3/2),

E C^4=[M9^s+18 3^s binom(N,3)+90binom(N,4)]/M^2,

E Z_a^4=[9M+54binom(N,3)+90binom(N,4)]/M^2.
```

At `N=3`, the quadratic target form has eigenvalues

```text
1/sqrt(3), -1/(2sqrt(3)), -1/(2sqrt(3)).
```

Its stabilizer average projects the traceless second chaos onto the target
line.  If the distinguished eigenline is rotated to `u`, the coefficient
of `X_iX_j` becomes `sqrt(3)u_i u_j`.  Hölder reduces the exact optimum to

```text
max_(y_i>=0,sum y_i=1)sum_(i<j)(y_i y_j)^(s/2),
```

whose value is `1/3` for `s=2` and `2^(-s)` for `s>=3`.  This proves the
displayed scalar formula.

## Exact response leakage

For `B=N^(-1/2)sum_wr_w`,

```text
B^2-1=N^(-1)sum_w(r_w^2-1)+(2/N)sum_(i<j)r_ir_j.
```

Under the R-549 map, with `D_1` the retained complete product coordinate,

```text
P[N^(-1)sum_w(r_w^2-1)]=N^(-1)(D_1^2-1),
P[(2/N)sum_(i<j)r_ir_j]=0.
```

Thus the full degree-two response lies in the deleted one-address sector.
At degree four,

```text
P H_4(B)=N^(-2)H_4(D_1)+(3^s-3)(N-1)/N^2.
```

The scalar is the fourth-cumulant mismatch between a product of `s`
Gaussians and a Gaussian.  Hermite subtraction therefore does not commute
with the response map.

## Audit conclusion

The bounded theorem, the annihilation identity, the finite Gaussian
exception, and the repeated-subset lower bound agree with the main R-554
report.  The main report additionally treats the growing-order regime and
proves the exact no-crossing inequality there.  No positive
origin-sensitive order descent is obtained.
