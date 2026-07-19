# R-727: interleaved replica-bit Gram optimization

## 0. Verdict

Let

```text
H_d={0,1}^d,                 N=2^d,
c_0=0^d,                     c_1=1^d.                 (0.1)
```

There are two different finite Gram questions.  The first is licensed by
the information presently available; the second is a deliberately stronger
conditional test.

### Tier 0: the licensed finite Gram data have zero flat angle

Suppose the two grouped constant histories have the arbitrary fixed Gram
block

```text
K=[[a,c],[c,b]]>=0.                                  (0.2)
```

For every `d>=2`, among all positive semidefinite Gram matrices on `H_d`
whose `c_0,c_1` principal block is `K`, the minimum energy of the normalized
flat history vector is exactly zero:

```text
min_G <N^(-1/2)1,G N^(-1/2)1>=0.                    (0.3)
```

This remains true if `a,b<=1` and every history vector is required to have
norm at most one.  Thus positivity, the two grouped norms, and their mutual
inner product give no lower angle with the complete interleaved flat vector.

### Tier 1: exact conditional hypercube threshold

Now add a stronger local hypothesis which is **not** claimed to have
one-`T` provenance.  Let unit vectors `(x_h)_(h in H_d)` have zero flat mean,
and suppose every coordinate edge `{h,h+e_q}` obeys the R-724-shaped block
condition

```text
Gram(x_h,x_(h+e_q))-kappa J_2>=0.                    (0.4)
```

Then necessarily

```text
average edge inner product <=1-2/d,
kappa<=1-1/d.                                        (0.5)
```

Both constants are sharp simultaneously.  The balanced Walsh embedding

```text
x_h=d^(-1/2)((-1)^(h_1),...,(-1)^(h_d))             (0.6)
```

has zero flat mean, unit norms, inner product `1-2/d` on every edge, and
satisfies (0.4) for every `0<=kappa<=1-1/d`.

The factor of two in (0.5) is only normalization.  If

```text
agreement score=(1+edge inner product)/2,            (0.7)
```

then its sharp upper bound is `1-1/d`.  The raw edge inner-product bound is
`1-2/d`.

For depths two through six:

```text
d                  2       3       4       5       6
min Tier-0 flat    0       0       0       0       0
max edge inner     0      1/3     1/2     3/5     2/3
max agreement      1/2    2/3     3/4     4/5     5/6.             (0.8)
```

Tier 1 is a sharp finite PSD stress, not a physical upgrade.  R-724
controls mixed-anchor Gram forms in one licensed ordered sum grid.  It does
not by itself identify every replica-history coordinate edge in (0.4), nor
does it coherently couple those edges across depths.  Neither tier constructs
a stationary process, powers of one transformation, a multiple-mixing
counterexample, or a proof that B0 fails.

---

## 1. Exact Tier-0 completion

Realize (0.2) by two vectors `u,v`:

```text
||u||^2=a,             ||v||^2=b,             <u,v>=c.             (1.1)
```

Put

```text
m=N-2,
w=-(u+v)/m,                                             (1.2)
x_(c_0)=u,              x_(c_1)=v,
x_h=w                    for h notin {c_0,c_1}.          (1.3)
```

The resulting Gram matrix is positive semidefinite by construction.  Its
entries are completely explicit.  With

```text
s=a+b+2c=||u+v||^2>=0,                                  (1.4)
```

they are

```text
G_(c_0,c_0)=a,                 G_(c_1,c_1)=b,
G_(c_0,c_1)=c,
G_(c_0,h)=-(a+c)/m             for mixed h,
G_(c_1,h)=-(b+c)/m             for mixed h,
G_(h,k)=s/m^2                  for mixed h,k.            (1.5)
```

Most importantly,

```text
sum_(h in H_d)x_h=u+v+mw=0.                              (1.6)
```

Hence (0.3) is zero.  Positive semidefiniteness gives the matching lower
bound, so the optimum is exact.

If `0<=a,b<=1`, Cauchy--Schwarz gives

```text
s<= (sqrt(a)+sqrt(b))^2<=4.                              (1.7)
```

For `d>=2`, `m>=2`, so every mixed diagonal `s/m^2` is at most one.  The
two prescribed vectors already have norm at most one.  Thus the zero-flat
completion does not use unbounded response vectors.

Depth one is the exact exception.  There are no mixed histories, so the
only admissible matrix is `K` and its normalized flat energy is

```text
(a+b+2c)/2=s/2.                                         (1.8)
```

The new freedom starts precisely at depth two, when the missing physical
histories `01,10` first appear.

---

## 2. The all-depth Tier-1 inequality

Let the uniform expectation over `H_d` be `E`, and assume

```text
E x_h=0,                     E||x_h||^2=1.             (2.1)
```

The vector-valued Poincare inequality on the Boolean cube is

```text
sum_(q=1)^d E||x_h-x_(h+e_q)||^2>=4 E||x_h||^2=4.      (2.2)
```

Define the directed-edge average

```text
r_bar=(1/d)sum_q E<x_h,x_(h+e_q)>.                    (2.3)
```

Expanding (2.2) gives

```text
2d(1-r_bar)>=4,
r_bar<=1-2/d.                                         (2.4)
```

For unit endpoints, testing (0.4) on `(1,1)` gives on every edge

```text
2+2<x_h,x_(h+e_q)>-4kappa>=0,
<x_h,x_(h+e_q)> >=2kappa-1.                           (2.5)
```

Average (2.5) and combine with (2.4):

```text
2kappa-1<=1-2/d,
kappa<=1-1/d.                                         (2.6)
```

For (0.6), every coordinate Walsh sign is balanced, so the vector sum is
zero.  Flipping one history bit changes exactly one of the `d` coordinates,
and therefore every edge inner product equals `1-2/d`.  Its edge block is

```text
[[1,1-2/d],[1-2/d,1]].                                (2.7)
```

After subtracting `kappa J_2`, the two eigenvalues are

```text
2/d,                    2(1-1/d-kappa).              (2.8)
```

This proves sharpness of both inequalities in (0.5) at every depth.

---

## 3. Provenance firewall

Tier 0 uses exactly one global PSD Gram and the frozen `2 by 2` grouped
constant-history block.  A `2 by 2` principal PSD condition adds nothing:
it is automatic from global PSD.  Any positive lower bound for the flat
direction must therefore import new relations involving the mixed histories.

Tier 1 asks what would happen if every Hamming edge were granted the same
R-724-shaped residual-PSD inequality.  Even that conditional strengthening
permits a zero flat vector up to the sharp baseline `1-1/d`.  But the
conditional calculation cannot be read backwards as provenance for (0.4).
The R-724 theorem concerns nine line-cross Gram forms produced together by
one inner-then-outer chronology.  Replica histories use levelwise
interleaved moving limits.  Identifying their coordinate fibers with R-724
stars, uniformly over the other `d-1` history bits, would be a new
grouped/interleaved limit theorem.

The balanced Walsh matrix and the Tier-0 completion are finite Hilbert-space
models.  They need not be finite marginals of one stationary sign process,
one bad off-diagonal joining, or one all-depth physical hierarchy.  Their
role is only to prove that the stated finite PSD information has zero angle
with the flat complete-interleaved direction.

Status: exact finite optimization complete; physical interleaved provenance
remains open.
