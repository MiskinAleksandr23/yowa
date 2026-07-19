# R-726: the first interleaved mixed replica histories

## 0. Verdict

Let an old marked row be

```text
p(m)=(0,p_1(m),...,p_s(m)).                           (0.1)
```

One R-510 lift chooses ordinary diagonal indices `a_M,b_M` and has roles

```text
q_(0,i)(M)=p_i(a_M),       q_(1,i)(M)=p_i(b_M),
1<=i<=s.                                                (0.2)
```

At hierarchy depth two, with `N` the inner limit and `M` the outer limit,
the four replica histories have literal times

```text
t_(epsilon,delta;i,j)(M,N)
 =p_i(a_M if epsilon=0 else b_M)
  +p_j(a_N if delta=0 else b_N).                     (0.3)
```

Thus the physical hierarchy contains `00,01,10,11`.  The R-725 grouped
square retains only `00,11`.

There is one exact mixed-history covariance at finite indices:

```text
Theta_01(M,N)=transpose_* Theta_10(N,M).              (0.4)
```

Consequently the licensed `01` limit is the transpose of the
**opposite-order** `10` limit.  It is not identified with the physical
same-order `10` limit.  Such an identification would exchange the moving
`M,N` limits.  Grouping `00,11` would likewise swap `b_M` past the moving
`a_N`, exactly the R-519 chronology gap.

The R-724 calculation extends verbatim to the amplified arity `2s`, but it
controls deleted row/column **cross characters**.  At an anchor with
replica bits `(0,1)`, that character uses histories `00,01,11` and no
`10`; the transposed anchor uses `00,10,11`.  Gram symmetry relates those
two composite coefficients.  It does not isolate the `01` and `10` blocks
or connect their block parity to the grouped `00,11` parity.

This failure is already exact in a strictly positive finite stress.  For a
`4 by 4` grid, label rows and columns by

```text
(0,1),(0,2),(1,1),(1,2),                             (0.5)
```

and let `B_(epsilon,delta)` be the corresponding `2 by 2` history block.
There are full-support laws having simultaneously:

```text
every line pure-top with coefficient beta;
every deleted row/column cross pure-top with beta^2;
the open 3 by 3 corner iid fair;
the R-724 scalar matrix M=beta^2 J;                  (0.6)
```

while

```text
E[chi_(B_00)chi_(B_11)]=a,
E[chi_(B_01)chi_(B_10)]=theta                       (0.7)
```

are independent small parameters.  Hence no finite scalar, positivity, or
R-724 Gram argument supplies the missing grouped/interleaved bridge.

No one-transformation counterexample, moving-limit exchange, or solution
of the multiple-mixing problem is claimed.

---

## 1. Address supports and ordinary limits

Put

```text
P_(0,M)=sum_i u^(p_i(a_M)),
P_(1,M)=sum_i u^(p_i(b_M))                           (1.1)
```

over `F_2[u,u^(-1)]`.  The history-block support polynomial is

```text
A_(epsilon,delta;M,N)=P_(epsilon,M)P_(delta,N).       (1.2)
```

Repeated time sums are reduced mod two.  The ordinary diagonal defining
the depth-two `q` hierarchy can be chosen so all `(2s)^2` sums are distinct;
then (1.2) has exactly `s^2` terms and the four history blocks are disjoint.
Signed and unordered old times cause no change.

For any fixed bounded block test, define

```text
L_(epsilon,delta)^arrow
 =lim_(M->infinity) [lim_(N->infinity)
      coefficient on A_(epsilon,delta;M,N)].         (1.3)
```

The brackets are part of the definition: `N` moves first.  Commutativity
of finite integer sums gives (0.4), and only

```text
L_01^arrow=transpose_* L_10^leftarrow                (1.4)
```

follows, where `leftarrow` denotes the reverse nesting.  No theorem used
in R-510, R-519, R-724, or R-725 identifies `L_10^leftarrow` with
`L_10^arrow`.

The levelwise physical order is

```text
(a_M,b_M), (a_N,b_N),                                (1.5)
```

whereas completing two old grids and then grouping the replicas asks for

```text
(a_M,a_N), (b_M,b_N).                                (1.6)
```

Passing from (1.5) to (1.6) moves `b_M` across `a_N`.  The determining
tests then move, so ordinary weak convergence on fixed tests is
insufficient.

---

## 2. What the R-724 Gram law sees

Let `alpha=(epsilon,i)` and `gamma=(delta,j)` be roles of the amplified
row.  Its depth-two deleted cross at `(alpha,gamma)` has support

```text
{(zeta,k),gamma:(zeta,k)!=alpha}
 union
{alpha,(eta,l):(eta,l)!=gamma}.                      (2.1)
```

If `(epsilon,delta)=(0,1)`, its history counts are

```text
00: s,       01:2(s-1),       11:s,       10:0.      (2.2)
```

The transposed anchor has `00:s,10:2(s-1),11:s,01:0`.
For real payloads R-724 gives a Gram matrix

```text
M_(alpha,gamma)=<H_alpha,H_gamma>,                   (2.3)
```

so these two composite entries are symmetric.  In a common homogeneous
sign typing one may further write `M-beta^2J` as a positive residual Gram
matrix.  Neither statement is a moment formula for the complete block
characters `chi_(B_01)` or `chi_(B_10)`.  Subtracting the shared grouped
pieces inside an expectation is not licensed.

---

## 3. Exact full-support `4 by 4` stress

For a sign grid `x`, let `R_i` and `C_j` be its four row and column
products.  Relative to uniform measure define the standard finite density

```text
F_beta=1
 +sum_(empty!=I proper [4]) beta^|I| product_(i in I)R_i
 +sum_(empty!=J proper [4]) beta^|J| product_(j in J)C_j
 +beta^2 sum_(i,j)R_iC_j.                            (3.1)
```

Let

```text
E=B_00 symmetric-difference B_11,
D=B_01 symmetric-difference B_10,                    (3.2)

F_(beta,a,theta)=F_beta+a chi_E+theta chi_D.         (3.3)
```

The elementary bound

```text
|F_beta-1|
 <=2[(1+|beta|)^4-1-|beta|^4]+16beta^2              (3.4)
```

shows that (3.3) is strictly positive whenever the right side plus
`|a|+|theta|` is below one.

Both `E` and `D` use all four rows and all four columns.  Neither is
contained in a line, a deleted cross, the standard open `3 by 3` corner,
or a proper family of rows or columns.  Fourier marginalization therefore
leaves every datum in (0.6) unchanged.  Orthogonality gives (0.7) exactly.

Put `Z_(epsilon,delta)=chi_(B_(epsilon,delta))` and `b=beta^2`.  Their
exact Gram matrix, in order `00,01,10,11`, is

```text
K=[[1,b,b,a],
   [b,1,theta,b],
   [b,theta,1,b],
   [a,b,b,1]].                                       (3.5)
```

It splits into eigenvalues `1-a`, `1-theta` and the two eigenvalues of

```text
[[1+a,2b],[2b,1+theta]].                             (3.6)
```

The normalized all-ones flat energy is

```text
(1/4) 1^T K 1=1+2b+(a+theta)/2.                     (3.7)
```

At fixed `a,b` the PSD boundary is

```text
theta>=4b^2/(1+a)-1                                 (3.8)
```

when `a>-1`.  Thus the PSD-only minimum of (3.7) is

```text
(1+a)/2+2b+2b^2/(1+a).                              (3.9)
```

The physical chronology may impose further constraints; (3.3) is only a
finite static implication stress.

---

## 4. Scope and reproducibility

The proved boundary is

```text
finite addition -> mixed transpose across opposite limit orders;
R-724 -> same-order composite Gram symmetry;
neither -> grouped 00/11 versus mixed 01/10 block identity.     (4.1)
```

The checker `verify_r726_interleaved_mixed_histories.py` verifies the
history supports and counts, the Fourier-support separations, strict
positivity at exact rational probes, the matrices (3.5)--(3.9), and all
scope markers.  It uses exact integer and rational arithmetic.
