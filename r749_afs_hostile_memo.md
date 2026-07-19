# R-749 AFS hostile memo: what finite labels do and do not license

## Verdict

No literal counterexample to the R-749 averaged finite-window swap (AFS) is
constructed here.  In particular, the actual interleaved coefficient
`E_(d,delta)^int(L_d)` has not been identified with an independent rectangular
average in the model below.

What is proved is the exact mandatory moving-test stress.  Even with

1. one Bernoulli transformation;
2. a binary label of a self-generated flat;
3. a rank-two conditional expectation; and
4. a positive grouped coefficient consisting entirely of off-word
   `u!=w` atom-cross terms,

synchronizing the moving label with its flat retains a constant coefficient,
whereas independently exposing the two indices kills it.  Thus finite
alphabet, finite window, finite rank, self-generation and the grouped atom
formula alone do not prove AFS.  A proof must derive an additional
origin-sensitive swap norm for the actual R-425 histories.

At the first depth-two exchange the two moving indices below should be read
as the local adversarial types `m=b_1` and `n=a_2`.  Since the Bernoulli
shift mixes of all orders, the stress is not a Rokhlin counterexample.

## 1. Typed self-generated off-word stress

Let `T` be the two-sided fair Bernoulli shift and fix an odd integer `N`.
Choose pairwise disjoint translated blocks and write their coordinate signs
as

```text
X_(w,m),                 1<=w<=N,  m in Z.
```

All these signs are literal powers of the same Bernoulli generator.  Put

```text
S_m=sum_w X_(w,m),
v_m=N^(-1/2)S_m,
L_m=sign(v_m),
P_m=E(.|sigma(L_m)).                                  (1.1)
```

The label is binary, is a time-zero quantization of the flat itself, and
`P_m` has rank two.  By permutation symmetry of the `N` word signs,

```text
P_m X_(w,m)=beta_N L_m,
beta_N=E|S_m|/N=c_N/sqrt(N),
c_N=E|S_m|/sqrt(N) ->sqrt(2/pi).                      (1.2)
```

Indeed, if the common coefficient is `beta_N`, then summing
`E[X_(w,m)L_m]` over `w` gives `E[S_m sign(S_m)]=E|S_m|`.
Consequently

```text
T_N:=||P_mv_m||_2^2=c_N^2,

D_N:=N^(-1)sum_w||P_mX_(w,m)||_2^2=c_N^2/N,

E_N^grp:=T_N-D_N=c_N^2(1-1/N).                      (1.3)
```

This is exactly an off-word atom-cross coefficient:

```text
E_N^grp=N^(-1)sum_(u!=w)
              <P_mX_(u,m),P_mX_(w,m)>.              (1.4)
```

It is not a diagonal `u=w` energy disguised as the grouped target.

Now decouple only the label-stage index from the payload-stage index.  Set

```text
e_N(m,n)=||P_mv_n||_2^2
         -N^(-1)sum_w||P_mX_(w,n)||_2^2.             (1.5)
```

For `m=n`, (1.3) gives `e_N(m,m)=E_N^grp`.  For `m!=n`, the blocks are
independent, every payload is centered, and hence

```text
P_mX_(w,n)=0,                e_N(m,n)=0.              (1.6)
```

Therefore

```text
J^(-1)sum_(m<=J)e_N(m,m)=E_N^grp,

J^(-2)sum_(m,n<=J)e_N(m,n)=E_N^grp/J ->0.            (1.7)
```

This matches the two crucial algebraic types omitted by the elementary
rank-one stress: the positive quantity is made of `u!=w` word terms, and
the label is generated from the corresponding flat.  It shows that a local
`b_1 <-> a_2` argument cannot replace synchronized matching by rectangular
exposure merely because the label catalogue is finite.

It is still not a literal refutation of AFS.  Every summand of the R-749
`E_(d,delta)^int` must be evaluated on one common unweighted proper-face row
in the recursively selected R-425 hierarchy; their scalar sum may be
complex.  Nothing here proves that its first swap, or its real part, equals
the rectangular average in (1.7), and the iid block family is not the
completed nonproduct hierarchy.  Thus (1.7) is an implication stress which
the missing origin theorem is allowed to exclude.

## 2. Exact atom-feature cohesion identity

The R-749 atom formula has a useful intrinsic form.  For nonnull atoms
`A_gamma` with probabilities `p_gamma`, put

```text
z_w=(a_(gamma,w)/sqrt(p_gamma))_gamma in C^m,
zbar=N^(-1)sum_w z_w.                                 (2.1)
```

Here `a_(gamma,w)=int_(A_gamma)X_w` (equivalently use conditional means
and replace `p_gamma^(-1)` by `p_gamma`).  If `A:C^N->C^m` is the matrix
with columns `z_w` and `e_N=N^(-1/2)1`, then

```text
T=||Ae_N||_2^2=N||zbar||_2^2,
D=N^(-1)||A||_HS^2,
E_grp=T-D.                                            (2.2)
```

Writing

```text
V=N^(-1)sum_w||z_w-zbar||_2^2,
```

gives the exact off-word cohesion identity

```text
E_grp=(N-1)||zbar||_2^2-V.                           (2.3)
```

This identity should not be misread as saying that the word features are
asymptotically equal.  In the R-749 scale, `T=Theta(1)` and `D=O(1/N)`, so
both `||zbar||^2` and `V` are only `O(1/N)`; after the natural `sqrt(N)`
rescaling the dispersion may remain order one.  Finite-dimensionality of
`C^m` does not control how the corresponding atom functions move in the
source `L2` space during `b_1 <-> a_2`.

## 3. The exact additional swap seminorm

Suppose a common finite-stage polarization provides the grouped matrix
`A^grp:C^N->C^m` on both arms and interleaved matrices
`A^(int,L),A^(int,R)`.  The response-weighted seminorm

```text
sum_(sharp=L,R)[||(A^(int,sharp)-A^grp)e_N||_2
 +N^(-1/2)||A^(int,sharp)-A^grp||_HS]=o(1)          (3.1)
```

is sufficient for AFS at precisely the two quantities used by R-749.  Put

```text
T_int=<A^(int,L)e_N,A^(int,R)e_N>,
D_int=N^(-1)<A^(int,L),A^(int,R)>_HS,
E_int=T_int-D_int.                                  (3.2)
```

Expanding each polarized inner product and applying Cauchy--Schwarz shows
that, under the registered bounded-energy ledgers, (3.1) gives

```text
Re E_int=E_grp+o(1).                                 (3.3)
```

When the two interleaved arm matrices coincide, (3.1) reduces to the
single-matrix seminorm

```text
||(A^int-A^grp)e_N||_2
 +N^(-1/2)||A^int-A^grp||_HS=o(1).                  (3.3a)
```

This is weaker and more accurately typed than demanding convergence of the
entire factor-relative law.  Its first term preserves the total flat
response; its second preserves the averaged word diagonal.  It is also the
exact norm which a finite-window AFS proof still has to derive from the
recursive one-`T` source.  A bound on `rank(A^#)` alone gives neither term
of (3.1), because the underlying atom-feature subspaces may wander.

For comparison, if one packages a stage catalogue as response readers
`y_m`, the elementary variance identity

```text
J^(-1)sum_m||y_m||_2^2
 -||J^(-1)sum_m y_m||_2^2
 =J^(-1)sum_m||y_m-ybar_J||_2^2                    (3.4)
```

shows exactly why diagonal-to-rectangular averaging needs `L2` cohesion.
The block readers in Section 1 are `y_m=P_mv_m=c_NL_m`; they are mutually
orthogonal, so the left side of (3.4) tends to `c_N^2`, despite every reader
having the same two-valued description.

## 4. What one-`T` origin actually supplies

For every already frozen `m=b_1`, ordinary mixing controls a finite
catalogue while `n=a_2` tends to infinity.  In Section 1 this is the exact
triangular identity

```text
e_N(m,n)=0                 for all n!=m.              (4.1)
```

Recursive diagonalization therefore supplies pointwise, earlier-prefix-
fixed convergence.  It does not supply the uniform diagonal/rectangular
control (3.1) when the label itself depends on the future flat.

A genuinely sufficient alternative would be a common norm-precompact
`L2` envelope for the actual marked tests, or uniform conditional maximal
correlation

```text
rho(A_(b_1),A_(a_2) | R_rest)=o(1).                  (4.2)
```

The latter licenses the adjacent conditional-covariance replacement.  It
is not a consequence of a finite entropy budget.  In the same Bernoulli
shift, for remote `n`,

```text
A=x_0,             B=x_n,             R=x_0x_n
```

are binary and satisfy

```text
I(A;B)=0,           I(A;B|R)=log 2.                  (4.3)
```

Thus an already exposed moving parity remainder turns exact pairwise
independence into maximal conditional dependence.  Requiring the
conditional mutual information in (4.3) to be `o(1)` would suffice via
conditional Pinsker, but it is an additional higher-order assertion.

## 5. Scope and handoff

The proved conclusion is only

```text
finite labels/rank + self-generated flat + positive off-word E_grp
  do not, by themselves, license b_1 <-> a_2.         (5.1)
```

The Bernoulli construction is not a graph-origin counterexample to AFS,
because the actual R-749 interleaved functional has not been mapped to
`e_N(m,n)`, even after taking its real part.  AFS remains open.  The exact reopen target is to establish
(3.1), or an equivalent response-weighted compactness/conditional-
information estimate, for the genuine grouped and interleaved atom
catalogues before claiming (6.22) of R-749.

No multiple-mixing theorem and no counterexample is claimed.
