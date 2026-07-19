# R-048 — vector and threshold parallel amplification

## Purpose

This note tests whether the binary affine-Plotkin obstruction in R-044 can be
evaded by taking a fixed finite Cartesian power of the system.  If a scalar
parity check has bias `c>0`, its error probability is

```text
p=(1-c)/2<1/2.
```

Across `d` independent copies the whole error vector is zero with probability
`(1-p)^d`.  Identifying `F_2^d` with `F_q`, `q=2^d`, at first appears to make
the `q`-ary Plotkin ceiling `1-1/q` available.  It does not: the allowed local
checks retain binary coordinate lines, and a logical failure supported in one
copy sees exactly the old binary distance.

There is nevertheless an exact threshold-repetition lemma.  It shows both
what independent products buy and the precise deterministic inequality they
cannot improve.

## 1. Threshold repetition lemma

Let `d,M` be positive integers.  On the `a`-th probability-space factor let

```text
E_(a,e) in {0,1},       1<=e<=M,
L_a in {0,1},
```

be error and logical-failure indicators.  Assume different values of `a`
live on independent factors, `P(E_(a,e)=1)<=p`, and pointwise

```text
L_a=1  =>  sum_e E_(a,e) >= delta M.                 (1.1)
```

For integers `h,k` define

```text
L^(h)=1_{sum_a L_a >= h},
G_e^(k)=1_{sum_a E_(a,e) >= k},
Q=sum_e G_e^(k).
```

### Lemma 1.1

If `h delta M > (k-1)M`, then pointwise on `{L^(h)=1}`,

```text
Q/M >= [h delta-(k-1)]/[d-k+1] =: Delta_(h,k).       (1.2)
```

Moreover

```text
E(Q/M) <= P(Bin(d,p)>=k),                             (1.3)
P(L^(h)=1) <= P(Bin(d,p)>=k)/Delta_(h,k).             (1.4)
```

#### Proof

On logical failure, (1.1), summed over at least `h` bad columns, gives at
least `h delta M` scalar errors.  The `M-Q` rows below threshold contain at
most `k-1` errors each, and the other rows at most `d`, so

```text
h delta M <= (M-Q)(k-1)+Qd.
```

Rearrangement is (1.2).  For fixed `e`, independence between product factors
and monotonicity in the Bernoulli parameters give
`P(G_e^(k)=1)<=P(Bin(d,p)>=k)`.  Average over `e`, and apply the pointwise
bound, to obtain (1.3)--(1.4). `square`

For `h/d -> alpha` and `k/d -> tau`, the resulting group soundness tends to

```text
(alpha delta-tau)/(1-tau),                            (1.5)
```

which is positive only when `tau<alpha delta`.  A Chernoff gain requires at
least `tau>p`.  For majority logical failure (`alpha=1/2`) this requires

```text
delta > 2p = 1-c,                                     (1.6)
```

exactly the first-moment threshold already encountered in R-039.  Thus
ordinary majority parallel repetition does not lower that threshold.

For other `alpha`, the limiting independent endpoint law has
`P(Bin(d,1/2)>=alpha d)`.  Any claimed contradiction must compare this
quantity, not merely show that the local threshold probability tends to
zero.  In particular, taking `alpha` close to one makes the endpoint event
exponentially rare as well.

## 2. The binary-line obstruction to a q-ary Plotkin gain

The obstruction is deterministic and survives arbitrary invertible changes
of basis on the output of each group check.

Let the input split as

```text
V=V_1 direct_sum ... direct_sum V_d
```

over `F_2`.  Suppose group check `e` has the form

```text
A_e(x_1,...,x_d)
 = S_e(a_(e,1)(x_1),...,a_(e,d)(x_d)),                (2.1)
```

where `S_e in GL(d,2)` and the `a_(e,j)` are scalar linear checks.  Hence
`A_e=0` exactly when all its scalar components vanish.  Let
`B:V->F_2^t` be a nonzero logical map and define

```text
d_B(A)=min #{e:A_e(x)!=0},  over Bx!=0.               (2.2)
```

Choose a coordinate `j` on which `B_j=B|V_j` is nonzero, and a nonzero
linear functional `ell` on `im B_j`.  Average over

```text
H={x_j in V_j : ell(B_j x_j)=1}                       (2.3)
```

with every other input coordinate zero.  For each `e`, the error indicator is
`1_{a_(e,j)(x_j)!=0}`.  It has average `1/2` unless
`a_(e,j)=0` or `a_(e,j)=ell o B_j`, in which cases its average is respectively
zero or one.  If `q_j` rows have the latter star restriction and `z_j` have
the former, then

```text
d_B(A) <= (M+q_j-z_j)/2.                              (2.4)
```

In every star-free coordinate restriction,

```text
d_B(A)/M <= 1/2.                                      (2.5)
```

This remains true after identifying `F_2^d` with `F_(2^d)` and multiplying
each output by an arbitrary nonzero field scalar: these operations are
invertible and do not change whether a group check is zero.  Thus the ambient
`q`-ary Plotkin number `1-1/q` is irrelevant to product parity checks.

The only way around (2.4) is either a positive density of literal logical
star checks, which is already a forbidden fixed-endpoint correlation, or
local checks that mix input copies before the scalar parity is evaluated.
But a character involving `s` independent scalar copies has bias `c^s`, not
`c`; no zero-error probability `(1-p)^d` is then retained.  A proof using
such mixed checks must redo the entire probability ledger and cannot import
the apparent vector success probability.

## 3. Fixedness ledger

The integer `d` may depend on the original nonzero bias and on a *uniform*
scalar soundness constant, because a fixed finite product of a mixing system
is mixing.  It may not depend on the moving endpoint gap.  If a scalar
certificate has relative soundness `delta_N -> 0`, choosing
`d=d_N -> infinity` produces moving majority observables and does not
contradict ordinary twofold mixing.  R-038 gives superincreasing separated
shape sequences for which every tail certificate has unbounded cost, so no
uniform positive scalar soundness follows from Laurent cancellation alone.

## Conclusion

Fixed product powers provide exact probabilistic independence across copies,
but neither threshold aggregation nor a formal `F_(2^d)` relabelling evades
the binary affine-Plotkin/fixedness bottleneck.  Reopen this route only with
one of the following genuinely new inputs:

1. a uniform fixed-endpoint scalar certificate for every bad sequence;
2. a local cross-copy operation whose bias/error law is proved and whose
   deterministic logical distance has no one-coordinate binary restriction;
3. an origin-specific joint error law stronger than independence merely
   across Cartesian-product factors.

