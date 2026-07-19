# R-499: Hilbert--Schmidt decay of the constant/all-two history sector

## 0. Scope and conclusion

Fix the physical quadratic pair compression of R-457 at a least failed
order

```text
r>=5,                 s=r-1,
W_d=[r]^d,            N_d=r^d,
E_d=binom(W_d,2),     M_d=binom(N_d,2).              (0.1)
```

R-478 reduces the unknown quadratic coefficient to oriented injections of
the `2r` role occurrences.  R-485 then identifies an all-fiber-two address
letter with a labeled perfect matching of those occurrences.  Its positive
occurrence branching is larger than the address normalization.  The present
note uses a constraint which that occurrence majorant omits: all scalar
coefficients at one fixed depth are entries of one contractive rectangular
cochannel matrix.

Let

```text
n_r=(2r)!/2^r,
beta_r=sqrt(n_r)/r^(r-1),
a_r=r^(1-r).                                         (0.2)
```

Then the aggregate in which every address coordinate is all-fiber-two is
bounded by

```text
C_r beta_r^d.                                        (0.3)
```

More generally, the aggregate in which every address coordinate is either
constant or all-fiber-two is bounded by

```text
C_r(a_r+beta_r)^d.                                   (0.4)
```

For every `r>=5`,

```text
beta_r<1,                 a_r+beta_r<1.              (0.5)
```

Thus the invariant nontransversal all-two subtree exhibited in R-485 has
vanishing *physical signed aggregate*, even though its positive occurrence
radius is greater than one.  The diffuse coefficient counterfield of
R-485/R-490 violates the Hilbert--Schmidt budget of a single contractive
pair cochannel and hence is not a stress for (0.3).

The same argument has a density form.  There is an `epsilon_r>0` such that
the aggregate of every injective history having at most `epsilon_r d`
letters outside the constant/all-two alphabet tends to zero exponentially.
Consequently a surviving endpoint would have to use nonconstant,
non-all-two letters with positive lower density in its address word.

This does not yet eliminate histories containing a nonconstant,
non-all-two letter.  In particular it does not by itself solve the
chronological `HA` corner isolated in R-490 and R-494.

---

## 1. The scalar pair cochannel is one contraction matrix

Fix a real centered bounded base observable `h` with positive variance and
put

```text
xi=(h tensor h)/||h||_2^2.                            (1.1)
```

For `e in E_d`, R-457 gives mutually orthogonal isometric pair embeddings

```text
K_e(H_0 tensor H_0) subset H_d.                      (1.2)
```

Let `CalC_d` be the pair-sector compression of the physical cochannel in
one target orientation.  Insert the one-dimensional payload `xi` in every
pair block and project every remote pair block back to that payload.  This
gives a contraction

```text
B_d:ell_2(E_d)->ell_2(E_d)^(tensor s),                (1.3)
```

whose matrix entries are exactly

```text
c_d(e_0,...,e_s)
 =<CalC_d(delta_(e_0) tensor xi),
             (delta_(e_1) tensor xi) tensor ... tensor
             (delta_(e_s) tensor xi)>.              (1.4)
```

Indeed both the insertion and the projection are contractions and
`CalC_d` is a compression of conditional expectation.  Consequently

```text
sum_(e_0,...,e_s)|c_d(e_0,...,e_s)|^2
 =||B_d||_HS^2
 =sum_(e_0)||B_d delta_(e_0)||_2^2
 <=M_d.                                              (1.5)
```

This finite-dimensional Hilbert--Schmidt estimate uses no compactness in
the depth limit.  It is simply the sum of the squared column norms of one
contraction.

---

## 2. Exact orientation ledger

Put

```text
O=[r] times {0,1}.                                   (2.1)
```

An oriented role-edge tuple is a map

```text
phi:O->W_d,                                          (2.2)
```

where the two occurrences `(i,0),(i,1)` are the ordered endpoints of the
edge in role `i`.  On the disjoint sector `phi` is injective.  Forgetting
the `r` endpoint orientations maps it to an unordered tuple

```text
e(phi)=(e_0,...,e_s) in E_d^r.                       (2.3)
```

Every unordered disjoint tuple has exactly `2^r` oriented lifts.  Moreover
the scalar chronological coefficient of every lift is the same entry
`c_d(e(phi))`, because the payload is `h tensor h` in every role.

Let `A_d` be the set of injective maps (2.2) for which every address
coordinate

```text
theta_a:O->[r],             1<=a<=d,                (2.4)
```

has all `r` fibers of size two.  Such a map is a sequence of `d` labeled
perfect matchings of `O`.  Hence

```text
|A_d|<=n_r^d,              n_r=(2r)!/2^r.           (2.5)
```

The inequality allows histories whose complete words collide; those are
simply absent from the injective set.

The exact oriented normalization from R-485 is `N_d^(-r)`.  Therefore the
all-two aggregate is

```text
D_d^A=N_d^(-r)sum_(phi in A_d)c_d(e(phi)).           (2.6)
```

Cauchy--Schwarz, (1.5), and the orientation multiplicity give

```text
|D_d^A|
 <=N_d^(-r)|A_d|^(1/2)
      [sum_(phi in A_d)|c_d(e(phi))|^2]^(1/2)
 <=N_d^(-r)n_r^(d/2)(2^rM_d)^(1/2).                 (2.7)
```

Since `M_d<=N_d^2/2`,

```text
|D_d^A|
 <=2^((r-1)/2) N_d^(1-r)n_r^(d/2)
 =2^((r-1)/2) beta_r^d.                             (2.8)
```

This proves (0.3).  Notice that (2.7) is a bound on the signed aggregate;
no termwise cancellation or spectral model of the history tree is assumed.

---

## 3. Constant address coordinates

Suppose an address coordinate `theta_a` is constant.  At the literal
finite stage its row digit contributes the same time `p_j(m_a)` to all
`2r` occurrences.  Diagonal invariance removes this common translate.
Summing its `r` possible labels against the exact normalization `r^(-r)`
therefore gives

```text
a_r=r^(1-r).                                         (3.1)
```

This is independent of the chronological position of the constant
coordinate.  Equivalently it is the arbitrary-face deletion identity of
R-151 applied to the pair compression.

Fix `k` positions among the `d` address coordinates to be all-two and make
the other `d-k` coordinates constant.  Delete the constant coordinates.
The remaining oriented edge tuple is exactly a depth-`k` all-two tuple, so
(2.8) bounds this class by

```text
2^((r-1)/2) a_r^(d-k) beta_r^k.                     (3.2)
```

There are `binom(d,k)` choices of the all-two positions.  Summing (3.2)
gives

```text
|D_d^(C/A)|
 <=2^((r-1)/2)sum_(k=0)^d binom(d,k)
                   a_r^(d-k)beta_r^k
 =2^((r-1)/2)(a_r+beta_r)^d.                        (3.3)
```

For `k=0`, the depth-zero coefficient is bounded by one; increasing the
fixed leading constant in (3.3), if necessary, covers this harmless base
case.

---

## 4. Numerical inequality for every relevant order

At `r=5`,

```text
n_5=10!/2^5=113400,
beta_5=sqrt(113400)/625<0.539,
a_5=1/625<0.002.                                    (4.1)
```

Furthermore

```text
beta_(r+1)/beta_r
 =sqrt((2r+1)/(r+1)) (r/(r+1))^(r-1)<1              (4.2)
```

for `r>=5`; for example the first factor is below `sqrt(2)` and the second
is at most `(5/6)^4<0.483`.  Both `beta_r` and `a_r` therefore decrease for
`r>=5`.  Equations (4.1)--(4.2) prove

```text
a_r+beta_r<0.541<1.                                  (4.3)
```

The estimate is deliberately restricted to the range `r>=5` used by the
quadratic frontier.  No claim about the unresolved lower-order reductions
is hidden in (4.3).

---

## 5. Audit of the diffuse occurrence counterfield

R-485/R-490 assign the same depth-`d` coefficient

```text
u_d=(r^r/n_r)^d                                     (5.1)
```

to every continuation in the all-two occurrence tree.  This keeps its
`N_d^(-r)` normalized occurrence sum of order one.  If those values were
entries of one scalar cochannel matrix on distinct disjoint edge tuples,
their squared matrix mass would be, up to the fixed orientation factor,

```text
n_r^d u_d^2=(r^(2r)/n_r)^d.                         (5.2)
```

But (1.5) permits at most

```text
M_d<=r^(2d)/2.                                      (5.3)
```

For `r>=5`, (0.5) is equivalent to

```text
r^(2r-2)/n_r>1,                                    (5.4)
```

so (5.2) eventually exceeds (5.3) exponentially.  A rank-one positive
Gram assignment on the free history tree does not repair this: it is not
the rectangular matrix of a contraction from the `M_d` target edge blocks
to the remote edge-tuple space.  Thus the occurrence counterfield remains a
valid warning against an `ell_1` counting proof, but it is rejected by the
additional physical cochannel budget.

---

## 6. A positive-density threshold for exceptional letters

Let

```text
L_0=n_r+r,                 L_1=r^(2r)-L_0.           (6.1)
```

There are `L_0` maps `O->[r]` which are constant or all-fiber-two and at
most `L_1` remaining maps.  Let `S_(d,epsilon)` be the injective oriented
histories with at most `epsilon d` remaining letters.  The history-to-word
map is injective before endpoint orientations are forgotten, so

```text
|S_(d,epsilon)|
 <=sum_(0<=k<=epsilon d)binom(d,k)L_0^(d-k)L_1^k.   (6.2)
```

Put `H(x)=-x log x-(1-x)log(1-x)`.  The standard binomial type bound gives

```text
limsup_(d->infinity)d^(-1)log|S_(d,epsilon)|
 <=sup_(0<=x<=epsilon)
    [H(x)+(1-x)log L_0+x log L_1].                  (6.3)
```

At `epsilon=0`, the right side is `log L_0`.  Directly from Section 4,

```text
L_0=n_r+r<r^(2r-2)                                  (6.4)
```

for every `r>=5`.  By continuity, choose `epsilon_r>0` and `delta_r>0`
so that the right side of (6.3) is at most

```text
(2r-2)log r-2delta_r                                (6.5)
```

whenever `0<=epsilon<=epsilon_r`.

Apply the same Cauchy--Schwarz and Hilbert--Schmidt estimate as in (2.7),
now to `S_(d,epsilon_r)`.  Since `N_d^(1-r)=r^((1-r)d)`, equations
(6.3)--(6.5) give

```text
|D_d^(<=epsilon_r d exceptional)|
 <=C_r exp(-delta_r d+o(d))->0.                    (6.6)
```

This estimate is insensitive to the chronological placement of the
exceptional letters and requires no one-coordinate transfer.  For every
fixed `L`, histories with at most `L` exceptional letters are a fortiori
covered; the familiar polynomial factor `d^L` is absorbed by the
all-two exponential decay.

The conclusion is only a support-density reduction.  It supplies no
estimate for histories with a positive density of exceptional letters,
whose count can exhaust the Hilbert--Schmidt budget.

---

## 7. Registered status

The constant/all-fiber-two sector of the sole R-478 endpoint decays
exponentially at every `r>=5`.  This includes the nontransversal odd-cycle
subtree and requires neither a transversal coloring nor a central transfer
spectrum.  The proof uses only the exact oriented normalization, the count
of labeled matchings, and the Hilbert--Schmidt budget of one finite
contractive pair cochannel.

The remaining endpoint histories contain a positive density of
nonconstant, non-all-two address letters.  R-485 reduces such a letter when
it is innermost; R-494 additionally reduces a large class of chronological
`HA` histories.  The positive-density fully transverse `HA` corner is not
estimated here.
