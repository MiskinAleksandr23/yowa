# Working sketch: marked cubic-versus-pair nuclear closure

This note records the root calculation sent to the R-520 branch.  It is a
working proof skeleton, not yet a registered result.  The intended setting is
the literal marked proper-product hierarchy of arity `r>=7`.

## 1. The new load and its cell decomposition

Put `k=2r+1`.  The only new no-singleton load at degree `k` is

```text
(3,2,...,2).
```

For polarized centered inputs, the cubic Wick block splits into one-, two-,
and three-distinct-cell pieces.  The one-cell piece is `O(N^-1)` in `L2`.
The two-cell piece is a finite sum of ordinary pair blocks with arbitrary
fixed centered payloads at their two endpoints; it is therefore covered by
the polarized R-516 all-pair theorem.  It remains to control the flat
three-distinct-cell piece against `r-1` flat pair pieces.

## 2. Triple-to-pairs compression

Choose a pair role as physical target.  Unordered pair blocks are orthogonal
for `r>=5`.  Unordered triple blocks are orthogonal for `r>=7`, since the
union of two triples contains at most six persistent cells and hence has
product law.  Therefore the completed physical cochannel compresses to a
contraction

```text
B_d : ell2(E_d) -> ell2(T_d) tensor ell2(E_d)^(tensor(r-2)),
E_d=binom(W_d,2),  T_d=binom(W_d,3).
```

Passing to ordered pairs and triples changes coefficients only by the fixed
factor `(3! (2!)^(r-1))^(1/2)`.

## 3. Exact late common-tail norm

Let `O` be the `k` occurrences, let `pi` be the equality partition of the
innermost `ell-1` address digits, put `v=|pi|=k-q`, and let `c_a(pi)` count
blocks crossing the cut at a pair target role `a`.  In that cut, the
normalized equality digit has exact trace norm

```text
r^((v+c_a(pi))/2-k/2)=r^(-(q-c_a(pi))/2).
```

For `q=1`, a pair target can be chosen disjoint from the unique collision
block, so `c_a=0`.  For `q>=2`,

```text
sum_(a a pair role)c_a(pi)<=2q,
```

and hence some pair target satisfies

```text
c_a(pi)<=floor(2q/(r-1))<=q-1.
```

Thus every common suffix digit costs at most `r^-1/2`.  The separating
digit has Hilbert--Schmidt norm at most one and row rank at most `r^2`, so
its trace norm is at most `r`.  Every unrestricted outer digit has trace
norm one.  Exact-kernel Mobius inversion on the `v` quotient blocks costs
at most `v!`.  Consequently

```text
|D_(d,ell,pi)| <= C_(r,payloads) r^(-(ell-1)/2).
```

The same estimate without a separator treats histories whose complete
addresses retain a nontrivial exact kernel.

## 4. Early separated-suffix language

Once the lower suffix is injective, the small-fiber face theorem applies
to the `k` occurrences.  A surjective nonterminal letter has one of the
following profiles:

```text
M    = (3,2,...,2),
H_2  = (r+2,1,...,1),
H_1  = (r+1,2,1,...,1),
H_0a = (r,3,1,...,1),
H_0b = (r,2,2,1,...,1).
```

Every other surjection has a singleton and all fibers below `r`; it can
occur only as the outermost nonconstant letter.  A nonconstant proper-image
letter can survive only with two fibers of sizes `(r,r+1)`; the `r`-fiber
must be an axis line.  Constants form the final state.

A uniform upper bound for the recurrent alphabet is

```text
b'_r = r + M_r+H_(2,r)+H_(1,r)+H_(0a,r)+H_(0b,r)+P_r,

M_r    = r(2r+1)!/[3! 2!^(r-1)],
H_(2,r)= r(2r+1)!/(r+2)!,
H_(1,r)= r(r-1)(2r+1)!/[2(r+1)!],
H_(0a,r)=r(r-1)(2r+1)!/[3! r!],
H_(0b,r)=r binom(r-1,2)(2r+1)!/[4r!],
P_r=r(r-1)binom(2r+1,r).
```

The light terminal contributes only a depth-independent alphabet factor
and a linear choice of its position.  Direct arithmetic gives

```text
b'_r<r^(2r-1)  for every r>=7.
```

This inequality still needs a clean symbolic proof in the registered
version; direct integer evaluation starts with

```text
b'_7=33171408277 < 7^13=96889010407.
```

One pair-target Hilbert--Schmidt budget is `O(r^d)`.  Hence, if the first
injective suffix has length `ell` and the preceding suffix has `v` blocks,

```text
|D_(d,ell,v)|
 <=C_r sqrt(d+1) r^((1-k/2)d) r^(v ell/2)
                    (b'_r)^((d-ell)/2).
```

For the worst value `v=k-1`, set

```text
delta'_r=log(r^(k-2)/b'_r)=log(r^(2r-1)/b'_r)>0.
```

The early estimate decays for
`ell<delta'_r d/(delta'_r+log r)`, while the late nuclear estimate decays
on the complementary range.  Optimizing at

```text
theta'_r=delta'_r/(delta'_r+2log r)
```

would give exponential decay of the full three-distinct-cell marked
endpoint.

## 5. Items requiring audit

1. Prove the displayed recurrent profile classification with the exact
   chronological orientation of the small-fiber theorem.
2. Replace the crude alphabet union bound by the actual transition bound,
   or prove the stated `b'_r` inequality analytically for all `r>=7`.
3. Check the ordered triple normalization and the exact polarized passage
   from the two-cell cubic block to R-516.
4. Check histories with a noninjective complete address kernel and loops.
5. Verify that all Holder bounds used to remove the one-cell terms remain
   within the already proved degree `2r` window.

