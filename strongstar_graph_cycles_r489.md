# R-489: strong-star convexification and the selector cost of inverse graph cycles

## 0. Scope and outcome

The R-474 Banach--Saks construction turns weak graph-row observables into
strong posterior approximations.  R-486 shows that a single compressed
complete face returns a response `q` exactly only on the norm-one sector of
the limiting kernel.  This note asks whether one can convexify both a graph
map and its inverse strongly enough to retain the finite-stage identity.

The abstract operator calculation is exact.

1. A bounded weak-operator convergent sequence admits convex tail blocks
   converging in the strong-star topology.  This can be done simultaneously
   on any countable determining family.
2. For isometries `V_n` and a convex block `A=sum alpha_nV_n`, the loss of
   the same-index inverse is the positive variance

   ```text
   I-A^*A=(1/2)sum_(m,n)alpha_malpha_n
                     (V_m-V_n)^*(V_m-V_n).           (0.1)
   ```

   Along strong-star blocks converging to `V`, this variance converges
   strongly to `I-V^*V`.
3. The matched identity `sum alpha_nV_n^*V_n=I` is retained exactly only on
   an enlarged direct-sum space carrying the common row label `n`.  Forget
   the label before the reverse leg and one obtains `A^*A`; independently
   resampling it gives the same cross-index composition.  Thus the missing
   norm is precisely common-selector information, not an approximation
   error.
4. Finite partition compressions have honest fixed Hilbert spaces and their
   adjoints converge, but the graph inverse has already been destroyed by
   the compression.  At full resolution the remote graph marginal is
   singular relative to product, so there is no uniformly bounded adjoint on
   the desired fixed product-reference `L2` space.

Consequently Banach--Saks strong convergence licenses the forward posterior
decoder but does not turn a same-index graph cycle into the limiting
`K^*K` cycle with identity norm.  Keeping the necessary selector is exactly
the shared-label/postselection operation excluded by ordinary separated
one-`T` coordinates.

## 1. Simultaneous strong-star convex blocks

Let `H,K` be separable Hilbert spaces and let

```text
V_n:H->K,             sup_n||V_n||<=C,              (1.1)
```

converge to `V` in the weak operator topology.

### Proposition 1.1

There are finite convex tail blocks

```text
A_j=sum_(n in I_j)alpha_(j,n)V_n,
alpha_(j,n)>=0,       sum_nalpha_(j,n)=1,
min I_j->infinity,                                     (1.2)
```

such that

```text
A_j->V strongly,             A_j^*->V^* strongly.      (1.3)
```

The blocks may be chosen with `max_n alpha_(j,n)->0`.

#### Proof

On `H direct_sum K` form the uniformly bounded self-adjoint operators

```text
S_n=[[0,V_n^*],[V_n,0]],       S=[[0,V^*],[V,0]].       (1.4)
```

For each vector `z`, `S_nz->Sz` weakly.  Apply the Hilbert-space Banach--Saks
lemma simultaneously to the first `j` vectors of a fixed dense sequence in
`H direct_sum K`, using one common equal-weight subsequence block.  Choose
the next block after the preceding one.  Its length may be required to tend
to infinity, giving the last assertion.  The diagonal construction yields
`B_j=sum alphaS_n->S` strongly on a dense set and hence on the whole space,
because the norms are uniformly bounded.  Reading the two off-diagonal
corners gives (1.3).  QED.

This is an operator version of the vector Banach--Saks selection in R-474.
It creates convex combinations of rows; it never asserts that one selected
row converges strongly.

## 2. Exact variance of an averaged inverse

Assume now that every `V_n` is an isometry:

```text
V_n^*V_n=I_H.                                        (2.1)
```

For one finite convex block `A=sum_nalpha_nV_n`, direct expansion gives

```text
I-A^*A
 =sum_nalpha_nV_n^*V_n-A^*A
 =(1/2)sum_(m,n)alpha_malpha_n
      (V_m-V_n)^*(V_m-V_n).                         (2.2)
```

In particular the right side is positive.  For every `x in H`,

```text
<x,(I-A^*A)x>
 =sum_nalpha_n||V_nx-Ax||^2.                         (2.3)
```

Thus the loss is the conditional variance of the graph image after its row
label has been forgotten.

### Corollary 2.1

For the strong-star blocks of Proposition 1.1,

```text
I-A_j^*A_j -> I-V^*V             strongly.           (2.4)
```

#### Proof

Uniform boundedness, `A_j->V` strongly, and `A_j^*->V^*` strongly imply

```text
A_j^*A_jx-V^*Vx
 =A_j^*(A_j-V)x+(A_j^*-V^*)Vx ->0                   (2.5)
```

for every `x`.  QED.

On a response vector `q`, the complete-face residual is therefore

```text
||q||_2^2-||Vq||_2^2
 =lim_j sum_nalpha_(j,n)||V_nq-A_jq||_2^2.           (2.6)
```

This is the operator form of R-486's exact `K^*K` loss.  Convexification
does not erase the soft residual; it realizes it as graph-row dispersion.

## 3. Direct-sum selector dilation

Let `I` be the finite block label set and define isometries

```text
CalV:H->ell_2(I;K),       (CalVx)_n=sqrt(alpha_n)V_nx,

J:K->ell_2(I;K),          (Jy)_n=sqrt(alpha_n)y.      (3.1)
```

Then

```text
CalV^*CalV=I,
J^*J=I,
J^*CalV=A,
CalV^*JJ^*CalV=A^*A.                                 (3.2)
```

The full matched inverse is `CalV^*CalV=I`; compressing to the
label-forgotten constant subspace gives `A^*A`.  In probability language,
the forward and reverse kernels return exactly when they use the same
random label `n`.  If their labels are independently sampled with law
`alpha`, the operator is

```text
sum_(m,n)alpha_malpha_nV_m^*V_n=A^*A.                (3.3)
```

For equal weights on `L` rows, the literal same-index terms have total
weight `1/L`; their mass tends to zero in every diffuse Banach--Saks block.
Keeping them with order-one weight requires a common selector.  A selector
shared by two escaping physical coordinates is a nontrivial common factor;
putting it in a fixed Bernoulli extension gives independent selectors at
separated times instead.  Choosing the selector after inspecting source or
target values is the data-dependent postselection audited in R-472 and
R-476.

Equation (3.2) is only a bookkeeping dilation and is not asserted to be an
off-diagonal cluster of the original `T`.

## 4. Why finite partitions do not restore the inverse

Fix finite continuity partitions `P` of the anchor and `Q` of the remote
block.  The graph row gives a finite joint matrix.  Since the remote
`Q`-marginal converges to its product marginal, after the harmless finite
Radon--Nikodym normalization these matrices act between two fixed
finite-dimensional `L2` spaces and converge in operator norm to the
compressed limiting kernel.  Their adjoints converge as well.  Hence there
is no compactness problem at a fixed finite resolution.

But the deterministic inverse of a graph point uses the full remote point,
not its `Q`-atom.  The finite matrix already has conditional variance

```text
E Var(f(X)|Q(remote))>0                                      (4.1)
```

in general.  Refining `Q` by the moving graph pullbacks needed to make
(4.1) vanish changes the target space with the row.  At full resolution the
remote graph marginal is singular with respect to `mu^s`, and the pullback

```text
h -> h(T^(p_1(n))x,...,T^(p_s(n))x)                  (4.2)
```

has no uniformly bounded adjoint from `L2(mu)` to the fixed
`L2(mu^s)` product reference.  Treating that singular adjoint as if it were
a Markov contraction would insert the desired reverse-face operation by
hand.

Thus one may have either:

```text
fixed finite product category + convergent adjoints + residual K^*K,
```

or

```text
full moving graph category + exact same-index inverse,
```

but the certified hypotheses do not identify the two categories.

## 5. Iterated cycles and status

Composing independently convexified forward/reverse faces `L` times gives
the ordinary limiting powers `(V^*V)^L` (with the appropriate typed
orientation).  In a strict soft sector these attenuate.  Correlating the
row label around every leg retains the finite-stage identity but carries one
common selector through the whole cycle.  No number of convex blocks changes
this dichotomy.

The strongest rigorous conclusion is (2.2)--(3.3): the entire gap between a
same-index inverse graph cycle and the positive limiting complete-face cycle
is an explicit selector variance.  The missing step would be a physical
mechanism which retains that selector across separated times without adding
a common factor or choosing a time from observed values.  Banach--Saks
strong convergence, finite partition compactness, and ordinary one-`T`
mixing do not supply such a mechanism.

