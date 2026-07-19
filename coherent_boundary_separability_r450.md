# R-450: coherent boundary branches, separability, and moving-shell descent

## 0. Scope and verdict

This note tests a possible separability contradiction in the physical
ordered face hierarchy.  At depth `d` there are `r^d` mutually orthogonal
persistent copies of the base centered space.  Moreover, R-441 gives a
fresh unit vector in every martingale shell on which the inner cochannel
has a fixed nonzero response.  It is tempting to follow all infinite words
and obtain uncountably many nonzero orthogonal limits in one standard
`L2` space.

That inference is false.  The exact inductive-limit geometry is as follows.

* An infinite word gives a strongly coherent persistent vector only when
  it is eventually the distinguished zero letter.  There are only
  countably many such words.
* Every word with infinitely many nonzero outer letters has an orthonormal
  subsequence after all vectors are put in the zero-face inductive limit;
  in particular it has no nonzero strong boundary value.
* A vector in the standard inverse-limit `L2` space has square-summable
  martingale-shell components.  R-441 supplies a different response vector
  in every shell, not the components of one fixed vector.
* Boundary vectors do exist in a Hilbert ultrapower, where the space is
  nonseparable.  The map from the Cantor boundary to those vectors is not
  essentially separably valued and therefore does not descend to the
  `L2` space of a standard probability system.

Thus the exponential finite-depth multiplicity is compatible with
standardness.  A closing argument would need a new same-row identity that
returns infinitely many moving shells to one fixed finite shell; mere
coherence of word labels, inverse limits, or separability does not do so.

## 1. The physical persistent-word system

Let

```text
H_d=L2_0(eta_d),                         d>=0,
J_d:H_(d-1)->H_d                         d>=1
```

be the newest-outer zero-face embedding.  For a word
`u in [r]^d`, let

```text
J_u^(d):H_0->H_d
```

be the persistent base-cell embedding.  The certified identities are

```text
(J_u^(d))^*J_v^(d)=1_(u=v)I,                         (1.1)
J_(d+1)J_u^(d)=J_(0u)^(d+1).                         (1.2)
```

Here the newest outer letter is written on the left.  Formula (1.1) is
only asserted on the persistent base copies; no full-space orthogonality
of newest outer face algebras is used.

Form the Hilbert inductive limit

```text
H_infty=indlim(H_d,J_(d+1))
```

and denote its canonical isometries by `iota_d`.  It is separable because
it is the completion of the countable union of separable spaces.  From
(1.2), two persistent words at different levels are compared by padding
the shorter word on the left with zeros.

### Proposition 1.1 (exact branch inner products)

Fix a unit vector `f in H_0`.  Let

```text
alpha=(alpha_1,alpha_2,...),             alpha_j in [r],
u_d=alpha_d alpha_(d-1)...alpha_1,
xi_d(alpha)=iota_d J_(u_d)^(d)f.
```

For `e>d`,

```text
<xi_d(alpha),xi_e(alpha)>
 =1_(alpha_(d+1)=...=alpha_e=0).                     (1.3)
```

Consequently:

1. if `alpha` is eventually zero, `xi_d(alpha)` is eventually constant;
2. if `alpha` has infinitely many nonzero letters, `(xi_d(alpha))` has an
   orthonormal subsequence and hence converges weakly to zero along that
   subsequence;
3. `xi_d(alpha)` converges strongly if and only if `alpha` is eventually
   zero.

#### Proof

Embed both vectors into `H_e`.  By (1.2), the level-`d` vector becomes

```text
J_(0^(e-d)u_d)^(e)f.
```

The level-`e` vector is `J_(u_e)^(e)f`.  Equation (1.1) makes their inner
product one precisely when the two words agree and zero otherwise.  They
agree precisely under the condition in (1.3).  Successive depths at which
a new nonzero outer letter appears therefore give mutually orthogonal
vectors.  A strongly convergent unit sequence is Cauchy, so this is
impossible unless there are only finitely many nonzero letters.  The
eventually-zero case follows directly from (1.2).  QED.

The set of eventually-zero words is the countable set of finite words
modulo leading-zero padding.  Hence Proposition 1.1 produces exactly the
countable orthogonal family already visible in `H_infty`; it does not
produce a Cantor-sized family there.

## 2. Normalized boundary averages also escape

Put

```text
v_d(f)=r^(-d/2) sum_(u in [r]^d) iota_d J_u^(d)f.     (2.1)
```

Every `v_d(f)` is a unit vector by (1.1).  For `e>d`, padding the level-`d`
words and counting the `r^d` matches gives the exact formula

```text
<v_d(f),v_e(f)>=r^(-(e-d)/2).                         (2.2)
```

In particular adjacent levels remain at squared distance

```text
||v_(d+1)-v_d||^2=2-2/sqrt(r),                        (2.3)
```

and the sequence has no strong limit.  This is the boundary analogue of
the common-word Gaussian normalization: normalization preserves unit
energy while moving it into new orthogonal directions.

More general square-root cylinder weights do not create point masses for
uncountably many branches.  Any strong limit still belongs to the
separable inductive limit and is approximable by a finite-level vector.
Its squared projections onto mutually orthogonal new word sectors are
therefore summable.  A formal boundary family with one unit vector for
each non-eventually-zero path instead lives in a nonseparable direct sum.

## 3. Martingale-shell conservation

Let `E_k` be the zero-face martingale projections in the standard
inverse-limit realization, and put

```text
M_k=(E_k-E_(k-1))H_infty.                             (3.1)
```

The `M_k` are mutually orthogonal.  R-441 proves, for the physical inner
cochannel `C`, the exact maximum-shell identity

```text
(E_k^(tensor s)-E_(k-1)^(tensor s))C
   =C(E_k-E_(k-1)).                                   (3.2)
```

Thus `CM_k` lies in the remote tensor shell whose largest coordinate
level is `k`.  For every fixed `F in H_infty`, Bessel and contractivity give

```text
sum_k ||(E_k-E_(k-1))F||_2^2 <=||F||_2^2,             (3.3)

sum_k ||C(E_k-E_(k-1))F||_2^2 <=||F||_2^2.            (3.4)
```

R-441's defect statement has different quantifiers: for every `k` there
are unit vectors

```text
e_k in M_k,       z_k in max-shell-k,
<Ce_k,z_k>=rho!=0.                                    (3.5)
```

It does not assert that `e_k=(E_k-E_(k-1))F` for one fixed `F`.  Indeed,
if that held with norms bounded below for infinitely many `k`, (3.3)
would already be violated.  Averaging the moving witnesses does not help:

```text
F_N=N^(-1/2)sum_(k=1)^N e_k
```

has norm one, and the orthogonality of the output shells makes
`||CF_N||^2=N^(-1)sum_k||Ce_k||^2`, which is fully compatible with
`||C||<=1`.

## 4. Physical pullbacks do not supply boundary compactness

At one graph step, R-151 represents a new-layer target function by a
bounded finite-stage difference `W_m Phi`.  The exact facts are

```text
W_m Phi ->0 weakly,
||W_m Phi||_2 ->||(I-E)Phi||_2.                       (4.1)
```

Thus graph origin supplies a norm-preserving weak escape, not compactness.
Iterating along a persistent cell word pulls a base observable back to a
literal translate `U^(tau_u)f`, where `tau_u` is the sum of the selected
row times.  The nested graph indices may be thinned so that every new
nonzero digit has magnitude larger than the sum of all preceding selected
times.  Along a branch with infinitely many nonzero digits, the resulting
times then escape and mixing gives only

```text
U^(tau_(u_d))f ->0 weakly.                            (4.2)
```

This is exactly the behavior in Proposition 1.1.  It supplies no norm
limit that could be assigned measurably to a Cantor boundary.

In a Hilbert ultrapower, each boundary path can be represented by the
class of `(xi_d(alpha))`.  Distinct paths that split infinitely often give
orthogonal classes.  Hilbert ultrapowers of separable infinite-dimensional
spaces are generally nonseparable, so there is no contradiction.  The
resulting boundary map is not essentially separably valued; Pettis
measurability therefore does not turn it into an `L2` random variable on a
standard probability space.

## 5. Exact separable stress

Let `(epsilon_k)_(k>=1)` be iid fair signs and put `e_k=epsilon_k` in
`L2_0`.  For the coordinatewise noisy-parity proper-product joining with
parameter `rho`, the cochannel satisfies

```text
C e_k=rho e_k^(tensor s).                             (5.1)
```

Both `(e_k)` and `(e_k^(tensor s))` are orthonormal.  Hence a separable
Hilbert space supports a fixed response on every one of countably many
fresh shells, even at the hard endpoint `|rho|=1`.  This model is not
asserted to be an off-diagonal limit of powers of one mixing `T`; it is an
exact stress against any argument using only separability, shell
orthogonality, cochannel positivity, and the maximum-layer rule.

## 6. Boundary of the mechanism

The proposed uncountable-orthogonality contradiction therefore does not
close order descent.  Its exact missing input is one of the following
strictly stronger statements:

```text
some fixed finite shell receives a nonzero projection from infinitely
many physical moving-shell witnesses;                              (6.1)
```

or

```text
the physical graph pullbacks of those witnesses form a norm-precompact
family in one standard L2 space.                                  (6.2)
```

R-151/R-441 give the opposite formal ledger: fixed shells are reducing,
and fresh response energy stays in fresh maximum-level shells.  Neither
(6.1) nor (6.2) follows from standardness or separability.  No unrestricted
mixing-order descent is claimed.
