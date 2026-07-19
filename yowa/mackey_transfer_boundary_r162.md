# R-162: Mackey transfer boundary for the homogeneous response hierarchy

## 0. Scope and verdict

R-158 completely closes a `Z^s`-valued cocycle once one fixed gap sequence
has uniformly positive return mass in every dyadic finite quotient.  This
note tests whether the actual homogeneous off-diagonal hierarchy of
R-141/R-148/R-151 canonically supplies such a compact cocycle.

It does not do so from the identities currently proved.  The obstruction
has two exact and independent parts.

1.  The response and zero-face constructions give positive contractions,
    Hilbert intertwiners, and compatible projections.  A finite Mackey
    coordinate requires a **multiplicative unit-modulus character algebra**.
    Stinespring dilation and polar isometries do not supply that algebra.
2.  A soft top coefficient is one signed moment.  R-158 needs an atom, or
    equivalently a positive-density family of finite characters.  The
    noisy-parity Bernoulli model has the full conditional-replica and
    pure-top channel ledger, with a noncompact regular Hilbert channel, but
    no nontrivial relative compact factor and no uniform profinite return.

The note gives an exact finite-level criterion which, if established from
the one-generator graph origin, would make R-158 applicable.  It also
identifies precisely which equations are absent: multiplicative Mackey
characters on one fixed standard system, inverse-limit compatibility, and
a same-origin graph identity converting the soft bias into deep return.

---

## 1. What an actual finite Mackey coordinate consists of

Let `(Z,lambda,R)` be a standard probability system, let `H` be a finite
abelian group, and let `(X,mu,T)` be a factor with map `pi:Z->X`.

### Proposition 1.1 (finite character-algebra criterion)

The system `Z` has, over `X`, an `H`-coordinate with uniform conditional
law and cocycle `c:X->H`, namely a factor map

```text
Theta:Z->H,
Theta(Rz)=Theta(z)+c(pi(z)),                           (1.1)
```

if and only if there are functions

```text
W_chi in L^infinity(Z),             chi in dual(H),  (1.2)
```

satisfying

```text
W_1=1,
W_chi W_psi=W_(chi psi),
conjugate(W_chi)=W_(chi^(-1)),
E(W_chi|X)=0                         (chi ne 1),       (1.3)

W_chi o R=chi(c o pi)W_chi.                           (1.4)
```

#### Proof

Given `Theta`, take `W_chi=chi o Theta`; uniform conditional Haar law gives
the conditional expectation in (1.3), and (1.1) gives (1.4).

Conversely, after intersecting the finitely many conull sets on which
(1.3) holds, `chi|->W_chi(z)` is a character of `dual(H)` for almost every
`z`.  Finite Pontryagin duality gives a unique measurable
`Theta(z) in H`.  The conditional Fourier coefficients in (1.3) say that
its conditional law is Haar.  Equation (1.4), for all characters, is
(1.1).  QED.

For a profinite inverse system `H_L`, one additionally needs fixed quotient
maps and

```text
Theta_L=pi_L o Theta_(L+1),
c_L=pi_L o c_(L+1)                                   (1.5)
```

on one standard system.  These are literal almost-everywhere identities,
not convergence of finite-dimensional distributions.

### 1.2 Why a Hilbert dilation is weaker

A Stinespring or polar construction from a response Markov operator can
produce unit vectors `v_chi` with prescribed positive-definite Gram
coefficients and an intertwining unitary.  It does not imply

```text
v_chi v_psi=v_(chi psi)                               (1.6)
```

as pointwise bounded functions, does not make `|v_chi|=1`, and need not
preserve positivity or conditional Haar laws.  Equation (1.6), not merely
the inner products of its two sides, is exactly what reconstructs the
random variable `Theta` in Proposition 1.1.

This distinction is invariant under changing a Hilbert realization.  An
abstract unitary equivalence between two cyclic regular subspaces need not
be induced by a factor map of the particular joining which produced the
channel.

---

## 2. The canonical finite cellular Mackey extension

For a binary Laurent filter `p`, let `Phi_p` be the finite-kernel cellular
map on the full sign shift and disintegrate a stationary law `mu` over its
response law `nu_p=(Phi_p)_*mu`.  R-093 proves the exact classification.

Let `K_p=ker Phi_p` and

```text
H_p={h in K_p:(tau_h)_*mu=mu}.                        (2.1)
```

Then almost every conditional measure is uniform on one `H_p`-coset.  A
Borel section turns the source over the response into a finite skew
extension by `H_p`.  Thus `H_p` is the canonical algebraic Mackey fiber.

Two consequences are important here.

1. If `H_p={0}`, the cellular response map is one-to-one on conull sets;
   no nontrivial finite isometric ambiguity remains.
2. The scalar response bias `muhat(p)` gives no lower bound on `|H_p|`.
   Output characters already annihilate the entire algebraic kernel, so a
   nonzero output coefficient cannot see which translations preserve
   `mu`.

For a tail of filters the groups `H_p` may form a profinite inverse system,
but R-093's compatibility is a decoder identity whose decoder moves with
the tail level.  To invoke R-158 one would still need one fixed base, the
compatible cocycle equations (1.5), and a common lower bound on returns of
their partial sums.  Neither nonzero top bias nor zero relative entropy is
such a bound.

The proper-subrow zero conditions of a least failed order constrain the
named row law.  They have not been shown to force `H_p ne 0`, much less the
positive-density character family required below.  Asserting that they do
would be a new origin-sensitive theorem, not part of finite-kernel
disintegration.

---

## 3. What R-148 and R-151 actually provide

After R-141, the fixed fair sign process has bad filters `p_m` of weight
`r` and

```text
muhat(p_m)->rho ne 0.                                 (3.1)
```

R-148 extracts, for each fixed Laurent `q`, the response coefficient

```text
nuhat(q)=lim_m muhat(qp_m).                           (3.2)
```

R-151 organizes the iterated graph limits into Markov operators `C_d`,
zero-face embeddings `J_d`, and positive contractions

```text
P_d=C_d^*C_d,
P_dJ_d=J_dP_(d-1).                                    (3.3)
```

It also produces orthogonal defect layers with a uniform lower bound on a
quadratic coefficient.  These are strong Hilbert statements.  They do not
give functions satisfying (1.3):

* the witnesses at different response depths live on different limit
  systems;
* only the zero face is projective; a remote-face identification would
  exchange two outer weak limits;
* the channel coefficients control `C_d^*C_d`, not pointwise products of
  character representatives;
* an essential-norm lower bound is compatible with a regular, completely
  noncompact orbit module.

Consequently there is currently no fixed `Theta_L`, no finite cocycle
`c_L`, and no partial-sum random variable to which the return hypothesis of
R-158 can even be applied.

---

## 4. The exact soft-to-atom deficit

For `H_L=(Z/2^L Z)^s`, R-158's input

```text
P(Q_(d_m)=0 in H_L)>=rho-o(1)                         (4.1)
```

is equivalent by Fourier inversion to

```text
sum_(chi in dual(H_L)) E chi(Q_(d_m))
 >=rho |H_L|-o(|H_L|).                                (4.2)
```

Thus a positive fraction of all finite characters must remain available;
one coefficient per level is not enough.  The single scalar (3.1), even
together with its one fixed response tower, supplies no estimate of the
form (4.2).  Tensor replication generally replaces `rho` by powers of
`rho`, while the number of characters grows exponentially.

This is why the exact simplex moment classification in R-140 was decisive:
conditioning on the cocycle path turned the top moment into the indicator
of one geometric alignment event.  A general soft off-diagonal moment has
no such support classification.  Converting (3.1) to (4.1) is a separate
theorem, not a Fourier rephrasing.

---

## 5. Mandatory noisy-parity Bernoulli adversary

Fix `s=r-1>=2` and `0<|rho|<1`.  At every ordinary time `t`, independently
over `t`, take a fair anchor sign `A_t`.  Conditional on the whole anchor
process, for every replica row `a` take independent fair signs

```text
Y_(a,1,t),...,Y_(a,s-1,t)
```

and an independent sign `E_(a,t)` of mean `rho`, and set

```text
Y_(a,s,t)=A_t E_(a,t) product_(i=1)^(s-1)Y_(a,i,t).  (5.1)
```

Then, exactly:

1. every proper subfamily of
   `(A_t,Y_(a,1,t),...,Y_(a,s,t))` is iid fair;
2. the complete top moment is `rho`;
3. conditional on the anchor process, the row processes are iid;
4. the one-time law has full support;
5. the ordinary time action on the full system is Bernoulli and mixing of
   all orders;
6. row permutations and injections preserve the whole law.

Put

```text
H_(a,t)=product_iY_(a,i,t)=A_tE_(a,t).                (5.2)
```

The channel to the anchor has

```text
E(H_(a,t)|A)=rho A_t,
E(product_(t in F)H_(a,t)|A)=rho^|F| product_(t in F)A_t. (5.3)
```

On the one-particle subspaces, (5.3) is `rho` times a unitary equivalence
between two bilateral regular representations.  Hence the channel has
essential norm at least `|rho|`; its defect does not compactify.  Every
fixed finite-dimensional time submodule is trivial because the Bernoulli
shift has no nonconstant eigenfunctions.

The extension generated by one or finitely many remote rows over the anchor
is relatively Bernoulli and relatively weakly mixing.  This follows
directly by checking relative products on finite cylinders: once their time
windows are disjoint, all remote noise variables are conditionally
independent.  Its maximal relative compact factor is therefore just the
anchor factor.

With countably many rows, the empirical row parity recovers the anchor,

```text
(1/N)sum_(a=1)^N H_(a,t) ->rho A_t                   (5.4)
```

almost surely.  The recovered secret is an actual factor, but under the
ordinary time action it is the Bernoulli anchor, not a compact rotation.
Under row permutations it is fixed, but that action is not ergodic because
the entire anchor is invariant.  Combining row shift with time shift makes
the anchor mix and sends different observation times to conditionally
independent rows, erasing the same-row top event.

This model realizes the response-channel, conditional-replica,
proper-product, full-support, orthogonal-layer, and fixed-secret ledgers.
It deliberately lacks the one-source off-diagonal graph maps.  Therefore it
does not refute an origin-sensitive transfer theorem; it proves that such a
theorem must use more than all the listed static and Hilbert identities.

---

## 6. Exact package which would make R-158 applicable

A successful transfer from the actual hierarchy must construct the
following data on **one fixed standard system** `(Z,lambda,R)`.

1. Compatible finite groups `H_L=(Z/2^L Z)^s` and fixed character families
   `W_(L,chi)` satisfying (1.3) and the quotient compatibility (1.5).
2. A fixed `Z^s`-valued cocycle generator `c` over a mixing factor of `R`
   for which (1.4) holds at every level.
3. One fixed successive gap sequence `d_m` from the ordered original row,
   such that the same-origin graph identity implies

   ```text
   P(c^(d_m)=0 mod 2^L)>=epsilon-o_L,m(1)             (6.1)
   ```

   with one `epsilon>0`, first for each fixed `L` and then `m->infinity`.
4. A factor or observable map retaining the original top coefficient after
   this construction; it may not change with `m` or `L` along the final
   orbit limit.

Items 1--2 turn the Hilbert response data into a genuine Mackey extension.
Item 3 is the soft-to-atom step.  Once all four are proved, R-158 forces the
cocycle to be cohomologous to an integer constant; R-153 then contradicts
either simplex alignment or mixing.

The currently missing identity can be stated minimally as follows.

> **Remote multiplicative graph compatibility.**  Fixed response
> characters on two nested depths must admit representatives whose
> pointwise products and remote-face restrictions agree before the weak
> limits are exchanged, and the common finite graph row must identify their
> quotient coordinate at both endpoints of the chosen gap.

Zero-face projectivity gives only the restriction involving the anchored
face.  Stinespring gives only inner-product compatibility.  R-151's moving
remote cells and R-156's moving selector pullbacks are exactly the two
places where the displayed stronger identity is absent.

---

## 7. Quantifier and provenance audit

1. Every candidate `W_(L,chi)` in Proposition 1.1 is fixed before the time
   limit.  Approximate eigenvectors or response pullbacks depending on the
   graph stage do not qualify.
2. Compatibility in `L` is an almost-everywhere identity on one system,
   not separate weak convergence at each depth.
3. The required return bound fixes `L` before sending `m` to infinity, as
   in R-158.  A character or observable chosen after `m` is moving leakage.
4. The noisy-parity model is mixing of all orders in ordinary time, so no
   compact factor is hidden in its nonzero essential channel.  Its failure
   of common graph provenance is stated explicitly.
5. A finite cellular stabilizer gives a legitimate isometric extension,
   but top response bias does not imply a nontrivial stabilizer or deep
   cocycle return.
6. This note proves an obstruction/transfer criterion.  It does not assume
   the missing remote multiplicative graph compatibility and does not claim
   that the general off-diagonal hierarchy already has a compact factor.

