# Hostile audit of R-790: adaptive Riesz means and the physical diagonal

## 0. Verdict

**PASS after two necessary scope repairs.**

The sparse binary Riesz lemma, superincreasing separation ledger, exact
endpoint tensor identity, equal-eigenvalue description of the invariant
sector and phase-diagonal continuity firewall are correct.  They give a
real reduction: after the endpoint operator has been fixed, one can choose
an arbitrarily sparse binary packet whose coherent tensor average converges
to the invariant sector.

The audit required two repairs before accepting the conditional closure.

1. Control of only the Riesz errors

   ```text
   L_d(P_d-P_inv)Xi
   ```

   does not license applying the unbounded diagonal reader to an infinite
   expansion of `P_inv Xi`.  The sufficient premise must also control finite
   bounded eigen-tensor truncation tails uniformly in `d`.  Equivalently one
   may assume a common licensed tensor subspace containing both the cyclic
   Riesz vectors and those truncations, with a uniform bound for every
   moving reader.  The corrected primary records this tail premise
   explicitly.
2. The adaptive packet is legal as a newly chosen post-cluster packet, but
   it is not automatically a replacement for the literal ternary packet
   carrying the frozen R-784/R-786 marked scalar.  A packet-replacement or
   origin bridge is still needed before the adaptive decay statement can be
   fed back into that upstream witness.  The corrected chronology now says
   so.

Consequently R-790 does not prove multiple mixing and does not construct a
graph-origin counterexample.  Its surviving open gate is the uniform
physical-diagonal transfer, together with the packet-replacement bridge if
one wants to apply it to the original marked hierarchy.

---

## 1. Sparse Riesz selection

Let `tau` be a finite maximal spectral control measure for the restriction
of `mathcal R` to the orthogonal complement of its fixed space.  It has no
atom at `1`.  If

```text
p_d(z)=product_(j<d)(1+z^(a_j))/2,
dnu_d=|p_d|^2dtau,
```

then the consecutive-block average of

```text
|(1+z^n)/2|^2=(1+Re z^n)/2
```

tends to `1/2` in `L1(nu_d)`.  Past any prescribed arithmetic threshold,
some `n` therefore contracts `||p_d||_(L2(tau))^2` by at least `3/4`.
Choosing that `n` as `a_d` proves geometric `L2(tau)` decay while allowing

```text
a_d>max(L_d,4 sum_(j<d)a_j).
```

Since every factor has modulus at most one, dominated convergence transfers
this to every vector spectral measure.  The fixed space is untouched.  A
weighted finite control measure for a countable Hilbert direct sum gives
the advertised common choice.  No mixing rate or spectral gap has been
smuggled into this argument.

The independent checker also exercises the mechanism on simultaneous
finite cyclic representations.  A common congruence class of
superincreasing exponents makes every nontrivial cyclic Fourier mode decay,
while the constant mode is fixed.

---

## 2. Arithmetic and tensor ledger

Superincrease implies unique binary subset sums.  If `j` is the newest
nonzero signed digit, then

```text
|sum_i epsilon_i a_i|
 >=a_j-sum_(i<j)a_i.                              (2.1)
```

This proves the uniform within-leaf endpoint gap.  For two independently
sampled addresses, a bounded same-role gap forces all sufficiently recent
digits to agree, and a bounded crossed gap forces them all to be
complementary.  Each condition has probability `O_L(2^(-d))`.  The primary
correctly makes this probabilistic statement rather than claiming
deterministic divergence for every distinct pair of infinite paths.

With `mathcal R=W tensor W^(-1)`, direct calculation gives

```text
(I tensor W^(C_d))mathcal R^x(F tensor G)
 =W^xF tensor W^(C_d-x)G.                         (2.2)
```

The binary generating identity

```text
2^(-d)sum_(x in X_d)mathcal R^x
 =product_(j<d)(I+mathcal R^(a_j))/2              (2.3)
```

then proves the endpoint tensor formula exactly.  The moving terminal
unitary preserves the norm of the noninvariant tensor error.  Thus the
obstruction occurs only when the physical multiplication reader is applied.

---

## 3. Why tensor convergence is not diagonal convergence

For orthonormal unimodular phases `p_s` and one fixed centered unimodular
function `h`, put

```text
z_s=p_s tensor conjugate(p_s)h,
Z_N=N^(-1)sum_(s<=N)z_s.
```

Then the `z_s` are orthonormal, so

```text
||Z_N||_2=N^(-1/2),
```

but physical multiplication gives

```text
Delta^*Z_N=h
```

for every `N`.  This remains an exact finite Walsh-group identity in the
checker.  It proves that convex weights, bounded factors and strong Hilbert
tensor convergence do not supply the missing diagonal continuity.  As the
primary stresses, this catalogue is a continuity firewall, not an orbit of
one payload and not a graph-origin counterexample.

There is a second purely functional-analytic firewall for the invariant
tail.  Let

```text
xi=(2^(-n))_(n>=1),
eta_N=(2^(-1),...,2^(-N),0,...).
```

On the dense algebraic domain `c_00+span{xi}`, the discontinuous functional
which vanishes on `c_00` and sends `xi` to one satisfies

```text
||xi-eta_N||_2->0,
ell(eta_N)=0,
ell(xi-eta_N)=1.                                  (3.1)
```

Hence killing every finite invariant truncation does not kill the full
invariant tensor without a tail estimate.  This is exactly the logical gap
repaired in the primary; it does not claim that the abstract functional is
the graph reader.

---

## 4. Correct conditional closure

The invariant space is

```text
Fix(W tensor W^(-1))
 =direct_sum_lambda E_lambda(W) tensor_2 E_lambda(W). (4.1)
```

The continuous spectral diagonal has product measure zero, so only common
atoms contribute.  Bounded eigenvectors are dense in each Koopman
eigenspace by truncating on the invariant sets `{|u|<=N}`.

For a bounded equal-eigenvalue simple tensor,

```text
W(uv)=lambda^2uv.
```

Intertwining sends `J(uv)` to a source eigenfunction.  Mixing leaves only
constants, and centering kills the `lambda^2=1` case.  Thus every finite
bounded invariant eigen-tensor sum is killed by every moving reader.

To pass to the full invariant projection, one must assume either:

```text
sup_d ||L_d:D_Xi->L2_0(mu)||<infinity,             (4.2)
```

on one licensed closed space `D_Xi` containing the Riesz errors, the full
invariant vector and chosen finite bounded eigen-tensor truncations; or,
for the fixed payload, both

```text
||L_d(P_d-P_inv)Xi||_2->0,
lim_N sup_d ||L_d(P_invXi-Z_N)||_2=0.              (4.3)
```

Under precisely this strengthened premise the conditional conclusion
`||b_d||_2->0` is valid.  Neither (4.2) nor (4.3) is currently known for the
actual graph-origin top channel.

---

## 5. Chronology and final scope

Once the original graph cluster `Q`, its relative-square joining and `W`
are fixed, the spectral `a_j` may be selected and each finite replica
catalogue may subsequently be placed beyond its offsets.  This makes a
new post-cluster adaptive packet noncircular.

It does not preserve R-784's ternary midpoint recursion, and it does not by
itself transfer the nonzero marked scalar carried by the literal
R-784/R-786 packet.  Thus “the adaptive packet exists” and “the original
bad barycenter may be replaced by it” are different assertions.  The
second is open.

The audited ledger is therefore:

```text
adaptive superincreasing Riesz convergence;                 PROVED
exact endpoint tensor factorization;                        PROVED
equal-eigenvalue invariant-sector description;              PROVED
tensor convergence implies physical-square convergence;     FALSE
error control alone licenses invariant projection;           FALSE
full error plus invariant-tail reader control closes b_d;    PROVED
adaptive packet automatically replaces literal bad packet;  FALSE
actual graph-origin diagonal transfer;                       OPEN.
```

No proof or counterexample to the full Rokhlin multiple-mixing problem is
claimed.
