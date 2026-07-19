# R674 — finite matrix clocks and the role-collision obstruction

Status: completed/frozen narrow no-go branch.  This branch tests an exact
finite-dimensional homogenization and records its first literal failure.
It makes no order descent claim.

## 1. Exact ordered clock identity

Fix r at least 3 and bounded real readers f_0,...,f_(r-1), with |f_j| at
most one.  Put

    H = C^r tensor (C^2)^(tensor r)

and let e_j be the clock basis, with subscripts modulo r.  On the j-th
qubit define the reflection

    R_j(x) = [[f_j(x), sqrt(1-f_j(x)^2)],
              [sqrt(1-f_j(x)^2), -f_j(x)]].

It acts trivially on all other qubits.  Define one fixed matrix-valued
observable U by

    U(x)(e_j tensor xi) = e_(j+1) tensor R_j(x)xi.        (1.1)

Every U(x) is unitary.  If Omega is the all-zero qubit vector, then for
arbitrary points x_0,...,x_(r-1),

    <e_0 tensor Omega,
      U(x_(r-1)) ... U(x_0)e_0 tensor Omega>
       = product_(j<r) f_j(x_j).                         (1.2)

Indeed the clock follows the unique path 0,1,...,r-1,0 and the r
reflections act on distinct qubits.  Thus (1.2) is an exact all-r formula,
not a limiting identity.

For sign readers there is a smaller real orthogonal version on C^r.  With
D(x)=diag(f_0(x),...,f_(r-1)(x)) and S e_j=e_(j+1), put

    V(x)=S D(x).

Then for every length ell,

    V(x_(ell-1)) ... V(x_0)e_a
      = product_(k<ell) f_(a+k mod r)(x_k) e_(a+ell mod r),       (1.3)

and (1.2) follows at ell=r.

## 2. First literal collision failure

The clock remembers the role.  If positions p and q in two encoded rows
refer to the same physical point z, their scalar product contains

    f_p(z) f_q(z),                                      (2.1)

not a square of one common sign unless p=q or the two readers happen to
coincide.  In the small sign model,

    V(z)^2 e_j = f_j(z) f_(j+1)(z)e_(j+2),              (2.2)
    V(z)^r = product_(j<r) f_j(z) I.                    (2.3)

Thus V(z)^2 is not I in general.  Exact ordered-word isolation has merely
stored the original role type in a finite clock; it has not licensed the
scalar cancellation used by a homogeneous sign.

Taking adjoints gives V(z)^*V(z)=I, but this cancels only an adjacent
oppositely oriented occurrence with the same clock edge.  Shared cells in
different grid axes generally carry different role addresses, and moving
the two factors next to one another is an unlicensed noncommutative
reordering.  This is the matrix form of the R373 role-address lock.

## 3. Involution test: cancellation loses the typed order

There is a complementary exact construction.  Let Gamma_0,...,Gamma_(r-1)
be self-adjoint Clifford generators and, for sign readers, set

    W(x)=r^(-1/2) sum_(j<r) f_j(x) Gamma_j.              (3.1)

Then W(x)^2=I, so an adjacent repeated point cancels.  However the oriented
top-grade Clifford coefficient (equivalently, the corresponding
Hilbert--Schmidt projection in a faithful matrix model) of

    W(x_(r-1)) ... W(x_0)

is

    r^(-r/2) det [ f_j(x_k) ]_(k,j<r),                  (3.2)

up to the fixed orientation convention.  It is the alternating sum over
all r! role assignments, not the desired diagonal monomial alone.  It can
vanish identically when two readers coincide even though the diagonal
product is nonzero.  Hence the first two exact constructions expose a
tradeoff:

    ordered typed isolation  versus  pointwise involutive cancellation.

No claim is made yet that every possible involutive encoding must obey this
tradeoff.

## 4. Scalarization and mixing-extension test

Formula (1.2) is a contraction of matrix indices shared across the ordered
list of factors.  It is not a correlation of one scalar reader under powers
of T.

The most direct scalar clock adjoins k in Z/rZ and advances k to k+1.
This is not mixing: for omega=exp(2 pi i/r), the function h(k)=omega^k
satisfies h(k+1)=omega h(k), so

    |<h, h o R^n>|=1                                   (4.1)

for every n.  Replacing the deterministic clock by an irreducible
aperiodic finite Markov clock restores mixing, but at separated observation
times its states become independent and the exact ordered bond contraction
disappears.

R141, with the signed formulas independently audited in R143, already
solves scalar homogenization by a different device: a mixing cyclic root of
a finite Cartesian power, coefficient isolation using all lower mixing
orders, and a Bernoulli sign lift.  It retains arbitrary signed separation
and every lower order.  Therefore the matrix clock is not a new
homogenization theorem; at this checkpoint it is an exact finite
repackaging of role typing.  Any continuation must obtain a collision
identity unavailable in R141/R143 and not forbidden by the finite
role-address lock of R373.

## 5. Current disposition

The simplest mechanism is falsified as an order-descent route:

* the unitary clock gives the exact desired ordered product but does not
  cancel different roles at one physical site;
* the Clifford involution cancels a repeated site but antisymmetrizes the
  typed word;
* a deterministic scalar clock introduces a nonmixing finite factor;
* the known mixing scalarization is precisely R141/R143.

This disposition is deliberately mechanism-specific: no universal
impossibility theorem for all finite-dimensional matrix encodings,
nonlinear dilations, or system-dependent observables is proved.

The accompanying checker verifies (1.2)--(1.3), (2.2)--(2.3), (3.1)--(3.2),
and the finite-clock eigenfunction for several values of r.
