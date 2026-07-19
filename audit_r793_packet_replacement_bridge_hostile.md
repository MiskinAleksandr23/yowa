# Hostile audit of R-793: generalized recursion and packet replacement

## 0. Verdict

**PASS without repair.**

The arbitrary-weight complement recursion, its parity ledger, the two
functional payload shifts, the marked-source shifts, complement matching
counts and the packet-replacement quantifier audit are correct.  In
particular, R-793 makes a useful positive correction to the preceding
discussion: replacing ternary powers by adaptive superincreasing weights
does **not** destroy midpoint recursion.  It changes the second child
payload shift from the special ternary value `3^(d-1)` to

```text
s_d-2s_(d-1).                                      (0.1)
```

Under the R-790 growth condition this shift is positive and escapes.

The report also keeps the essential negative scope.  Algebraic
admissibility of a new packet is not persistence of the marked scalar on
that packet.  The original marked scalar is attached to a completed
hierarchy, matching, physical gap table, response weights, payload, mark,
readers and nested limit order.  R-790 chooses its spectral weights only
after the endpoint operator is fixed.  Neither statement licenses swapping
the inherited packet for the adaptive one.

Three scope qualifications were checked explicitly.

1. Newest-digit domination gives the R-786 separation only with its stated
   quantifiers: uniform within/cross-endpoint escape and almost-sure or
   in-probability same-role escape for independent paths.  Two distinct
   infinite paths which differ only finitely often need not separate.
2. Equal complement cardinalities, unique gaps and the same formal
   `P_d^(-1/2)` normalization do not identify any old physical coefficient
   with a new one.
3. The odd/even continuation example is a quantifier firewall.  It is not
   asserted to be the persistence law of the actual compiler or a
   dynamical counterexample.

No packet-replacement bridge, physical-diagonal release, proof of multiple
mixing or counterexample is obtained.

---

## 1. Complement recursion and parity

Let

```text
C_d=sum_(j<d)s_j,
epsilon_d=C_d mod 2,
M_d=(C_d-epsilon_d)/2,
K_d={M_d-x:x in W_(d-1)}.                         (1.1)
```

For positive superincreasing weights, binary subset sums are unique and

```text
W_d=W_(d-1) disjoint_union (W_(d-1)+s_(d-1)).     (1.2)
```

Since

```text
M_(d+1)-M_d
 =(s_d+epsilon_d-epsilon_(d+1))/2=:a_d,           (1.3)
```

the numerator is even and

```text
b_d=a_d-s_(d-1),
K_(d+1)=(K_d+a_d) disjoint_union (K_d+b_d).        (1.4)
```

This proof uses only subset-sum uniqueness and parity; positivity of `b_d`
is not needed for the identity.  The exact parity cases in the primary are
correct.  The two children of `(x,C_d-x)` are

```text
(x,C_d+s_d-x),
(x+s_(d-1),C_d+s_d-s_(d-1)-x).                   (1.5)
```

Thus the zero child retains its first endpoint, while the one child moves
both.  The complete endpoint pair changes on either branch.

Under

```text
s_d>4sum_(j<d)s_j,
```

one has

```text
s_d-2s_(d-1)>2s_(d-1)->infinity.                  (1.6)
```

Therefore both new payload translations escape.  No fixed parity pattern
for the `s_j` is required.

---

## 2. Functional and marked shifts

For

```text
A_k^r(xi)=Delta^*(U^(-k) tensor U^(k+r))xi,
```

applying a common `U^(-c)` shift to the product shows exactly

```text
A_(k+c)^r'(xi)
 =U^(-c)A_k^r((I tensor U^(2c+r'-r))xi).          (2.1)
```

The parity relation (1.3) then gives

```text
2a_d+epsilon_(d+1)-epsilon_d=s_d,
2b_d+epsilon_(d+1)-epsilon_d=s_d-2s_(d-1).        (2.2)
```

These are the claimed child payload shifts.  Covariance `QU=VQ` and the
centered-square equivariance transfer (2.1) to the response recursion.

The marked gauges also check exactly.  Since

```text
M_(d+1)=M_d+a_d,
a_d-b_d=s_(d-1),                                  (2.3)
```

the first branch resets the mark to `V^(-M_d)m`, and the second reads it at

```text
V^(-(M_d+s_(d-1)))m.                              (2.4)
```

The independent checker verifies these identities for a multi-term projective
payload (two nontrivial terms) on finite cyclic models,
including all cross terms in
the complete square.  The rerooted leaf identity is likewise independent
of the particular weights.

---

## 3. Exact separation and matching scope

At depth `d`, the oriented starts use only the first `d-1` digits.  Put

```text
R_d=sum_(j<d-1)s_j,
gamma_d=s_(d-1)-R_d.                             (3.1)
```

For every address `x`, newest-digit domination gives

```text
C_d-2x>=gamma_d.                                  (3.2)
```

For two starts `x,y`, the two crossed start/end gaps obey

```text
C_d-x-y>=gamma_d.                                 (3.3)
```

If `J` is their newest differing digit, then

```text
|x-y|>=s_J-sum_(i<J)s_i.                          (3.4)
```

Equations (3.2)--(3.4) are all six pairwise gaps among
`x,C_d-x,y,C_d-y`.  For two independent paths, `J->infinity` almost surely.
For every fixed `L`, a same-role gap of size at most `L` forces agreement
of every digit above the last scale whose domination margin is at most
`L`; its pair probability is `O_L(2^(-(d-1)))`.  This is exactly the
probabilistic separation used by R-786/R-788.

There are `N_d=2^d` words and `J_d=2^(d-1)` complement edges.  Their
oriented gaps

```text
g_x=C_d-2x
```

are positive and distinct.  Hence the formal ledger

```text
P_d=binom(N_d,2),
alpha_d=P_d^(-1/2)                                (3.5)
```

is unchanged.  This statement is purely combinatorial.  The primary
correctly refuses the invalid next arrow from (3.5) to equality of the old
and new response coefficients, since the physical times, gap fibers,
readers and weights are part of those coefficients.

---

## 4. Chronology and the quantifier firewall

The upstream chronology audit agrees with the frozen reports.

- R-730 recursively chooses one actual hierarchy row after its current
  finite catalogue and avoidance thresholds are fixed.  It gives an
  admissible continuation, not a response lower bound on every cofinal
  choice of scale.
- R-774's thin scalar is attached to its selected matching, exact gap
  multiplicities and gap-dependent response coefficient.
- R-776 assumes persistent-child compatibility and hereditary
  nonresonance for the typed hierarchy; it does not prove those identities
  after arbitrary spectral replacement.
- By R-781/R-784/R-786, the payload, mark, cluster, readers, tails and
  literal persistent barycenter are already frozen when the endpoint packet
  is read.

Thus the valid statements have the dependency pattern

```text
exists (S_0,D_0,Q_0): Persist(S_0,D_0,Q_0),

for each fixed W_0 and lower-bound schedule
exists S_1: Riesz(S_1,W_0).                       (4.1)
```

They do not imply

```text
exists S,D: Persist(S,D,Q_0) and Riesz(S,W_0).     (4.2)
```

The stagewise version needs an intersection between the Riesz-good scales
and persistence-compatible scales.  Cofinality or nonemptiness of the two
sets separately is insufficient.  At the formal atom `lambda=-1`, odd
spacers kill the Riesz mode exactly while even spacers preserve it exactly;
an independent persistence rule supported on the even class is disjoint
from the Riesz-good class.  Both classes admit arbitrarily large
superincreasing continuations.  This proves only the logical quantifier
failure, which is precisely how the primary scopes it.

The fixed-countable-direct-sum clause of R-790 cannot absorb a channel which
is selected only after rebuilding the hierarchy, unless a previsible
countable catalogue and a persistence transport theorem are first supplied.
That extra uniformity is not present upstream.

---

## 5. Final audited ledger

```text
arbitrary positive superincreasing weights
 -> exact complement/midpoint recursion;                     VERIFIED

arbitrary parity pattern
 -> integer child shifts with ledger (2.2);                   VERIFIED

R-790 strong growth
 -> both payload shifts escape;                               VERIFIED

new weights
 -> R-786 separation in its a.s./in-probability scope;        VERIFIED

new weights
 -> same complement counts and formal alpha_d;                VERIFIED

formal counts
 -> transport of inherited readers/coefficients;              FALSE

two separate existential packet choices
 -> one packet satisfying persistence and Riesz decay;        NO ARROW

adaptive replacement of the inherited packet;                 OPEN
uniform physical-diagonal/invariant-tail transfer;             OPEN.
```

R-793 is therefore a sound reduction of the first R-790 gate, not its
solution.  No proof or counterexample to the full Rokhlin problem is
claimed.
