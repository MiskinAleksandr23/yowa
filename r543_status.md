# R-543 verification status

Status: `completed/registered`.

Repository-root verification command:

```text
python3 math/rokhlin/verify_r543_simultaneous_norm.py
```

Result: exit code zero; 76 output lines; all exact assertions and the
centered `q=3` six-flattening checks passed.

SHA-256 ledger:

```text
17d888346d7109cbe9731f8159494ce54d78e5e4f317c69b82e2fb3ba36062b2  simultaneous_cochannel_norm_r543.md
a4396577a0f8f296d1f64eceab2ba5d6ca2edde5a804348b0bdba8072b0b558a  verify_r543_simultaneous_norm.py
a64101b8a20ae8404c1a350da98a4264391b10bbd16ca3865a8aede34d8c4d36  verifier stdout
ec9e9219180a13770e70a972ab9909f24b4d930c6ad3b3123a528a79158758a6  registry.md after R-543 registration
9e67f6c9a463f07198bed5bb9b57e3f9d1ca19068eeae70806fe567893f66050  RESERVATIONS.md after R-543 completion
```

Normalization audit:

```text
P_n=n^-2 1_(sum x_a=0),               ||P_n||_2^2=n;
P_n^top=P_n-u^(tensor 6),              ||P_n^top||_2^2=n-1;
each physical flattening of P_n^top:   n-1 singular values equal to 1;
fixed-group empty-role flattening:     one singular value sqrt(n-1).
```

Therefore `pi(P_n^top)=n-1` before the fixed-group realignment and
`pi(RP_n^top)=sqrt(n-1)` afterwards.  The six-variable parity core
satisfies structural level (B): proper marginals, recursive proper slabs,
common-word cochannels, and axis-line low-cell support.  Its algebraic
padding into the fifteen C/D/E occurrence slots is not proved to lie in the
full degree-fifteen physical subspace `S_Q`; it is a fixed-group norm
stress, not a counterexample to the transported physical quotient.  No
version is claimed to satisfy actual one-transformation off-diagonal level
(C).

The quotient audit uses the standard restriction/annihilator identity

```text
pi_(S,Q)(W)
 =sup_(C in S, epsilon_Q(C)<=1)|<C,W>|
 =inf_(V in S^perp)pi_Q(W+V),
```

valid in the finite-dimensional address compression.  Transporting both
`S` and `Q` by one global occurrence permutation is isometric; no claim is
made for the row/column-dependent sum of differently transported branches.
