# Hostile audit of R-807: the two-parameter append no-go is algebraically sound

## 0. Audit verdict

**PASS.**  The frozen R-807 report, checker, and manifest agree, and the
principal conclusions survive independent derivation.

The exact physical append is

```text
b_(u,v)=V^u/2[H_d(T-2u)+V^(v-u)H_d(T-2v)].         (0.1)
```

With `g=v-u` and `h=T-2u`, this is exactly

```text
V^u/2[H_d(h)+V^gH_d(h-2g)].                       (0.2)
```

Before the physical diagonal, the new two-leaf factor is

```text
(I tensor W^T)R^u(I+R^g)/2,
R=W tensor W^(-1).                                 (0.3)
```

Thus `h` is not a second independent Riesz exponent.  For a late inherited
ternary block, `3` divides `u`, `v`, and `g`; a primitive cube-root sector
of `R` sees both `R^u` and `R^g` as the identity.  The reported torsion
firewall is exact.

The energy ledgers are also correct.  For iid block configurations,

```text
E||[Z(u)+Z(v)]/2||^2
 =1/2 D+1/2||mu||^2,
D=E||Z||^2,                    mu=E Z.             (0.4)
```

For uniform ordered distinct pairs from an `N`-point alphabet,

```text
E_(u!=v)||[Z(u)+Z(v)]/2||^2
 =(N-2)/(2(N-1))D
   +N/(2(N-1))||mu||^2.                            (0.5)
```

Both are at least `||mu||^2`, and every fair selected-endpoint coupling has
the same Jensen lower bound.  No probability randomization can make the
current energy vanish while the full block barycenter remains marked.

Finally, the iid multi-block formula

```text
E_Z||B_Z||^2
 =sum_S 2^(-|S|)||F_S||^2                         (0.6)
```

is the exact Hoeffding/noise decomposition for arbitrary finite block
alphabets, not only for the binary example in the primary checker.  The
empty block-coordinate component is the full barycenter and retains
coefficient one.  Source centering does not remove that component unless
one assumes the desired current-energy conclusion.

R-807's scope is honest.  It proves an exact no-go for the proposed
two-parameter shortcut, not a graph-origin counterexample and not the
global theorem.  R-803 centered cofinal fusion and R-804 current-energy or
good-continuation gates remain open.

One nonmaterial checker defect was found.  Three `forbidden` strings in the
frozen primary checker contain a literal leading `+ ` before the ledger
arrow, so those negative scope guards would not detect a future verdict
flip.  The frozen report itself has the correct negative/open verdicts,
and the audit checker below tests them with corrected patterns.

The primary bundle is left unchanged, as required.

---

## 1. Frozen-bundle integrity

The audited primary hashes are

```text
d2e017f54b24a43f431ffc32140b4552ec78e1c3dc2f7b9b4a3f54954238da5c
  r807_two_parameter_arbitrary_block_append_attack.md

2384097a3a8189a7b1fcb93de7bed12408c378de4d5a738f56d74feadf66ece7
  verify_r807_two_parameter_arbitrary_block_append_attack.py

04e99ae7fe196bf5570fdcd8949c3bfcc133cc74f39f1f82df6dfd8c2a99676a
  two_parameter_arbitrary_block_append_r807.sha256
```

The primary manifest verifies all seven frozen dependencies.  No primary
file was edited during this audit.

---

## 2. Independent derivation of the physical recursion

Use the R-794 covariance

```text
Y_(s+q,t+q)=V^qY_(s,t)                             (2.1)
```

and define

```text
H_d(r)=1/N_d sum_(x in X_d)Y_(x,C_d-x+r).          (2.2)
```

For one block configuration of time `q`, the literal leaf average is

```text
1/N_d sum_xY_(x+q,C_d+T-x-q).
```

Subtract `q` from both endpoints inside (2.1).  The result is

```text
V^qH_d(T-2q).                                      (2.3)
```

Averaging (2.3) for `q=u,v` proves (0.1).  Since

```text
T-2v=(T-2u)-2(v-u)=h-2g,                           (2.4)
```

(0.2) follows.  No complement assumption is used.  If `v=T-u`, then
`h=g` and `T-2v=-g`, recovering the ordinary complement append.  Conversely
these two equalities force `v=T-u`.

The common factor `V^u` preserves norm but moves a fixed marked test.  The
primary report explicitly keeps phase persistence in the unrecentered
formula, so it does not lose the fixed-mark typing.

---

## 3. Independent endpoint-tensor and torsion check

For one prefix time `x` and block time `q`, exponent comparison gives

```text
W^(x+q) tensor W^(C_d+T-x-q)
 =(I tensor W^(C_d+T))R^(x+q).                    (3.1)
```

Average (3.1) over `x`, then over `q=u,v`:

```text
(I tensor W^(C_d+T))A_(X_d)(R)
 R^u(I+R^(v-u))/2.                                 (3.2)
```

All displayed unitary powers commute.  The later multiplication reader is
not moved across any factor.  Hence (3.2) is an exact pre-diagonal identity,
and only `g=v-u` indexes a new two-point Riesz factor.

If the block coordinates are all at least `ell>=1`, every configuration
time is divisible by `3^ell`.  Hence

```text
u=0 mod 3,                 v=0 mod 3,
g=v-u=0 mod 3.                                    (3.3)
```

On `Rxi=zeta xi`, `zeta^3=1`, equations (3.2)--(3.3) give

```text
R^u(I+R^g)/2 xi=xi.                                (3.4)
```

This certifies only the claimed spectral implication firewall.  The
primary correctly avoids promoting it to a nonzero physical graph witness.

---

## 4. Independent iid and without-replacement energies

Let `z_1,...,z_N` be arbitrary vectors in a real or complex Hilbert space,

```text
mu=1/N sum_i z_i,
D=1/N sum_i||z_i||^2.                              (4.1)
```

For independent uniform indices `I,J`,

```text
E Re<z_I,z_J>=||mu||^2.                            (4.2)
```

Expanding `||(z_I+z_J)/2||^2` proves (0.4).  Also

```text
D-||mu||^2=1/N sum_i||z_i-mu||^2>=0.               (4.3)
```

For ordered distinct indices,

```text
1/[N(N-1)] sum_(i!=j)Re<z_i,z_j>
 =[N||mu||^2-D]/(N-1).                             (4.4)
```

Substitution proves (0.5), and subtracting `||mu||^2` leaves

```text
(N-2)/(2(N-1))(D-||mu||^2)>=0.                    (4.5)
```

For an arbitrary dependent pair whose fair endpoint has the uniform law,
the pair barycenter has expectation `mu`; convexity of squared norm gives
the same lower bound.  This establishes every energy claim in Sections 0
and 4 of the primary report.

---

## 5. General finite-alphabet Hoeffding check

For one finite uniform block alphabet `Omega_i`, let `E_i` average its
coordinate.  The pair-sampling Gram operator is

```text
1/2 I+1/2 E_i.                                     (5.1)
```

Indeed, two selector bits agree with probability `1/2`, producing the
diagonal law, and differ with probability `1/2`, producing two independent
uniform endpoints.  Operator (5.1) has eigenvalue one on functions constant
in block `i` and eigenvalue `1/2` on its centered subspace.

Across independent blocks, tensoring (5.1) acts on the Hoeffding component
`F_S` by `2^(-|S|)`.  Orthogonality of the components gives (0.6).  This
argument works for Hilbert-valued `F` and arbitrary finite alphabet sizes.

The audit checker independently enumerates a nonbinary product alphabet
`2 times 3 times 2`, constructs every Hoeffding component by
inclusion--exclusion, and verifies (0.6) exactly over the rationals.

---

## 6. Scope and remaining gates

The independent audit supports the frozen ledger:

```text
exact arbitrary-pair physical recursion;                         PASS
endpoint tensor factorization with one new gap;                  PASS
late ternary cube-root torsion firewall;                         PASS
iid energy identity;                                             PASS
ordered-distinct energy identity;                                PASS
Jensen for every fair endpoint law;                              PASS
general finite-alphabet Hoeffding identity;                       PASS

h gives a second independent Riesz contraction;                  FALSE
source centering removes the block-coordinate barycenter;        FALSE
R-799 decay gives current physical subcube decay;                 OPEN
two-parameter append closes marked persistence;                   NO

G_centered-four-row-cofinal-Fejer-fusion;                         OPEN R-803
G_block-subcube-current-energy-release;                           OPEN R-804
G_complement-block-good-continuation;                             OPEN R-804

global theorem;                                                   OPEN.
```

The audit proves no universal multiple-mixing theorem and constructs no
literal graph-origin counterexample.
