# Hostile audit of R-794: direct adaptive physical averaging

## 0. Verdict

**PASS without primary repair.**

The binary recursion, the one-orbit representation, the relative-square
norm identity and both mean-ergodic projections are correctly typed.  The
tail selection in the conditional closure is valid and requires no rate.
The positive pairwise-independent stress is also exact: its kernel is a
probability kernel, every pair of complete processes is product, the
relative-square payload is `F=p tensor conjugate(p), G=F`, and its physical
centered-square norm is the claimed positive constant.

The scope caveat is binding.  The stress is an invariant PI joining of
three Bernoulli copies, not a WOT cluster of pairwise-separated graphs of
one transformation.  It disproves an abstract post-`Q` Cesaro-zero lemma;
it does not disprove the still-possible cancellation forced by literal
same-row graph provenance.  R-794 therefore gives a correct conditional
route and a sharp new gate,

```text
G_direct-adaptive-relative-square-invariant-release,
```

but neither a proof nor a counterexample to universal multiple mixing.

---

## 1. Child recursion and the fixed-orbit reader

For one polarized term write

```text
Y_(s,t)=P_0 J[(W^sF)(W^tG)].                       (1.1)
```

Intertwining and invariance of the mean give the exact covariance

```text
Y_(s+a,t+a)=V^aY_(s,t).                             (1.2)
```

After appending `a`, the zero child at address `x` is

```text
Y_(x,C_d-x+a),
```

whereas the one child is

```text
Y_(x+a,C_d-x)=V^aY_(x,C_d-x-a).                    (1.3)
```

Thus

```text
b_(d+1)(a)=1/2[H_d(a)+V^aH_d(-a)].                 (1.4)
```

No sign or endpoint reversal is missing.  Expanding the norm, using that
`V^a` is unitary, gives exactly

```text
4||b_(d+1)(a)||^2
 =||H_d(a)||^2+||H_d(-a)||^2
  +2 Re <H_d(a),V^aH_d(-a)>.                       (1.5)
```

For the orbit formula set

```text
A_x=W^xF,               B_x=W^(C_d-x)G.
```

Then direct expansion of (1.4) is

```text
b_(d+1)(a)
 =1/(2N_d) P_0J sum_x
   [A_x W^aB_x+B_x W^aA_x].                        (1.6)
```

Consequently the primary choices

```text
Psi_d=((B_x,A_x))_x,

K_d((u_x,v_x)_x)
 =1/(2N_d)P_0J sum_x[A_xu_x+B_xv_x]                (1.7)
```

give `b_(d+1)(a)=K_d mathcal W^aPsi_d`.  Multiplication by each fixed
`A_x,B_x in L_infinity`, conditional expectation `J`, centering `P_0` and
the finite sum are bounded on `L2`.  No uniform-in-`d` bound is asserted or
needed: `d` and its finite catalogue are frozen before the new exponent is
averaged.

The same calculation handles a finite projective/polarized sum by adding
finite direct-sum lanes and putting its fixed coefficients into `K_d`.
All cross terms reappear when the output norm is expanded.

---

## 2. Relative-square norm identity

Let

```text
rho(dz,dA)=mu(dz)rho_z(dA),

eta(dA,dA')=int rho_z(dA)rho_z(dA')dmu(z),
m=rho_A tensor rho_A.                                (2.1)
```

For complex bounded `h`, conditional independence of the two endpoint
copies over `z` gives

```text
int h(A)conjugate(h(A'))deta=||Jh||_2^2.             (2.2)
```

The product integral is

```text
int h(A)conjugate(h(A'))dm
 =|int h drho_A|^2
 =|int Jh dmu|^2.                                   (2.3)
```

Subtracting (2.3) from (2.2) proves

```text
||P_0Jh||_2^2
 =int h(A)conjugate(h(A'))deta
  -int h(A)conjugate(h(A'))dm.                      (2.4)
```

This checks both the sign and the placement of the conjugate.

For

```text
h_a=1/(2N_d)sum_i K_i W^aH_i,
```

the `(i,j)` term in `h_a(A)conjugate(h_a(A'))` is

```text
D_(i,j) widehat W^a E_(i,j),

D_(i,j)=K_i(A)conjugate(K_j(A')),
E_(i,j)=H_i(A)conjugate(H_j(A')).                   (2.5)
```

Both `eta` and `m` are invariant under
`widehat W=W times W`.  Since `D_(i,j),E_(i,j)` are bounded, the ordinary
mean ergodic theorem may be paired with `D_(i,j)` separately in
`L2(eta)` and `L2(m)`.  This yields

```text
E_d^inv
 =1/(4N_d^2)sum_(i,j)
  [int D_(i,j)P_eta E_(i,j)deta
   -int D_(i,j)P_m E_(i,j)dm].                     (2.6)
```

The audit's exact finite complex model independently reproduces (2.6) on
a nontrivial two-point extension of a cyclic source.  In particular the
formula is not an artifact of taking `eta` to be the diagonal or of using
only real functions.

The two projections in (2.6) cannot be identified.  Even if both invariant
sigma algebras are trivial,

```text
P_eta E=int E deta,       P_m E=int E dm,
```

and these constants, as well as the corresponding `D` integrals, are taken
under different measures.  Only the complete difference is forced to be
real and nonnegative by its origin as a Cesaro average of squared norms;
individual summands may be complex or have either sign.

---

## 3. Conditional closure and the tail quantifier

Assume `E_d^inv=0` for the complete finite catalogue at the current stage.
Put

```text
u_a=||b_(d+1)(a)||_2^2>=0.
```

Equation (2.6) says

```text
lim_(M->infinity) M^(-1)sum_(a=1)^M u_a=0.          (3.1)
```

For every `L` and `epsilon>0` there must be an `a>L` with
`u_a<epsilon^2`.  Otherwise `u_a>=epsilon^2` on that entire tail, forcing
the liminf in (3.1) to be at least `epsilon^2`.  Thus one may impose

```text
a>max(L_d,4sum_(j<d)a_j)                            (3.2)
```

before selecting the small term.  No density of good exponents, spectral
gap or convergence rate is used.

Repeating this argument is legitimate under precisely the primary's
recursive premise: `E_d^inv=0` for each finite catalogue actually reached
after the earlier choices.  This premise is not proved in R-794.  The
proposition is conditional rather than circular.

The R-787 component lemma does not fill the premise.  It removes endpoint
ergodic-component labels only after all relevant pair products are known.
The difference between `eta` and `m` in (2.6) is the missing
relative-square/full-top product itself.

---

## 4. Exact typing of the PI stress

Let the source be the iid fair sign lanes `(epsilon_t,h_t)` and define

```text
r_t=alpha epsilon_t sqrt(1+delta h_t),
0<delta<1,       alpha sqrt(1+delta)<1.             (4.1)
```

For `a,c in {+-1}`,

```text
kappa_t(a,c|z)=1/4(1+ac r_t).                       (4.2)
```

Because `|r_t|<1`, all four values are positive and sum to one.  Summing
over either sign gives `1/2`, so both `A_t` and `C_t` are conditionally fair.
Taking the kernels independently over `t` produces an invariant joining.

The whole source process is independent of each remote process: the
conditional law of `(A_t)_t`, and separately of `(C_t)_t`, is the fixed iid
fair law.  To check the remaining remote pair, take finite Walsh characters
`A_I C_J`.  If `I` differs from `J`, an unmatched conditionally fair sign
kills the expectation.  If `I=J=K` is nonempty, then

```text
E[A_K C_K|z]=product_(t in K)r_t,
```

whose source expectation is zero because it contains the product of the
distinct centered independent signs `epsilon_t`.  Hence the complete
`A`- and `C`-processes are independent.  The joining is positive and
pairwise product, while its conditional triple structure is nontrivial.

On the grouped remote pair put `p=A_0C_0`.  For `a!=0`,

```text
q_(0,a)=Q[p(U^ap)]=r_0r_a.                          (4.3)
```

Now take the relative square of the source--grouped-remote joining.  With
two conditionally independent grouped endpoints `x,x'`, set

```text
F(x,x')=p(x)conjugate(p(x')),       G=F.            (4.4)
```

Then, including all conjugations,

```text
J[(W^sF)(W^tG)]
 =Q[p_s p_t] conjugate(Q[p_s p_t])
 =|Q[p_s p_t]|^2.                                  (4.5)
```

Thus

```text
Y_(s,t)=P_0J[(W^sF)(W^tG)]=S(q_(s,t)).              (4.6)
```

This is exactly the Section 1 endpoint type.  It is not an identification
of the amplitude `q` with its relative square.

For `a!=0`, squaring (4.3) deletes the `epsilon` signs and gives

```text
Y_(0,a)
 =alpha^4[delta(h_0+h_a)+delta^2h_0h_a].            (4.7)
```

The three characters are centered and orthonormal, so

```text
||Y_(0,a)||_2^2=alpha^8(2delta^2+delta^4)>0.         (4.8)
```

Because `p` is a real sign, `Q[p^2]=1` and the depth-zero response vanishes.
Symmetry gives `Y_(a,0)=Y_(0,a)`, hence the first two-leaf packet equals
the nonzero vector in (4.7) for every positive `a`.

The independent checker enumerates an exact rational instance of the full
two-time source/remote probability table.  It verifies positivity, all
three pair-product marginals, nontrivial triple dependence, (4.5), and
(4.8), rather than checking only the final polynomial.

---

## 5. Graph-origin firewall and final ledger

The stress satisfies the abstract properties explicitly claimed:

* a mixing Bernoulli source;
* positive invariant conditional kernels;
* three pairwise-product process marginals;
* fixed bounded full-top `p` and correctly typed relative-square `F,G`;
* a positive physical Cesaro invariant.

It does not supply the missing chronology.  The three roles are jointly
sampled from an invariant PI kernel.  They are not exhibited as

```text
(z,T^(s_n)z,T^(t_n)z)
```

along one pairwise-separated sequence of powers of one transformation, and
their conditional reader is not obtained as the corresponding graph WOT
limit.  In fact the chosen Bernoulli source is mixing of all orders, so its
own pairwise-separated graph limits are product; the nonproduct PI joining
cannot be such a graph limit of that source.

Accordingly the stress proves only that mixing, positivity, pairwise
independence and full-top typing do not force (2.6) to vanish at the
abstract joining level.  Literal same-row graph provenance may impose an
additional identity, which is exactly the open R-794 gate.

```text
binary recursion and covariance;                              VERIFIED

fixed-depth one-orbit physical reader;                        VERIFIED

relative-square minus product norm identity;                  VERIFIED

separate eta/m mean-ergodic projections;                      VERIFIED

E_d^inv=0 on every reached catalogue
 -> arbitrarily large superincreasing contraction choices;    VERIFIED

positive pairwise-independent PI full-top data
 -> E_d^inv=0;                                                 FALSE

PI stress
 -> pairwise-separated same-T graph cluster;                  NO

literal same-row graph provenance
 -> cancellation of E_d^inv;                                  OPEN

universal multiple-mixing theorem or graph-origin
counterexample;                                                NOT CLAIMED
```

No primary file was modified by this audit.

