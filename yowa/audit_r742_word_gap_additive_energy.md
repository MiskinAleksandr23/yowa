# Independent hostile audit of R-742

## 0. Verdict

**ACCEPT.**  The frozen R-742 strict digit-class deficit, recursive
additive-energy bound, bounded-density spectral estimate, and Bernoulli
self-generated moving-test calculation are correct.  Its origin and endpoint
firewalls are also correctly stated.

The exact accepted conclusion is

```text
F_d=sqrt(N_d)A_d^*f,
d sigma_f=rho_f dm,             0<=rho_f<=L
 -> ||A_dF_d||_2^2<=L(1-1/r+1/r^2)^d.               (0.1)
```

This theorem does not require the moving family `(F_d)` to be uniformly
Rajchman.  It uses the stronger algebraic matching between the forward word
average and its reverse polynomial.  It does not apply to the nonlinear
R-445 response unless an additional origin theorem supplies that matching
and a fixed bounded spectral-density span.

One reading is worth making explicit.  In the Bernoulli case, “equality”
means

```text
||A_dF_d||_2^2=E_d/N_d^3.                            (0.2)
```

It does not claim that the universal upper bound
`E_d/N_d^3<=theta_r^d` is sharp for every row.  The frozen report states the
distinction correctly in Section 3.1.

No multiple-mixing theorem and no dynamical counterexample is proved.

---

## 1. Frozen inputs

The audited primary files are frozen at

```text
aceb415794653b4d3bc323be83a8f67c32a4c46f06eb49074e0a58636b42bfbf
  word_gap_additive_energy_r742.md

0a123d714020a099decac6635e49139415f23c4af5fddb0ee429110453a82938
  verify_r742_word_gap_additive_energy.py

9638765f765f20d3538acd3ba79781ded0a74d4666a4de837dea541ff3c386e5
  word_gap_additive_energy_r742.sha256
```

The primary manifest and checker pass.  The independent checker pins and
verifies the frozen R-730 and R-736 primary/audit manifests as well.  This
audit does not modify any primary file.

---

## 2. Why a nonzero digit class has at most `r-1` edges

For an oriented digit edge `e=(a,b)`, let

```text
Delta_e(m)=p_b(m)-p_a(m).                            (2.1)
```

R-730 thins the row so that two edges are equivalent precisely when their
gap difference is eventually constant.  Its partial-matching lemma says
that one class uses each initial role and each terminal role at most once.

If a class `C` had `r` elements, it would therefore be the graph of a
permutation `sigma` of all roles.  Relative to one representative gap
`delta(m)`, there are fixed integers `c_a` such that on one common tail

```text
p_(sigma(a))(m)-p_a(m)=delta(m)+c_a.                 (2.2)
```

Summing over `a` cancels the left side exactly:

```text
sum_a[p_(sigma(a))-p_a]=0.                           (2.3)
```

Hence

```text
r delta(m)+sum_a c_a=0,                              (2.4)
```

so `delta` and every gap in `C` are eventually constant.  Row separation
forces every such edge to be a loop.  Thus `sigma` is the identity and `C`
is the zero class of the `r` loops.  Every nonzero class has size at most
`r-1`.

The integer divisibility in (2.4) causes no issue: the equality already
holds for the integer-valued representative on the tail, so the fixed sum
of offsets is automatically divisible by `r`.

The hostile checker verifies the permutation telescoping symbolically and
also tests affine separated rows with nontrivial constant offsets inside
their gap classes.  The proof does not assume an arithmetic-progression row.

---

## 3. Support separation and the energy constant

Let `G_(j-1)` be the finite lower word-gap support and let

```text
B_(j-1)=max_(g,h in G_(j-1))|g-h|.                  (3.1)
```

R-730 chooses `m_j` so that gaps belonging to distinct top equivalence
classes differ by more than `B_(j-1)`.  If two translated lower supports
overlapped, there would be edges `e,f` in distinct classes and lower gaps
`a,b` with

```text
Delta_e(m_j)+a=Delta_f(m_j)+b,
|Delta_e(m_j)-Delta_f(m_j)|=|b-a|<=B_(j-1),          (3.2)
```

a contradiction.  Therefore the class contributions are orthogonal in
`ell2(Z)`.

Writing `T_h` for translation on the gap-count sequence,

```text
M_j=sum_C sum_(e in C)T_(Delta_e(m_j))M_(j-1).       (3.3)
```

For a class of size `k_C`, Cauchy--Schwarz gives

```text
||sum_(e in C)T_(Delta_e)M_(j-1)||_2^2
 <=k_C sum_(e in C)||M_(j-1)||_2^2
 =k_C^2 E_(j-1).                                    (3.4)
```

Same-class translates need not have disjoint support; (3.4), not a false
digitwise uniqueness statement, is exactly what handles their constant
offsets.

The zero class has size `r`.  The other `r^2-r` oriented edges lie in
classes of size at most `r-1`, so

```text
sum_C k_C^2
 <=r^2+(r-1)sum_(C nonzero)k_C
 =r^2+(r-1)(r^2-r)
 =r^3-r^2+r.                                        (3.5)
```

Consequently

```text
E_j<= (r^3-r^2+r)E_(j-1),
E_d<= (r^3-r^2+r)^d.                                (3.6)
```

Since `N_d=r^d`, division by `N_d^3` gives

```text
E_d/N_d^3
 <=[(r^3-r^2+r)/r^3]^d
 =(1-1/r+1/r^2)^d.                                  (3.7)
```

The checker reconstructs this recursion on separated affine rows.  It
groups top gaps by their moving slope, permits different fixed offsets
inside one class, verifies disjoint support across classes, and compares the
recursive count with direct word-gap enumeration.  Thus it tests the part of
the proof not exercised by a purely mixed-radix example.

---

## 4. Spectral and Parseval normalization

Use

```text
A_d=N_d^(-1)sum_u U^(s_u),
F_d=sqrt(N_d)A_d^*f
   =N_d^(-1/2)sum_v U^(-s_v)f.                      (4.1)
```

Their product is

```text
A_dF_d
 =N_d^(-3/2)sum_(u,v)U^(s_u-s_v)f
 =N_d^(-3/2)sum_g M_d(g)U^(-g)f.                   (4.2)
```

The three powers of `N_d^(-1/2)` in (4.2) are essential: two arise from
the two word sums after combining `A_d` with `F_d`, while the resulting
coefficient is squared in the norm.  If

```text
d sigma_f=rho_f dm,             0<=rho_f<=L,         (4.3)
```

then

```text
||A_dF_d||_2^2
 =int |N_d^(-3/2)sum_gM_d(g)z^(-g)|^2 rho_f dm
 <=L N_d^(-3)sum_gM_d(g)^2.                         (4.4)
```

Parseval introduces no extra `2pi` factor because `m` is normalized Haar
measure.  Combining (4.4) with (3.7) proves the theorem.

The audit checker independently evaluates (4.4) for a nonconstant positive
trigonometric spectral density, as well as for Haar density.  In the latter
case the monomials are orthogonal and Parseval is equality.

---

## 5. Bernoulli equality and the moving-lag sign

For the two-sided Bernoulli shift and coordinate sign `f=x_0`, the orbit
`(U^nf)` is orthonormal and `rho_f=1`.  Hence

```text
||A_dF_d||_2^2=E_d/N_d^3.                            (5.1)
```

Because `F_d` uses the reverse word support `{-s_v}`, one has exactly

```text
<U^hF_d,F_d>
 =N_d^(-1)#{(u,v):s_v-s_u=h}
 =M_d(h)/N_d                                         (5.2)
```

under the displayed Koopman convention.  Reversing the convention replaces
`h` by `-h` and changes nothing in the conclusion.

For two newest-level digits `a!=b`, the gap

```text
h_d=p_b(m_d)-p_a(m_d)                                (5.3)
```

is realized by every pair `((a,w),(b,w))`, so

```text
M_d(h_d)>=r^(d-1)=N_d/r,
<U^(h_d)F_d,F_d> >=1/r.                              (5.4)
```

Since `|h_d|->infinity`, the family is not uniformly Rajchman.  At the same
time (5.1) decays exponentially by (3.7).  This is consistent because R-742
uses the exact matched polynomial relation `F_d=sqrt(N_d)A_d^*f`; uniform
Rajchman control is sufficient in R-736 but not necessary for this special
family.

---

## 6. Scope and origin interface

The bounded-density assumption is genuine.  A mixing transformation may
have singular Rajchman spectrum, and qualitative mixing supplies no
`L-infinity` density bound.  Even absolute continuity without one fixed
essential bound would not give the estimate in (4.4) for a moving family.

The R-445 vector is also differently typed.  It is the full-role-top
component of a nonlinear conditional regression in the completed hierarchy.
No registered result writes it as one reverse word polynomial (4.1), a
fixed finite vector of such polynomials with a uniformly bounded matrix
spectral density, or a norm-controlled limit of that class.  Its positive
origin coefficient therefore cannot be inserted into (0.1).

Even if such spectral provenance were proved, R-730/R-733 would still need
the normalized canonical-flat pair-arm lower frame, collision removal, and
fixed local-projective control.  R-742 is a collective analytic estimate,
not endpoint typing.

The correct scope ledger is

```text
nonzero digit class size <=r-1;                            PROVED
word-gap additive energy E_d<= (r^3-r^2+r)^d;              PROVED
bounded-density reverse-polynomial decay;                  PROVED
Bernoulli equality without uniform Rajchman;                PROVED

mixing -> uniformly bounded Haar spectral density;          FALSE
R445 nonlinear response -> matched reverse-polynomial span; OPEN
R445 origin -> typed canonical-flat pair lower frame;       OPEN
multiple mixing or a bad one-T cluster;                     NOT CLAIMED
```

**Final audit status: ACCEPT.**  The frozen primary files remain untouched.
