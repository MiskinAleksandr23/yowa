# Hostile audit of R-791: carre du champ and the multiplicative domain

## 0. Verdict

**PASS after one precision repair.**

The exact averaged identities, the `6B` estimate, the quantitative lower
bound on the full-top channel, the diagonal-versus-two-row graph typing and
the noisy `Z/3Z` stress are correct.  The audit found one real quantifier
overstatement in the primary.  A small absolute average carre-du-champ
defect alone does not produce normalized approximate norm-preserving modes:
all input vectors could simply tend to zero.

The repaired primary now distinguishes the two statements.

```text
average int Gamma ->0
 -> small absolute average norm defect;                       (0.1)

persistent barycenter + uniform L_infinity bound
+ average int Gamma ->0
 -> a selectable normalized approximate norm-preserving mode. (0.2)
```

The selection in (0.2) is justified by the `6B` estimate: a fixed positive
fraction of leaves has output norm bounded below, and the vanishing average
nonnegative defect supplies one such leaf with vanishing defect.  No other
primary repair was required.

R-791 still proves only a nonzero lower bound for the graph-origin top
channel.  It does not force norm one, enter the multiplicative domain, close
the diagonal/off-diagonal gate, or prove multiple mixing.

---

## 1. Exact carre-du-champ identities

For the conditional Markov operator

```text
(Qh)(z)=int h(a)dkappa_z(a),
```

conditional variance gives pointwise

```text
Gamma_Q(h)=Q|h|^2-|Qh|^2
 =int |h(a)-Qh(z)|^2dkappa_z(a)>=0.                (1.1)
```

Integral preservation therefore yields

```text
int Gamma_Q(h)=||h||_2^2-||Qh||_2^2.              (1.2)
```

For a full-top input `h=P_toph`, the R-789 normal form gives `Qh=Rh`.
For each leaf, with `QA=c+Rh` and `int Rh=0`,

```text
Y=2Re(conjugate(c)Rh)+S(|Rh|^2).                  (1.3)
```

Using `|Rh|^2=Q|h|^2-Gamma_Q(h)` and averaging gives exactly

```text
b_d=L_d+S(QG_d)-S(D_d),                           (1.4)
```

where `G_d` and `D_d` are the averages of `|h|^2` and `Gamma_Q(h)`.
Likewise

```text
int D_d=N_d^(-1)sum_x
 (||h_(d,x)||_2^2-||Rh_(d,x)||_2^2).              (1.5)
```

These are identities, not inequalities.  In particular `D_d>=0` does not
make `S(D_d)` positive; centering removes order and the term occurs with a
minus sign in (1.4).  A persistent `b_d` can result from any of the three
centered terms or their cancellation and gives no upper bound on
`int D_d`.

The independent checker recomputes (1.4)--(1.5) for complex
Gaussian-rational leaf tables under a noisy conditional kernel, including
all constant/top interference terms.

---

## 2. The `6B` estimate and what it forces

Assume `||A||_infinity<=B`.  Markov contraction and the exact normal form
give

```text
|c|<=B,
r=Rh=QA-c,
||r||_infinity<=2B.                               (2.1)
```

The linear term obeys

```text
||2Re(conjugate(c)r)||_2<=2B||r||_2.              (2.2)
```

The primary uses the valid estimate

```text
||S(|r|^2)||_2
 <=||r||_infinity||r||_2+||r||_2^2
 <=4B||r||_2,                                     (2.3)
```

and hence

```text
||Y||_2<=6B||r||_2.                               (2.4)
```

The constant is not optimal: because `S` is the orthogonal projection off
constants in `L2`, (2.3) can be replaced by `2B||r||_2`, giving `4B` in
(2.4).  This sharpening is unnecessary; the claimed `6B` bound is correct.

If `||b_d||_2>=delta`, averaging (2.4) forces at least one leaf with

```text
||Rh_(d,x)||_2>=delta/(6B).                        (2.5)
```

Since the full Hoeffding projection over `r-1` coordinates satisfies

```text
||P_top||_(L_infinity->L_infinity)<=2^(r-1),       (2.6)
```

that leaf has `||h||_2<=2^(r-1)B`, and therefore

```text
||R||>=delta/(6*2^(r-1)B^2).                      (2.7)
```

This is a fixed positive lower bound, not a sequence tending to one.

For completeness, the corrected normalized-mode selection is exact.  Put
`c_0=delta/(6B)`.  The average of `||Rh_x||` is at least `c_0`, while every
one is at most `2B`; hence a depth-independent positive fraction obeys
`||Rh_x||>=c_0/2`.  If the average of the nonnegative defects tends to zero,
one can choose within that fraction a leaf whose defect tends to zero.
Because `||h_x||>=||Rh_x||>=c_0/2`, normalization preserves convergence of
the defect to zero.  Without the lower bound, implication (0.1) cannot be
upgraded to (0.2).

---

## 3. Diagonal graph row versus two distinct rows

For a finite graph pullback `J_jh=h o Gamma_j`, multiplicativity is literal:

```text
J_j|h|^2=|J_jh|^2.                                (3.1)
```

The two terms in the limiting carre du champ have different graph
realizations:

```text
int phi Q|h|^2
 =lim_j int phi |J_jh|^2,                         (3.2)

int phi |Qh|^2
 =lim_(j_1)lim_(j_2)
   int phi J_(j_1)h conjugate(J_(j_2)h).           (3.3)
```

Equation (3.2) is a one-row diagonal limit.  Equation (3.3) is the
conditionally independent relative square obtained from two distinct
nested rows whose physical times are separated.  Setting `j_1=j_2` proves
(3.1) at a finite stage but changes the limiting law: the two remote
replicas coincide instead of being conditionally iid.  It also repeats all
nonanchor graph times and violates the separation ledger.

Thus

```text
Gamma_Q = diagonal one-row limit
          - separated two-row limit               (3.4)
```

is the exact WOT defect.  Membership of both indices in one cofinal
sequence does not identify these two limits.  The independent checker uses
distinct coordinates of one Bernoulli sequence: every finite coordinate
pullback is multiplicative, the diagonal second moment is `E|h|^2`, and the
two-row moment is `|Eh|^2`, leaving precisely the variance.

For the moving Cantor catalogue the chronology remains triangular: freeze
the depth and finite tests, choose distinct separated graph rows, remove the
graph approximation error, then let depth grow.  Uniformly comparing (3.2)
and (3.3) is the open full-top release, not a consequence of finite-row
multiplicativity.

---

## 4. Noisy `Z/3Z` stress and the exact top norm

Mix the independent product law with weight `1-rho` and the secret-sharing
law `Z=A+B` with weight `rho`, where `0<rho<1`.  Both laws have uniform
product proper marginals, so their mixture does as well.  Since both source
marginals are uniform, the conditional operator is

```text
Q_rho F=(1-rho)int F+rho C F,
(CF)(z)=E[F(A,B)|A+B=z].                           (4.1)
```

On full-top functions the first term vanishes.  Conditional expectation
gives `||C||<=1`.  Conversely, for every centered `u` on `Z/3Z`,

```text
(C^*u)(a,b)=u(a+b)                                (4.2)
```

is full Hoeffding top, preserves the `L2` norm, and satisfies
`CC^*u=u`.  Therefore the restriction of `C` to the top space has norm
exactly one and

```text
||Q_rho P_top||=rho.                               (4.3)
```

For `u=h=(2,-1,-1)` and `F(a,b)=h(a+b)`, one has

```text
Q_rho F=rho h,
S(|Q_rho F|^2)=rho^2h,
b_d=rho^2h,
||b_d||_2^2=2rho^4.                               (4.4)
```

The complete variance table is

```text
Q_rho|F|^2=2(1-rho)+rho h^2,
Gamma_(Q_rho)(F)=(1-rho)(2+rho h^2),              (4.5)

int Gamma=2(1-rho^2),
S(Q_rho|F|^2)=rho h,
S(Gamma)=rho(1-rho)h.                             (4.6)
```

Hence (1.4) becomes the exact nonzero identity

```text
rho^2h=rho h-rho(1-rho)h.                         (4.7)
```

The top norm is strictly below one for every fixed `rho<1`, so no normalized
approximate multiplicative-domain mode exists in this fixed kernel.  The
independent checker verifies all formulas for several exact rational values
of `rho`, not only the primary's `rho=1/2` specialization.

The actions in this model are identities.  It is invariant, positive,
Markov and has product proper faces, but it is nonmixing and has no
separated cofinal graph origin.  It refutes the Markov/proper-face inference
to norm one, not the remaining graph-origin gate.

---

## 5. Final scope ledger

```text
conditional variance -> (1.1)--(1.2);                         VERIFIED

R-789 top normal form -> averaged identity (1.4)--(1.5);       VERIFIED

persistent barycenter -> quantitative nonzero ||R||;          VERIFIED

small absolute average defect alone
 -> normalized approximate mode;                              FALSE

persistent barycenter + uniform bound + vanishing defect
 -> selectable normalized approximate mode;                   VERIFIED

finite graph multiplicativity
 -> equality of diagonal and distinct-row limits;              FALSE

noisy Z/3Z mixture -> ||Q_rho P_top||=rho and b_d!=0;          VERIFIED

Markovness + product proper faces + b_d!=0
 -> norm-one top mode;                                         FALSE

fixed cofinal graph origin
 -> G_same-sequence-diagonal/offdiagonal-variance-release;      OPEN.
```

The surviving task is still to control the specific diagonal/off-diagonal
full-top combination before the graph WOT split.  Carre-du-champ positivity
isolates that loss but does not repair it.

