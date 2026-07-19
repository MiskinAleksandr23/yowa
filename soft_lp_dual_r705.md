# R-705: exact `r=3` syndrome orbits and an affine-energy dual wall

## 0. Verdict

This report does **not** solve the unrestricted relaxed transport LP of
R-701, and it does not produce a full honest `P/Q` face law.  It gives an
exact evaluation of the most natural maximally concentrated transport
family, and a sharp obstruction to a tempting symmetric dual ansatz.

Fix `r=3`, `O={0,...,5}`, reference address `w_*=(0,0)`, and write a local
quotient shape as

```text
y_x in G=F_2^8,                    |G|=256.          (0.1)
```

The conclusions are as follows.

1.  The two-syndrome parity transport

    ```text
    sum_(x even) y_x = sigma_E,
    sum_(x odd)  y_x = sigma_O                         (0.2)
    ```

    is a genuine feasible point of the **relaxed** deleted-edge primal.
    It has density `2^16=65536`, the largest pointwise density permitted
    by one deleted-edge marginal.  Every adjacent-edge deletion leaves the
    other four shapes exactly uniform.

2.  The `28224=168^2` history words split into exactly `26299` characters
    on the zero-syndrome code.  The largest class has size `36`, and the
    exact collision sum is

    ```text
    sum_q n_q^2 = 34884.                              (0.3)
    ```

    Consequently, on **every** affine syndrome coset,

    ```text
    E V^2 <=34884,
    E |V| <=sqrt(34884)=186.7725889... <729.           (0.4)
    ```

    The zero coset attains the second moment `34884` and has `E V=36`.
    Thus arbitrary nonnegative mixtures selected only by the sixteen
    syndromes remain below `sqrt(34884)/729<0.257` in the normalized
    relaxed objective.  High density by itself is not the missing soft
    completion.

3.  The same construction has a uniform analytic obstruction for every
    `r>=5`.  With `n=r^2`, `h_r=|H_P|=|H_Q|`, and

    ```text
    S_r=n+binom(n,2)(2^r-2),                           (0.5)
    M_r=h_r^2+2(n-1)S_r n^r+(n-1)^2 S_r^2,            (0.6)
    ```

    every affine two-syndrome coset satisfies

    ```text
    E |V| <=sqrt(M_r) < r^(2r).                       (0.7)
    ```

    At `r=5`, using the exact `h_5=3134720`, the bound is

    ```text
    M_5=14103853788400,
    sqrt(M_5)/5^10=0.3845642025... .                  (0.8)
    ```

4.  For a rank-one shape

    ```text
    Y_x(a,b)=s_x(a)t_x(b),                            (0.9)
    ```

    the crossed polynomial and every conditional coefficient matrix
    factor exactly:

    ```text
    V(Y)=F_P(s)F_Q(t),
    B_e(Y_(O\e))=A_e^P(s) tensor A_e^Q(t).            (0.10)
    ```

    This factorization produces two explicit physical quotient points
    which rule out the whole symmetric affine conditional-energy ansatz.
    Put

    ```text
    R_e(y_(O\e))=E_(y_e) V(y)^2=||B_e||_F^2.          (0.11)
    ```

    If a proposed dual cover has the form

    ```text
    |V(y)| <= c+lambda sum_e R_e(y_(O\e)),
    lambda>=0,                                        (0.12)
    ```

    then its normalized-unscaled cost is at least

    ```text
    inf_(lambda>=0) max{
      1344-133248 lambda,
       576+109440 lambda}
      =72864/79=922.3291139... >729.                  (0.13)
    ```

    Thus no cover using only a constant and the sum of the six conditional
    `L2` energies can prove the desired relaxed gap.  This includes the
    initially attractive but false inequality

    ```text
    |V| <=64+(1/448)sum_e R_e.                        (0.14)
    ```

    The failure in (0.14) has exact integer margin `270848` after
    multiplication by `448`.

The live R-701 target is therefore narrower.  A successful relaxed dual
must see more than the six conditional second moments--for example the
full conditional cut geometry or genuinely nonlinear orbit data.  Even a
relaxed dual below `729` would still be only an upper bound for the honest
program.  Conversely, (0.2) supplies only the all-even density `a`; it does
not supply an all-odd payload `b` satisfying the forward/adjoint row and
column face equations.

---

## 1. Frozen `r=3` polynomial

Let

```text
P={{0,1},{2,3},{4,5}},
Q={{1,2},{3,4},{5,0}}.                               (1.1)
```

For a matching `M`, retain the R-701 history set

```text
H_M={theta:O->[3]:
       theta splits every M-edge,
       multiplicities(theta)!=(2,2,2)}.              (1.2)
```

Both history sets have size `168`.  If
`ell(0,0)=0 in F_2^8` and the other eight addresses are the standard basis
vectors, then

```text
V(y)=sum_(theta in H_P, eta in H_Q)
       (-1)^[sum_x <ell(theta(x),eta(x)),y_x>].       (1.3)
```

The `168^2=28224` summands are distinct quotient Walsh characters.  Fair
product measure therefore gives

```text
E V=0,                    E V^2=28224.                (1.4)
```

All statements below use the literal address label `ell(theta(x),eta(x))`.
No rank-one replacement of the honest address Gram is made.  Rank-one
shapes enter only later as explicit test points of the already frozen
polynomial.

---

## 2. The exact maximal-density parity transport

Put

```text
E={0,2,4},                       O'={1,3,5}.           (2.1)
```

For fixed `sigma_E,sigma_O in G`, let `mu_sigma` be uniform on the affine
code

```text
C_sigma={y in G^6:
          sum_(x in E)y_x=sigma_E,
          sum_(x in O')y_x=sigma_O}.                 (2.2)
```

### Proposition 2.1 (deleted-edge feasibility)

Every marginal of `mu_sigma` outside an edge of `P union Q` is uniform
product measure on `G^4`.

#### Proof

Every cycle edge contains one even and one odd occurrence.  After the four
outside shapes are prescribed, the even equation in (2.2) uniquely
determines the deleted even shape and the odd equation uniquely determines
the deleted odd shape.  Hence every outside assignment has exactly one
completion and equal mass.  QED.

Relative to uniform measure on `G^6`, the density of one coset is

```text
|G|^2=256^2=65536.                                  (2.3)
```

This also matches the elementary pointwise ceiling forced by any one
uniform four-shape marginal.  Thus (2.2) is not a low-density test.

### 2.1 Exact character quotient

For a history pair `tau=(theta,eta)`, write

```text
xi_tau(x)=ell(theta(x),eta(x)) in G.                 (2.4)
```

Two history characters have the same restriction to the homogeneous code
`C_0` precisely when their difference is constant on the even sites and
constant on the odd sites.  An exact quotient key is therefore

```text
k(tau)=(
 xi_tau(2)+xi_tau(0),
 xi_tau(4)+xi_tau(0),
 xi_tau(3)+xi_tau(1),
 xi_tau(5)+xi_tau(1)) in G^4.                        (2.5)
```

Let `n_q` be the number of history pairs with key `q`.  Direct exact
enumeration of the two `168`-element history lists gives

```text
# {q:n_q>0}=26299,
max_q n_q=36,
n_0=36,
sum_q n_q=28224,
sum_q n_q^2=34884.                                  (2.6)
```

This is the promised full `r=3` orbit reduction.  It enumerates history
characters, not the impossible `256^6` atom table.

### Proposition 2.2 (all affine cosets)

For every syndrome pair `sigma`,

```text
E_(C_sigma) V^2 <=sum_q n_q^2=34884.                (2.7)
```

Equality holds at `sigma=0`.

#### Proof

On a fixed coset, all characters in quotient class `q` restrict to one
character of the homogeneous code, multiplied by coset phases.  Its
coefficient is therefore a signed sum of `n_q` unit coefficients and has
absolute value at most `n_q`.  Distinct quotient characters are orthogonal
on the code.  Parseval gives (2.7).  On the zero coset every phase is `+1`,
so every coefficient is exactly `n_q`.  QED.

Cauchy--Schwarz proves (0.4).  The trivial class has size `36`, giving
`E_(C_0)V=36`.  More generally, let a relaxed density depend arbitrarily
and nonnegatively on the sixteen syndrome bits.  It is a probability
mixture of the conditional coset laws, so (0.4) survives averaging.  This
closes the entire syndrome-measurable family, not merely one linear code
atom.

---

## 3. An all-`r` syndrome-collision bound

The same construction works with `2r` sites.  Let `G=F_2^(r^2-1)`, and
condition separately the sum of the even shapes and the sum of the odd
shapes.  Deleting a cycle edge again deletes one variable of each parity,
so Proposition 2.1 is unchanged.

Set `n=r^2`.  For a length-`r` word over the `n` addresses, the number of
words using at most two distinct symbols is

```text
S_r=n+binom(n,2)(2^r-2).                             (3.1)
```

Indeed there are `n` constant words, while choosing an unordered pair and
using both members gives `2^r-2` words.

Fix one history address word `u`.  A word `v` represents the same character
on the even-parity code exactly when the local differences

```text
ell(u_x)+ell(v_x)
```

are constant over all even `x`; the odd condition is identical.  On one
parity class:

* if `u` uses at least three addresses, only `v=u` is possible;
* if `u` uses two addresses, `v` is either `u` or the pointwise swap;
* if `u` is constant, `v` may be any constant word.

Thus the number of partners on one parity class is at most

```text
1+(n-1) 1_{u uses at most two addresses}.            (3.2)
```

There are at most `S_r n^r` history address words bad on a specified
parity class, and at most `S_r^2` bad on both; these bounds deliberately
forget the row/column history restrictions.  Summing (3.2) over the
`h_r^2` actual history words gives the collision bound

```text
sum_q n_q^2
 <=h_r^2+2(n-1)S_r n^r+(n-1)^2S_r^2
 =M_r.                                               (3.3)
```

This proves the first inequality in (0.7).

For strictness when `r>=5`, use

```text
h_r <=[r(r-1)]^r=n^r(1-1/r)^r <(1/2)n^r,            (3.4)
S_r<n^2 2^(r-1).                                    (3.5)
```

If `x=(n-1)S_r/n^r`, then

```text
x<2^(r-1)/r^(2r-6) <=16/625 <13/500.                (3.6)
```

The middle sequence decreases for `r>=5`.  Dividing (3.3) by `n^(2r)`
now yields

```text
M_r/n^(2r)
 <1/4+2(13/500)+(13/500)^2<1.                       (3.7)
```

Hence `sqrt(M_r)<n^r=r^(2r)`.  Formula (3.3) is just above the target at
`r=4`; no `r=4` conclusion is claimed.

---

## 4. Exact rank-one factorization

For a matching `M`, a family of three-sign vectors `q_x` defines

```text
F_M(q)=sum_(theta in H_M) product_x q_x(theta(x)),   (4.1)
```

and, for an arbitrary edge `e={p,q}`,

```text
A_e^M(q)(i,j)=
 sum_(theta in H_M: theta(p)=i,theta(q)=j)
   product_(x notin e) q_x(theta(x)).                (4.2)
```

Now take a quotient shape of the literal form

```text
Y_x(a,b)=s_x(a)t_x(b),
s_x(0)=t_x(0)=1.                                    (4.3)
```

The row and column history sums in (1.3) are independent, so

```text
V(Y)=F_P(s)F_Q(t).                                  (4.4)
```

After the shapes on `e` are left free, the coefficient of
`Y_p(i,k)Y_q(j,l)` is

```text
A_e^P(s)(i,j) A_e^Q(t)(k,l).                        (4.5)
```

This proves (0.10) and

```text
R_e=||A_e^P(s)||_F^2 ||A_e^Q(t)||_F^2.              (4.6)
```

The rank-one assumption is used only to evaluate selected quotient points.
The conditional expectation in (0.11) still ranges over all `256^2`
honest shapes on the deleted edge; (4.5) is their exact Walsh coefficient
matrix.

### 4.1 First obstruction point

Let

```text
s_0=s_1=(1,-1,-1),
s_2=s_3=(1, 1,-1),
s_4=s_5=(1,-1, 1),
t_x       =(1,-1, 1) for every x.                   (4.7)
```

Exact history enumeration gives

```text
F_P(s)=-24,       F_Q(t)=-56,       V=1344.         (4.8)
```

On the three `P`-edges, the two factors in (4.6) have squared norms
`96` and `392`; on the three `Q`-edges they have squared norms `104` and
`608`.  Therefore

```text
(R_e)_(e in P)= (37632,37632,37632),
(R_e)_(e in Q)= (63232,63232,63232),
sum_e R_e=302592.                                   (4.9)
```

In particular,

```text
448(|V|-64)-sum_e R_e=270848>0,                     (4.10)
```

which disproves (0.14) with a large exact margin.

### 4.2 Second obstruction point

Let

```text
s_0=s_1=(1, 1,-1),
s_2=s_3=(1,-1,-1),
s_4=s_5=(1,-1, 1),

t_0=t_5=(1,-1, 1),
t_1=t_2=(1, 1,-1),
t_3=t_4=(1,-1,-1).                                  (4.11)
```

Here

```text
F_P(s)=F_Q(t)=-24,
V=576,
R_e=96*104=9984 for every e,
sum_e R_e=59904.                                    (4.12)
```

### Proposition 4.1 (affine-energy wall)

Every pointwise cover (0.12) with `lambda>=0` has cost at least
`72864/79`.

#### Proof

Under fair shapes, the tower property and (1.4) give

```text
E R_e=E V^2=28224
```

for every edge.  Hence the dual cost of (0.12) is

```text
c+169344 lambda.                                    (4.13)
```

The first point forces `c>=1344-302592 lambda`, so (4.13) is at least
`1344-133248 lambda`.  The second forces
`c>=576-59904 lambda`, so (4.13) is at least
`576+109440 lambda`.  These two affine functions meet at
`lambda=1/316`, where their common value is `72864/79`.  Their maximum is
no smaller anywhere else.  QED.

The natural automorphism group rotates the alternating cycle, reflects it,
and interchanges rows with columns together with `P` and `Q`.  Averaging an
affine conditional-energy ansatz over this group leaves its expected cost
unchanged and reduces it to (0.12).  Proposition 4.1 therefore addresses
the whole automorphism-symmetric affine energy class, not one arbitrary
choice of edge.

---

## 5. Firewall: relaxed transport versus honest faces

The exact statements above occupy three different logical levels.

1.  Equations (2.2)--(2.7) concern the relaxed **`a`-sector** only.  They
    are genuine positive atom laws and satisfy every deleted-edge marginal.

2.  The relaxed objective replaces the all-odd payload by the pointwise
    choice `b=a sign(V)`.  Nothing in the syndrome calculation proves that
    this `b` lies in the licensed forward/adjoint `P`-row and `Q`-column
    face subspace.

3.  Proposition 4.1 is an obstruction to one dual template.  It is not a
    primal lower bound on `OPT_rel`, and it does not say that every nonlinear
    dual cover costs at least one.  Potentials depending on the full
    conditional cut matrix, higher orbit data, or nonsymmetric features
    remain open.

Accordingly the rigorous R-705 verdict is:

```text
maximal-density parity/syndrome transports: excluded (r=3 exactly,
                                                all r>=5 analytically);
symmetric affine conditional-L2 dual:          excluded as a proof route;
unrestricted relaxed R-701 LP:                 open;
full honest P/Q forward-adjoint face LP:        open.                 (5.1)
```

This separation is essential.  A soft relaxed certificate would upper
bound the honest program, but a relaxed high-density `a` never supplies the
missing physical all-odd face payload by itself.
