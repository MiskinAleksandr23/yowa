# R-564: one-dimensional binomial certificates and the decoder-module gap

## 0. Scope

This note isolates the exact algebraic gain supplied by one time dimension.
It is intentionally separated from the analytic replica theorem.  The
algebra closes a least-order defect if the strong decoder is a single
orbit-Walsh character (or if a weighted family of such characters satisfies
the affine certificate below).  A general strong decoder is a Boolean
circuit with many translation-shape components, and the algebra does not
silently turn it into a character.

Throughout, `R=F_2[u,u^(-1)]`.  If `Z` is a sign observable and

```text
a=sum_(k in A)u^k in R,
```

write

```text
C_a(Z)=product_(k in A) U^k Z.
```

Then `C_(a+b)=C_a C_b` and `U^h C_a=C_(u^h a)` exactly.

## 1. Every one-dimensional finite support divides a binomial

### Lemma 1.1

Let `0!=p in F_2[u]` with `p(0)=1`.  There is an integer `L>=1` such that

```text
p | (1+u^L).                                                   (1.1)
```

The same statement, after multiplication by a Laurent monomial, holds for
every nonzero Laurent polynomial.

### Proof

Factor

```text
p=product_i f_i^(e_i)
```

into distinct monic irreducibles.  Since `p(0)=1`, none of the `f_i` is
`u`.  Every root of `f_i` lies in the multiplicative group of a finite
field, hence has finite odd order `d_i`.  For

```text
D=lcm_i d_i,
```

the square-free radical `product_i f_i` divides `u^D+1`.  Choose `q` with
`2^q>=max_i e_i`.  In characteristic two,

```text
(u^D+1)^(2^q)=u^(D 2^q)+1,
```

and the right side is divisible by every `f_i^(e_i)`.  Take
`L=D 2^q`.  Multiplying a Laurent polynomial by a monomial is harmless
because `u` is a unit in `R`.  QED.

The multiplicity power is essential: for example `(1+u)^3` does not divide
`1+u^3`, but it divides `1+u^4`.

### Corollary 1.2 (affine monomial reduction)

For every `P in R`, `P!=1`, there are `L>=1` and `q in R` such that

```text
P+q(P+1)=u^L.                                                  (1.2)
```

Indeed, remove the lowest Laurent monomial from `P+1` and apply Lemma 1.1
to the remaining polynomial.  It gives `1+u^L in (P+1)`.  Since
`P+u^L=(P+1)+(1+u^L)`, equation (1.2) follows.  By replacing `L` with a
multiple if necessary one may make `L` arbitrarily large.

## 2. Arbitrary-shift regeneration is analytically valid

### Lemma 2.1

Let `H` be a sign and let all functions below be bounded in modulus by one.
Suppose

```text
A_(0,m)->H,
A_(j,m)->H,  B_(j,m)->H       strongly in L2,                 (2.1)
```

where the number `J_m` may vary.  For completely arbitrary integers
`h_(j,m)`, including choices made after seeing all decoder supports, put

```text
R_m=A_(0,m) product_(j<=J_m) U^(h_(j,m))(A_(j,m)B_(j,m)).     (2.2)
```

Then

```text
||R_m-H||_2
 <= ||A_(0,m)-H||_2
    +sum_j(||A_(j,m)-H||_2+||B_(j,m)-H||_2).                  (2.3)
```

In particular `R_m->H` strongly whenever the right side tends to zero,
with no restriction on the shifts or on the certificate length.

### Proof

For signs,

```text
||A_jB_j-1||_2
 <=||A_j(B_j-H)||_2+||(A_j-H)H||_2
 <=||B_j-H||_2+||A_j-H||_2.
```

Koopman translations preserve `L2` norm.  Telescope the product of the
unit-bounded factors in (2.2), then add the error of `A_0`.  QED.

This lemma corrects an overly pessimistic formulation of refresh: fresh
paired decoders really can be inserted indefinitely.  What they preserve
is the semantic limit `H`; whether they also perform a useful exact
physical support cancellation is a separate module question.

## 3. Exact character-compatible closure

Assume now that all the decoders in Lemma 2.1 are orbit characters of one
fixed centered sign `H`:

```text
A_(0,m)=C_(a_(0,m))(H),
A_(j,m)=C_(a_(j,m))(H),
B_(j,m)=C_(b_(j,m))(H).                                      (3.1)
```

The exact physical label of (2.2) is

```text
c_m=a_(0,m)+sum_j u^(h_(j,m))(a_(j,m)+b_(j,m)).               (3.2)
```

Repeated pairs may equivalently be encoded by Laurent multipliers `q_j`.

### Theorem 3.1 (weighted character certificate)

Suppose there are finite character decoders and Laurent multipliers such
that

```text
c_m=a_(0,m)+sum_j q_(j,m)(a_(j,m)+b_(j,m))=u^(L_m),           (3.3)
|L_m|->infinity,                                              (3.4)
e_(0,m)+sum_j wt(q_(j,m))(e_(A,j,m)+e_(B,j,m))->0,            (3.5)
```

where each `e` is the corresponding `L2` distance to `H`.  Then a mixing
transformation cannot support these data.

### Proof

Expand every multiplier into its monomials and use Lemma 2.1.  Equations
(3.3) and the character calculus make the resulting physical function
exactly `U^(L_m)H`, while (3.5) makes it converge strongly to `H`.  Hence

```text
<H,U^(L_m)H> -> ||H||_2^2=1,
```

contradicting twofold mixing and `E H=0`.  QED.

For one fixed character decoder `C_P(H)->H`, pair it with the exact anchor
decoder `H=C_1(H)`.  Corollary 1.2 gives

```text
P+q(P+1)=u^L.                                                  (3.6)
```

Thus one-dimensional algebra supplies the entire physical cancellation.
The remaining quantitative condition is `wt(q)||C_P(H)-H||_2=o(1)` along
a sequence with `L->infinity`.  Merely knowing that some changing
`P_m` has error `e_m->0` does not imply `wt(q_m)e_m->0`, because the
certificate is discovered only after `P_m` is chosen.

## 4. Why a general soft decoder is not covered

A sign-valued finite decoder `D_m` is a Boolean function of finitely many
physical cells.  In algebraic normal form its exponent is a finite sum of
monomials in those cell bits.  Translation preserves the *shape* of every
monomial.  Consequently the translation module is not one copy of
`F_2[u,u^(-1)]`: it is a direct sum of one Laurent module for every
translation class of finite nonlinear shapes.  Lemma 1.1 treats one
component; one multiplier cannot erase all other components in an integral
domain.

The noisy-parity replica model makes the distinction sharp.  If complete
row parities `C_1,...,C_K` satisfy `E(C_j|H)=rho H`, then signed majority is
a strong decoder as `K->infinity`, but

```text
Maj_K(C)=sum_(S subset [K], |S| odd) hat M_K(S) product_(j in S)C_j. (4.1)
```

It has exponentially many nonzero Walsh characters.  Its largest
individual coefficient is of order `K^(-1/2)`, while the near-unit response
is the collective sum

```text
sum_(|S| odd) hat M_K(S) rho^|S| ->1.                         (4.2)
```

Selecting one character destroys hardening.  Applying a separate binomial
certificate to each summand does not commute with the sign/Boolean product,
and its total coefficient or certificate load is uncontrolled.  Partial
overlap of two translated majorities also does not cancel their variables;
only identical whole Boolean functions square to one.

Thus replica strong convergence proves (2.3), but does not prove either
character compatibility (3.1), the affine physical identity (3.3), or the
weighted rate (3.5).  Any use of Lemma 1.1 in the unrestricted problem must
construct these data rather than replace a block decoder by one of its
Walsh summands.

## 5. Exact frontier

The one-dimensional binomial theorem is stronger than a bounded-certificate
claim: certificate length may be arbitrarily large, and Lemma 2.1 accepts
arbitrarily many fresh pairs with summable errors.  The surviving problem
is structural, not merely the size of `L`:

1. obtain character-compatible physical decoders of one fixed directing
   sign with the weighted affine certificate (3.3)--(3.5); or
2. prove a multi-shape Boolean-module elimination theorem that converts a
   genuinely soft strong decoder into an exact low-shape orbit word while
   preserving the summable semantic error.

The noisy-parity majority is the mandatory test for either assertion.
Nothing in the present note claims that general strong decoders satisfy
them, and no unrestricted order descent is claimed.
