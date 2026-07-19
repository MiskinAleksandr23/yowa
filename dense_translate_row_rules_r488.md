# R-488: dense translates of approximate row rules and the span/load boundary

## 0. Scope and outcome

A hard finite factor of a least-order defect gives more than one exceptional
row at the origin.  By stationarity, the same approximate rule holds at
every translate of its finite shape.  This note tests whether that dense
one-dimensional family forces a rate-free contradiction.

There are two exact positive conclusions.

1. A finite-alphabet Latin rule with violation probability `epsilon`
   bounds the entropy rate by the Fano error

   ```text
   h(T,P)<=h_2(epsilon)+epsilon log(|A|-1).            (0.1)
   ```

   Hence a sequence of asymptotically hard translated rules puts the factor
   in the Pinsker algebra without any span-dependent loss.
2. In the finite-group linear case, every Laurent Bezout certificate gives
   an explicit derived-rule error equal to its gate/support load times the
   original syndrome errors.  A monomial or escaping binomial certificate
   contradicts a nontrivial mixing marginal whenever that loaded error tends
   to zero.

Neither fact closes the zero-entropy case.  The load cannot be omitted.  For
every one finite long-range parity rule and every positive noise level there
is an explicit primitive mixing companion-register chain in which the rule
holds at **all translates**, every proper row marginal is exactly product,
and the top error is the prescribed noise.  Small syndrome density also need
not imply small `bar d` distance from an exact recurrence: the rare-flip
two-state Markov chain is the sharp elementary example.

Thus translating a row densely proves zero entropy and supplies quantitative
certificate theorems, but it does not by itself turn qualitative
`epsilon_m->0` into a bounded recurrence or a two-point return.

## 1. Finite Latin prediction forces zero entropy

Let `(Z_n)_(n in Z)` be a stationary process on a finite alphabet `A`,
`|A|=q`.  Fix

```text
0=p_0<p_1<...<p_s=L                                  (1.1)
```

and suppose there is a decoder `D:A^s->A` for the last role such that

```text
P[Z_L!=D(Z_(p_0),...,Z_(p_(s-1)))]<=epsilon.          (1.2)
```

This includes a finite perfect-secret/Latin row after choosing the extreme
role as output.  Put

```text
delta_q(epsilon)=h_2(epsilon)+epsilon log(q-1).        (1.3)
```

### Proposition 1.1 (rate-free entropy localization)

The entropy rate of the process satisfies

```text
h(Z)<=delta_q(epsilon).                               (1.4)
```

#### Proof

Fano's inequality gives

```text
H(Z_L|Z_(p_0),...,Z_(p_(s-1)))<=delta_q(epsilon).     (1.5)
```

For `n>=L`, the translated predictor of `Z_n` uses only coordinates in
`[n-L,n-1]`.  Conditioning on the whole past can only lower entropy, so

```text
H(Z_n|Z_0,...,Z_(n-1))<=delta_q(epsilon).             (1.6)
```

The chain rule yields

```text
H(Z_0,...,Z_(N-1))
 <=L log q+(N-L)delta_q(epsilon).                     (1.7)
```

Divide by `N` and let `N->infinity`.  QED.

Consequently, if shapes and decoders vary with `m` but their violation
probabilities tend to zero, the factor has entropy zero.  The diameter `L_m`
disappears because it is fixed before the `N->infinity` entropy-rate limit.
This is a genuine rate-free statement, but after Pinsker localization its
conclusion is already available and gives no mixing contradiction.

The same proof works for a finite partition label which is only a factor of
the original system.  It does not say that the whole transformation has a
finite generator or that a moving decoder is compact.

## 2. Laurent certificates and their exact error load

Let `G` be a finite abelian group, write the process additively, and let

```text
P(z)=sum_(a in S_P)c_az^a                              (2.1)
```

be a Laurent polynomial whose coefficients are group automorphisms (over a
finite field they are nonzero scalars).  Its syndrome process is

```text
E_P(n)=(P(sigma)Z)_n,
epsilon_P=P[E_P(0)!=0].                               (2.2)
```

If `A(z)=sum_(u in S_A)a_uz^u`, then

```text
P[(A(sigma)E_P)_0!=0]<=|S_A|epsilon_P.                (2.3)
```

Indeed the left side can occur only if at least one of the finitely many
translated input syndromes is nonzero; cancellation can only improve the
bound.

### Proposition 2.1 (Bezout circuit theorem)

For row polynomials `P_1,...,P_k` and Laurent multipliers `A_1,...,A_k`, put

```text
R=sum_jA_jP_j.                                        (2.4)
```

Then

```text
P[(R(sigma)Z)_0!=0]
 <=sum_j |supp A_j|epsilon_(P_j).                     (2.5)
```

If `R` is a monomial, (2.5) contradicts a nontrivial marginal when its
right side tends to zero.  If

```text
R=z^u-z^v,                                            (2.6)
```

then its left side is `P[Z_u!=Z_v]`.  For a mixing process and
`|u-v|->infinity`, this tends to

```text
1-sum_(g in G)P[Z_0=g]^2,                             (2.7)
```

which is positive for a nonconstant marginal.  For one fixed nonzero gap,
exact convergence of (2.5) to zero would make the process invariant under
that power; mixing again makes the label constant.

Over a finite field the Laurent ring in one variable is a PID, so a finite
family has a Bezout gcd.  Proposition 2.1 applies to its Euclidean
certificate.  The conclusion depends on the support sizes of the Bezout
multipliers.  Qualitative `epsilon_m->0` supplies no bound on

```text
sum_j|supp A_j|epsilon_(P_j).                         (2.8)
```

when the row spans and the Euclidean coefficients move with `m`.

For a general finite Latin rule, the identical statement holds with a
finite derivation circuit: if `C` translated constraint gates imply an
endpoint equality, its failure probability is at most `C epsilon` by the
union bound.  The linear Bezout identity is simply the exact circuit count
in a module.

## 3. All-translate mixing stress for one shape

The load issue is not an artifact of using only the row at the origin.
Fix a field `F_q` and a normalized polynomial

```text
P(z)=z^L-sum_(a<L)c_az^a,
```

with nonzero extreme coefficients.  Define an order-`L` Markov chain by

```text
Z_(n+L)=sum_(a<L)c_aZ_(n+a)+Xi_n,                    (3.1)
```

where the innovations are iid with

```text
P[Xi_n=0]=1-eta+eta/q,
P[Xi_n=g]=eta/q,             g!=0.                   (3.2)
```

### Proposition 3.1 (primitive companion stress)

For every `eta>0`:

1. the state chain on `F_q^L` is irreducible and aperiodic, hence its shift
   is mixing;
2. the uniform distribution on `F_q^L` is stationary;
3. at every translate `n`, the `P`-syndrome is exactly `Xi_n`, so

   ```text
   P[(P(sigma)Z)_n!=0]=eta(1-q^(-1));                (3.3)
   ```

4. for the displayed row support, every proper coordinate marginal is
   product Haar, while the complete top character is multiplied by the
   nonzero Fourier coefficient of `Xi_n`.

#### Proof

Every next symbol has positive conditional probability because of (3.2).
The de Bruijn state graph is therefore irreducible; the all-zero state has a
positive self-loop, proving aperiodicity.  The noiseless companion update is
a bijection of `F_q^L` because both extreme coefficients are nonzero.
Uniform state measure is invariant under that bijection and under addition
of independent last-coordinate noise, proving (2).  Equation (3.1) gives
(3.3).  Finally the `L` state coordinates are independent Haar.  In a
proper subset of the row which contains the output, at least one nonzero
input coefficient is omitted; integrating that omitted Haar variable makes
the output independent and Haar.  The standard character calculation gives
the last assertion.  QED.

Thus an actual mixing one-`Z` system can satisfy one arbitrarily accurate
long-range top-only rule at every translate.  The system and its transition
kernel depend on `P,eta`; Proposition 3.1 is a finite-stage stress and is not
a counterexample to the fixed-`T` conjecture.

## 4. Small syndrome does not give `bar d` correction

Take `G=F_2`, `P(z)=1+z`, and the stationary two-state Markov chain which
flips its bit with probability `eta`, `0<eta<1/2`.  It is mixing, has fair
marginal, and

```text
P[Z_(n+1)!=Z_n]=eta.                                  (4.1)
```

The exact recurrence subshift `P(sigma)Z=0` consists of the two constant
sequences and its invariant measures are their mixtures.  In every stationary
coupling of the mixing chain with a constant-sequence process, the second
coordinate is an invariant random bit.  Ergodicity of the first marginal
and the pointwise ergodic theorem give time-average disagreement `1/2`.
Therefore

```text
bar d(Law(Z),{exact P-recurrence measures})=1/2       (4.2)
```

for every `eta>0`, although (4.1) tends to zero with `eta`.

Long companion recurrences have the same qualitative mechanism: a rare
innovation can change the recurrence state for an arbitrarily long time.
Any defect-correction theorem must pay a mixing/propagation length or impose
a quantitative expansion property.  Translation hypergraphs on `Z` are
amenable, so boundary patching supplies no uniform expansion constant.

## 5. Status

Dense translation of a hard row gives the exact entropy localization (1.4)
and the exact loaded circuit theorem (2.5).  These are weaker than the full
multiple-mixing assertion and are already compatible with a mixing
zero-entropy factor.  Removing the load in (2.5), correcting a sparse
syndrome uniformly in the moving span, or deriving a fixed finite recurrence
from the tail shapes is false without additional hypotheses.  Proposition
3.1 shows this inside genuine mixing one-dimensional systems for every fixed
stage; (4.2) rules out a general `bar d` repair.

The unproved fixed-`T`, infinitely coherent step is precisely to exploit the
fact that all moving rules come from one standard partition and one mixing
automorphism.  A finite or stagewise recurrence calculation does not retain
that datum.

