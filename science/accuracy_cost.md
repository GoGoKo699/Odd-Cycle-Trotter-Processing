# Accuracy at fixed total simulation time

The [ring proof](phased_rings.md) finds the first error term that an endpoint conjugation cannot remove. Its size can also be optimized. Let $E_{K,P}(h)$ be the operator norm of the difference between the processed step $P(h)^{-1}K(h)P(h)$ and the target $e^{-ihH}$. At phase $\phi=\pi/4$ on any odd ring in the one-excitation sector, the smallest leading error coefficient among three-round words, including arbitrary endpoint conjugations, is

```math
\inf_{K,P}\liminf_{h\to0^+}
\frac{E_{K,P}(h)}{h^2}
=\frac{1}{n}.
```

Here the infimum is over fixed consistent three-round kernels as in the [model](model.md). The same value holds when restricting the kernel to one call per bond. The operator-norm statement fixes the target phase.

## Lower bound

Let $s$ be the oriented signed sum from the ring proof. Every three-round word has $|s|\ge1$. The nondegenerate target eigenphase labeled by $k=0$ moves at leading order by magnitude $h^2|s|/n$. For sufficiently small $h$, eigenvalue matching near this phase is unique: other eigenvalues of the target are separated from it by order $h$ at fixed $n$. Normal-matrix spectral inclusion bounds the distance of this eigenvalue to the target spectrum by the operator-norm difference. Endpoint conjugation cannot change the spectrum. This gives the lower bound independently of how the conjugating unitary is chosen.

## Matching construction

Orient the odd cycle using alternating forward and backward directions except for one consecutive pair with the same direction. Choose the overall sign so that the orientation has signed sum $s=1$. The resulting directed graph is acyclic and its longest directed path has two edges. Scheduling each vertex in its longest-path level gives three legal rounds and one pulse per bond. Every edge points from an earlier round to a later round.

Solve the real difference equations for the processor coefficients $p_j$ so that each processed oriented coefficient is $1/(2n)$. The equations are solvable because the difference between the desired and the original coefficient has zero sum around the ring. A product using one proportional native pulse for each nonzero $p_j$ implements the processor to first order, which is all that changes the quadratic logarithm term. The leading Hermitian effective-Hamiltonian error is then the uniform sum of adjacent edge commutators multiplied by $-i/(2n)$. It is translation invariant, with eigenvalues $\cos(2k)/n$. Its norm is $1/n$, attaining the lower bound.

## From one step to fixed duration

Write $T=rh$, with fixed $0\lt T\lt\pi/2$, and take $r$ large. This interval keeps the target phases of the tight-binding ring in a single principal branch. At fixed $n$ the target eigenphases are separated at fixed $T$. For any fixed three-round word the $k=0$ eigenphase shift of $K(h)^r$ therefore has magnitude $(T|s|/n)h+O(h^2)$. The matching processor above gives error $(T/n)h+O(h^2)$, since its leading generator error commutes with $H$. With coefficients fixed before taking the small-step limit, the best three-round family thus needs a number of repetitions of order $1/\epsilon$ to attain norm tolerance $\epsilon$. The forward four-round symmetric construction guarantees a number of repetitions of order at most $1/\sqrt{\epsilon}$. The limits are taken for each fixed word separately. The constants here depend on the chosen ring and duration. Counting both rounds and calls gives the same asymptotic comparison between these fixed architectures.

This comparison explains why saving a recurring round can cost substantially more at fixed accuracy. It leaves open the best error coefficient among all four-round words and the best compiled duration or gate count at a given device tolerance.

The [local occupation comparison](occupation_settings.md) uses a different error criterion. A fair choice between a word and its reverse at the start of each shot gives second-order fixed-time weak bias at a real seam. Each shot uses three rounds per period. The comparison charges the finite-size bias against a line with the same period.
