# Odd hopping rings require four parallel rounds

Take a ring of $n$ sites with one excitation and nearest-neighbor bond controls. Site labels are taken modulo $n$. The native bond generator at a fixed phase $\phi$ is

```math
H_j=e^{i\phi}|j\rangle\langle j+1|+
       e^{-i\phi}|j+1\rangle\langle j|.
```

It acts as a two-qubit exchange generator on the full spin Hilbert space and preserves excitation number. Set $\phi=\pi/4$ for the odd-ring converse. The statements below are for dynamics on the one-excitation sector. The constructive circuit also acts on the full space.

| Ring | Minimum recurring calls | Minimum recurring rounds |
| --- | ---: | ---: |
| Even, at least four sites | One call per bond | 2 |
| Odd, at least three sites | One extra call | 4 |

The odd-ring lower bounds allow arbitrary endpoint unitary conjugation and arbitrary real proportional pulse coefficients.

## A spectral test for endpoint correction

For momentum $k=2\pi m/n$, take $\langle j|k\rangle=e^{ikj}/\sqrt n$. The target Hamiltonian has eigenvalue $2\cos(k+\phi)$ on this state, and

```math
\langle k|[H_j,H_{j+1}]|k\rangle
=\frac{2i}{n}\sin(2(k+\phi)).
```

Let $s$ be the sum around the ring of the oriented edge coefficients in the quadratic logarithm, measured in units of $1/2$. With the operator order in the [model](model.md), the corresponding leading eigenvalue shift of $i\log K(h)/h$ is $h(s/n)\sin(2(k+\phi))$. For odd $n$ the target eigenvalues at $\phi=\pi/4$ are distinct. Indeed, degeneracy would require the sum of two permitted momenta to equal $-\pi/2$ modulo $2\pi$, which is impossible for odd $n$.

A single appearance of each bond yields an odd sum $s$. The shifts on the states with $k=0$ and $k=2\pi/n$ differ. Thus the one-period eigenphase gap changes by a nonzero term of order $h^2$. Conjugation leaves the eigenphase gap invariant. No endpoint processor can turn this word into a second-order formula. Consistency requires at least one call per bond, so a single repeated bond is necessary.

## Why three parallel rounds still fail

With three disjoint-bond rounds, a repeated bond uses exactly two rounds. Its two neighbors both occur in the remaining round, once each. Repeated bonds are therefore independent. In the oriented sum, the two coefficients on edges incident to a repeated bond cancel: both neighboring pulses are at the same round and each encounters the same two fractions in opposite orientations. That cancellation uses neither positivity nor a particular split.

If $S$ is the set of repeated bonds, $n-2|S|$ edges have once-used bonds on both ends. This count is odd and each of these edges contributes $+1$ or $-1$ to $s$. The eigenphase-gap obstruction remains.

## A schedule that attains both bounds

For odd $n$, remove one bond $S$. Color the remaining bond path into two matchings $A,B$. Alternate four recurring rounds $A_1,S_{1/2},B_1,S_{1/2}$ and use the two outer half rounds for matching $A$ as prescribed by the [merged symmetric word](odd_cycle_transversal.md#build-a-shortest-word). With five sites, take bond 0 as the repeated bond, put bonds 1 and 3 in matching $A$, and put bonds 2 and 4 in matching $B$. The physical circuit for $r$ periods uses $6r+2$ native calls and $4r+1$ parallel rounds.

For even $n$, alternate the two matchings directly and merge the half-matching boundaries. Every adjacent pair needs different rounds, so two are optimal. A one-bond-per-term word already attains the minimum call count.

The argument fixes the bond dictionary and disjointness rule. Broader simultaneous controls and alternating distinct periods define different scheduling problems.
