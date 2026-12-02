# From splitting methods to odd-cycle pulse costs

A simulator can run each native Hamiltonian term on command. It wants the
evolution of their sum, approximated by repeating the same short pulse
sequence. The question is how many commands each period needs when a
correction may be applied once at each endpoint.

The educational source is Sergio Blanes, Fernando Casas, and Ander Murua,
[*Splitting methods for differential equations*](https://doi.org/10.1017/S0962492923000077),
*Acta Numerica* **33** (2024), 1–161. Use the
[open arXiv version 3](https://arxiv.org/html/2401.01722v3), revised 7 May
2024, for the sections below. The review supplies the mathematics of
splitting and processing. The graph pulse count and the spectral obstruction
on rings come from this project.

| Read in the review | Bring into the project |
|---|---|
| [§1.1, Lie–Trotter and Strang methods](https://arxiv.org/html/2401.01722v3#S1.SS1) | First-order and symmetric second-order splitting, including the many-term palindrome. |
| [§1.3, Adjoint method, conjugate method](https://arxiv.org/html/2401.01722v3#S1.SS3) | The connection between reversing the sign of the step, taking the inverse, and cancellations from symmetry. |
| [§2.2, Order conditions I](https://arxiv.org/html/2401.01722v3#S2.SS2) | Use the Baker–Campbell–Hausdorff (BCH) expansion to express the error in the logarithm of a product. The second-degree terms are pair commutators. |
| [§4.5, Processing and long-term precision](https://arxiv.org/html/2401.01722v3#S4.SS5) | Conjugate a repeatedly applied kernel by a step-size-dependent change of coordinates. The intermediate processors cancel in the repeated word. |

## Translate the setting

| Review notation | Project notation | Interpretation |
|---|---|---|
| $`F_j`$ | $`X_j=-iH_j`$ | The generator of one native evolution. Using anti-Hermitian generators means each real-time exponential is unitary. |
| $`h`$ | $`h`$ | A simulation step size. The simulator takes $`r`$ steps for total simulated time $`T=rh`$. |
| $`\psi_h`$ or $`\Psi(h)`$ | $`K(h)`$ | The pulse word that repeats. Each factor is an exponential of a fixed native generator with a constant coefficient multiplying $`h`$. |
| $`\pi_h^{-1}\circ\psi_h\circ\pi_h`$ | $`P(h)^{-1}K(h)P(h)`$ | One processed step. Repeating it $`r`$ times gives $`P(h)^{-1}K(h)^rP(h)`$. |

Second order means an operator-norm local error $`O(h^3)`$ for the
processed step. A telescoping sum for products of unitaries bounds the
finite-time error by $`O(Th^2)`$ for a fixed finite Hamiltonian.
The [model](../science/model.md) gives the precise assumptions and resource
counts.

## From a commutator to a cycle

Multiply just two pulses to second degree. With order interpreted as the
written matrix product, the logarithm of
$`e^{hX_u}e^{hX_v}`$ has coefficient $`+\tfrac12`$ on
$`h^2[X_u,X_v]`$. Flipping the factors flips the sign. A zero
commutator contributes no constraint. Draw a vertex for each native
generator and an edge precisely where a pair commutator is nonzero.

In the project, the first derivative of a small processor made of these same
pulses is a linear combination of the native generators. Conjugation adds a
difference of two vertex coefficients to each edge coefficient. These changes
sum to zero around a cycle because each vertex enters once with each sign.
Along an odd cycle whose terms each fire only once, the original edge
coefficients sum to a nonzero half-integer. Independence of edge commutators
turns this coefficient obstruction into an operator error. The repeated terms
therefore have to meet every odd cycle. Let $`\tau_{\mathrm{odd}}(G)`$ be
the minimum number of vertices whose deletion leaves a bipartite graph. The
[graph theorem](../science/odd_cycle_transversal.md) attains the resulting
bound of $`n+\tau_{\mathrm{odd}}(G)`$ recurring pulse calls.

## Work through five bonds

Number the bonds of a ring from $`0`$ through $`4`$. Remove bond
$`0`$ from the interaction graph. The remaining four vertices form a
path and two independent sets $`A=\{1,3\}`$ and $`B=\{2,4\}`$.
Here an independent set contains no pair of adjacent vertices. Let
$`A_a`$ and $`B_a`$ denote a pulse of relative duration $`a`$
on each member of the respective set. Let $`S_a`$ denote a pulse of that
duration on bond $`0`$. The one-period palindrome is

```math
A_{1/2}\,S_{1/2}\,B_1\,S_{1/2}\,A_{1/2}.
```

Each bond receives total relative duration one. The end of one period and
start of the next form consecutive half-blocks $`A_{1/2}`$. Terms in
$`A`$ commute, so those half-blocks combine into $`A_1`$.
Over $`r`$ periods the result charges $`6r+2`$ bond calls and
$`4r+1`$ disjoint-bond rounds. The half-blocks at the beginning and
end stay in the count. For an even ring the two alternating matchings already
supply a two-round recurring sequence.

## Why a different endpoint unitary cannot fix three rounds

For the phased model in [Phased rings](../science/phased_rings.md), the
one-excitation states with definite momentum diagonalize the target. In a
given momentum state, every oriented adjacent-bond commutator makes the
same contribution to the leading eigenphase shift. A three-round schedule
on an odd ring forces an odd, nonzero sum of these contributions, even
when a bond may appear in two rounds with signed durations. Two momentum
states acquire different shifts at hop phase $`\phi=\pi/4`$, so the
change affects an energy gap. Any endpoint unitary applied by conjugation
preserves the spectrum and cannot remove that change.

The [milestone map](MILESTONES.md) explains the path from this example to
the general reasoning. For the distinction between shortest repeated
schedules and performance at a prescribed error, see the
[accuracy comparison](../science/accuracy_cost.md).

## Average complete circuits for a local occupation

Return to [§1.3](https://arxiv.org/html/2401.01722v3#S1.SS3) and write the
reverse word as $K(-h)^{-1}$. Keep the word or its reverse fixed for the
whole shot. At fixed $T=rh$, the quadratic logarithm term from
[§2.2](https://arxiv.org/html/2401.01722v3#S2.SS2) induces an $O(h)$
correction to the propagator. Reversing the word changes the sign of this
term, so averaging the two occupation expectations removes it. The
boundary-merged palindrome from [§1.1](https://arxiv.org/html/2401.01722v3#S1.SS1)
supplies a deterministic comparison.

As a separate check, lift each path in the density expansion to the
period-matched line. The occupied source and the measured site close a
pair of paths, and their winding difference sets the seam phase in the
interference term. At a real seam an odd winding has an imaginary
amplitude product on an odd ring and makes no contribution to the
occupation. At imaginary seams, independent averaging of the phases and
the two orders gives the two cancellations. Work out the first
commutator coefficients and compare the resulting costs in
[Local occupation settings](../science/occupation_settings.md).
