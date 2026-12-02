# The exact recurring pulse count

Let $n=|V|$ and let $\tau_{\mathrm{odd}}(G)$ be the minimum size of a vertex set whose deletion leaves a bipartite graph. Under the [native-pulse model](model.md), the optimum number of recurring calls for processed second order is

```math
N_{\mathrm{pulse}}^{\min}= n+\tau_{\mathrm{odd}}(G).
```

The upper construction uses positive coefficients. The converse also permits negative coefficients and any fixed finite same-dictionary endpoint processor. For heterogeneous positive costs $w_v$ per use of vertex $v$, the same argument gives the optimum $\sum_v w_v+\min_S\sum_{v\in S}w_v$, with the minimum over the same deletion sets.

## Why an odd cycle forces repetition

Write $X_v=-iH_v$ and $X=\sum_v X_v$. Orient each edge once and write the second-order term of the logarithm as

```math
\log K(h)=hX+h^2\sum_{i\to j}c_{ij}[X_i,X_j]+O(h^3).
```

If $i$ and $j$ each appear once, consistency fixes both pulse coefficients to one. The Baker–Campbell–Hausdorff expansion gives $c_{ij}=+1/2$ when $i$ precedes $j$ and $-1/2$ in the reverse order. Extending antisymmetrically lets us follow an edge in either direction. For $\log P(h)=h\sum_v p_vX_v+O(h^2)$, the change in $c_{ij}$ under $P(h)^{-1}K(h)P(h)$ is $p_j-p_i$. These changes sum to zero around any oriented cycle.

Now suppose no vertex on a given odd cycle is repeated. Its original oriented coefficient sum is half an odd integer, so it cannot vanish. Linear independence of the edge commutators requires every processed coefficient to vanish if the formula is second order. The repeated vertices must therefore meet every odd cycle. Since each vertex appears at least once, this requires at least $n+\tau_{\mathrm{odd}}(G)$ calls.

This argument works on the recurring word after commuting pulses past compatible neighbors and fusing identical generators. If a fusion crosses the chosen period boundary, a cyclic shift of the cut conjugates the period by a fixed product of native pulses and changes only the endpoint processor. Summing the coefficients of a term is invariant under these moves.

## Build a shortest word

Take a minimum deletion set $S$. Bipartition the rest into independent sets $A$ and $B$. Let $A_c$ be the product of coefficient-$c$ pulses of vertices in $A$, and define $B_c$ similarly. Within an independent set these pulses commute. Choose any ordering for the coefficient-$1/2$ pulses $S_{1/2}$ and use $S_{1/2}^{\mathrm{rev}}$ for the reverse order. Set

```math
Q=S_{1/2}B_1S_{1/2}^{\mathrm{rev}},\qquad
K=A_1Q,\qquad P=A_{1/2}.
```

Then $P^{-1}KP=A_{1/2}QA_{1/2}$ is a consistent palindrome, so its quadratic logarithm term vanishes by time symmetry. The physical implementation of $r$ steps is

```math
A_{1/2}Q(A_1Q)^{r-1}A_{1/2}.
```

It uses $r(n+|S|)+|A|$ forward native pulses. The identity already combines the outer half pulses across period boundaries.

## What the lower bound adds

The attaining sequence is a symmetric splitting with its boundaries merged. The graph theorem certifies the minimum over the stated model, including nonpalindromic words, rather than requiring a search over palindromes. By comparison, a single standalone step with no endpoint processing or periodic reuse needs $n+\tau_{\mathrm{vc}}(G)$ pulses under the same assumptions. Here $\tau_{\mathrm{vc}}$ is the minimum vertex cover size. Every edge between two once-used terms has a nonzero second-order coefficient, so the repeated vertices must cover all edges. A palindrome splits the cover terms around the commuting complement and attains the bound.

Every finite graph can be represented by independent edge commutators. Put one qubit on each edge. For each edge give one endpoint a Pauli $X$ contribution and the other a Pauli $Z$ contribution, then sum those contributions into the supplied native generators. The nonzero edge commutators are proportional to $Y$ on different qubits. Isolated vertices can be supplied on separate qubits. The following [nearest-neighbor ring example](phased_rings.md) uses nearest-neighbor bond controls and gives a stronger converse for the endpoint processor.
