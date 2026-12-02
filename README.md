# Odd-Cycle Trotter Processing

**How many native pulses does a repeated second-order Trotter step need?** With a fixed Hamiltonian split and independent nonzero pair commutators, the minimum is one pulse per term plus one for each vertex in a smallest set whose removal makes the commutation graph bipartite. A symmetric schedule with merged boundaries attains this count using forward pulses.

A nearest-neighbor hopping ring makes the obstruction observable. On an odd ring at the specified hopping phase, every three-round schedule shifts a target energy gap at leading order. Endpoint conjugation preserves the gap. Four parallel rounds suffice, and the five-site construction uses six recurring pulses.

For **local site occupation**, three recurring rounds can suffice with a choice of complete circuit at the start of each shot. With [Twist-Averaged-Quantum-Dynamics](https://github.com/GoGoKo699/Twist-Averaged-Quantum-Dynamics), we show that two settings at a real seam, or four when the seam is restricted to `+i` and `−i`, give second-order weak step bias and cancel winding through fewer than twice the ring length in hopping insertions. See the [settings and costs](science/occupation_settings.md).

| Setting | Sharp result |
| --- | --- |
| Native pulse word with endpoint processing | $n+\tau_{\mathrm{odd}}(G)$ recurring calls |
| Even nearest-neighbor hopping ring | Two disjoint-bond rounds per period |
| Odd phased hopping ring | Four disjoint-bond rounds per period |
| Odd ring restricted to three rounds | Best leading one-period norm error is $h^2/n$ |

Here $\tau_{\mathrm{odd}}(G)$ is the fewest vertices one must remove to leave a bipartite graph, and $h$ is the simulated time per period. The pulse theorem charges a fixed normalized native word. The ring converse also applies with arbitrary endpoint conjugation on the simulated sector.

## Read the science

- [Access model, error and charged resources](science/model.md)
- [Graph lower bound and shortest pulse construction](science/odd_cycle_transversal.md)
- [Phased rings and the three-round obstruction](science/phased_rings.md)
- [Sharp three-round error and fixed-time cost](science/accuracy_cost.md)
- [Local occupation, seam choice and randomized schedule cost](science/occupation_settings.md)
- [Sources and attribution](references/RELATED_WORK.md)

## Learn and reproduce

The educational anchor is Sergio Blanes, Fernando Casas and Ander Murua's *Splitting methods for differential equations*. Start with the [source bridge](learning/BLANES_CASAS_MURUA_BRIDGE.md) and work through the [30 milestones](learning/MILESTONES.md).

```sh
python -m pip install -r verification/requirements.txt
python verification/check_processing.py
python verification/compare_occupation_settings.py
```

The [verification guide](verification/README.md) records the finite checks and what they cover.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
