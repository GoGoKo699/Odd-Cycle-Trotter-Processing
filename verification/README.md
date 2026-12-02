# Reproduce the finite checks

Run from the repository root.

```sh
python -m pip install -r verification/requirements.txt
python verification/check_processing.py
python verification/compare_occupation_settings.py
```

- The graph checker constructs and verifies processed words in exact rational arithmetic for all 1,099 labeled simple graphs on one through five vertices.
- The round checker enumerates all legal three-round bond support patterns on the three-, five-, and seven-site rings. It checks the signed circulation, including unequal positive and signed subdivisions of repeated bonds.
- The matrix checker evaluates all 120 once-use orderings of the five-bond ring. The best maximum eigenphase discrepancy divided by $h^2$ approaches $1/5$. The processed schedule has cubic local error and quadratic error at fixed $T=1$.

The graph and round checks validate finite instances of the analytic arguments. The spectral comparison uses floating-point matrices in the one-excitation sector.

The occupation comparison prints CSV tables for five, seven and nine sites at `T=1`. It maximizes the absolute bias over readout sites and diagonal fillings, computes the line reference by summing squared Bessel amplitudes over images of each source residue, and reports the exact-evolution finite-size bias, step bias and total line error separately. The full proof and exact coefficient ranks are in [Twist-Averaged-Quantum-Dynamics](https://github.com/GoGoKo699/Twist-Averaged-Quantum-Dynamics/blob/4e98c51c66053aeabbdf79546f24f8b7decde28e/science/odd-ring-settings.md).
