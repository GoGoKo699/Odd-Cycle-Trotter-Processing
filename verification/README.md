# Reproduce the finite checks

Run from the repository root.

```sh
python -m pip install -r verification/requirements.txt
python verification/check_processing.py
```

- The graph checker constructs and verifies processed words in exact rational arithmetic for all 1,099 labeled simple graphs on one through five vertices.
- The round checker enumerates all legal three-round bond support patterns on the three-, five-, and seven-site rings. It checks the signed circulation, including unequal positive and signed subdivisions of repeated bonds.
- The matrix checker evaluates all 120 once-use orderings of the five-bond ring. The best maximum eigenphase discrepancy divided by $h^2$ approaches $1/5$. The processed schedule has cubic local error and quadratic error at fixed $T=1$.

The graph and round checks validate finite instances of the analytic arguments. The spectral comparison uses floating-point matrices in the one-excitation sector.
