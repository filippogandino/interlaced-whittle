# Validation runs — 23 December 2026

Six existing checks completed with **exit code 0**. All six stderr logs are empty. The scripts ran against copies of the original archives and stored outputs; the original simulation campaigns were not rerun.

| Source package | Script | Elapsed time (s) | Result |
| --- | --- | ---: | --- |
| Gandino_Ferrero_TSP_Overleaf_v12 | `audit.py` | 4.294 | Passed |
| Gandino_Ferrero_TSP_Overleaf_v12 | `check_experiments.py` | 5.793 | Passed |
| EXP093 | `verifica.py` | 1.735 | Passed |
| EXP095 | `verifica.py` | 2.838 | Passed |
| EXP096 | `verifica.py` | 2.508 | Passed |
| EXP097 | `verifica.py` | 4.023 | Passed |

## Checks performed

- **Overleaf v12, `audit.py`:** 144 trace/Fourier identities, six half-period cases, enumeration of 8,192 common-sign assignments, nine fractional quadrature comparisons, and checks of weights, local response and overlap coefficients. Maximum absolute discrepancies were 2.9144e-16 for trace/Fourier identities, 6.9389e-18 for common signs and 4.7740e-14 for fractional quadrature.
- **Overleaf v12, `check_experiments.py`:** checked stored EXP080, EXP084, EXP085, EXP086 and EXP087 outputs, including exact agreement of 864,000 values, group summaries, selected Holm-adjusted probabilities and the saved independent-null experiment. The integrated Gaussian rejection probability was 0.06928286875295239 with jackknife SE 0.012827019763035845. This script was passed the original-results ZIP directory and `Controllo_nulli_indipendenti_v2.zip`.
- **EXP093, `verifica.py`:** 72 power values verified.
- **EXP095, `verifica.py`:** 2,160 rates verified and 72 power values checked against EXP093.
- **EXP096, `verifica.py`:** 756 power values recalculated and 84 cross-experiment comparisons confirmed.
- **EXP097, `verifica.py`:** 384 configurations checked for power and false-positive rates under both procedures; 24 EXP093 power values confirmed.

## Logs

Each package directory contains separate stdout, stderr and JSON status files. The Overleaf v12 directory contains both `verification_*` (for `audit.py`) and `check_experiments_*` logs. Printed table labels and historical comparisons retain the terminology of the original scripts.

These checks establish the reported finite numerical identities and consistency of saved outputs. They are not a fresh generation of the original experimental data.
