# Map from manuscript v15 to the archived material

Table and section numbers below refer to the v15 article and its technical supplement.

| Manuscript content | Main archived material | What is supplied / qualification |
| --- | --- | --- |
| Figure 1: covariance-profile example | Current `main.tex` in the separate v15 source package | Analytic drawing instructions and numerical settings are embedded in TikZ. |
| Figure 2 and finite overlap calculations | `archives/Gandino_Ferrero_TSP_Overleaf_v12/`: `figures/overlap.py`, `figures/overlap.csv`, `figures/plot.py` | Original finite contractions and plotting scripts. The v15 figure values are embedded in its source. |
| Table I: covariance checks | `archives/TSP_Theory_v2/`: `simulations/`; archived v12 `coefficients.py`, `response.py` | Original Gaussian, fractional and fixed-gain simulation code and saved results; updated coefficient/quadrature checks in v12. |
| Table II: complete crossed Pearson statistic | `archives/TSP_Theory_v2/`: `simulations/rolling.py` and associated results | Original Gaussian limiting-experiment simulation. |
| Table III: eight estimators with integrated calibration | `archives/EXP091_092/` and `archives/EXP097/` | Paired simulation design, saved panel scores, integrated calibration, uncertainty calculations and checks. Use EXP-097 for the current table. |
| Table IV: full/interlaced Whittle across innovation correlations | `archives/EXP091_092/` and `archives/EXP093/` | Shared panel design and integrated re-analysis. Use EXP-093 for the current table. |
| Figure 3, left: transfer of a synchronous cutoff across delays | `archives/EXP095/` | Generator, saved scores, transferred-threshold analyses, fixed-delay, changing-delay and all-pass controls. |
| Figure 3, right: power across seven amplitudes | `archives/EXP096/` | Simulation and analysis code, saved replicate statistics and curves; references to the paired EXP-093/097 values. |
| Transfer between disturbance models | `archives/EXP094/` | Analysis scripts, joint counting code and saved results; relies on the shared panel design. |
| Tables V and VI: financial illustrations | `market_code/codice_EXP080_081_082/`, `market_code/codice_EXP084/`, `archives/risultati_EXP080/`, `archives/risultati_EXP084/` | Code-only extractions and derived output statistics. Regeneration requires external provider data; raw prices and returns are excluded. |
| Historical sensitivity controls EXP-085–087 | `archives/EXP085_086_087/` and `archives/risultati_EXP085/`–`archives/risultati_EXP087/` | Original source and saved statistics used by the corresponding sensitivity analyses and historical comparisons. |
| Section VIII: local response and the finite-scale example | `archives/Fractional_EWMA_checks/`; archived v12 `response.py`, `scaling_check.py`, `scaling_check.txt` | Original ARFIMA/EWMA code, numerical quadrature, paired checks and finite-scale simulation output. |
| Sections IX and XVIII–XIX: long-record power | `archives/Rolling_Power_checks_v2/` | Gaussian limiting-experiment and direct nonlinear simulations, saved results at 120,000, 360,000, 600,000 and 960,000 observations, analysis and checking scripts. |
| Supplement Table VII and the three-null calibration | `archives/Controllo_nulli_indipendenti_v2/` | Saved synthetic statistics at 360,000, 600,000 and 960,000 observations, simulation code, joint calibration recursion and analyses. |
| Section XIII: independent algebra checks | Archived v12 `audit.py` and its local dependencies; `archives/TSP_Theory_v2/` | Finite covariance contractions, common-sign enumeration, quadrature and overlap checks. These are numerical checks, not substitutes for proof review. |
| Input provenance and alignment | `acquisition/`, `archives/TSP_v9_provenienza_e_verifica_licenze/`, code-only market archives, and Section XII of the current article | Original preparation scripts, historical provenance notes and processing sources. Provider data must be obtained separately; the acquisition directory includes the verified VXX split-adjustment step. |

## Historical version boundaries

- The archived v12 source is retained because it contains the original checking and plotting scripts. Its manuscript, table-update script and layout checks are historical.
- The current source archive is `Gandino_Ferrero_TSP_Overleaf_v15.zip` and is distributed separately.
- Each experiment's README or report defines its own axis order, replicate identifiers, calibration law and dependencies. Keep those definitions when comparing outputs.
- The v15 revision changes exposition, bibliographic references and availability information. It does not create a new experiment or change the numerical results.
