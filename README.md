# Reproducibility companion for manuscript v15

**Error Covariance of Interlaced Whittle Estimates in Overlapping Windows**  
Filippo Gandino and Renato Ferrero  
Editorial revision dated 23 December 2026.

This companion collects the original simulation, analysis and algebra-verification material recovered for the article and supplement. The current scientific text is the separately supplied v15 manuscript. Historical manuscripts and README files inside the archived packages retain their original version numbers and do not replace that text.

## Start here

1. Read `COVERAGE.md` to identify the package corresponding to a particular table, figure or numerical check.
2. Verify file integrity with `python3 verify_manifest.py`.
3. Each package is already extracted into its own directory. Do not combine their contents: different experiments deliberately contain different scripts with the same names, such as `base.py`, `analisi.py`, `response.py` and `verifica.py`.
4. Read the README or experiment report in the selected package before running its code. Many scripts write their results into the working directory. Work in a copy to preserve the archived outputs.
5. Distinguish re-analysis of saved statistics from generation of new simulated records. A check of saved outputs does not rerun an entire Monte Carlo campaign.

## Which results are current?

The article uses the integrated calibration analyses in **EXP-093** and **EXP-097** for Tables IV and III, respectively. The older `panel_tables.py` and fixed-split summaries in the archived v12 project describe that historical version. They must not be used to overwrite the integrated-calibration tables in v14.

EXP-094 covers transfer between disturbance models; EXP-095 covers fixed and changing delays and the all-pass control; EXP-096 covers the seven tested amplitudes. EXP-091 and EXP-092 provide the underlying paired simulation design and the saved panel statistics. These related analyses reuse common replicate indices and are not independent replications of the baseline experiment.

The long-record experiments at 600,000 and 960,000 observations are included in `archives/Rolling_Power_checks_v2/` and `archives/Controllo_nulli_indipendenti_v2/`. The latter also contains the 360,000-observation control and the joint calibration algorithm.

## Running the archived material

The individual packages contain their original commands and dependency information. They use Python 3 and numerical packages including NumPy, SciPy, pandas and Matplotlib. The joint-threshold counting routines use a C++17 compiler. Some optional acceleration settings are documented in the relevant package; follow its README for the SciPy fallback.

For a quick check of saved panel statistics, extract EXP-093, EXP-095, EXP-096 or EXP-097 separately, change into the selected directory and run:

```bash
python3 verifica.py
```

The algebra and quadrature checks used by the paper are in `audit.py` in the archived v12 project. From that extracted project directory:

```bash
python3 audit.py
```

The v12 `check_experiments.py` accepts a directory containing `archives/risultati_EXP080/`, `archives/risultati_EXP084/`, `archives/risultati_EXP085/`, `archives/risultati_EXP086/` and `archives/risultati_EXP087/`. It optionally accepts `archives/Controllo_nulli_indipendenti_v2/` as a second argument. These checks operate on saved output statistics. Historical table numbers printed by this script refer to the earlier manuscript.

Some original scripts contain paths from the research workspace. Check the command-line options and path definitions before running them elsewhere. The collection preserves the archived implementations; it is not presented as a single installation or a universal one-command rerun.

## Market data

Raw market prices and return series are excluded. The code-only market archives preserve the analysis sources, configuration information and provenance of the extracted files. Saved result archives contain derived statistics for checking reported summaries. Regenerating the market analyses requires obtaining the provider data separately and reproducing the field selection, timestamps and alignment described in Section XII of the article and in the provenance material.

See `acquisition/README.md` for acquisition, VXX adjustment and SHA-256 verification. Both final inputs matched EXP-080 and EXP-084 byte-for-byte after rebuilding from the original caches. All 385 files in a partial fresh download matched the original cache. Full fresh acquisition was not tested.

The provenance archive documents the original acquisition and processing context. Its historical legal or provider notes are not a new verification of current redistribution terms. No provider data are bundled here.

## Validation scope

`validation/` records the checks executed while assembling this companion. The editorial revision did not regenerate the full Monte Carlo campaigns or the market input records. Archive inventories, hashes, selected existing algebra checks and re-analyses are reported separately from unexecuted regeneration commands. Mathematical proof review remains distinct from numerical checking.

## Distribution

Repository candidate for release v1.0.0. The public URL, software license and downloader version must be confirmed before release. Do not publish raw provider data. Historical packages retain their original code and documentation; no full Monte Carlo rerun is claimed.

For historical scripts expecting ZIP inputs, run `python3 pack_legacy.py` and use `legacy_zips/`. These reconstructed ZIPs have new archive hashes. Package contents retain their original paths.


## Licensing

Original source code and executable scripts are licensed
under the BSD 3-Clause License (see LICENSE-CODE).

Original documentation and redistributable scientific
results are licensed under the Creative Commons
Attribution 4.0 International License (CC BY 4.0)
(see LICENSE-CONTENT).

Third-party materials remain subject to their respective
license terms. Original financial market data are not
distributed and are not covered by these licenses.

The software was developed by Filippo Gandino with
AI-assisted programming using ChatGPT.
