# Market data acquisition — TSP v15
Python 3.9+, IANA timezone data, Node.js/npm. The acquisition scripts retain the original processing logic and accept a DUKASCOPY_PACKAGE environment override for version pinning. The original dukascopy-node version is unknown; record the version used (node --version, npm --version, inspect the installed package.json in the npm npx cache). Do not assume newly downloaded prices match the historical snapshot.

Run from this directory:

    python3 prepara_serie_finanziarie_duka.py --test
    python3 prepara_serie_finanziarie_duka.py
    python3 prepara_serie_finanziarie_duka_2026.py
    python3 prepara_input.py --historical serie_finanziarie_2021_2025_duka/prezzi_allineati.csv --2026 serie_finanziarie_2026_duka/prezzi_allineati.csv --output inputs

The new preparation script reconstructs the documented historical VXX correction (divide subsequent prices cumulatively by four on each of the three split dates), preserving the original CSV formatting rule for VXX. It refuses incompatible jumps, including already-adjusted provider quotes. It copies the 2026 file unchanged. It compares SHA-256 against EXP-080 and returns status 2 on mismatch. Do not bypass the historical hash checks in the analysis scripts. Only matching inputs should be copied to EXP080/EXP084. Keep caches and prices private; no market data are included. On 23 December 2026, both aligned CSVs and both final experiment inputs were reconstructed byte-for-byte from original caches on the authors' workstation. A partial fresh download yielded 385 identical files, zero differences and zero unmatched files. Full fresh acquisition was not tested. The correction is a reconstruction, not the recovered original source file.

Verified environment: Python 3.14.4, Node.js 22.22.1, npm 9.2.0. The default downloader is pinned to dukascopy-node 1.52.0, identified in the npm cache after the reproducibility check. The version used for the original historical acquisition was not independently recorded. Use separate writable caches for fresh downloads.

SHA-256 of aligned historical CSV: `35a4efa5dac9bb618d2e4ad3837a9b91da57d86ac539d288c656a9536c82d048`. Final historical input: `ce1db408b2ebb217b7ccb19d82d7fd0c56932457384d927d778536e24ee0e4e6`. Both 2026 files: `987364c36cd5e622c390d86e618602aa25b228876f9207bdbed730994cbd4955`.
