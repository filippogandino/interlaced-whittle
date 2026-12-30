# Error dependence and calibration transfer in interlaced Whittle estimation

Filippo Gandino and Renato Ferrero

## Reproducibility companion - version 2.0.0

This repository accompanies the manuscript prepared for
Signal Processing.

The study investigates error dependence, spectral separation,
calibration transfer under relative delays, and statistical
power in interlaced Whittle estimation.

## Reproduction package

The complete reproduction package is distributed as a
release asset:

https://github.com/filippogandino/interlaced-whittle/releases/tag/v2.0.0

Download Reproducibility_Signal_Processing_v26.zip
and extract it into a separate directory.

Install the required Python packages:

    python3 -m pip install numpy pandas scipy matplotlib

From the extracted directory, run:

    sha256sum -c SHA256SUMS
    python3 tables.py > regenerated.txt
    diff -u tables.txt regenerated.txt
    python3 plots.py

These commands reproduce seven table bodies and two figures
from archived numerical results. They do not rerun the full
Monte Carlo simulations.

Individual experiment archives contain simulation sources,
results, configurations and reproduction instructions.
Some experiments use reconstructed protocols, as documented
in the archive and supplementary material.

Optional segment caches are not required for table
reproduction and can be regenerated.

## Previous release

Version 1.0.0 remains available:

https://github.com/filippogandino/interlaced-whittle/releases/tag/v1.0.0

The earlier documentation and experimental material are
preserved in that release. Historical financial analyses
are not part of the current manuscript.

## Licensing

Original source code is licensed under BSD-3-Clause
(see LICENSE-CODE).

Original documentation and redistributable scientific
results are licensed under CC BY 4.0
(see LICENSE-CONTENT).

Third-party materials remain subject to their respective
license terms. Original financial market data are not
distributed.

## Citation

Please cite the associated manuscript and this release.
See CITATION.cff.
