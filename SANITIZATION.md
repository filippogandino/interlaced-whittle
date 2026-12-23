# Public release preparation

The public source distribution differs from the original
experimental snapshot in the following respects:

- Obsolete machine-specific paths were removed from both
  copies of the entropy computation module.
- The default local input directory was replaced with a
  relative path.
- Absolute execution paths in validation logs were anonymized.
- The default Dukascopy downloader was pinned to version 1.52.0.

No numerical estimation routines were intentionally modified.
Historical results and their original provenance hashes
were preserved.

After sanitization, the EXP086 smoke test was successfully
executed using:

    python3 -u run.py --prova --workers 2 --limite 1

This test confirms functional execution, but does not constitute
a complete numerical replication of the original experiments.

Historical checkpoints may be incompatible with the public
source hashes. New runs should use fresh output directories.
