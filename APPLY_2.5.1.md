# aharrsim 2.5.1: how to apply

Name, documentation and figure script, and one post-processing script with its result file. The solver and every result file of release 2.5.0 are
unchanged. `REPRODUCE.md` follows the numbering of the two manuscripts in their third version (the simulator paper as a software article, the benchmark
paper as a research article with its Additional file 1) and states where each command is run.

1. Copy the files of this folder over the repository (same paths): `CHANGELOG.md`, `CITATION.cff`, `README.md`, `REPRODUCE.md`, `pyproject.toml`,
   `aharrsim/__init__.py`, `paper/make_figs.py`, `validation/study_cl_timeouts.py`, `validation/study_review.py`, and the two new files
   `validation/ambient.py` and `validation/results/AM_ambient.json`.
2. Remove the thirteen old figure files, which the repository still tracks although `paper/figs/` is in `.gitignore`:
   `git rm paper/figs/fig*.png`
3. If the release is not made on 17 November 2026, put its date into `CITATION.cff` (`date-released`) and into the heading of the 2.5.1 entry of
   `CHANGELOG.md`.
4. Check, from the repository root: `pytest -q` (seven tests) and `python paper/make_figs.py` (fourteen figures into `paper/figs/`); from
   `validation/`: `python ambient.py` (rewrites `results/AM_ambient.json` without change).
5. Commit, tag `v2.5.1` and make the GitHub release; Zenodo then issues the DOI of the new version.
6. The manuscripts already name release 2.5.1 and say that the calculations were made with 2.5.0. Replace the marked placeholder
   "[DOI of release 2.5.1, to be added when it is archived]" by the DOI of the new version (`https://doi.org/10.5281/zenodo.…`):
   - simulator paper, three places: "Archived version" under Availability and requirements, "Availability of data and materials", and the
     reference entry of the software (Wrobel 2026);
   - benchmark paper, two places: "Availability of data and materials" and the reference entry of the software;
   - Additional file 1, one place: the reference entry of the software.
   This file itself need not be committed.
