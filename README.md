# KP197 manuscript analysis and figure scripts

This repository contains the statistical and plotting scripts used for the KP197 manuscript reproduction package v1.46.2, including the normalized Supplementary Fig. S5 input filename.

## Running the scripts

The scripts expect the input tables and figure assets from the matching manuscript reproduction package. Use a working copy of that package. Place these files in its `Figure_repro/` directory, preserving the repository's relative paths and the package's existing inputs. The repository itself does not contain those inputs.

Set up Python using [requirements-audit.txt](requirements-audit.txt). Supplementary Fig. S1 also requires R and the packages listed there.

From the populated `Figure_repro/` directory:

```sh
python rebuild.py
python rebuild.py FigureS5
python rebuild.py Supplementary_stats
```

The first command runs the figure builds and the Supplementary Table S7 analysis. The other commands run individual targets. Outputs are written to each target's `output/` directory.
