# KP197 analysis and figure scripts

Statistical analysis and plotting code for the study of 197 clinical
*Klebsiella pneumoniae* isolates from 165 patients (lineages ST23/K1, ST11 and
ST37). The project repository is available at
<https://github.com/xucongrui/kp197-repro>.

The repository contains code only. It reproduces the main figures (Figures 1-6),
the supplementary figures (Supplementary Figs. S1-S5) and the within-lineage
permutation analysis reported as Supplementary Table S4.

## Contents

| Path | Produces |
| --- | --- |
| `Figure1/` ... `Figure6/` | Main-text Figures 1-6 |
| `FigureS1/` ... `FigureS5/` | Supplementary Figs. S1-S5 |
| `Supplementary_stats/` | Supplementary Table S4 (within-lineage Mantel-type permutation tests) |
| `rebuild.py` | Entry point that runs the targets above |
| `requirements-audit.txt` | Pinned package versions and the tested Python and R versions |

Some directory and file names retain labels from earlier drafts of the
manuscript (for example `Figure4C_*`, `FigureS2/scripts/figures3_*`). These are
internal identifiers only; the mapping to the published display items is the one
given in the table above.

## Input data

The input tables and figure assets are **not** distributed in this archive.

The values underlying the published figures and supplementary analyses are
available with the article as Supplementary Data 1-17. Those files are organised
for reading rather than as script inputs, so their names and layout do not
correspond one-to-one with the files the scripts expect; reproducing a figure
from them requires assembling the input tables under the relative paths each
script uses.

For the assembled input bundle, including figure assets such as the original
gel-image archive expected by Supplementary Fig. S5, contact the corresponding
author. Individual-level clinical and demographic data are not
publicly available owing to patient privacy considerations and restrictions
under the study's ethics approval, as stated in the article's data availability
statement.

Raw sequencing data for the 197 cohort isolates are deposited in the Genome
Sequence Archive of the National Genomics Data Center under accession
CRA056192.

## Running the scripts

Install Python dependencies from [requirements-audit.txt](requirements-audit.txt).
Supplementary Fig. S1 additionally requires R and the packages listed there.

Place the input files in the directories expected by the scripts, keeping the
repository layout intact. Run these commands from the directory containing
`rebuild.py`.

```sh
python rebuild.py                      # all targets
python rebuild.py FigureS5             # a single figure target
python rebuild.py Supplementary_stats  # the Supplementary Table S4 analysis
```

Outputs are written to each target's `output/` directory.

## Licence

MIT. See [LICENSE](LICENSE).
