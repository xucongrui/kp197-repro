"""Regenerate the v1.46 figures and the Supplementary Table S7 CSV."""

import argparse
from pathlib import Path
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
SCRIPTS = {
    'Figure1': ('plot_figure1b_sankey.py', 'plot_figure1c.py', 'assemble_figure1.py'),
    'Figure2': ('04_rebuild_figure2.py',),
    'Figure3': ('make_figure3.py',),
    'Figure4': ('build_figure4.py',),
    'Figure5': ('make_figure5.py',),
    'Figure6': ('make_figure6.py',),
    'FigureS1': ('plot_panel_b.R', 'plot_panel_c.py', 'assemble_s1.py'),
    'FigureS2': (
        'figures3_plot_panel_a.py', 'figures3_plot_panel_b.py',
        'figures4_plot_panel_c.py', 'figures4_plot_panels_b_d.py', 'assemble_s2.py',
    ),
    'FigureS3': ('plot_figure_s3.py',),
    'FigureS4': ('plot_figure_s4.py',),
    'FigureS5': ('build_figure_s5.py',),
    'Supplementary_stats': ('mantel_within_lineage.py',),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('targets', nargs='*', metavar='TARGET',
                        help=' '.join(SCRIPTS))
    targets = parser.parse_args().targets or list(SCRIPTS)

    for target in targets:
        if target not in SCRIPTS:
            parser.error(f'unknown target: {target}')

    rscript = shutil.which('Rscript')
    if 'FigureS1' in targets and not rscript:
        parser.error('FigureS1 requires Rscript and the R packages ggplot2, svglite and ragg.')

    for target in targets:
        folder = ROOT / target
        output = folder / 'output'
        output.mkdir(exist_ok=True)
        for name in SCRIPTS[target]:
            script = folder / 'scripts' / name
            if name == 'plot_panel_b.R':
                frequencies = folder / 'input' / 'replicon_degree_rank_35.csv'
                command = [rscript, str(script), str(frequencies), str(output / 'FigureS2B')]
            else:
                command = [sys.executable, str(script)]
            print(f'--- {target}/{name}', flush=True)
            subprocess.run(command, check=True)


if __name__ == '__main__':
    main()
