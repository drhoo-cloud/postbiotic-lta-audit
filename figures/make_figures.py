#!/usr/bin/env python3
"""Draw every figure of the manuscript and its supplement, in order.

Two scripts draw a pair of panels each and are followed by a script that
redraws one of the pair in its final form, so the order below matters.
"""
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
ORDER = [
    "fig1_concept.py",
    "fig3_process_and_record.py",
    "fig4_reporting_set.py",
    "figS1_figS2_scores_and_contacts.py",
    "figS1_score_distribution.py",          # supersedes Figure S1 above
    "figS3_mprf.py",
    "figS4_figS5_localization_and_record.py",
    "figS5_strain_record.py",               # supersedes Figure S5 above
    "graphical_abstract.py",
]

for name in ORDER:
    print("==", name)
    subprocess.run([sys.executable, str(HERE / name)], check=True, cwd=HERE)
