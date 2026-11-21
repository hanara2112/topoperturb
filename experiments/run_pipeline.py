"""Prepare one representation, check the tests, and analyze the real knockdowns."""
import argparse
import subprocess
import sys
from pathlib import Path

import config


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    config.add_representation_option(parser)
    args = parser.parse_args()
    options = [] if args.n_pcs is None else ["--n-pcs", str(args.n_pcs)]
    for script in ("prepare_data.py", "synthetic.py", "calibration.py", "knockdowns.py"):
        subprocess.run([sys.executable, Path(__file__).with_name(script), *options], check=True)
