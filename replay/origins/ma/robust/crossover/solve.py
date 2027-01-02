"""Regenerate all four state exchanges for the independent MATLAB check."""
import argparse
import subprocess
import sys
from pathlib import Path
import numpy as np
from blocks import HERE, exchange
from canonical import scatter

cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument('destination',type=Path)
args=cli.parse_args()
subprocess.run([sys.executable,'-B',str(HERE/'blocks.py'),'--solve',str(args.destination),'--mat'],
               check=True)
for i in range(0,50,5):
    ids=np.arange(i,i+5)
    exchange(args.destination/f'noise-{i:02d}.mat',ids=ids,noise=scatter(ids))
