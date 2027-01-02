"""Export only the two synthetic channels per setting for a precision check."""
import argparse
from pathlib import Path

import numpy as np
from scipy.io import savemat

from null_solver import ROOT
from report import POINTS, load, require
from transfer import parameters, link


def write_fields(target):
    # Paired columns in each 3-D array represent draw IDs 0 and 17.
    slots = 2*len(POINTS)
    H = np.empty((16, 16, slots), complex)
    G = np.empty((25, 16, slots), complex)
    R = np.zeros((6, 25, slots), complex)
    users = []
    for i, point in enumerate(POINTS):
        cfg = parameters(*point)
        rec = load(ROOT, i)
        u = cfg["user"]
        require(rec["description"]["users"] == u, "channel size")
        h, g, r, _ = link(cfg, 0, 18)
        for j, idx in enumerate((0, 17)):
            slot = 2*i+j
            H[:, :, slot] = h[idx]
            G[:, :, slot] = g[idx]
            R[:u, :, slot] = r[idx]
            users.append(u)
    require(len(users) == 70, "witness bank")
    with Path(target).open("xb") as f:
        savemat(f, dict(H=H, G=G, R=R, users=users), do_compression=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    write_fields(parser.parse_args().target)
