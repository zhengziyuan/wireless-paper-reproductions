"""Export only geometry and large-scale link gains for same-input MATLAB replay."""
import argparse
from dataclasses import replace
from pathlib import Path
from scipy.io import savemat

from geometry import links, need
from sweep import cases


def key(cfg):
    return f"p{int(cfg.signed)}_{int(100*cfg.single)}_{cfg.cells}"


def fields():
    data = {}
    for plain in cases():
        for signed in (False, True):
            cfg = replace(plain, signed=signed)
            if key(cfg) in data:
                continue
            s = links(cfg)
            gain = s.pop('gain')
            gain['gr_gain'] = gain.pop('gr')
            s.update(gain)
            data[key(cfg)] = s
    need(len(data) == 22, 'all array geometries')
    return data


def export(path):
    with path.open('xb') as out:
        savemat(out, fields(), oned_as='column', do_compression=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', type=Path)
    export(parser.parse_args().path)
