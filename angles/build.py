"""Build a standalone checked Figure 4/5 numerical package, with no result data."""
import argparse
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED

HERE=Path(__file__).resolve().parent
FIRST='f67080d1e741cadebef047882de3cb156a0c6d281478d201965441fb59273723'
EXTRA={
    "polish/wave_inputs.py": "cf3ae63d76d719fe9d868b1f89c94ac55d6d41594e965dbb8d47388fb60b8053",
    "polish/check_polish.m": "400bae0dc21bfba8912e35ec9cb6c871b8b16c94e544977792c8c82fa8ac0652",
    "six_links.m": "38e3ba7675d98c831c96365ff66d0df11d8a7dc27c024e151d5c2ea15b1c1526",
    "polish/block_finish.py": "eb5a6e4e8c32681f51636f49f5e2f559658bf2b68f8a364429a942f1d90f62ba"
}
LOCAL=['angles45.py','chart45.py','curvature.py','check45.py','verify_curvature.m','RUN.md']


def assemble(root=HERE.parent,here=HERE,coop=None,base=None):
    if coop is None:
        coop=root/'replay'/'origins'/'coop'
    if base is None:
        base=root/'start'/'fig45.zip'
    if sha256(base.read_bytes()).hexdigest()!=FIRST:
        raise ValueError('base source package')
    with ZipFile(base)as z:
        files={n[6:]:z.read(n)for n in z.namelist() if n!='fig45/RUN.md'}
    for k,h in EXTRA.items():
        raw=(coop/k).read_bytes()
        if sha256(raw).hexdigest()!=h:
            raise ValueError(k)
        files['origins/coop/'+k]=raw
    for k in LOCAL:
        files[k]=(here/k).read_bytes()
    if len(files)!=27 or not all(k.endswith(('.py','.m','.md','.txt','LICENSE')) for k in files):
        raise ValueError('unexpected content')
    return files


def package(dest,files):
    with ZipFile(dest,'x')as z:
        for k,b in sorted(files.items()):
            m=ZipInfo('checked45/'+k,(2027,1,1,0,0,0))
            m.create_system=3
            m.external_attr=0o100644<<16
            z.writestr(m,b,compress_type=ZIP_DEFLATED,compresslevel=9)
    print(sha256(dest.read_bytes()).hexdigest(),dest.name)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    package(parser.parse_args().out,assemble())
