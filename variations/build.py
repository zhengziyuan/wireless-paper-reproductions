"""Package only verified numerical inputs and code for the six parameter trials."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import audit_run as ar

STUDIES=["run.py","audit_run.py","robust_echo.py","echo_step.py","hotspot.py","coop.py","ma.py","isac.py","comm.py","sense.py","midpoints.py","compare_echo.py","view.py","test_variations.py","tighten_echo.py","power_check.py","trends.py","verify_variations.m","verify_midpoints.m"]
LINKS='38e3ba7675d98c831c96365ff66d0df11d8a7dc27c024e151d5c2ea15b1c1526'


def contents():
    out={}
    for study in ar.PAPERS:
        for name,data in ar.files(study):
            if name in STUDIES:
                continue
            k='replay/'+ar.GEOMETRY.get(name,name)
            ar.require(out.setdefault(k,data)==data,'model file conflict')
    ar.require(len(out)==69,'62 Python files and 7 numerical inputs')
    for f in ['example-files.json','requirements.txt','origins/coop/six_links.m']:
        out['replay/'+f]=ar.read_bytes(ar.ROOT/f)
    ar.require(ar.digest(out['replay/origins/coop/six_links.m'])==LINKS,'MATLAB geometry')
    for name in STUDIES:
        out['variations/'+name]=ar.read_bytes(HERE/name)
    out['README.md']=ar.read_bytes(HERE/'RUN.md')
    out['LICENSE']=ar.read_bytes(HERE.parent/'LICENSE')
    ar.require(len(out)==93 and all(k.endswith(('.py','.m','.json','.txt','.md','LICENSE'))
                                    or k=='replay/origins/isac/draws/m4k2.csv' for k in out),
               'package inventory')
    return out


def build(path):
    files=contents()
    with ZipFile(path,'x') as z:
        for k,b in sorted(files.items()):
            key=ZipInfo('wireless-variations/'+k,(2027,1,1,0,0,0))
            key.create_system=3
            key.external_attr=0o100644<<16
            z.writestr(key,b,compress_type=ZIP_DEFLATED,compresslevel=9)
    with ZipFile(path) as z:
        ar.require(z.testzip() is None and len(z.namelist())==len(files)
                   and all(z.read('wireless-variations/'+k)==v for k,v in files.items()),'archive check')
    print(sha256(path.read_bytes()).hexdigest(),path.name)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    build(parser.parse_args().out)
