"""Build the small six-solve package from the verified repo contents."""
from pathlib import Path
import argparse
import hashlib
import sys
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
REPLAY=ROOT/'replay'


def collect(root=ROOT, source=REPLAY, quick=HERE):
    sys.path.insert(0,str(source))
    from independent_examples import files, source_file, verify_path
    members={}
    local=files(source)
    for entry in local.values():
        for field in ('python_sources','numerical_inputs'):
            for k,digest in entry[field].items():
                f=source_file(k,source)
                name=f.relative_to(source).as_posix()
                data=f.read_bytes()
                if hashlib.sha256(data).hexdigest()!=digest:
                    raise ValueError(name)
                members['replay/'+name]=data
    if sum(k.endswith('.py') for k in members)!=61 or len(members)!=68:
        raise ValueError('unexpected numerical example inventory')
    for k in ('independent_examples.py','example_geometry.py','example-files.json','requirements.txt'):
        members['replay/'+k]=verify_path(k,source).read_bytes()
    members['README.md']=verify_path('INSTRUCTIONS.md',quick).read_bytes().replace(b'\r\n',b'\n')
    members['report.py']=verify_path('report.py',quick).read_bytes().replace(b'\r\n',b'\n')
    members['LICENSE']=verify_path('LICENSE',root).read_bytes().replace(b'\r\n',b'\n')
    if len(members)!=75 or any(k.lower().endswith(('.svg','.pdf','.eps','.mat','.fig'))for k in members):
        raise ValueError('unexpected package content')
    return members


def build(dest,members):
    # Set the timestamp and Unix mode explicitly. The byte stream can still
    # vary with the deflate library, so compare the unpacked members too.
    with zipfile.ZipFile(dest,'x') as bundle:
        for name,data in sorted(members.items()):
            item=zipfile.ZipInfo('six-examples/'+name,date_time=(2026,1,1,0,0,0))
            item.create_system=3
            item.external_attr=0o100644<<16
            bundle.writestr(item,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    with zipfile.ZipFile(dest) as bundle:
        names=['six-examples/'+k for k in sorted(members)]
        if bundle.namelist()!=names or bundle.testzip() is not None:
            raise ValueError('zip inventory or CRC')
        for k,v in members.items():
            if bundle.read('six-examples/'+k)!=v:
                raise ValueError('packaging changed '+k)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path,help='a new .zip file outside replay/')
    dst=parser.parse_args().output.resolve()
    if dst.exists() or dst.is_relative_to(REPLAY) or dst.suffix!='.zip':
        parser.error('choose a fresh ZIP file outside replay/')
    build(dst,collect())
    print(hashlib.sha256(dst.read_bytes()).hexdigest(),dst.name)
