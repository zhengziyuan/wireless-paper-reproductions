"""Build the two-figure source-only archive from the repository. No solver imports."""
import argparse
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
FILES = {
    "origins/coop/angles.py": "9534f47bcca6a8d977be1e0b74127548dd38e7bc33f68dcab13acf1ca49e89e7",
    "origins/coop/experiment.py": "84884e5da7a219643309ad9ae5f533f6b65147ffcca8939bd4094d6db6570da7",
    "origins/coop/geometry.py": "ac751e32d4a1079444663c4e706190fe013c2451f1f9b630fab9f90dea6caba5",
    "origins/coop/joint.py": "61f41ba6adfaa77a227f4d500d22cf31086e7d46d2dc4654a56e938e919c5856",
    "origins/coop/moments.py": "ed4327ec571cdfc80d3167de4fdfaea851f8b831718a9055aefd6eae67e761a5",
    "origins/coop/polish/face.py": "fbba4d187b9eaf373410c6aa05a638522033da4c928def761e3b26548e8c61d0",
    "origins/coop/polish/search.py": "61a52c36aea74ebc93607596e6bae48dd9ead042f15a092f0652c19f83bdf301",
    "origins/coop/power.py": "d60ecbfea2b7623bc04ce2a871de06a520598e96214631dcf9ddf439a34f2ee4",
    "origins/coop/propagation/propagate.py": "4af502cb9eeff18b15249aac6f025a39a080d7743ef2115737c464098f9cdd06",
    "origins/coop/propagation/wave_prices.py": "e52fc757802cd8abe764e648bf74f31aa2e404e9eafac7f4c2d7d7077048b4ca",
    "origins/coop/propagation/wave_solve.py": "0dd731ab5d4577c15071c839ba8b1fa31a549add7afc733c4b59b7dee0fff707",
    "origins/coop/replay.py": "a7541f5525b34f59e67c92c65ec5379c1d89f7061cf43d1e1fb3f084ace470f9",
    "origins/coop/sweep.py": "b0d2c4215f50d24a5ee87b0af888ebe053adc2ae17970824531ee71bd31d9fb1",
    "origins/coop/updated/clean_model.py": "06a54151eeffc41098a0e7449ad0a30b24a0bcf12a2175942919cad10abbffb0",
    "requirements.txt": "236dc92de530800eaf4eede4e3a0f55f6e858add3737ae9e6c057eeb1a13a980"
}


def entries():
    for name,digest in FILES.items():
        data = (HERE.parent/'replay'/name).read_bytes()
        if sha256(data).hexdigest()!=digest:
            raise ValueError('changed solver input: '+name)
        yield name,data
    yield 'solve45.py',(HERE/'solve45.py').read_bytes()
    yield 'RUN.md',(HERE/'RUN.md').read_bytes()
    yield 'LICENSE',(HERE.parent/'LICENSE').read_bytes()


def package(path):
    payload = sorted(entries())
    with ZipFile(path,'x',compression=ZIP_DEFLATED,compresslevel=9) as z:
        for k,b in payload:
            info=ZipInfo('fig45/'+k,(2026,12,29,0,0,0))
            info.create_system=3
            info.external_attr=0o100644<<16
            z.writestr(info,b,compress_type=ZIP_DEFLATED,compresslevel=9)
    with ZipFile(path) as z:
        if z.namelist()!=['fig45/'+k for k,_ in payload] or any(z.read('fig45/'+k)!=b for k,b in payload):
            raise ValueError('source archive mismatch')
    print(sha256(path.read_bytes()).hexdigest(),path.name)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('out',type=Path,help='new .zip file')
    package(cli.parse_args().out)
