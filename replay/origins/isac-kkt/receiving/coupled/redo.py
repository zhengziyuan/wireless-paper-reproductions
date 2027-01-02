"""Explicit opt-in regeneration of the supplementary simulation from its inputs."""
from argparse import ArgumentParser
from pathlib import Path

from records import HERE,N,write_new,require
from angle_review import encode
import search
import second_pass
import residuals
import simultaneous
import small
import report


def save(root,files):
    for name,body in files.items():
        target = root/name
        target.parent.mkdir(parents=True,exist_ok=True)
        with target.open('xb') as stream:
            stream.write(body)


def replay(root):
    """One process; no invoking constituent scripts or using their archived results."""
    root.mkdir(parents=True,exist_ok=False)
    for lo,hi in ((0,2200),(2200,N)):
        summary,files = search.calculate(lo,hi)
        save(root,files)
        print(lo,hi,encode(summary).decode().strip(),flush=True)
    status,files = second_pass.generate(root)
    save(root/'second',files)
    print('second',encode(status).decode().strip(),flush=True)
    status,files = residuals.compute(root)
    save(root,files)
    print('remaining',encode(status).decode().strip(),flush=True)
    status,files = simultaneous.calculate(root)
    save(root/'joint',files)
    print('joint',encode(status).decode().strip(),flush=True)
    status,files = small.calculate(root)
    save(root/'small',files)
    print('small',encode(status).decode().strip(),flush=True)
    stats,files = report.generate(root)
    save(root,files)
    return stats


if __name__=='__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path,help='unused directory')
    a = cli.parse_args()
    print(encode(replay(a.output)).decode(),end='')
