"""Write-once stage directories. Only explicit resumes consume earlier stages."""
from dataclasses import asdict, dataclass
import hashlib
import json
import os
from pathlib import Path
import platform
import secrets
import sys
import tempfile

import numpy
import scipy

HERE = Path(__file__).resolve().parent
HOT = HERE.parent
PACKAGE = HOT.parents[1]
GRID = PACKAGE / 'strict/validation/hotspot-fig10-grid-20261229'
STRICT = PACKAGE / 'strict/hotspot-satcom'
THREADS = ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
           'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS')
PARENT_MODULES = (
    'channel', 'read_legacy', 'instant_solver', 'transfer', 'screen',
    'physical_sweep', 'instant_study', 'phase_design', 'joint', 'alternating',
    'instant_replay', 'trust_phase', 'measure', 'shared_model', 'shared_study',
    'protected_frontier', 'optimize', 'uplink', 'read_moments',
    'corrected_rows', 'corrected_figures', 'plots',
)
LOCAL_FILES = ('run.py', 'run_store.py', 'fresh_models.py', 'fresh_report.py', 'instant-inputs.json')
SOURCES = [*(HERE / name for name in LOCAL_FILES),
           *(HOT / (name + '.py') for name in PARENT_MODULES),
           GRID / 'grid_math.py', STRICT / 'fig10_independent.py']


@dataclass(frozen=True)
class Study:
    mode: str
    draws: int
    starts: int
    evaluation: int = 1000
    repetitions: int = 3

    @property
    def cases(self):
        return (11,) if self.mode == 'sample' else range(35)

    @property
    def clocks(self):
        return (6,) if self.mode == 'sample' else range(1, 7)

    @property
    def fields(self):
        return (17, 18) if self.mode == 'sample' else range(19)

    def schedule(self):
        """The last unit is a report. Its prerequisites include every other unit."""
        tasks = {'admission': ()}
        for j in self.cases:
            tasks[f'instant-{j:02}'] = ()
        for u in self.clocks:
            tasks[f'clock-{u}'] = (f'instant-{5+u:02}',)
        for j in self.fields:
            tasks[f'field-{j:02}'] = ('admission',)
        tasks['result'] = tuple(tasks)
        return tasks


MODES = {s.mode: s for s in (Study('sample', 8, 2), Study('preview', 8, 2),
                              Study('full', 1000, 50))}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def encode(data):
    return (json.dumps(data, separators=(',', ':'), ensure_ascii=False,
                       allow_nan=False) + '\n').encode('utf8')


def save(path, data):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open('xb') as f:
        f.write(encode(data))


def invalid_link(path):
    return path.is_symlink() or (hasattr(path, 'is_junction') and path.is_junction())


def bytes_of(path):
    require(not invalid_link(path) and path.is_file() and path.stat().st_nlink == 1,
            f'Expected one regular file at {path.name}')
    return path.read_bytes()


def load(path):
    return json.loads(bytes_of(path))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def specification(study):
    checksums = {}
    for p in SOURCES:
        # Normalize checkout line endings before comparing two invocations.
        checksums[p.relative_to(PACKAGE).as_posix()] = digest(p.read_bytes().replace(b'\r\n', b'\n'))
    return dict(schema=1, study=asdict(study), inputs=checksums,
                environment=dict(system=sys.platform, architecture=platform.machine(),
                                 python=platform.python_version(), numpy=numpy.__version__,
                                 scipy=scipy.__version__, threads={k: os.getenv(k) for k in THREADS}))


def inventory(folder):
    """Never follow links inside a workspace or use a stored path as a write target."""
    found = {}

    def visit(parent):
        for p in sorted(parent.iterdir()):
            require(not invalid_link(p), 'Unexpected link in a stage')
            if p.is_dir():
                visit(p)
            elif p != folder / 'stage.json':
                found[p.relative_to(folder).as_posix()] = digest(bytes_of(p))

    visit(folder)
    require(found, 'Empty stage')
    return found


class Workspace:
    def __init__(self, directory, mode=None):
        directory = Path(directory).absolute()
        require(not invalid_link(directory), 'A linked run directory is not supported')
        if mode is not None:
            self.study = MODES[mode]
            spec = specification(self.study)
            directory.mkdir(exist_ok=False)
            save(directory / 'run.json', dict(id=secrets.token_hex(16), spec=spec))
        self.root = directory.resolve(strict=True)
        manifest = load(self.root / 'run.json')
        self.study = MODES[manifest['spec']['study']['mode']]
        require(manifest['spec'] == specification(self.study),
                'Settings, numerical environment or source files changed. Choose a new directory.')
        self.key = digest(encode(manifest))
        self.schedule = self.study.schedule()
        self.done = {}
        for name in self.schedule:
            folder = self.root / name
            if os.path.lexists(folder):
                self.validate(name)

    def stamp(self, name, folder):
        refs = self.schedule[name]
        missing = [k for k in refs if k not in self.done]
        require(not missing, f'Missing prerequisites for {name}: {missing}')
        return dict(run=self.key, stage=name, prerequisites={k: self.done[k] for k in refs},
                    files=inventory(folder))

    def validate(self, name):
        folder = self.root / name
        require(not invalid_link(folder) and folder.is_dir(), f'Invalid stage directory {name}')
        stored = load(folder / 'stage.json')
        require(stored == self.stamp(name, folder),
                f'Incomplete, changed or unrelated stage {name}. Choose a new directory.')
        self.done[name] = digest(encode(stored))

    def execute(self, name, produce):
        require(name in self.schedule and name not in self.done, f'Stage unavailable: {name}')
        require(all(k in self.done for k in self.schedule[name]), f'Check prerequisites of {name}')
        folder = self.root / name
        require(not os.path.lexists(folder), f'Stage already present: {name}')
        # A failed or interrupted writer leaves an uncommitted directory. A later
        # invocation never treats such a directory as a source of numerical inputs.
        pending = Path(tempfile.mkdtemp(prefix='.partial-', dir=self.root))
        produce(pending)
        save(pending / 'stage.json', self.stamp(name, pending))
        require(not os.path.lexists(folder), f'Stage appeared while writing {name}')
        pending.rename(folder)
        self.validate(name)

    def missing(self):
        return [name for name in self.schedule if name not in self.done]
