"""Directions, offsets and an independent two-bit feasibility replay."""
from itertools import combinations, permutations, product
from pathlib import Path
import json
import math
import numpy as np

HOME = Path(__file__).resolve().parent
RUNS = ("declared", "archived")
AXES = tuple(product(range(3), repeat=2))
OUTER = np.asarray(list(product(range(10), repeat=2)))
INNER = np.asarray(list(product(range(8), repeat=2)))
WINDOW = (INNER[None] + np.asarray(AXES)[:, None]) @ [10, 1]
MASK = np.ones((9, 100), bool)
MASK[np.arange(9)[:, None], WINDOW] = False   # True exactly outside the slide
ROOTS = np.array([1, 1j, -1, -1j])


def need(condition, text):
    if not condition:
        raise ValueError(text)


def scene(figure, point):
    """Return polar/azimuth pairs in degrees and dBm."""
    need(0 <= point <= 5 and figure in (15, 16), "setting")
    if figure == 15:
        return tuple(product((30, 70), (0, 90))), 15 + 3 * point
    az = (45,) if not point else tuple(90 * j / point for j in range(point + 1))
    return tuple((50, a) for a in az), 30


def vectors(angles):
    p, a = np.deg2rad(angles).T
    return np.column_stack((np.cos(a), np.sin(a))) * np.sin(p)[:, None]


def response(direction):
    return np.exp((2j * np.pi / 3) * (direction @ OUTER.T))


def level(run, dbm):
    need(run in RUNS, "gain convention")
    c = 10 ** (-73.88 / 10) if run == "declared" else 4.096e-6
    return c * 10 ** ((dbm - 30) / 10)


def controls(run, figure, point):
    """Ignore stored fields, objective values and reported bounds."""
    angles, _ = scene(figure, point)
    j = (figure - 15) * 6 + point
    item = json.loads((HOME.parent / "stops" / f"{run}-{j:02}.json").read_bytes())
    need((item["figure"], item["point"], item["incidence"]) ==
         (figure, point, -1), "physical incidence")
    rows = [v for v in item["values"] if v["bits"] == 2]
    need([v["target"] for v in rows] == list(range(len(angles))), "all targets")
    a = np.asarray([v["phase"] for v in rows])
    need(a.shape == (len(rows), 100, 2), "two-bit words")
    z = a[..., 0] + 1j * a[..., 1]
    idx = np.argmin(abs(z[..., None] - ROOTS), axis=-1)
    need(np.max(abs(z - ROOTS[idx])) < 1e-11, "fourth roots")
    return idx


def replay(run, figure, point):
    angles, dbm = scene(figure, point)
    idx = controls(run, figure, point)
    matrix = response(vectors(angles) - [1, 0])
    eta = level(run, dbm)
    echoes = eta * abs(ROOTS[idx] @ matrix.T) ** 4
    gamma = echoes.diagonal() / (1 + (echoes * (1 - np.eye(len(angles)))).sum(axis=1))
    return float(gamma.min()), eta


def same_stop(steering, eta):
    k = len(steering)
    if k < 2:
        return 0.
    correlation = abs(steering @ steering.conj().T)
    p = 50 * (100 + max(correlation[np.triu_indices(k, 1)]))
    return eta * p**2 / (1 + eta * p**2)


def batches(k, reduced=True):
    """Fix increasing stop numbers and permute the assigned targets."""
    targets = np.array(list(permutations(range(k))), int)
    count = 0
    for group in combinations(range(9), k):
        rev = tuple(8 - i for i in group[::-1])
        if reduced and rev < group:
            continue
        count += len(targets) * (1 + int(reduced and rev != group))
        yield np.array(group), targets
    need(count == math.perm(9, k), "complete injection count")
