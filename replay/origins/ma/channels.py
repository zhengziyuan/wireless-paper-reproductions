"""Dimensionless sufficient statistics for the two-timescale MA experiments.

The public release never executes a source script. The optional converter
accepts a numeric MAT pair and keeps only the required experiment entries.
"""
from __future__ import annotations
import io
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
KIND = "simulated-tts-ma"
TAU = 2*np.pi


def require(ok, name):
    if not ok:
        raise ValueError(name)


def read_numeric(raw, name, shape):
    from scipy.io import loadmat, whosmat
    fields = whosmat(io.BytesIO(raw))
    require(fields == [(name, shape, "double")], "numeric MAT input")
    value = loadmat(io.BytesIO(raw), variable_names=[name])[name]
    require(value.shape == shape and np.isfinite(value).all(), "input shape and values")
    return value


def reduce_bank(positions, scatter):
    """Convert a matched simulated bank to geometry and whitened NLoS fields.

    Only the first 50 geometries, 10 draws, 8 antennas and 7 users enter
    the paired reproduction. The other 50 geometries are held out.
    """
    xyz = read_numeric(positions, "pos_user_gene", (16, 3, 500))
    waves = read_numeric(scatter, "H_NLoS_gene", (9, 9, 100, 10))
    require(np.isrealobj(xyz) and np.iscomplexobj(waves), "input type")
    xyz = xyz[:7, :, :100].transpose(2, 0, 1)
    r = np.linalg.norm(xyz, axis=2)
    require(np.all((50 <= r) & (r <= 70)), "simulated shell")
    q = xyz/r[:, :, None]
    gain = 1e7*r**(-2.8)
    wave = waves[:8, :7, :50, :].transpose(2, 3, 0, 1)
    field = wave*np.sqrt(gain[:50, None, None, :])
    # A +z boresight and a strictly xy array use (X/r,Y/r). The historical
    # elevation convention used (Y/r,abs(Z)/r) instead. Never mix the axes.
    return dict(kind=KIND, gain=gain.tolist(), folded=np.stack(
                [q[:, :, 1], abs(q[:, :, 2])], axis=2).tolist(),
                xy=q[:, :, :2].tolist(), rayleigh=as_pair(field))


def as_pair(x):
    return dict(real=x.real.tolist(), imag=x.imag.tolist())


def from_pair(value):
    x = np.array(value["real"], float)
    y = np.array(value["imag"], float)
    require(x.shape == y.shape and np.isfinite(x + 1j*y).all(), "complex field")
    return x + 1j*y


def load_bank(root=HERE):
    base = Path(root)/"inputs"
    geo = json.loads((base/"geometry.json").read_bytes())
    parts = [json.loads((base/f"fields-{i:02d}.json").read_bytes()) for i in (0, 25)]
    for i, part in enumerate(parts):
        require(part["first"] == 25*i, "field order")
    geo["rayleigh"] = {k: parts[0][k] + parts[1][k] for k in ("real", "imag")}
    validate(geo)
    return geo


def validate(bank):
    require(bank["kind"] == KIND, "source kind")
    b = np.array(bank["gain"])
    f = np.array(bank["folded"])
    xyz = np.array(bank["xy"])
    require(b.shape == (100, 7) and np.all((b >= 1e7*70**-2.8) &
                                           (b <= 1e7*50**-2.8)), "gain")
    require(f.shape == xyz.shape == (100, 7, 2) and f[:, :, 1].min() >= 0,
            "direction dimensions")
    require(abs(f[:, :, 0] - xyz[:, :, 1]).max() < 1e-14 and
            abs(xyz[:, :, 0]**2 + np.sum(f**2, axis=2) - 1).max() < 1e-14, "directions")
    require(from_pair(bank["rayleigh"]).shape == (50, 10, 8, 7), "draw dimensions")


def population(bank, n, m, ids, convention="folded", fresh=0):
    """Return direction, normalized gain and pre-scaled diffuse fields."""
    ids = np.atleast_1d(np.array(ids))
    require(len(ids) and ids.dtype.kind in "iu" and ids.min() >= 0 and ids.max() < 100
            and len(np.unique(ids)) == len(ids), "geometry ids")
    require(n in (4, 6, 8) and 1 <= m < n and convention in ("folded", "xy"), "system")
    b = np.asarray(bank["gain"])[ids, :m]
    u = np.asarray(bank[convention])[ids, :m]
    if fresh:
        require(isinstance(fresh, int) and 1 <= fresh <= 1000, "fresh MC count")
        def draw(g):
            rng = np.random.default_rng([241005912, 2, int(g)])
            y = rng.standard_normal((fresh, 2, 8, 7))
            return (y[:, 0, :n, :m] + 1j*y[:, 1, :n, :m])/np.sqrt(2)
        z = np.stack([draw(g) for g in ids])*np.sqrt(b[:, None, None, :])
    else:
        require(ids.max() < 50, "held-out geometry needs fresh draws")
        z = from_pair(bank["rayleigh"])[ids, :, :n, :m]
    return u, b, z


def lattice(n, pitch):
    """Column index first inside each row. Coordinates in wavelengths."""
    require(n in (4, 6, 8) and 0.5 <= pitch <= 2, "lattice layout")
    y, x = np.indices((2, n//2))
    return np.stack((x.ravel() - (n//2 - 1)*0.5,
                     y.ravel() - 0.5), axis=1)*pitch


def steering(t, u):
    return np.exp(1j*TAU*(t@u.swapaxes(-1, -2)))


def channel(t, u, b, z, kappa, root=None):
    """Shapes G×N×2, G×M×2, G×M and G×L×N×M produce G×L×N×M."""
    if root is not None:
        z = root[:, None]@z
    h0 = steering(t, u)*np.sqrt(kappa*b[:, None, :])
    return (h0[:, None] + z)/np.sqrt(1 + kappa)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--positions", type=Path)
    p.add_argument("--scatter", type=Path)
    a = p.parse_args()
    B = load_bank()
    if a.positions or a.scatter:
        require(a.positions and a.scatter, "supply both numeric files")
        test = reduce_bank(a.positions.read_bytes(), a.scatter.read_bytes())
        validate(test)
        for k in ["gain", "xy", "folded"]:
            np.testing.assert_allclose(test[k], B[k], rtol=2e-14, atol=1e-15)
        np.testing.assert_allclose(from_pair(test["rayleigh"]), from_pair(B["rayleigh"]),
                                   rtol=2e-14, atol=1e-15)
        print("Matched numerical input fields")
    print("100 synthetic layouts and 50 x 10 historical scatter samples")
