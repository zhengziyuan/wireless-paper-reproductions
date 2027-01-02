"""Run one manually selected interval or join. Never resumes or submits another interval."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import runpy
import sys
import time

HERE = Path(__file__).resolve().parent
PHASES = {
    "base": (),
    "primary": ("base",),
    "target": ("base", "primary"),
    "transfer": ("base", "primary", "target"),
    "joint": ("base", "target", "transfer"),
    "six": ("primary", "transfer", "joint"),
    "final": ("primary", "transfer", "joint"),
}
INTERVALS = ("base", "target", "joint")


def needed(stage, group, name):
    """Admit only numerical data required by this phase, never earlier plots."""
    if group == "base":
        return name.endswith(".mat") or (stage == "primary" and (
            name == "run.json" or name.startswith("scores/")))
    if group == "primary":
        return name.startswith(("scores/", "selection/")) or (
            stage in ("six", "final") and name == "run.json")
    if group == "target":
        return stage == "transfer" or name.startswith("exchange/after-")
    if group == "transfer":
        return name in ("rescan-settings.csv", "rescan-sources.csv") or (
            stage in ("six", "final") and (name == "policy.json" or
                                          name.startswith(("signals/", "scores/"))))
    if group == "joint":
        return name.startswith("results/")
    raise ValueError(group)


def modules(stage):
    result = ["primary_stage"]
    if stage in ("target", "transfer"):
        result.append("target_stage")
    if stage in ("joint", "six", "final"):
        result.append("joint_stage")
    return {key: HERE/(key+".py") for key in result}


def prepare(stage, out, folders, first=None, stop=None, *, seconds=None):
    """Load the interval helpers before restricting imports to the clean model."""
    if set(folders) != set(PHASES[stage]):
        raise ValueError("Required earlier phases: "+" ".join(PHASES[stage]))
    if any(not paths or (key not in INTERVALS and len(paths) != 1)
           for key, paths in folders.items()):
        raise ValueError("Missing inputs or more than one summary for a phase")
    if (stage in INTERVALS) != (first is not None and stop is not None):
        raise ValueError("An interval requires both --first and --stop")
    if stage not in INTERVALS and (first is not None or stop is not None):
        raise ValueError("No interval for this join")
    helpers = {k: runpy.run_path(str(f)) for k, f in modules(stage).items()}

    def run():
        main = helpers["primary_stage"]
        if stage == "base":
            return main["piece"](out, first, stop, seconds=seconds)
        if stage == "primary":
            return main["collect"](out, folders["base"])
        if stage in ("six", "final"):
            return helpers["joint_stage"]["collect"](
                out, folders["primary"][0], folders["transfer"][0], folders["joint"],
                smoke=stage == "six")
        packets = main["packets"](folders["base"])
        if stage == "target":
            return helpers["target_stage"]["piece"](
                out, first, stop, folders["primary"][0], packets)
        if stage == "transfer":
            return helpers["target_stage"]["collect"](
                out, folders["primary"][0], packets, folders["target"])
        return helpers["joint_stage"]["piece"](
            out, first, stop, packets, folders["transfer"][0], folders["target"])

    return run


def verify_inputs(iso, stage, plan, inventory):
    """Check upstream manifests, including their shared ancestry, before execution."""
    allowed, ancestors = set(), {}

    def link(key, hashes):
        if ancestors.setdefault(key, hashes) != hashes:
            raise ValueError("Inconsistent upstream intervals for "+key)

    for group, folders in plan.items():
        hashes = []
        for d in folders:
            proof = d/"cold.json"
            prior = json.loads(proof.read_bytes())
            if prior["stage"] != group or prior["inventory"] != inventory:
                raise ValueError("Mismatched solver or upstream phase")
            for key, users in prior["ancestors"].items():
                link(key, users)
            hashes.append(iso.digest(proof))
            for name, h in prior["outputs"].items():
                if not needed(stage, group, name):
                    continue
                f = (d/name).resolve()
                if (not f.is_relative_to(d.resolve()) or f in allowed or
                        f.suffix not in (".json", ".csv", ".mat") or iso.digest(f) != h):
                    raise ValueError("Missing, altered or duplicate numerical input: "+name)
                allowed.add(f)
        link(group, sorted(hashes))
    return allowed, ancestors


def main():
    from . import isolate as iso

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=PHASES)
    cli.add_argument("model", type=Path, help="clean tree produced by isolate.py")
    cli.add_argument("output", type=Path, help="new directory")
    cli.add_argument("--first", type=int)
    cli.add_argument("--stop", type=int)
    for group in ("base", "primary", "target", "transfer", "joint"):
        cli.add_argument("--"+group, type=Path, nargs="+")
    opt = cli.parse_args()
    stage, out = opt.stage, opt.output.resolve()
    plan = {k: [d.resolve() for d in v] for k, v in vars(opt).items() if isinstance(v, list)}
    inventory = iso.check(opt.model)
    compute = prepare(stage, out, plan, opt.first, opt.stop)
    allowed, ancestors = verify_inputs(iso, stage, plan, inventory)
    # Running with -m first loads this command's namespace in the original
    # checkout. Discard that namespace so solver imports resolve only in the
    # model copy, while still rejecting any preloaded solver.
    namespace = {"regeneration", "regeneration.independent", "regeneration.independent.isolate"}
    iso.need(not {k for k in sys.modules if k.startswith("regeneration.") and k not in namespace},
             "Use a new interpreter for every interval")
    for key in namespace:
        sys.modules.pop(key, None)
    start = time.monotonic()
    with iso.gate(opt.model, out, allowed) as audit:
        result = compute()
        outputs = {p.relative_to(out).as_posix(): iso.digest(p)
                   for p in sorted(out.rglob("*")) if p.is_file()}
    proof = dict(stage=stage, inventory=inventory, ancestors=ancestors, audit=audit, outputs=outputs,
                 result=result, elapsed_seconds=time.monotonic()-start)
    with (out/"cold.json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(proof, f, indent=2, allow_nan=False)
        f.write("\n")
    print(stage, result["settings"], "settings, checked at", out)


if __name__ == "__main__":
    main()
