"""Pointwise evidence on a shared channel bank. No pooling of error bars."""
import json
from pathlib import Path
from report import SCALES, METRICS, tables, require


def bounds(rows, col):
    x = [r[col] for r in rows if r[col] is not None]
    return {"min": min(x), "max": max(x), "mean": sum(x)/len(x)} if x else None


def summarize(means, paired, geometry):
    stats = dict(cases=len(geometry), channels=sum(r["n"] for r in geometry),
                 endpoints=sum(r["n"] for r in means),
                 above_two=sum(r["above_two"] for r in geometry),
                 lambda_range=[min(r["lambda_min"] for r in geometry), max(r["lambda_max"] for r in geometry)],
                 trace_range=[min(r["trace_factor_min"] for r in geometry), max(r["trace_factor_max"] for r in geometry)],
                 projection_error=max(r["max_error"] for r in geometry),
                 margin_min=min(r["min_margin"] for r in means),
                 maxima={k: max(r[k] for r in means) for k in (
                     "power_error", "downlink_error", "gradient_error", "hessian_error")})
    methods, effects = {}, {}
    for s in SCALES:
        methods[s] = {}
        for m in METRICS:
            rows = [r for r in means if r["scale"] == s and r["metric"] == m]
            require(len(rows)==35, "method coverage")
            methods[s][m] = dict(stops=sum(r["stops"] for r in rows),
                                 phase_failures=sum(r["phase_failed"] for r in rows),
                                 share_failures=sum(r["active_failed"] for r in rows),
                                 least_stops=min(r["stops"] for r in rows),
                                 phase_steps=bounds(rows, "phase_steps"), share_steps=bounds(rows, "active_steps"))
        effects[s] = {}
        for m, control in (("Null", "Original"), ("Trace", "Original"), ("Trace", "Null")):
            rows = [r for r in paired if r["scale"]==s and r["metric"]==m and r["reference"]==control]
            require(len(rows)==35, "pointwise coverage")
            result = dict(
                positive=sum(r["rate_change"] > 1.e-7 for r in rows),
                above_band=sum(r["lower"] > 0. for r in rows), below_band=sum(r["upper"] < 0. for r in rows),
                less_overlap=sum(r["overlap_change"] < -1.e-7 for r in rows),
                less_spill=sum(r["spill_change"] < -1.e-7 for r in rows),
                win_both=sum(r["rate_change"] > 1.e-7 and r["spill_change"] < -1.e-7 for r in rows),
                both_pass=sum(r["both_pass"] for r in rows),
                conditional_cases=sum(r["both_pass"] > 0 for r in rows),
                change=bounds(rows, "rate_change"),
                conditional=bounds(rows, "rate_change_both_pass"),
                overlap=bounds(rows, "overlap_change"), spill=bounds(rows, "spill_change"),
                best_index=max(rows, key=lambda r:r["rate_change"])["case"],
                worst_index=min(rows, key=lambda r:r["rate_change"])["case"])
            effects[s][m+"_minus_"+control] = result
    return dict(scope=stats, methods=methods, effects=effects)


def document(means, paired, geometry):
    return json.dumps(summarize(means, paired, geometry), allow_nan=False, indent=2) + "\n"


if __name__ == "__main__":
    print(document(*tables()), end="")
