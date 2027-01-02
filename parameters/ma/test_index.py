"""Read-only checks of the parameter index and the reader's 18 examples."""
import argparse
from decimal import Decimal
from pathlib import Path
import re
import runpy

HERE = Path(__file__).resolve().parent
api = runpy.run_path(str(HERE / "index.py"))
need = api["need"]

# Figure, panel, horizontal coordinate, curve (or grid beam).
EXAMPLES = [
    (3, 6, 600, "MC"), (4, 100, 600, "MC"),
    (5, 6, 30, "MA-ZF"), (6, 6, 30, "MA-MRT"),
    (7, 6, 20, "MA-ZF"), (8, 4, 20, "MA-ZF"),
    (9, 6, 0.9, "MA-ZF"), (10, 100, 0.9, "MA-ZF"),
    (11, 8, 7, "MA-ZF"), (12, 6, 5, "MA-ZF"),
    (13, 10, 600, "iid"), (14, 10, 600, "bessel"),
    (15, 10, 600, "sinc"), (16, 10, 600, "bessel"),
    (17, 6, 1, "MRT"), (18, 6, 0.05, "ZF"),
    (19, 4, 18, "MRT"), (20, 6, 12, "ZF"),
]


def review(replay):
    totals = api["check"](replay)
    need(totals == dict(figures=18, settings=346, base_keys=100, table_rows=29628,
                        axis_points=9930, grids=26), "coverage")
    rows = list(api["records"](HERE / "settings.csv"))
    bad = [dict(row) for row in rows]
    bad[0]["kappa_linear"] = "6 dB"
    try:
        api["verify_rows"](rows, bad)
    except ValueError as exc:
        need("kappa_linear" in str(exc), "column diagnostic")
    else:
        raise ValueError("a unit change must fail")
    need(not list(api["lookup"](rows, figure=11, panel=6, x=6)), "reject M=N")
    hits = list(api["lookup"](rows, figure=7, x="20.0"))
    need(len(hits) == 1 and hits[0]["setting_key"] == "p-100-30", "shared power point")

    doc = (HERE / "README.md").read_text(encoding="utf-8")
    chapters = re.split(r"^## 图 (\d+)$", doc, flags=re.MULTILINE)
    need([int(f) for f in chapters[1::2]] == list(range(3, 21)), "figure headings")
    for link in re.findall(r"\]\(([^)]+)\)", doc):
        if link.startswith("#"):
            need("\n## " + link[1:].replace("-", " ") + "\n" in doc, link)
        elif link.startswith("../../replay/"):
            need((replay / link.removeprefix("../../replay/")).exists(), link)
        else:
            need((HERE / link).exists(), link)

    ma = replay / "origins/ma"
    for f, group, x, mode in EXAMPLES:
        spec, = api["lookup"](rows, figure=f, panel=group, x=x)
        panel, label, coord, metric = (("panel", "curve", "x", "value") if f <= 18
                                       else ("n", "mode", "D", "fresh"))
        point, = (r for r in api["records"](ma / spec["table"])
                  if int(r[panel]) == group and r[label] == mode
                  and Decimal(r[coord]) == Decimal(str(x)))
        printed = f"**{float(point[metric]):.4f}**"
        need(printed in chapters[2*(f-2)], f"figure {f} example should contain {printed}")
    print("All figure settings, 18 example values, links and rejection tests passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, default=api["DEFAULT"])
    review(parser.parse_args().replay)
