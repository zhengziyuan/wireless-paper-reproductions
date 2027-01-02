"""Small read-only checks of figure indexing and user-facing links."""
import argparse
from collections import Counter
import importlib.util
from pathlib import Path
import re
import unittest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("isac_figure_index", HERE / "index.py")
idx = importlib.util.module_from_spec(spec)
spec.loader.exec_module(idx)
REPLAY = idx.DEFAULT


class IndexTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = idx.build(REPLAY)
        cls.text = (HERE / "settings.csv").read_text(encoding="utf-8")
        cls.doc = (HERE / "README.md").read_text(encoding="utf-8")

    def test_study_extent(self):
        idx.verify_index(self.rows, self.text)
        self.assertEqual(idx.summary(self.rows), dict(paper="rotatable-isac", figures=16, points=706,
                         controls=74, settings=390, plotted_settings=318, channel_banks=10, rows=780))
        self.assertEqual([p["coordinates_line"] for p in self.rows[:706]], list(range(2,708)))
        self.assertEqual({r["figure"] for r in self.rows[706:]}, {17})
        self.assertTrue(all(not r["coordinates_line"] and not r["joint_x"] for r in self.rows[706:]))
        self.assertEqual(Counter(p["scheme"] for p in self.rows[706:]),
                         {"Rot+None":37, "Fix+None":37})

    def test_shared_ids_and_axes(self):
        refs = [r for r in self.rows if r["id"] == 42]
        self.assertEqual([p["figure"] for p in refs], [3,5,7,14,15,16,17])
        self.assertEqual([p["coordinate"] for p in refs], [30,30,30,90,90,90,10])
        self.assertEqual(refs[-1]["x_quantity"], "nmse")
        self.assertAlmostEqual(float(refs[-1]["joint_x"]), .2286431, places=7)
        both = [r for r in self.rows if r["id"] == 147 and r["figure"] == 14]
        self.assertEqual([r["scheme"] for r in both], ["BS/45","RIS/45"])
        self.assertTrue(all(r["BS_deg"] == r["RIS_deg"] == 45 for r in both))
        row = {r["id"]:r for r in self.rows}
        self.assertEqual(row[84]["bank"], row[96]["bank"])
        self.assertNotEqual(row[84]["BS_x"], row[96]["BS_x"])
        self.assertEqual((row[46]["RIS_deg"],row[46]["RIS_elements"]), (0,36))
        self.assertEqual((row[47]["RIS_deg"],row[47]["RIS_elements"]), (-1,0))

    def test_reject_mislabels(self):
        for altered in (self.text.replace(",point,power0,", ",point,power2,", 1),
                        self.text.replace(",unplotted_weight,", ",point,", 1), self.text[:-1]):
            with self.assertRaises(ValueError):
                idx.verify_index(self.rows, altered)

    def test_figure_sections_and_links(self):
        titles = re.findall(r"^## 图 (\d+)$", self.doc, re.M)
        self.assertEqual(list(map(int, titles)), list(range(2,18)))
        for fig in map(int, titles):
            body = self.doc.split(f"## 图 {fig}\n", 1)[1].split("\n## ", 1)[0]
            first = next(p for p in self.rows if p["figure"] == fig)
            for key in ("joint_svg","combined_svg","coupled_svg"):
                if first[key]:
                    self.assertIn("/"+first[key]+")", body)
        for target in re.findall(r"\]\(([^)\n]+)\)", self.doc):
            if target.startswith("#"):
                continue
            root, mark, section = target.partition("#")
            path = (REPLAY / root.removeprefix("../../replay/") if root.startswith("../../replay/") else HERE / root)
            self.assertTrue(path.exists(), target)
            if mark and re.fullmatch(r"L\d+(-L\d+)?", section):
                end = int(section.split("L")[-1])
                self.assertLessEqual(end, len(path.read_bytes().splitlines()), target)


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--replay", type=Path, default=REPLAY)
    cli, rest = args.parse_known_args()
    REPLAY = cli.replay
    unittest.main(argv=["test_index.py", *rest])
