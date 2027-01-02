"""Small checks for the public input-only path. No archived solution is needed."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from make_snapshot import INPUTS, MA, check_tree, copy, files, validate_inputs
from regenerate import figure_set, generate, write
from source_point import keys
from grid_from_inputs import divisions


class InputOnly(unittest.TestCase):
    def test_data_inventory(self):
        validate_inputs()
        actual = {s for s in files() if s.suffix not in (".py", ".m", ".c")}
        self.assertEqual(actual, {MA/"inputs"/name for name in INPUTS})

    def test_snapshot_detects_contamination(self):
        with TemporaryDirectory() as temp:
            directory = Path(temp)/"source"
            copy(directory)
            with self.assertRaises(FileExistsError):
                copy(directory)
            write(directory/MA/"results"/"other.json", {"positions": []})
            with self.assertRaises(ValueError):
                check_tree(directory)

    def test_primary_domain(self):
        self.assertEqual(figure_set([16, 18, 20]), [13, 14, 15, 16, 17, 18, 20])
        self.assertEqual(len(keys(range(3, 21))), 100)
        self.assertEqual(len(keys(range(3, 5))), 2)
        self.assertEqual(keys([19, 20]), [])
        self.assertEqual([list(divisions(n))[-1] for n in (4, 6)], [18, 12])
        with self.assertRaises(ValueError):
            figure_set([21])

    def test_fail_before_grid(self):
        with TemporaryDirectory() as temp:
            output = Path(temp)/"grid"
            with self.assertRaises(ValueError):
                generate(output, figures=[20])
            self.assertFalse(output.exists())

    def test_new_setting_no_restart(self):
        key = "m-6-100-1"
        with TemporaryDirectory() as temp:
            output = Path(temp)/"fresh"
            done = generate(output, setting=key, progress=lambda *_: None)
            self.assertEqual(done["settings"], [key])
            self.assertIn(f"refined/{key}.json", done["outputs"])
            result = json.loads((output/"results"/(key+".json")).read_bytes())
            for mode in ("MRT", "ZF"):
                self.assertEqual(result[mode]["first"], [0]*50)
            previous = (output/"complete.json").read_bytes()
            with self.assertRaises(FileExistsError):
                generate(output, setting=key)
            self.assertEqual(previous, (output/"complete.json").read_bytes())


if __name__ == "__main__":
    unittest.main()
