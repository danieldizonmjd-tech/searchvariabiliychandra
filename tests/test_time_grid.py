import tempfile
import unittest
from pathlib import Path

import numpy as np
from astropy.io import fits

from main import write_ascii


class TimeGridTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="chandra_grid_test_")
        self.folder = Path(self.temp.name)
        self.addCleanup(self.temp.cleanup)

    def write_fits(self, start, end=None, counts=None, exposure=None):
        start = np.asarray(start, dtype=float)
        end = start + 10 if end is None else np.asarray(end, dtype=float)
        counts = np.ones(len(start)) if counts is None else np.asarray(counts, dtype=float)
        exposure = end - start if exposure is None else np.asarray(exposure, dtype=float)
        columns = []
        for name, values in (("TIME_MIN", start), ("TIME_MAX", end),
                             ("COUNTS", counts), ("EXPOSURE", exposure)):
            columns.append(fits.Column(name=name, format="D", array=values))
        path = self.folder / "input.lc"
        fits.BinTableHDU.from_columns(columns).writeto(path, overwrite=True)
        return path

    def test_long_ciao_timestamps_preserve_data(self):
        start = 325886592.69445 + np.arange(9789) * 9.42312
        end = start + 9.42312
        counts = (np.arange(len(start)) % 100 == 0).astype(float)
        exposure = np.full(len(start), 9.0)
        source = self.write_fits(start, end, counts, exposure)
        output = self.folder / "output.txt"
        total, usable = write_ascii(str(source), str(output))
        data = np.loadtxt(output)
        for column, values in ((1, start), (3, end), (4, counts), (7, exposure)):
            np.testing.assert_array_equal(data[:, column], values)
        self.assertEqual(total, int(counts.sum()))
        self.assertEqual(usable, float(exposure.sum()))

    def test_missing_bin_remains_a_gap(self):
        source = self.write_fits(3.4e8 + np.array([0, 10, 30]))
        output = self.folder / "output.txt"
        write_ascii(str(source), str(output))
        data = np.loadtxt(output)
        self.assertEqual(data.shape, (4, 8))
        np.testing.assert_array_equal(data[:, 1], 3.4e8 + np.array([0, 10, 20, 30]))
        self.assertEqual(data[2, 4], 0)
        self.assertEqual(data[2, 7], 0)

    def test_irregular_and_duplicate_times_are_rejected(self):
        for start in ([0, 10.01, 30], [0, 10, 31], [0, 10, 10], [0, 20, 10]):
            with self.subTest(start=start):
                source = self.write_fits(start)
                with self.assertRaisesRegex(ValueError, "regular grid"):
                    write_ascii(str(source), str(self.folder / "output.txt"))

    def test_invalid_counts_exposure_and_widths_are_rejected(self):
        cases = [
            {"counts": [1, -1, 1]},
            {"counts": [1, 0.5, 1]},
            {"counts": [1, float("nan"), 1]},
            {"exposure": [10, -1, 10]},
            {"exposure": [10, 0, 10]},
            {"end": [10, 21, 30]},
        ]
        for options in cases:
            with self.subTest(options=options):
                source = self.write_fits([0, 10, 20], **options)
                with self.assertRaises(ValueError):
                    write_ascii(str(source), str(self.folder / "output.txt"))


if __name__ == "__main__":
    unittest.main()
