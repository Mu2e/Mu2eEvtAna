"""Tests of histograms.subrun_counts on small synthetic ntuple files (no ROOT needed, only uproot)."""
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import histograms  # noqa: E402

uproot = histograms.uproot if hasattr(histograms, "uproot") else __import__("uproot")


def make_file(path, entries, subruns=None, run=1430):
    """subruns: list of (subrun, genEventCount, procEventCount, cosmicLivetime), or None for no subrun tree."""
    with uproot.recreate(path) as f:
        f["EventNtuple/ntuple"] = {"x": np.zeros(entries, dtype=np.int32)}
        if subruns is not None:
            f["EventNtuple/subrunNtuple"] = {
                "srinfo/run": np.array([run for _ in subruns], dtype=np.int32),
                "srinfo/subrun": np.array([s[0] for s in subruns], dtype=np.int32),
                "genEventCount": np.array([s[1] for s in subruns], dtype=np.int64),
                "procEventCount": np.array([s[2] for s in subruns], dtype=np.int64),
                "cosmicLivetime": np.array([s[3] for s in subruns], dtype=np.float32),
            }


class SubRunCountsTests(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)

    def path(self, name):
        return os.path.join(self.dir.name, name)

    def test_sums_over_files(self):
        make_file(self.path("a.root"), 30, [(1, 1000, 10, 5.), (2, 1000, 20, 7.)])
        make_file(self.path("b.root"), 5, [(3, 500, 5, 1.)])
        c = histograms.subrun_counts([self.path("a.root"), self.path("b.root")])
        self.assertEqual((c.ngen, c.nproc), (2500, 35))
        self.assertAlmostEqual(c.livetime, 13.)
        self.assertTrue(c.ngen_ok and c.proc_ok and c.live_ok)

    def test_no_subrun_tree_is_unavailable(self):
        make_file(self.path("old.root"), 10, None)
        c = histograms.subrun_counts([self.path("old.root")])
        self.assertFalse(c.ngen_ok or c.proc_ok or c.live_ok)

    def test_negative_livetime_is_unavailable(self):
        make_file(self.path("a.root"), 10, [(1, 1000, 10, -1.)])
        c = histograms.subrun_counts([self.path("a.root")])
        self.assertTrue(c.ngen_ok and c.proc_ok)
        self.assertFalse(c.live_ok)

    def test_missing_events_flagged(self):
        make_file(self.path("a.root"), 8, [(1, 1000, 10, 1.)])  # 10 processed but only 8 entries
        c = histograms.subrun_counts([self.path("a.root")])
        self.assertFalse(c.proc_ok)
        self.assertTrue(c.messages)

    def test_repeated_subrun_across_files_is_unavailable(self):
        make_file(self.path("a.root"), 10, [(1, 1000, 10, 1.)])
        make_file(self.path("b.root"), 10, [(1, 1000, 10, 1.)])
        c = histograms.subrun_counts([self.path("a.root"), self.path("b.root")])
        self.assertFalse(c.ngen_ok or c.live_ok)
        self.assertTrue(c.proc_ok)

    def test_apply_keeps_a_caller_estimate_when_unavailable(self):
        make_file(self.path("old.root"), 10, None)
        norm = histograms.Norm(ngen=123)
        norm.apply_subrun_counts(histograms.subrun_counts([self.path("old.root")]))
        self.assertEqual((norm.ngen, norm.ngen_ok, norm.proc_ok, norm.live_ok), (123, 0, 0, 0))


if __name__ == "__main__":
    unittest.main()
