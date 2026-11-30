import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("merge_fetch", ROOT / "apn" / "merge_fetch.py")
merge = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(merge)


class MergeFetchTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        root = Path(self.temp.name)
        self.pool = root / "pool"
        self.farm = root / "farm1"
        self.pool.mkdir()
        self.farm.mkdir()
        self.pool_worktodo = self.pool / "worktodo.txt"
        self.worktodo = self.farm / "worktodo.txt"
        self.worktodo_add = self.farm / "worktodo.add"
        self.archive = self.pool / "fetched.json.txt"
        merge.POOL = str(self.pool)
        merge.FARM = str(self.farm)
        merge.WORKTODO = str(self.worktodo)
        merge.WORKTODO_ADD = str(self.worktodo_add)
        merge.POOL_WORKTODO = str(self.pool_worktodo)
        merge.ARCHIVE = str(self.archive)
        self.pool_worktodo.write_text("ECM2=aid,1,2,200000,1,1000000,100000000,2\n", encoding="utf-8")
        self.worktodo.write_text("[Worker #1]\n", encoding="utf-8")

    def tearDown(self):
        self.temp.cleanup()

    def test_pending_add_is_not_overwritten_or_pool_cleared(self):
        existing = "[Worker #1]\nECM2=other,1,2,300000,1,1000000,100000000,1\n"
        self.worktodo_add.write_text(existing, encoding="utf-8")
        self.assertEqual(merge.main(), 0)
        self.assertEqual(self.worktodo_add.read_text(encoding="utf-8"), existing)
        self.assertTrue(self.pool_worktodo.exists())
        self.assertFalse(self.archive.exists())

    def test_crash_recovery_subtracts_visible_exact_lines(self):
        duplicate = "ECM2=aid,1,2,200000,1,1000000,100000000,1"
        self.pool_worktodo.write_text("ECM2=aid,1,2,200000,1,1000000,100000000,1\n", encoding="utf-8")
        self.worktodo.write_text("[Worker #1]\n" + duplicate + "\n", encoding="utf-8")
        with patch.object(merge.os, "link", side_effect=AssertionError("unexpected publish")):
            self.assertEqual(merge.main(), 0)
        self.assertFalse(self.worktodo_add.exists())
        self.assertEqual(self.pool_worktodo.read_text(encoding="utf-8"), "")
        self.assertTrue(self.archive.exists())
        self.assertEqual(len(self.archive.read_text(encoding="utf-8").splitlines()), 1)

    def test_ecm2_pool_line_matches_mprime_normalized_ecm_line(self):
        queued = "ECM=aid,1,2,200000,1,1000000,100000000,1"
        self.worktodo.write_text("[Worker #1]\n" + queued + "\n" + queued + "\n", encoding="utf-8")
        self.assertEqual(merge.main(), 0)
        self.assertFalse(self.worktodo_add.exists())
        self.assertEqual(self.pool_worktodo.read_text(encoding="utf-8"), "")

    def test_new_add_file_is_published_without_overwrite(self):
        self.assertEqual(merge.main(), 0)
        self.assertTrue(self.worktodo_add.exists())
        lines = self.worktodo_add.read_text(encoding="utf-8").splitlines()
        self.assertEqual(sum(line.startswith("ECM2=") for line in lines), 2)
        self.assertEqual(self.pool_worktodo.read_text(encoding="utf-8"), "")


if __name__ == "__main__":
    unittest.main()
