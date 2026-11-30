import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("result_spool", ROOT / "apn" / "result_spool.py")
spool = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(spool)


class ResultSpoolTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.farm = self.root / "farm1"
        self.apn = self.root / "apn"
        self.farm.mkdir()
        self.apn.mkdir()
        self.source = self.farm / "results.json.txt"
        # write_bytes: Path.write_text translates "\n" to os.linesep, which
        # would make the byte offsets asserted below platform-dependent.
        self.source.write_bytes(b"{result one}\n")
        spool.SOURCE = str(self.source)
        spool.CURSOR = str(self.root / ".apn-test-results.cursor")
        spool.JOURNAL = str(self.root / ".apn-test-results.pending.json")
        spool.SNAPSHOT = str(self.root / ".apn-test-private-snapshot.json.txt")
        spool.SENT = str(self.root / ".apn-test-sent.txt")
        spool.ARCHIVE = str(self.root / ".apn-test-archive.txt")
        spool.WORKTODO_SOURCE = str(self.farm / "worktodo.txt")
        spool.WORKTODO_VIEW = str(self.root / ".apn-test-worktodo-view.txt")

    def tearDown(self):
        self.temp.cleanup()

    def test_concurrent_append_after_snapshot_is_not_lost(self):
        original_atomic_json = spool.atomic_json
        injected = False

        def append_after_journal(path, value):
            nonlocal injected
            original_atomic_json(path, value)
            if path == spool.JOURNAL and not injected:
                with open(spool.SOURCE, "a", encoding="utf-8") as source:
                    source.write("{result two}\n")
                injected = True

        with patch.object(spool, "atomic_json", side_effect=append_after_journal):
            self.assertEqual(spool.prepare(), 1)
        self.assertEqual(self.source.read_text(encoding="utf-8"), "{result one}\n{result two}\n")
        self.assertEqual(Path(spool.SNAPSHOT).read_text(encoding="utf-8"), "{result one}\n")
        self.assertFalse(Path(spool.CURSOR).exists())

        Path(spool.SENT).write_bytes(b"{result one}\n")
        self.assertEqual(spool.prepare(), 0)
        self.assertEqual(Path(spool.CURSOR).read_text(encoding="ascii"), str(len(b"{result one}\n")) + "\n")
        self.assertEqual(spool.prepare(), 1)
        self.assertEqual(Path(spool.SNAPSHOT).read_text(encoding="utf-8"), "{result two}\n")
        self.assertEqual(self.source.read_text(encoding="utf-8"), "{result one}\n{result two}\n")

    def test_historical_duplicate_is_terminal_under_apn_identity_rules(self):
        Path(spool.SENT).write_bytes(b"{result one}\n")
        self.assertEqual(spool.prepare(), 0)
        self.assertFalse(Path(spool.JOURNAL).exists())
        self.assertEqual(Path(spool.ARCHIVE).read_text(encoding="utf-8"), "{result one}\n")
        self.assertEqual(Path(spool.CURSOR).read_text(encoding="ascii"), str(len(b"{result one}\n")) + "\n")

    def test_pending_batch_survives_restart_and_retries(self):
        self.assertEqual(spool.prepare(), 1)
        self.assertTrue(Path(spool.JOURNAL).exists())
        self.assertEqual(spool.prepare(), 1)
        Path(spool.SENT).write_bytes(b"{result one}\n")
        self.assertEqual(spool.prepare(), 0)
        self.assertEqual(Path(spool.JOURNAL).exists(), False)
        self.assertEqual(Path(spool.ARCHIVE).read_text(encoding="utf-8"), "{result one}\n")

    def test_partial_final_line_waits_for_newline(self):
        self.source.write_bytes(b"{result one}\n{partial")
        self.assertEqual(spool.prepare(), 1)
        self.assertEqual(Path(spool.SNAPSHOT).read_text(encoding="utf-8"), "{result one}\n")
        Path(spool.SENT).write_bytes(b"{result one}\n")
        self.assertEqual(spool.prepare(), 0)
        with open(self.source, "ab") as source:
            source.write(b" line}\n")
        self.assertEqual(spool.prepare(), 1)
        self.assertEqual(Path(spool.SNAPSHOT).read_text(encoding="utf-8"), "{partial line}\n")

    def test_worktodo_view_strips_section_headers_and_blank_lines(self):
        Path(spool.WORKTODO_SOURCE).write_bytes(
            b"[Worker #1]\n"
            b"ECM2=aaa,1,2,200000,-1,1000000,100000000,1\n"
            b"\n"
            b"ECM=bbb,1,2,200001,-1,1000000,100000000,1\n"
            b"\n"
            b"[Worker #2]\n"
        )
        spool.sync_worktodo_view()
        self.assertEqual(
            Path(spool.WORKTODO_VIEW).read_bytes(),
            b"ECM2=aaa,1,2,200000,-1,1000000,100000000,1\n"
            b"ECM=bbb,1,2,200001,-1,1000000,100000000,1\n",
        )


if __name__ == "__main__":
    unittest.main()
