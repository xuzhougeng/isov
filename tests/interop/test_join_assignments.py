"""Exercise scripts/join_assignments.py with shuffled and incomplete Parquet rows."""
import sys
import tempfile
import unittest
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from join_assignments import join


class Assignments(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        d = Path(folder.name)
        self.src, self.method, self.dst = [d / f"{p}.parquet" for p in ("src", "method", "dst")]
        self.keys = [2**63 + i for i in range(3)]
        pq.write_table(pa.table({"transcript_id": pa.array(self.keys, pa.uint64())}), self.src)

    def assignments(self, keys):
        pq.write_table(pa.table({"transcript_id": pa.array(keys, pa.uint64()),
                                 "cell_id": ["UNASSIGNED", "007"]}), self.method)

    def test_exact_id_and_missing(self):
        self.assignments([self.keys[2], self.keys[0]])
        stats = join(self.src, self.method, self.dst, "test")
        self.assertEqual(stats["absent"], 1)
        self.assertEqual(pq.read_table(self.dst)["assignment_test"].to_pylist(), ["007", None, "UNASSIGNED"])
        with self.assertRaises(FileExistsError):
            join(self.src, self.method, self.dst, "test")

    def test_bad_keys(self):
        for keys in [[self.keys[1], self.keys[1]], [self.keys[1], 0], [self.keys[0], None]]:
            self.assignments(keys)
            with self.assertRaises(ValueError):
                join(self.src, self.method, self.dst, "test")
            self.assertFalse(self.dst.exists())


if __name__ == "__main__":
    unittest.main()
