"""Run from the project root with python3 -m unittest discover -s tests."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from mender.runner import ROOT, parse, sha


class CliTests(unittest.TestCase):
    def call(self, *args, ok=True):
        r = subprocess.run([sys.executable, "-m", "mender", *args], cwd=ROOT,
                           capture_output=True, text=True)
        self.assertEqual(r.returncode == 0, ok, r.stderr)
        return r

    def test_help(self):
        self.assertIn("trace", self.call("--help").stdout)

    def test_invalid_config(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)/"test.json"
            cfg = json.loads((ROOT/"configs/smoke.json").read_text())
            for key, bad in (("n", 0), ("radius", -1), ("neighbours", 6),
                             ("bias", 1.1), ("length", float("nan")), ("lag", True)):
                obj = dict(cfg, base=dict(cfg["base"], **{key: bad}))
                p.write_text(json.dumps(obj))
                with self.assertRaises(ValueError):
                    parse(p)
            cfg["cases"] = {"../bad": {}}
            p.write_text(json.dumps(cfg))
            self.call("run", "--config", str(p), "--out", folder, ok=False)

    def test_ledger_resume_and_trace(self):
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder)/"out"
            cmd = ["run", "--out", str(dest), "--batch", "3"]
            self.call(*cmd)
            ledger = dest/"trials.csv"
            original = ledger.read_bytes()
            self.assertEqual(sha(original), json.loads((dest/"receipt.json").read_text())["sha256"])
            self.assertEqual(len(original.splitlines()), 193)
            self.assertIn("Verified complete", self.call(*cmd).stdout)
            # Simulated interruption, entirely within the test's own temporary directory.
            ledger.write_bytes(original[:150])
            (dest/".parts"/"edge.41.csv").write_bytes(b"truncated")
            self.call(*cmd)
            self.assertEqual(ledger.read_bytes(), original)
            self.call("run", "--out", str(dest), "--batch", "4", ok=False)
            self.assertEqual(ledger.read_bytes(), original)
            trace = self.call("trace", "--config", "configs/smoke.json", "--seed", "41")
            rows = [json.loads(line) for line in trace.stdout.splitlines()]
            self.assertEqual(len(rows), 1+6+54*7)
            expected = list(csv.DictReader(original.decode().splitlines()))[:6]
            for row in expected:
                pol = row["policy"]
                states = [d for d in rows if d.get("policy")==pol and d["type"]=="step"]
                self.assertEqual(len(states), 54)
                first = next((d["t"] for d in states if d["crossing"]), 55)
                self.assertEqual(first, int(row["first"]))
                self.assertEqual(int(states[-1]["bits"],16).bit_count(), int(row["damaged"]))

    def test_disjoint(self):
        ids = set()
        for p in (ROOT/"configs").glob("*.json"):
            cfg, _ = parse(p)
            seeds = set(range(cfg["seed"], cfg["seed"]+cfg["pairs"]))
            self.assertFalse(ids.intersection(seeds), p)
            ids.update(seeds)


if __name__ == "__main__":
    unittest.main()
