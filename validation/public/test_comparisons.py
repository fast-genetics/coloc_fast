"""Small synthetic checks. Run with python3 validation/public/test_comparisons.py."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class Comparisons(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "r").mkdir()
        (self.root / "fast").mkdir()

    def write(self, name, data):
        (self.root / name).write_text(data)

    def check(self, script, *args, ok=True):
        result = subprocess.run([sys.executable, Path(__file__).with_name(script), *args],
                                cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0 if ok else 1, result.stdout + result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    header = ("region_id tissue gene status n1 n2 nsnps H0 H1 H2 H3 H4 PP.H4 "
              "priors n_warnings warnings_md5 results_md5 message").replace(" ", "\t") + "\n"
    row = ("A\tT\tG\tok\t2\t2\t2\t0x1p+0\t0x0p+0\t0x0p+0\t0x0p+0\t0x0p+0\t0\t"
           "0x1p-10 0x1p-10 0x1p-12\t1\t-\t-\t\n")
    digest = row.replace("\t-\t-\t", "\t" + "a"*32 + "\t" + "b"*32 + "\t")

    def test_batch(self):
        self.write("ref", self.header + self.digest)
        self.write("out", self.header + self.digest)
        self.check("compare.py", "ref", "out", "--require-digests")
        self.write("ref", self.header + self.row)
        self.write("out", self.header + self.row)
        self.check("compare.py", "ref", "out")
        self.check("compare.py", "ref", "out", "--require-digests", ok=False)
        self.check("compare_modes.py", "ref", "out")

    def test_incomplete_digest(self):
        self.write("ref", self.header + self.digest)
        for part in ("a"*32, "b"*32):
            for replacement in ("-", "NA", "", "c"*32):
                with self.subTest(part=part, replacement=replacement):
                    self.write("out", self.header + self.digest.replace(part, replacement))
                    self.check("compare.py", "ref", "out", ok=False)

    def test_duplicate_pairs(self):
        self.write("ref", self.header + self.row)
        self.write("out", self.header + self.row * 2)
        for script in ("compare.py", "compare_modes.py"):
            with self.subTest(script=script):
                self.check(script, "ref", "out", ok=False)

    def test_batch_error(self):
        self.write("ref", "region_id\ttissue\tgene\tstatus\tmessage\nA\tT\tG\terror\tbad data\n")
        error = "A\tT\tG\terror\t" + "NA\t"*13 + "bad data\n"
        self.write("out", self.header + error)
        self.check("compare.py", "ref", "out")
        self.write("out", self.header + error.replace("bad data", "other"))
        self.check("compare.py", "ref", "out", ok=False)
        self.write("out", self.header + "A\tT\tG\terror\tbad data\n")
        self.check("compare.py", "ref", "out", ok=False)

    def susie(self, ok=True):
        self.check("susie_compare.py", "pairs", "r", "fast", ok=ok)

    def test_no_sets(self):
        self.write("pairs", "k\n1\n")
        self.write("r/1.summary.tsv", "nsnps\nNA\n")
        self.write("r/1.warnings.txt", "")
        self.write("fast/1.summary.tsv", "nsnps\nNA\n")
        self.susie(ok=False)  # absent stderr
        self.write("fast/1.stderr.txt", "")
        self.susie()
        self.write("fast/1.summary.tsv", "nsnps\n42\n")
        self.susie(ok=False)

    def test_susie_error(self):
        self.write("pairs", "k\n1\n")
        self.write("r/1.summary.tsv", "Error: bad data\ndetail\n")
        self.write("r/1.warnings.txt", "first\nsecond\n")
        self.write("fast/1.stderr.txt", "Warning: first\nWarning: second\nError: bad data\ndetail\n")
        self.susie()
        for stderr in ("Error: bad data\ndetail\n", "Warning: first\nWarning: second\nError: bad data\n"):
            with self.subTest(stderr=stderr):
                self.write("fast/1.stderr.txt", stderr)
                self.susie(ok=False)

    def test_susie_results(self):
        self.write("pairs", "k\n1\n")
        self.write("r/1.warnings.txt", "")
        self.write("fast/1.stderr.txt", "")
        for folder in ("r", "fast"):
            self.write(folder + "/1.summary.tsv", "nsnps\thit1\n1\ts1\n")
        self.write("r/1.results.tsv", "snp\tSNP.PP.H4.abf\ns1\t0x1p+0\n")
        self.write("fast/1.results.tsv", "snp\tSNP.PP.H4.abf\ns1\t1\n")
        self.susie()
        self.write("fast/1.results.tsv", "snp\tSNP.PP.H4.abf\ns1\t0.9999999999999999\n")
        self.susie(ok=False)


if __name__ == "__main__":
    unittest.main()
