"""Check the documented public claim-auditor entry point."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[2]
AUDITOR = ROOT / "python" / "crosscap_lab" / "verify_claims.py"


class ClaimAuditorTest(unittest.TestCase):
    def test_audits_the_decoded_relative_file_before_the_anchor(self):
        with TemporaryDirectory() as raw:
            docs = Path(raw)
            (docs / "methods note.md").write_text("# Background\n", encoding="utf-8")
            (docs / "claim.md").write_text(
                "[Methods](methods%20note.md#background)\n", encoding="utf-8"
            )
            cmd = [sys.executable, str(AUDITOR), "--docs", str(docs)]
            valid = subprocess.run(cmd, capture_output=True, text=True, check=False)
            self.assertEqual(valid.returncode, 0, valid.stderr)
            (docs / "methods note.md").unlink()
            invalid = subprocess.run(cmd, capture_output=True, text=True, check=False)
            self.assertEqual(invalid.returncode, 1)
            self.assertIn("methods%20note.md", invalid.stderr)

    def test_audits_titled_links_and_angle_bracket_paths(self):
        with TemporaryDirectory() as raw:
            docs = Path(raw)
            methods = docs / "methods note.md"
            methods.write_text("# Background\n", encoding="utf-8")
            (docs / "claim.md").write_text(
                '[Titled](methods%20note.md "Methods and data")\n'
                "[Angle](<methods note.md#background> 'Read the methods')\n",
                encoding="utf-8",
            )
            cmd = [sys.executable, str(AUDITOR), "--docs", str(docs)]
            valid = subprocess.run(cmd, capture_output=True, text=True, check=False)
            self.assertEqual(valid.returncode, 0, valid.stderr)
            methods.unlink()
            invalid = subprocess.run(cmd, capture_output=True, text=True, check=False)
            self.assertEqual(invalid.returncode, 1, invalid.stderr)
            self.assertEqual(invalid.stderr.count("Broken relative link"), 2)


if __name__ == "__main__":
    unittest.main()
