"""Check the documented public claim-auditor entry point."""

import json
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


class TableEvidenceTest(unittest.TestCase):
    def test_missing_hypothesis_observation_is_not_rendered_as_a_measured_zero(self):
        with TemporaryDirectory() as raw:
            run = Path(raw)
            (run / "ACCEPTANCE.json").write_text(
                json.dumps({"run_id": "unit", "hypotheses": [
                    {"id": "missing", "outcome": "not run"},
                    {"id": "null", "observed": None, "outcome": "not run"},
                    {"id": "measured", "observed": 0, "outcome": "pass"},
                ]}),
                encoding="utf-8",
            )
            emitter = ROOT / "python" / "crosscap_lab" / "table_emitter.py"
            out = run / "tables"
            result = subprocess.run(
                [sys.executable, str(emitter), "--acceptance", str(run), "--out", str(out)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            table = (out / "hypotheses_summary.md").read_text(encoding="utf-8")
            self.assertIn("| missing |  | not reported | not run |", table)
            self.assertIn("| null |  | not reported | not run |", table)
            self.assertIn("| measured |  | 0 | pass |", table)

    def test_missing_gate_timings_and_refinement_errors_are_not_zero(self):
        with TemporaryDirectory() as raw:
            run = Path(raw)
            (run / "ACCEPTANCE.json").write_text(
                json.dumps({"run_id": "unit", "gates": [
                    {"gate_id": "skipped", "status": "not run"},
                    {"gate_id": "instant", "status": "pass", "elapsed_ms": 0},
                ]}),
                encoding="utf-8",
            )
            (run / "spectrum_artifact.json").write_text(
                json.dumps({"refinement": {
                    "levels": [{"mesh_h": 0.5, "num_dofs": 8},
                               {"mesh_h": 0.25, "num_dofs": 16},
                               {"num_dofs": 32}],
                    "errors_first_nonzero": [0, None],
                }}),
                encoding="utf-8",
            )
            emitter = ROOT / "python" / "crosscap_lab" / "table_emitter.py"
            out = run / "tables"
            result = subprocess.run(
                [sys.executable, str(emitter), "--acceptance", str(run), "--out", str(out)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            gates = (out / "gates_summary.md").read_text(encoding="utf-8")
            self.assertIn("| skipped |  | not run | not reported |", gates)
            self.assertIn("| instant |  | pass | 0 ms |", gates)
            table = (out / "fem_refinement_table.md").read_text(encoding="utf-8")
            self.assertIn("| 0.50000 | 8 | - | 0.000e+00 |", table)
            self.assertIn("| 0.25000 | 16 | - | not reported |", table)
            self.assertIn("| not reported | 32 | - | not reported |", table)
            self.assertNotIn("mean order=0.000", table)


    def test_extended_studies_do_not_invent_zero_observations(self):
        with TemporaryDirectory() as raw:
            run = Path(raw)
            (run / "ACCEPTANCE.json").write_text(json.dumps({"run_id": "unit"}))
            ext = run / "studies_ext"
            ext.mkdir()
            (ext / "06_differential_and_cw_topology.json").write_text(json.dumps({
                "calugareanu_white_knots": [
                    {"half_twists": 2, "ribbon_twist": 0.0},
                    {"half_twists": 3, "gauss_linking_number": None, "calugareanu_residual": 0.0}
                ]}))
            (ext / "08_advanced_fem_and_unoriented_cft.json").write_text(json.dumps({
                "minimal_model_ladder": [
                    {"model_name": "unknown", "num_primaries": 0},
                    {"model_name": "known", "central_charge": 0.5, "p_involution_err": 0.0}
                ]}))
            emitter = ROOT / "python" / "crosscap_lab" / "table_emitter.py"
            out = run / "tables"
            result = subprocess.run([sys.executable, str(emitter), "--acceptance", str(run),
                                     "--out", str(out)], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            knots = (out / "knot_invariants_table.md").read_text()
            self.assertIn("| 2 | not reported | 0.0000 | not reported | not reported |", knots)
            self.assertIn("| 3 | not reported | not reported | not reported | 0.00e+00 |", knots)
            models = (out / "minimal_models_table.md").read_text()
            self.assertIn("| unknown | not reported | 0 | not reported | not reported | not reported |", models)
            self.assertIn("| known | 0.5000 | not reported | not reported | 0.00e+00 | not reported |", models)

if __name__ == "__main__":
    unittest.main()
