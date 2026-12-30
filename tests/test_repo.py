"""Standard-library checks: references, stored results and README agree. No simulator needed."""
import csv, json, math, os, sys, unittest
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [os.path.join(R, "bench"), os.path.join(R, "plant"), os.path.join(R, "column")]
import score, score_plant, score_column
from tasks import TASKS
class T(unittest.TestCase):
    def test_pipe_reference_solves_colebrook(self):
        rho, mu, d = 999.1, 1.0016e-3, .1; v = 10 / rho / (math.pi * d * d / 4); re = rho * v * d / mu; f = .02
        for _ in range(100): f = (-2 * math.log10(5e-5 / d / 3.7 + 2.51 / re / math.sqrt(f))) ** -2
        self.assertAlmostEqual(f * 1000 / d * rho * v * v / 2000, TASKS["pipe_dp"]["ref"], delta=.05)
    def test_shift_reference_matches_k(self): k = math.sqrt(4.2267); self.assertAlmostEqual(k / (1 + k), TASKS["wgs_eq"]["ref"], places=4)
    def test_exchanger_reference_satisfies_lmtd(self):
        a, b = 126.85 - 47.4404, 86.1135 - 26.85; self.assertAlmostEqual(2.5 * (a - b) / math.log(a / b), TASKS["hx_ua"]["ref"], delta=.02)
    def test_every_result_is_a_known_task(self):
        for r in score.table(): self.assertIn(r[1], TASKS); self.assertNotEqual(r[7], "failed", r)
    def test_readme_tables_are_current(self): s = open(os.path.join(R, "README.md")).read(); self.assertIn(score.md(score.table()), s); self.assertIn(score_plant.md(), s); self.assertIn(score_column.md(), s)
    def test_fluid(self):
        f = json.load(open(os.path.join(R, "plant", "fluid.json"))); self.assertAlmostEqual(sum(c["z"] for c in f["compounds"]), 1, places=9); n = {c["name"] for c in f["compounds"]}; self.assertTrue(all(a in n and b in n for a, b, _ in f["kij"]))
    def test_plant_mass_balance_closes(self):
        for fn in ("plant_neqsim.csv", "plant_thermo.csv"):
            rows = list(csv.DictReader(open(os.path.join(R, "results", fn)))); self.assertEqual([int(r["case"]) for r in rows], list(range(len(rows))))
            for r in rows:
                if r["converged"] == "True": self.assertLess(float(r["balance_rel"]), 2e-6)
    def test_column_results(self):
        for t, _ in score_column.TOOLS:
            p = 0
            for q, r in sorted(score_column.load(t).items()):
                self.assertEqual(r["converged"], "True"); self.assertAlmostEqual(sum(float(r[k]) for k in ("mch", "toluene", "phenol")), 1, places=5); self.assertLess(float(r["balance_rel"]), 1e-5)
                self.assertGreater(float(r["mch"]), p); p = float(r["mch"])                       # more solvent, purer distillate
if __name__ == "__main__": unittest.main()
