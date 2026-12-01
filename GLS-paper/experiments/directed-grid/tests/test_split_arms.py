"""Regression checks for independent Section 5 arms and shared-input concurrency."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from threading import Lock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import run_replicates as driver


class SeparateArms(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def args(self, arm="gls"):
        return SimpleNamespace(output=self.root, arm=arm, action="run", unstable="redraw",
                               device="cpu", per_job=1, rscript="Rscript",
                               sources="source-id", r_runtime="R-id", python_runtime={"torch": "test"})

    def generate(self, command, **kwargs):
        folder = Path(command[-2])
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "inputs").mkdir(exist_ok=True)
        (folder / "inputs" / "panels.rds").write_bytes(b"frozen data")
        (folder / "input_manifest.csv").write_text("manifest")
        (folder / "benchmark_data").mkdir(exist_ok=True)
        (folder / "benchmark_data" / "counts.csv").write_text("counts")
        return SimpleNamespace(returncode=0)

    def test_concurrent_arms_generate_once(self):
        commands = []
        stages = []
        guard = Lock()

        def generate(command, **kwargs):
            with guard:
                commands.append(command)
            time.sleep(.05)
            return self.generate(command, **kwargs)

        def stage(args, job, study, name, command, outputs, env, gpu, neural=False):
            with guard:
                stages.append((args.arm, name))

        with patch.object(driver.subprocess, "run", side_effect=generate), \
             patch.object(driver, "execute_stage", side_effect=stage), \
             patch.object(driver, "collect_if_ready", return_value=False):
            with ThreadPoolExecutor(max_workers=2) as pool:
                futures = [pool.submit(driver.run_study, self.args(arm), 1, "signal", Lock())
                           for arm in ("gls", "benchmarks")]
                for future in futures:
                    future.result()
        self.assertEqual(len(commands), 1)
        self.assertEqual({n for arm,n in stages if arm == "gls"}, {"fit"})
        self.assertEqual({n for arm,n in stages if arm == "benchmarks"}, {"pnar", "sa", "neural"})
        job = self.root / "rep-001" / "signal"
        self.assertTrue((job / "gls.done").is_file())
        self.assertTrue((job / "benchmarks.done").is_file())

    def test_benchmarks_can_run_first(self):
        stages = []
        with patch.object(driver.subprocess, "run", side_effect=self.generate), \
             patch.object(driver, "execute_stage", side_effect=lambda *a,**k: stages.append(a[3])), \
             patch.object(driver, "collect_if_ready", return_value=False):
            driver.run_study(self.args("benchmarks"),1,"signal",Lock())
        self.assertEqual(stages, ["pnar","sa","neural"])
        self.assertFalse((self.root / "rep-001/signal/gls.done").exists())

    def test_frozen_input_tampering_stops_fit(self):
        args = self.args()
        args.action = "data"
        with patch.object(driver.subprocess, "run", side_effect=self.generate):
            driver.run_study(args,1,"signal",Lock())
        (self.root / "rep-001/signal/results/inputs/panels.rds").write_bytes(b"changed")
        with patch.object(driver, "execute_stage") as run, self.assertRaisesRegex(ValueError, "Frozen inputs"):
            driver.run_study(args,1,"signal",Lock())
        run.assert_not_called()

    def test_paired_arms_select_correct_methods(self):
        commands = []
        stages = []

        def stage(args, job, study, name, command, outputs, env, gpu, neural=False):
            commands.append(list(map(str,command)))
            stages.append((args.arm,name))
            if args.arm == "gls":
                self.assertTrue(all("/lasso/" not in f for f in outputs))

        with patch.object(driver, "prepare_data", return_value=123), \
             patch.object(driver, "execute_stage", side_effect=stage), \
             patch.object(driver, "collect_if_ready", return_value=False):
            driver.run_study(self.args(),1,"paired",Lock())
            driver.run_study(self.args("benchmarks"),1,"paired",Lock())
        self.assertEqual(stages,[("gls","fit"),("benchmarks","lasso"),("benchmarks","prepare"),
                                 ("benchmarks","sa"),("benchmarks","neural")])
        self.assertIn("gls",commands[0])
        self.assertIn("lasso",commands[1])

    def test_stage_missing_output_is_rebuilt(self):
        args = self.args()
        job = self.root / "job"
        folder = job / "results"
        folder.mkdir(parents=True)
        target = folder / "result.csv"
        target.write_text("original")
        driver.write_json(job / "fit.done", {"outputs": driver.hashes(folder,["result.csv"])})
        target.unlink()

        def execute(*args,**kwargs):
            target.write_text("rebuilt")
            return SimpleNamespace(returncode=0)

        with patch.object(driver.subprocess,"run",side_effect=execute) as run:
            driver.execute_stage(args,job,"signal","fit",["Rscript"],["result.csv"],{},Lock())
            self.assertEqual(run.call_count,1)
        self.assertEqual(target.read_text(),"rebuilt")

    def test_complete_stage_is_reused(self):
        args = self.args()
        job = self.root / "job"
        folder = job / "results"
        folder.mkdir(parents=True)
        (folder / "result.csv").write_text("original")
        driver.write_json(job / "fit.done", {"outputs": driver.hashes(folder,["result.csv"])})
        with patch.object(driver.subprocess,"run") as run:
            driver.execute_stage(args,job,"signal","fit",["Rscript"],["result.csv"],{},Lock())
            run.assert_not_called()

    def test_arms_can_use_gpu_only_for_benchmarks(self):
        stages = []
        with patch.object(driver.subprocess,"run",side_effect=self.generate), \
             patch.object(driver,"execute_stage",side_effect=lambda *a,**k: stages.append(a[3])), \
             patch.object(driver,"collect_if_ready",return_value=False):
            driver.run_study(self.args(),1,"signal",Lock())
            args = self.args("benchmarks")
            args.device = "cuda"
            driver.run_study(args,1,"signal",Lock())
        self.assertEqual(stages,["fit","pnar","sa","neural"])

    def test_same_arm_cannot_run_twice(self):
        path = self.root / "arm.lock"
        with driver.file_lock(path):
            with self.assertRaises(RuntimeError), driver.file_lock(path):
                pass

    def test_failed_stage_has_no_completion_record(self):
        args = self.args()
        job = self.root / "job"
        (job / "results").mkdir(parents=True)
        with patch.object(driver.subprocess,"run",return_value=SimpleNamespace(returncode=1)):
            with self.assertRaisesRegex(RuntimeError,"stage fit failed"):
                driver.execute_stage(args,job,"signal","fit",["Rscript"],["result.csv"],{},Lock())
        self.assertFalse((job / "fit.done").exists())

    def test_software_error_does_not_redraw(self):
        args = self.args()
        job = self.root / "job"
        job.mkdir()
        identity = {"study":"signal","replicate":1}
        with patch.object(driver.subprocess,"run",return_value=SimpleNamespace(returncode=1)) as run:
            with self.assertRaisesRegex(RuntimeError,"Generator error"):
                driver.prepare_data(args,job,identity,{})
        self.assertEqual(run.call_count,1)
        self.assertFalse((job / "data.json").exists())

    def test_explicit_rejection_can_be_recorded(self):
        args = self.args()
        args.unstable = "record"
        job = self.root / "job"
        job.mkdir()
        with patch.object(driver.subprocess,"run",return_value=SimpleNamespace(returncode=42)) as run:
            seed = driver.prepare_data(args,job,{"study":"signal","replicate":1},{})
        self.assertIsNone(seed)
        self.assertEqual(run.call_count,1)

    def test_signal_and_paired_strengths_are_distinct(self):
        self.assertEqual(driver.SIGNALS, ("0.00","0.10","0.15"))
        self.assertEqual(len(driver.CASES),8)
        self.assertEqual(list(driver.PAIRED_SIGNALS.values()).count(.10),4)
        self.assertEqual(list(driver.PAIRED_SIGNALS.values()).count(.15),4)
        self.assertEqual(set(driver.PAIRED_SIGNALS.values()),{.10,.15})
        for base in ("physical_static","physical_dynamic","mixed_static","mixed_dynamic"):
            self.assertEqual(driver.PAIRED_SIGNALS[base],.10)
            self.assertEqual(driver.PAIRED_SIGNALS[base+"_q015"],.15)

    def test_plan_defaults_to_ten_replicates(self):
        with patch.object(sys,"argv",["run_replicates.py","plan","--cores","1"]), \
             patch("builtins.print") as output:
            driver.main()
        text = " ".join(str(call) for call in output.call_args_list)
        self.assertIn("replicates 1..10",text)
        self.assertIn("mixed_dynamic_q015=0.15",text)

    def test_join_waits_for_both_arms(self):
        job = self.root / "job"
        job.mkdir()
        (job / "gls.done").write_text("{}")
        with patch.object(driver,"execute_stage") as stage:
            self.assertFalse(driver.collect_if_ready(self.args(),job,"signal",123,{},Lock()))
            stage.assert_not_called()


if __name__ == "__main__":
    unittest.main()
