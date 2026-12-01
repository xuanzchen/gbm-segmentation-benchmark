import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from segbench.config import ConfigError, strip_sample
from segbench.families import FAMILIES, FAMILY_OF, LINEAGE_MARKERS, OWN_LINEAGE, PURITY_LINEAGES, PURITY_OWN

from synthetic import make_site

SRC = Path(__file__).resolve().parents[1] / "src"


class ConfigTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.cfg = make_site(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_samples_and_arms(self):
        self.assertEqual(len(self.cfg.sample_names), 10)
        self.assertNotIn("_doc", self.cfg.study["samples"])
        self.assertEqual(self.cfg.viewer_arms[0], "orig")
        self.assertEqual(self.cfg.arm("comseg")["run"], "comseg_d15r30")
        with self.assertRaises(ConfigError):
            self.cfg.arm("nope")
        with self.assertRaises(ConfigError):
            self.cfg.sample("GBM999")

    def test_paths(self):
        s = self.cfg.sample("GBM005")
        self.assertEqual(s.match, "goodPoints_max3d_0.1_tri")
        self.assertEqual(s.root, Path(self.tmp.name) / "raw_root" / "GBM005" / "02_registration001_GBM005")
        self.assertEqual(s.atlas_param, "d1to30_k15_a1_u15_md0.001_sp3_p30_s1234_r1.4")
        self.assertEqual(s.cluster_key, "cluster.single.res1.4")
        self.assertEqual(s.arm_dir("linsize").parent.name, "03_integration001_GBM005")
        self.assertTrue(str(s.arm_dir("linsize")).startswith(str(Path(self.tmp.name) / "raw_root")))
        self.assertTrue(str(s.arm_dir("comseg")).startswith(str(s.work)))
        m = self.cfg.sample("GBM010")
        self.assertTrue(m.mirror and m.normal)
        self.assertEqual(m.root, Path(self.tmp.name) / "mirror_root" / "GBM010" / "02_registration001_GBM010")
        self.assertEqual(m.lab_root.name, "02_registration001_GBM010_ref1")
        self.assertTrue(str(m.arm_dir("linsize")).startswith(str(m.work)))   # mirror: our publish of his recipe
        self.assertEqual(m.coords_reference.name, "cr_integ_GBMp4-goodPoints_max3d_0.2_tri")
        self.assertEqual(m.draft_dir.name, "draft_v02")
        self.assertTrue(m.manual_labels.exists())

    def test_strip_sample(self):
        self.assertEqual(strip_sample("GBM005_123", "GBM005"), "123")
        self.assertEqual(strip_sample(123, "GBM005"), "123")

    def test_labels_and_families(self):
        self.assertEqual(len(FAMILY_OF), sum(len(f[3]) for f in FAMILIES))
        self.assertEqual(set(OWN_LINEAGE.values()), set(LINEAGE_MARKERS))
        self.assertNotIn("neuron", PURITY_LINEAGES)
        self.assertNotIn("neuron", PURITY_OWN)
        for name in self.cfg.sample_names:   # every hand label is a known label
            import csv
            with open(self.cfg.sample(name).manual_labels) as f:
                for row in csv.DictReader(f):
                    self.assertIn(row["label"], FAMILY_OF, (name, row))

    def test_cli(self):
        env = {k: v for k, v in os.environ.items() if not k.startswith("SEGBENCH_")}
        env["PYTHONPATH"] = str(SRC)
        out = subprocess.run([sys.executable, "-m", "segbench", "--version"], capture_output=True, text=True, env=env,
                             check=True)
        self.assertIn("segbench", out.stdout)
        out = subprocess.run([sys.executable, "-m", "segbench", "units", "GBM005", "comseg"], capture_output=True,
                             text=True, env=env)
        self.assertNotEqual(out.returncode, 0)
        self.assertIn("site config", out.stderr)


class StudyFileTest(unittest.TestCase):
    def test_json(self):
        d = json.loads((SRC.parent / "configs" / "gbm.json").read_text(encoding="utf-8"))
        for a in d["viewer_arms"]:
            self.assertIn(a, d["arms"])
        for k, a in d["arms"].items():
            if k.startswith("_") or a.get("source"):
                continue
            self.assertTrue({"suffix", "run", "label", "centres"} <= set(a), k)


if __name__ == "__main__":
    unittest.main()
