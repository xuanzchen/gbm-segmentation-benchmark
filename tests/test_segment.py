import os
import tempfile
import unittest

import numpy as np
import pandas as pd

from synthetic import make_fov, make_site


class SegmentTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.cfg = make_site(self.tmp.name)
        self.s = self.cfg.sample("GBM002")
        self.spots, self.lab = make_fov(self.s, "Position001")

    def tearDown(self):
        self.tmp.cleanup()

    def test_prep(self):
        from segbench.segment.prep import prep_fov
        prep_fov(self.s, "Position001")
        r = pd.read_parquet(self.s.data("Position001") / "reads.parquet")
        nuc = pd.read_parquet(self.s.data("Position001") / "nuclei.parquet")
        self.assertEqual(len(r), len(self.spots))
        self.assertTrue((r.read_id.to_numpy() == np.arange(len(r))).all())
        z, y, x = r.z.to_numpy() - 1, r.y.to_numpy(), r.x.to_numpy()
        self.assertTrue((r.nucleus.to_numpy() == self.lab[z, y, x]).all())
        self.assertTrue(((r.nn_dist == 0) == (r.nucleus > 0)).all())
        far = r[r.nucleus == 0]
        self.assertTrue(far.nn_label.isin([1, 2]).all())
        self.assertEqual(list(nuc.label), [1, 2])
        self.assertEqual(int(nuc.voxels[0]), int((self.lab == 1).sum()))
        self.assertAlmostEqual(float(nuc.cx[0]), 6.5)
        self.assertAlmostEqual(float(nuc.cz[0]), 2.5)   # 1-based slice
        self.assertTrue((r.gene + "_" + r.assay == r.gene_raw).all())
        self.assertAlmostEqual(float(r.x_um.iloc[0]), r.x.iloc[0] * 0.142)

    def test_expand(self):
        import tifffile
        from segbench.segment.expand import expand_masks
        from segbench.segment.prep import prep_fov
        prep_fov(self.s, "Position001")
        run = self.s.run("cp", "Position001")
        run.mkdir(parents=True)
        mk = np.zeros((4, 16, 16), np.uint32)
        mk[1:3, 2:5, 2:5] = 7
        tifffile.imwrite(run / "masks.tif", mk, photometric="minisblack")
        expand_masks(self.s, "cp", 1.0, ["Position001"])
        a = pd.read_parquet(self.s.run("cp_e1", "Position001") / "assign.parquet")
        r = pd.read_parquet(self.s.data("Position001") / "reads.parquet")
        inside = mk[r.z - 1, r.y // 2, r.x // 2] > 0
        self.assertTrue((a.cell[inside] == 7).all())
        self.assertTrue(a.cell.isin([7, -1]).all())
        # a read is assigned iff the binned voxel is within 1 um of the mask (z 0.339 um, xy 0.284 um per voxel)
        from scipy import ndimage as ndi
        dist = ndi.distance_transform_edt(mk == 0, sampling=(0.339, 0.284, 0.284))
        within = dist[r.z - 1, r.y // 2, r.x // 2] <= 1.0
        self.assertTrue(((a.cell == 7) == within).all())

    def test_lab_layout(self):
        from segbench.publish.layout import lab_layout
        try:   # the lab layout links the spot tables; Windows without the symlink privilege cannot
            os.symlink(self.tmp.name, os.path.join(self.tmp.name, "link_test"))
        except OSError:
            self.skipTest("no symlinks on this system")
        from segbench.segment.prep import prep_fov
        prep_fov(self.s, "Position001")
        r = pd.read_parquet(self.s.data("Position001") / "reads.parquet")
        run = self.s.run("cs", "Position001")
        run.mkdir(parents=True)
        cell = np.where(r.nucleus > 0, r.nucleus, -1)
        pd.DataFrame({"read_id": r.read_id, "cell": cell}).to_parquet(run / "assign.parquet", index=False)
        stage = self.s.publish_reg
        lab_layout(self.s, "cs", "cs", stage, "nucleus")
        out = stage / "Position001" / "seg" / "clustermap_cs"
        rr = pd.read_csv(out / "remain_reads_assigned.csv")
        cc = pd.read_csv(out / "cell_center.csv", index_col=0)
        self.assertEqual(list(rr.columns), ["gene_name", "spot_location_1", "spot_location_2", "spot_location_3", "gene",
                                            "is_noise", "clustermap"])
        self.assertTrue((rr.clustermap.to_numpy() == cell).all())
        self.assertTrue((rr.spot_location_3.to_numpy() == r.z.to_numpy()).all())
        self.assertEqual(sorted(cc.cell_barcode), sorted(set(cell[cell > 0])))
        self.assertTrue((out / f"{self.s.match}_clean_genes.csv").is_symlink())
        lab_layout(self.s, "cs", "csr", stage, "reads")   # read centroids
        cc2 = pd.read_csv(stage / "Position001" / "seg" / "clustermap_csr" / "cell_center.csv", index_col=0)
        m = rr[rr.clustermap == 1][["spot_location_1", "spot_location_2", "spot_location_3"]].mean().round().astype(int)
        self.assertEqual(cc2.set_index("cell_barcode").loc[1, "x"], m.spot_location_1)


if __name__ == "__main__":
    unittest.main()
