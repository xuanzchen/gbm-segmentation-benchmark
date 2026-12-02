import json
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from synthetic import make_site, make_units


def baseline_counts(units):
    """cells x genes of the labelled, stitched cells, straight from the reads"""
    cells = pd.read_parquet(units / "cells.parquet")
    rows = []
    for p in (units / "fovs.txt").read_text().split():
        r = pd.read_parquet(units / "reads" / f"{p}.parquet")
        r = r[r.cell >= 0]
        r["key"] = p + ":" + r.cell.astype(str)
        rows.append(r)
    r = pd.concat(rows)
    key = cells.position + ":" + cells.cell.astype(str)
    gid = dict(zip(key, cells.cell_global.astype(str)))
    return r.assign(cg=r.key.map(gid)).groupby(["cg", "gene"]).size()


def counts_of(h5ad):
    a = ad.read_h5ad(h5ad)
    X = sp.coo_matrix(a.X)
    return pd.Series(X.data, index=pd.MultiIndex.from_arrays([a.obs_names[X.row], a.var_names[X.col]],
                                                             names=["cg", "gene"])).groupby(level=[0, 1]).sum()


def table_of(h5ad):
    a = ad.read_h5ad(h5ad)
    return pd.DataFrame(sp.csr_matrix(a.X).toarray(), index=a.obs_names, columns=a.var_names)


def sums_by_hand(df, clu, ids, genes):
    """cells x genes table -> per cluster (ids): cells, reads, reads of each lineage's markers, reads of each gene"""
    from segbench.families import LINEAGE_MARKERS
    k = df.index.map(clu)

    def per(s):
        return s.groupby(k).sum().reindex(ids, fill_value=0).tolist()
    return {"n": df.groupby(k).size().reindex(ids, fill_value=0).tolist(), "t": per(df.sum(1)),
            "l": {L: per(df.reindex(columns=gs, fill_value=0).sum(1)) for L, gs in LINEAGE_MARKERS.items()},
            "g": df.reindex(columns=genes, fill_value=0).groupby(k).sum().reindex(ids, fill_value=0).values.tolist()}


class ReassignTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.cfg = make_site(self.tmp.name)
        self.s = self.cfg.sample("GBM002")
        self.cells = make_units(self.s, "comseg")
        self.U = self.s.units("comseg")

    def tearDown(self):
        self.tmp.cleanup()

    def base_clusters(self):
        """the clusters of the base = one cluster per label; returns cell -> cluster"""
        cl = self.s.clusters_csv("comseg")
        cl.parent.mkdir(parents=True, exist_ok=True)
        lab_cl = {"AC_like": "0", "TAM": "1", "Vascular": "2"}
        clu = dict(zip(self.cells.cell_global.astype(str), self.cells.label.map(lab_cl)))
        pd.DataFrame({"cellbarcode": list(clu), "cluster": list(clu.values())}).to_csv(cl, index=False)
        return clu

    def assertSums(self, got, expect):
        self.assertEqual(got["n"], expect["n"])
        np.testing.assert_allclose(got["t"], expect["t"], atol=0.01)
        self.assertEqual(sorted(got["l"]), sorted(expect["l"]))
        for L in expect["l"]:
            np.testing.assert_allclose(got["l"][L], expect["l"][L], atol=0.01)
        np.testing.assert_allclose(got["g"], expect["g"], atol=0.01)

    def test_fastreseg_unchanged(self):
        from segbench.reassign import rcorr
        rcorr.write_inputs(self.s, "fastreseg", "comseg", block_fovs=1)
        D = self.s.reassign_run("comseg", "fastreseg")
        self.assertEqual(sorted(p.name for p in D.glob("chunk*")), ["chunk0", "chunk1"])
        for o in D.glob("chunk*"):
            info = pd.read_csv(o / "fileinfo.csv")
            self.assertEqual(list(info.stage_X), [0.0])
            inp = pd.concat(pd.read_csv(f) for f in o.glob("Position*.csv"))
            pd.DataFrame({"read_key": inp.read_key, "cell_new": inp.CellId}).to_parquet(o / "result.parquet", index=False)
        rcorr.parse(self.s, "fastreseg", "comseg")
        pd.testing.assert_series_equal(counts_of(D / "counts.h5ad").astype(int), baseline_counts(self.U).astype(int),
                                       check_names=False)

    def test_celladmix_removal(self):
        from segbench.reassign import rcorr
        rcorr.write_inputs(self.s, "celladmix", "comseg")
        D = self.s.reassign_run("comseg", "celladmix")
        m = pd.read_parquet(D / "chunk0" / "mols.parquet")
        self.assertTrue((m.x.max() < 1000 + 100) and m.cell.str.contains(":").all())
        removed = m.mol_id.isin(m.mol_id[m.gene == "GFAP"]) & (m.celltype == "TAM")
        pd.DataFrame({"mol_id": m.mol_id, "factor": 0, "removed": removed}).to_parquet(D / "chunk0" / "result.parquet",
                                                                                      index=False)
        rcorr.parse(self.s, "celladmix", "comseg")
        c = counts_of(D / "counts.h5ad")
        b = baseline_counts(self.U)
        tam = set(self.cells.cell_global[self.cells.label == "TAM"].astype(str))
        self.assertTrue(all(c.get((g, "GFAP"), 0) == 0 for g in tam))
        self.assertEqual(int(c.sum()), int(b.sum()) - int(removed.sum()))

    def test_readlevel_and_evaluate(self):
        from segbench.reassign.evaluate import evaluate
        from segbench.reassign.readlevel import readlevel_counts
        D = self.s.reassign_run("comseg", "mistic") / "chunk0"
        D.mkdir(parents=True)
        # move every GFAP read of cell 1 (TAM) of Position001 into cell 0 (AC_like), remove its C1QC reads of cell 0
        r = pd.read_parquet(self.U / "reads" / "Position001.parquet")
        mv = r[(r.cell == 1) & (r.gene == "GFAP")]
        rm = r[(r.cell == 0) & (r.gene == "C1QC")]
        pd.DataFrame({"read_key": list("Position001:" + mv.read_id.astype(str)) + list("Position001:" + rm.read_id.astype(str)),
                      "cell_new": ["Position001:0"] * len(mv) + [""] * len(rm)}).to_parquet(D / "result.parquet", index=False)
        readlevel_counts(self.s, "comseg", "mistic")
        c = counts_of(self.s.reassign_run("comseg", "mistic") / "counts.h5ad")
        b = baseline_counts(self.U)
        self.assertEqual(int(c.sum()), int(b.sum()) - len(rm))
        self.assertEqual(c.get(("1", "GFAP"), 0), 0)
        self.assertEqual(c.get(("0", "GFAP"), 0), b.get(("0", "GFAP"), 0) + len(mv))
        # evaluation: the clusters of the base = one cluster per label
        clu = self.base_clusters()
        evaluate(self.s)
        e = json.loads(self.s.reassign_eval.read_text())
        B = e["bases"]["comseg"]
        self.assertEqual(B["done"], ["none", "mistic"])
        self.assertEqual(B["clusters"]["label"], ["AC_like", "TAM", "Vascular"])
        # families need >= 20 cells for their marker shares (here 2 cells each: none reported; see test_family_stats);
        # check one number of the cluster dot plot by hand instead
        self.assertEqual(B["families"], {"none": {}, "mistic": {}})
        genes = B["genes"]
        a = ad.read_h5ad(self.s.reassign_run("comseg", "mistic") / "counts.h5ad")
        self.assertEqual(len(B["cluster_stats"]["mistic"]["mean"]), 3)
        j = genes.index("GFAP")
        x = sp.csr_matrix(a.X)
        tot = np.asarray(x.sum(1)).ravel()
        tam = (a.obs.label == "TAM").to_numpy()
        g = np.asarray(x[:, list(a.var_names).index("GFAP")].todense()).ravel()
        expect = np.round(np.log1p(g * 1e4 / np.maximum(tot, 1e-9))[tam].mean(), 3)
        self.assertAlmostEqual(B["cluster_stats"]["mistic"]["mean"][1][j], float(expect), places=3)
        # read sums per cluster (pool.json); MisTIC returns every cell, so there are no separate sums before
        P = json.loads(self.s.reassign_pool.read_text())["bases"]["comseg"]
        ids = B["clusters"]["ids"]
        self.assertEqual(sorted(P), ["mistic", "none"])
        self.assertEqual(sorted(P["mistic"]), ["a"])
        self.assertSums(P["none"], sums_by_hand(b.unstack(fill_value=0), clu, ids, genes))
        after = table_of(self.s.reassign_run("comseg", "mistic") / "counts.h5ad")
        self.assertSums(P["mistic"]["a"], sums_by_hand(after, clu, ids, genes))
        self.assertEqual(P["mistic"]["a"]["g"][0][j], b.xs("GFAP", level="gene").reindex(["0", "3"]).sum() + len(mv))

    def test_pool_same_cells(self):
        """A method that returns only some of the cells (resolVI, SPLIT): the sums before are over those cells."""
        from segbench.reassign.evaluate import evaluate
        clu = self.base_clusters()
        base = baseline_counts(self.U).unstack(fill_value=0)
        kept = base.drop(index="0") * 0.5   # cell 0 (AC_like) not returned, the other cells' counts halved
        obs = self.cells.set_index(self.cells.cell_global.astype(str)).loc[kept.index, ["label", "family"]]
        D = self.s.reassign_run("comseg", "split")
        D.mkdir(parents=True)
        ad.AnnData(sp.csr_matrix(kept.to_numpy(np.float32)), obs=obs, var=pd.DataFrame(index=kept.columns)).write_h5ad(
            D / "counts.h5ad")
        evaluate(self.s)
        B = json.loads(self.s.reassign_eval.read_text())["bases"]["comseg"]
        P = json.loads(self.s.reassign_pool.read_text())["bases"]["comseg"]
        ids, genes = B["clusters"]["ids"], B["genes"]
        self.assertEqual(ids, ["0", "1", "2"])
        self.assertSums(P["none"], sums_by_hand(base, clu, ids, genes))
        self.assertSums(P["split"]["b"], sums_by_hand(base.drop(index="0"), clu, ids, genes))
        self.assertSums(P["split"]["a"], sums_by_hand(kept, clu, ids, genes))
        self.assertEqual(P["split"]["a"]["n"], [1, 2, 2])
        self.assertAlmostEqual(sum(P["split"]["a"]["t"]), sum(P["split"]["b"]["t"]) / 2, places=2)

    def test_family_stats(self):
        from segbench.reassign.evaluate import family_stats
        n = 25
        X = np.zeros((n, 3), np.float32)
        X[:, 0] = 6   # GFAP: own lineage of tumour
        X[:, 1] = 3   # C1QC: myeloid
        X[:, 2] = 1   # ACTB: no lineage
        a = ad.AnnData(sp.csr_matrix(X), obs=pd.DataFrame({"family": ["tumour"] * n}, index=[str(i) for i in range(n)]),
                       var=pd.DataFrame(index=["GFAP", "C1QC", "ACTB"]))
        f = family_stats(a)["tumour"]
        self.assertEqual(f["cells"], n)
        self.assertAlmostEqual(f["share"]["glial"], 60.0)
        self.assertAlmostEqual(f["share"]["myeloid"], 30.0)
        self.assertAlmostEqual(f["other"], 30.0)

    def test_mistic_collect(self):
        from segbench.reassign.mistic import collect
        mol = pd.Series(["P:1", "P:2", "P:3"], index=["tx_0", "tx_1", "tx_2"])
        ra = pd.DataFrame({"molecule_id": ["tx_2"], "from_cell_id": ["P:0"], "to_cell_id": ["P:5"]})
        rm = pd.DataFrame({"molecule_id": ["tx_0"]})
        res = collect(ra, rm, mol)
        self.assertEqual(list(res.read_key), ["P:3", "P:1"])
        self.assertEqual(list(res.cell_new), ["P:5", ""])


if __name__ == "__main__":
    unittest.main()
