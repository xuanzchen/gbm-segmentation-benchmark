"""FOV lists of a sample.

``fovs_all.txt`` (every Position of the registration directory) and the ComSeg memory classes are written by the
shell driver on the login node (``slurm/segment_sample.sh``). ``cellpose_fovs`` writes ``fovs_cpm.txt``: the FOVs to
run Cellpose on, >= 100 reads and >= 1 3D Cellpose nucleus (the rule ComSeg uses); the others are written all
unassigned when the arm is put into the lab layout.
"""
import pyarrow.parquet as pq


def cellpose_fovs(sample):
    fovs = sample.read_fovs("all")
    keep, skip = [], []
    for p in fovs:
        rp, nup = sample.data(p) / "reads.parquet", sample.data(p) / "nuclei.parquet"
        # FOVs without reads have no reads.parquet: counted as 0 reads
        n_r = pq.read_metadata(rp).num_rows if rp.exists() else 0
        n_n = pq.read_metadata(nup).num_rows if nup.exists() else 0
        (keep if n_r >= 100 and n_n > 0 else skip).append((p, n_r, n_n))
    sample.fov_list("cpm").write_text("".join(p + "\n" for p, _, _ in keep))
    print(sample.name, f"{len(keep)} of {len(fovs)} FOVs kept; skipped:", [(p, r, n) for p, r, n in skip])
