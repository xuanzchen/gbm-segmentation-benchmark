"""One table of the reassignment evaluation over samples.

Reads ``<S>/reassign/eval.json`` of every sample of the study config that has one. Per sample x base x method x
family: cells, reads (relative to the base's own reads of that family = share of reads kept), other-type marker share
and its change vs the base ("none"). Writes ``summary/reassign_long.csv`` and ``summary/reassign.md`` (per base x
method x family: mean over samples of the other-type share, its mean change, the number of samples where it went
down, and the reads kept).
"""
import json

import numpy as np
import pandas as pd


def summarize(cfg):
    rows = []
    for name in sorted(cfg.sample_names):
        f = cfg.sample(name).reassign_eval
        if not f.exists():
            continue
        d = json.loads(f.read_text())
        for base, B in d["bases"].items():
            none = B["families"].get("none", {})
            for m, fams in B["families"].items():
                for fam, v in fams.items():
                    n0 = none.get(fam)
                    rows.append({"sample": d["sample"], "base": base, "method": m, "family": fam, "cells": v["cells"],
                                 "reads": v["reads"], "other": v["other"], "own_share": v["share"][v["own"]],
                                 "reads_kept": v["reads"] / n0["reads"] if n0 else np.nan,
                                 "other_change": v["other"] - n0["other"] if n0 else np.nan})
    t = pd.DataFrame(rows)
    out = cfg.summary_dir
    out.mkdir(parents=True, exist_ok=True)
    t.to_csv(out / "reassign_long.csv", index=False)
    lines = ["# Reassignment evaluation (other-type marker reads, % of the family's reads)", ""]
    for base in ["comseg", "r40"]:
        s = t[(t.base == base)]
        if not len(s):
            continue
        lines += [f"## base: {base}", "",
                  "| method | family | samples | mean other-type % | mean change | samples down | reads kept |",
                  "|---|---|---|---|---|---|---|"]
        for (m, fam), g in s.groupby(["method", "family"], sort=False):
            lines.append(f"| {m} | {fam} | {g['sample'].nunique()} | {g.other.mean():.2f} | {g.other_change.mean():+.2f} | "
                         f"{int((g.other_change < 0).sum())}/{len(g)} | {100 * g.reads_kept.mean():.1f}% |")
        lines.append("")
    (out / "reassign.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return t
