"""Run one CellTypist model on a count matrix written by SingleCell Interactive.

Called only by R/annotate_backends.R in a separate process. Reads a folder with
counts.mtx (cells x genes, integer UMIs), genes.txt, cells.txt and job.json.
Writes predictions.csv, decision.csv, probability.csv and info.json.

The model file is loaded only when its SHA-256 matches the registry entry
passed in job.json. Pickled models can execute code, so arbitrary uploads are
never deserialized.
"""
import hashlib
import json
import os
import sys


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main(folder):
    with open(os.path.join(folder, "job.json"), encoding="utf-8") as f:
        job = json.load(f)
    model_path = job["model_path"]
    digest = sha256(model_path)
    if digest != job["sha256"]:
        raise SystemExit("Model checksum mismatch: expected %s, found %s. Not loading." % (job["sha256"], digest))

    import numpy as np
    import scipy.io
    import scipy.sparse as sp
    import anndata
    import scanpy as sc
    import celltypist
    from celltypist import models

    x = sp.csr_matrix(scipy.io.mmread(os.path.join(folder, "counts.mtx")))
    with open(os.path.join(folder, "genes.txt"), encoding="utf-8") as f:
        genes = [g.rstrip("\n") for g in f]
    with open(os.path.join(folder, "cells.txt"), encoding="utf-8") as f:
        cells = [c.rstrip("\n") for c in f]
    adata = anndata.AnnData(X=x.astype(np.float32))
    adata.obs_names = cells
    adata.var_names = genes
    # CellTypist requires log1p of counts scaled to 10,000 per cell over all measured genes.
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    model = models.Model.load(model_path)
    model_genes = list(model.features)
    matched = sorted(set(model_genes) & set(genes))
    over = None
    if job.get("majority_voting"):
        over = job.get("over_clustering")
        if over is not None:
            adata.obs["pl_over"] = [str(v) for v in over]
            over = "pl_over"
    pred = celltypist.annotate(adata, model=model, majority_voting=bool(job.get("majority_voting")),
                               over_clustering=over, min_prop=float(job.get("min_prop", 0)),
                               mode=job.get("mode", "best match"), p_thres=float(job.get("p_thres", 0.5)))
    pred.predicted_labels.to_csv(os.path.join(folder, "predictions.csv"))
    pred.decision_matrix.to_csv(os.path.join(folder, "decision.csv"))
    pred.probability_matrix.to_csv(os.path.join(folder, "probability.csv"))
    info = {
        "celltypist": celltypist.__version__,
        "scanpy": sc.__version__,
        "numpy": np.__version__,
        "anndata": anndata.__version__,
        "python": sys.version.split()[0],
        "model_sha256": digest,
        "model_genes": len(model_genes),
        "matched_genes": len(matched),
        "measured_genes": len(genes),
        "labels": list(map(str, model.cell_types)),
        "description": model.description,
    }
    with open(os.path.join(folder, "info.json"), "w", encoding="utf-8") as f:
        json.dump(info, f)
    with open(os.path.join(folder, "model_genes.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(model_genes))


if __name__ == "__main__":
    main(sys.argv[1])
