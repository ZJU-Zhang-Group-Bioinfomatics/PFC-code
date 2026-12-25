"""S07a -- Subclustering of the SST nuclei and their mapping to the Sst supertypes of the SEA-AD taxonomy.
Supplementary Methods S7 (Fig. 3F, 3G; Supplementary Fig. 11A, 11B).

Usage (from the repository root):
  python python/S07a_sst_subclusters.py output/S08a/data/cnmf_counts_sst.h5ad output/S08a/data/cells_meta_sst.csv.gz output/S07a
      [--harmony-script R/S07a_sst_harmony.R] [--rscript Rscript] [--seaad-h5 <sea_ad_mtg_precomputed.h5> --ensg2sym <ensg2sym.csv>]
  --seaad-h5, --ensg2sym  the SEA-AD reference of the supertype mapping (not part of this repository; without it the mapping step is skipped)
In : counts of the SST nuclei and their donor table (python/S08a_cnmf.py, step prep)
Out: <output_dir>/intermediate/, <output_dir>/tables/, <output_dir>/labels/sst_subcluster_labels.csv, <output_dir>/labels/primary_partition.txt
"""
from __future__ import annotations

import argparse
import gc
import json
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20261206
N_HVG = 3000
N_PC = 50
CLIP = 10.0
RES_SET = (0.2, 0.5)
PGS = {  # parameter combinations of Harmony dimensions, neighbours and UMAP minimum distance
    "pg1": {"dims": 50, "nn": 15, "min_dist": 0.1},
    "pg2": {"dims": 50, "nn": 30, "min_dist": 0.3},
    "pg3": {"dims": 30, "nn": 50, "min_dist": 0.5},
}
MIN_NUC, MIN_DONORS = 10, 12


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} | {msg}", flush=True)


parser = argparse.ArgumentParser(description="SST subclustering and reference mapping")
parser.add_argument("counts", help="counts of the SST nuclei (h5ad)")
parser.add_argument("meta", help="one row per nucleus: cell_id, donor_label, group")
parser.add_argument("out", help="output directory")
parser.add_argument("--harmony-script", default="R/S07a_sst_harmony.R")
parser.add_argument("--rscript", default="Rscript")
parser.add_argument("--seaad-h5", default=None)
parser.add_argument("--ensg2sym", default=None)
args = parser.parse_args()

COUNTS = Path(args.counts)
OUT = Path(args.out)
MID = OUT / "intermediate"
TAB = OUT / "tables"
for d in (MID, TAB, OUT / "labels"):
    d.mkdir(parents=True, exist_ok=True)

# ==== 1) load counts + meta ====================================================
import anndata as ad  # noqa: E402
import scanpy as sc  # noqa: E402
import scipy.sparse as sp  # noqa: E402

t = time.time()
log("loading counts h5ad ...")
A = ad.read_h5ad(COUNTS)
meta = pd.read_csv(args.meta)
assert list(A.obs_names) == list(meta.cell_id), "the donor table and the count matrix must list the nuclei in the same order"
log(f"loaded in {time.time()-t:.1f}s: {A.n_obs} nuclei x {A.n_vars} genes")

# ==== 2) CP10K -> log1p ========================================================
t = time.time()
X = sp.csr_matrix(A.X, dtype=np.float64)
tot = np.asarray(X.sum(axis=1)).ravel()
assert (tot > 0).all()
Xn = X.multiply((1e4 / tot)[:, None]).tocsr()
Xn.data = np.log1p(Xn.data)
A.layers["logcpm"] = Xn
del X
gc.collect()
log(f"logcpm done {time.time()-t:.1f}s")

# ==== 3) HVG3000 (seurat flavor, on logcpm) ===================================
t = time.time()
hvg_mask = np.asarray(sc.pp.highly_variable_genes(
    A, layer="logcpm", n_top_genes=N_HVG, flavor="seurat", inplace=False)["highly_variable"])
hvg_genes = np.asarray(A.var_names)[hvg_mask]
assert len(hvg_genes) == N_HVG
(MID / "hvg_genes.txt").write_text("\n".join(hvg_genes) + "\n", encoding="utf-8")
log(f"HVG3000 done in {time.time()-t:.1f}s")

# ==== 4) z-score clip on HVG logcounts ========================================
t = time.time()
Xs = sp.csr_matrix(A[:, hvg_genes].layers["logcpm"], dtype=np.float64).toarray()
mu = Xs.mean(axis=0)
sd = Xs.std(axis=0, ddof=0)
sd[sd == 0] = 1.0
Xs = np.clip((Xs - mu) / sd, -CLIP, CLIP)
log(f"z-score done shape={Xs.shape} in {time.time()-t:.1f}s")
gc.collect()

# ==== 5) PCA50 sklearn full ====================================================
from sklearn.decomposition import PCA  # noqa: E402

t = time.time()
pca = PCA(n_components=N_PC, svd_solver="full", random_state=SEED)
PC = pca.fit_transform(Xs)
log(f"PCA done shape={PC.shape} explained variance ratio sum={pca.explained_variance_ratio_.sum():.6f} "
    f"in {time.time()-t:.1f}s")
del Xs
gc.collect()

# ==== 6) R harmony =============================================================
pcs_df = pd.DataFrame(PC, columns=[f"PC{i+1}" for i in range(N_PC)])
pcs_df.insert(0, "cell_id", np.asarray(A.obs_names))
pcs_df.insert(1, "donor_label", meta.donor_label.to_numpy())
pcs_df.to_csv(MID / "pcs_for_harmony.csv.gz", index=False)
log("PCs exported to R")

t = time.time()
r = subprocess.run([args.rscript, "--vanilla", args.harmony_script,
                    str(MID / "pcs_for_harmony.csv.gz"), str(MID / "harmony_embedding.csv.gz")],
                   capture_output=True, text=True)
if r.returncode != 0:
    raise SystemExit(f"Harmony failed:\n{r.stdout}\n{r.stderr}")
log(f"harmony done in {time.time()-t:.1f}s")
H1 = pd.read_csv(MID / "harmony_embedding.csv.gz")
assert list(H1.cell_id) == list(A.obs_names), "Harmony must return the nuclei in the same order"
HC = [c for c in H1.columns if c.startswith("HARM")]
assert len(HC) == N_PC
HARM = H1[HC].to_numpy()
del H1
gc.collect()

# ==== 7) neighbors + UMAP + Leiden per parameter combination ===================
Emb = pd.DataFrame({"cell_id": np.asarray(A.obs_names),
                    "donor_label": meta.donor_label.to_numpy(),
                    "group": meta.group.to_numpy()})
assert Emb.cell_id.notna().all() and len(Emb) == A.n_obs
cand = {}
for pg, cfg in PGS.items():
    t = time.time()
    G = ad.AnnData(HARM[:, :cfg["dims"]].astype(np.float32),
                   obs=Emb.set_index("cell_id"))
    sc.pp.neighbors(G, n_neighbors=cfg["nn"], use_rep="X", random_state=SEED)
    sc.tl.umap(G, min_dist=cfg["min_dist"], random_state=SEED)
    um = np.asarray(G.obsm["X_umap"])
    Emb[f"x_{pg}"] = um[:, 0]
    Emb[f"y_{pg}"] = um[:, 1]
    for res in RES_SET:
        key = f"{pg}_r{str(res).replace('.', '')}"
        sc.tl.leiden(G, resolution=res, key_added=key, random_state=SEED,
                     flavor="leidenalg", directed=False, use_weights=True,
                     n_iterations=-1)
        lab = np.asarray(G.obs[key]).astype(int)
        sizes = pd.Series(lab).value_counts()
        order = sizes.index.tolist()
        remap = {o: i + 1 for i, o in enumerate(order)}
        lab_named = np.array([f"c{remap[v]}" for v in lab], dtype=object)
        Emb[key] = lab_named
        t_c = pd.crosstab(pd.Series(lab_named), Emb.donor_label)
        ge10 = (t_c >= MIN_NUC).sum(axis=1)
        cand[key] = {"pg": pg, "res": res, "n_clusters": int(len(order)),
                     "sizes": {k: int(v) for k, v in sizes.items()},
                     "donor_replicated": bool((ge10 >= MIN_DONORS).all()),
                     "n_clusters_donor_replicated": int((ge10 >= MIN_DONORS).sum()),
                     "donors_ge10_per_cluster": {str(k): int(v) for k, v in ge10.items()},
                     "min_cluster_size": int(sizes.min())}
        print(f"[{key}] k={cand[key]['n_clusters']} sizes={cand[key]['sizes']} "
              f"donor_replicated={cand[key]['donor_replicated']}", flush=True)
    log(f"embedding {pg} done in {time.time()-t:.1f}s")
    del G
    gc.collect()
(TAB / "partition_candidates.json").write_text(json.dumps(cand, indent=1), encoding="utf-8")

# ==== 8) primary partition =====================================================
# every cluster donor-replicated and at least three clusters; otherwise the fallback
satisfying = [k for k, v in cand.items() if v["donor_replicated"] and v["n_clusters"] >= 3]
rule = "every cluster donor-replicated"
if not satisfying:
    satisfying = [k for k, v in cand.items()
                  if v["n_clusters"] >= 3 and v["min_cluster_size"] >= 25]
    rule = "fallback: at least three clusters of at least 25 nuclei"
    assert satisfying, "no candidate partition satisfies even the fallback rule"
pref = {"pg1": 0, "pg2": 1, "pg3": 2}
satisfying.sort(key=lambda k: (pref[cand[k]["pg"]], cand[k]["res"]))
PRIMARY = satisfying[0]
log(f"PRIMARY = {PRIMARY} (rule {rule})")

pri = Emb[PRIMARY].to_numpy()

# ==== 9) markers (Wilcoxon on logcpm, primary partition) ======================
M = ad.AnnData(A.layers["logcpm"].astype(np.float32),
               obs=pd.DataFrame({PRIMARY: pri}, index=Emb.cell_id),
               var=pd.DataFrame(index=pd.Index(np.asarray(A.var_names), name="gene")))
t = time.time()
sc.tl.rank_genes_groups(M, PRIMARY, method="wilcoxon", key_added="rgg")
log(f"rank_genes_groups done in {time.time()-t:.1f}s")
rows = []
for g in M.obs[PRIMARY].astype(str).unique():
    df = sc.get.rank_genes_groups_df(M, group=g, key="rgg")
    df.insert(0, "cluster", str(g))
    rows.append(df.head(200))
markers = pd.concat(rows, ignore_index=True)
markers.to_csv(TAB / "subcluster_markers.csv", index=False)
top5 = (markers.sort_values(["cluster", "scores"], ascending=[True, False])
        .groupby("cluster").head(5))[["cluster", "names", "scores", "pvals_adj",
                                      "logfoldchanges"]]
top5.to_csv(TAB / "subcluster_markers_top5.csv", index=False)
print(top5.to_string(index=False), flush=True)
del M, A
gc.collect()

# ==== 10) labels csv ===========================================================
labels = Emb.copy()
labels.to_csv(OUT / "labels" / "sst_subcluster_labels.csv", index=False)
(OUT / "labels" / "primary_partition.txt").write_text(PRIMARY + "\n", encoding="utf-8")
log("subcluster labels written")

# ==== 11) mapping of every nucleus to the 18 Sst supertypes of SEA-AD ==========
# Pearson correlation between the log1p expression of the nucleus and the log1p supertype mean profile,
# across the genes shared by the nucleus count matrix and the reference (first occurrence of a symbol);
# the supertype with the highest correlation is assigned
if args.seaad_h5 is not None and args.ensg2sym is not None:
    import h5py  # noqa: E402

    ensg2sym = dict(pd.read_csv(args.ensg2sym)[["ensg", "symbol"]].itertuples(index=False, name=None))
    SST_SUPT = [f"CS20230505_SUPT_{i:04d}" for i in range(35, 53)]  # 18 Sst supertypes
    with h5py.File(args.seaad_h5, "r") as f:
        c2r = json.loads(f["cluster_to_row"][()].decode())
        col_names = json.loads(f["col_names"][()].decode())
        n_cells = f["n_cells"][:]
        sums = {}
        for acc in SST_SUPT:
            rr = c2r[acc]
            sums[acc] = (f["sum"][rr, :], int(n_cells[rr]))
        ref_en = np.array(col_names)
    log(f"reference genes = {len(ref_en)}; SST rows loaded")

    # reference mean profiles -> symbol space
    ref_rows, ref_labels = [], []
    for acc in SST_SUPT:
        s, n = sums[acc]
        ref_rows.append(np.asarray(s, dtype=np.float64) / n)
        ref_labels.append(acc)
    syms = np.array([ensg2sym.get(e, e) for e in ref_en])
    log("reference mean profiles built")

    # query: log1p raw counts on the shared panel
    A = ad.read_h5ad(COUNTS)
    our = np.asarray(A.var_names)
    sym2idx = {}
    for i, s in enumerate(syms):
        sym2idx.setdefault(s, i)
    panel = [s for s in our if s in sym2idx]  # our gene order (symbol-unique subset of panel)
    log(f"panel genes = {len(panel)} (of {len(our)} ours; symbol-unique subset of the reference)")
    Xq = sp.csr_matrix(A[:, panel].X, dtype=np.float64)
    Xq.data = np.log1p(Xq.data)
    Q = np.asarray(Xq.todense(), dtype=np.float32)
    del Xq
    gc.collect()

    # reference matrix on the same panel order
    idx_panel = np.array([sym2idx[s] for s in panel])
    R = np.vstack([mean_vec[idx_panel] for mean_vec in ref_rows]).astype(np.float32)
    R = np.log1p(R)

    def zrows(Mx):
        mu = Mx.mean(axis=1, keepdims=True)
        sd = Mx.std(axis=1, ddof=1, keepdims=True)
        sd[sd == 0] = 1.0
        return (Mx - mu) / sd

    t = time.time()
    Zq = zrows(Q)
    Zr = zrows(R)
    C = (Zq @ Zr.T) / Q.shape[1]  # Pearson correlation per (nucleus, supertype)
    log(f"correlation matrix done in {time.time()-t:.1f}s")
    del Zq, Zr, Q
    gc.collect()

    arg = np.argsort(-C, axis=1)
    best_label = np.array([ref_labels[a[0]] for a in arg], dtype=object)
    second_label = np.array([ref_labels[a[1]] for a in arg], dtype=object)
    best_r = C[np.arange(len(C)), arg[:, 0]]
    second_r = C[np.arange(len(C)), arg[:, 1]]
    gap = best_r - second_r

    per = pd.DataFrame({
        "cell_id": np.asarray(A.obs_names),
        "mapped_supertype": best_label,
        "second_supertype": second_label,
        "pearson_r": np.round(best_r, 4),
        "pearson_r_second": np.round(second_r, 4),
        "pearson_gap": np.round(gap, 4)})
    per = per.merge(labels[["cell_id", PRIMARY, "donor_label", "group"]], on="cell_id")
    per.to_csv(TAB / "seaad_mapping_per_nucleus.csv", index=False)

    # per-subcluster summary
    stat_rows = []
    for cl in sorted(per[PRIMARY].unique(), key=lambda s: int(s[1:])):
        sub = per[per[PRIMARY] == cl]
        vc = sub.mapped_supertype.value_counts()
        stat_rows.append({
            "subcluster": cl, "n": len(sub),
            "top_supertype": vc.index[0], "top_share": round(float(vc.iloc[0]) / len(sub), 4),
            "top3_supertypes": ";".join(vc.index[:3]),
            "top3_share": round(float(vc.iloc[:3].sum()) / len(sub), 4),
            "mean_pearson_r": round(float(sub.pearson_r.mean()), 4),
            "n_supertypes_used": int(vc.size),
            "donor_mean_top_share": round(float(
                sub.groupby("donor_label").mapped_supertype.apply(
                    lambda s: (s == vc.index[0]).mean()).mean()), 4)})
    stats = pd.DataFrame(stat_rows)
    xt = pd.crosstab(per[PRIMARY], per.mapped_supertype)
    xt.to_csv(TAB / "seaad_mapping_confusion.csv")
    stats.to_csv(TAB / "seaad_mapping_by_subcluster.csv", index=False)
    print(stats.to_string(index=False), flush=True)
else:
    log("reference mapping skipped: --seaad-h5 and --ensg2sym not given")

log("done")
