"""S08a -- Consensus non-negative matrix factorization (cNMF) of the SST nuclei.
Supplementary Methods S8 (Fig. 3I; Supplementary Fig. 10).
Steps: prep (SST nuclei, 3,000 highly variable genes), factorize (K = 2..20, 50 replicates per K, seed 20261206), combine,
stats (silhouette and prediction error per K), k3 (programme tables of K = 3).

Usage (from the repository root):
  python python/S08a_cnmf.py prep --h5ad output/S03/annotated_matrix.h5ad [--out output/S08a] [--n-hvg 3000]
  python python/S08a_cnmf.py factorize combine stats k3 [--out output/S08a] [--k-min 2 --k-max 20 --n-iter 50 --seed 20261206 --total-workers 8 --density-threshold 0.5]
In : the annotated count matrix (R/S03_export_annotated_matrix.R)
Out: <out>/data/ (cnmf_counts_sst.h5ad, cells_meta_sst.csv.gz, hvg_genes.txt, program_usages_k3.csv.gz, program_genescores_k3.csv.gz),
     <out>/run/, <out>/tables/k_selection_stats.csv
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

SELF = Path(__file__).resolve()

N_SST_EXPECT = 3949      # SST nuclei of this cohort
DONOR_EXPECT = 17

K_MIN, K_MAX, N_ITER = 2, 20, 50
SEED = 20261206
WORKERS = 8
DENSITY_DEFAULT = 0.5
NAME_DEFAULT = "cnmf_sst"


def log(msg: str) -> None:
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} | {msg}", flush=True)


def stop(cond: bool, msg: str) -> None:
    if cond:
        print("STOP: " + msg, flush=True)
        sys.exit(2)


# ==== prep: SST subset export and gene selection ==================================================
def dec(a) -> np.ndarray:
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a], dtype=object)


def read_cat(h, col):
    g = h["obs"][col]
    cats = dec(g["categories"][...])
    codes = g["codes"][...]
    return np.array([cats[c] for c in codes], dtype=object)


def run_prep(a) -> int:
    data_dir = Path(a.out) / "data"
    tables_dir = Path(a.out) / "tables"
    data_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log(f"prep: h5ad={Path(a.h5ad).name} n_hvg={a.n_hvg}")

    # ---- read obs / var of the annotated matrix -------------------------------
    with h5py.File(a.h5ad, "r") as f:
        for col in ("donor_label", "class", "subclass", "group"):
            stop(col not in f["obs"],
                 f"obs column '{col}' missing")
        oi = f["obs"].attrs["_index"]
        obs_names = dec(f["obs"][oi][...])
        vi = f["var"].attrs["_index"]
        var_names = dec(f["var"][vi][...])
        donor_label = read_cat(f, "donor_label")
        klass = read_cat(f, "class")
        subclass = read_cat(f, "subclass")
        group = read_cat(f, "group")
        X = f["X"]
        stop(X.attrs.get("encoding-type") != "csr_matrix", "source X is not csr_matrix")
        n_obs, n_var = (int(v) for v in X.attrs["shape"])
        indptr = X["indptr"][...]
    stop(len(obs_names) != n_obs, "obs index length differs from X rows")
    stop(len(var_names) != n_var, "var index length differs from X cols")
    stop(len(set(obs_names)) != n_obs, "obs names are not unique")

    # ---- checks on the object and the SST subset -----------------------------
    sst_mask = subclass == "SST"
    n_sst = int(sst_mask.sum())
    stop(n_sst != N_SST_EXPECT, f"SST nuclei {n_sst} != {N_SST_EXPECT}")
    stop(set(np.unique(group)) - {"PD", "NPH"},
         f"unexpected group labels: {sorted(set(np.unique(group)))}")
    stop(len(set(donor_label)) != DONOR_EXPECT,
         f"donors {len(set(donor_label))} != {DONOR_EXPECT}")
    rows = np.flatnonzero(sst_mask)
    log(f"SST subset: {n_sst} nuclei; donors {len(set(donor_label))}; "
        f"classes {sorted(set(klass[rows]))}")

    # ---- cell keys: "<donor label>|<barcode>" (the cell ids are <donor label>_<barcode>) ----
    cell_keys = np.array(
        [f"{donor_label[r]}|{obs_names[r].split('_', 1)[1]}"
         if "_" in obs_names[r] else f"{donor_label[r]}|{obs_names[r]}"
         for r in rows], dtype=object)
    stop(len(set(cell_keys)) != len(rows), "cell keys are not unique")

    # ---- gather rows as whole-row contiguous slices --------------------------
    lens = indptr[rows + 1] - indptr[rows]
    brk = np.flatnonzero(np.diff(rows) != 1)
    starts = np.concatenate([[0], brk + 1])
    ends = np.concatenate([brk, [len(rows) - 1]])
    d_parts, i_parts = [], []
    with h5py.File(a.h5ad, "r") as f:
        Xd = f["X"]["data"]
        Xi = f["X"]["indices"]
        for s, e in zip(starts, ends):
            lo, hi = int(indptr[rows[s]]), int(indptr[rows[e] + 1])
            d_parts.append(Xd[lo:hi])
            i_parts.append(Xi[lo:hi])
    data = np.concatenate(d_parts)
    indices = np.concatenate(i_parts)
    del d_parts, i_parts
    stop(len(data) != int(lens.sum()), "gathered entries differ from subset entry count")
    ptr = np.zeros(len(rows) + 1, dtype=np.int64)
    np.cumsum(lens, out=ptr[1:])
    M = sp.csr_matrix((data, indices, ptr), shape=(len(rows), n_var))
    M.sort_indices()

    # ---- values ---------------------------------------------------------------
    stop(float(M.data.min()) < 0, "negative values in the counts matrix")
    rs = np.asarray(M.sum(axis=1)).ravel()
    stop(int((rs == 0).sum()) > 0, f"{int((rs == 0).sum())} nuclei with zero total counts")
    nz = M.data[M.data > 0]
    max_dev = float(np.abs(nz - np.round(nz)).max())
    frac_nonint = float(np.mean(np.abs(nz - np.round(nz)) > 1e-8))
    log(f"matrix {M.shape}, nnz {M.nnz}, {len(starts)} whole-row slices; "
        f"row sums {rs.min():.1f}-{rs.max():.1f} (median {np.median(rs):.1f}); "
        f"integrality max_dev={max_dev:.3g}, frac_noninteger={frac_nonint:.4f} "
        f"(CellBender-corrected counts; not rounded)")

    # ---- donor and group of the SST nuclei ------------------------------------
    donor_label = donor_label[rows]
    group = group[rows]
    per_donor = pd.Series(donor_label).value_counts()
    log(f"nuclei per donor: min {int(per_donor.min())}, max {int(per_donor.max())}")

    # ---- genes: CP10K -> log1p -> per-gene variance -> top N -------------------
    t1 = time.time()
    log(f"computing CP10K -> log1p per-gene variance ({n_var} genes) ...")
    scale = np.asarray(1e4 / rs).reshape(-1)
    Xn = M.multiply(scale[:, None]).tocsr()
    Xn.data = np.log1p(Xn.data)
    n = len(rows)
    s1 = np.asarray(Xn.sum(axis=0)).reshape(-1)
    s2 = np.asarray(Xn.multiply(Xn).sum(axis=0)).reshape(-1)
    var = np.maximum((s2 - s1 * s1 / n) / (n - 1), 0.0)
    del Xn
    log(f"variance computed in {time.time() - t1:.1f} s")
    order_g = np.lexsort((var_names, -var))
    top = np.sort(order_g[: a.n_hvg])
    hvg_genes = var_names[top]
    panel_tot = np.asarray(M[:, top].sum(axis=1)).reshape(-1)
    stop(int((panel_tot == 0).sum()) > 0,
         f"{int((panel_tot == 0).sum())} nuclei with zero counts on the top-{a.n_hvg} gene panel")

    # ---- write h5ad and the donor table ---------------------------------------
    import anndata as ad
    obs = pd.DataFrame({"donor_label": donor_label, "group": group}, index=pd.Index(cell_keys, name="cell_id"))
    adata = ad.AnnData(X=M.astype(np.float32), obs=obs,
                       var=pd.DataFrame(index=pd.Index(var_names, name="gene")))
    adata.write_h5ad(data_dir / "cnmf_counts_sst.h5ad", compression="gzip")
    del adata, M
    log(f"h5ad written: {data_dir / 'cnmf_counts_sst.h5ad'}")

    obs.to_csv(data_dir / "cells_meta_sst.csv.gz", index=True, compression="gzip")
    (data_dir / "hvg_genes.txt").write_text("\n".join(hvg_genes) + "\n", encoding="utf-8")
    pd.DataFrame({"rank": np.arange(1, len(order_g) + 1),
                  "gene": var_names[order_g],
                  "log1p_variance": var[order_g]}).to_csv(
        tables_dir / "hvg_top_by_log1pvar.csv", index=False)

    log(f"prep done in {time.time() - t0:.1f} s")
    return 0


# ==== k3: the programme tables of the chosen K =====================================================
def run_k3(a) -> int:
    """The consensus spectra and usages of the K = 3 factorization, transposed, with the nuclei in the order of the count matrix."""
    data_dir = Path(a.out) / "data"
    work = Path(a.work_dir) / a.name
    tag = "dt_" + str(a.density_threshold).replace(".", "_")
    k = a.k_export
    usages = pd.read_csv(work / f"{a.name}.usages.k_{k}.{tag}.consensus.txt", sep="\t", index_col=0)
    scores = pd.read_csv(work / f"{a.name}.gene_spectra_score.k_{k}.{tag}.txt", sep="\t", index_col=0)
    stop(usages.shape[1] != k or scores.shape[0] != k, f"the K = {k} files do not hold {k} programmes")
    columns = [f"program_{i}" for i in range(1, k + 1)]
    usages.columns = columns
    usages.index.name = "cell_id"
    genes = scores.T
    genes.columns = columns
    genes.index.name = "gene"
    cells_file = data_dir / "cells_meta_sst.csv.gz"
    if cells_file.exists():
        cells = pd.read_csv(cells_file)["cell_id"]
        stop(len(cells) != len(usages) or set(cells) != set(usages.index),
             "the nuclei of the usage table are not those of the count matrix")
        usages = usages.loc[cells]
    genes.to_csv(data_dir / f"program_genescores_k{k}.csv.gz", compression="gzip")
    usages.to_csv(data_dir / f"program_usages_k{k}.csv.gz", compression="gzip")
    log(f"k3: programme tables written to {data_dir}: program_genescores_k{k}.csv.gz {genes.shape}, "
        f"program_usages_k{k}.csv.gz {usages.shape}")
    return 0


# ==== factorize / combine / stats =================================================================
def build_obj(args):
    from cnmf import cNMF
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)
    (work / args.name / "cnmf_tmp").mkdir(parents=True, exist_ok=True)
    return cNMF(output_dir=str(work), name=args.name)


def replicate_table(obj):
    """(number of replicates of the grid, table of the incomplete replicates, incomplete count per K)."""
    from cnmf import load_df_from_npz
    led = load_df_from_npz(obj.paths["nmf_replicate_parameters"])
    inc = led[led["completed"] == False]  # noqa: E712  (the cNMF replicate table uses bool dtype)
    per_k = {int(k): int(v) for k, v in inc.groupby("n_components").size().items()}
    return len(led), inc, per_k


def prepared_ok(obj) -> bool:
    from pathlib import Path as _P
    need = ["normalized_counts", "tpm", "nmf_replicate_parameters",
            "nmf_run_parameters", "nmf_genes_list"]
    ok = all(_P(obj.paths[p]).exists() for p in need)
    return ok


def run_prepare(args) -> None:
    """cnmf prepare; the TPM matrix is a copy of the counts normalised to 1e6 per nucleus, passed via tpm_fn."""
    import anndata as ad
    import scanpy as sc

    obj = build_obj(args)
    t0 = time.time()
    counts_fn = Path(args.counts_h5ad)
    stop(not counts_fn.exists(),
         f"counts h5ad not found: {counts_fn} (run the prep stage first)")
    ks = list(range(args.k_min, args.k_max + 1))
    log(f"prepare: counts={counts_fn.name}, genes_file={Path(args.hvg_file).name}, "
        f"K={ks[0]}..{ks[-1]}, n_iter={args.n_iter}, seed={args.seed}, "
        f"beta_loss=frobenius, init=random, max_NMF_iter=1000")
    tp = Path(obj.paths["tpm"])
    log(f"precomputing tpm h5ad -> {tp.name} ...")
    a = ad.read_h5ad(counts_fn)
    sc.pp.normalize_total(a, target_sum=1e6)
    a.write_h5ad(tp)
    del a
    tpm_fn = str(tp)
    log(f"tpm precomputed in {time.time() - t0:.1f} s")
    obj.prepare(
        counts_fn=str(counts_fn),
        components=ks,
        n_iter=args.n_iter,
        tpm_fn=tpm_fn,
        seed=args.seed,
        beta_loss="frobenius",
        num_highvar_genes=None,          # genes preselected by log1p variance, passed with genes_file
        genes_file=str(Path(args.hvg_file)),
        alpha_usage=0.0,
        alpha_spectra=0.0,
        init="random",
        max_NMF_iter=1000,
    )
    log(f"prepare done in {time.time() - t0:.1f} s")


def run_factorize(args) -> None:
    obj = build_obj(args)
    if not prepared_ok(obj):
        log("prepare artifacts missing -> running cnmf prepare now")
        run_prepare(args)
        obj = build_obj(args)
    else:
        stop(_grid_mismatch(obj, args),
             "existing prepare grid differs from the requested K/n_iter/seed; "
             "refusing to mix grids (inspect work dir manually)")
    if args.total_workers > 1:
        run_factorize_parallel(args)
    else:
        run_factorize_single(args)


def _grid_mismatch(obj, args) -> bool:
    """Checks the existing prepare grid (list of K) and the replicate count against the request."""
    from cnmf import load_df_from_npz
    led = load_df_from_npz(obj.paths["nmf_replicate_parameters"])
    ks_got = sorted(int(v) for v in led["n_components"].unique())
    ks_want = list(range(args.k_min, args.k_max + 1))
    if ks_got != ks_want:
        log(f"grid K mismatch: table {ks_got} vs requested {ks_want}")
        return True
    return False


def run_factorize_single(args) -> None:
    obj = build_obj(args)
    t0 = time.time()
    obj.update_nmf_iter_params()   # rebuild the completed replicate table from existing iteration files (resume)
    n_total, inc, per_k = replicate_table(obj)
    log(f"factorize: single process, K={args.k_min}..{args.k_max}, "
        f"n_iter={args.n_iter} (requested), skip_completed_runs=True; "
        f"incomplete replicates {len(inc)}/{n_total} per K: {per_k}")
    if len(inc) == 0:
        log("factorize: nothing to do (all replicates complete); not touching files")
        return
    obj.factorize(worker_i=0, total_workers=1, skip_completed_runs=True)
    log(f"factorize done in {(time.time() - t0) / 60:.1f} min")


def run_factorize_worker(args) -> None:
    obj = build_obj(args)
    log(f"worker {args.worker_i}/{args.total_workers} start")
    obj.factorize(worker_i=args.worker_i, total_workers=args.total_workers,
                  skip_completed_runs=True)
    log(f"worker {args.worker_i}/{args.total_workers} done")


def run_factorize_parallel(args) -> None:
    """Spawn N worker processes (one log file per worker); the parent polls and waits; completed replicates are skipped."""
    obj = build_obj(args)
    obj.update_nmf_iter_params()
    n_total, inc, per_k = replicate_table(obj)
    log(f"resume: incomplete replicates {len(inc)}/{n_total}, per K: {per_k}")
    if len(inc) == 0:
        log("resume: nothing to factorize (all replicates complete); skipping worker spawn")
        return
    logs_dir = Path(args.work_dir).parent / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)
    procs = []
    for i in range(args.total_workers):
        log_path = logs_dir / f"{args.log_prefix}_w{i}.log"
        cmd = [sys.executable, str(SELF),
               "--_worker", "--k-min", str(args.k_min), "--k-max", str(args.k_max),
               "--n-iter", str(args.n_iter), "--seed", str(args.seed),
               "--work-dir", args.work_dir, "--name", args.name,
               "--worker-i", str(i), "--total-workers", str(args.total_workers)]
        f = open(log_path, "a", encoding="utf-8")
        procs.append((i, subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT), f))
        log(f"spawned worker {i} -> {log_path.name}")
    t0 = time.time()
    failed = []
    while any(p.poll() is None for _, p, _ in procs):
        time.sleep(30)
        done = sum(1 for _, p, _ in procs if p.poll() is not None)
        log(f"polling: {done}/{len(procs)} workers finished, elapsed {(time.time() - t0) / 60:.1f} min")
    for i, p, f in procs:
        f.close()
        if p.returncode != 0:
            failed.append(i)
    if failed:
        log(f"STOP: workers failed: {failed}; see logs/{args.log_prefix}_w<i>.log")
        sys.exit(1)
    # after the replicate table is refreshed there must be no gaps left
    obj = build_obj(args)
    obj.update_nmf_iter_params()
    n_total, inc, per_k = replicate_table(obj)
    if len(inc) > 0:
        log(f"STOP: after workers finished, {len(inc)} replicate(s) still incomplete per K: {per_k}")
        sys.exit(1)
    log(f"all {len(procs)} workers finished in {(time.time() - t0) / 60:.1f} min; "
        f"replicate table complete ({n_total}/{n_total})")


def run_combine(args) -> None:
    obj = build_obj(args)
    t0 = time.time()
    log("combine: merging per-iteration spectra/usages per K ...")
    obj.combine(skip_missing_files=False)
    log(f"combine done in {(time.time() - t0) / 60:.1f} min")


def run_stats(args) -> None:
    """Per-K silhouette and prediction error; every replicate must be complete."""
    import anndata as sc_ad
    import pandas as pd
    obj = build_obj(args)
    obj.update_nmf_iter_params()          # the replicate table can lag the file system; refresh first
    n_total, inc, per_k = replicate_table(obj)
    if len(inc) > 0:
        log(f"STOP: {len(inc)} replicate(s) still incomplete per K: {per_k}; "
            f"run factorize (resume) first, never compute stats on a partial grid")
        sys.exit(1)
    from cnmf import load_df_from_npz
    led = load_df_from_npz(obj.paths["nmf_replicate_parameters"])
    counts_by_k = led.groupby("n_components").size()
    n_iter_effective = int(counts_by_k.min())
    if counts_by_k.nunique() != 1:
        log(f"WARN: replicates per K uneven: {counts_by_k.to_dict()}")
    log(f"grid complete: {n_total} replicates, {counts_by_k.to_dict()}; "
        f"n_iter effective={n_iter_effective} (requested={args.n_iter})")

    norm_counts = sc_ad.read_h5ad(obj.paths["normalized_counts"])
    ks = list(range(args.k_min, args.k_max + 1))
    rows = []
    for k in ks:
        t0 = time.time()
        stats = obj.consensus(
            k,
            density_threshold=args.density_threshold,
            local_neighborhood_size=0.30,
            show_clustering=False,
            close_clustergram_fig=True,
            build_ref=False,
            skip_density_and_return_after_stats=True,
            norm_counts=norm_counts,
        )
        rows.append({
            "k": int(stats.loc["k", "stats"]),
            "local_density_threshold": float(stats.loc["local_density_threshold", "stats"]),
            "silhouette": float(stats.loc["silhouette", "stats"]),
            "prediction_error": float(stats.loc["prediction_error", "stats"]),
            "n_iter": n_iter_effective,
            "n_iter_requested": args.n_iter,
            "seed": args.seed,
            "elapsed_s": round(time.time() - t0, 1),
        })
        log(f"k={k}: silhouette={rows[-1]['silhouette']:.4f} "
            f"prediction_error={rows[-1]['prediction_error']:.4g} "
            f"({rows[-1]['elapsed_s']} s)")
    df = pd.DataFrame(rows)
    stats_work = Path(args.work_dir) / args.name / f"{args.name}.k_stats_all.csv"
    df.to_csv(stats_work, index=False)
    tables_dir = Path(args.tables)
    tables_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(tables_dir / "k_selection_stats.csv", index=False)
    log(f"K-selection stats written: {stats_work.name}, k_selection_stats.csv")


def main() -> int:
    ap = argparse.ArgumentParser(description="cNMF of the SST nuclei")
    ap.add_argument("steps", nargs="*", choices=["prep", "factorize", "combine", "stats", "k3"],
                    help="one or more of: prep factorize combine stats k3")
    ap.add_argument("--k-export", type=int, default=3, help="(k3) K whose programme tables are written")
    ap.add_argument("--h5ad", type=str, default=None,
                    help="(prep) count matrix after quality control and annotation")
    ap.add_argument("--out", type=str, default="output/S08a", help="root of the step")
    ap.add_argument("--n-hvg", type=int, default=3000)
    ap.add_argument("--k-min", type=int, default=K_MIN)
    ap.add_argument("--k-max", type=int, default=K_MAX)
    ap.add_argument("--n-iter", type=int, default=N_ITER)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--total-workers", type=int, default=WORKERS)
    ap.add_argument("--worker-i", type=int, default=0)
    ap.add_argument("--_worker", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--density-threshold", type=float, default=DENSITY_DEFAULT)
    ap.add_argument("--counts-h5ad", type=str, default=None)
    ap.add_argument("--hvg-file", type=str, default=None)
    ap.add_argument("--work-dir", type=str, default=None)
    ap.add_argument("--tables", type=str, default=None)
    ap.add_argument("--name", type=str, default=NAME_DEFAULT)
    ap.add_argument("--log-prefix", type=str, default="cnmf_sst")
    args = ap.parse_args()

    out = Path(args.out)
    args.counts_h5ad = args.counts_h5ad or str(out / "data" / "cnmf_counts_sst.h5ad")
    args.hvg_file = args.hvg_file or str(out / "data" / "hvg_genes.txt")
    args.work_dir = args.work_dir or str(out / "run")
    args.tables = args.tables or str(out / "tables")

    t_start = time.time()
    log(f"steps={args.steps} K={args.k_min}..{args.k_max} "
        f"n_iter={args.n_iter} seed={args.seed} workers={args.total_workers}")

    if args._worker:
        run_factorize_worker(args)
        return 0

    stop(len(args.steps) == 0, "no step requested (positional: prep factorize combine stats k3)")
    for step in args.steps:
        if step == "prep":
            stop(args.h5ad is None, "prep needs --h5ad <count matrix after quality control (h5ad)>")
            run_prep(args)
        elif step == "factorize":
            run_factorize(args)
        elif step == "combine":
            run_combine(args)
        elif step == "stats":
            run_stats(args)
        elif step == "k3":
            run_k3(args)

    log(f"DONE steps={args.steps}, total {(time.time() - t_start) / 60:.1f} min")
    return 0


if __name__ == "__main__":
    sys.exit(main())
