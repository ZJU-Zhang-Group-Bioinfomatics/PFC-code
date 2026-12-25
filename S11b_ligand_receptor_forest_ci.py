"""S11b -- Bootstrap confidence intervals for the clinical associations of the ligand-receptor products
Supplementary Methods S11 (Supplementary Fig. 12, forest plot).

Usage (from the repository root):
  python python/S11b_ligand_receptor_forest_ci.py --receive output/S10f/receive_donor.csv --send output/S10f/send_donor.csv --out-dir output/S11b
  --grid defaults to output/S11a/ligand_receptor_clinical_grid.csv; --clinical to data/clinical/donor_clinical.csv
In : output/S11a/ligand_receptor_clinical_grid.csv (S11a), the two donor tables of R/S10f_products_tests.R, the clinical table
Out: <out dir>/ligand_receptor_forest_ci.csv   metric, clinvar, rho, p, p_nominal, padj_grid, ci95_low, ci95_high, n
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

SEED = 20261206
N_BOOT = 2000
SPAWN_MODULE = 6             # first element of the SeedSequence spawn key of every cell
DEGEN_TOL = 1e-8             # MoCA bootstrap residual degeneracy relative tolerance

DONOR_COL = "donor_id"
GROUP_COL = "group"
EDU_COL = "education_years"
FAM_RECEIVE = "lr_receive_top20"
FAM_SEND = "lr_send_top20"
# board column order (age and education are not shown)
BOARD_VARS = ["disease_duration", "hama", "hamd", "hoehn_yahr", "moca", "updrs3_off"]
CLIN_COL = {
    "disease_duration": "disease_duration_years",
    "hama": "ham_a",
    "hamd": "ham_d",
    "hoehn_yahr": "hoehn_yahr_stage",
    "moca": "moca",
    "updrs3_off": "updrs_iii",
}
OUT_COLS = ["metric", "clinvar", "rho", "p", "p_nominal", "padj_grid",
            "ci95_low", "ci95_high", "n"]

GRID_REQUIRED = ["metric", "clinvar", "rho", "p", "p_plain_spearman", "n",
                 "metric_family", "metric_key", "padj"]
LR_REQUIRED_ANY = ["block"]
LR_REQUIRED = {
    "donor_long": ["donor", "pair_id", "donor_pb_prod", "pb_ligand", "pb_receptor"],
    "lr_mwu_summary": ["pair_id", "n_pd", "n_nph", "mean_PD", "mean_NPH"],
}


def fail(msg):
    raise SystemExit(msg)


# ----------------------------------------------------------------------------------------
# statistics
# ----------------------------------------------------------------------------------------
def resid_on(a, b):
    """Least-squares residualisation (with intercept) -- same function as the grid script."""
    A = np.vstack([b, np.ones_like(b)]).T
    coef, *_ = np.linalg.lstsq(A, a, rcond=None)
    return a - A @ coef


def partial_spearman(x, y, z):
    """Partial Spearman (rank-residual method): ranks residualised on rz, then Pearson."""
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rz = stats.rankdata(z)
    ex = resid_on(rx, rz)
    ey = resid_on(ry, rz)
    if np.std(ex) == 0 or np.std(ey) == 0:
        return np.nan
    r, _ = stats.pearsonr(ex, ey)
    return float(r)


def _boot_engine_common(x, y, seed_seq):
    """Resample rows with replacement; keep resamples with >= 3 unique values; returns (boot_idx, valid_mask)."""
    rng_b = np.random.default_rng(seed_seq)
    n = x.size
    boot_idx = rng_b.integers(0, n, size=(N_BOOT, n))
    bx = x[boot_idx]
    by = y[boot_idx]
    sx = np.sort(bx, axis=1)
    sy = np.sort(by, axis=1)
    ux = 1 + np.sum(sx[:, 1:] != sx[:, :-1], axis=1)
    uy = 1 + np.sum(sy[:, 1:] != sy[:, :-1], axis=1)
    valid = (ux >= 3) & (uy >= 3)
    return boot_idx, valid


def boot_ci_crude(x, y, seed_seq):
    """Non-MoCA CI: rank correlation on the valid resamples; percentile [2.5, 97.5]."""
    boot_idx, valid = _boot_engine_common(x, y, seed_seq)
    bx, by = x[boot_idx], y[boot_idx]
    if not valid.any():
        return np.nan, np.nan, 0
    brx = stats.rankdata(bx[valid], axis=1)
    bry = stats.rankdata(by[valid], axis=1)
    brxc = brx - brx.mean(axis=1, keepdims=True)
    bryc = bry - bry.mean(axis=1, keepdims=True)
    b_den = np.sqrt((brxc ** 2).sum(axis=1) * (bryc ** 2).sum(axis=1))
    with np.errstate(divide="ignore", invalid="ignore"):
        b_rho = (brxc * bryc).sum(axis=1) / b_den
    b_rho = b_rho[np.isfinite(b_rho)]
    if b_rho.size == 0:
        return np.nan, np.nan, 0
    lo, hi = np.percentile(b_rho, [2.5, 97.5])
    return float(lo), float(hi), int(b_rho.size)


def boot_ci_partial(x, y, z, seed_seq):
    """MoCA CI: partial Spearman on Education with education resampled jointly; percentile [2.5, 97.5]."""
    boot_idx, valid = _boot_engine_common(x, y, seed_seq)
    if not valid.any():
        return np.nan, np.nan, 0
    vals = []
    for row in boot_idx[valid]:
        rx = stats.rankdata(x[row])
        ry = stats.rankdata(y[row])
        rz = stats.rankdata(z[row])
        ex = resid_on(rx, rz)
        ey = resid_on(ry, rz)
        if (np.std(ex) <= DEGEN_TOL * np.std(rx)
                or np.std(ey) <= DEGEN_TOL * np.std(ry)):
            continue
        r = float(stats.pearsonr(ex, ey).statistic)
        if np.isfinite(r):
            vals.append(r)
    if not vals:
        return np.nan, np.nan, 0
    lo, hi = np.percentile(np.asarray(vals, dtype=float), [2.5, 97.5])
    return float(lo), float(hi), int(len(vals))


# ----------------------------------------------------------------------------------------
def read_lr_table(path, d2group):
    """Donor table of S10f -> donor x pair pivot of donor_pb_prod."""
    path = Path(path)
    df = pd.read_csv(path, float_precision="round_trip")
    missing = [c for c in LR_REQUIRED_ANY if c not in df.columns]
    if missing:
        fail("%s: missing column(s) %r" % (path.name, missing))
    blocks = df["block"].value_counts().to_dict()
    for blk in ("donor_long", "lr_mwu_summary"):
        miss = [c for c in LR_REQUIRED[blk] if c not in df.columns]
        if miss:
            fail("%s: block '%s' needs column(s) %r, missing %r"
                 % (path.name, blk, LR_REQUIRED[blk], miss))
        if blocks.get(blk, 0) == 0:
            fail("%s: block '%s' has no rows" % (path.name, blk))
    long_b = df[df["block"] == "donor_long"]
    summ_b = df[df["block"] == "lr_mwu_summary"]
    for c in ("donor_pb_prod", "pb_ligand", "pb_receptor"):
        if not np.issubdtype(long_b[c].dtype, np.number):
            fail("%s: donor_long.%s is not numeric (dtype %s)" % (path.name, c, long_b[c].dtype))
    for c in ("n_pd", "n_nph", "mean_PD", "mean_NPH"):
        if not np.issubdtype(summ_b[c].dtype, np.number):
            fail("%s: lr_mwu_summary.%s is not numeric (dtype %s)"
                 % (path.name, c, summ_b[c].dtype))
    donors = set(long_b["donor"].astype(str))
    bad_tok = sorted(donors - set(d2group))
    if bad_tok:
        fail("%s: donor_long.donor has label(s) that are not in the clinical table: %r" % (path.name, bad_tok))
    if long_b.duplicated(["donor", "pair_id"]).any() or summ_b["pair_id"].duplicated().any():
        fail("%s: duplicate (donor, pair_id) in donor_long or duplicate pair_id in lr_mwu_summary"
             % path.name)
    rel = (long_b["pb_ligand"] * long_b["pb_receptor"]
           / long_b["donor_pb_prod"] - 1.0).abs().max()
    if not rel < 1e-12:
        fail("%s: donor_pb_prod != pb_ligand x pb_receptor (max|rel-1|=%.3e)"
             % (path.name, rel))
    piv = long_b.pivot(index="donor", columns="pair_id", values="donor_pb_prod")
    for r in summ_b.itertuples():
        if r.pair_id not in piv.columns:
            fail("%s: pair %r has a summary row but no donor_long rows" % (path.name, r.pair_id))
        v = piv[r.pair_id].dropna()
        v_pd = v[v.index.map(d2group) == "PD"]
        v_nph = v[v.index.map(d2group) == "NPH"]
        if not (len(v_pd) == r.n_pd and len(v_nph) == r.n_nph
                and abs(float(v_pd.mean()) - float(r.mean_PD)) < 1e-12
                and abs(float(v_nph.mean()) - float(r.mean_NPH)) < 1e-12):
            fail("%s: pair %r summary (n_pd/n_nph/mean_PD/mean_NPH) disagrees with the donor_long "
                 "recomputation (1e-12)" % (path.name, r.pair_id))
    print("[input] %s: %d pairs x %d donors; product == ligand x receptor; summary equals the "
          "donor_long recomputation" % (path.name, len(summ_b), piv.shape[0]))
    return piv


def parse_args(argv=None):
    ap = argparse.ArgumentParser(
        description="Bootstrap 95% confidence intervals of the clinical associations of the "
                    "ligand-receptor products (rows: pairs with a nominal association at n >= 10).")
    ap.add_argument("--grid", default="output/S11a/ligand_receptor_clinical_grid.csv", help="grid CSV of S11a")
    ap.add_argument("--out-dir", default="output/S11b")
    ap.add_argument("--receive", required=True, help="donor table of S10f, SST as receiver")
    ap.add_argument("--send", required=True, help="donor table of S10f, SST as sender")
    ap.add_argument("--clinical", default="data/clinical/donor_clinical.csv",
                    help="donor clinical table (columns donor_id, group, disease_duration_years, "
                         "hoehn_yahr_stage, updrs_iii, moca, ham_a, ham_d, education_years)")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    for p in (args.grid, args.receive, args.send, args.clinical):
        if not Path(p).is_file():
            fail("input file not found: %s" % p)
    out_csv = Path(args.out_dir) / "ligand_receptor_forest_ci.csv"

    # ---------- 1) grid (rho / p / p_nominal / padj_grid / n are read, never recomputed) ------
    grid = pd.read_csv(args.grid, float_precision="round_trip")
    missing = [c for c in GRID_REQUIRED if c not in grid.columns]
    if missing:
        fail("%s: missing column(s) %r" % (Path(args.grid).name, missing))
    if grid.duplicated(["metric", "clinvar"]).any():
        fail("%s: duplicate (metric, clinvar) rows" % Path(args.grid).name)
    print("[grid] %s: %d rows x %d columns; rho / p / p_plain_spearman / padj / n read as written"
          % (Path(args.grid).name, len(grid), grid.shape[1]))

    # ---------- 2) row set by rule: >= 1 cell with main p < 0.05 and n >= 10 (all 8 variables) --
    lr = grid[grid["metric_family"].isin((FAM_RECEIVE, FAM_SEND))].copy()
    if lr.empty:
        fail("grid has no rows in families %r" % (FAM_RECEIVE, FAM_SEND))
    sel_rows = []
    for metric, grp in lr.groupby("metric", sort=False):
        sig = grp[grp["p"] < 0.05]
        hit = sig[sig["n"] >= 10]
        if len(hit):
            sel_rows.append(metric)
    fam_of = lr.drop_duplicates("metric").set_index("metric")["metric_family"].to_dict()
    recv_sorted = sorted(m for m in sel_rows if fam_of[m] == FAM_RECEIVE)
    send_sorted = sorted(m for m in sel_rows if fam_of[m] == FAM_SEND)
    ordered_metrics = [(FAM_RECEIVE, m) for m in recv_sorted] + \
                      [(FAM_SEND, m) for m in send_sorted]
    print("[row set] ligand-receptor metrics in grid = %d (%d receive + %d send); the rule '>= 1 "
          "cell with main p < 0.05 and n >= 10 over all 8 variables' selects %d rows = %d receive "
          "+ %d send (receive first, send second, each in rank order)"
          % (len(fam_of), sum(1 for v in fam_of.values() if v == FAM_RECEIVE),
             sum(1 for v in fam_of.values() if v == FAM_SEND), len(sel_rows), len(recv_sorted),
             len(send_sorted)))

    # ---------- 3) clinical + donor-level values (same source as the grid) ----------
    clin = pd.read_csv(args.clinical)
    for c in (DONOR_COL, GROUP_COL, EDU_COL) + tuple(CLIN_COL.values()):
        if c not in clin.columns:
            fail("clinical table: missing column %r" % c)
    d2group = dict(zip(clin[DONOR_COL], clin[GROUP_COL]))
    clin_num = {k: pd.Series(pd.to_numeric(clin[c], errors="coerce").values,
                             index=clin[DONOR_COL].values) for k, c in CLIN_COL.items()}
    edu_ser = pd.Series(pd.to_numeric(clin[EDU_COL], errors="coerce").values,
                        index=clin[DONOR_COL].values)
    lr_mats = {}
    for fam, p in ((FAM_RECEIVE, args.receive), (FAM_SEND, args.send)):
        lr_mats[fam] = read_lr_table(p, d2group)
    # metric -> (family, pair_id) from the grid's own key columns (must be constant per metric)
    if (lr.groupby("metric")[["metric_family", "metric_key"]].nunique().values != 1).any():
        fail("grid: metric_family / metric_key are not constant within a metric")
    mk = lr.drop_duplicates("metric").set_index("metric")[["metric_family", "metric_key"]]
    m2pair = {m: (r.metric_family, r.metric_key) for m, r in mk.iterrows()}
    for m in sel_rows:
        fam, pair_id = m2pair[m]
        if pair_id not in lr_mats[fam].columns:
            fail("metric %r: metric_key %r not found in the donor table of family %r"
                 % (m, pair_id, fam))

    # ---------- 4) cells: same-source checks + rho reproduction + bootstrap CI ----------
    out_rows = []
    pair_idx = 0
    max_rho_d_crude = 0.0
    max_rho_d_partial = 0.0
    for fam, metric in ordered_metrics:
        _fam, pair_id = m2pair[metric]
        x_all = lr_mats[fam][pair_id]
        grow = grid[grid["metric"] == metric]
        for clinvar in BOARD_VARS:
            g0 = grow[grow["clinvar"] == clinvar]
            if len(g0) != 1:
                fail("grid cell %r x %s: %d rows" % (metric, clinvar, len(g0)))
            g0 = g0.iloc[0]
            y_all = clin_num[clinvar]
            iid = x_all.dropna().index.intersection(y_all.dropna().index)
            if len(iid) != int(g0["n"]):
                fail("donor set of cell %r x %s has %d donors, grid n = %d"
                     % (metric, clinvar, len(iid), int(g0["n"])))
            x = x_all.loc[iid].values.astype(float)
            y = y_all.loc[iid].values.astype(float)
            zz = None
            # rho reproduction check (the grid value is kept, not replaced)
            if clinvar == "moca":
                zz = edu_ser.loc[iid].values.astype(float)
                assert np.isfinite(zz).all(), (metric, clinvar)
                rho_re = partial_spearman(x, y, zz)
                max_rho_d_partial = max(max_rho_d_partial, abs(rho_re - float(g0["rho"])))
                if not abs(rho_re - float(g0["rho"])) < 1e-10:
                    fail("rho reproduction check (MoCA partial) failed for %r x %s: %.3e"
                         % (metric, clinvar, abs(rho_re - float(g0["rho"]))))
            else:
                rho_re = float(stats.spearmanr(x, y).statistic)
                max_rho_d_crude = max(max_rho_d_crude, abs(rho_re - float(g0["rho"])))
                if not abs(rho_re - float(g0["rho"])) < 1e-12:
                    fail("rho reproduction check (Spearman) failed for %r x %s: %.3e"
                         % (metric, clinvar, abs(rho_re - float(g0["rho"]))))
                if not float(g0["p"]) == float(g0["p_plain_spearman"]):
                    fail("non-MoCA cell %r x %s: grid p != p_plain_spearman" % (metric, clinvar))
            # bootstrap CI (spawn key (6, 2, pair_idx), pair_idx = output row order)
            sp_boot = np.random.SeedSequence(SEED, spawn_key=(SPAWN_MODULE, 2, pair_idx))
            if clinvar == "moca":
                lo, hi, nbv = boot_ci_partial(x, y, zz, sp_boot)
            else:
                lo, hi, nbv = boot_ci_crude(x, y, sp_boot)
            if not (np.isfinite(lo) and np.isfinite(hi) and nbv > 0 and lo <= hi):
                fail("bootstrap CI not finite / empty for %r x %s" % (metric, clinvar))
            out_rows.append({
                "metric": metric,
                "clinvar": clinvar,
                "rho": float(g0["rho"]),
                "p": float(g0["p"]),
                "p_nominal": float(g0["p_plain_spearman"]),
                "padj_grid": float(g0["padj"]),
                "ci95_low": lo,
                "ci95_high": hi,
                "n": int(g0["n"]),
                "_n_boot_valid": nbv,
            })
            pair_idx += 1
    n_cells = len(out_rows)
    assert pair_idx == n_cells
    n_blank_padj = sum(1 for r in out_rows if np.isnan(r["padj_grid"]))
    if n_blank_padj:
        fail("%d selected cell(s) have no adjusted P in the grid; a computable cell must have one" % n_blank_padj)
    n_lt10 = sum(1 for r in out_rows if r["n"] < 10)
    print("[same source] %d cells: donor set == grid n for every cell; rho reproduction: non-MoCA "
          "Spearman max|d|=%.2e (tolerance 1e-12), MoCA partial max|d|=%.2e (tolerance 1e-10); "
          "cells with n < 10: %d" % (n_cells, max_rho_d_crude, max_rho_d_partial, n_lt10))

    # ---------- 5) write ----------
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    out = pd.DataFrame(out_rows)[OUT_COLS]
    out.to_csv(out_csv, index=False, float_format="%.17g", lineterminator="\n")
    rt = pd.read_csv(out_csv, float_precision="round_trip")
    if not (len(rt) == n_cells and list(rt.columns) == OUT_COLS):
        fail("re-read of the output differs from the in-memory table")
    ci_width = [r["ci95_high"] - r["ci95_low"] for r in out_rows]
    nbvs = [r["_n_boot_valid"] for r in out_rows]
    print("[write] %s (%d rows x %d columns); CI width min=%.4f / median=%.4f / max=%.4f; point rho "
          "inside its own CI in %d / %d cells; MoCA cells %d; valid resamples min=%d / median=%.0f / "
          "max=%d of %d; smallest padj_grid = %.3g"
          % (out_csv.name, len(rt), len(OUT_COLS), float(np.min(ci_width)), float(np.median(ci_width)),
             float(np.max(ci_width)),
             sum(1 for r in out_rows if r["ci95_low"] - 1e-12 <= r["rho"] <= r["ci95_high"] + 1e-12),
             n_cells, sum(1 for r in out_rows if r["clinvar"] == "moca"), int(np.min(nbvs)),
             float(np.median(nbvs)), int(np.max(nbvs)), N_BOOT,
             float(min(r["padj_grid"] for r in out_rows))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
