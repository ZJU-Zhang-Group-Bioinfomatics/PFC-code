"""S11a -- Associations of the 40 ligand-receptor expression products with clinical scales (8 scales)
Supplementary Methods S11 (Supplementary Fig. 12, grid).

Usage (from the repository root):
  python python/S11a_ligand_receptor_clinical.py --receive output/S10f/receive_donor.csv --send output/S10f/send_donor.csv --out-dir output/S11a
  --clinical defaults to data/clinical/donor_clinical.csv (Supplementary Table 1)
In : the two donor tables of R/S10f_products_tests.R, the clinical table
Out: <out dir>/ligand_receptor_clinical_grid.csv   one row per pair x scale (320 rows)
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

SEED = 20261206
N_PERM = 10000

DONOR_COL = "donor_id"
GROUP_COL = "group"
# variable key, column of the clinical table, label
CLINICAL_VARS = [
    ("age", "age_years", "Age (years)"),
    ("disease_duration", "disease_duration_years", "Disease duration (years)"),
    ("hoehn_yahr", "hoehn_yahr_stage", "Hoehn and Yahr stage"),
    ("updrs3_off", "updrs_iii", "UPDRS part III (OFF medication)"),
    ("moca", "moca", "MoCA"),
    ("hama", "ham_a", "HAM-A"),
    ("hamd", "ham_d", "HAM-D"),
    ("education", "education_years", "Education (years)"),
]

FAM_RECEIVE = "lr_receive_top20"
FAM_SEND = "lr_send_top20"

OUT_COLS = ["metric", "clinvar", "rho", "n", "p", "padj", "moca_adj_p",
            "clinvar_label", "metric_family", "metric_key", "display_rank",
            "n_pd", "n_nph",
            "rho_plain_spearman", "p_plain_spearman", "p_plain_perm",
            "p_perm", "rho_partial_edu", "p_partial_perm",
            "src_mean_PD", "src_mean_NPH", "src_diff_PD_minus_NPH",
            "sig_star_padj", "note"]

LR_REQUIRED_ANY = ["block"]
LR_REQUIRED = {
    "donor_long": ["donor", "pair_id", "donor_pb_prod", "pb_ligand", "pb_receptor"],
    "lr_mwu_summary": ["pair_id", "display_rank", "n_pd", "n_nph", "mean_PD", "mean_NPH",
                       "diff_mean_PD_minus_NPH"],
}


def fail(msg):
    raise SystemExit(msg)


# ----------------------------------------------------------------------------------------
# statistics
# ----------------------------------------------------------------------------------------
def resid_on(a, b):
    """Least-squares residualisation (with intercept)."""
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


def perm_idx_matrix(rng, n, b):
    """Vectorised permutation indices (B x n): each row = argsort of rng.random (deterministic)."""
    return np.argsort(rng.random((b, n)), axis=1)


def perm_p_plain(rx, ry, rho_obs, rng):
    """Spearman permutation P (permute y ranks; two-sided; (1+cnt)/(1+B); 1e-12 tolerance)."""
    idx = perm_idx_matrix(rng, len(rx), N_PERM)
    R = ry[idx]
    zx = rx - rx.mean()
    Rz = R - ry.mean()
    nR = float(np.sqrt((ry - ry.mean()) @ (ry - ry.mean())))  # permutation invariant
    nx = float(np.sqrt(zx @ zx))
    corr = (Rz @ zx) / (nR * nx)
    cnt = int((np.abs(corr) >= abs(rho_obs) - 1e-12).sum())
    return (1 + cnt) / (1 + N_PERM)


def perm_p_partial(ex, ry, rz, rho_obs, rng):
    """Partial Spearman permutation P (per-permutation lstsq residual loop; a constant residual is not counted)."""
    idx = perm_idx_matrix(rng, len(ry), N_PERM)
    mxe = ex - ex.mean()
    nx = float(np.sqrt(mxe @ mxe))
    cnt = 0
    for row in idx:
        ey = resid_on(ry[row], rz)
        ey = ey - ey.mean()
        ne = float(np.sqrt(ey @ ey))
        if ne == 0.0 or nx == 0.0:
            continue  # constant residual -> NaN -> not counted
        r_pe = float((ey @ mxe) / (ne * nx))
        if abs(r_pe) >= abs(rho_obs) - 1e-12:
            cnt += 1
    return (1 + cnt) / (1 + N_PERM)


def bh_manual(p):
    """Hand-written BH step-up."""
    p = np.asarray(p, float)
    m = len(p)
    order = np.argsort(p, kind="stable")
    q = p[order] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.clip(q, 0, 1)
    return out


def star_tier(q):
    return "" if pd.isna(q) else ("***" if q < 0.001 else "**" if q < 0.01
                                  else "*" if q < 0.05 else "")


# ----------------------------------------------------------------------------------------
# input
# ----------------------------------------------------------------------------------------
def build_lr_metrics(path, fam, d2group):
    """Read one donor table of S10f -> list of metrics (one per pair, by display rank)."""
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
    for c in ("n_pd", "n_nph", "mean_PD", "mean_NPH", "diff_mean_PD_minus_NPH", "display_rank"):
        if not np.issubdtype(summ_b[c].dtype, np.number):
            fail("%s: lr_mwu_summary.%s is not numeric (dtype %s)"
                 % (path.name, c, summ_b[c].dtype))
    donors = set(long_b["donor"].astype(str))
    bad_tok = sorted(donors - set(d2group))
    if bad_tok:
        fail("%s: donor_long.donor has label(s) that are not in the clinical table: %r" % (path.name, bad_tok))
    # values traceable: donor_pb_prod == ligand * receptor (relative 1e-12)
    rel = (long_b["pb_ligand"] * long_b["pb_receptor"]
           / long_b["donor_pb_prod"] - 1.0).abs().max()
    if not rel < 1e-12:
        fail("%s: donor_pb_prod != pb_ligand x pb_receptor (max|rel-1|=%.3e)"
             % (path.name, rel))
    # uniqueness of keys
    if summ_b["pair_id"].duplicated().any():
        fail("%s: lr_mwu_summary pair_id not unique" % path.name)
    if long_b.duplicated(["donor", "pair_id"]).any():
        fail("%s: duplicate (donor, pair_id) rows in donor_long" % path.name)
    dr = summ_b["display_rank"].values.astype(float)
    if not np.all(dr == np.round(dr)) or sorted(int(v) for v in dr) != list(range(1, len(dr) + 1)):
        fail("%s: lr_mwu_summary.display_rank must be a permutation of 1..%d, got %r"
             % (path.name, len(dr), sorted(dr.tolist())))
    # pivot: donor x pair (absent donor x pair cells = NaN, skipped later, never zero-filled)
    piv = long_b.pivot(index="donor", columns="pair_id", values="donor_pb_prod")
    if set(piv.columns) != set(summ_b["pair_id"]):
        fail("%s: pair_id sets differ between donor_long and lr_mwu_summary" % path.name)
    # summary vs long cross-check (1e-12): n_pd / n_nph / group means / difference
    for r in summ_b.itertuples():
        v = piv[r.pair_id].dropna()
        v_pd = v[v.index.map(d2group) == "PD"]
        v_nph = v[v.index.map(d2group) == "NPH"]
        if not (len(v_pd) == r.n_pd and len(v_nph) == r.n_nph
                and abs(float(v_pd.mean()) - float(r.mean_PD)) < 1e-12
                and abs(float(v_nph.mean()) - float(r.mean_NPH)) < 1e-12
                and abs(float(v_pd.mean()) - float(v_nph.mean())
                        - float(r.diff_mean_PD_minus_NPH)) < 1e-12):
            fail("%s: pair %r summary (n_pd/n_nph/mean_PD/mean_NPH/diff) disagrees with the "
                 "donor_long recomputation (1e-12)" % (path.name, r.pair_id))
    metrics = []
    for r in summ_b.sort_values("display_rank", kind="mergesort").itertuples():
        rank = int(r.display_rank)
        metrics.append({"family": fam, "key": r.pair_id,
                        "metric": "%s_%02d_%s" % (fam, rank, r.pair_id),
                        "display_rank": rank,
                        "vec": piv[r.pair_id],
                        "src": (float(r.mean_PD), float(r.mean_NPH),
                                float(r.diff_mean_PD_minus_NPH))})
    print("[input] %s: %d pairs x %d donors; cells present %d / absent %d (absent = the donor has no "
          "value for the pair; skipped, never zero-filled); product == ligand x receptor; summary "
          "equals the donor_long recomputation" % (path.name, len(summ_b), piv.shape[0],
                                                    int(piv.notna().values.sum()), int(piv.isna().values.sum())))
    return metrics


# ----------------------------------------------------------------------------------------
# grid computation
# ----------------------------------------------------------------------------------------
def compute_cells(metrics, clin_num, edu, d2group, rng):
    rows = []
    n_notcomp = 0
    for m in metrics:
        x_all = m["vec"].astype(float)
        for key, col, label in CLINICAL_VARS:
            y_all = clin_num[key]
            iid = x_all.dropna().index.intersection(y_all.dropna().index)
            x = x_all.loc[iid].values
            y = y_all.loc[iid].values
            n = len(iid)
            n_pd = int(sum(1 for d in iid if d2group[d] == "PD"))
            n_nph = n - n_pd
            row = {"metric": m["metric"], "clinvar": key, "clinvar_label": label,
                   "metric_family": m["family"], "metric_key": m["key"],
                   "display_rank": m["display_rank"], "n": n, "n_pd": n_pd, "n_nph": n_nph,
                   "rho": np.nan, "p": np.nan, "p_perm": np.nan,
                   "rho_plain_spearman": np.nan, "p_plain_spearman": np.nan,
                   "p_plain_perm": np.nan, "rho_partial_edu": np.nan,
                   "p_partial_perm": np.nan,
                   "src_mean_PD": m["src"][0], "src_mean_NPH": m["src"][1],
                   "src_diff_PD_minus_NPH": m["src"][2],
                   "sig_star_padj": "", "note": []}
            notes = row["note"]
            # main test
            if n < 3 or np.std(x) == 0 or np.std(y) == 0:
                notes.append("not_computable (n < 3 or zero variance)")
                n_notcomp += 1
                rows.append(row)
                continue
            rx = stats.rankdata(x)
            ry = stats.rankdata(y)
            rho_plain, p_plain = stats.spearmanr(x, y)
            rho_plain, p_plain = float(rho_plain), float(p_plain)
            pp_plain = perm_p_plain(rx, ry, rho_plain, rng)
            row["rho_plain_spearman"] = rho_plain
            row["p_plain_spearman"] = p_plain
            row["p_plain_perm"] = pp_plain
            if key == "moca":
                # MoCA main statistic = partial Spearman on Education; main P = permutation P
                zz = edu.loc[iid].values
                assert np.isfinite(zz).all(), (m["metric"], key)
                rho_pe = partial_spearman(x, y, zz)
                if np.isnan(rho_pe):
                    notes.append("not_computable (degenerate partial correlation)")
                    n_notcomp += 1
                    rows.append(row)
                    continue
                rz_ = stats.rankdata(zz)
                pp_pe = perm_p_partial(resid_on(rx, rz_), ry, rz_, rho_pe, rng)
                row["rho"] = rho_pe
                row["p"] = pp_pe          # partial test P = permutation P
                row["p_perm"] = pp_pe
                row["rho_partial_edu"] = rho_pe
                row["p_partial_perm"] = pp_pe
                notes.append("MoCA: partial Spearman adjusted for years of education is the main "
                             "statistic and its permutation P the main P; the unadjusted Spearman "
                             "values are in rho_plain_spearman / p_plain_spearman")
            else:
                row["rho"] = rho_plain
                row["p"] = p_plain
                row["p_perm"] = pp_plain
            if n < 10:
                notes.append("n < 10 donors")
            rows.append(row)
    g = pd.DataFrame(rows)
    g["note"] = g["note"].map("; ".join)
    return g, n_notcomp


def bh_pooled(frames, moca_only=False):
    """BH over the union of the computable cells of `frames`; one NaN-padded q array per frame and the family size."""
    masks, ps = [], []
    for f in frames:
        m = f["p"].notna().values
        if moca_only:
            m = m & (f["clinvar"] == "moca").values
        masks.append(m)
        ps.append(f["p"].values[m].astype(float))
    p_all = np.concatenate(ps) if ps else np.zeros(0)
    if len(p_all) == 0:
        return [np.full(len(f), np.nan) for f in frames], 0
    q_all = bh_manual(p_all)
    q2 = stats.false_discovery_control(p_all, method="bh")
    assert np.allclose(q_all, q2, atol=1e-12), "BH dual-implementation mismatch"
    out, pos = [], 0
    for f, m in zip(frames, masks):
        q = np.full(len(f), np.nan)
        k = int(m.sum())
        q[m] = q_all[pos:pos + k]
        pos += k
        out.append(q)
    return out, int(len(p_all))


def parse_args(argv=None):
    ap = argparse.ArgumentParser(
        description="Clinical association grid of the 40 ligand-receptor expression products "
                    "(8 scales); BH over the computable cells of the grid.")
    ap.add_argument("--receive", required=True, help="donor table of S10f, SST as receiver")
    ap.add_argument("--send", required=True, help="donor table of S10f, SST as sender")
    ap.add_argument("--clinical", default="data/clinical/donor_clinical.csv",
                    help="donor clinical table (columns donor_id, group, age_years, "
                         "disease_duration_years, hoehn_yahr_stage, updrs_iii, moca, ham_a, ham_d, "
                         "education_years)")
    ap.add_argument("--out-dir", required=True)
    return ap.parse_args(argv)


def write_csv(df, path):
    """Write with %.17g floats; the file must re-read with the same shape and columns."""
    df.to_csv(path, index=False, float_format="%.17g", lineterminator="\n")
    rt = pd.read_csv(path, float_precision="round_trip")
    assert len(rt) == len(df) and list(rt.columns) == list(df.columns), (len(rt), len(df))


def main(argv=None):
    args = parse_args(argv)
    for p in (args.receive, args.send, args.clinical):
        if not Path(p).is_file():
            fail("input file not found: %s" % p)

    # ---------- 0) clinical table ----------
    clin = pd.read_csv(args.clinical)
    for c in (DONOR_COL, GROUP_COL) + tuple(col for _k, col, _l in CLINICAL_VARS):
        if c not in clin.columns:
            fail("clinical table: missing column %r" % c)
    assert clin[DONOR_COL].is_unique, "clinical table: duplicate donor"
    d2group = dict(zip(clin[DONOR_COL], clin[GROUP_COL]))
    clin_num = {k: pd.Series(pd.to_numeric(clin[c], errors="coerce").values,
                             index=clin[DONOR_COL].values) for k, c, _l in CLINICAL_VARS}
    edu = clin_num["education"]
    print("[clinical] %s: %d donors; %d variables, non-missing counts: %s"
          % (Path(args.clinical).name, len(clin), len(CLINICAL_VARS),
             ", ".join("%s=%d" % (k, int(v.notna().sum())) for k, v in clin_num.items())))

    # ---------- 1) ligand-receptor metrics ----------
    rec_metrics = build_lr_metrics(args.receive, FAM_RECEIVE, d2group)
    snd_metrics = build_lr_metrics(args.send, FAM_SEND, d2group)
    if len(rec_metrics) != 20 or len(snd_metrics) != 20:
        fail("expected 20 receive + 20 send pairs, got %d + %d"
             % (len(rec_metrics), len(snd_metrics)))
    lr_metrics = rec_metrics + snd_metrics
    assert len(lr_metrics) == 40 and len(set(m["metric"] for m in lr_metrics)) == 40
    print("[metrics] 40 metrics = %d receive + %d send, display_rank 1..20 each" % (len(rec_metrics), len(snd_metrics)))

    # ---------- 2) cells (one RNG stream: receive -> send) ----------
    rng = np.random.default_rng(SEED)
    g, n_notcomp = compute_cells(lr_metrics, clin_num, edu, d2group, rng)
    assert len(g) == 40 * len(CLINICAL_VARS) == 320
    n_comp = int(g["p"].notna().sum())
    print("[cells] %d cells, computable %d, not computable %d; permutation B=%d seed=%d, one "
          "stream consumed in row order (receive by display_rank -> send by display_rank)"
          % (len(g), n_comp, n_notcomp, N_PERM, SEED))

    # ---------- 3) BH families ----------
    qs, size = bh_pooled([g], moca_only=False)
    qm, size_m = bh_pooled([g], moca_only=True)
    assert size_m <= size
    g["padj"] = qs[0]
    g["moca_adj_p"] = qm[0]
    g["sig_star_padj"] = [star_tier(v) for v in qs[0]]
    print("[BH] grid family: %d computable cells, %d with padj < 0.05, smallest padj = %.3e; "
          "MoCA sub-family: %d cells, %d with padj < 0.05"
          % (size, int((qs[0] < 0.05).sum()), float(np.nanmin(qs[0])), size_m, int((qm[0] < 0.05).sum())))

    # ---------- 4) write ----------
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / "ligand_receptor_clinical_grid.csv"
    write_csv(g[OUT_COLS], out_csv)
    print("written %s (%d rows x %d columns); cells with padj < 0.05: %d of %d computable; smallest padj %.3f" % (
        out_csv, len(g), len(OUT_COLS), int((g["padj"] < 0.05).sum()), n_comp, float(g["padj"].min())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
