"""S11c -- Associations of the SST interneuron pathway scores with clinical measures (20 gene sets x 4 scales)
Supplementary Methods S11 (Fig. 4E).

Usage (from the repository root):
  python python/S11c_pathway_clinical.py output/S06a/sst_display20_scores.csv data/genesets/pathway_display20.csv output/S11c
In : output/S06a/sst_display20_scores.csv (R/S06a_gsva_limma.R: gene sets x donors), data/genesets/pathway_display20.csv,
     data/clinical/donor_clinical.csv (Supplementary Table 1)
Out: <out dir>/pathway_clinical_grid.csv (80 rows), pathway_clinical_summary.txt, pathway_updrs_points.csv
"""

import math
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats as sst

scores_p, meta_p, outd = sys.argv[1:4]
clin_p = os.path.join("data", "clinical", "donor_clinical.csv")
os.makedirs(outd, exist_ok=True)

PD = ["PD%d" % i for i in range(1, 12)]
N = len(PD)
NFACT = math.factorial(N)
TOL = 1e-12
SCALES = ["disease_duration", "hoehn_yahr", "moca", "updrs3_off"]
CLIN_COL = {"disease_duration": "disease_duration_years",
            "hoehn_yahr": "hoehn_yahr_stage",
            "moca": "moca",
            "updrs3_off": "updrs_iii"}
EDU_COL = "education_years"
SEED = 20261206
N_BOOT = 2000
CHUNK = 250000

lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    lines.append(s)
    print(s, flush=True)


# ------------------------------------------------------------------ input ----
sc = pd.read_csv(scores_p, encoding="utf-8-sig", index_col=0)
sc.index = sc.index.astype(str)
sc.columns = sc.columns.astype(str)
assert sc.index.is_unique and sc.columns.is_unique
meta = pd.read_csv(meta_p, encoding="utf-8-sig")
pws = meta["pathway_id"].tolist()          # the 20 display gene sets in display order
assert len(pws) == 20 and len(set(pws)) == 20, len(pws)
assert set(pws) <= set(sc.index), "gene set(s) of the display table missing from the score matrix"
assert set(PD) <= set(sc.columns), "PD donor(s) missing from the score matrix"
X = sc.loc[pws, PD].to_numpy(float)        # (20, 11)
assert np.all(np.isfinite(X))
labels = meta["pathway_label"].tolist()

cl = pd.read_csv(clin_p, encoding="utf-8-sig").set_index("donor_id").loc[PD]
Y = {s: cl[CLIN_COL[s]].to_numpy(float) for s in SCALES}
edu = cl[EDU_COL].to_numpy(float)
assert all(np.all(np.isfinite(v)) for v in Y.values()) and np.all(np.isfinite(edu))
for s in SCALES:
    assert len(np.unique(Y[s])) >= 3, s
for i in range(len(pws)):
    assert len(np.unique(X[i])) == N, "tie in pathway score %s" % pws[i]

say("input: 20 display gene sets x 11 PD donors (SST scores, tie-free), 4 scales complete in all 11 donors")


# --------------------------------------------------------------- statistics --
def rank(v):
    return sst.rankdata(np.asarray(v, float))


def resid_maker(z):
    """M = I - E (E'E)^-1 E', E = [1, z]."""
    E = np.column_stack([np.ones(N), z])
    return np.eye(N) - E @ np.linalg.solve(E.T @ E, E.T)


ME = resid_maker(rank(edu))                                 # education residual maker
XR = np.vstack([rank(x) for x in X])                        # (20, 11) score ranks
XRc = XR - XR.mean(axis=1, keepdims=True)                   # centred ranks (no covariate)
XA = XR @ ME                                                # education-residualised score ranks


def raw_rho(x, y):
    return float(sst.spearmanr(x, y).statistic)


def part_rho_from(ax, ay):
    return float(ax @ ay / math.sqrt((ax @ ax) * (ay @ ay)))


def partial_spearman(x, y, z):
    """Partial Spearman of x and y given z (rank residuals on [1, rank(z)])."""
    rx, ry, rz = rank(x), rank(y), rank(z)
    E = np.column_stack([np.ones(N), rz])
    M = np.eye(N) - E @ np.linalg.solve(E.T @ E, E.T)
    return part_rho_from(M @ rx, M @ ry)


def all_perms(n):
    P = np.zeros((1, 0), dtype=np.int8)
    for k in range(n):
        m = P.shape[0]
        Q = np.empty((m * (k + 1), k + 1), dtype=np.int8)
        for pos in range(k + 1):
            blk = Q[pos * m:(pos + 1) * m]
            blk[:, :pos] = P[:, :pos]
            blk[:, pos] = k
            blk[:, pos + 1:] = P[:, pos:]
        P = Q
    return P


def null_counts(combos, chunk=CHUNK):
    """Counts over all n! permutations of |rho_pi| >= |rho_obs| - 1e-12, per combo (A, M, ry, rho_obs)."""
    n = N
    P10 = all_perms(n - 1)
    cnt = np.zeros((len(combos), combos[0][0].shape[0]), dtype=np.int64)
    for f in range(n):
        others = np.array([v for v in range(n) if v != f], dtype=np.int8)
        Pi = np.concatenate([np.full((P10.shape[0], 1), f, dtype=np.int8), others[P10]], axis=1)
        assert Pi.shape[0] == math.factorial(n - 1)
        for s in range(0, Pi.shape[0], chunk):
            idx = Pi[s:s + chunk]
            for ci, (A, M, ry, rho_obs) in enumerate(combos):
                Yp = ry[idx].astype(np.float64)
                if M is None:
                    yc = ry - ry.mean()
                    q = np.full(idx.shape[0], float(yc @ yc))
                else:
                    YpM = Yp @ M
                    q = np.einsum("ij,ij->i", YpM, Yp)
                na = np.sqrt((A * A).sum(axis=1))
                num = Yp @ A.T
                thr = (np.abs(rho_obs) - TOL) * na * np.sqrt(q)[:, None]
                cnt[ci] += (np.abs(num) >= thr).sum(axis=0)
    return cnt


# observed statistics
RHO = np.full((len(pws), len(SCALES)), np.nan)
RHO_PAR_MOCA = np.full(len(pws), np.nan)
d_par = 0.0
for j, s in enumerate(SCALES):
    for i in range(len(pws)):
        RHO[i, j] = raw_rho(X[i], Y[s])
for i in range(len(pws)):
    RHO_PAR_MOCA[i] = part_rho_from(XA[i], ME @ rank(Y["moca"]))
    chk = partial_spearman(X[i], Y["moca"], edu)
    d_par = max(d_par, abs(chk - RHO_PAR_MOCA[i]))
    assert abs(chk - RHO_PAR_MOCA[i]) <= 1e-12, (pws[i], chk, RHO_PAR_MOCA[i])
say("check: the education-adjusted (partial) rho of the 20 MoCA cells agrees between the projection form and the")
say("       residual-lm form (max |diff| %.1e); Spearman rho(education, MoCA) = %.3f, P = %.2e"
    % (d_par, raw_rho(edu, Y["moca"]), float(sst.spearmanr(edu, Y["moca"]).pvalue)))

t0 = time.time()
combos = []
for j, s in enumerate(SCALES):
    ry = rank(Y[s])
    if s == "moca":
        combos.append((XA, ME, ry, RHO_PAR_MOCA))           # partial (education-adjusted)
    combos.append((XRc, None, ry, RHO[:, j]))                # raw
cnt = null_counts(combos)
say("enumeration: %d permutation passes in %.0f s" % (len(combos), time.time() - t0))

RAW_CNT = np.zeros((len(pws), len(SCALES)), dtype=np.int64)
c = 0
for j, s in enumerate(SCALES):
    if s == "moca":
        PAR_CNT = cnt[c]
        c += 1
    RAW_CNT[:, j] = cnt[c]
    c += 1
P_RAW = RAW_CNT / float(NFACT)
P_PAR = PAR_CNT / float(NFACT)


# ------------------------------------------------------------------- BH ------
def bh(p):
    p = np.asarray(p, float)
    m = len(p)
    o = np.argsort(p, kind="mergesort")
    q = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]
    out = np.empty(m)
    out[o] = np.minimum(q, 1.0)
    return out


P_grid = P_RAW.copy()
P_grid[:, SCALES.index("moca")] = P_PAR
RHO_grid = RHO.copy()
RHO_grid[:, SCALES.index("moca")] = RHO_PAR_MOCA
q_grid = bh(P_grid.ravel()).reshape(P_grid.shape)
assert float(np.abs(q_grid.ravel() - sst.false_discovery_control(P_grid.ravel(), method="bh")).max()) <= 1e-12
q_within = np.vstack([bh(r) for r in P_grid])


# ------------------------------------------------- bootstrap CI (MoCA only) --
rng = np.random.default_rng(SEED)
BOOT = np.zeros((N_BOOT, len(pws)), dtype=np.float32)
for b in range(N_BOOT):
    idx = rng.integers(0, N, N)
    for i in range(len(pws)):
        BOOT[b, i] = partial_spearman(X[i, idx], Y["moca"][idx], edu[idx])
ci_lo = np.percentile(BOOT, 2.5, axis=0)
ci_hi = np.percentile(BOOT, 97.5, axis=0)


# ----------------------------------------------------------------- output ----
rows = []
for i, p in enumerate(pws):
    for j, s in enumerate(SCALES):
        moca = s == "moca"
        rows.append(dict(
            pathway=p, pathway_label=labels[i], database=meta.loc[i, "database"],
            scale=s, n_pd=N,
            rho_unadjusted=round(float(RHO[i, j]), 10), p_exact_unadjusted=float(P_RAW[i, j]),
            n_two_sided_unadjusted=int(RAW_CNT[i, j]),
            rho=round(float(RHO_grid[i, j]), 10), p_exact=float(P_grid[i, j]),
            n_two_sided=int(PAR_CNT[i] if moca else RAW_CNT[i, j]),
            padj=float(q_grid[i, j]), padj_within_pathway=float(q_within[i, j]),
            rho_partial_edu=round(float(RHO_PAR_MOCA[i]), 10) if moca else np.nan,
            p_exact_partial_edu=float(P_PAR[i]) if moca else np.nan,
            ci95_boot_low_partial=float(ci_lo[i]) if moca else np.nan,
            ci95_boot_high_partial=float(ci_hi[i]) if moca else np.nan,
            sig=bool(q_grid[i, j] < 0.05)))
tab = pd.DataFrame(rows)
assert len(tab) == 80 and int(tab.sig.sum()) == int((q_grid < 0.05).sum())
tab.to_csv(os.path.join(outd, "pathway_clinical_grid.csv"), index=False, encoding="utf-8")

pts = pd.DataFrame({"donor_label": PD,
                    "UPDRS_III_OFF": Y["updrs3_off"], "MoCA": Y["moca"], "education_years": edu,
                    "score_MITF": X[pws.index([p for p in pws if "MITF" in p][0])],
                    "score_oxstress": X[pws.index([p for p in pws if "OXIDATIVE_STRESS" in p][0])]})
pts.to_csv(os.path.join(outd, "pathway_updrs_points.csv"), index=False, encoding="utf-8")

say("")
say("==== RESULT ====")
say("BH over the 80 cells of the grid (60 unadjusted + 20 education-adjusted P values): %d of 80 significant"
    % int((q_grid < 0.05).sum()))
for i, p in enumerate(pws):
    for j, s in enumerate(SCALES):
        if q_grid[i, j] < 0.05:
            say("  * %-45s x %-16s rho %+.3f  P %.7f  adjusted P %.4f" % (labels[i][:45], s, RHO_grid[i, j], P_grid[i, j], q_grid[i, j]))
say("")
say("MoCA column: unadjusted -> education-adjusted")
say("  %-50s %8s %8s %10s %10s %8s %8s" % ("pathway", "rho_raw", "rho_adj", "P_raw", "P_adj", "q_adj", "nominal"))
n_nom = 0
for i, p in enumerate(pws):
    j = SCALES.index("moca")
    flag = "P<0.05" if P_PAR[i] < 0.05 else ""
    n_nom += int(P_PAR[i] < 0.05)
    say("  %-50s %+8.3f %+8.3f %10.5f %10.5f %8.4f %8s  CI95 %.2f to %.2f"
        % (labels[i][:50], RHO[i, j], RHO_PAR_MOCA[i], P_RAW[i, j], P_PAR[i], q_grid[i, j], flag, ci_lo[i], ci_hi[i]))
say("  cells with nominal P < 0.05 after education adjustment: %d of 20 (before: %d of 20)"
    % (n_nom, int((P_RAW[:, 2] < 0.05).sum())))
say("  smallest education-adjusted P: %.5f (%s), adjusted P %.3f"
    % (float(P_PAR.min()), labels[int(P_PAR.argmin())], float(q_grid[:, 2].min())))
say("  sign of rho changed after adjustment in %d of 20 pathways" % int((np.sign(RHO[:, 2]) != np.sign(RHO_PAR_MOCA)).sum()))
say("")
say("counts behind the exact P values (MoCA, education-adjusted): %s" % ", ".join("%s=%d" % (labels[i][:18], PAR_CNT[i]) for i in range(len(pws))))
say("within-pathway BH (4 scales) of the grid: %d of 80 significant" % int((q_within < 0.05).sum()))
say("bootstrap CI: percentile, %d resamples, seed %d, partial Spearman recomputed on midranks" % (N_BOOT, SEED))
open(os.path.join(outd, "pathway_clinical_summary.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
