from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
from math import erf, sqrt

import argparse

DATA = Path("data/extracted")
CORE = DATA / "core"
ANALYSIS = DATA / "analysis"
OUT = Path("outputs")

SIGNATURES = {
    "TB_Control_10gene": {"ANKRD22": 1, "SERPING1": 1, "LHFPL2": 1, "BATF2": 1, "MYOF": 1, "C2": 1, "DUSP3": 1, "CD274": 1, "GBP5": 1, "GBP6": 1},
    "TB_LTBI_10gene": {"FCGR1A": 1, "SMARCD3": 1, "GBP5": 1, "FCGR1BP": 1, "ID3": -1, "VAMP5": 1, "DUSP3": 1, "ANKRD22": 1, "GBP1": 1, "CXCR5": -1},
    "LTBI_Control_10gene": {"HAGH": 1, "CNOT4": 1, "ING2": -1, "UCN": -1, "LRRFIP1": 1, "NDUFS3": -1, "ITPA": -1, "NDUFAB1": -1, "VDAC1": -1, "PRKAA1": 1},
    "TB_3gene": {"ANKRD22": 1, "DUSP3": 1, "GBP5": 1},
}

def read_expr_selected(path, genes):
    expr = pd.read_csv(path, sep="\t", index_col=0)
    present = [g for g in genes if g in expr.index]
    missing = [g for g in genes if g not in expr.index]
    if not present:
        raise ValueError(f"No signature genes found in {path}")
    sub = expr.loc[present].apply(pd.to_numeric, errors="coerce")
    sub.attrs["missing_genes"] = missing
    return sub

def read_pheno(path):
    pheno = pd.read_csv(path, sep="\t")
    if list(pheno.columns[:2]) != ["SampleID", "Phenotype"]:
        pheno = pd.read_csv(path, sep="\t", header=None, names=["SampleID", "Phenotype"])
    return pheno[["SampleID", "Phenotype"]].dropna()

def score_signature(expr, signature):
    scores = pd.Series(0.0, index=expr.columns)
    for gene, direction in signature.items():
        if gene in expr.index:
            scores += direction * expr.loc[gene]
    return scores

def bootstrap_auc_ci(y, score, n_boot=5000, seed=42):
    rng = np.random.default_rng(seed)
    aucs = []
    n = len(y)
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        if len(np.unique(y[idx])) >= 2:
            aucs.append(roc_auc_score(y[idx], score[idx]))
    return tuple(np.percentile(aucs, [2.5, 97.5]).astype(float))

def roc_eval(name, expr_path, pheno_path, signature_name, positive_label):
    signature = SIGNATURES[signature_name]
    expr = read_expr_selected(expr_path, list(signature))
    pheno = read_pheno(pheno_path)
    score = score_signature(expr, signature)
    df = pheno[pheno["SampleID"].isin(score.index)].copy()
    df["score"] = df["SampleID"].map(score)
    df = df.dropna(subset=["score"])
    df["label"] = (df["Phenotype"] == positive_label).astype(int)
    y = df["label"].to_numpy()
    s = df["score"].to_numpy()
    auc = float(roc_auc_score(y, s))
    ci_low, ci_high = bootstrap_auc_ci(y, s)
    fpr, tpr, _ = roc_curve(y, s)
    pd.DataFrame({"fpr": fpr, "tpr": tpr}).to_csv(OUT / f"{name}_roc_points.csv", index=False)
    df.to_csv(OUT / f"{name}_sample_scores.csv", index=False)
    return {"analysis": name, "signature": signature_name, "positive_label": positive_label, "n": int(len(df)), "n_positive": int(df["label"].sum()), "n_negative": int((1 - df["label"]).sum()), "auc": auc, "ci_low": ci_low, "ci_high": ci_high, "missing_genes": ",".join(expr.attrs.get("missing_genes", []))}

def roc_auc_score(y, score):
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    pos = score[y == 1]
    neg = score[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        raise ValueError("AUC requires both classes")
    vals = np.concatenate([pos, neg])
    order = np.argsort(vals, kind="mergesort")
    ranks = np.empty(len(vals), dtype=float)
    ranks[order] = np.arange(1, len(vals) + 1)
    # average ranks for ties
    unique_vals, inverse, counts = np.unique(vals, return_inverse=True, return_counts=True)
    for k, c in enumerate(counts):
        if c > 1:
            idx = np.where(inverse == k)[0]
            ranks[idx] = ranks[idx].mean()
    rank_sum_pos = ranks[:len(pos)].sum()
    return float((rank_sum_pos - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))

def roc_curve(y, score):
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    order = np.argsort(-score)
    y_sorted = y[order]
    score_sorted = score[order]
    P = np.sum(y == 1)
    N = np.sum(y == 0)
    tps = [0]
    fps = [0]
    thresholds = [np.inf]
    tp = 0
    fp = 0
    last = None
    for yi, si in zip(y_sorted, score_sorted):
        if last is not None and si != last:
            tps.append(tp)
            fps.append(fp)
            thresholds.append(last)
        if yi == 1:
            tp += 1
        else:
            fp += 1
        last = si
    tps.append(tp)
    fps.append(fp)
    thresholds.append(last if last is not None else -np.inf)
    return np.asarray(fps) / N, np.asarray(tps) / P, np.asarray(thresholds)

def wilcoxon_pvalue(x, y):
    """Two-sided exact signed-rank P value for nonzero, untied absolute differences."""
    d = np.asarray(y, dtype=float) - np.asarray(x, dtype=float)
    d = d[~np.isclose(d, 0)]
    n = len(d)
    if n == 0:
        return 1.0
    if len(np.unique(np.abs(d))) != n:
        raise ValueError("Exact implementation requires untied absolute paired differences")
    order = np.argsort(np.abs(d))
    ranks = np.empty(n, dtype=int)
    ranks[order] = np.arange(1, n + 1)
    w_pos = int(ranks[d > 0].sum())
    total = n * (n + 1) // 2
    counts = np.zeros(total + 1, dtype=np.int64)
    counts[0] = 1
    current = 0
    for rank in range(1, n + 1):
        counts[rank:current + rank + 1] += counts[:current + 1]
        current += rank
    lower = counts[:w_pos + 1].sum()
    upper = counts[w_pos:].sum()
    return float(min(1.0, 2.0 * min(lower, upper) / (2 ** n)))

def holm_adjust(p_values):
    p_values = np.asarray(p_values, dtype=float)
    order = np.argsort(p_values)
    adjusted_sorted = np.zeros(len(p_values), dtype=float)
    running = 0.0
    for position, idx in enumerate(order):
        running = max(running, min(1.0, (len(p_values) - position) * p_values[idx]))
        adjusted_sorted[position] = running
    adjusted = np.zeros(len(p_values), dtype=float)
    for position, idx in enumerate(order):
        adjusted[idx] = adjusted_sorted[position]
    return adjusted

def parse_gse62147_treatment():
    base = ANALYSIS / "2.get-geodata" / "new_data" / "GSE62147"
    pheno = pd.read_csv(base / "GSE62147_series_matrix.pheno.txt", sep="\t")
    out = pd.DataFrame({"SampleID": pheno["!Sample_geo_accession_30"], "title": pheno["!Sample_title_29"]})
    out["patient_id"] = out["title"].str.extract(r"^(Maf\d+|Mtb\d+)")
    out["time"] = out["title"].str.extract(r"_(recruit|post)$")[0].map({"recruit": "baseline", "post": "post_6m"})
    return out.dropna()

def parse_gse40553_treatment():
    base = ANALYSIS / "2.get-geodata" / "new_data" / "GSE40553"
    pheno = pd.read_csv(base / "GSE40553_series_matrix.pheno.txt", sep="\t")
    out = pd.DataFrame({"SampleID": pheno["!Sample_geo_accession_31"], "title": pheno["!Sample_title_30"], "disease": pheno["!Sample_characteristics_ch1_39"], "time_raw": pheno["!Sample_characteristics_ch1_40"]})
    out = out[out["disease"].str.contains("PTB", na=False)].copy()
    out["patient_id"] = out["title"].str.extract(r"\[(\d+)/")[0].fillna(out["title"].str.extract(r"^(\d+)-")[0])
    out["month"] = out["time_raw"].str.extract(r"months\):\s*([0-9.]+)")[0].astype(float)
    return out.dropna(subset=["patient_id", "month"])

def treatment_eval(dataset, expr_path, meta, signature_name):
    signature = SIGNATURES[signature_name]
    expr = read_expr_selected(expr_path, list(signature))
    score = score_signature(expr, signature)
    df = meta[meta["SampleID"].isin(score.index)].copy()
    df["score"] = df["SampleID"].map(score)
    rows = []
    if dataset == "GSE62147":
        wide = df.pivot_table(index="patient_id", columns="time", values="score", aggfunc="mean")
        paired = wide.dropna(subset=["baseline", "post_6m"])
        pvalue = wilcoxon_pvalue(paired["baseline"], paired["post_6m"])
        rows.append(["GSE62147", "baseline_vs_post_6m", len(paired), paired["baseline"].median(), paired["post_6m"].median(), (paired["post_6m"] - paired["baseline"]).median(), pvalue, ",".join(expr.attrs.get("missing_genes", []))])
    else:
        wide = df.pivot_table(index="patient_id", columns="month", values="score", aggfunc="mean")
        for month in [0.5, 2.0, 6.0, 12.0]:
            if 0.0 in wide.columns and month in wide.columns:
                paired = wide[[0.0, month]].dropna()
                if len(paired) >= 3:
                    pvalue = wilcoxon_pvalue(paired[0.0], paired[month])
                    rows.append(["GSE40553", f"baseline_vs_{month:g}m", len(paired), paired[0.0].median(), paired[month].median(), (paired[month] - paired[0.0]).median(), pvalue, ",".join(expr.attrs.get("missing_genes", []))])
    df.to_csv(OUT / f"{dataset}_{signature_name}_treatment_sample_scores.csv", index=False)
    return pd.DataFrame(rows, columns=["dataset", "comparison", "n_pairs", "baseline_median", "followup_median", "median_change_followup_minus_baseline", "exact_two_sided_p", "missing_genes"])

def main():
    roc_rows = [
        roc_eval("TB_vs_Control_10gene_fixed_score", CORE / "COCONUT_1.TB.vs.Control" / "all_merge_expr.txt", CORE / "COCONUT_1.TB.vs.Control" / "TB_Control.pheno", "TB_Control_10gene", "TB"),
        roc_eval("TB_vs_LTBI_10gene_fixed_score", CORE / "COCONUT_2.TB.vs.LTBI" / "all_merge_expr.txt", CORE / "COCONUT_2.TB.vs.LTBI" / "TB_LTBI.pheno", "TB_LTBI_10gene", "TB"),
        roc_eval("LTBI_vs_Control_10gene_fixed_score", CORE / "COCONUT_3.LTBI.vs.Control" / "all_merge_expr.txt", CORE / "COCONUT_3.LTBI.vs.Control" / "LTBI_Control.pheno", "LTBI_Control_10gene", "LTBI"),
        roc_eval("TB_vs_Control_3gene_fixed_score", CORE / "COCONUT_1.TB.vs.Control" / "all_merge_expr.txt", CORE / "COCONUT_1.TB.vs.Control" / "TB_Control.pheno", "TB_3gene", "TB"),
        roc_eval("TB_vs_LTBI_3gene_fixed_score", CORE / "COCONUT_2.TB.vs.LTBI" / "all_merge_expr.txt", CORE / "COCONUT_2.TB.vs.LTBI" / "TB_LTBI.pheno", "TB_3gene", "TB"),
    ]
    roc_df = pd.DataFrame(roc_rows)
    roc_df.to_csv(OUT / "locked_signature_roc_auc_ci.csv", index=False)
    treatment = pd.concat([
        treatment_eval("GSE62147", ANALYSIS / "2.get-geodata" / "new_data" / "GSE62147" / "GSE62147_gene_expression.txt", parse_gse62147_treatment(), "TB_3gene"),
        treatment_eval("GSE40553", ANALYSIS / "2.get-geodata" / "new_data" / "GSE40553" / "GSE40553_split_gene_matrix.txt", parse_gse40553_treatment(), "TB_3gene"),
    ], ignore_index=True)
    treatment["holm_adjusted_p_within_GSE40553"] = np.nan
    mask = treatment["dataset"].eq("GSE40553")
    treatment.loc[mask, "holm_adjusted_p_within_GSE40553"] = holm_adjust(
        treatment.loc[mask, "exact_two_sided_p"].to_numpy()
    )
    treatment.to_csv(OUT / "treatment_paired_wilcoxon_3gene_score.csv", index=False)

def configure():
    global DATA, CORE, ANALYSIS, OUT
    parser = argparse.ArgumentParser(description="Fixed gene-score evaluation on processed matrices.")
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    DATA = args.data_root.resolve()
    CORE, ANALYSIS = DATA / "core", DATA / "analysis"
    OUT = args.output_dir.resolve()
    if not DATA.is_dir():
        parser.error("Input data directory does not exist.")
    if OUT == DATA or OUT in DATA.parents or DATA in OUT.parents:
        parser.error("Output must be separate from the input data tree.")
    if OUT.exists() and any(OUT.iterdir()):
        parser.error("Output directory must be empty.")
    OUT.mkdir(parents=True, exist_ok=True)


if __name__ == "__main__":
    configure()
    main()
