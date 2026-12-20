"""Helpers shared by the analysis scripts: gene look-up, statistics and plots."""
import re

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import f_oneway, kruskal, levene, mannwhitneyu

CBAR_LABEL = "log-norm expression"


# ============================================================
# GENERAL
# ============================================================

def banner(text):
    print("\n" + "=" * 62)
    print("  {}".format(text))
    print("=" * 62)


def check_normalization(adata):
    """Guess the state of adata.X from a 100 x 100 block.

    Returns 'counts' (integers), 'lognorm' (floats < 20), 'other' or 'unknown'.
    """
    X = adata.X[:100, :100]
    if sp.issparse(X):
        X = X.toarray()
    nz = np.asarray(X).ravel()
    nz = nz[nz > 0]
    if nz.size == 0:
        return "unknown"
    if np.allclose(nz, nz.astype(int)):
        return "counts"
    return "lognorm" if float(nz.max()) < 20 else "other"


def check_raw(adata):
    if adata.raw is None:
        raise ValueError(
            "adata.raw is None. The full log-normalised matrix must be stored in "
            ".raw before HVG subsetting; re-run the preprocessing step."
        )


def resolve_genes(adata, requested, use_raw=True):
    """Case-insensitive gene look-up; returns names as stored in the object."""
    if use_raw:
        check_raw(adata)
        names = adata.raw.var_names
    else:
        names = adata.var_names
    upper = {g.upper(): g for g in names}
    found = [upper[g.upper()] for g in requested if g.upper() in upper]
    missing = [g for g in requested if g.upper() not in upper]
    if missing:
        print("  WARNING -- genes not found: {}".format(missing))
    print("  Resolved: {}".format(found))
    return found


def extract_expression(adata, gene, use_raw=True):
    """Expression of one gene as a pd.Series indexed by obs_names."""
    src = adata.raw if use_raw else adata
    if use_raw:
        check_raw(adata)
    col = src.X[:, src.var_names.get_loc(gene)]
    if sp.issparse(col):
        col = col.toarray()
    return pd.Series(np.asarray(col).ravel(), index=adata.obs_names)


def subset_celltype(adata, key, label):
    if key not in adata.obs.columns:
        raise ValueError("Column '{}' not in adata.obs. Available: {}".format(
            key, list(adata.obs.columns)))
    sub = adata[adata.obs[key] == label].copy()
    print("\n{} cells: {:,} / {:,}  ({:.1f}%)".format(
        label, sub.n_obs, adata.n_obs, 100 * sub.n_obs / adata.n_obs))
    if sub.n_obs == 0:
        raise ValueError("No cells with {} == '{}'. Available: {}".format(
            key, label, adata.obs[key].unique().tolist()))
    return sub


# ============================================================
# STATISTICS
# ============================================================

def stars_for_p(p):
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def bh_adjust(pvals):
    """Benjamini-Hochberg adjusted p-values, in input order."""
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    if n == 0:
        return pvals
    order = np.argsort(pvals)
    adj = pvals[order] * n / (np.arange(n) + 1)
    adj = np.clip(np.minimum.accumulate(adj[::-1])[::-1], 0, 1)
    out = np.empty(n)
    out[order] = adj
    return out


def compute_stats(groups, data_by_group, gene, group_label):
    """Descriptive statistics per group."""
    rows = []
    for g in groups:
        vals = np.asarray(data_by_group[g])
        if vals.size == 0:
            continue
        rows.append({
            group_label: g,
            "gene": gene,
            "n_cells": int(vals.size),
            "mean": float(np.mean(vals)),
            "median": float(np.median(vals)),
            "std": float(np.std(vals)),
            "min": float(np.min(vals)),
            "max": float(np.max(vals)),
            "q25": float(np.percentile(vals, 25)),
            "q75": float(np.percentile(vals, 75)),
            "frac_expressing": float((vals > 0).mean()),
        })
    return pd.DataFrame(rows)


def test_interpatient_variation(samples, data_by_group, gene, min_cells, extra=None):
    """Kruskal-Wallis and one-way ANOVA across samples, with effect sizes.

    H0: all samples draw from the same expression distribution. The effect
    sizes (epsilon^2, eta^2: share of variance explained by sample identity)
    are the interpretable quantities; with thousands of cells any real
    difference gives p ~ 0. Cells are treated as independent observations, so
    this describes the cohort, not patients in general. Levene's test checks
    whether the spread also differs between samples.
    """
    groups = [np.asarray(data_by_group[s], dtype=float) for s in samples]
    k = len(groups)
    n = int(sum(g.size for g in groups))
    row = {"gene": gene, "min_cells": min_cells, **(extra or {}),
           "n_samples": k, "n_cells": n}

    if k < 2:
        print("    Only {} sample(s) -- no across-sample test possible.".format(k))
        return row
    grand = np.concatenate(groups)
    if np.allclose(grand, grand[0]):
        print("    {} is constant across all cells -- test undefined.".format(gene))
        return row

    H, p_kw = kruskal(*groups)
    eps2 = (H - k + 1) / (n - k)

    F, p_anova = f_oneway(*groups)
    gm = grand.mean()
    ss_between = float(sum(g.size * (g.mean() - gm) ** 2 for g in groups))
    ss_total = float(((grand - gm) ** 2).sum())
    eta2 = ss_between / ss_total if ss_total > 0 else np.nan

    try:
        W, p_lev = levene(*groups, center="median")
    except Exception:
        W, p_lev = np.nan, np.nan

    frac = np.array([float((g > 0).mean()) for g in groups])
    row.update({
        "kruskal_H": float(H), "kruskal_p": float(p_kw), "epsilon_sq": float(eps2),
        "anova_F": float(F), "anova_p": float(p_anova), "eta_sq": float(eta2),
        "levene_W": float(W), "levene_p": float(p_lev),
        "frac_expressing_min": float(frac.min()),
        "frac_expressing_max": float(frac.max()),
        "frac_expressing_mean": float(frac.mean()),
    })
    print("    Kruskal-Wallis : H = {:.1f}, p = {:.3e}, epsilon^2 = {:.3f}".format(H, p_kw, eps2))
    print("    One-way ANOVA  : F = {:.1f}, p = {:.3e}, eta^2 = {:.3f}".format(F, p_anova, eta2))
    print("    Levene (spread): W = {:.1f}, p = {:.3e}".format(W, p_lev))
    print("    Expressing cells per sample: {:.1%} - {:.1%} (mean {:.1%})".format(
        frac.min(), frac.max(), frac.mean()))
    return row


def interpatient_annotation(row):
    """Statistics box for per-sample figures; None if no test was run."""
    if "kruskal_p" not in row:
        return None

    def _p(p):
        return "p < 1e-300" if p == 0 else "p = {:.1e}".format(p)

    return ("Kruskal-Wallis {}, $\\epsilon^2$ = {:.2f}\n"
            "ANOVA {}, $\\eta^2$ = {:.2f}\n"
            "n = {:,} cells, {} samples").format(
        _p(row["kruskal_p"]), row["epsilon_sq"],
        _p(row["anova_p"]), row["eta_sq"],
        row["n_cells"], row["n_samples"])


# ============================================================
# VIOLIN PLOTS
# ============================================================

def violin_with_bracket(ax, data_a, data_b, labels, colors, ylabel, title, sig=None):
    """Two violins (IQR bar + white median dot) with a significance bracket.

    The bracket shows `sig` if given (e.g. from BH-adjusted p-values), else the
    stars of a two-sided Mann-Whitney U test. Returns (raw p, shown label).
    """
    ax.grid(False)  # scanpy's figure params switch the grid on
    ax.set_facecolor("white")

    parts = ax.violinplot([data_a, data_b], positions=[0, 1],
                          showmedians=False, showextrema=False, widths=0.7)
    for pc, col in zip(parts["bodies"], colors):
        pc.set_facecolor(col)
        pc.set_edgecolor("black")
        pc.set_linewidth(0.6)
        pc.set_alpha(0.82)
        pc.set_zorder(2)

    for pos, vals in zip([0, 1], [data_a, data_b]):
        q1, med, q3 = np.percentile(vals, [25, 50, 75])
        ax.vlines(pos, q1, q3, color="black", linewidth=4, zorder=4)
        ax.scatter(pos, med, color="white", s=22, zorder=5)
        if len(vals) <= 300:  # show individual cells only for small groups
            jitter = np.random.default_rng(0).normal(pos, 0.04, size=len(vals))
            ax.scatter(jitter, vals, s=4, color="black", alpha=0.25, zorder=3)

    ax.set_xticks([0, 1])
    ax.set_xticklabels(labels, fontsize=10)
    ax.set_ylabel(ylabel, fontsize=10)
    ax.set_title(title, fontsize=11, fontweight="bold", pad=22)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    _, p = mannwhitneyu(data_a, data_b, alternative="two-sided")
    if sig is None:
        sig = stars_for_p(p)

    y_min = min(np.min(data_a), np.min(data_b))
    y_max = max(np.max(data_a), np.max(data_b))
    y_range = (y_max - y_min) + 1e-9
    bracket_y = y_max + 0.18 * y_range
    tick_h = 0.04 * y_range
    ax.plot([0, 0, 1, 1], [bracket_y, bracket_y + tick_h, bracket_y + tick_h, bracket_y],
            color="black", linewidth=1.2, zorder=5)
    ax.text(0.5, bracket_y + tick_h * 1.3, sig, ha="center", va="bottom", fontsize=12, zorder=5)
    ax.set_ylim(bottom=y_min - 0.08 * y_range, top=bracket_y + tick_h * 5)
    return float(p), sig


def compare_two_groups(data, labels, colors, outdir, file_prefix, stats_name,
                       group_names, combined=True, ylabel="{gene} expression (log-norm)"):
    """Pooled two-group comparison per gene (e.g. endothelial vs mural cells).

    data: {gene: (values_a, values_b)}. Two-sided Mann-Whitney U per gene,
    BH-adjusted across the genes; the bracket shows the adjusted significance.
    Writes <file_prefix>_<gene>.png per gene, <file_prefix>_combined.png and a
    stats table. Returns the stats as a DataFrame.
    """
    genes = list(data)
    for gene, (a, b) in data.items():
        if len(a) == 0 or len(b) == 0:
            raise ValueError("No cells in group {} for {} ({} vs {} cells); check the "
                             "cell-type annotation.".format(
                                 group_names[0] if len(a) == 0 else group_names[1],
                                 gene, len(a), len(b)))
    raw_p =[float(mannwhitneyu(a, b, alternative="two-sided")[1]) for a, b in data.values()]
    adj_p = bh_adjust(raw_p)
    sig = {g: stars_for_p(q) for g, q in zip(genes, adj_p)}
    na, nb = group_names

    rows = []
    for gene, p, q in zip(genes, raw_p, adj_p):
        a, b = data[gene]
        fig, ax = plt.subplots(figsize=(3.0, 4.5))
        violin_with_bracket(ax, a, b, labels, colors, ylabel.format(gene=gene), gene, sig=sig[gene])
        plt.tight_layout()
        out = outdir / "{}_{}.png".format(file_prefix, gene)
        fig.savefig(out, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print("  [{}] Mann-Whitney U p = {:.3e}, BH p = {:.3e} ({}) -> {}".format(
            gene, p, q, sig[gene], out.name))
        rows.append({
            "gene": gene,
            "n_" + na: len(a), "n_" + nb: len(b),
            "mean_" + na: float(np.mean(a)), "mean_" + nb: float(np.mean(b)),
            "median_" + na: float(np.median(a)), "median_" + nb: float(np.median(b)),
            "mannwhitney_p": p, "bh_adjusted_p": float(q), "significance": sig[gene],
        })

    if combined and len(genes) >= 2:
        fig, axes = plt.subplots(1, len(genes), figsize=(3.0 * len(genes), 4.5))
        for ax, gene in zip(axes, genes):
            a, b = data[gene]
            violin_with_bracket(ax, a, b, labels, colors, ylabel.format(gene=gene), gene,
                                sig=sig[gene])
        plt.tight_layout()
        fig.savefig(outdir / "{}_combined.png".format(file_prefix), dpi=150, bbox_inches="tight")
        plt.close(fig)

    stats = pd.DataFrame(rows)
    stats.to_csv(outdir / stats_name, sep="\t", index=False, float_format="%.4e")
    print("\n" + stats.to_string(index=False))
    return stats


def draw_violin_jitter(ax, groups, data_by_group, colors, title, ylabel,
                       annotation=None, headroom=0.0):
    """One violin per group with all cells jittered on top and a median line."""
    ax.set_facecolor("white")
    ax.grid(False)
    n = len(groups)
    positions = list(range(n))

    parts = ax.violinplot([data_by_group[g] for g in groups], positions=positions,
                          showmedians=False, showextrema=False, widths=0.72)
    for pc, col in zip(parts["bodies"], colors):
        pc.set_facecolor(col)
        pc.set_edgecolor("black")
        pc.set_linewidth(0.6)
        pc.set_alpha(0.35)  # light fill so the points stay readable
        pc.set_zorder(2)

    for pos, g, col in zip(positions, groups, colors):
        vals = np.asarray(data_by_group[g])
        if vals.size == 0:
            continue
        rng = np.random.default_rng(3000 + pos)
        jitter = rng.uniform(-0.28, 0.28, size=vals.size)
        ax.scatter(pos + jitter, vals, s=8, color=col, alpha=0.75, edgecolor="none", zorder=4)
        ax.hlines(float(np.median(vals)), pos - 0.20, pos + 0.20,
                  colors="black", linewidths=2.0, zorder=5)

    ax.set_xticks(positions)
    ax.set_xticklabels(groups, rotation=45, ha="right", rotation_mode="default", fontsize=9)
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylabel(ylabel, fontsize=10)
    ax.set_title(title, fontsize=11, fontweight="bold", pad=10)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    if annotation:
        if headroom:
            y0, y1 = ax.get_ylim()
            ax.set_ylim(y0, y1 + headroom * (y1 - y0))
        ax.text(0.985, 0.97, annotation, transform=ax.transAxes, ha="right", va="top",
                fontsize=7.5, linespacing=1.35,
                bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                          edgecolor="0.75", linewidth=0.6, alpha=0.9),
                zorder=6)


def save_violin_jitter(groups, data_by_group, colors, title, ylabel, out_file,
                       width_per_group=0.4, min_width=3.0, height=3.5,
                       annotation=None, headroom=0.0):
    fig_w = max(min_width, len(groups) * width_per_group + 2.0)
    fig, ax = plt.subplots(figsize=(fig_w, height))
    draw_violin_jitter(ax, groups, data_by_group, colors, title, ylabel,
                       annotation=annotation, headroom=headroom)
    plt.tight_layout()
    fig.savefig(out_file, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("  Saved: {}".format(out_file.name))


# ============================================================
# UMAPS
# ============================================================

def fig_of(ret):
    """The Figure behind whatever a scanpy plotting call returned."""
    for obj in np.atleast_1d(ret).ravel():
        if hasattr(obj, "get_figure"):
            return obj.get_figure()
    return plt.gcf()


def save_fig(fig, outdir, name, formats=("png", "pdf"), dpi=300):
    for ext in formats:
        path = outdir / "{}.{}".format(name, ext)
        fig.savefig(path, dpi=dpi, bbox_inches="tight")
        print("  -> {}".format(path))
    plt.close(fig)


def label_colorbars(ret, label=CBAR_LABEL):
    fig = fig_of(ret)
    labelled = False
    for ax in np.atleast_1d(ret).ravel():
        for coll in getattr(ax, "collections", []):
            cb = getattr(coll, "colorbar", None)
            if cb is not None:
                cb.set_label(label, rotation=270, labelpad=18)
                labelled = True
    if not labelled:  # colorbar layout differs between scanpy versions
        for ax in fig.axes:
            if ax.get_label() == "<colorbar>":
                ax.set_ylabel(label, rotation=270, labelpad=18)


def expr_vmax(adata, gene, pct=99.0, use_raw=True):
    """Upper colour limit for a possibly very sparse gene.

    A percentile over all cells is 0 for markers of rare cell types, so the
    percentile is taken over expressing cells. None if the gene is never detected.
    """
    x = extract_expression(adata, gene, use_raw=use_raw).values
    nz = x[x > 0]
    if nz.size == 0:
        print("  {:<8} zero in all cells -- cannot plot.".format(gene))
        return None
    vmax = float(np.percentile(nz, pct))
    if not np.isfinite(vmax) or vmax <= 0:
        vmax = float(nz.max())
    print("  {:<8} expressed in {:>6.2f}% of cells | max {:.2f} | vmax {:.2f}".format(
        gene, 100 * nz.size / x.size, float(x.max()), vmax))
    return vmax


def safe_name(name):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name)).strip("_") or "panel"


def plot_marker_panel(adata, genes, outdir, name, use_raw=True, ncols=2,
                      cmap="inferno_r", violin_groupby=None, violin_name=None):
    """UMAP coloured by expression of each gene, one panel per gene.

    Optionally also writes a violin of the same genes per `violin_groupby`
    group. Returns the genes as resolved in the object.
    """
    found = resolve_genes(adata, genes, use_raw=use_raw)
    pairs = [(g, expr_vmax(adata, g, use_raw=use_raw)) for g in found]
    pairs = [(g, v) for g, v in pairs if v is not None]
    if not pairs:
        print("  Nothing to plot for {}.".format(name))
        return found
    genes_ok = [g for g, _ in pairs]

    axes = sc.pl.umap(
        adata, color=genes_ok, use_raw=use_raw, cmap=cmap, vmin=0,
        vmax=[v for _, v in pairs],
        sort_order=True,  # expressing cells on top
        ncols=min(ncols, len(genes_ok)), title=genes_ok, show=False,
    )
    label_colorbars(axes)
    save_fig(fig_of(axes), outdir, name)

    if violin_groupby is not None and violin_groupby in adata.obs.columns:
        vaxes = sc.pl.violin(adata, keys=genes_ok, groupby=violin_groupby,
                             use_raw=use_raw, rotation=90, show=False)
        save_fig(fig_of(vaxes), outdir, violin_name or name + "_violin")
    return found


def plot_coexpression_umap(adata, genes, outdir, name, use_raw=True,
                           groupby=None, color="#C2185B"):
    """Highlight cells that detect every gene in `genes` (expression > 0).

    Writes a UMAP with the co-expressing cells on top and, if `groupby` is
    given, a table with the number and fraction of such cells per group.
    """
    found = resolve_genes(adata, genes, use_raw=use_raw)
    if len(found) < len(genes):
        print("  Not all of {} found -- skipping co-expression UMAP.".format(genes))
        return None

    positive = np.ones(adata.n_obs, dtype=bool)
    for g in found:
        positive &= extract_expression(adata, g, use_raw=use_raw).values > 0
    label = "+/".join(found) + "+"
    key = "coexpr_" + "_".join(found)
    adata.obs[key] = pd.Categorical(np.where(positive, label, "other"),
                                    categories=["other", label])
    print("  {}: {:,} / {:,} cells ({:.1%})".format(
        label, int(positive.sum()), adata.n_obs, positive.mean()))

    ax = sc.pl.umap(adata, color=key, palette={"other": "#d9d9d9", label: color},
                    sort_order=True, title="{} cells".format(label), show=False)
    save_fig(fig_of(ax), outdir, name)

    if groupby is not None and groupby in adata.obs.columns:
        tab = (pd.DataFrame({groupby: adata.obs[groupby].astype(str).values, "pos": positive})
               .groupby(groupby)["pos"].agg(n_cells="size", n_positive="sum"))
        tab["frac_positive"] = tab["n_positive"] / tab["n_cells"]
        tab.to_csv(outdir / "{}_per_{}.tsv".format(name, safe_name(groupby)),
                   sep="\t", float_format="%.4f")
        print(tab.to_string())
    return key


# ============================================================
# BIERMANN SAMPLE IDS
# ============================================================

def add_biermann_sample_metadata(adata):
    """Parse obs['sample'] into clean_id (MBM01), sample_type (MBM/MPM) and pair_num.

    CD45-positive (immune-sorted) samples are removed.
    """
    raw_samples = adata.obs["sample"].astype(str)
    cd45pos = raw_samples.str.contains("CD45pos", case=False)
    if cd45pos.any():
        print("Removing {:,} CD45pos cells.".format(int(cd45pos.sum())))
        adata = adata[~cd45pos.values].copy()
        raw_samples = adata.obs["sample"].astype(str)

    clean_ids, stypes, pnums = [], [], []
    for s in raw_samples:
        m = re.search(r"(MBM|MPM)(\d+)", s, re.IGNORECASE)
        if m:
            stype, pnum = m.group(1).upper(), int(m.group(2))
            clean_ids.append("{}{:02d}".format(stype, pnum))
            stypes.append(stype)
            pnums.append(pnum)
        else:
            clean_ids.append(s)
            stypes.append("UNKNOWN")
            pnums.append(-1)

    adata.obs["clean_id"] = clean_ids
    adata.obs["sample_type"] = pd.Categorical(stypes)
    adata.obs["pair_num"] = pnums
    print("\nSamples after parsing:")
    print(adata.obs[["clean_id", "sample_type", "pair_num"]].drop_duplicates()
          .sort_values(["sample_type", "pair_num"]).to_string(index=False))
    return adata
