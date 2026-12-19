"""
Shared helpers for the Session 3 and Session 4 notebooks (and their solutions).

Only boilerplate lives here (file loading, plot styling, the stacked plot with a ratio
panel). The physics selections stay in the notebooks so students can read them.
"""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import awkward as ak
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from config.datasets_2017 import get_short_datasets_meta
from processor.bbdm_processor import get_nanoevents

LUMI_FB = 41.5
LUMI_PB = LUMI_FB * 1000.0

# Legend labels (LaTeX) and stack colours per merged physics group
LATEX_LABELS = {
    "DYJets": r"$Z(\ell\ell)+$jets",
    "ZJets": r"$Z(\nu\bar{\nu})+$jets",
    "WJets": r"$W(\ell\nu)+$jets",
    "DIBOSON": r"Diboson",
    "STop": r"Single $t$",
    "Top": r"$t\bar{t}$",
    "SMH": r"SM $H$",
}
PROCESS_COLORS = {
    "DYJets": "#3BAF2A",
    "ZJets": "#2A64AD",
    "WJets": "#8B4FC9",
    "DIBOSON": "#1F3FB3",
    "STop": "#F39C34",
    "Top": "#D97A00",
    "SMH": "#C62828",
}
DEFAULT_STACK_COLOR = "#9A9A9A"


def find_project_root() -> Path:
    """Return the repository root, whether the notebook runs from the root or from a solutions folder."""
    for path in (Path.cwd(), Path.cwd().parent):
        if (path / "config").is_dir() and (path / "processor").is_dir():
            return path
    raise FileNotFoundError("Could not locate the project root (needs config/ and processor/).")


def load_short_datasets(nfiles_per_dataset=1, max_events=None, nworkers=4):
    """
    Load NanoEvents for every entry of config/datasets_2017_short.yaml.

    Returns (events_by_dataset, meta): ``events_by_dataset[name]`` is a NanoEvents array,
    ``meta[name]`` holds label, xsec (pb), isData and masspoint_xsec_pb from the YAML.
    """
    meta = get_short_datasets_meta()
    events_by_dataset = {}
    for name, info in meta.items():
        paths = info["files"][:nfiles_per_dataset] if nfiles_per_dataset else info["files"]

        def _load(path):
            try:
                return get_nanoevents(path, max_entries=max_events)
            except Exception as err:  # keep going if one file is unreadable
                print(f"  failed to load {path}: {err}")
                return None

        with ThreadPoolExecutor(max_workers=max(1, min(nworkers, len(paths)))) as pool:
            chunks = [ev for ev in pool.map(_load, paths) if ev is not None and len(ev) > 0]
        if not chunks:
            print(f"{name}: no events loaded, skipping")
            continue
        events = ak.concatenate(chunks, axis=0) if len(chunks) > 1 else chunks[0]
        if max_events:
            events = events[:max_events]
        events_by_dataset[name] = events
        print(f"{name}: {len(events)} events from {len(chunks)} file(s)")
    return events_by_dataset, meta


def plot_stacked_with_ratio(arrs, warrs, labels, colors, bins, xlabel, title,
                            data_vals=None, yscale_log=True, systematic_rel_unc=0.10):
    """
    Stacked MC histogram with a hatched stat+syst band and a Data/Pred ratio panel.

    ``systematic_rel_unc`` is a flat relative uncertainty added in quadrature to the MC stat
    uncertainty, for display only. Pass ``data_vals=None`` for blinded regions (SR).
    Returns (fig, ax, rax).
    """
    fig, (ax, rax) = plt.subplots(
        2, 1, sharex=True, figsize=(6.4, 6.4),
        gridspec_kw={"height_ratios": [3.0, 1.0], "hspace": 0.05},
    )
    centers = 0.5 * (bins[:-1] + bins[1:])
    widths = np.diff(bins)
    pred = np.zeros(len(bins) - 1)
    pred_var = np.zeros(len(bins) - 1)

    for vals, wts, lab, col in zip(arrs, warrs, labels, colors):
        h, _ = np.histogram(vals, bins=bins, weights=wts)
        hv, _ = np.histogram(vals, bins=bins, weights=np.asarray(wts) ** 2)
        ax.bar(centers, h, width=widths, bottom=pred, color=col, alpha=0.9, label=lab)
        pred += h
        pred_var += hv

    total_unc = np.sqrt(pred_var + (pred * systematic_rel_unc) ** 2)
    band = dict(step="post", facecolor="none", edgecolor="#b22222", hatch="xx", linewidth=0.0, alpha=0.7)
    lo = np.clip(pred - total_unc, 0.0, None)
    hi = pred + total_unc
    ax.fill_between(bins, np.r_[lo, lo[-1]], np.r_[hi, hi[-1]], zorder=6, **band)

    has_data = data_vals is not None and len(data_vals) > 0
    if has_data:
        dcounts, _ = np.histogram(data_vals, bins=bins)
        derr = np.sqrt(dcounts)
        ax.errorbar(centers, dcounts, yerr=derr, fmt="o", color="black", markersize=4, label="Data", zorder=10)
        ratio = np.divide(dcounts, pred, out=np.full(len(pred), np.nan), where=pred > 0)
        rerr = np.divide(derr, pred, out=np.full(len(pred), np.nan), where=pred > 0)
        rax.errorbar(centers, ratio, yerr=rerr, fmt="o", color="black", markersize=4)

    rel = np.divide(total_unc, pred, out=np.full(len(pred), np.nan), where=pred > 0)
    rax.fill_between(bins, np.r_[1 - rel, 1 - rel[-1]], np.r_[1 + rel, 1 + rel[-1]],
                     label="Stat. + Syst. unc.", zorder=2, **band)
    rax.axhline(1.0, color="black", linewidth=1.0)
    rax.set_ylim(0.4, 1.6)
    rax.set_ylabel("Data/Pred.")
    rax.set_xlabel(xlabel)
    rax.legend(loc="upper right", fontsize=8, frameon=False)

    ax.set_ylabel("Events")
    ax.set_title(title, fontsize=14, loc="right", pad=24)
    hep.cms.label("Preliminary", data=has_data, lumi=LUMI_FB, year=2017, ax=ax)
    if yscale_log:
        ax.set_yscale("log")
        ymin, ymax = ax.get_ylim()
        ax.set_ylim(max(1e-3, ymin), max(1.0, ymax) * 100.0)
    ax.legend(loc="upper right", ncol=2, fontsize=9, frameon=False)
    return fig, ax, rax
