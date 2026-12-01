"""Offline Forensic Extension for the 156-Qubit ibm_marrakesh Chip Seismograph.

Performs zero-QPU-cost offline analysis on `marrakesh_seismograph_raw.npz`:
  1. Fits live baseline-adjusted T1 for all 156 qubits and compares vs. IBM calibration (TLS drift).
  2. Runs two-sided Fisher's exact test + Benjamini-Hochberg FDR across all 11,914 non-adjacent pairs.
  3. Renders a 4-panel dark-mode forensic chip map (`marrakesh_forensics_map.png`) and saves JSON summary.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import fisher_exact

PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "results"
NPZ_PATH = DATA_DIR / "marrakesh_seismograph_raw.npz"
META_PATH = DATA_DIR / "marrakesh_seismograph_meta.json"
OUT_PNG = RESULTS_DIR / "marrakesh_forensics_map.png"
OUT_JSON = RESULTS_DIR / "marrakesh_forensics_summary.json"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

# 1. Load raw data & metadata
data = np.load(NPZ_PATH)
with open(META_PATH, "r", encoding="utf-8") as f:
    meta = json.load(f)

n_qubits = meta["n_qubits"]
edges = [tuple(e) for e in meta["edges"]]
hop_dist = data["hop_dist"]
cal_t1 = np.array([np.nan if v is None else float(v) for v in meta["cal_t1_us"]])
exp_delays = {e["name"]: e["actual_delay_us"] for e in meta["experiments"]}

# 2. Fit Live T1 for all 156 qubits from one_0us .. one_180us (baseline-adjusted)
decay_keys = ["one_0us", "one_25us", "one_60us", "one_120us", "one_180us"]
t_pts = np.array([exp_delays[k] for k in decay_keys], dtype=float)
p0_base = data["zero_0us"].mean(axis=0)
p1_curves = np.vstack([data[k].mean(axis=0) for k in decay_keys])  # shape (5, 156)

live_t1 = np.full(n_qubits, np.nan)
for q in range(n_qubits):
    y = p1_curves[:, q]
    span = y[0] - p0_base[q]
    if span < 0.20:  # Broken / uncalibrated readout (e.g., Q130, Q082)
        continue
    try:
        popt, _ = curve_fit(
            lambda t, a, tau, b: a * np.exp(-t / tau) + b,
            t_pts,
            y,
            p0=[span, 150.0, p0_base[q]],
            bounds=([0.1, 1.0, 0.0], [1.0, 1500.0, 0.6]),
            maxfev=5000,
        )
        live_t1[q] = popt[1]
    except Exception:
        pass

ratio_t1 = live_t1 / cal_t1

print("=== 1. BIGGEST LIVE vs. CALIBRATED T1 DRIFT OUTLIERS (TLS CANDIDATES) ===")
valid_ratio = np.where(np.isfinite(ratio_t1))[0]
order_drop = valid_ratio[np.argsort(ratio_t1[valid_ratio])]
print(f"  Fitted Live T1 on {int(np.isfinite(live_t1).sum())}/{n_qubits} qubits "
      f"(median Live T1 = {np.nanmedian(live_t1):.1f} us vs Cal median = {np.nanmedian(cal_t1):.1f} us)")
print("  Worst drops (Live T1 much shorter than IBM calibration):")
worst_drops = []
for q in order_drop[:8]:
    print(f"    Q{q:03d}: Live={live_t1[q]:6.1f} us | Cal={cal_t1[q]:6.1f} us | Ratio={ratio_t1[q]:.2f}x")
    worst_drops.append({"qubit": int(q), "live_t1_us": float(live_t1[q]), "cal_t1_us": float(cal_t1[q]), "ratio": float(ratio_t1[q])})
print("  Biggest gains (Live T1 recovered above IBM calibration):")
biggest_gains = []
for q in order_drop[-5:][::-1]:
    print(f"    Q{q:03d}: Live={live_t1[q]:6.1f} us | Cal={cal_t1[q]:6.1f} us | Ratio={ratio_t1[q]:.2f}x")
    biggest_gains.append({"qubit": int(q), "live_t1_us": float(live_t1[q]), "cal_t1_us": float(cal_t1[q]), "ratio": float(ratio_t1[q])})

# 3. Exact Fisher + Benjamini-Hochberg FDR across all non-adjacent pairs
n_non_adj = int(np.sum(np.triu(hop_dist >= 2, k=1)))
print(f"\n=== 2. FISHER-EXACT GHOST BRIDGES (Testing {n_non_adj:,} non-adjacent pairs per circuit) ===")

verified_bridges = []
fdr_report: dict[str, list[dict]] = {}
for name in ["zero_0us", "one_0us", "one_60us", "one_120us", "ramsey_10us", "ramsey_30us"]:
    x = data[name].astype(np.int8)
    xf = x.astype(np.float64)
    std = xf.std(axis=0)
    valid = std > 1e-9
    corr = np.zeros((n_qubits, n_qubits))
    sub = np.corrcoef(xf[:, valid], rowvar=False)
    idx_v = np.where(valid)[0]
    corr[np.ix_(idx_v, idx_v)] = np.nan_to_num(sub)

    # Pre-screen |r| > 0.075 (all significant pairs are well above this), then run exact Fisher
    candidates = []
    for i in range(n_qubits):
        for j in range(i + 1, n_qubits):
            if hop_dist[i, j] >= 2 and abs(corr[i, j]) > 0.075:
                xi, xj = x[:, i], x[:, j]
                n00 = int(np.sum((xi == 0) & (xj == 0)))
                n01 = int(np.sum((xi == 0) & (xj == 1)))
                n10 = int(np.sum((xi == 1) & (xj == 0)))
                n11 = int(np.sum((xi == 1) & (xj == 1)))
                _, pval = fisher_exact([[n00, n01], [n10, n11]], alternative="two-sided")
                candidates.append((float(pval), float(corr[i, j]), i, j, int(hop_dist[i, j]), (n00, n01, n10, n11)))

    candidates.sort(key=lambda t: t[0])
    # BH-FDR adjusted q-value across full M = n_non_adj tests (monotonized step-up)
    raw_q = [min(1.0, p * n_non_adj / rank) for rank, (p, *_rest) in enumerate(candidates, start=1)]
    adj_q = list(raw_q)
    for k in range(len(adj_q) - 2, -1, -1):
        adj_q[k] = min(adj_q[k], adj_q[k + 1])

    fdr_hits = []
    for qval, (p, r, i, j, h, tbl) in zip(adj_q, candidates):
        if qval < 0.20:  # Report FDR < 20% (strictly significant at < 5%)
            fdr_hits.append((qval, p, r, i, j, h, tbl))
            if qval < 0.10:
                verified_bridges.append((name, i, j, r, h, qval))

    fdr_report[name] = [
        {
            "status": "CONFIRMED" if qv < 0.05 else "BORDERLINE",
            "q_i": int(i),
            "q_j": int(j),
            "hop": int(h),
            "r": float(r),
            "p_value": float(p),
            "fdr_q": float(qv),
            "table_00_01_10_11": list(tbl),
        }
        for qv, p, r, i, j, h, tbl in fdr_hits
    ]

    print(f"  [{name:11s}] {len(fdr_hits)} pairs with FDR q < 0.20:")
    for qv, p, r, i, j, h, tbl in fdr_hits[:8]:
        tag = "CONFIRMED" if qv < 0.05 else "BORDERLINE"
        print(f"    [{tag:10s}] Q{i:03d}<->Q{j:03d} | hop={h:2d} | r={r:+.4f} | p={p:.2e} | FDR q={qv:.3f} | tbl={tbl}")

# 4. Resolve 2D coordinates (from metadata if present, else standard Heron r2 156q lattice)
def get_2d_coords(meta_dict: dict, n_q: int) -> np.ndarray:
    for key in ["coords", "qubit_coords", "coordinates", "positions", "pos"]:
        if key in meta_dict and meta_dict[key]:
            raw = meta_dict[key]
            if isinstance(raw, dict):
                return np.array([raw[str(i)] for i in range(n_q)], dtype=float)
            return np.array(raw, dtype=float)
    coords_fb = np.zeros((n_q, 2), dtype=float)
    q_idx = 0
    for r in range(8):
        for c in range(16):
            if q_idx < n_q:
                coords_fb[q_idx] = [c, -2 * r]
                q_idx += 1
        if r < 7:
            cols = [3, 7, 11, 15] if r % 2 == 0 else [1, 5, 9, 13]
            for c in cols:
                if q_idx < n_q:
                    coords_fb[q_idx] = [c, -(2 * r + 1)]
                    q_idx += 1
    return coords_fb


coords = get_2d_coords(meta, n_qubits)
if coords[:, 1].max() > 0 and coords[:, 1].min() >= 0:
    coords[:, 1] = -coords[:, 1]

# 5. Render 4-panel high-contrast forensic chip map
plt.rcParams.update({
    "figure.facecolor": "#000000",
    "axes.facecolor": "#0A0A0D",
    "text.color": "#F4F6FF",
    "axes.labelcolor": "#F4F6FF",
    "xtick.color": "#888C9E",
    "ytick.color": "#888C9E",
})

fig, axes = plt.subplots(2, 2, figsize=(17.2, 11.4), dpi=180)
fig.suptitle(
    f"ibm_marrakesh (156 Qubits) — Live Hardware Forensics (Job {meta['job_id']})",
    fontsize=15.5,
    fontweight="bold",
    color="#F4F6FF",
    y=0.975,
)

edge_segs = [[coords[u], coords[v]] for u, v in edges if u < v]


def draw_base_lattice(ax: plt.Axes, title: str) -> None:
    ax.set_title(title, fontsize=11.0, fontweight="bold", color="#F4F6FF", pad=10)
    lc = LineCollection(edge_segs, colors="#262A36", linewidths=1.0, zorder=1)
    ax.add_collection(lc)
    ax.set_xlim(coords[:, 0].min() - 1.1, coords[:, 0].max() + 1.4)
    ax.set_ylim(coords[:, 1].min() - 1.1, coords[:, 1].max() + 1.1)
    ax.set_aspect("equal")
    ax.axis("off")


# Panel 1: Live T1 Map
ax = axes[0, 0]
draw_base_lattice(ax, "1. Live Fitted T1 Survival (µs) — Red X = Unfitted / Dead Readout")
good = np.isfinite(live_t1)
sc1 = ax.scatter(
    coords[good, 0],
    coords[good, 1],
    c=live_t1[good],
    cmap="inferno",
    vmin=20,
    vmax=320,
    s=110,
    edgecolors="#111111",
    linewidths=0.6,
    zorder=3,
)
ax.scatter(coords[~good, 0], coords[~good, 1], marker="x", c="#FF4D00", s=95, linewidths=2.2, zorder=4)
p1_offsets = {26: (6, 4), 82: (6, 4), 94: (-32, 6), 112: (-34, 6), 130: (6, 4)}
for q, ofs in p1_offsets.items():
    label = f"Q{q} ({live_t1[q]:.0f}µs)" if np.isfinite(live_t1[q]) else f"Q{q} (dead)"
    ax.annotate(
        label,
        coords[q],
        xytext=ofs,
        textcoords="offset points",
        fontsize=7.6,
        color="#F4F6FF",
        fontweight="bold",
    )
cb1 = fig.colorbar(sc1, ax=ax, fraction=0.030, pad=0.02)
cb1.set_label("Live T1 (µs)", fontsize=8.5)

# Panel 2: Live / Calibrated T1 Drift Ratio
ax = axes[0, 1]
draw_base_lattice(ax, "2. Live / Calibrated T1 Ratio (<0.6 = Active TLS Decay Drift)")
vr = np.isfinite(ratio_t1)
sc2 = ax.scatter(
    coords[vr, 0],
    coords[vr, 1],
    c=np.clip(ratio_t1[vr], 0.3, 1.7),
    cmap="coolwarm_r",
    vmin=0.4,
    vmax=1.6,
    s=110,
    edgecolors="#111111",
    linewidths=0.6,
    zorder=3,
)
ax.scatter(coords[~vr, 0], coords[~vr, 1], marker="x", c="#555A6E", s=70, zorder=2)
p2_annots = [
    (65, (6, 5)),
    (133, (-62, 6)),
    (153, (-62, 6)),
    (86, (6, -11)),
]
for q, ofs in p2_annots:
    if np.isfinite(ratio_t1[q]):
        ax.annotate(
            f"Q{q} ({ratio_t1[q]:.2f}x)",
            coords[q],
            xytext=ofs,
            textcoords="offset points",
            fontsize=7.6,
            color="#F4F6FF",
            fontweight="bold",
        )
cb2 = fig.colorbar(sc2, ax=ax, fraction=0.030, pad=0.02)
cb2.set_label("Live T1 / IBM Cal T1", fontsize=8.5)

# Panel 3: Ramsey 10us Frequency Drift Map
ax = axes[1, 0]
ram10 = data["ramsey_10us"].mean(axis=0)
draw_base_lattice(ax, "3. Ramsey 10 µs Phase-Flip Map P(1) — Frequency Drift Detector")
sc3 = ax.scatter(
    coords[:, 0],
    coords[:, 1],
    c=ram10,
    cmap="magma",
    vmin=0.0,
    vmax=0.85,
    s=110,
    edgecolors="#111111",
    linewidths=0.6,
    zorder=3,
)
p3_offsets = {54: (-58, 5), 64: (6, 5), 10: (6, 4)}
for q, ofs in p3_offsets.items():
    ax.annotate(
        f"Q{q} ({ram10[q]:.2f})",
        coords[q],
        xytext=ofs,
        textcoords="offset points",
        fontsize=7.8,
        color="#F4F6FF",
        fontweight="bold",
    )
cb3 = fig.colorbar(sc3, ax=ax, fraction=0.030, pad=0.02)
cb3.set_label("Ramsey 10µs P(1)", fontsize=8.5)

# Panel 4: Verified Non-Adjacent Ghost Bridges
ax = axes[1, 1]
draw_base_lattice(ax, "4. FDR Ghost Bridges (Orange = Ramsey q<0.05, Cyan = T1 60µs q=0.099)")
ax.scatter(coords[:, 0], coords[:, 1], c="#1B1F2B", s=75, edgecolors="#3E4559", linewidths=0.6, zorder=2)
drawn_nodes = set()
for name, i, j, r, h, qv in verified_bridges:
    color = "#FF4D00" if "ramsey" in name else "#00E5FF"
    ax.plot(
        [coords[i, 0], coords[j, 0]],
        [coords[i, 1], coords[j, 1]],
        color=color,
        linewidth=2.4,
        alpha=0.9,
        zorder=4,
    )
    drawn_nodes.update([i, j])
p4_offsets = {
    4: (-20, 6),
    5: (4, 6),
    7: (5, 6),
    9: (5, 6),
    53: (6, 4),
    80: (6, 5),
    87: (6, 4),
    107: (6, -10),
    110: (-28, 6),
    112: (6, 6),
    131: (6, 4),
    148: (-32, 6),
    151: (-30, -13),
    152: (6, -13),
}
for q in sorted(drawn_nodes):
    edge_col = "#FF4D00" if any("ramsey" in b[0] and q in (b[1], b[2]) for b in verified_bridges) else "#00E5FF"
    ax.scatter(coords[q, 0], coords[q, 1], c="#F4F6FF", s=115, edgecolors=edge_col, linewidths=1.4, zorder=5)
    ax.annotate(
        f"Q{q}",
        coords[q],
        xytext=p4_offsets.get(q, (5, 4)),
        textcoords="offset points",
        fontsize=8.0,
        color="#F4F6FF",
        fontweight="bold",
    )

plt.subplots_adjust(left=0.03, right=0.96, top=0.90, bottom=0.04, wspace=0.14, hspace=0.22)
plt.savefig(OUT_PNG, dpi=180, facecolor="#000000")
plt.close(fig)

# Save structured offline forensics JSON
OUT_JSON.write_text(
    json.dumps(
        {
            "backend": meta["backend"],
            "job_id": meta["job_id"],
            "n_qubits": n_qubits,
            "n_non_adjacent_pairs": n_non_adj,
            "t1_summary": {
                "fitted_count": int(np.isfinite(live_t1).sum()),
                "unfitted_qubits": [int(q) for q in range(n_qubits) if not np.isfinite(live_t1[q])],
                "live_median_t1_us": float(np.nanmedian(live_t1)),
                "cal_median_t1_us": float(np.nanmedian(cal_t1)),
                "worst_drops": worst_drops,
                "biggest_gains": biggest_gains,
                "live_t1_us": [None if not np.isfinite(v) else round(float(v), 2) for v in live_t1],
                "ratio_live_over_cal": [None if not np.isfinite(v) else round(float(v), 4) for v in ratio_t1],
            },
            "fisher_fdr_ghost_bridges": fdr_report,
            "plotted_bridges_q_lt_0_10": [
                {"circuit": name, "q_i": int(i), "q_j": int(j), "r": float(r), "hop": int(h), "fdr_q": float(qv)}
                for name, i, j, r, h, qv in verified_bridges
            ],
        },
        indent=2,
    ) + "\n",
    encoding="utf-8",
)
print(f"\nSaved 4-panel forensic map -> {OUT_PNG.name}")
print(f"Saved structured forensic summary -> {OUT_JSON.name}")
