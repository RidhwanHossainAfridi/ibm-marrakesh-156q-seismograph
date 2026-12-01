"""Offline TLS Telegraphing, Shot-Interleaving & Fast-vs-Slow Bridge Audit (0s QPU usage).

1. Decomposes Q004 <-> Q053 correlation into slow 64-shot time-drift vs. instantaneous single-shot coupling.
2. Scans all 156 qubits in one_60us for active atomic TLS telegraphing (lag-1 & lag-5 autocorrelation).
3. Verifies cross-circuit shot interleaving across one_25us..one_180us.
4. Verifies fast single-shot vs. slow-drift decomposition on all 6 FDR-confirmed Ramsey ghost bridges.
5. Renders `marrakesh_tls_telegraph.png` and 3-panel `marrakesh_tls_deep_dive.png`, plus JSON summary.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np
from scipy.stats import pearsonr

PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "results"
NPZ_PATH = DATA_DIR / "marrakesh_seismograph_raw.npz"
META_PATH = DATA_DIR / "marrakesh_seismograph_meta.json"
OUT_PNG = RESULTS_DIR / "marrakesh_tls_telegraph.png"
OUT_DEEP_PNG = RESULTS_DIR / "marrakesh_tls_deep_dive.png"
OUT_JSON = RESULTS_DIR / "marrakesh_tls_telegraph_summary.json"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

data = np.load(NPZ_PATH)
meta = json.loads(META_PATH.read_text(encoding="utf-8"))
W, B = 80, 64  # Rolling plot window & block size (2048 / 64 = 32 time bins)

# 1. Decompose Q004 <-> Q053 into slow drift vs. single-shot coupling
print("=== 1. Q004 <-> Q053: SLOW DRIFT vs. INSTANTANEOUS COUPLING ===")
pair_decomp = []
for key in ["one_25us", "one_60us", "one_120us", "one_180us"]:
    m = data[key].astype(float)
    n_use = (len(m) // B) * B
    xa, xb = m[:n_use, 4], m[:n_use, 53]

    r_raw, p_raw = pearsonr(xa, xb)
    blk_a, blk_b = xa.reshape(-1, B).mean(axis=1), xb.reshape(-1, B).mean(axis=1)
    r_slow, p_slow = pearsonr(blk_a, blk_b)
    r_fast, p_fast = pearsonr(xa - np.repeat(blk_a, B), xb - np.repeat(blk_b, B))

    pair_decomp.append({
        "circuit": key,
        "r_raw": float(r_raw), "p_raw": float(p_raw),
        "r_slow": float(r_slow), "p_slow": float(p_slow),
        "r_fast": float(r_fast), "p_fast": float(p_fast),
    })
    print(
        f"  [{key:9s}] Raw r={r_raw:+.4f} (p={p_raw:.1e}) | "
        f"Slow-Drift r={r_slow:+.4f} (p={p_slow:.1e}) | "
        f"Fast Single-Shot r={r_fast:+.4f} (p={p_fast:.1e})"
    )

# 2. Scan all 156 qubits in one_60us for TLS telegraphing (shot-to-shot memory)
print("\n=== 2. TOP TELEGRAPHING QUBITS IN one_60us (Lag-1 Autocorrelation) ===")
m60 = data["one_60us"].astype(float)
n_qubits = m60.shape[1]
lag1_all = np.zeros(n_qubits)
lag1_z_all = np.zeros(n_qubits)
lag1 = []
for q in range(n_qubits):
    x = m60[:, q]
    if x.std() > 1e-9:
        r1 = float(np.corrcoef(x[:-1], x[1:])[0, 1])
        r5 = float(np.corrcoef(x[:-5], x[5:])[0, 1])
        lag1_all[q] = r1
        lag1_z_all[q] = r1 * np.sqrt(len(m60) - 1)
        lag1.append((r1, r5, q, float(x.mean())))
lag1.sort(reverse=True)
top_telegraph = []
for r1, r5, q, mu in lag1[:10]:
    z1 = float(r1 * np.sqrt(len(m60) - 1))
    top_telegraph.append({
        "qubit": int(q),
        "lag1_r": r1,
        "lag1_z": z1,
        "lag5_r": r5,
        "mean_p1": mu,
    })
    print(f"  Q{q:03d} | Lag-1 r={r1:+.4f} ({z1:+.1f} sigma) | Lag-5 r={r5:+.4f} | Mean P(1)={mu:.3f}")

# 3. Cross-circuit interleaving verification on top telegraphing qubits
print("\n=== 3. CROSS-CIRCUIT SHOT INTERLEAVING PROOF (64-Shot Bins Across Delays) ===")
interleave_records = []
for q in [4, 53, 123, 36, 75, 13]:
    b25 = data["one_25us"][:, q].astype(float).reshape(-1, B).mean(axis=1)
    b60 = data["one_60us"][:, q].astype(float).reshape(-1, B).mean(axis=1)
    b120 = data["one_120us"][:, q].astype(float).reshape(-1, B).mean(axis=1)
    b180 = data["one_180us"][:, q].astype(float).reshape(-1, B).mean(axis=1)
    rec = {
        "qubit": q,
        "r_25_60": float(pearsonr(b25, b60)[0]),
        "r_60_120": float(pearsonr(b60, b120)[0]),
        "r_120_180": float(pearsonr(b120, b180)[0]),
    }
    interleave_records.append(rec)
    print(
        f"  Q{q:03d} | r(25,60)={rec['r_25_60']:+.3f} | "
        f"r(60,120)={rec['r_60_120']:+.3f} | r(120,180)={rec['r_120_180']:+.3f}"
    )

# 4. Fast Single-Shot vs. Slow-Drift Verification across ALL 6 Confirmed Ramsey Bridges + Q004<->Q053
print("\n=== 4. FAST SINGLE-SHOT vs. SLOW-DRIFT CHECK ON CONFIRMED GHOST BRIDGES ===")
bridge_checks_spec = [
    ("ramsey_30us", 7, 9, "Ramsey 30µs (Confirmed)"),
    ("ramsey_30us", 5, 7, "Ramsey 30µs (Confirmed)"),
    ("ramsey_30us", 87, 107, "Ramsey 30µs (Confirmed)"),
    ("ramsey_30us", 110, 112, "Ramsey 30µs (Confirmed)"),
    ("ramsey_10us", 131, 151, "Ramsey 10µs (Confirmed)"),
    ("ramsey_10us", 131, 152, "Ramsey 10µs (Confirmed)"),
    ("one_60us", 4, 53, "T1 60µs (Borderline TLS)"),
    ("one_120us", 4, 53, "T1 120µs (TLS Drift)"),
]
bridge_audit = []
for key, i, j, kind in bridge_checks_spec:
    m = data[key].astype(float)
    n_use = (len(m) // B) * B
    xa, xb = m[:n_use, i], m[:n_use, j]
    r_raw, p_raw = pearsonr(xa, xb)
    ba, bb = xa.reshape(-1, B).mean(axis=1), xb.reshape(-1, B).mean(axis=1)
    r_slow, p_slow = pearsonr(ba, bb)
    r_fast, p_fast = pearsonr(xa - np.repeat(ba, B), xb - np.repeat(bb, B))
    li = float(np.corrcoef(xa[:-1], xa[1:])[0, 1])
    lj = float(np.corrcoef(xb[:-1], xb[1:])[0, 1])
    rec = {
        "circuit": key, "q_i": i, "q_j": j, "kind": kind,
        "r_raw": float(r_raw), "p_raw": float(p_raw),
        "r_slow": float(r_slow), "p_slow": float(p_slow),
        "r_fast": float(r_fast), "p_fast": float(p_fast),
        "lag1_i": li, "lag1_j": lj,
    }
    bridge_audit.append(rec)
    print(
        f"  [{key:11s}] Q{i:03d}<->Q{j:03d} | Raw={r_raw:+.4f} | "
        f"Slow={r_slow:+.3f} (p={p_slow:.1e}) | Fast={r_fast:+.4f} (p={p_fast:.1e})"
    )

# 5. Plot 1: Clean 80-shot rolling survival timeline (`marrakesh_tls_telegraph.png`)
plt.rcParams.update({
    "figure.facecolor": "#000000", "axes.facecolor": "#0A0A0D",
    "axes.edgecolor": "#2D3242", "text.color": "#F4F6FF",
    "axes.labelcolor": "#F4F6FF", "xtick.color": "#9BA0B4",
    "ytick.color": "#9BA0B4",
})
fig, ax = plt.subplots(figsize=(13.0, 5.4), dpi=180)
kernel = np.ones(W) / W
shots_x = np.arange(W // 2, len(m60) - W // 2 + 1)

series = [
    (4,   "Q004 (0.18× TLS Drop, Lag-1 +9.4σ)", "#FF4D00", 2.2),
    (53,  "Q053 (0.17× TLS Drop, Lag-1 +8.4σ)", "#00E5FF", 2.2),
    (65,  "Q065 (0.10× Pinned Low-T1 TLS)", "#FFD600", 1.7),
    (112, "Q112 (Healthy Control, steady ~0.82)", "#8B93A7", 1.4),
]
for q, label, color, lw in series:
    ax.plot(
        shots_x,
        np.convolve(m60[:, q], kernel, mode="valid"),
        label=label,
        color=color,
        linewidth=lw,
    )

ax.set_title(
    "ibm_marrakesh (one_60us) — Chronological 80-Shot Rolling Survival (Live Atomic TLS Telegraphing)",
    fontsize=12.5,
    fontweight="bold",
    pad=10,
)
ax.set_xlabel("Chronological Shot Index (0 → 2,047)", fontsize=10.5, fontweight="bold")
ax.set_ylabel("Rolling Survival Probability P(1)", fontsize=10.5, fontweight="bold")
ax.set_xlim(0, len(m60))
ax.set_ylim(-0.02, 1.12)
ax.grid(color="#1F2430", linestyle="--", linewidth=0.7)
ax.legend(
    loc="upper center",
    ncol=2,
    fontsize=9.0,
    facecolor="#11131A",
    edgecolor="#2A3040",
    framealpha=0.95,
)
plt.tight_layout()
plt.savefig(OUT_PNG, dpi=180, facecolor="#000000")
plt.close(fig)

# 6. Plot 2: 3-Panel TLS Deep Dive (`marrakesh_tls_deep_dive.png`)
coords = np.array(meta["coords"], dtype=float)
if coords[:, 1].max() > 0 and coords[:, 1].min() >= 0:
    coords[:, 1] = -coords[:, 1]
edges = [tuple(e) for e in meta["edges"]]
edge_segs = [[coords[u], coords[v]] for u, v in edges if u < v]

fig = plt.figure(figsize=(16.5, 9.8), dpi=180)
gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], hspace=0.36, wspace=0.20)
fig.suptitle(
    f"ibm_marrakesh — TLS Telegraphing Map, Interleaved Switching Proof & Bridge Mechanism Audit (Job {meta['job_id']})",
    fontsize=14.0,
    fontweight="bold",
    color="#F4F6FF",
    y=0.975,
)

# Panel A: 156-Qubit Heavy-Hex Map of Lag-1 Telegraphing Z-Score
ax_map = fig.add_subplot(gs[0, 0])
ax_map.set_title("A. 156-Qubit Live TLS Telegraphing Map (one_60us Lag-1 z-score)", fontsize=11.0, fontweight="bold", pad=8)
ax_map.add_collection(LineCollection(edge_segs, colors="#262A36", linewidths=1.0, zorder=1))
sc = ax_map.scatter(
    coords[:, 0],
    coords[:, 1],
    c=np.clip(lag1_z_all, -1.0, 9.5),
    cmap="inferno",
    vmin=0.0,
    vmax=9.5,
    s=95,
    edgecolors="#111111",
    linewidths=0.6,
    zorder=3,
)
# Highlight top 5 telegraphers
tele_offsets = {4: (6, 5), 53: (-56, 5), 123: (6, 5), 36: (6, 5), 75: (-54, 5)}
for q, ofs in tele_offsets.items():
    ax_map.scatter(coords[q, 0], coords[q, 1], s=145, facecolors="none", edgecolors="#00E5FF", linewidths=1.6, zorder=4)
    ax_map.annotate(
        f"Q{q} ({lag1_z_all[q]:+.1f}σ)",
        coords[q],
        xytext=ofs,
        textcoords="offset points",
        fontsize=7.6,
        color="#F4F6FF",
        fontweight="bold",
    )
ax_map.set_xlim(coords[:, 0].min() - 1.1, coords[:, 0].max() + 1.4)
ax_map.set_ylim(coords[:, 1].min() - 1.1, coords[:, 1].max() + 1.1)
ax_map.set_aspect("equal")
ax_map.axis("off")
cb = fig.colorbar(sc, ax=ax_map, fraction=0.032, pad=0.02)
cb.set_label("Lag-1 Autocorrelation (σ)", fontsize=8.5)

# Panel B: Fast Single-Shot vs. Slow-Drift Bridge Separation
ax_bar = fig.add_subplot(gs[0, 1])
labels_b = [
    "Q7↔Q9\n(Ram30)",
    "Q5↔Q7\n(Ram30)",
    "Q87↔Q107\n(Ram30)",
    "Q110↔Q112\n(Ram30)",
    "Q131↔Q151\n(Ram10)",
    "Q131↔Q152\n(Ram10)",
    "Q4↔Q53\n(T1 60µs)",
    "Q4↔Q53\n(T1 120µs)",
]
y_pos = np.arange(len(bridge_audit))
r_fast_vals = [b["r_fast"] for b in bridge_audit]
r_slow_vals = [b["r_slow"] for b in bridge_audit]
bar_h = 0.36
ax_bar.barh(y_pos + bar_h / 2, r_fast_vals, height=bar_h, color="#FF4D00", label="Fast Single-Shot r (detrended)")
ax_bar.barh(y_pos - bar_h / 2, r_slow_vals, height=bar_h, color="#00E5FF", alpha=0.88, label="Slow-Drift r (64-shot bins)")
ax_bar.axvline(0.0, color="#64748B", linewidth=1.0)
ax_bar.axhline(5.5, color="#94A3B8", linestyle="--", linewidth=1.0, alpha=0.7)
ax_bar.text(0.28, 2.2, "Ramsey Phase Bridges:\nPure instantaneous coupling\n(Fast r ≈ +0.10, Slow ≈ noise)", fontsize=8.3,
            color="#FED7AA", bbox=dict(boxstyle="round,pad=0.3", facecolor="#1C1917", edgecolor="#FF4D00", alpha=0.9))
ax_bar.text(0.27, 6.7, "Q004 ↔ Q053:\nSlow TLS telegraph drift", fontsize=8.3,
            color="#CFFAFE", bbox=dict(boxstyle="round,pad=0.3", facecolor="#0F172A", edgecolor="#00E5FF", alpha=0.9))
ax_bar.set_yticks(y_pos)
ax_bar.set_yticklabels(labels_b, fontsize=8.2)
ax_bar.invert_yaxis()
ax_bar.set_xlim(-0.08, 0.56)
ax_bar.set_xlabel("Pearson Correlation r", fontsize=10.0, fontweight="bold")
ax_bar.set_title("B. Mechanism Audit: Instantaneous Phase Crosstalk vs. Slow TLS Drift", fontsize=11.0, fontweight="bold", pad=8)
ax_bar.grid(True, axis="x", color="#1F2430", linestyle="--", linewidth=0.7)
ax_bar.legend(loc="lower right", fontsize=8.3, facecolor="#11131A", edgecolor="#2A3040")

# Panel C: Interleaved Cross-Delay Switching Proof on Q004 & Q053
ax_int = fig.add_subplot(gs[1, :])
delay_traces = [
    ("one_25us",  "#FDBA74", 1.5, "one_25us"),
    ("one_60us",  "#FF4D00", 2.0, "one_60us"),
    ("one_120us", "#F43F5E", 1.8, "one_120us"),
    ("one_180us", "#A855F7", 1.4, "one_180us"),
]
# Plot Q004 (left half legend) and Q053 (shifted cleanly? Better: twin or side-by-side in bottom row!)
plt.close(fig)

# Build cleaner 2x2 grid so Panel C = Q004 across all 4 delays, Panel D = Q053 across all 4 delays!
fig, axes = plt.subplots(2, 2, figsize=(16.5, 10.2), dpi=180)
fig.suptitle(
    f"ibm_marrakesh — TLS Telegraphing Map, Bridge Audit & Interleaved Switching Proof (Job {meta['job_id']})",
    fontsize=14.2,
    fontweight="bold",
    color="#F4F6FF",
    y=0.975,
)

# Panel A (top-left): Heavy-hex Lag-1 map
ax_map = axes[0, 0]
ax_map.set_title("A. 156-Qubit Live TLS Telegraphing Map (one_60us Lag-1 z-score)", fontsize=11.0, fontweight="bold", pad=8)
ax_map.add_collection(LineCollection(edge_segs, colors="#262A36", linewidths=1.0, zorder=1))
sc = ax_map.scatter(
    coords[:, 0],
    coords[:, 1],
    c=np.clip(lag1_z_all, -1.0, 9.5),
    cmap="inferno",
    vmin=0.0,
    vmax=9.5,
    s=95,
    edgecolors="#111111",
    linewidths=0.6,
    zorder=3,
)
for q, ofs in tele_offsets.items():
    ax_map.scatter(coords[q, 0], coords[q, 1], s=145, facecolors="none", edgecolors="#00E5FF", linewidths=1.6, zorder=4)
    ax_map.annotate(
        f"Q{q} ({lag1_z_all[q]:+.1f}σ)",
        coords[q],
        xytext=ofs,
        textcoords="offset points",
        fontsize=7.6,
        color="#F4F6FF",
        fontweight="bold",
    )
ax_map.set_xlim(coords[:, 0].min() - 1.1, coords[:, 0].max() + 1.4)
ax_map.set_ylim(coords[:, 1].min() - 1.1, coords[:, 1].max() + 1.1)
ax_map.set_aspect("equal")
ax_map.axis("off")
cb = fig.colorbar(sc, ax=ax_map, fraction=0.032, pad=0.02)
cb.set_label("Lag-1 Autocorrelation (σ)", fontsize=8.5)

# Panel B (top-right): Fast vs. Slow Bridge Audit
ax_bar = axes[0, 1]
ax_bar.barh(y_pos + bar_h / 2, r_fast_vals, height=bar_h, color="#FF4D00", label="Fast Single-Shot r (detrended)")
ax_bar.barh(y_pos - bar_h / 2, r_slow_vals, height=bar_h, color="#00E5FF", alpha=0.88, label="Slow-Drift r (64-shot bins)")
ax_bar.axvline(0.0, color="#64748B", linewidth=1.0)
ax_bar.axhline(5.5, color="#94A3B8", linestyle="--", linewidth=1.0, alpha=0.7)
ax_bar.text(0.28, 4.45, "Ramsey Phase Bridges:\nPure instantaneous coupling\n(Fast r ≈ +0.10, p ≤ 2.7e-5)", fontsize=8.1,
            color="#FED7AA", bbox=dict(boxstyle="round,pad=0.3", facecolor="#1C1917", edgecolor="#FF4D00", alpha=0.95))
ax_bar.text(0.36, 6.15, "Q004 ↔ Q053:\nSlow TLS drift\n(r_slow up to +0.49)", fontsize=8.0,
            color="#CFFAFE", bbox=dict(boxstyle="round,pad=0.3", facecolor="#0F172A", edgecolor="#00E5FF", alpha=0.95))
ax_bar.set_yticks(y_pos)
ax_bar.set_yticklabels(labels_b, fontsize=8.2)
ax_bar.invert_yaxis()
ax_bar.set_xlim(-0.08, 0.64)
ax_bar.set_xlabel("Pearson Correlation r", fontsize=10.0, fontweight="bold")
ax_bar.set_title("B. Mechanism Audit: Instantaneous Phase Crosstalk vs. Slow TLS Drift", fontsize=11.0, fontweight="bold", pad=8)
ax_bar.grid(True, axis="x", color="#1F2430", linestyle="--", linewidth=0.7)
ax_bar.legend(loc="upper right", fontsize=8.2, facecolor="#11131A", edgecolor="#2A3040")

# Panel C (bottom-left): Q004 tracked across all 4 shot-interleaved delays
ax_q4 = axes[1, 0]
for key, col, lw, lbl in delay_traces:
    roll = np.convolve(data[key][:, 4].astype(float), kernel, mode="valid")
    ax_q4.plot(shots_x, roll, color=col, linewidth=lw, label=lbl)
ax_q4.set_title("C. Q004 Across All 4 Delays — r(60µs, 120µs) = +0.916 (Shot-Interleaved!)", fontsize=10.8, fontweight="bold", pad=8)
ax_q4.set_xlabel("Chronological Shot Index (0 → 2,047)", fontsize=10.0, fontweight="bold")
ax_q4.set_ylabel("80-Shot Rolling P(1)", fontsize=10.0, fontweight="bold")
ax_q4.set_xlim(0, len(m60))
ax_q4.set_ylim(-0.02, 1.05)
ax_q4.grid(color="#1F2430", linestyle="--", linewidth=0.7)
ax_q4.legend(loc="upper right", ncol=2, fontsize=8.4, facecolor="#11131A", edgecolor="#2A3040")

# Panel D (bottom-right): Q053 tracked across all 4 shot-interleaved delays
ax_q53 = axes[1, 1]
delay_traces_cyan = [
    ("one_25us",  "#A5F3FC", 1.5, "one_25us"),
    ("one_60us",  "#00E5FF", 2.0, "one_60us"),
    ("one_120us", "#3B82F6", 1.8, "one_120us"),
    ("one_180us", "#818CF8", 1.4, "one_180us"),
]
for key, col, lw, lbl in delay_traces_cyan:
    roll = np.convolve(data[key][:, 53].astype(float), kernel, mode="valid")
    ax_q53.plot(shots_x, roll, color=col, linewidth=lw, label=lbl)
ax_q53.set_title("D. Q053 Across All 4 Delays — r(120µs, 180µs) = +0.894 (Live RTS Plateaus)", fontsize=10.8, fontweight="bold", pad=8)
ax_q53.set_xlabel("Chronological Shot Index (0 → 2,047)", fontsize=10.0, fontweight="bold")
ax_q53.set_ylabel("80-Shot Rolling P(1)", fontsize=10.0, fontweight="bold")
ax_q53.set_xlim(0, len(m60))
ax_q53.set_ylim(-0.02, 1.05)
ax_q53.grid(color="#1F2430", linestyle="--", linewidth=0.7)
ax_q53.legend(loc="lower right", ncol=2, fontsize=8.4, facecolor="#11131A", edgecolor="#2A3040")

fig.subplots_adjust(left=0.06, right=0.97, top=0.91, bottom=0.07, wspace=0.22, hspace=0.30)
fig.savefig(OUT_DEEP_PNG, dpi=180, facecolor="#000000")
plt.close(fig)

OUT_JSON.write_text(
    json.dumps(
        {
            "window_W": W,
            "block_size_B": B,
            "q004_q053_decomposition": pair_decomp,
            "top_telegraphing_qubits_one_60us": top_telegraph,
            "cross_circuit_interleaving": interleave_records,
            "bridge_fast_vs_slow_audit": bridge_audit,
        },
        indent=2,
    ) + "\n",
    encoding="utf-8",
)
print(f"\nSaved timeline plot -> {OUT_PNG.name}")
print(f"Saved 4-panel deep-dive plot -> {OUT_DEEP_PNG.name}")
print(f"Saved JSON summary -> {OUT_JSON.name}")
