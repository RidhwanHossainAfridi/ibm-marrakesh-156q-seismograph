"""Offline Neighbor TLS Synchronization, Shared-Coupler & Cross-Correlation Audit (0s QPU usage).

Uses 4-delay shot-interleaved survival composites, opposite-side hop=1 physical neighbor
controls, exact 128-bin circular time-shift permutation tests, linear detrending, and
first-difference edge-transition tests to distinguish shared-coupler TLS defects from
independent local defects.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import detrend
from scipy.stats import pearsonr

PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "results"
NPZ_PATH = DATA_DIR / "marrakesh_seismograph_raw.npz"
OUT_PNG = RESULTS_DIR / "marrakesh_tls_neighbor_sync.png"
OUT_XCORR_PNG = RESULTS_DIR / "marrakesh_tls_xcorr_audit.png"
OUT_JSON = RESULTS_DIR / "marrakesh_tls_neighbor_sync_summary.json"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

data = np.load(NPZ_PATH)
hop_dist = data["hop_dist"]

# 1. Build 4-delay interleaved survival composite (cuts shot noise across all 2,048 shots)
delays = ["one_25us", "one_60us", "one_120us", "one_180us"]
comp = np.mean([data[k].astype(float) for k in delays], axis=0)  # (2048, 156)
ram30 = data["ramsey_30us"].astype(float)

B = 16  # 128 time bins (each bin = 16 shots x 4 delays = 64 binary samples/qubit)
n_bins = len(comp) // B
blk = comp[: n_bins * B].reshape(n_bins, B, -1).mean(axis=1)
blk_ram = ram30[: n_bins * B].reshape(n_bins, B, -1).mean(axis=1)


def circular_xcorr(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a0, b0 = a - a.mean(), b - b.mean()
    denom = np.sqrt(np.sum(a0**2) * np.sum(b0**2))
    if denom < 1e-12:
        return np.zeros_like(a0)
    return np.fft.irfft(np.conj(np.fft.rfft(a0)) * np.fft.rfft(b0), n=len(a0)) / denom


records: list[dict] = []


def inspect_pair(u: int, v: int, label: str) -> dict:
    h = int(hop_dist[u, v])
    cc = circular_xcorr(blk[:, u], blk[:, v])
    r0 = float(cc[0])
    p_shift = float(np.mean(np.abs(cc) >= abs(r0)))  # Exact circular-shift p-value

    cc_shifted = np.fft.fftshift(cc)
    best_idx = int(np.argmax(np.abs(cc_shifted)))
    best_lag_shots = int((best_idx - n_bins // 2) * B)
    best_r = float(cc_shifted[best_idx])

    # Linearly detrended circular xcorr & edge-transition (first-difference) sync
    cc_dt = circular_xcorr(detrend(blk[:, u]), detrend(blk[:, v]))
    r0_dt = float(cc_dt[0])
    p_shift_dt = float(np.mean(np.abs(cc_dt) >= abs(r0_dt)))
    cc_dt_sh = np.fft.fftshift(cc_dt)
    best_idx_dt = int(np.argmax(np.abs(cc_dt_sh)))
    best_lag_dt = int((best_idx_dt - n_bins // 2) * B)
    best_r_dt = float(cc_dt_sh[best_idx_dt])
    r_diff, p_diff = pearsonr(np.diff(blk[:, u]), np.diff(blk[:, v]))

    # Fast single-shot residual after subtracting 16-shot bin means
    res_u = comp[: n_bins * B, u] - np.repeat(blk[:, u], B)
    res_v = comp[: n_bins * B, v] - np.repeat(blk[:, v], B)
    r_fast, p_fast = pearsonr(res_u, res_v)

    # Does hub T1 telegraphing shift the neighbor's Ramsey 30us phase?
    cc_ram = circular_xcorr(blk[:, u], blk_ram[:, v])
    r_ram = float(cc_ram[0])
    p_ram = float(np.mean(np.abs(cc_ram) >= abs(r_ram)))

    rec = {
        "label": label,
        "u": int(u),
        "v": int(v),
        "hop": h,
        "sync_r0": r0,
        "p_shift": p_shift,
        "peak_r": best_r,
        "peak_lag_shots": best_lag_shots,
        "detrended_r0": r0_dt,
        "detrended_p_shift": p_shift_dt,
        "detrended_peak_r": best_r_dt,
        "detrended_peak_lag_shots": best_lag_dt,
        "edge_diff_r": float(r_diff),
        "edge_diff_p": float(p_diff),
        "fast_r": float(r_fast),
        "fast_p": float(p_fast),
        "t1_to_ramsey_r0": r_ram,
        "t1_to_ramsey_p_shift": p_ram,
    }
    records.append(rec)

    print(
        f"  {label:18s} | Q{u:03d}<->Q{v:03d} (hop={h:2d}) | "
        f"Sync r0={r0:+.4f} (p_shift={p_shift:.3f}, peak={best_r:+.4f} @ {best_lag_shots:+4d} shots) | "
        f"Fast r={r_fast:+.4f} (p={p_fast:.1e}) | T1->Ramsey r={r_ram:+.4f} (p={p_ram:.3f})"
    )
    return rec


print("=== NEIGHBOR TLS SYNCHRONIZATION & SHARED-COUPLER CHECK (0 QPU SECONDS) ===")
for hub in [4, 53]:
    nbrs = np.where(hop_dist[hub] == 1)[0].tolist()
    print(f"\nHub Q{hub:03d} physical neighbors (hop=1): {[f'Q{n:03d}' for n in nbrs]}")
    for n in nbrs:
        tag = "TARGET PAIR" if (hub, n) in [(4, 3), (53, 54)] else "OPPOSITE CONTROL"
        inspect_pair(hub, n, tag)

nbrs36 = np.where(hop_dist[36] == 1)[0].tolist()
print(f"\nBonus Hub Q036 physical neighbors (hop=1): {[f'Q{n:03d}' for n in nbrs36]}")
for n in nbrs36:
    inspect_pair(36, n, "BONUS CONTROL")

print("\nDistant non-adjacent benchmark (two independent top telegraphers):")
rec_4_53 = inspect_pair(4, 53, "13-HOP BENCHMARK")
print(
    f"  -> Detrended Q004<->Q053: r0={rec_4_53['detrended_r0']:+.4f} "
    f"(p_shift={rec_4_53['detrended_p_shift']:.3f}, peak={rec_4_53['detrended_peak_r']:+.4f} "
    f"@ {rec_4_53['detrended_peak_lag_shots']:+d} shots) | "
    f"Edge-transition diff r={rec_4_53['edge_diff_r']:+.4f} (p={rec_4_53['edge_diff_p']:.3f})"
)

# Check chip-wide mean survival drift & Q123 recovery
chip_mean_blk = blk.mean(axis=1)
r_chip_trend, p_chip_trend = pearsonr(np.arange(n_bins), chip_mean_blk)
r_q123_trend, p_q123_trend = pearsonr(np.arange(n_bins), blk[:, 123])
print(
    f"\nChip-wide 156q mean survival drift: {chip_mean_blk[:10].mean():.4f} -> {chip_mean_blk[-10:].mean():.4f} "
    f"(r={r_chip_trend:+.4f}, p={p_chip_trend:.2e}); Q123 linear recovery r={r_q123_trend:+.3f} (p={p_q123_trend:.1e})"
)

# 2. Plot 1: Rolling 64-shot composite timelines for both hubs + immediate neighbors
plt.rcParams.update({
    "figure.facecolor": "#000000", "axes.facecolor": "#0A0A0D",
    "axes.edgecolor": "#2D3242", "text.color": "#F4F6FF",
    "axes.labelcolor": "#F4F6FF", "xtick.color": "#9BA0B4",
    "ytick.color": "#9BA0B4",
})

W = 64
kernel = np.ones(W) / W
shots_x = np.arange(W // 2, len(comp) - W // 2 + 1)

fig, axes = plt.subplots(2, 1, figsize=(13.2, 8.2), dpi=180, sharex=True)
configs = [
    (axes[0], 4,  3,  "Hub Q004 vs. Physical Neighbors (4-Delay Interleaved Survival)"),
    (axes[1], 53, 54, "Hub Q053 vs. Physical Neighbors (4-Delay Interleaved Survival)"),
]
ctrl_colors = ["#FFD600", "#A6ACCD", "#6E768A"]

for ax, hub, target, title in configs:
    nbrs = np.where(hop_dist[hub] == 1)[0].tolist()
    ax.plot(
        shots_x,
        np.convolve(comp[:, hub], kernel, mode="valid"),
        color="#FF4D00",
        lw=2.4,
        label=f"Q{hub:03d} (Primary TLS Hub)",
        zorder=4,
    )
    ax.plot(
        shots_x,
        np.convolve(comp[:, target], kernel, mode="valid"),
        color="#00E5FF",
        lw=2.1,
        label=f"Q{target:03d} (Target Neighbor)",
        zorder=3,
    )
    for idx, n in enumerate([x for x in nbrs if x != target]):
        ax.plot(
            shots_x,
            np.convolve(comp[:, n], kernel, mode="valid"),
            color=ctrl_colors[idx % len(ctrl_colors)],
            lw=1.4,
            ls="--",
            label=f"Q{n:03d} (Opposite-Side Control)",
            zorder=2,
        )
    ax.set_title(title, fontsize=11.5, fontweight="bold", pad=8)
    ax.set_ylabel("4-Delay Mean P(1)", fontsize=10.5, fontweight="bold")
    ax.set_xlim(0, len(comp))
    ax.set_ylim(0.0, 1.02)
    ax.grid(color="#1F2430", linestyle="--", linewidth=0.7)
    ax.legend(facecolor="#11131A", edgecolor="#2A3040", loc="lower right", fontsize=8.8)

axes[1].set_xlabel("Chronological Shot Index (0 → 2,047)", fontsize=10.5, fontweight="bold")
plt.tight_layout()
plt.savefig(OUT_PNG, dpi=180, facecolor="#000000")
plt.close(fig)

# 3. Plot 2: 2-Panel Circular Cross-Correlation & Chip-Wide Drift Audit (`marrakesh_tls_xcorr_audit.png`)
lags_shots = (np.arange(n_bins) - n_bins // 2) * B
fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(15.5, 5.4), dpi=180)
fig.suptitle(
    "Circular Time-Shift Cross-Correlation & Detrended Independence Audit (128 × 16-Shot Bins)",
    fontsize=13.5,
    fontweight="bold",
    color="#F4F6FF",
    y=0.98,
)

# Left panel: Circular cross-correlation vs lag
curves = [
    (np.fft.fftshift(circular_xcorr(blk[:, 4], blk[:, 3])), "#00E5FF", 2.0, "-", "Q004 ↔ Q003 (hop=1, r0=-0.10, p=0.66)"),
    (np.fft.fftshift(circular_xcorr(blk[:, 53], blk[:, 54])), "#FFD600", 2.0, "-", "Q053 ↔ Q054 (hop=1, r0=-0.08, p=0.48)"),
    (np.fft.fftshift(circular_xcorr(blk[:, 4], blk[:, 53])), "#FF4D00", 2.2, "-", "Q004 ↔ Q053 raw (13-hop, peak @ 0)"),
    (np.fft.fftshift(circular_xcorr(detrend(blk[:, 4]), detrend(blk[:, 53]))), "#FB7185", 1.8, "--", "Q004 ↔ Q053 detrended (peak @ +768)"),
]
ax_l.axvline(0, color="#94A3B8", linestyle=":", linewidth=1.2)
ax_l.axhline(0, color="#475569", linewidth=0.9)
for y_cc, col, lw, ls, lbl in curves:
    ax_l.plot(lags_shots, y_cc, color=col, linewidth=lw, linestyle=ls, label=lbl)
ax_l.scatter([0], [rec_4_53["sync_r0"]], color="#FF4D00", edgecolors="white", s=55, zorder=6)
ax_l.scatter([rec_4_53["detrended_peak_lag_shots"]], [rec_4_53["detrended_peak_r"]], color="#FB7185", edgecolors="white", s=55, zorder=6)
ax_l.annotate(
    "Detrended peak shifts\naway from 0 to +768 shots\n(edge diff p = 0.185)",
    xy=(rec_4_53["detrended_peak_lag_shots"], rec_4_53["detrended_peak_r"]),
    xytext=(150, 0.44),
    fontsize=8.2,
    fontweight="bold",
    color="#FECDD3",
    bbox=dict(boxstyle="round,pad=0.3", facecolor="#1C1917", edgecolor="#FB7185", alpha=0.95),
    arrowprops=dict(arrowstyle="->", color="#FB7185", lw=1.2),
)
ax_l.set_xlim(-1024, 1024)
ax_l.set_ylim(-0.48, 0.62)
ax_l.set_xlabel("Circular Time Lag (shots)", fontsize=10.2, fontweight="bold")
ax_l.set_ylabel("Circular Cross-Correlation r(lag)", fontsize=10.2, fontweight="bold")
ax_l.set_title("A. Circular Cross-Correlation vs. Lag (Zero-Lag Independence Check)", fontsize=11.0, fontweight="bold", pad=8)
ax_l.grid(color="#1F2430", linestyle="--", linewidth=0.7)
ax_l.legend(loc="lower left", fontsize=8.0, facecolor="#11131A", edgecolor="#2A3040")

# Right panel: Q123 monotonic TLS recovery + 156-qubit chip-mean survival drift
ax_r.plot(
    shots_x,
    np.convolve(comp[:, 123], kernel, mode="valid"),
    color="#34D399",
    lw=2.2,
    label=f"Q123 (#3 Telegrapher: monotonic recovery r={r_q123_trend:+.3f})",
)
ax_r.plot(
    shots_x,
    np.convolve(comp[:, 4], kernel, mode="valid"),
    color="#FF4D00",
    lw=1.6,
    alpha=0.85,
    label="Q004 (downward trend r=-0.359)",
)
ax_r.plot(
    shots_x,
    np.convolve(comp.mean(axis=1), kernel, mode="valid"),
    color="#E2E8F0",
    lw=2.0,
    ls="--",
    label=f"156-Qubit Chip Mean ({chip_mean_blk[:10].mean():.3f} → {chip_mean_blk[-10:].mean():.3f})",
)
ax_r.set_xlim(0, len(comp))
ax_r.set_ylim(0.05, 0.85)
ax_r.set_xlabel("Chronological Shot Index (0 → 2,047)", fontsize=10.2, fontweight="bold")
ax_r.set_ylabel("4-Delay Rolling Mean P(1)", fontsize=10.2, fontweight="bold")
ax_r.set_title("B. Slow Linear Drifts Driving Non-Stationary Overlap (Q123 vs. Q004 vs. Chip Mean)", fontsize=10.6, fontweight="bold", pad=8)
ax_r.grid(color="#1F2430", linestyle="--", linewidth=0.7)
ax_r.legend(loc="lower right", fontsize=8.2, facecolor="#11131A", edgecolor="#2A3040")

fig.subplots_adjust(left=0.06, right=0.98, top=0.88, bottom=0.12, wspace=0.20)
fig.savefig(OUT_XCORR_PNG, dpi=180, facecolor="#000000")
plt.close(fig)

OUT_JSON.write_text(
    json.dumps(
        {
            "delays_averaged": delays,
            "bin_size_B": B,
            "n_bins": n_bins,
            "rolling_window_W": W,
            "chip_mean_linear_trend": {
                "start_mean": float(chip_mean_blk[:10].mean()),
                "end_mean": float(chip_mean_blk[-10:].mean()),
                "r": float(r_chip_trend),
                "p": float(p_chip_trend),
            },
            "q123_linear_recovery": {
                "r": float(r_q123_trend),
                "p": float(p_q123_trend),
            },
            "pairs": records,
        },
        indent=2,
    ) + "\n",
    encoding="utf-8",
)
print(f"\nSaved neighbor sync plot -> {OUT_PNG.name}")
print(f"Saved xcorr audit plot -> {OUT_XCORR_PNG.name}")
print(f"Saved JSON summary -> {OUT_JSON.name}")
