"""Generate supplementary forensic visuals for the 156-qubit ibm_marrakesh seismograph:
  1. `marrakesh_seismograph_timeseries.png`:
       - Panel A: Live T1 relaxation curves for standout outlier qubits vs. chip median
       - Panel B: Live vs. IBM Calibrated T1 scatter (TLS drops & recoveries)
       - Panel C: Chronological 2,048-shot cosmic-ray seismograph trace
  2. `results/circuits/marrakesh_seismograph_protocol_circuits.png` & `.txt`:
       - Representative 4-qubit slice of the 3 parallel sensor templates executed on all 156 qubits
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister

PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "results"
NPZ_PATH = DATA_DIR / "marrakesh_seismograph_raw.npz"
META_PATH = DATA_DIR / "marrakesh_seismograph_meta.json"
SUMMARY_PATH = RESULTS_DIR / "marrakesh_forensics_summary.json"
OUT_TS_PNG = RESULTS_DIR / "marrakesh_seismograph_timeseries.png"
CIRCUITS_DIR = RESULTS_DIR / "circuits"
OUT_CIRC_PNG = CIRCUITS_DIR / "marrakesh_seismograph_protocol_circuits.png"
OUT_CIRC_TXT = CIRCUITS_DIR / "marrakesh_seismograph_protocol.txt"


def generate_timeseries_plot() -> None:
    data = np.load(NPZ_PATH)
    meta = json.loads(META_PATH.read_text(encoding="utf-8"))
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))

    exp_delays = {e["name"]: e["actual_delay_us"] for e in meta["experiments"]}
    decay_keys = ["one_0us", "one_25us", "one_60us", "one_120us", "one_180us"]
    t_pts = np.array([exp_delays[k] for k in decay_keys], dtype=float)
    p1_curves = np.vstack([data[k].mean(axis=0) for k in decay_keys])  # (5, 156)

    cal_t1 = np.array([np.nan if v is None else float(v) for v in meta["cal_t1_us"]])
    live_t1 = np.array([np.nan if v is None else float(v) for v in summary["t1_summary"]["live_t1_us"]])

    plt.rcParams.update({
        "figure.facecolor": "#000000",
        "axes.facecolor": "#0A0A0D",
        "axes.edgecolor": "#2D3242",
        "text.color": "#F4F6FF",
        "axes.labelcolor": "#F4F6FF",
        "xtick.color": "#A3A8BC",
        "ytick.color": "#A3A8BC",
    })

    fig = plt.figure(figsize=(16.2, 9.8), dpi=180)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], hspace=0.34, wspace=0.22)
    fig.suptitle(
        f"ibm_marrakesh (156 Qubits) — T1 TLS Drift & Chronological Cosmic-Ray Seismograph (Job {meta['job_id']})",
        fontsize=14.5,
        fontweight="bold",
        color="#F4F6FF",
        y=0.975,
    )

    # --- Panel A: Outlier T1 Decay Curves ---
    ax1 = fig.add_subplot(gs[0, 0])
    chip_med = np.median(p1_curves, axis=1)
    q25 = np.percentile(p1_curves, 25, axis=1)
    q75 = np.percentile(p1_curves, 75, axis=1)
    ax1.fill_between(t_pts, q25, q75, color="#3B82F6", alpha=0.18, label="Chip IQR (25th–75th pct)")
    ax1.plot(t_pts, chip_med, color="#93C5FD", linestyle="--", linewidth=2.0, label="156-Qubit Median")

    highlights = [
        (112, "#FACC15", "o-", "Q112 (Champion: Live 230µs, Cal 381µs)"),
        (86,  "#34D399", "s-", "Q086 (Recovered 3.93×: Live 252µs, Cal 64µs)"),
        (65,  "#FB7185", "v-", "Q065 (TLS Drop 0.10×: Live 24µs, Cal 240µs)"),
        (26,  "#FF4D00", "D-", "Q026 (Acute TLS: Live 6µs, Cal 7µs)"),
        (130, "#A78BFA", "x--", "Q130 (Dead Readout: flat ~0.52)"),
    ]
    for q, col, fmt, lbl in highlights:
        ax1.plot(t_pts, p1_curves[:, q], fmt, color=col, linewidth=2.0, markersize=6.0, label=lbl)

    ax1.set_xlim(-5, 188)
    ax1.set_ylim(-0.03, 1.05)
    ax1.set_xlabel("Idle Wait Delay (µs)", fontsize=10.5, fontweight="bold")
    ax1.set_ylabel("Measured Excited Probability P(1)", fontsize=10.5, fontweight="bold")
    ax1.set_title("A. Live Energy-Decay Trajectories (Outliers vs. Chip Median)", fontsize=11.5, fontweight="bold", pad=8)
    ax1.grid(True, linestyle=":", color="#262A36", alpha=0.8)
    ax1.legend(loc="upper right", fontsize=8.0, facecolor="#11131A", edgecolor="#2D3242")

    # --- Panel B: Live vs Calibrated T1 Scatter ---
    ax2 = fig.add_subplot(gs[0, 1])
    both = np.isfinite(live_t1) & np.isfinite(cal_t1)
    ratio = live_t1[both] / cal_t1[both]
    lim = 420
    ax2.plot([0, lim], [0, lim], color="#64748B", linestyle="--", linewidth=1.3, label="1:1 (Live = Calibrated)")
    ax2.plot([0, lim], [0, 0.5 * lim], color="#FB7185", linestyle=":", linewidth=1.1, alpha=0.75, label="0.5× (Severe TLS Drop)")
    ax2.plot([0, lim / 2], [0, lim], color="#34D399", linestyle=":", linewidth=1.1, alpha=0.75, label="2.0× (TLS Recovery)")

    sc = ax2.scatter(
        cal_t1[both],
        live_t1[both],
        c=np.clip(ratio, 0.2, 2.0),
        cmap="coolwarm_r",
        vmin=0.35,
        vmax=1.65,
        s=52,
        edgecolors="#000000",
        linewidths=0.5,
        zorder=4,
    )
    annots = [
        (65, (8, -12)),
        (53, (8, 4)),
        (153, (-72, 7)),
        (86, (8, 4)),
        (92, (8, -12)),
        (112, (-55, 6)),
    ]
    for q, ofs in annots:
        if np.isfinite(live_t1[q]) and np.isfinite(cal_t1[q]):
            ax2.annotate(
                f"Q{q} ({live_t1[q]/cal_t1[q]:.2f}×)",
                (cal_t1[q], live_t1[q]),
                xytext=ofs,
                textcoords="offset points",
                fontsize=7.8,
                color="#F4F6FF",
                fontweight="bold",
            )
    ax2.set_xlim(0, lim)
    ax2.set_ylim(0, lim)
    ax2.set_xlabel("IBM Calibrated T1 (µs)", fontsize=10.5, fontweight="bold")
    ax2.set_ylabel("Live Simultaneous 156q Fitted T1 (µs)", fontsize=10.5, fontweight="bold")
    ax2.set_title(
        f"B. Live vs. Calibrated T1 Drift (Median {np.nanmedian(live_t1):.1f} vs. {np.nanmedian(cal_t1):.1f} µs)",
        fontsize=11.5,
        fontweight="bold",
        pad=8,
    )
    ax2.grid(True, linestyle=":", color="#262A36", alpha=0.8)
    ax2.legend(loc="upper left", fontsize=8.0, facecolor="#11131A", edgecolor="#2D3242")

    # --- Panel C: Chronological Shot-by-Shot Seismograph ---
    ax3 = fig.add_subplot(gs[1, :])
    shots_x = np.arange(meta["shots"])
    trace_specs = [
        ("one_60us",  "#38BDF8", "one_60us (mean 94.5 ± 5.65)"),
        ("one_120us", "#F59E0B", "one_120us (mean 67.9 ± 6.02)"),
        ("one_180us", "#F43F5E", "one_180us (mean 51.0 ± 5.63)"),
    ]
    for key, col, lbl in trace_specs:
        surv = data[key].sum(axis=1)
        mu, sd = surv.mean(), surv.std()
        ax3.plot(shots_x, surv, color=col, linewidth=0.65, alpha=0.82, label=lbl)
        ax3.axhline(mu - 3.0 * sd, color=col, linestyle=":", linewidth=0.9, alpha=0.55)

    # Annotate the deepest single-shot crash (Shot #1586 in one_60us)
    s60 = data["one_60us"].sum(axis=1)
    ax3.scatter([1586], [s60[1586]], color="#FFFFFF", edgecolors="#38BDF8", s=70, linewidths=1.8, zorder=6)
    ax3.annotate(
        f"Deepest Dip: Shot #1586 ({s60[1586]}/156 alive, z = -4.17)\nWindow [98, 71, 99] — no spatial clustering (no impact crater)",
        xy=(1586, s60[1586]),
        xytext=(1010, 108),
        fontsize=8.6,
        fontweight="bold",
        color="#E0F2FE",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#0F172A", edgecolor="#38BDF8", alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#38BDF8", lw=1.3),
    )

    ax3.set_xlim(0, meta["shots"] - 1)
    ax3.set_ylim(24, 122)
    ax3.set_xlabel("Chronological Shot Index (0 → 2,047)", fontsize=10.5, fontweight="bold")
    ax3.set_ylabel("Alive Qubits per Shot (out of 156)", fontsize=10.5, fontweight="bold")
    ax3.set_title(
        "C. Shot-by-Shot Radiation / Burst Seismograph (Dotted lines = -3σ thresholds; no multi-shot impact crater observed)",
        fontsize=11.5,
        fontweight="bold",
        pad=8,
    )
    ax3.grid(True, linestyle=":", color="#262A36", alpha=0.8)
    ax3.legend(loc="lower left", ncol=3, fontsize=8.8, facecolor="#11131A", edgecolor="#2D3242")

    fig.subplots_adjust(left=0.06, right=0.98, top=0.91, bottom=0.07)
    fig.savefig(OUT_TS_PNG, dpi=180, facecolor="#000000")
    plt.close(fig)
    print(f"Saved timeseries plot -> {OUT_TS_PNG}")


def generate_protocol_circuit_snapshot() -> None:
    """Render a clean 4-qubit slice of the 3 parallel sensor templates applied to all 156 qubits."""
    n_slice = 4
    specs = [
        ("1. Ground-State Readout (zero_0us, 0 µs)", "zero", 0),
        ("2. T1 Relaxation Sensor (one_120us, 30,000 dt = 120.0 µs)", "one", 30000),
        ("3. Ramsey Phase / Crosstalk (ramsey_30us, 7,504 dt = 30.0 µs)", "ramsey", 7504),
    ]

    circuits = []
    for title, mode, ticks in specs:
        q = QuantumRegister(n_slice, "q")
        c = ClassicalRegister(n_slice, "meas")
        qc = QuantumCircuit(q, c)
        if mode == "one":
            qc.x(q)
        elif mode == "ramsey":
            qc.h(q)
        if ticks > 0:
            qc.barrier(q)
            qc.delay(ticks, q, unit="dt")
            qc.barrier(q)
        if mode == "ramsey":
            qc.h(q)
        qc.measure(q, c)
        circuits.append((title, qc))

    plt.rcParams.update(plt.rcParamsDefault)
    fig, axes = plt.subplots(
        1,
        3,
        figsize=(17.5, 4.4),
        dpi=200,
        gridspec_kw={"width_ratios": [0.68, 1.05, 1.15]},
    )
    fig.patch.set_facecolor("white")
    for ax, (title, qc) in zip(axes, circuits):
        qc.draw(output="mpl", ax=ax, fold=-1, style="iqp")
        ax.set_title(title, fontsize=10.2, fontweight="bold", pad=10)
    fig.suptitle(
        "156-Qubit Seismograph Protocol — 3 Sensor Templates (Shown on 4-Qubit Slice; Locked 1:1 Across Q000–Q155)",
        fontsize=12.8,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.90), w_pad=1.4)
    CIRCUITS_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_CIRC_PNG, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    txt_lines = [
        "156-Qubit ibm_marrakesh Chip Seismograph — Circuit Templates",
        "Executed in parallel on all 156 physical qubits (initial_layout = [0..155], optimization_level = 0)",
        "Job ID: dc7d6dls2omc738jf94g | dt = 4.000 ns | alignment = 16 dt",
        "",
    ]
    for title, qc in circuits:
        txt_lines.append("=" * 72)
        txt_lines.append(title)
        txt_lines.append(str(qc.draw(output="text", fold=-1)))
        txt_lines.append("")
    OUT_CIRC_TXT.write_text("\n".join(txt_lines), encoding="utf-8")
    print(f"Saved circuit snapshot -> {OUT_CIRC_PNG} & {OUT_CIRC_TXT}")


if __name__ == "__main__":
    generate_timeseries_plot()
    generate_protocol_circuit_snapshot()
