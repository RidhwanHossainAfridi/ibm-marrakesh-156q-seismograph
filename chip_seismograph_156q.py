"""156-Qubit Chip Seismograph on ibm_marrakesh.

Turns all 156 physical qubits into a simultaneous live sensor array across 8 circuits
(2,048 chronological shots each = 16,384 total shots) to hunt for:
  1. Readout multiplexer crosstalk (0 us delay)
  2. Live vs. calibrated T1 anomalies (TLS defects)
  3. Non-adjacent "Ghost Bridges" (long-range crosstalk at hop >= 2)
  4. Shot-by-shot cosmic-ray / quasiparticle bursts

Usage:
    python chip_seismograph_156q.py             # Execute live on ibm_marrakesh
    python chip_seismograph_156q.py --validate  # Transpile + inspect locally (0s QPU usage)
"""

from __future__ import annotations

import argparse
from collections import deque
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
import qiskit
import qiskit_ibm_runtime
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

from ibm_quantum import get_service

try:
    from qiskit_ibm_runtime.executor_sampler import Sampler
except ImportError:
    from qiskit_ibm_runtime import SamplerV2 as Sampler

SHOTS = 2048
PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_NPZ = DATA_DIR / "marrakesh_seismograph_raw.npz"
OUTPUT_META = DATA_DIR / "marrakesh_seismograph_meta.json"

EXPERIMENTS = [
    ("zero_0us",    "zero",   0),
    ("one_0us",     "one",    0),
    ("one_25us",    "one",   25),
    ("one_60us",    "one",   60),
    ("one_120us",   "one",  120),
    ("one_180us",   "one",  180),
    ("ramsey_10us", "ramsey", 10),
    ("ramsey_30us", "ramsey", 30),
]


def get_aligned_dt_ticks(delay_us: float, dt: float, alignment: int) -> int:
    if delay_us <= 0:
        return 0
    raw_ticks = (delay_us * 1e-6) / dt
    ticks = int(round(raw_ticks / alignment)) * alignment
    return max(alignment, ticks)


def build_seismograph_circuit(n_qubits: int, mode: str, delay_ticks: int, name: str = "") -> QuantumCircuit:
    q = QuantumRegister(n_qubits, "q")
    c = ClassicalRegister(n_qubits, "meas")
    qc = QuantumCircuit(q, c, name=name or f"{mode}_{delay_ticks}dt")

    if mode == "one":
        qc.x(q)
    elif mode == "ramsey":
        qc.h(q)

    if delay_ticks > 0:
        qc.barrier(q)
        qc.delay(delay_ticks, q, unit="dt")
        qc.barrier(q)

    if mode == "ramsey":
        qc.h(q)

    qc.measure(q, c)
    return qc


def bitarray_to_bool_matrix(bit_array) -> np.ndarray:
    """Returns shape (shots, n_qubits) where col i = physical qubit i."""
    if hasattr(bit_array, "to_bool_array"):
        return bit_array.to_bool_array(order="little")
    strings = bit_array.get_bitstrings()
    return np.array([[ch == "1" for ch in reversed(s)] for s in strings], dtype=bool)


def compute_hop_distances(n_qubits: int, edges: list[tuple[int, int]]) -> np.ndarray:
    adj = [[] for _ in range(n_qubits)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    dist = np.full((n_qubits, n_qubits), 999, dtype=np.int16)
    for src in range(n_qubits):
        dist[src, src] = 0
        dq = deque([src])
        while dq:
            u = dq.popleft()
            for v in adj[u]:
                if dist[src, v] == 999:
                    dist[src, v] = dist[src, u] + 1
                    dq.append(v)
    return dist


def _safe_prop(fn, qubit: int, scale: float = 1.0) -> float | None:
    try:
        val = fn(qubit)
        return float(val * scale) if val is not None else None
    except Exception:
        return None


def run_seismograph(validate_only: bool = False) -> None:
    # 1. Connect to ibm_marrakesh & read live hardware timing + calibration
    service = get_service()
    backend = service.backend("ibm_marrakesh")
    n_qubits = backend.num_qubits

    dt = getattr(backend.target, "dt", None) or getattr(backend, "dt", 4e-9)
    p_align = getattr(backend.target, "pulse_alignment", 1) or 1
    a_align = getattr(backend.target, "acquire_alignment", 1) or 1
    align = int(np.lcm(np.lcm(p_align, a_align), 16))
    edges = [tuple(int(x) for x in e) for e in backend.coupling_map.get_edges()]
    hop_dist = compute_hop_distances(n_qubits, edges)

    # Snapshot IBM's reported T1, T2, and readout error for comparison
    props = backend.properties()
    cal_t1_us = [_safe_prop(props.t1, i, 1e6) if props else None for i in range(n_qubits)]
    cal_t2_us = [_safe_prop(props.t2, i, 1e6) if props else None for i in range(n_qubits)]
    cal_ro = [_safe_prop(props.readout_error, i, 1.0) if props else None for i in range(n_qubits)]
    cal_last_update = props.last_update_date.isoformat() if props and getattr(props, "last_update_date", None) else None

    # Save 2D chip coordinates if exposed by backend configuration
    coords = None
    try:
        cfg = backend.configuration()
        if hasattr(cfg, "coords") and cfg.coords is not None:
            coords = [[float(c[0]), float(c[1])] for c in cfg.coords]
    except Exception:
        coords = None

    print(f"Target: {backend.name} ({n_qubits} qubits) | dt={dt*1e9:.3f} ns | align={align} dt")

    # 2. Build & transpile all 8 circuits with locked 1-to-1 physical qubit mapping
    circuits = []
    actual_delays_us = []
    delay_ticks_list = []
    for name, mode, d_us in EXPERIMENTS:
        ticks = get_aligned_dt_ticks(d_us, dt, align)
        delay_ticks_list.append(ticks)
        actual_delays_us.append(ticks * dt * 1e6)
        circuits.append(build_seismograph_circuit(n_qubits, mode, ticks, name=name))

    pm = generate_preset_pass_manager(
        backend=backend,
        optimization_level=0,
        initial_layout=list(range(n_qubits)),
    )
    isa_circuits = pm.run(circuits)

    # Verify strict 1-to-1 layout and preserved delays before submitting
    for idx, ((name, mode, _), isa_c, ticks) in enumerate(zip(EXPERIMENTS, isa_circuits, delay_ticks_list)):
        ops = dict(isa_c.count_ops())
        layout_map = [isa_c.layout.initial_index_layout()[q] for q in range(n_qubits)]
        assert layout_map == list(range(n_qubits)), f"Layout mismatch on {name}!"
        if ticks > 0:
            assert ops.get("delay", 0) == n_qubits, f"Expected {n_qubits} delays on {name}, got {ops.get('delay', 0)}"
        if validate_only:
            print(f"  [VALID] {name:12s} | delay={actual_delays_us[idx]:5.1f} us ({ticks:5d} dt) | ops={ops}")

    if validate_only:
        print(f"Calibration snapshot: valid T1={sum(x is not None for x in cal_t1_us)}/{n_qubits}, "
              f"median T1={np.nanmedian([x for x in cal_t1_us if x is not None]):.1f} us, "
              f"coords={'present' if coords else 'unavailable'}")
        print("Validation passed! Ready for live execution.")
        return

    # 3. Execute in a single job
    sampler = Sampler(mode=backend)
    job = sampler.run(isa_circuits, shots=SHOTS)
    job_id = job.job_id()
    print(f"Submitted Job ID: {job_id} ({len(isa_circuits)} circuits x {SHOTS} shots)...", flush=True)
    result = job.result()
    now_utc = datetime.now(timezone.utc)
    now_local = now_utc.astimezone()

    # 4. Extract chronological shot matrices & save raw data offline
    all_mats = {}
    for idx, (name, _, _) in enumerate(EXPERIMENTS):
        all_mats[name] = bitarray_to_bool_matrix(result[idx].data.meas)

    # Fetch QPU usage & remaining quota
    job_usage_s = None
    try:
        job_usage_s = job.usage()
    except Exception as exc:
        print(f"Job usage unavailable: {exc}")

    job_usage_metrics = None
    try:
        job_usage_metrics = job.metrics().get("usage")
    except Exception as exc:
        print(f"Job metrics unavailable: {exc}")

    account_usage = None
    try:
        account_usage = service.usage()
    except Exception as exc:
        print(f"Account usage unavailable: {exc}")

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUTPUT_NPZ, **all_mats, hop_dist=hop_dist)
    with open(OUTPUT_META, "w", encoding="utf-8") as f:
        json.dump(
            {
                "backend": backend.name,
                "job_id": job_id,
                "timestamp_utc": now_utc.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "timestamp_local": now_local.isoformat(timespec="seconds"),
                "n_qubits": n_qubits,
                "shots": SHOTS,
                "dt_sec": dt,
                "alignment_dt": align,
                "calibration_last_update": cal_last_update,
                "experiments": [
                    {
                        "name": e[0],
                        "mode": e[1],
                        "requested_delay_us": e[2],
                        "actual_delay_us": actual_delays_us[i],
                        "delay_ticks_dt": delay_ticks_list[i],
                    }
                    for i, e in enumerate(EXPERIMENTS)
                ],
                "edges": edges,
                "coords": coords,
                "cal_t1_us": cal_t1_us,
                "cal_t2_us": cal_t2_us,
                "cal_readout_err": cal_ro,
                "usage": {
                    "qpu_charge_time_seconds": job_usage_s,
                    "resource_units": (job_usage_metrics or {}).get("value"),
                    "quota_consumed_seconds": (account_usage or {}).get("usage_consumed_seconds"),
                    "quota_limit_seconds": (account_usage or {}).get("usage_limit_seconds"),
                    "quota_remaining_seconds": (account_usage or {}).get("usage_remaining_seconds"),
                },
                "versions": {
                    "qiskit": qiskit.__version__,
                    "qiskit_ibm_runtime": qiskit_ibm_runtime.__version__,
                },
            },
            f,
            indent=2,
        )
    print(f"Saved raw dataset -> {OUTPUT_NPZ.name} & {OUTPUT_META.name}\n")

    # 5. Immediate Forensic Report
    print("=== 1. CHIP-WIDE SURVIVAL & COHERENCE SUMMARY ===")
    for i, (name, _, _) in enumerate(EXPERIMENTS):
        m = all_mats[name].astype(np.float32)
        p1 = m.mean(axis=0)
        print(
            f"  {name:12s} ({actual_delays_us[i]:5.1f} us) | Mean P(1)={p1.mean():.4f} | "
            f"Min={p1.min():.3f} (Q{p1.argmin():03d}) | Max={p1.max():.3f} (Q{p1.argmax():03d})"
        )

    print("\n=== 2. TOP NON-ADJACENT 'GHOST BRIDGES' (Hop >= 2, |r| > 0.10) ===")
    for name in ["zero_0us", "one_0us", "one_120us", "ramsey_30us"]:
        x = all_mats[name].astype(np.float64)
        std = x.std(axis=0)
        valid = std > 1e-9
        corr = np.zeros((n_qubits, n_qubits))
        if valid.sum() > 1:
            sub = np.corrcoef(x[:, valid], rowvar=False)
            idx_v = np.where(valid)[0]
            corr[np.ix_(idx_v, idx_v)] = np.nan_to_num(sub)

        ghosts = []
        for i in range(n_qubits):
            for j in range(i + 1, n_qubits):
                if hop_dist[i, j] >= 2 and abs(corr[i, j]) > 0.10:
                    ghosts.append((abs(corr[i, j]), corr[i, j], i, j, int(hop_dist[i, j])))
        ghosts.sort(reverse=True)
        print(f"  [{name}] Found {len(ghosts)} non-adjacent pairs with |r| > 0.10 (5-sigma ~ 0.11):")
        for _, r, i, j, h in ghosts[:5]:
            print(f"      Q{i:03d} <-> Q{j:03d} | hop={h:2d} | r={r:+.4f} (z={abs(r)*np.sqrt(SHOTS):.1f} sigma)")

    print("\n=== 3. COSMIC-RAY / CORRELATED BURST SCAN (Shot-by-Shot Crashes) ===")
    for name in ["one_60us", "one_120us", "one_180us"]:
        m = all_mats[name]
        survivors = m.sum(axis=1)
        mu, sd = survivors.mean(), survivors.std()
        z_scores = (survivors - mu) / (sd + 1e-9)
        worst_idx = np.argsort(z_scores)[:3]
        print(f"  [{name}] Survivors/shot: mean={mu:.1f}, std={sd:.2f} | Deepest single-shot drops:")
        for s_idx in worst_idx:
            lo, hi = max(0, s_idx - 1), min(SHOTS, s_idx + 2)
            window = [int(survivors[k]) for k in range(lo, hi)]
            print(f"      Shot #{s_idx:4d}: {survivors[s_idx]:3d}/156 alive (z={z_scores[s_idx]:+.2f}) | window={window}")

    print("\n=== 4. QPU USAGE & MONTHLY QUOTA ===")
    print(f"  Job QPU usage (s): {job_usage_s} (resource_units: {(job_usage_metrics or {}).get('value')})")
    if account_usage:
        print(
            f"  Account quota: consumed={account_usage.get('usage_consumed_seconds')}s / "
            f"{account_usage.get('usage_limit_seconds')}s "
            f"(remaining={account_usage.get('usage_remaining_seconds')}s)"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="156-Qubit Chip Seismograph on ibm_marrakesh")
    parser.add_argument("--validate", action="store_true", help="Transpile and validate locally without QPU execution")
    args = parser.parse_args()
    run_seismograph(validate_only=args.validate)
