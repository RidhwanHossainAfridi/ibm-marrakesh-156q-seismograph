# 156-Qubit Hardware Seismograph & Live Forensics Report (`ibm_marrakesh`)

- **Job ID:** `dc7d6dls2omc738jf94g`
- **Executed:** `2026-12-01T14:07:13Z` (`2026-12-01T20:07:13+06:00`)
- **Backend:** `ibm_marrakesh` (156-qubit Heron r2, `dt = 4.000 ns`, alignment `16 dt`)
- **Batch:** 8 circuits × 2,048 chronological shots = 16,384 total shots (locked 1-to-1 physical mapping `Q000–Q155`)
- **QPU Charge Time:** 8 seconds (`0.116682` resource units)

## 1. Visual Forensics

### 4-Panel Heavy-Hex Hardware Forensics Map
![4-Panel Heavy-Hex Forensics Map](marrakesh_forensics_map.png)

### Live $T_1$ Trajectories, TLS Drift Scatter & Cosmic-Ray Seismograph
![T1 Drift and Chronological Seismograph](marrakesh_seismograph_timeseries.png)

### Live Atomic TLS Telegraphing Timeline (`one_60us`, 80-Shot Rolling Window)
![TLS Telegraphing Timeline](marrakesh_tls_telegraph.png)

### TLS Telegraphing Heavy-Hex Map, Mechanism Audit & Interleaved Switching Proof
![TLS Deep Dive](marrakesh_tls_deep_dive.png)

### Hub `Q004` & `Q053` vs. Physical `hop = 1` Neighbors (Shared-Coupler Test)
![Neighbor Sync Timelines](marrakesh_tls_neighbor_sync.png)

### 128-Bin Circular Cross-Correlation & Detrended Independence Audit
![Circular Cross-Correlation Audit](marrakesh_tls_xcorr_audit.png)

## 2. Key Findings

1. **Chip-Wide Relaxation Shift Under Simultaneous Driving:** Across 154 fitted qubits, the simultaneous 156-qubit median live $T_1$ was **`113.3 µs`** versus IBM's isolated calibration median of **`167.3 µs`**.
2. **Severe Active TLS Drift (`0.10×`–`0.23×`) & Recoveries (`1.89×`–`3.93×`):**
   - Sharpest collapses: `Q065` (`23.8` vs. `239.8 µs`, `0.10×`), `Q153` (`30.8` vs. `216.8 µs`, `0.14×`), `Q133` (`27.2` vs. `181.8 µs`, `0.15×`), `Q053` (`50.1` vs. `302.5 µs`, `0.17×`), `Q004` (`32.2` vs. `177.6 µs`, `0.18×`).
   - Sharpest recoveries: `Q086` (`252.5` vs. `64.3 µs`, `3.93×`), `Q092` (`228.8` vs. `63.9 µs`, `3.58×`), `Q074` (`76.3` vs. `24.7 µs`, `3.09×`).
3. **Readout / Uncalibrated Outliers:** IBM's backend properties lacked calibrated `T1` entries for `Q082`, `Q094`, and `Q130`. Live measurements showed `Q130` flat near `0.52` across all delays (`47.6%` RO error), `Q094` degraded (`40.2%` RO error), and `Q082` decaying in ~9 µs (`35.1%` RO error). `Q119` exhibited severe excited-state SPAM error (`P(1) = 0.459` at `0 µs`).
4. **Six FDR-Confirmed (`q < 0.05`) Non-Adjacent Phase Ghost Bridges:** Testing all 11,914 non-adjacent pairs (`hop >= 2`) via two-sided Fisher's exact test + Benjamini–Hochberg FDR eliminated 100% of sparse `zero_0us` / `one_0us` raw Pearson spikes and confirmed:
   - `ramsey_30us`: `Q007 <-> Q009` (`hop=2`, `r=+0.1108`, `q=0.007`), `Q005 <-> Q007` (`hop=2`, `r=+0.1065`, `q=0.010`), `Q087 <-> Q107` (`hop=2`, `r=+0.0984`, `q=0.030`), `Q110 <-> Q112` (`hop=2`, `r=+0.0974`, `q=0.030`).
   - `ramsey_10us`: `Q131 <-> Q151` (`hop=2`, `r=+0.1056`, `q=0.049`), `Q131 <-> Q152` (`hop=3`, `r=+0.1063`, `q=0.049`).
5. **Live Atomic TLS Telegraphing & Fast-vs-Slow Mechanism Audit:**
   - Out of all 156 qubits in `one_60us`, **`Q004` (`Lag-1 r = +0.2083, +9.4σ`)** and **`Q053` (`Lag-1 r = +0.1865, +8.4σ`)** ranked #1 and #2 for active atomic Random Telegraph Switching (10 qubits total exceeded `+3.8σ`), jumping between `~0.80` healthy plateaus and `~0.15–0.25` low-$T_1$ floors across the 2,048 shots.
   - Cross-circuit block correlations (`r(one_60us, one_120us) = +0.916` on `Q004` and `+0.891` on `Q053`) proved IBM's Heron executor interleaves all 8 circuits shot-by-shot.
   - Decomposing `Q004 <-> Q053` showed `Slow-Drift r = +0.34` to `+0.49` across all 4 relaxation delays while `Fast Single-Shot r` dropped to `+0.005`–`+0.038` in `one_25us`/`one_120us`/`one_180us`—confirming slow TLS drift overlap rather than a 13-hop ghost wire.
   - In contrast, **all 6 FDR-confirmed Ramsey phase ghost bridges** remained strictly significant after 64-shot detrending (`Fast Single-Shot r = +0.0926` to `+0.1129`, `p = 3.0e-7` to `2.7e-5`, zero lag-1 memory), confirming true instantaneous non-adjacent phase crosstalk.
   - **Shared-Coupler & 128-Bin Circular Time-Shift Audit:** Neither `Q004 <-> Q003` (`r0 = -0.1007`, `p_shift = 0.656`) nor `Q053 <-> Q054` (`r0 = -0.0807`, `p_shift = 0.477`) showed shared-coupler $T_1$ lockstep (`Q003` displayed its own independent square-wave dip from shots `~1080–1550`, though `Q004` $T_1$ showed a mild dispersive nudge on `Q003`'s `ramsey_30us` phase at `r = +0.2235, p_shift = 0.031`). On the 13-hop `Q004 <-> Q053` pair, linear detrending shifted the circular cross-correlation peak away from zero to `+768 shots` (`+0.3576`), transition-edge first differences vanished (`r = +0.118, p = 0.185`), and across all 45 pairs of Top-10 telegraphers `p_shift = 0.016` gives BH-FDR `q = 0.72`—confirming independent local TLS defects.
6. **Cosmic-Ray / Burst Scan:** The deepest single-shot drop across all 6,144 relaxation shots (`one_60us`, `one_120us`, `one_180us`) was `one_60us` Shot `#1586` (`71/156` alive, `z = -4.17`), which recovered immediately on Shot `#1587` (`99/156`) and showed no spatial clustering (`54` dead-dead edges vs. `52.3` uniform random expectation). No multi-shot radiation impact crater occurred during this 8-second capture.

## 3. Protocol Circuit Templates
![Protocol Circuits](circuits/marrakesh_seismograph_protocol_circuits.png)

- **Raw Shot Matrix:** [../data/marrakesh_seismograph_raw.npz](../data/marrakesh_seismograph_raw.npz)
- **Hardware Metadata:** [../data/marrakesh_seismograph_meta.json](../data/marrakesh_seismograph_meta.json)
- **Structured Forensics JSON:** [marrakesh_forensics_summary.json](marrakesh_forensics_summary.json), [marrakesh_tls_telegraph_summary.json](marrakesh_tls_telegraph_summary.json), [marrakesh_tls_neighbor_sync_summary.json](marrakesh_tls_neighbor_sync_summary.json)
- **ASCII Circuit Diagrams:** [circuits/marrakesh_seismograph_protocol.txt](circuits/marrakesh_seismograph_protocol.txt)
