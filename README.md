# 156-Qubit Hardware Seismograph & Live Forensics (`ibm_marrakesh`)

Turning all **156 physical qubits** of IBM Quantum's Heron r2 superconducting processor (`ibm_marrakesh`) into a simultaneous live sensor array in a single **8-second** QPU job (**16,384 chronological shots** across 8 circuits), capturing the full `(8, 2048, 156)` shot-by-shot dataset to hunt offline for:

1. **Active Two-Level System (TLS) $T_1$ Defects & Recoveries** (live simultaneous $T_1$ vs. IBM's calibration snapshot)
2. **Non-Adjacent "Ghost Bridges"** across all **11,914 unwired qubit pairs** (`hop >= 2`), rigorously filtered with two-sided **Fisher's exact tests + Benjamini–Hochberg FDR**
3. **Readout / Uncalibrated Qubit Failures** (`0 µs` SPAM diagnostics)
4. **Cosmic-Ray / Quasiparticle Radiation Bursts** (chronological shot-by-shot survival seismograph + spatial clustering audit)

![4-Panel Live Hardware Forensics Map of ibm_marrakesh](results/marrakesh_forensics_map.png)

---

## Executive Summary (Job `dc7d6dls2omc738jf94g`)

| Metric | Live `ibm_marrakesh` Result |
| :--- | :--- |
| **Backend** | `ibm_marrakesh` (156-qubit Heron r2, `dt = 4.000 ns`, alignment `16 dt`) |
| **IBM Quantum Job ID** | `dc7d6dls2omc738jf94g` (`2026-12-01T14:07:13Z`) |
| **Protocol** | 8 circuits × 2,048 chronological shots (16,384 total shots; 1-to-1 locked layout `Q000–Q155`) |
| **QPU Charge Time** | **8 seconds** (`0.116682` resource units) |
| **Live vs. Calibrated Median $T_1$** | **`113.3 µs`** live (154/156 fitted) vs. **`167.3 µs`** IBM isolated calibration median |
| **Worst Active TLS Collapse** | **`Q065`**: `23.8 µs` live vs. `239.8 µs` calibrated (**`0.10×`**, 10× drop) |
| **Biggest TLS Recovery** | **`Q086`**: `252.5 µs` live vs. `64.3 µs` calibrated (**`3.93×`** recovery) |
| **Uncalibrated / Broken Readout** | `Q130` (flat ~52% coin flip), `Q094` (`40.2%` RO error), `Q082` (`35.1%` RO error, ~9 µs live $T_1$) |
| **FDR-Confirmed Ghost Bridges (`q < 0.05`)** | **6 non-adjacent phase-crosstalk bridges** (4 in `ramsey_30us`, 2 in `ramsey_10us`; **0** at `0 µs`; all verified as instantaneous single-shot coupling, `Fast r = +0.093..+0.113`) |
| **Live Atomic TLS Telegraphing** | **10 qubits > +3.8σ** lag-1 memory in `one_60us`; led by **`Q004` (`+9.4σ`)** & **`Q053` (`+8.4σ`)**, tracked across all 4 shot-interleaved delays (`r = +0.89..+0.92`) |
| **Cosmic-Ray / Burst Scan** | Deepest dip: `one_60us` Shot `#1586` (`71/156` alive, `z = -4.17`), immediate recovery `[98, 71, 99]`, no spatial clustering (no impact crater observed) |
| **Software** | `qiskit 2.6.2`, `qiskit-ibm-runtime 0.52.1`, `scipy`, `matplotlib` |

---

## Live $T_1$ TLS Drift & Chronological Seismograph

![T1 Decay Curves, Live vs Calibrated T1 Scatter, and Chronological Seismograph](results/marrakesh_seismograph_timeseries.png)

### 1. Chip-Wide Survival & Coherence Summary

| Circuit | Gate Sequence (All 156 Qubits) | Actual Delay | Mean `P(1)` | Min `P(1)` | Max `P(1)` |
| :--- | :--- | ---: | ---: | :--- | :--- |
| `zero_0us` | `Measure` | `0.0 µs` | `0.0240` | `0.000` (`Q034`) | `0.509` (`Q130`) |
| `one_0us` | `X → Measure` | `0.0 µs` | `0.9557` | `0.459` (`Q119`) | `0.996` (`Q005`) |
| `one_25us` | `X → Delay → Measure` | `25.0 µs` | `0.7626` | `0.028` (`Q026`) | `0.929` (`Q006`) |
| `one_60us` | `X → Delay → Measure` | `60.0 µs` | `0.6061` | `0.010` (`Q026`) | `0.844` (`Q006`) |
| `one_120us` | `X → Delay → Measure` | `120.0 µs` | `0.4353` | `0.010` (`Q026`) | `0.730` (`Q112`) |
| `one_180us` | `X → Delay → Measure` | `180.0 µs` | `0.3271` | `0.009` (`Q026`) | `0.618` (`Q112`) |
| `ramsey_10us` | `H → Delay → H → Measure` | `10.0 µs` | `0.2640` | `0.041` (`Q054`) | `0.864` (`Q064`) |
| `ramsey_30us` | `H → Delay → H → Measure` | `30.0 µs` | `0.4533` | `0.138` (`Q054`) | `0.802` (`Q010`) |

### 2. Biggest Live vs. Calibrated $T_1$ Outliers (TLS Candidates)

Fitting $P_1(t) = a e^{-t/T_1} + b$ across `0–180 µs` on all 154 measurable qubits exposes dramatic real-time Two-Level System (TLS) fluctuations relative to IBM's calibration log:

| Category | Qubit | Live $T_1$ (µs) | IBM Calibrated $T_1$ (µs) | Live / Cal Ratio |
| :--- | :--- | ---: | ---: | ---: |
| **Worst Drop (Active TLS)** | `Q065` | `23.8` | `239.8` | **`0.10×`** |
| **Worst Drop (Active TLS)** | `Q153` | `30.8` | `216.8` | **`0.14×`** |
| **Worst Drop (Active TLS)** | `Q133` | `27.2` | `181.8` | **`0.15×`** |
| **Worst Drop (Active TLS)** | `Q053` | `50.1` | `302.5` | **`0.17×`** |
| **Worst Drop (Active TLS)** | `Q004` | `32.2` | `177.6` | **`0.18×`** |
| **Biggest Gain (TLS Cleared)** | `Q086` | `252.5` | `64.3` | **`3.93×`** |
| **Biggest Gain (TLS Cleared)** | `Q092` | `228.8` | `63.9` | **`3.58×`** |
| **Biggest Gain (TLS Cleared)** | `Q074` | `76.3` | `24.7` | **`3.09×`** |
| **Biggest Gain (TLS Cleared)** | `Q141` | `155.6` | `75.2` | **`2.07×`** |
| **Biggest Gain (TLS Cleared)** | `Q067` | `234.6` | `124.0` | **`1.89×`** |

*(Three qubits—`Q082`, `Q094`, `Q130`—had no calibrated $T_1$ entry in IBM's backend properties; live sweeps showed `Q130` stuck at a 50/50 readout coin flip, `Q094` severely degraded with 40.2% readout error, and `Q082` decaying within ~9 µs with 35.1% readout error.)*

---

## 3. Fisher-Exact + BH-FDR Ghost Bridges (11,914 Non-Adjacent Pairs)

A key methodological lesson from this dataset: naive Pearson correlation on sparse `0 µs` ground-state data (`P(1) ≈ 0.004`) flags 66 apparent `|r| > 0.10` pairs—such as `Q008 <-> Q055` (`r = +0.3327`)—that collapse to **1 single overlapping shot** (`tbl = (2039, 8, 0, 1)`).

Applying two-sided **Fisher's exact tests + Benjamini–Hochberg FDR** across all **11,914 non-adjacent pairs (`hop >= 2`)** cleanly eliminates **100%** of sparse `zero_0us` and `one_0us` false positives (`0` pairs with `q < 0.20`) and isolates **6 strictly confirmed (`q < 0.05`) phase-evolution ghost bridges**:

| Circuit | Status | Qubit Pair | Lattice Hops | Pearson `r` | Fisher `p` | BH-FDR `q` | Contingency `(00, 01, 10, 11)` |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| `ramsey_30us` | **CONFIRMED** | `Q007 <-> Q009` | 2 | `+0.1108` | `5.63e-07` | **`0.007`** | `(675, 363, 547, 463)` |
| `ramsey_30us` | **CONFIRMED** | `Q005 <-> Q007` | 2 | `+0.1065` | `1.72e-06` | **`0.010`** | `(864, 753, 174, 257)` |
| `ramsey_30us` | **CONFIRMED** | `Q087 <-> Q107` | 2 | `+0.0984` | `9.78e-06` | **`0.030`** | `(392, 545, 359, 752)` |
| `ramsey_30us` | **CONFIRMED** | `Q110 <-> Q112` | 2 | `+0.0974` | `1.01e-05` | **`0.030`** | `(793, 783, 183, 289)` |
| `ramsey_10us` | **CONFIRMED** | `Q131 <-> Q151` | 2 | `+0.1056` | `6.88e-06` | **`0.049`** | `(1468, 360, 146, 74)` |
| `ramsey_10us` | **CONFIRMED** | `Q131 <-> Q152` | 3 | `+0.1063` | `8.16e-06` | **`0.049`** | `(1644, 184, 174, 46)` |
| `one_60us` | *Borderline* | `Q004 <-> Q053` | 13 | `+0.0957` | `1.61e-05` | `0.099` | `(702, 773, 212, 361)` |
| `one_60us` | *Borderline* | `Q080 <-> Q148` | 14 | `+0.0966` | `1.66e-05` | `0.099` | `(199, 598, 213, 1038)` |

- **Physical Interpretation:** All 6 strictly confirmed bridges appear **exclusively in Ramsey phase-evolution circuits** (`ramsey_10us` and `ramsey_30us`), have balanced contingency tables, and sit at `hop = 2` (or `hop = 3`), exposing next-nearest-neighbor residual $ZZ$ / stray microwave phase coupling—most strikingly symmetric pairs `Q005–Q007–Q009` and `Q131–Q151/Q152`.
- **Borderline `Q004 <-> Q053` Resolved Below:** Decomposing `Q004 <-> Q053` into slow 64-shot time-drift versus instantaneous single-shot correlation (Section 4) proves it is **not** a 13-hop ghost wire—instead, `Q004` and `Q053` are the **#1 and #2 actively telegraphing atomic TLS defects** across the entire 156-qubit processor.

---

## 4. Live Atomic TLS Telegraphing, Shot-Interleaving & Mechanism Audit

Scanning all 156 qubits chronologically in `one_60us` (`tls_telegraph_check.py`) catches **live Random Telegraph Switching (RTS)** of microscopic atomic oxide defects inside the cryostat mid-job—jumping between healthy `~0.80` survival plateaus and collapsed `~0.15–0.25` floors during the 8-second capture:

![Live Atomic TLS Telegraphing Rolling Survival Timeline](results/marrakesh_tls_telegraph.png)

![TLS Telegraphing Map, Bridge Audit, and Cross-Delay Interleaving Proof](results/marrakesh_tls_deep_dive.png)

### 4.1 Top 10 Active Telegraphing Qubits (`one_60us` Lag-1 Autocorrelation)

| Rank | Qubit | Lag-1 `r` | Significance | Lag-5 `r` | Mean `P(1)` | Cross-Delay `r(60µs, 120µs)` |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 1 | **`Q004`** | **`+0.2083`** | **`+9.4σ`** | `+0.2125` | `0.280` | **`+0.916`** |
| 2 | **`Q053`** | **`+0.1865`** | **`+8.4σ`** | `+0.1858` | `0.554` | **`+0.891`** |
| 3 | `Q123` | `+0.1466` | `+6.6σ` | `+0.1044` | `0.549` | `+0.845` |
| 4 | `Q036` | `+0.1357` | `+6.1σ` | `+0.0698` | `0.289` | `+0.825` |
| 5 | `Q075` | `+0.1123` | `+5.1σ` | `+0.1007` | `0.521` | `+0.879` |
| 6 | `Q013` | `+0.1061` | `+4.8σ` | `+0.1252` | `0.546` | `+0.902` |
| 7 | `Q003` | `+0.0992` | `+4.5σ` | `+0.0905` | `0.708` | `+0.875` |
| 8 | `Q054` | `+0.0848` | `+3.8σ` | `+0.0619` | `0.717` | `+0.644` |
| 9 | `Q037` | `+0.0846` | `+3.8σ` | `+0.0361` | `0.324` | — |
| 10 | `Q050` | `+0.0832` | `+3.8σ` | `+0.0521` | `0.619` | — |

*(The `r = +0.83..+0.92` lockstep across separate circuits `one_25us`, `one_60us`, `one_120us`, `one_180us` proves IBM's Heron executor **interleaves all 8 circuits shot-by-shot**, letting all four relaxation delays watch the exact same atomic defect transitions simultaneously.)*

### 4.2 Slow-Drift vs. Fast Single-Shot Audit (`Q004 <-> Q053` vs. 6 Confirmed Ramsey Bridges)

Splitting each pair into **64-shot time-bin averages (`Slow-Drift r`)** vs. **block-detrended residuals (`Fast Single-Shot r`)** cleanly separates slow TLS wandering from genuine instantaneous hardware crosstalk:

| Circuit | Qubit Pair | Raw `r` | Slow-Drift `r` (64-shot bins) | Fast Single-Shot `r` (detrended) | Verdict |
| :--- | :--- | ---: | ---: | ---: | :--- |
| `ramsey_30us` | **`Q007 <-> Q009`** | `+0.1108` | `-0.027` (`p=8.8e-1`) | **`+0.1129` (`p=3.0e-7`)** | **Instantaneous `hop=2` phase crosstalk** |
| `ramsey_30us` | **`Q005 <-> Q007`** | `+0.1065` | `+0.161` (`p=3.8e-1`) | **`+0.1057` (`p=1.6e-6`)** | **Instantaneous `hop=2` phase crosstalk** |
| `ramsey_30us` | **`Q087 <-> Q107`** | `+0.0984` | `+0.270` (`p=1.3e-1`) | **`+0.0952` (`p=1.6e-5`)** | **Instantaneous `hop=2` phase crosstalk** |
| `ramsey_30us` | **`Q110 <-> Q112`** | `+0.0974` | `+0.252` (`p=1.6e-1`) | **`+0.0926` (`p=2.7e-5`)** | **Instantaneous `hop=2` phase crosstalk** |
| `ramsey_10us` | **`Q131 <-> Q151`** | `+0.1056` | `+0.110` (`p=5.5e-1`) | **`+0.1056` (`p=1.7e-6`)** | **Instantaneous `hop=2` phase crosstalk** |
| `ramsey_10us` | **`Q131 <-> Q152`** | `+0.1063` | `+0.004` (`p=9.8e-1`) | **`+0.1079` (`p=9.8e-7`)** | **Instantaneous `hop=3` phase crosstalk** |
| `one_25us` | `Q004 <-> Q053` | `+0.0455` | **`+0.3915`** (`p=2.7e-2`) | `+0.0052` (`p=8.2e-1`) | Slow TLS drift overlap |
| `one_60us` | `Q004 <-> Q053` | `+0.0957` | **`+0.3368`** (`p=5.9e-2`) | `+0.0610` (`p=5.8e-3`) | Slow TLS drift overlap |
| `one_120us` | `Q004 <-> Q053` | `+0.0816` | **`+0.4949`** (`p=4.0e-3`) | `+0.0380` (`p=8.6e-2`) | Slow TLS drift overlap |
| `one_180us` | `Q004 <-> Q053` | `+0.0502` | **`+0.3384`** (`p=5.8e-2`) | `+0.0136` (`p=5.4e-1`) | Slow TLS drift overlap |

- **Takeaway:** All 6 FDR-confirmed Ramsey bridges stay intact after removing slow drift (`Fast r = +0.093` to `+0.113`, `p ≤ 2.7e-5`, zero lag-1 memory), confirming true instantaneous single-shot phase crosstalk. Meanwhile `Q004 <-> Q053` is dominated by slow 64-shot time-drift (`+0.34` to `+0.49` across all 4 interleaved delays) caused by simultaneous RTS telegraphing on the chip's two most active TLS qubits.

### 4.3 Shared-Coupler Localization & 128-Bin Circular Time-Shift Independence Audit

Using 4-delay interleaved survival composites (`one_25us`, `one_60us`, `one_120us`, `one_180us`), opposite-side `hop = 1` physical neighbor controls, and exact 128-bin circular time-shift permutation tests (`tls_neighbor_sync_check.py`), we directly tested whether `Q004` or `Q053` shares a defect with its immediate neighbors—and audited the 13-hop `Q004 <-> Q053` zero-lag overlap:

![Hub Q004 and Q053 vs Physical Neighbors](results/marrakesh_tls_neighbor_sync.png)

![Circular Cross-Correlation and Detrended Independence Audit](results/marrakesh_tls_xcorr_audit.png)

| Role | Pair | Hop | Sync `r(0)` | `p_shift` | Global Peak `r` @ Lag | Fast Residual `r` | `T1 → Ramsey30` `r` (`p_shift`) |
| :--- | :--- | ---: | ---: | ---: | :--- | ---: | :--- |
| Target Pair | `Q004 <-> Q003` | 1 | `-0.1007` | `0.656` | `+0.3813` @ `-208` | `+0.0158` (`p=0.47`) | **`+0.2235`** (`p=0.031`) |
| Opposite Control | `Q004 <-> Q005` | 1 | `-0.0985` | `0.312` | `+0.2552` @ `-544` | `-0.0034` (`p=0.88`) | `+0.0801` (`p=0.430`) |
| Target Pair | `Q053 <-> Q054` | 1 | `-0.0807` | `0.477` | `+0.4395` @ `-800` | `+0.0080` (`p=0.72`) | `+0.0836` (`p=0.328`) |
| Opposite Control | `Q053 <-> Q052` | 1 | `+0.0296` | `0.789` | `+0.2629` @ `-96` | `+0.0240` (`p=0.28`) | `+0.1754` (`p=0.078`) |
| Opposite Control | `Q053 <-> Q039` | 1 | `-0.1732` | `0.039` | `-0.2138` @ `-64` | `+0.0225` (`p=0.31`) | `-0.1838` (`p=0.062`) |
| 13-Hop Benchmark (Raw) | `Q004 <-> Q053` | 13 | `+0.3793` | `0.008` | `+0.3793` @ `0` | `-0.0265` (`p=0.23`) | `-0.1216` (`p=0.203`) |
| 13-Hop Benchmark (Detrended) | `Q004 <-> Q053` | 13 | `+0.3475` | `0.016` | `+0.3576` @ **`+768`** | Edge diff: `+0.118` (`p=0.185`) | — |

- **No Shared-Coupler $T_1$ Telegraphing:** Neither `Q004 <-> Q003` (`p_shift = 0.656`) nor `Q053 <-> Q054` (`p_shift = 0.477`) exhibits synchronized $T_1$ switching—`Q003` displays its own independent square-wave TLS dip (`shots ~1080–1550`) completely out of phase with `Q004`. (`Q004` does show a mild cross-domain dispersive nudge on `Q003`'s `ramsey_30us` phase at `r = +0.2235, p_shift = 0.031`, absent on opposite neighbor `Q005`.)
- **Independent Local Defects Confirmed on `Q004 <-> Q053`:** Although raw circular shift peaked at `lag = 0` (`p_shift = 0.008`), both qubits had downward linear trends over the 8-second window (`Q004: r = -0.359`, `Q053: r = -0.166`). Linear detrending shifts the global cross-correlation peak away from zero to **`+768 shots`**, first-difference edge-transition sync vanishes (`r = +0.118, p = 0.185`), and across all $\binom{10}{2} = 45$ pairs of Top-10 telegraphers `p_shift = 0.016` gives BH-FDR `q = 0.72`—confirming independent local TLS defects (while `Q123` shows a textbook monotonic RTS step recovery `r = +0.698` from `0.32` to `0.62`).

---

## 5. Sensor Circuit Protocol

All 8 circuits execute across all 156 physical qubits simultaneously with `initial_layout = [0, 1, ..., 155]` and `optimization_level = 0` so no qubits are remapped and no `delay` instructions are eliminated:

![156-Qubit Seismograph Protocol Circuits](results/circuits/marrakesh_seismograph_protocol_circuits.png)

---

## Repository Contents

- **Live QPU Acquisition:** [chip_seismograph_156q.py](chip_seismograph_156q.py) (supports `--validate` for local transpilation checks)
- **Offline Forensics & 4-Panel Heavy-Hex Map:** [marrakesh_forensics_analysis.py](marrakesh_forensics_analysis.py)
- **TLS Telegraphing & Fast-vs-Slow Bridge Audit:** [tls_telegraph_check.py](tls_telegraph_check.py)
- **Shared-Coupler & Circular Time-Shift Audit:** [tls_neighbor_sync_check.py](tls_neighbor_sync_check.py)
- **Supplementary Plots & Circuit Snapshot Generator:** [plot_seismograph_extras.py](plot_seismograph_extras.py)
- **IBM Credentials Loader:** [ibm_quantum.py](ibm_quantum.py)
- **Raw Chronological Shot Matrix (8 × 2,048 × 156 + hop distances):** [data/marrakesh_seismograph_raw.npz](data/marrakesh_seismograph_raw.npz)
- **Hardware Calibration, Edges & 2D Coordinates:** [data/marrakesh_seismograph_meta.json](data/marrakesh_seismograph_meta.json)
- **Structured Forensic Summaries (JSON):** [results/marrakesh_forensics_summary.json](results/marrakesh_forensics_summary.json), [results/marrakesh_tls_telegraph_summary.json](results/marrakesh_tls_telegraph_summary.json), [results/marrakesh_tls_neighbor_sync_summary.json](results/marrakesh_tls_neighbor_sync_summary.json)
- **Detailed Report (Markdown):** [results/marrakesh_seismograph_report.md](results/marrakesh_seismograph_report.md)
- **Visual Figures & Circuit Diagrams:**
  - [results/marrakesh_forensics_map.png](results/marrakesh_forensics_map.png)
  - [results/marrakesh_seismograph_timeseries.png](results/marrakesh_seismograph_timeseries.png)
  - [results/marrakesh_tls_telegraph.png](results/marrakesh_tls_telegraph.png)
  - [results/marrakesh_tls_deep_dive.png](results/marrakesh_tls_deep_dive.png)
  - [results/marrakesh_tls_neighbor_sync.png](results/marrakesh_tls_neighbor_sync.png)
  - [results/marrakesh_tls_xcorr_audit.png](results/marrakesh_tls_xcorr_audit.png)
  - [results/circuits/marrakesh_seismograph_protocol_circuits.png](results/circuits/marrakesh_seismograph_protocol_circuits.png)
  - [results/circuits/marrakesh_seismograph_protocol.txt](results/circuits/marrakesh_seismograph_protocol.txt)

---

## Reproducing Offline (0s QPU Time, No IBM Account Needed)

The full chronological shot dataset (`data/marrakesh_seismograph_raw.npz`) and calibration metadata (`data/marrakesh_seismograph_meta.json`) are included so you can reproduce every fit, statistical test, and figure locally:

```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# Linux / macOS:
# source .venv/bin/activate
pip install -r requirements.txt

# Re-run live T1 fits, Fisher-exact BH-FDR ghost-bridge scan, and 4-panel heavy-hex map
python marrakesh_forensics_analysis.py

# Re-run TLS telegraphing scan, shot-interleaving proof, and fast-vs-slow bridge audit
python tls_telegraph_check.py

# Re-run shared-coupler neighbor sync & 128-bin circular time-shift independence audit
python tls_neighbor_sync_check.py

# Re-render T1 outlier trajectories, scatter plot, cosmic-ray seismograph, and circuit snapshot
python plot_seismograph_extras.py
```

## Running Fresh Live Data on `ibm_marrakesh`

1. Copy `.env.example` to `.env` and add your IBM Quantum Platform API key.
2. Validate local 156-qubit transpilation first (0s QPU time):
   ```bash
   python chip_seismograph_156q.py --validate
   ```
3. Run the live 8-circuit seismograph (~8 seconds QPU time):
   ```bash
   python chip_seismograph_156q.py
   ```

## License

MIT — see [LICENSE](LICENSE).
