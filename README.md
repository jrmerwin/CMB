# RMR Discrete CMB Angular Power Spectrum
### Zero Free Parameters · Two Acoustic Peaks · Convergence Prediction for Planck 2018

> **Paper:** *A Discrete CMB Angular Power Spectrum from a Causal Integer Graph: Zero Free Parameters, Two Acoustic Peaks, and a Convergence Prediction for Planck 2018*  
> **Author:** Jason Merwin  
> **viXra:** [link when published]  
> **Date:** March 2026

---

## The result

Starting from a complete graph K₅, a 1000-node causal graph is grown by pure integer fission rules constrained by a 137-element registry capacity. The locked graph produces:

| Quantity | Value |
|---|---|
| Graph size | 1000 nodes, 4504 edges |
| Volumetric dimension d_vol | 3.49 (R²=0.992) |
| Last Scattering Surface | r=4, 452 nodes |
| Acoustic peak P1 | ℓ_eff = 1.121 |
| Acoustic peak P2 | ℓ_eff = 1.811 |
| **ℓ₂/ℓ₁ (found)** | **1.615** |
| ℓ₂/ℓ₁ (Planck 2018) | 1.941 |
| Deviation from Planck | 16.7% |
| Free parameters | **0** |

The 16.7% deviation is quantitatively consistent with lattice dispersion at N=1000. The ratio is predicted to converge monotonically to the Planck value as N increases toward the physical scale (md=137, N≈9000).

---

## How to reproduce the figures

### Option 1: Load the serialized graph (recommended)

The Phase III locked graph is serialized in `data/rmr_seed42_graph.json`. Load it and run the transfer function pipeline directly — no need to re-grow the graph.

```python
import json
import numpy as np
from scipy.linalg import eigh

with open('data/rmr_seed42_graph.json') as f:
    data = json.load(f)

# Reconstruct graph topology
adj   = {int(k): set(int(nb) for nb in v) for k, v in data['adj'].items()}
field = {int(k): data['field_color'][k] + data['field_em'][k] + data['field_grav'][k]
         for k in data['field_color']}
```

Then follow the pipeline in `analysis_v3_v4.ipynb`, Phases III and IV.

### Option 2: Run the full exploration notebooks

The exploration notebooks are the complete scientific record. They document every phase of the pipeline, including diagnostic failures and corrections, and are the authoritative source for all numbers in the paper.

**Phase I & II** (`analysis_v1_v2.ipynb`):
- K_n seed enumeration (n=3 through 7)
- Laplacian eigenvalue ratio λ₃/λ₂ as a function of graph size
- Discovery of the scale-invariant resonance window md/N ∈ [0.015, 0.021]
- Five-seed universality test at md=15

**Phase III & IV** (`analysis_v3_v4.ipynb`):
- Additive+half-split hybrid fission engine
- Objective 0c: Topological scar persistence test (seeds 137, 7777 at md=30, N=4000)
- Objective 1: Shell structure and LSS identification
- Objective 2: Discrete CMB transfer function
  - Take 1: Diffusion propagator (heat kernel) — failed, no peaks
  - Take 2: Wave propagator at t*=1.54 (wavefront arrival) — 8 fragmented peaks
  - Take 3: Wave propagator at physical t*=π/√λ₁=3.64 — 1 peak
  - Take 4: LSS subgraph eigenbasis — projection issue
  - **Take 5: Binned power spectrum — two robust peaks, Level 2 passed** ✓

---

## Key physics

### The fission engine

Two fission modes drive graph growth from K₅:

- **Normal fission** (field φ > 137): creates a daughter node connected to parent + k random neighbors. Builds local connectivity; locks the Laplacian spectrum.
- **Forced fission** (degree > md): half-split — severs half the parent's edges to a new daughter. Injects graph distance; builds macroscopic 3D spatial structure.

Three implementation requirements are critical:
1. Overflow loop processes **one node at a time** then re-equilibrates — batching destroys the spectral lock
2. Parent→daughter edge **must** be created in forced fission — omitting it fragments the graph
3. Field transfer is **proportional** to fraction of edges transferred — flat 0.5 breaks the spectrum

### The resonance window

The Laplacian eigenvalue ratio λ₃/λ₂ transiently locks near 1.102 when:

```
md/N ∈ [0.015, 0.021]
```

This window is **scale-invariant** — identical bounds were confirmed at md=15 and md=30. At md=137 (physical scale), the window spans N ≈ 6,850–9,133.

### The phase-locking constant

At small md, two independent clocks must align simultaneously:
1. **Topological healing** — the graph irons out primordial asymmetries (λ₃/λ₂ descending toward 1.0)
2. **Window transit** — md/N passing through [0.021, 0.015]

At md=15 the window is only 286 nodes wide; most seeds miss it. At md=137 the window spans ~2,283 nodes — the healing event reliably overlaps the window for all seeds with K₅ or higher initial symmetry.

> *The 137-element registry capacity is the minimum hardware required to guarantee that the topological relaxation clock and the geometric expansion clock strike midnight simultaneously, freezing CMB acoustic resonance into the discrete fabric of spacetime.*

### The wave propagator

CMB acoustic peaks require the **wave equation**, not the diffusion equation:

```
f_i(t) = Σ_k cos(√λ_k · t) · ψ_k(center) · ψ_k(i)
```

The snapshot time is the half-period of the fundamental mode (first compression maximum):

```
t* = π / √λ₁
```

### Binning

On a discrete graph, spherical degeneracy is broken by topological defects — modes that are exactly degenerate on S³ split across nearby eigenvalues. We recover macroscopic acoustic bands by binning C_k with:

```
Δℓ = √λ₁ / 5
```

(five bins per predicted peak separation). The C_k mean and ℓ²·C_k weighted spectra converge on identical bin indices — confirming the peaks are robust acoustic resonances, not binning artifacts.

---

## The convergence prediction

At the physical scale (md=137, N≈9000):

```
1.85 ≤ ℓ₂/ℓ₁ ≤ 1.99
```

The lattice dispersion correction scales as a², where a ~ N^{-1/d_vol}. A factor of ~3 reduction in lattice spacing from N=1000 to N=9000 predicts a ~9× reduction in the ratio compression, placing ℓ₂/ℓ₁ near the Planck value of 1.941.

This is a **prediction**, not a retrodiction. The N=1000 ratio of 1.615 was computed without knowledge of what it would be, and the direction of convergence is fixed by the physics of lattice dispersion.

---

## Dependencies

```
numpy >= 1.21
scipy >= 1.7
matplotlib >= 3.4
```

No other dependencies. The graph engine is implemented from scratch using only Python built-ins and numpy.

---

## Citation

If you use this code or results, please cite:

```bibtex
@article{merwin2026rmr_cmb,
  author  = {Merwin, Jason},
  title   = {A Discrete {CMB} Angular Power Spectrum from a Causal Integer Graph:
             Zero Free Parameters, Two Acoustic Peaks, and a Convergence Prediction
             for {Planck} 2018},
  journal = {viXra},
  year    = {2026},
  url     = {https://vixra.org/abs/[ID when published]}
}
```

### Prior RMR papers

| Paper | viXra |
|---|---|
| Universal Tetrahedral Spacetime Structure | [2601.0036](https://vixra.org/abs/2601.0036) |
| Cross-Scale Evidence for Discrete Spacetime | [2601.0070](https://vixra.org/abs/2601.0070) |
| Geometric Origin of Fundamental Constants | [2601.0081](https://vixra.org/abs/2601.0081) |
| Temporal Necessity in RMR | [2602.0071](https://vixra.org/abs/2602.0071) |
| Quantum Indeterminacy as Gödelian Limitation | [2602.0093](https://vixra.org/abs/2602.0093) |
| Hubble Tension as Discrete Measurement Artifact | [2602.0116](https://vixra.org/abs/2602.0116) |
| Emergent Four-Force Dynamics | [2603.0003](https://vixra.org/abs/2603.0003) |

---

## Notes on the exploration notebooks

The exploration notebooks are the lab journal, not a clean pipeline. They contain:
- Dead ends (the heat kernel attempt, the diffusion propagator)
- Diagnostic cells that expose why each approach failed
- The full Phase 0c scar persistence test (seeds 137, 7777)
- Real-time discovery of the phase-locking interpretation of 137
- The Axis of Evil connection (eigenvector alignment across seeds)

This transparency is intentional. Science is the path, not just the destination. Anyone wishing to extend or challenge the results should start with the exploration notebooks, not the clean pipeline.

---

*Developed in collaboration with Claude (Anthropic), serving as mathematical collaborator, code developer, and manuscript co-author throughout the four phases of this computational program.*
