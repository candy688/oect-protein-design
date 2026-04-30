# GABA Conformational Switch + OECT — Literature Review Summary

## Key Design Principles

### Bistable Architecture
- Two stable states with ΔG separation of 2-5 kcal/mol
- Distinct conformations (15-30° helix rotation, 800-1200 Ų buried surface change)
- Low transition barrier (3-6 kcal/mol) = millisecond switching kinetics

### Allosteric Coupling
- Orthogonal sites: Ligand binding 10-20 Å from output site
- Cooperative binding: Kd(state1) << Kd(state2) by >100-fold
- Strategies: Helix-bundle reorganization, domain rotation, loop reordering
- Energy coupling: ΔΔG > 2 kcal/mol between states

## GABA Binding Pocket (from PDB:6HUG)

### Pocket Specs
- Size: 300-400 ų
- GABA (MW 103 Da): Zwitterion at pH 7.4

### Key Residues
| Role | Residues | Distance/Energy |
|------|----------|----------------|
| COO⁻ anchor | αArg120, αLys156, αSer203 | ~2-3 kcal/mol per Arg |
| NH3⁺ coord | βAsp164, backbone C=O | electrostatic |
| Aromatic cage | αTyr205, βTyr62, αTyr157 | ~1-2 kcal/mol per Tyr |
| H-bonds | βAsn65, βArg67 | 5-7 total H-bonds |

### Binding Targets
- Natural GABA_A Kd: ~1-5 µM
- Design goal: **100-500 nM Kd** (10-50x improvement)

## PDB Templates
| PDB | Use | Resolution |
|-----|-----|-----------|
| **6HUG** | PRIMARY — GABA-bound pocket geometry | 2.9 Å |
| **6D6U** | Apo state reference (OFF state) | 2.9 Å |
| **6X3X** | Allosteric coupling example | 2.9 Å |

## Feasibility Assessment

| Phase | Success Rate |
|-------|-------------|
| 1: GABA binder design | ~70% |
| 1+2: + Conformational switch | ~30% |
| 1+2+3: + Electron transfer | ~15% |
| Complete system | **15-25%** |

## Critical Risks
1. GABA binding doesn't couple to conformational switch
2. Electron transfer modulation too small (<2-fold)
3. OECT signal-to-noise insufficient

## Alternative Readouts (if electron transfer fails)
- Fluorescence-based (80-90% success)
- Protein-protein interaction readout (70% success)
- CID system: Split protein reassembly upon GABA binding
