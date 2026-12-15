# Software and model versions

Versions as reported by `scipion3 python -m pip list` and by the plugin
binary registry (`SCIPION_HOME/software/em`) on the machine the pipeline was
run on.

## Framework

| Component | Version |
|---|---|
| Scipion3 (scipion-app) | 3.9.0 "Eugenius" |
| scipion-pyworkflow | 3.12.0 |
| scipion-em | 3.11.1 |
| scipion-chem (`pwchem`) | 1.0.1 |
| scipion-chem-biofold | 3.3.4 |
| scipion-chem-gnina | 0.1 |
| RDKit | 2024.3.5 (framework env) / 2023.09.1 (pwchem RDKit env) |
| PoseBusters | 0.6.3 |
| NumPy | 1.24.4 |
| pandas | 2.0.0 |
| SciPy | 1.10.0 |

## Cofolding methods

All six are driven by `scipion-chem-biofold` protocols
(`protocol_<method>_cofolding.py`).

| Method | Version | Scipion protocol | Notes |
|---|---|---|---|
| OpenBind | OpenFold3 with the OpenBind weights `of3-ob-2025-06-30-174k.pt` | `protocol_openbind_cofolding.py` | installed outside the plugin (`OPENBIND_HOME`) |
| Protenix | 2.0.0 | `protocol_protenix_cofolding.py` | |
| AlphaFold 3 | source checkout, run from `ALPHAFOLD3_HOME/run_alphafold.py` | `protocol_alphafold3_cofolding.py` | installed outside the plugin, own conda env `alphafold3` |
| Boltz-2 | 2.2.1 | `protocol_boltz_cofolding.py` | |
| Chai-1 | 0.6.1 | `protocol_chai_cofolding.py` | |
| IntelliFold | 2.0.2 | `protocol_intellifold_cofolding.py` | |

## Rescoring (fallback table only)

| Component | Version |
|---|---|
| Gnina | 1.3.2 |
| SCORCH2 | 1.0 |

## Sampling

Each cofolding backend takes a single random seed per run, so "3 seeds" means
three independent protocol runs per method.

| Setting | Value |
|---|---|
| Seeds per method | 3 (three separate protocol runs) |
| Samples per seed | 5 (`diffusionSamples` / backend equivalent) |
| Poses per molecule per method | up to 15 |
| Poses per molecule, all methods | up to 90 |
| MSA | ColabFold MSA server (`https://api.colabfold.com`), computed once per receptor |
| Stereochemistry check inside the cofolding protocol | enabled (`checkStereo`) |

## Reference structure

| Item | Value |
|---|---|
| Receptor reference for superposition | PDB 29HN |
| Warn above receptor fit RMSD | 5.0 Å |

## Hardware

| Item | Value |
|---|---|
| Host | `dirichlet.cnb.csic.es` |
| GPU | _fill in_ |
| Approximate total runtime | _fill in_ |
