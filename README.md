# openbind-scipionchem

Method report for our entry to the **OpenBind Blind Challenge 1**
(<https://huggingface.co/spaces/openadmet/openbind-blind-challenge-1>).

**Task.** Given one protein structure and 400 ligand SMILES
([`inputs/smiles.smi`](inputs/smiles.smi)), predict the atomic structure of the
400 protein–ligand complexes. The submitted archive and its per-molecule
provenance are in [`submission/`](submission/); section 7 reports the results.

**Summary of the approach.** Rather than relying on a single structure
predictor, we build a large consensus ensemble: every ligand is co-folded with
the receptor by six independent cofolding methods, each run with three random
seeds and five samples per seed. The resulting poses are filtered for physical
and chemical validity, superposed onto a common receptor frame, and clustered
across methods. The medoid of the best-supported cluster is submitted for each
molecule. The reasoning is that a binding mode found independently by several
unrelated predictors is far more likely to be correct than the top-ranked pose
of any one of them.

Everything was run through [Scipion-chem](https://github.com/scipion-chem) and
the `scipion-chem-biofold` plugin, so the pipeline is a reproducible workflow of
GUI/CLI protocols rather than a set of ad-hoc scripts.

---

## 1. Pipeline overview

```
400 SMILES + receptor
        │
        ├── OpenBind   ─┐
        ├── Protenix    │
        ├── AlphaFold3  │  3 seeds × 5 samples per seed, per method
        ├── Boltz-2     │
        ├── Chai-1      │
        └── IntelliFold ┘
        │
        ▼
  pose validation      PoseBusters + stereochemistry check
        │
        ▼
  receptor superposition   all models aligned to PDB 29HN
        │
        ▼
  cross-method clustering  hierarchical, complete linkage, 2.5 Å RMSD
        │
        ▼
  representative selection  medoid, one pose per molecule
        │
        ▼
  400 submitted complexes
```

## 2. Pose generation (cofolding)

Each of the 400 ligands was co-folded with the target receptor using six
cofolding methods, all driven by the protocols in `scipion-chem-biofold`:

| Method | Version | Scipion protocol |
|---|---|---|
| OpenBind | OpenFold3 + OpenBind weights (`of3-ob-2025-06-30-174k`) | `protocol_openbind_cofolding.py` |
| Protenix | 2.0.0 | `protocol_protenix_cofolding.py` |
| AlphaFold 3 | source checkout | `protocol_alphafold3_cofolding.py` |
| Boltz-2 | 2.2.1 | `protocol_boltz_cofolding.py` |
| Chai-1 | 0.6.1 | `protocol_chai_cofolding.py` |
| IntelliFold | 2.0.2 | `protocol_intellifold_cofolding.py` |

All six share the same base protocol, so receptor/ligand inputs, the ColabFold
MSA (computed once per receptor) and the per-protocol stereochemistry check are
identical across methods; only the backend differs.

**Sampling.** 3 seeds per method — each backend takes a single seed, so this is
three independent protocol runs — and 5 samples per seed → up to 15 poses per
molecule per method, i.e. up to **90 poses per molecule** and **36 000 poses**
in total across the 400 ligands.

Using several independent methods matters more than sampling any single one
harder: the methods differ in training data, architecture and inductive bias,
so agreement between them is close to independent evidence, whereas extra
samples from one model are strongly correlated with each other.

## 3. Pose validation

Before any clustering, every generated pose was filtered:

* **PoseBusters** — standard sanity checks on the ligand and on the
  protein–ligand complex: bond lengths and angles, internal clashes, ring
  planarity, intermolecular clashes and whether the ligand sits in the protein
  volume.
* **Stereochemistry** — poses whose ligand stereochemistry does not match the
  stereochemistry specified in the input SMILES were discarded. Cofolding
  models frequently invert a stereocentre, and such a pose is simply the wrong
  molecule however well it scores.

Poses failing either filter were removed and took no part in clustering. The
pose counts entering the clustering step are recorded in
[`docs/clustering-parameters.md`](docs/clustering-parameters.md).

## 4. Receptor superposition

The six methods each predict their own copy of the receptor, so the predicted
ligand coordinates live in six different frames and are not directly
comparable. All complexes were therefore superposed onto a single reference
structure, **PDB 29HN**, before any RMSD was computed, and the ligand was
carried along with its receptor. Any model whose receptor fit exceeded **5.0 Å
RMSD** to the reference was flagged, since a poor receptor fit makes the
transformed ligand position meaningless.

## 5. Consensus clustering

Surviving poses from all six methods were pooled per molecule and clustered
with the Scipion-chem docking-clustering protocol.

| Parameter | Value |
|---|---|
| Hierarchical clustering linkage | Complete |
| Max RMSD for overlap | 2.5 Å |
| Minimum number of overlapping dockings | 2 |
| Count poses from same input | No |
| Min poses per input to count | 1 |

Two choices carry most of the weight here:

* **Complete linkage** with a 2.5 Å cutoff means *every* pair of poses inside a
  cluster is within 2.5 Å, not merely chained together through intermediates.
  Clusters are therefore compact and correspond to a single binding mode rather
  than a smear along the pocket.
* **Count poses from same input: No** is what makes the consensus genuinely
  cross-method. A cluster's support counts how many distinct *methods* it
  contains, not how many poses — so fifteen near-identical samples from one
  predictor count once, and a cluster needs agreement from at least two of the
  six methods to be retained.

The exact parameter panel used is shown in
[`docs/clustering-parameters.md`](docs/clustering-parameters.md).

## 6. Representative selection

| Parameter | Value |
|---|---|
| Representative choice mode | Medoid |
| One representative per molecule | Yes |
| Output for each input | No |

The **medoid** — the real pose with the smallest mean RMSD to the rest of its
cluster — is submitted rather than an averaged structure. An average over
poses is not a physically valid molecule; the medoid is a genuine model output
and so remains geometrically sound and PoseBusters-valid. Exactly one pose per
molecule is written, giving the 400 complexes of the submission.

## 7. Submission assembly and results

The clustering protocol writes a table of selected poses per molecule; the
submission itself is assembled by
[`scripts/build_submission.py`](scripts/build_submission.py), which joins each
ligand pose to its receptor into a single PDB (ligand as `LIG`, own chain, with
`CONECT` records), zips the 400 structures and re-runs the challenge's own
validation on the archive.

### 7.1 Why several source tables

The consensus run is deliberately strict: a molecule only gets a consensus pose
if at least two of the six cofolding methods agree within the RMSD cutoff. For
**25** of the 400 ligands no cluster met that bar, so the submission falls back,
in order, to the medoid of the single best-supported method for that molecule
and finally to a Gnina/SCORCH-rescored top pose. `--fill_csv` takes the
fallback tables in priority order and only touches molecules the previous
tables left unfilled, so the strict consensus always wins where it exists.

375 ligands therefore had a consensus pose available and 374 were submitted:
the one difference is `blind_challenge_084`, whose consensus pose was rejected
by the stereochemistry gate (section 7.4) and replaced by its Protenix medoid.

### 7.2 Command

```bash
python build_submission.py PB_clust2_2con5AComplete.csv \
    --fill_csv PB_Protenix_medoid.csv PB_OpenBind_medoid.csv \
               PB_AF3_medoid.csv PB_Boltz2_medoid.csv top1_PBGninaScorch.csv \
    -o scipion-chem-submission --overwrite \
    --test_csv ../openbind-blind-challenge-1-TEST-BLINDED.csv \
    --project_dir /data/jalgorta/ScipionUserData/projects/OpenBindChallenge \
    --stereo_fallback
```

### 7.3 Where the 400 poses came from

| Source table | Complexes | What it is |
|---|---:|---|
| `PB_clust2_2con5AComplete.csv` | 374 | cross-method consensus medoid (complete linkage, ≥2 methods) |
| `PB_Protenix_medoid.csv` | 13 | Protenix-only medoid |
| `PB_OpenBind_medoid.csv` | 5 | OpenBind-only medoid |
| `PB_AF3_medoid.csv` | 2 | AlphaFold 3-only medoid |
| `PB_Boltz2_medoid.csv` | 5 | Boltz-2-only medoid |
| `top1_PBGninaScorch.csv` | 1 | PoseBusters-valid top pose by Gnina/SCORCH rescoring |
| **Total** | **400** | 0 failed |

Every table name carries the `PB_` prefix because the poses were PoseBusters-
filtered before selection; the one `top1_` table is the rescoring fallback for
the single ligand that no other table covered.

**93.5 %** of the submission (374/400) is therefore a genuine cross-method
consensus pose; the remaining 6.5 % is the best available single-method model.

### 7.4 Stereochemistry gate

The challenge scorer zeroes any compound whose pose fails the PoseBusters
`stereo_tetrahedral` check, whatever its RMSD, so `build_submission.py` applies
that same check to every candidate pose before accepting it and re-checks the
whole set immediately before zipping.

| Outcome | Molecules |
|---|---:|
| had at least one pose rejected by the gate | 1 |
| recovered with another (next-ranked or fallback) pose | 1 |
| left with no passing pose | 0 |

The single rejection was **`blind_challenge_084`**. Its consensus pose
(`blind_challenge_084_84_6.sdf`) was not a marginal one — two methods agreed on
it with a cluster RMSD of 0.64 Å — but it carried an inverted tetrahedral
centre with respect to the input SMILES, so the scorer would have zeroed the
compound whatever its RMSD. The gate discarded it and the molecule fell through
to its Protenix medoid (`blind_challenge_084_84_1.sdf`), which is what was
submitted. No geometric or consensus criterion would have caught this.

`--stereo_fallback` was passed as a safety net but was never needed: the gate's
final pass confirmed that **every pose in the submission passes
`stereo_tetrahedral`**.

### 7.5 Run log

The output of the command in section 7.2, verbatim:

```text
Loaded 400 expected ligands from ../openbind-blind-challenge-1-TEST-BLINDED.csv
PB_clust2_2con5AComplete.csv: built 374 complexes
PB_Protenix_medoid.csv: built 13 complexes
PB_OpenBind_medoid.csv: built 5 complexes
PB_AF3_medoid.csv: built 2 complexes
PB_Boltz2_medoid.csv: built 5 complexes
top1_PBGninaScorch.csv: built 1 complexes

Stereo gate: 1 molecules had >=1 pose rejected; 1 recovered with another pose,
0 with no passing pose

 374 from PB_clust2_2con5AComplete.csv
  13 from PB_Protenix_medoid.csv  (--fill_csv)
   5 from PB_OpenBind_medoid.csv  (--fill_csv)
   2 from PB_AF3_medoid.csv  (--fill_csv)
   5 from PB_Boltz2_medoid.csv  (--fill_csv)
   1 from top1_PBGninaScorch.csv  (--fill_csv)
Wrote 400 complexes to scipion-chem-submission/pdbs  (0 failed)
Manifest of selected poses: scipion-chem-submission/manifest.csv
✓ Stereo gate: every pose passes PoseBusters stereo_tetrahedral.
Created zip archive: scipion-chem-submission/scipion-chem-submission.zip (400 files)
✓ Submission is valid — ready to upload.
```

The archive passes the challenge's own `structure_validation.py` checks: 400
structures, one per expected ligand id, each a readable complex whose ligand
matches the blinded SMILES.

### 7.6 Submitted files in this repository

The exact submission is included, so the numbers above can be checked rather
than taken on trust:

| File | Contents |
|---|---|
| [`inputs/smiles.smi`](inputs/smiles.smi) | the 400 challenge ligands as `SMILES<TAB>blind_challenge_NNN`, the input to the whole pipeline |
| [`submission/scipion-chem-submission.zip`](submission/scipion-chem-submission.zip) | the archive uploaded to the challenge: 400 `blind_challenge_NNN.pdb` complexes |
| [`submission/manifest.csv`](submission/manifest.csv) | one row per submitted molecule, with full provenance |
| [`submission/stereo_gate.txt`](submission/stereo_gate.txt) | stereo-gate report: 0 molecules without a valid pose, 0 final re-check failures |
| [`submission/validation.txt`](submission/validation.txt) | validator verdict (`VALID`) |

`manifest.csv` is the audit trail. Besides `source_csv` and `stereo_gate`, each
row carries the originating Scipion run (`poseFile`, `proteinFile`,
`smallMoleculeFile`), the cofolding confidence terms (`_cofoldPLDDT`,
`_cofoldLigPLDDT`, `_cofoldLigIpTM`, `_cofoldConfidence`, `_cofoldRecRMSD`), the
consensus terms (`consensusMethods`, `consensusPoses`, `consensusScore`,
`clusterRMSD`), the rescoring terms (`scorchScore`, `_gninaCnnScore`,
`_gninaCnnAffinity`, `_gninaEnergy`) and all 22 individual PoseBusters test
columns. Any submitted structure can therefore be traced back to the protocol
run that produced it and to the evidence that selected it.

The archive passes the challenge's own `structure_validation.py` checks: 400
structures, one per expected ligand id, each a readable complex whose ligand
matches the blinded SMILES. `manifest.csv` records, for every molecule, the
source table, the pose file, the receptor and the stereo-gate verdict, so each
submitted structure can be traced back to the protocol run that produced it.

## 8. Reproducing this work

Install Scipion3 with the relevant plugins:

```bash
scipion3 installp -p scipion-chem
scipion3 installp -p scipion-chem-biofold
```

Then import the workflow template and run it:

```bash
scipion3 project openbind --import workflow/openbind-scipionchem-workflow.json
```

See [`workflow/`](workflow/) for the exported protocol workflow and
[`docs/versions.md`](docs/versions.md) for the exact software versions used.

Rebuilding the submission zip from the selected-pose tables needs only RDKit,
pandas and PoseBusters:

```bash
pip install -r scripts/requirements.txt
python scripts/build_submission.py <consensus.csv> --fill_csv <fallbacks...> \
    -o scipion-chem-submission --test_csv <challenge TEST CSV> \
    --project_dir <scipion project dir>
```

## 9. Limitations

* The consensus assumes that independent predictors are more likely to agree on
  a correct binding mode than on a shared wrong one. Where all six methods
  carry the same bias — unusual chemotypes, cryptic or induced-fit pockets,
  cofactor- or metal-dependent sites — they can agree and still be wrong.
* Support is counted at method level with a minimum of two. For molecules where
  only two methods agree, the consensus evidence is thin.
* Receptor superposition to 29HN assumes one receptor conformation is an
  adequate common frame; genuine induced fit is partly flattened by this step.
* Clustering uses symmetry-corrected ligand RMSD only. It does not score the
  interactions themselves, so a cluster can be well-populated and compact while
  still being chemically unconvincing.
* The medoid is the most representative pose of its cluster, which is not the
  same as the most accurate one.
* 26 of the 400 ligands have no cross-method consensus and fall back to a
  single-method medoid or to a rescored top pose (section 7). Those entries
  carry none of the cross-method evidence the rest of the submission rests on
  and should be read as ordinary single-predictor models.
* The stereochemistry gate uses PoseBusters' `stereo_tetrahedral` test, which
  infers stereo from the written 3D coordinates. It catches inverted
  tetrahedral centres but says nothing about double-bond (E/Z) geometry or
  atropisomerism.

## 10. Repository contents

```
README.md                             this method report
inputs/smiles.smi                     the 400 challenge ligands (pipeline input)
submission/scipion-chem-submission.zip the submitted 400-complex archive
submission/manifest.csv               per-molecule provenance of every submitted pose
submission/stereo_gate.txt            stereo-gate report
submission/validation.txt             validator verdict
scripts/build_submission.py           assembles, stereo-gates and validates the zip
scripts/requirements.txt              python deps for the submission script
docs/clustering-parameters.md         clustering/alignment settings as run
docs/versions.md                      software and model versions
workflow/                             exported Scipion workflow
```

## License

Released under the MIT License — see [`LICENSE`](LICENSE).
