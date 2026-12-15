# OpenBind Blind Challenge 1 - Zika NS2B-NS3 protease: scipion-chem

Method report for our entry to the **OpenBind Blind Challenge 1**
(<https://huggingface.co/spaces/openadmet/openbind-blind-challenge-1>).

**Task.** Given one protein structure and 400 ligand SMILES
([`inputs/smiles.smi`](inputs/smiles.smi)), predict the atomic structure of the
400 protein–ligand complexes. The submitted archive and its per-molecule
provenance are in [`submission/`](submission/); section 7 reports the results.

**Consensus Cofolding approach using Scipion-chem.** 

Rather than relying on a single structure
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
  pose validation             PoseBusters + stereochemistry check
        │
        ▼
  receptor superposition      all models aligned to PDB 29HN
        │
        ▼
  cross-method clustering     hierarchical, complete linkage, 2.5 Å RMSD
        │
        ▼
  representative selection    medoid, one pose per molecule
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
| AlphaFold 3 | 3.0.5+49 commits (`5870e09`) | `protocol_alphafold3_cofolding.py` |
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

### 7.1 Why several sources

A molecule only gets a consensus pose if at least two of the six cofolding
methods agree within the RMSD cutoff. For **25** of the 400 ligands no cluster
met that bar, and the challenge requires all 400, so those molecules are filled
from a fixed, ordered list of fallback sources.

The order below is the exact priority used. Each source is consulted only for
molecules that every earlier one left unfilled, so a molecule is always taken
from the highest-ranked source that can supply it, and the strict consensus
always wins wherever it exists:

| # | Source | What it supplies | Filled |
|---:|---|---|---:|
| 1 | Cross-method consensus clustering | medoid of the cluster, ≥2 methods agreeing | 374 |
| 2 | Protenix-only clustering | medoid of Protenix's own cluster | 13 |
| 3 | OpenBind-only clustering | medoid of OpenBind's own cluster | 5 |
| 4 | AlphaFold 3-only clustering | medoid of AlphaFold 3's own cluster | 2 |
| 5 | Boltz-2-only clustering | medoid of Boltz-2's own cluster | 5 |
| 6 | Gnina/SCORCH rescoring | best PoseBusters-valid pose by rescoring | 1 |

Sources 2–5 are single-method medoids, tried in that order; source 6 is the
last resort, used only for the one ligand none of the cofolding runs covered.
A molecule reaching source *n* means every source above it had nothing to offer
for it — not that source *n* was judged better.

All poses were PoseBusters-filtered before any of this selection took place.

### 7.3 Where the 400 poses came from

The 374 molecules with a usable cross-method cluster were submitted as that
cluster's medoid.

The remaining 26 had no cluster to take a medoid from, so for each of them the
clustering was repeated over the predictions of a **single** method and the
medoid of that method's own cluster was used instead: Protenix first (13
molecules), then OpenBind (5), AlphaFold 3 (2) and Boltz-2 (5) for the
molecules Protenix could not supply. One ligand was covered by no cofolding
table at all and took the best PoseBusters-valid pose by Gnina/SCORCH
rescoring.

**93.5 %** of the submission (374/400) is therefore a genuine cross-method
consensus pose; the remaining 6.5 % is the best available single-method model.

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

`manifest.csv` is the the summary of all the submission structures and what they come from.

## 8. Result and conclusion

Success rate on the challenge test set:

| Username | Success Rate (%) |
|---|---:|
| `scipion-chem` (this work, consensus) | 56.0 |
| `baseline-OpenBind-0` (OpenBind alone) | 59.5 |

**The consensus was not worth.** The six-method consensus scored 56.0 %,
while OpenBind on its own — the challenge's own baseline, run on the same 400
ligands — scored 59.5 %. Our single-method runs with OpenBind and with Protenix
also came out ahead of the consensus. Pooling the methods did not merely fail
to add anything: it actively cost about 3.5 percentage points against simply
submitting the best single predictor.

The likely reason is that on this specific target the six methods do not predict
equally well. Consensus by cluster support treats every method as an equally
good witness, so a binding mode found by two methods that happen to model this
target poorly outvotes the one found by the method that handles it best. Where
that method was right and the others agreed with each other instead, the medoid
moved away from the better answer. Weighting methods by
how well they do on the target in question, or using consensus only to rank a
single strong method's own poses rather than to choose between methods, would
be the thing to try next.


## 9. Reproducing this work

First install Scipion 3 itself, following the official guide:
<https://scipion-em.github.io/docs/release-3.0.0/docs/scipion-modes/how-to-install.html>

Then add the relevant plugins:

```bash
scipion3 installp -p scipion-chem
scipion3 installp -p scipion-chem-biofold
```

See [`docs/versions.md`](docs/versions.md) for the exact software versions used.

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
```