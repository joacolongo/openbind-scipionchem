# Clustering and alignment parameters

These are the settings of the Scipion-chem docking-clustering protocol exactly
as run for the submission.


## Input sets

Validated poses from each cofolding method were supplied as separate input
sets, so that cluster support could be counted per method. The pose counts
entering the clustering step were:

| Input set | Poses |
|---|---|
| Chai-1, 3 seeds | 5 928 |
| IntelliFold, 3 seeds | 3 002 |
| OpenBind, 3 seeds | 4 965 |
| Protenix, 3 seeds | 4 608 |
| AlphaFold 3, 3 seeds | 4 641 |
| Boltz-2, 3 seeds | *see exported workflow* |

These counts are post-filtering: each is below the 6 000 poses expected from
400 molecules × 3 seeds × 5 samples, the shortfall being poses rejected by
PoseBusters or by the stereochemistry check, plus cofolding runs that did not
complete. IntelliFold lost the largest share.


## Receptor alignment

| Parameter | Value |
|---|---|
| Superpose receptors | Yes |
| Reference | AtomStruct |
| Reference structure | `import 29HN.outputPdb` |
| Warn above fit RMSD | 5.0 Å |

Each method predicts its own receptor copy, so ligand coordinates are not
comparable across methods until the receptors are brought into a common frame.
All complexes are superposed onto PDB **29HN**; the ligand follows its own
receptor's transform. The 5.0 Å threshold flags models whose receptor fits the
reference so poorly that the transformed ligand position cannot be trusted.

## Clustering

| Parameter | Value |
|---|---|
| Hierarchical clustering linkage | Complete |
| Max RMSD for overlap | 2.5 Å |
| Minimum number of overlapping dockings | 2 |
| Count poses from same input | No |
| Min poses per input to count | 1 |

**Complete linkage, 2.5 Å.** Every pair of poses within a cluster is closer
than 2.5 Å — the cutoff applies to the farthest pair, not to a chain of nearest
neighbours. Clusters stay compact and each represents one binding mode instead
of a continuous smear across the pocket. Single linkage at the same cutoff
would merge distinct modes through intermediate poses.

**Count poses from same input: No.** This is the setting that makes the
consensus cross-method. A cluster's support is the number of distinct input
sets it draws from, not its pose count, so the fifteen correlated samples one
method produces for a molecule contribute a single vote. With a minimum of two
overlapping dockings, a surviving cluster has been found independently by at
least two of the six cofolding methods.

**Min poses per input to count: 1.** A method counts towards support as soon as
it places one pose in the cluster.

**Molecules with no surviving cluster.** Requiring two methods to agree leaves
some ligands with no consensus pose at all — 26 of the 400 in this run. Those
are filled from single-method medoids and, for one ligand, from a rescored top
pose; see section 7 of the [main report](../README.md).

## Representative selection

| Parameter | Value |
|---|---|
| Representative choice mode | Medoid |
| One representative per molecule | Yes |
| Output for each input | No |

The medoid is the cluster member with the lowest mean RMSD to the others — an
actual predicted pose, not an average. Averaging coordinates across poses would
produce distorted bonds and angles and would undo the PoseBusters filtering
applied earlier. One representative per molecule yields the 400 complexes
required by the challenge, and per-input output is disabled because the
submission takes a single consensus pose rather than one pose per method.
