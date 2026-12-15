#!/usr/bin/env python3
"""
Build an OpenBind Blind Challenge 1 structure submission from a Scipion-exported CSV.

Input CSV (e.g. clust2_3A_PB.csv) must contain, at least, the columns:
    molName      -> challenge id (e.g. blind_challenge_002), used as {id}.pdb
    poseFile     -> ligand pose (.sdf/.mol/.mol2/.pdb), relative to the Scipion project dir
    proteinFile  -> receptor PDB for that pose, relative to the Scipion project dir
Optional: enabled, smallMoleculeFile (absolute path, used to infer the project dir and
the reference SMILES), and any score column you want to rank by (e.g. consensusScore).

For each molecule it writes <outdir>/pdbs/<molName>.pdb  = receptor + ligand (resname LIG,
own chain, CONECT records), then zips them into <outdir>/<outdir name>.zip and validates it with
the same checks used by the challenge tutorial
(validation/structure_validation.py in OpenADMET/OpenBind-Challenge-1-Tutorial).

Everything is written inside the -o directory: pdbs/ (the PDB files), <name>.zip, manifest.csv and validation.txt.

Partial sets: use --fill_csv other.csv [more.csv ...] to complete molecules missing from the
main CSV (the portal needs all 400). The manifest column `source_csv` shows where each pose came from.

STEREOCHEMISTRY GATE (on by default)
    The challenge scorer zeroes any compound whose pose fails the PoseBusters `stereo_tetrahedral`
    check (inverted tetrahedral centre vs. the ligand SMILES), whatever its RMSD. Every pose is
    therefore checked with PoseBusters' own `check_identity` (InChI stereo layers inferred from the
    written 3D coordinates) BEFORE it is accepted:
      * a failing pose is discarded and the next candidate is tried: the next-ranked row of the same
        CSV for that molecule (--sort_by order), then the --fill_csv tables;
      * a final pass re-checks every PDB in pdbs/ right before the zip is made;
      * if a molecule has no passing pose the script stops before zipping and writes
        stereo_gate.txt (use --stereo_fallback to write the best-ranked failing pose anyway so the
        zip has 400 structures; those molecules are listed and marked in manifest.csv);
      * the reference SMILES come from --test_csv (Molecule_Name,SMILES CSV, or a .smi file with
        "SMILES name" lines) or the Scipion smallMoleculeFile .smi files. Without them the gate
        cannot run and the script stops (use --no_stereo_gate to skip the gate).
    Requires:  pip install posebusters

Example:
    python build_submission.py clust2_3A_PB.csv -o submission_clust2_3A_PB \\
        --project_dir /data/jalgorta/ScipionUserData/projects/OpenBindChallenge \\
        --sort_by consensusScore \\
        --test_csv /data/jalgorta/userData/openbind-blind-challenge-1/openbind-blind-challenge-1-TEST-BLINDED.csv
"""
from __future__ import annotations

import argparse
import io
import re
import sys
import tempfile
import zipfile
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

TEST_CSV_HF = ("hf://datasets/openadmet/openbind-blind-challenge-1/"
               "openbind-blind-challenge-1-TEST-BLINDED.csv")
STRUCTURE_DATASET_SIZE = 400
WATER_NAMES = {"HOH", "WAT", "H2O", "DOD", "TIP", "TIP3", "SOL"}
LIG_NAMES = {"LIG", "LIG1", "LIG2", "UNL", "UNK", "MOL", "L", "L1"}


# ----------------------------------------------------------------------------- helpers
def read_csv_fixed(path: Path) -> pd.DataFrame:
    """Read a CSV; if it was saved UTF-7 encoded (e.g. '_' written as '+AF8-') decode those sequences."""
    text = Path(path).read_text(errors="replace")
    pat = re.compile(r"\+([A-Za-z0-9+/]{2,6})-")

    def dec(m):
        try:
            out = m.group(0).encode("ascii").decode("utf-7")
        except Exception:
            return m.group(0)
        return out if out and not any(ch.isalnum() for ch in out) else m.group(0)  # only punctuation like _ - . /

    fixed, n = pat.subn(dec, text)
    if n and fixed != text:
        print(f"WARNING: {Path(path).name} contains UTF-7 sequences (e.g. '+AF8-' for '_'); decoded them. "
              f"Re-save the CSV as UTF-8 to avoid this.")
        text = fixed
    return pd.read_csv(io.StringIO(text))


def is_none(v) -> bool:
    return v is None or (isinstance(v, float) and pd.isna(v)) or str(v).strip() in ("", "None", "nan")


def infer_project_dir(df: pd.DataFrame, csv_path: Path) -> Path:
    """Scipion stores Runs/... relative paths; infer the project root from absolute paths."""
    if "smallMoleculeFile" in df.columns:
        for v in df["smallMoleculeFile"]:
            s = str(v)
            if s.startswith("/") and "/Runs/" in s:
                return Path(s.split("/Runs/")[0])
    return csv_path.resolve().parent


def resolve(path_str: str, project_dir: Path) -> Path:
    p = Path(path_str)
    return p if p.is_absolute() else project_dir / p


def read_ligand(path: Path) -> Chem.Mol:
    ext = path.suffix.lower()
    mol = None
    for sanitize in (True, False):
        if ext in (".sdf", ".mol", ".sd"):
            suppl = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=sanitize)
            mol = next((m for m in suppl if m is not None), None)
        elif ext == ".mol2":
            mol = Chem.MolFromMol2File(str(path), removeHs=False, sanitize=sanitize)
        elif ext == ".pdb":
            mol = Chem.MolFromPDBFile(str(path), removeHs=False, sanitize=sanitize)
        else:
            raise ValueError(f"Unsupported ligand format: {path}")
        if mol is not None:
            break
    if mol is None or mol.GetNumConformers() == 0:
        raise ValueError(f"RDKit could not read ligand with 3D coordinates: {path}")
    return mol


def is_hydrogen_line(line: str) -> bool:
    elem = line[76:78].strip().upper()
    if elem:
        return elem in ("H", "D")
    return line[12:16].strip().upper().startswith(("H", "D"))  # no element column: protein H names start with H


def read_receptor_lines(path: Path, keep_waters: bool, keep_hetero: bool,
                        keep_h: bool = False) -> tuple[list[str], set[str]]:
    """Return ATOM/HETATM (+TER) lines of the receptor, removing any ligand already present."""
    lines, chains = [], set()
    for line in path.read_text().splitlines():
        rec = line[:6].strip()
        if rec in ("ATOM", "HETATM"):
            if not keep_h and is_hydrogen_line(line):
                continue
            resn = line[17:20].strip() if len(line) < 21 or line[20] == " " else line[17:21].strip()
            resn = resn.upper()
            if resn in LIG_NAMES:
                continue
            if rec == "HETATM":
                if resn in WATER_NAMES and not keep_waters:
                    continue
                if resn not in WATER_NAMES and not keep_hetero:
                    continue
            lines.append(line.rstrip("\n"))
            chains.add(line[21] if len(line) > 21 else " ")
        elif rec == "TER":
            lines.append("TER")
    # collapse duplicate/leading TERs
    clean = []
    for l in lines:
        if l == "TER" and (not clean or clean[-1] == "TER"):
            continue
        clean.append(l)
    if clean and clean[-1] != "TER":
        clean.append("TER")
    if not any(l.startswith("ATOM") for l in clean):
        raise ValueError(f"No protein ATOM records found in receptor: {path}")
    return clean, chains


def renumber(lines: list[str]) -> tuple[list[str], int]:
    out, serial = [], 0
    for l in lines:
        if l.startswith(("ATOM", "HETATM")):
            serial += 1
            l = f"{l[:6]}{serial % 100000:5d}{l[11:]}"
        out.append(l)
    return out, serial


def ligand_pdb_lines(mol: Chem.Mol, chain: str, start_serial: int, resname: str = "LIG") -> list[str]:
    """Write ligand as HETATM LIG with unique atom names and CONECT records."""
    mol = Chem.Mol(mol)
    counts: dict[str, int] = {}
    for i, atom in enumerate(mol.GetAtoms()):
        el = atom.GetSymbol()
        counts[el] = counts.get(el, 0) + 1
        name = f"{el}{counts[el]}"
        if len(name) > 4:
            name = f"{el}{i}"[:4]
        # PDB atom-name alignment: 1-letter elements start in column 14
        name = f" {name:<3s}" if len(el) == 1 and len(name) < 4 else f"{name:<4s}"
        info = Chem.AtomPDBResidueInfo()
        info.SetName(name)
        info.SetResidueName(resname)
        info.SetResidueNumber(1)
        info.SetChainId(chain)
        info.SetIsHeteroAtom(True)
        info.SetOccupancy(1.0)
        info.SetTempFactor(0.0)
        atom.SetMonomerInfo(info)
    block = Chem.MolToPDBBlock(mol, flavor=0)
    # RDKit numbers atoms 1..N: shift serials (and CONECT) after the receptor atoms
    out = []
    for l in block.splitlines():
        if l.startswith(("HETATM", "ATOM")):
            out.append(f"HETATM{int(l[6:11]) + start_serial:5d}{l[11:]}")
        elif l.startswith("CONECT"):
            ids = [int(l[i:i + 5]) + start_serial for i in range(6, len(l.rstrip()), 5)]
            out.append("CONECT" + "".join(f"{x:5d}" for x in ids))
    return out


def pick_chain(used: set[str]) -> str:
    for c in "CLDEFGHIJKMNOPQRSTUVWXYZ":
        if c not in used:
            return c
    return "Z"


def build_complex(rec_path: Path, lig_path: Path, out_pdb: Path,
                  keep_waters: bool, keep_hetero: bool, keep_h: bool = False) -> None:
    rec_lines, chains = read_receptor_lines(rec_path, keep_waters, keep_hetero, keep_h)
    rec_lines, last_serial = renumber(rec_lines)
    mol = read_ligand(lig_path)
    if not keep_h:
        # The challenge validator (AssignBondOrdersFromTemplate) fails on ligands with explicit H atoms
        # whenever the SMILES has [nH] / [C@H]-like atoms, so only heavy atoms are written.
        try:
            mol = Chem.RemoveHs(mol)  # sanitizing keeps the H counts of [nH], [C@H]... so the PDB can be written
        except Exception:
            mol = Chem.RemoveHs(mol, sanitize=False)
    lig_lines = ligand_pdb_lines(mol, pick_chain(chains), last_serial)
    hetatm = [l for l in lig_lines if not l.startswith("CONECT")]
    conect = [l for l in lig_lines if l.startswith("CONECT")]
    out = ["REMARK   1 RECEPTOR " + str(rec_path),
           "REMARK   1 LIGAND   " + str(lig_path)]
    out += rec_lines + hetatm + ["TER"] + conect + ["END"]
    out_pdb.write_text("\n".join(out) + "\n")


# ----------------------------------------------------------------------------- stereochemistry gate
def _import_check_identity():
    try:
        from posebusters.modules.identity import check_identity
    except ImportError:
        sys.exit("ERROR: the stereochemistry gate needs PoseBusters (pip install posebusters); "
                 "or pass --no_stereo_gate to skip it.")
    return check_identity


def ligand_from_pdb(pdb_path: Path, ref: Chem.Mol) -> Chem.Mol:
    """Ligand (resname LIG, heavy atoms + CONECT) of a submission PDB, with bond orders from `ref`."""
    lines = [l for l in Path(pdb_path).read_text().splitlines() if l.startswith(("HETATM", "CONECT"))]
    serials = {int(l[6:11]) for l in lines if l.startswith("HETATM") and l[17:20].strip() == "LIG"}
    keep = [l for l in lines
            if (l.startswith("HETATM") and l[17:20].strip() == "LIG")
            or (l.startswith("CONECT") and int(l[6:11]) in serials)]
    lig = Chem.MolFromPDBBlock("\n".join(keep) + "\nEND\n", removeHs=True, sanitize=False,
                               proximityBonding=False)
    if lig is None:
        raise ValueError("RDKit could not parse the LIG residue")
    RDLogger.DisableLog("rdApp.*")
    try:
        return AllChem.AssignBondOrdersFromTemplate(ref, lig)
    finally:
        RDLogger.EnableLog("rdApp.*")


def check_stereo_pdb(pdb_path: Path, smiles: str | None, check_identity=None) -> tuple[bool, str]:
    """Same test as the scorer: PoseBusters `stereo_tetrahedral` (InChI /t /m /s layers of the pose,
    inferred from its 3D coordinates, vs. the ligand SMILES). Returns (passed, message)."""
    if is_none(smiles):
        return False, "no reference SMILES for this molecule"
    check_identity = check_identity or _import_check_identity()
    ref = Chem.MolFromSmiles(str(smiles))
    if ref is None:
        return False, f"cannot parse reference SMILES '{smiles}'"
    try:
        lig = ligand_from_pdb(pdb_path, ref)
    except ValueError as e:
        return False, f"ligand does not match the SMILES ({e})"
    res = check_identity(lig, ref)["results"]
    if "stereo_tetrahedral" not in res:
        return False, "InChI could not be generated for the pose or the reference"
    if not res["stereo_tetrahedral"]:
        return False, "stereo_tetrahedral FAILED (inverted tetrahedral centre vs. SMILES)"
    return True, "ok"


# ----------------------------------------------------------------------------- validation
def validate_structure_submission(zip_path: Path, expected_ids=None, expected_ligand_smiles=None,
                                  require_lig_resname=True) -> tuple[bool, list[str]]:
    """Same checks as validation/structure_validation.py from the challenge tutorial."""
    import MDAnalysis as mda
    import warnings
    warnings.filterwarnings("ignore")

    errors: list[str] = []
    with zipfile.ZipFile(zip_path, "r") as zf:
        pdb_files = [n for n in zf.namelist() if n.lower().endswith(".pdb")]
        if not pdb_files:
            return False, ["Zip file contains no PDB files."]
        submitted = {Path(n).stem for n in pdb_files}
        if expected_ids is not None:
            missing = sorted({str(x) for x in expected_ids} - submitted)
            if missing:
                errors.append(f"Missing {len(missing)} expected structure(s): {missing[:20]}")
            extra = sorted(submitted - {str(x) for x in expected_ids})
            if extra:
                errors.append(f"{len(extra)} unexpected structure id(s): {extra[:20]}")
        elif len(pdb_files) != STRUCTURE_DATASET_SIZE:
            errors.append(f"Zip contains {len(pdb_files)} .pdb files, expected {STRUCTURE_DATASET_SIZE}.")

        if require_lig_resname:
            with tempfile.TemporaryDirectory() as tmpdir:
                for name in pdb_files:
                    tmp_path = zf.extract(name, path=tmpdir)
                    try:
                        u = mda.Universe(tmp_path)
                        ligands = u.select_atoms("resname LIG")
                        if len(ligands) == 0:
                            errors.append(f"{name}: Missing residue 'LIG'")
                            continue
                        if len(ligands.residues) > 1:
                            errors.append(f"{name}: Found {len(ligands.residues)} 'LIG' residues, expected 1")
                        if len(u.segments) > 3:
                            errors.append(f"{name}: Found {len(u.segments)} chains, expected 3 or fewer")
                        if expected_ligand_smiles is not None:
                            pid = Path(name).stem
                            smi = expected_ligand_smiles.get(pid)
                            if smi is None:
                                continue
                            ref = Chem.MolFromSmiles(smi)
                            if ref is None:
                                errors.append(f"{name}: Could not parse expected SMILES for '{pid}'")
                                continue
                            lig_pdb = Path(tmpdir) / f"{pid}_lig.pdb"
                            ligands.write(str(lig_pdb))
                            lig = Chem.MolFromPDBFile(str(lig_pdb), removeHs=True, sanitize=False)
                            if lig is None:
                                errors.append(f"{name}: RDKit could not parse LIG residue")
                                continue
                            try:
                                RDLogger.DisableLog("rdApp.*")
                                AllChem.AssignBondOrdersFromTemplate(ref, lig)
                            except ValueError:
                                errors.append(f"{name}: Ligand connectivity does not match expected SMILES '{smi}'")
                            finally:
                                RDLogger.EnableLog("rdApp.*")
                    except Exception as e:
                        errors.append(f"{name}: MDAnalysis failed to parse file: {e}")
    return len(errors) == 0, errors


def load_expected(test_csv: str | None, df: pd.DataFrame, project_dir: Path):
    """Expected ids/SMILES: from the challenge test CSV (or a .smi 'SMILES name' file), else from
    Scipion .smi files."""
    if test_csv:
        try:
            if str(test_csv).lower().endswith(".smi"):
                pairs = [l.split()[:2] for l in Path(test_csv).read_text().splitlines() if len(l.split()) >= 2]
                smi = {name: s for s, name in pairs}
                print(f"Loaded {len(smi)} expected ligands from {test_csv}")
                return set(smi), smi
            t = pd.read_csv(test_csv)
            print(f"Loaded {len(t)} expected ligands from {test_csv}")
            return set(t["Molecule_Name"]), dict(zip(t["Molecule_Name"], t["SMILES"]))
        except Exception as e:
            print(f"WARNING: could not read test CSV '{test_csv}' ({e}); "
                  f"falling back to smallMoleculeFile .smi files")
    smiles = {}
    if "smallMoleculeFile" in df.columns:
        for _, r in df.iterrows():
            p = resolve(str(r["smallMoleculeFile"]), project_dir)
            if p.suffix.lower() == ".smi" and p.exists():
                tok = p.read_text().split()
                if tok:
                    smiles[r["molName"]] = tok[0]
    return None, (smiles or None)


def select_rows(df: pd.DataFrame, args, label: str, keep_all: bool = False) -> pd.DataFrame:
    """Apply enabled filter, best-pose sorting and one-row-per-molecule selection.
    With keep_all every pose row is kept (best first) so the stereo gate can fall back to the next one."""
    if "enabled" in df.columns and not args.include_disabled:
        n0 = len(df)
        df = df[df["enabled"].astype(str).isin(["1", "True", "true"])]
        if len(df) != n0:
            print(f"[{label}] skipped {n0 - len(df)} disabled rows")
    if args.sort_by:
        if args.sort_by not in df.columns:
            sys.exit(f"ERROR: --sort_by column '{args.sort_by}' not in {label}")
        df = df.assign(_key=pd.to_numeric(df[args.sort_by], errors="coerce"))
        df = df.sort_values("_key", ascending=args.ascending, na_position="last").drop(columns="_key")
    dups = df["molName"].duplicated().sum()
    if keep_all:
        if dups:
            print(f"[{label}] {dups} extra pose rows kept as stereo-gate fallbacks "
                  f"(ranked by {args.sort_by or 'file order'})")
        return df.copy()
    if dups:
        print(f"[{label}] {dups} duplicate molName rows: keeping "
              f"{'best by ' + args.sort_by if args.sort_by else 'the first occurrence'}")
    return df.drop_duplicates("molName", keep="first").copy()


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", type=Path, help="Scipion-exported CSV (one row per pose)")
    ap.add_argument("-o", "--outdir", type=Path, default=None,
                    help="Output folder: pdbs/{id}.pdb, <name>.zip, manifest.csv, validation.txt (default: submission_<csv stem>)")
    ap.add_argument("--project_dir", type=Path, default=None,
                    help="Scipion project dir that Runs/... paths are relative to "
                         "(default: inferred from smallMoleculeFile, else the CSV folder)")
    ap.add_argument("--sort_by", default=None,
                    help="If a molecule has several rows, keep the best one according to this column "
                         "(e.g. consensusScore). Default: keep the first row.")
    ap.add_argument("--ascending", action="store_true",
                    help="Lower --sort_by value is better (default: higher is better)")
    ap.add_argument("--fill_csv", type=Path, nargs="+", default=[],
                    help="Extra CSV(s) in the same format, used in the given order ONLY for molecules "
                         "missing from the main CSV (or whose pose files failed or failed the stereo gate), "
                         "e.g. a plain Boltz/Protenix top-1 table, to complete the 400-structure zip")
    ap.add_argument("--include_disabled", action="store_true", help="Also use rows with enabled != 1")
    ap.add_argument("--keep_waters", action="store_true", help="Keep waters from the receptor PDB")
    ap.add_argument("--keep_hetero", action="store_true",
                    help="Keep non-water HETATM (ions/cofactors) from the receptor PDB")
    ap.add_argument("--keep_h", action="store_true",
                    help="Keep hydrogens (ligand and receptor) in the PDBs. Default: heavy atoms only, "
                         "required to pass the challenge validation for ligands with [nH]/[C@H] atoms")
    ap.add_argument("--test_csv", default=TEST_CSV_HF,
                    help="Challenge blinded CSV (Molecule_Name,SMILES) or a .smi file ('SMILES name' lines) "
                         "for validation and the stereo gate. Local path or hf:// URL (needs huggingface_hub). "
                         "Use '' to skip (then the SMILES come from the Scipion smallMoleculeFile .smi files).")
    ap.add_argument("--no_stereo_gate", action="store_true",
                    help="Do NOT check tetrahedral stereochemistry with PoseBusters (not recommended: "
                         "compounds failing it score zero)")
    ap.add_argument("--stereo_fallback", action="store_true",
                    help="If a molecule has no pose passing the stereo gate, still write its best-ranked "
                         "pose (listed in stereo_gate.txt, marked in manifest.csv) instead of stopping")
    ap.add_argument("--no_validate", action="store_true", help="Skip the final validation step")
    ap.add_argument("--overwrite", action="store_true", help="Overwrite an existing output folder")
    args = ap.parse_args()
    gate = not args.no_stereo_gate
    check_identity = _import_check_identity() if gate else None

    project_dir = args.project_dir
    sources = []  # (csv_path, selected dataframe), in priority order
    for i, csv in enumerate([args.csv] + list(args.fill_csv)):
        d = read_csv_fixed(csv)
        for col in ("molName", "poseFile", "proteinFile"):
            if col not in d.columns:
                sys.exit(f"ERROR: column '{col}' not found in {csv}")
        if project_dir is None:
            project_dir = infer_project_dir(d, csv)
            print(f"Scipion project dir: {project_dir}")
        d = select_rows(d, args, csv.name, keep_all=gate)
        d["source_csv"] = csv.name
        sources.append((csv, d))
    df = sources[0][1]

    # reference ids / SMILES (needed by the stereo gate before anything is accepted)
    exp_ids, exp_smiles = load_expected(args.test_csv or None, df, project_dir)
    if gate and not exp_smiles:
        sys.exit("ERROR: the stereo gate needs the reference SMILES. Pass --test_csv with a local copy of "
                 "the challenge CSV (or a .smi file), or --no_stereo_gate to skip the gate.")

    outdir = args.outdir or args.csv.resolve().parent / f"submission_{args.csv.stem}"
    pdbDir = outdir / "pdbs"
    if pdbDir.exists() and any(pdbDir.glob("*.pdb")) and not args.overwrite:
        sys.exit(f"ERROR: {pdbDir} already has PDB files; use --overwrite")
    pdbDir.mkdir(parents=True, exist_ok=True)
    for f in pdbDir.glob("*.pdb"):
        f.unlink()

    ok_rows, failures, done = [], [], set()
    rejected: dict[str, list[str]] = {}      # molName -> reasons the candidate poses were discarded
    held: dict[str, tuple] = {}              # molName -> (row, pdb text) of the best-ranked rejected pose
    for csv, d in sources:
        n_before = len(done)
        for _, r in d.iterrows():
            mid = str(r["molName"])
            if mid in done:
                continue
            out_pdb = pdbDir / f"{mid}.pdb"
            try:
                if is_none(r["poseFile"]) or is_none(r["proteinFile"]):
                    raise ValueError("poseFile/proteinFile is empty")
                lig = resolve(str(r["poseFile"]), project_dir)
                rec = resolve(str(r["proteinFile"]), project_dir)
                for p in (lig, rec):
                    if not p.exists():
                        raise FileNotFoundError(p)
                build_complex(rec, lig, out_pdb, args.keep_waters, args.keep_hetero, args.keep_h)
                if gate:
                    passed, msg = check_stereo_pdb(out_pdb, exp_smiles.get(mid), check_identity)
                    if not passed:
                        rejected.setdefault(mid, []).append(f"{csv.name}: {Path(str(r['poseFile'])).name}: {msg}")
                        held.setdefault(mid, (r, out_pdb.read_text()))
                        out_pdb.unlink()
                        continue
                r = r.copy()
                r["stereo_gate"] = "pass" if gate else "skipped"
                ok_rows.append(r)
                done.add(mid)
            except Exception as e:
                failures.append((mid, str(e)))
                print(f"  FAILED {mid} ({csv.name}): {e}")
                if out_pdb.exists():
                    out_pdb.unlink()
        print(f"{csv.name}: built {len(done) - n_before} complexes")

    # molecules for which no candidate pose passed the stereo gate
    no_pass = sorted(m for m in rejected if m not in done)
    if gate:
        n_fixed = sum(1 for m in rejected if m in done)
        print(f"\nStereo gate: {len(rejected)} molecules had >=1 pose rejected; "
              f"{n_fixed} recovered with another pose, {len(no_pass)} with no passing pose")
    if no_pass and args.stereo_fallback:
        for mid in no_pass:
            r, text = held[mid]
            (pdbDir / f"{mid}.pdb").write_text(text)
            r = r.copy()
            r["stereo_gate"] = "FAILED (fallback)"
            ok_rows.append(r)
            done.add(mid)

    manifest = outdir / "manifest.csv"
    pd.DataFrame(ok_rows).to_csv(manifest, index=False)
    n_main = sum(1 for r in ok_rows if r["source_csv"] == args.csv.name)
    print(f"\n{n_main} from {args.csv.name}, {len(ok_rows) - n_main} from --fill_csv")
    print(f"Wrote {len(ok_rows)} complexes to {pdbDir}  ({len(failures)} failed)")
    print(f"Manifest of selected poses: {manifest}")

    # ---- hard gate: re-check every PDB that is about to be zipped, exactly as written
    if gate:
        final_bad = {}
        for p in sorted(pdbDir.glob("*.pdb")):
            passed, msg = check_stereo_pdb(p, exp_smiles.get(p.stem), check_identity)
            if not passed:
                final_bad[p.stem] = msg
        report = outdir / "stereo_gate.txt"
        lines = [f"molecules with no stereo-valid pose ({len(no_pass)}): "
                 + ("written anyway (--stereo_fallback)" if args.stereo_fallback else "NOT written")]
        for m in no_pass:
            lines += [f"  {m}"] + [f"      {x}" for x in rejected[m]]
        lines += [f"final re-check failures in pdbs/ ({len(final_bad)}):"]
        lines += [f"  {m}: {x}" for m, x in final_bad.items()]
        report.write_text("\n".join(lines) + "\n")
        unexpected = set(final_bad) - set(no_pass)       # fails now but passed when built: should not happen
        blocking = unexpected or (no_pass and not args.stereo_fallback)
        if blocking:
            print(f"❌ Stereo gate: {len(no_pass)} molecules have no stereo-valid pose"
                  f"{' and ' + str(len(unexpected)) + ' written PDBs fail the re-check' if unexpected else ''}; "
                  f"zip NOT created. See {report}.")
            for m in (no_pass + sorted(unexpected))[:30]:
                print(f"  - {m}")
            print("  Fix them (new pose, --fill_csv with another method) or use --stereo_fallback to write them anyway.")
            sys.exit(1)
        if no_pass:
            print(f"⚠️  {len(no_pass)} molecules are written with a FAILING stereo pose (they will score zero): "
                  f"{no_pass[:20]}{' ...' if len(no_pass) > 20 else ''}  (see {report})")
        else:
            print("✅ Stereo gate: every pose passes PoseBusters stereo_tetrahedral.")

    zip_path = outdir / f"{outdir.name}.zip"
    pdbs = sorted(pdbDir.glob("*.pdb"))
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for p in pdbs:
            zf.write(p, arcname=p.name)
    print(f"Created zip archive: {zip_path} ({len(pdbs)} files)")

    if args.no_validate:
        return
    try:
        import MDAnalysis  # noqa: F401
    except ImportError:
        print("MDAnalysis not installed: skipping validation (pip install MDAnalysis)")
        return
    if exp_ids is None and all(p.stem.startswith("blind_challenge_") for p in pdbs):
        # test CSV not available: infer the ids from the challenge naming so missing ones can be reported
        exp_ids = {f"blind_challenge_{i:03d}" for i in range(1, STRUCTURE_DATASET_SIZE + 1)}
        print("Expected ids inferred as blind_challenge_001..400 (test CSV not available; "
              "use --test_csv with a local copy to also check the ligand SMILES of every molecule)")
    if exp_ids is not None:
        missing = sorted(exp_ids - {p.stem for p in pdbs})
        if missing:
            print(f"Molecules with no structure ({len(missing)}): {missing}")
    is_valid, errs = validate_structure_submission(zip_path, exp_ids, exp_smiles)
    report = outdir / "validation.txt"
    report.write_text("VALID\n" if is_valid else "\n".join(errs) + "\n")
    if is_valid:
        print("✅ Submission is valid — ready to upload.")
    else:
        print(f"❌ Submission is invalid ({len(errs)} issues, see {report}):")
        for m in errs[:30]:
            print(f"  - {m}")
        if len(errs) > 30:
            print(f"  ... {len(errs) - 30} more")
        sys.exit(1)


if __name__ == "__main__":
    main()
