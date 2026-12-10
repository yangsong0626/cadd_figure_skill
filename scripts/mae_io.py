"""
mae_io.py - read Schrödinger Maestro files (.mae / .maegz / .mae.gz) without Schrödinger.

Splits a file into a protein PDB and a ligand SDF so the rest of the pipeline stays format-agnostic.
Typical inputs:
  * Glide pose viewer  (*_pv.maegz): first entry = receptor, then one entry per pose
  * a plain ligand file exported from a project table (every entry = one ligand)
  * a prepared protein (*.mae from Protein Preparation Wizard), optionally with the ligand in it

Every Maestro property (r_i_docking_score, r_i_glide_gscore, s_m_title, ...) is kept as an SD tag.
Needs RDKit built with maeparser (the PyPI wheel is).
"""
import gzip
import os
import tempfile

AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE",
      "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "ASH",
      "GLH", "LYN", "ARN", "MSE", "ACE", "NMA", "NME"}
WATER = {"HOH", "WAT", "SPC", "TIP", "T3P", "T4P", "TIP3", "SOL"}

# score-like tags, in the order they are preferred when the user names none
SCORE_TAGS = [
    ("r_i_docking_score", "docking score", "asc"),
    ("r_i_glide_gscore", "GlideScore", "asc"),
    ("r_glide_emodel", "Emodel", "asc"),
    ("r_user_Pred_dG", "pred ΔG", "asc"),
    ("r_fep_pred_dg", "pred ΔG", "asc"),
    ("minimizedAffinity", "Vina", "asc"),
    ("CNNaffinity", "CNN affinity", "desc"),
    ("CNNscore", "CNN score", "desc"),
    ("docking_score", "score", "asc"),
    ("SCORE", "score", "asc"),
]


def is_mae(path):
    p = (path or "").lower()
    return p.endswith(".mae") or p.endswith(".maegz") or p.endswith(".mae.gz")


def _supplier(path):
    from rdkit import Chem
    fh = gzip.open(path, "rb") if path.lower().endswith(("gz",)) else open(path, "rb")
    return Chem.MaeMolSupplier(fh, removeHs=False, sanitize=False), fh


def _residue_kind(m):
    n_aa = n_wat = 0
    for at in m.GetAtoms():
        ri = at.GetPDBResidueInfo()
        rn = ri.GetResidueName().strip().upper() if ri else ""
        if rn in AA:
            n_aa += 1
        elif rn in WATER:
            n_wat += 1
    n = max(1, m.GetNumAtoms())
    if n_aa / n > 0.5 and m.GetNumAtoms() > 100:
        return "protein"
    if n_wat / n > 0.9:
        return "water"
    return "ligand"


def split_mae(path, workdir=None, prefix=None):
    """Return dict(protein=<pdb or None>, ligands=<sdf or None>, n_ligands, tags, titles)."""
    from rdkit import Chem
    workdir = workdir or tempfile.mkdtemp(prefix="mae_")
    os.makedirs(workdir, exist_ok=True)
    stem = prefix or os.path.basename(path).split(".")[0]
    sup, fh = _supplier(path)
    proteins, ligands = [], []
    for m in sup:
        if m is None:
            continue
        try:
            m.UpdatePropertyCache(strict=False)
        except Exception:
            pass
        kind = _residue_kind(m)
        if kind == "protein":
            proteins.append(m)
        elif kind == "ligand":
            ligands.append(m)
    fh.close()

    out = dict(protein=None, ligands=None, n_ligands=len(ligands), tags=set(), titles=[])
    if proteins:
        prot = proteins[0]
        for extra in proteins[1:]:          # several protein entries -> one PDB
            prot = Chem.CombineMols(prot, extra)
        pdb = os.path.join(workdir, f"{stem}_protein.pdb")
        Chem.MolToPDBFile(prot, pdb, flavor=4)
        out["protein"] = pdb
    if ligands:
        sdf = os.path.join(workdir, f"{stem}_ligands.sdf")
        w = Chem.SDWriter(sdf)
        w.SetKekulize(False)
        for i, m in enumerate(ligands):
            title = m.GetProp("_Name") if m.HasProp("_Name") else (m.GetProp("s_m_title") if m.HasProp("s_m_title") else f"pose-{i + 1}")
            m.SetProp("_Name", title or f"pose-{i + 1}")
            out["titles"].append(m.GetProp("_Name"))
            out["tags"].update(m.GetPropNames())
            try:
                Chem.SanitizeMol(m)
            except Exception:
                pass
            w.write(m)
        w.close()
        out["ligands"] = sdf
    return out


def to_pdb(path, workdir=None):
    r = split_mae(path, workdir)
    if not r["protein"]:
        raise SystemExit(f"{path}: no protein entry found")
    return r["protein"]


def to_sdf(path, workdir=None):
    r = split_mae(path, workdir)
    if not r["ligands"]:
        raise SystemExit(f"{path}: no ligand entries found")
    return r["ligands"]


def pick_score_tag(tags):
    """first known score tag present -> (tag, label, sort order) or None"""
    for tag, label, order in SCORE_TAGS:
        if tag in tags:
            return tag, label, order
    return None
