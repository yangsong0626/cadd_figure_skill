#!/usr/bin/env python3
"""
render_pose.py - publication-style 3D ligand/protein binding-site figures with PyMOL.

Two ways to give the structure:
  1) one complex file (crystal structure, MD frame):
       render_pose.py --complex 4hjo.pdb [--ligand-sel "resn ERL"] -o fig.png
  2) protein + ligand pose (docking, FEP, generated poses):
       render_pose.py --protein rec.pdb --ligand poses.sdf [--pose 1] -o fig.png

Extras:
  --ref ref.sdf        overlay a reference ligand (e.g. crystal pose vs docked pose)
  --surface            transparent pocket surface
  --labels all|contacts|none
  --view "<18 floats>" reuse a saved PyMOL view (get it with get_view in PyMOL,
                       or from the *_view.txt file this script writes)
  --turn y:30,x:-15    rotate the camera after auto-orienting
  --html               also write an interactive 3Dmol.js page for sharing
  --highlight-diff     with --ref = parent compound: highlight the atoms that changed
                       (RDKit MCS), grey out the parent, list gained/lost interactions
  --offtarget off.pdb  selectivity view: superpose an off-target, show/label the pocket
                       residues that differ and flag off-target atoms that clash
  --caption "text"     caption line(s) in the top-left corner (repeatable)

Outputs (same stem as -o):
  fig.png              ray-traced image
  fig.pse              PyMOL session to fine-tune by hand
  fig_view.txt         the camera view, to reproduce the angle in other figures
  fig_contacts.csv     the interactions drawn (H-bond / pi-stack, residue, distance)
  fig.html             (with --html) interactive viewer
  fig_diff.csv         (with --highlight-diff) gained / lost / kept interactions vs parent
  fig_selectivity.csv  (with --offtarget) pocket residue comparison target vs off-target
"""
import argparse
import csv
import json
import math
import os
import sys

import numpy as np

# RDKit must be loaded before PLIP/OpenBabel: importing it after `plip` segfaults (clashing native libs)
try:
    from rdkit import Chem as _Chem  # noqa: F401
    from rdkit.Chem import rdFMCS as _rdFMCS  # noqa: F401
except ImportError:
    pass
from pymol import cmd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# ---------------------------------------------------------------- palette
# Okabe-Ito based, readable on white and for colour-blind readers
PALETTE = {
    "lig_c": "0x2A9D8F",      # ligand carbons (teal)
    "ref_c": "0xE76F51",      # reference ligand carbons (coral)
    "res_c": "0x8C8C8C",      # pocket residue carbons
    "cartoon": "0xC9CED6",
    "hbond": "0xE69F00",      # orange dashes
    "pi": "0x009E73",         # green dashes
    "surface": "0xE8E8E8",
    "label": "0x222222",
    "hl": "0xC2185B",         # changed atoms (magenta)
    "parent_c": "0xA6A6A6",   # parent carbons in diff mode
    "lost": "0x9E9E9E",       # lost interactions (grey dashes)
    "off_cartoon": "0xD9C9EA",
    "off_c": "0x7E57C2",      # off-target carbons (purple)
    "clash": "0xD32F2F",
    "salt": "0x0072B2",       # salt bridges (blue)
    "halogen": "0x56B4E9",    # halogen bonds (sky)
    "cationpi": "0xD55E00",   # cation-pi (vermillion)
    "metal": "0x6D4C41",      # metal coordination (brown)
    "hydrophobic": "0xB8B8B8",
    "water": "0x4FA3E0",      # water bridges
}


# ---------------------------------------------------------------- styles
# rendering knobs that are not colours; PALETTE above holds the colours. Both are overridden by
# --style <preset> and then by --style-file <json>.
STYLE = {
    "bg": "0xFFFFFF",
    "outline": False,          # black outlines (ray_trace_mode 1)
    "outline_gain": 0.05,
    "ambient": 0.6, "direct": 0.45, "reflect": 0.4, "specular": 0.15,
    "fog": True, "fog_start": 0.55,
    "cartoon_transparency": 0.5,
    "res_radius": 0.17, "lig_radius": 0.24, "ref_radius": 0.16,
    "dash_radius": 0.09, "dash_gap": 0.25, "dash_length": 0.18,
    "label_size": 13,          # viewport px, scales with the output width
    "halo": "0xFFFFFF",        # outline around label / caption text
    "text": "0x141414",        # caption text
    "legend_text": "0x282828",
    "leader": "0x5A5A5A",      # label leader lines
    "fade_c": "0xBDBDBD",      # identical residues in selectivity mode
    "surface_transparency": 0.55,
    "res_hetero": None,        # None = element colours on residues; a colour = grey them out
}

STYLE_PRESETS = {
    "clean": ("default: light cartoon, teal ligand, no outlines", {}),
    "paper": ("journal figure: outlines, thinner sticks, smaller labels, no fog", {
        "outline": True, "outline_gain": 0.02, "fog": False, "cartoon_transparency": 0.6,
        "res_radius": 0.14, "lig_radius": 0.21, "ref_radius": 0.14, "dash_radius": 0.07,
        "label_size": 12, "cartoon": "0xD5D9DF", "res_c": "0xADADAD",
    }),
    "slide": ("talks: thick sticks, big labels, stronger colours", {
        "res_radius": 0.21, "lig_radius": 0.32, "ref_radius": 0.2, "dash_radius": 0.13,
        "dash_gap": 0.3, "dash_length": 0.25, "label_size": 17, "cartoon_transparency": 0.4,
        "lig_c": "0x00A896", "hbond": "0xF29E00", "pi": "0x00A86B", "cartoon": "0xBFC6D1",
    }),
    "dark": ("dark background for black slide templates", {
        "bg": "0x14171C", "ambient": 0.5, "direct": 0.55, "fog_start": 0.45,
        "cartoon_transparency": 0.45, "halo": "0x14171C", "text": "0xF2F2F2",
        "legend_text": "0xE6E6E6", "leader": "0xB0B0B0", "fade_c": "0x555B66",
        "cartoon": "0x4A5260", "res_c": "0xA9AFB8", "lig_c": "0x4FD1C5", "ref_c": "0xFF8A65",
        "hbond": "0xFFD166", "pi": "0x06D6A0", "label": "0xF2F2F2", "surface": "0x3A404A",
        "parent_c": "0x7A808A", "lost": "0x808080", "hl": "0xFF4FA3",
        "off_cartoon": "0x5B4B73", "off_c": "0xB39DDB", "clash": "0xFF5252",
        "salt": "0x5DADE2", "halogen": "0x9AD1F5", "cationpi": "0xFF8C42", "metal": "0xC49A6C",
        "hydrophobic": "0x6B6F76", "water": "0x7FC8F8",
    }),
    "maestro": ("Maestro-like: green ligand, grey ribbon, yellow H-bonds, cyan pi", {
        "cartoon_transparency": 0.3, "cartoon": "0xDCDCDC", "res_c": "0x9A9A9A",
        "lig_c": "0x3CB043", "hbond": "0xE6C200", "pi": "0x1E90FF", "res_radius": 0.14,
        "lig_radius": 0.22, "dash_radius": 0.08,
    }),
    "focus": ("everything grey except the ligand and its interactions", {
        "cartoon_transparency": 0.65, "cartoon": "0xE2E2E2", "res_c": "0xC2C2C2",
        "res_hetero": "0xB5B5B5", "label": "0x555555", "fog_start": 0.45,
    }),
}


def resolve_style(name="clean", style_file=None):
    """merged (palette, style) dicts for a preset plus an optional JSON override file"""
    pal, sty = dict(PALETTE), dict(STYLE)
    overrides = {}
    if style_file:
        with open(style_file) as f:
            overrides = json.load(f)
        name = overrides.pop("base", name) if name in (None, "clean") else name
    if name not in STYLE_PRESETS:
        sys.exit(f"unknown --style {name}; choose from {', '.join(STYLE_PRESETS)}")
    for src in (STYLE_PRESETS[name][1], overrides):
        for k, v in src.items():
            if k in pal:
                pal[k] = v.replace("#", "0x") if isinstance(v, str) else v
            elif k in sty:
                sty[k] = v.replace("#", "0x") if isinstance(v, str) and v.startswith("#") else v
            elif k != "base":
                print(f"[style] ignoring unknown key {k!r}")
    return pal, sty


def apply_style(name="clean", style_file=None):
    pal, sty = resolve_style(name, style_file)
    PALETTE.update(pal)
    STYLE.update(sty)

# (cartoon, pocket carbons) per chain: blue-grey, sand, lilac, rose, slate — no greens (ligand is teal)
CHAIN_COLORS = [("0xB8C7DC", "0x6F86A8"), ("0xE6D3AE", "0xA88A52"),
                ("0xD5C6E0", "0x8E76AA"), ("0xE7C6CB", "0xA86B75"), ("0xC9CCD3", "0x7C818C")]


def chain_order():
    """protein chains, the ones touching the ligand first, so they get the most distinct colours"""
    near = cmd.get_chains("prot and (prot within 5 of lig)")
    return near + [c for c in cmd.get_chains("prot") if c not in near]


def chain_colors():
    return {ch: CHAIN_COLORS[i % len(CHAIN_COLORS)] for i, ch in enumerate(chain_order())}


def pdb_chain_names(path):
    """chain -> molecule name from PDB COMPND records (empty for other formats)"""
    out = {}
    if not path or not path.lower().endswith((".pdb", ".ent")):
        return out
    mol = None
    with open(path) as f:
        for line in f:
            if line.startswith("ATOM"):
                break
            if not line.startswith("COMPND"):
                continue
            t = line[10:].strip().rstrip(";")
            if t.startswith("MOLECULE:"):
                mol = t.split(":", 1)[1].strip()
            elif t.startswith("CHAIN:") and mol:
                for ch in t.split(":", 1)[1].replace(";", "").split(","):
                    out[ch.strip()] = mol
    return out

AROMATIC_RINGS = {
    "PHE": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
    "TYR": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
    "TRP": [["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"], ["CG", "CD1", "NE1", "CE2", "CD2"]],
}
for his in ("HIS", "HSD", "HSE", "HSP", "HID", "HIE", "HIP"):
    AROMATIC_RINGS[his] = [["CG", "ND1", "CD2", "CE1", "NE2"]]

THREE2ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "HSD": "H", "HSE": "H", "HSP": "H", "HID": "H", "HIE": "H", "HIP": "H",
    "CYX": "C", "ASH": "D", "GLH": "E", "LYN": "K", "MSE": "M",
}


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = p.add_argument_group("input")
    src.add_argument("--complex", help="single file with protein + ligand (pdb/cif)")
    src.add_argument("--protein-sel", help='keep only this part of the protein, e.g. "chain A+B+C+D" '
                                           "(one copy of an assembly)")
    src.add_argument("--ligand-sel", help='PyMOL selection for the ligand in --complex, e.g. "resn ERL and chain A". '
                                          "Default: largest non-polymer, non-solvent, non-ion residue")
    src.add_argument("--pv", help="Glide pose viewer / any Maestro file with receptor + poses (.mae/.maegz)")
    src.add_argument("--protein", help="protein file (pdb/cif/pdbqt/mae)")
    src.add_argument("--ligand", help="ligand file (sdf/mol2/pdb/pdbqt/mae/maegz); multi-pose files allowed")
    src.add_argument("--pose", type=int, default=1, help="1-based pose/state in a multi-pose ligand file")
    src.add_argument("--no-ccd", action="store_true",
                     help="with --complex: do not fetch bond orders/H for the ligand from the RCSB CCD")
    src.add_argument("--ref", help="reference ligand to overlay (same frame as protein)")
    src.add_argument("--ref-pose", type=int, default=1)
    src.add_argument("--highlight-diff", action="store_true",
                     help="treat --ref as the parent: highlight changed atoms, report gained/lost contacts")
    src.add_argument("--offtarget", help="off-target protein (pdb/cif) for a selectivity view; superposed on the pocket")
    src.add_argument("--target-name", default="target")
    src.add_argument("--offtarget-name", default="off-target")
    src.add_argument("--offtarget-cartoon", action="store_true", help="also draw the off-target cartoon")

    look = p.add_argument_group("look")
    look.add_argument("-o", "--out", default="binding.png", help="output png")
    look.add_argument("--width", type=int, default=2000)
    look.add_argument("--height", type=int, default=1500)
    look.add_argument("--dpi", type=int, default=300)
    look.add_argument("--pocket-cutoff", type=float, default=4.5, help="residues within this many Å of the ligand")
    look.add_argument("--hbond-cutoff", type=float, default=3.5)
    look.add_argument("--interactions", choices=["auto", "plip", "builtin"], default="auto",
                      help="auto = PLIP when installed (H-bond, salt bridge, halogen, pi, cation-pi, water bridge, "
                           "metal, hydrophobic), otherwise the built-in H-bond + pi detection")
    look.add_argument("--show-hydrophobic", action="store_true", help="draw/label PLIP hydrophobic contacts too")
    look.add_argument("--labels", choices=["contacts", "all", "none"], default="contacts")
    look.add_argument("--label-size", type=int, help="label size (viewport px, scales with output; default from the style)")
    look.add_argument("--surface", action="store_true", help="transparent pocket surface")
    look.add_argument("--no-cartoon", action="store_true")
    look.add_argument("--no-clip", action="store_true", help="do not clip protein in front of the ligand")
    look.add_argument("--transparent", action="store_true", help="transparent background")
    look.add_argument("--style", default="clean", help="look preset: " + ", ".join(STYLE_PRESETS) +
                      " (see --list-styles)")
    look.add_argument("--style-file", help='JSON overriding preset keys, e.g. {"base": "paper", "lig_c": "#F4A261"}')
    look.add_argument("--list-styles", action="store_true", help="print the presets and exit")
    look.add_argument("--lig-color", help="ligand carbons (default from the style)")
    look.add_argument("--ref-color")
    look.add_argument("--color-by-chain", action="store_true",
                      help="soft colour per protein chain (ternary complexes: E3 vs target)")
    look.add_argument("--show-waters", action="store_true", help="show waters bridging ligand and protein")
    look.add_argument("--view", help="PyMOL view: 18 comma/space separated floats, or a *_view.txt file")
    look.add_argument("--turn", help='extra camera rotation after orient, e.g. "y:30,x:-15"')
    look.add_argument("--no-smart-view", action="store_true",
                      help="use PyMOL orient as is (default: search turns for the least occluded view)")
    look.add_argument("--zoom-buffer", type=float, default=5.0, help="Å of space around the ligand; raise to show more pocket")
    look.add_argument("--html", action="store_true", help="also write an interactive 3Dmol.js page")
    look.add_argument("--html-json", help=argparse.SUPPRESS)      # used by grid_poses.py
    look.add_argument("--pose-name", help=argparse.SUPPRESS)
    look.add_argument("--pose-value", help=argparse.SUPPRESS)
    look.add_argument("--outline", action="store_true", help="black outlines (cartoon style, ~3x slower ray tracing)")
    look.add_argument("--no-ray", action="store_true", help="skip ray tracing (fast draft)")
    mv = p.add_argument_group("movie")
    mv.add_argument("--movie", choices=["rock", "spin"], help="also write a rotating GIF/MP4 of the final view")
    mv.add_argument("--movie-angle", type=float, default=30, help="rock amplitude in degrees")
    mv.add_argument("--movie-frames", type=int, help="frames (default 48 rock, 72 spin)")
    mv.add_argument("--movie-fps", type=int, default=20)
    mv.add_argument("--movie-size", default="960x720")
    mv.add_argument("--movie-format", default="gif,mp4", help="gif, mp4 or both")
    mv.add_argument("--gif-width", type=int, default=720, help="GIF is scaled to this width (keeps files small)")
    mv.add_argument("--jobs", type=int, default=max(1, min(4, os.cpu_count() or 1)), help="parallel frame renderers")
    look.add_argument("--caption", action="append", default=[], help="caption line, top-left (repeatable)")
    look.add_argument("--no-legend", action="store_true", help="no automatic legend in diff/selectivity mode")
    look.add_argument("--hl-color")
    return p.parse_args(argv)


def has(name):
    return name in cmd.get_names("all") and cmd.count_atoms(name) > 0


# ---------------------------------------------------------------- maestro
def resolve_mae_inputs(a):
    """turn any .mae/.maegz argument into pdb/sdf files the loaders understand"""
    import mae_io
    if not any(mae_io.is_mae(x) for x in (a.pv, a.complex, a.protein, a.ligand, a.ref, a.offtarget)):
        return
    work = os.path.splitext(a.out)[0] + "_mae"
    for attr in ("pv", "complex"):
        path = getattr(a, attr)
        if path and mae_io.is_mae(path):
            r = mae_io.split_mae(path, work)
            if not (r["protein"] and r["ligands"]):
                sys.exit(f"{path}: need a protein entry and at least one ligand entry")
            a.protein, a.ligand, a.complex = r["protein"], r["ligands"], None
            print(f"[mae] {path}: receptor + {r['n_ligands']} ligand entr{'y' if r['n_ligands'] == 1 else 'ies'}")
    if a.pv and not mae_io.is_mae(a.pv):
        sys.exit("--pv expects a .mae/.maegz file")
    if a.protein and mae_io.is_mae(a.protein):
        a.protein = mae_io.to_pdb(a.protein, work)
    if a.offtarget and mae_io.is_mae(a.offtarget):
        a.offtarget = mae_io.to_pdb(a.offtarget, work)
    for attr in ("ligand", "ref"):
        path = getattr(a, attr)
        if path and mae_io.is_mae(path):
            setattr(a, attr, mae_io.to_sdf(path, work))


# ---------------------------------------------------------------- loading
def load_inputs(a):
    cmd.reinitialize()
    if a.complex:
        cmd.load(a.complex, "cplx")
        cmd.remove("cplx and alt B+C+D")  # keep alt A only
        cmd.alter("cplx", "alt=''")
        if a.ligand_sel:
            lig_sel = f"cplx and ({a.ligand_sel})"
        else:
            lig_sel = auto_ligand("cplx")
        if cmd.count_atoms(lig_sel) == 0:
            sys.exit(f"ligand selection matched no atoms: {lig_sel}")
        cmd.create("lig", lig_sel)
        if not a.no_ccd:
            fix_ligand_from_ccd()
        cmd.create("prot", f"cplx and polymer.protein")
        cmd.create("solv", f"cplx and (solvent or inorganic)")
        cmd.delete("cplx")
    elif a.protein and a.ligand:
        cmd.load(a.protein, "prot")
        cmd.remove("prot and alt B+C+D")
        cmd.alter("prot", "alt=''")
        cmd.create("solv", "prot and (solvent or inorganic)")
        cmd.remove("prot and not polymer.protein")
        cmd.load(a.ligand, "lig_all")
        n = cmd.count_states("lig_all")
        if a.pose > n:
            sys.exit(f"--pose {a.pose} but {a.ligand} has only {n} pose(s)")
        cmd.create("lig", "lig_all", a.pose, 1)
        cmd.delete("lig_all")
    else:
        sys.exit("give either --complex, or --protein and --ligand")

    if a.protein_sel:
        cmd.remove(f"prot and not ({a.protein_sel})")
        cmd.remove(f"solv and not ({a.protein_sel})")
        if not cmd.count_atoms("prot"):
            sys.exit(f"--protein-sel {a.protein_sel!r} left no protein atoms")
    if a.ref:
        cmd.load(a.ref, "ref_all")
        cmd.create("ref", "ref_all", a.ref_pose, 1)
        cmd.delete("ref_all")


CCD_URL = "https://files.rcsb.org/ligands/download/{}_ideal.sdf"


def _ccd_template(resn):
    """ideal SDF of a PDB chemical component, cached in ~/.cache/cadd_figure/ccd"""
    import urllib.request
    cache = os.path.join(os.path.expanduser("~"), ".cache", "cadd_figure", "ccd")
    os.makedirs(cache, exist_ok=True)
    path = os.path.join(cache, f"{resn}.sdf")
    if not os.path.exists(path):
        with urllib.request.urlopen(CCD_URL.format(resn), timeout=20) as r:
            data = r.read()
        if not data.strip():
            raise RuntimeError("empty CCD file")
        with open(path, "wb") as f:
            f.write(data)
    return path


def fix_ligand_from_ccd():
    """PDB ligands have no bond orders or H: take them from the RCSB CCD ideal structure, keep the
    crystal coordinates and atom names. Silently keeps the original ligand when anything fails."""
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.warning")
        resns = set()
        cmd.iterate("lig", "resns.add(resn)", space={"resns": resns})
        if len(resns) != 1:
            return
        resn = resns.pop().strip()
        meta = {}
        cmd.iterate("lig", "meta.update(chain=chain, resi=resi, segi=segi)", space={"meta": meta})
        tmpl = Chem.MolFromMolFile(_ccd_template(resn), removeHs=True)
        cmd.remove("lig and hydro")
        names = []
        cmd.iterate("lig", "names.append(name)", space={"names": names})
        pdb = Chem.MolFromPDBBlock(cmd.get_pdbstr("lig"), removeHs=True, proximityBonding=True)
        if tmpl is None or pdb is None or tmpl.GetNumAtoms() != pdb.GetNumAtoms():
            raise RuntimeError("template and crystal ligand differ in heavy atoms (partial density?)")
        mol = AllChem.AssignBondOrdersFromTemplate(tmpl, pdb)
        Chem.AssignStereochemistryFrom3D(mol)
        molh = Chem.AddHs(mol, addCoords=True)
        cmd.delete("lig")
        cmd.read_molstr(Chem.MolToMolBlock(molh), "lig")
        for i, n in enumerate(names, start=1):
            cmd.alter(f"lig and index {i}", f"name={n!r}")
        cmd.alter("lig", f"resn={resn!r}; chain={meta.get('chain', '')!r}; resi={meta.get('resi', '1')!r}; "
                         f"segi={meta.get('segi', '')!r}; type='HETATM'")
        cmd.alter("lig and hydro", "name='H'")
        print(f"[ccd] {resn}: bond orders and hydrogens from the RCSB chemical component dictionary")
    except Exception as e:
        print(f"[ccd] kept the ligand as read from the file ({e})")


def auto_ligand(obj):
    """largest organic residue that is not polymer/solvent/ion"""
    cand = f"{obj} and organic and not solvent and not inorganic"
    seen = []
    cmd.iterate(cand, "seen.append((chain, resn, resi))", space={"seen": seen})
    groups = {}
    for k in seen:
        groups[k] = groups.get(k, 0) + 1
    if not groups:
        sys.exit("no ligand found automatically; pass --ligand-sel")
    (chain, resn, resi), n = max(groups.items(), key=lambda kv: kv[1])
    print(f"[auto ligand] {resn} {chain}{resi} ({n} atoms); other candidates: "
          f"{sorted(set(k[1] for k in groups))}")
    return f"{obj} and chain '{chain}' and resn {resn} and resi {resi}"


# ---------------------------------------------------------------- interactions
def ring_centroid_normal(xyz):
    xyz = np.asarray(xyz, float)
    c = xyz.mean(0)
    u, s, vt = np.linalg.svd(xyz - c)
    normal = vt[2]
    planarity = s[2] / math.sqrt(len(xyz))
    return c, normal, planarity


def ligand_rings(obj):
    """planar 5/6-rings of the ligand, found from PyMOL bond graph"""
    model = cmd.get_model(obj)
    nb = {i: set() for i in range(len(model.atom))}
    for b in model.bond:
        i, j = b.index
        nb[i].add(j)
        nb[j].add(i)
    rings = set()

    def dfs(start, cur, path):
        if len(path) > 6:
            return
        for n in nb[cur]:
            if n == start and len(path) in (5, 6):
                rings.add(tuple(sorted(path)))
            elif n not in path and n > start:
                dfs(start, n, path + [n])

    for i in nb:
        if model.atom[i].symbol != "H":
            dfs(i, i, [i])
    out = []
    for r in rings:
        if any(model.atom[i].symbol == "H" for i in r):
            continue
        xyz = [model.atom[i].coord for i in r]
        c, nrm, plan = ring_centroid_normal(xyz)
        if plan < 0.1:  # planar -> treat as aromatic/conjugated
            out.append((c, nrm, [model.atom[i].index for i in r]))
    return out


def protein_rings(sel):
    out = []
    seen = set()
    cmd.iterate(sel, "seen.add((chain, resi, resn))", space={"seen": seen})
    for chain, resi, resn in seen:
        for names in AROMATIC_RINGS.get(resn, []):
            s = f"{sel} and chain '{chain}' and resi {resi} and name " + "+".join(names)
            xyz = cmd.get_coords(s)
            if xyz is None or len(xyz) != len(names):
                continue
            c, nrm, _ = ring_centroid_normal(xyz)
            out.append(((chain, resi, resn), c, nrm))
    return out


def contact_color(t):
    t = t.lower()
    for key, pal in (("h-bond", "hbond"), ("pi-stack", "pi"), ("salt", "salt"), ("halogen", "halogen"),
                     ("cation", "cationpi"), ("metal", "metal"), ("hydrophobic", "hydrophobic"), ("water", "water")):
        if t.startswith(key):
            return PALETTE[pal]
    return PALETTE["hbond"]


def contact_kind(c):
    return c["type"].split(" (")[0]


def visible(c, a):
    return c["type"] != "hydrophobic" or getattr(a, "show_hydrophobic", False)


_BACKEND = {}


def find_contacts(a, lig="lig", pocket="pocket"):
    mode = a.interactions
    if mode in ("auto", "plip"):
        try:
            import plip  # noqa: F401
            import openbabel  # noqa: F401
            ok = True
        except Exception:
            ok = False
        if not ok and mode == "plip":
            sys.exit("--interactions plip needs: pip install plip openbabel-wheel")
        if ok:
            try:
                out = plip_contacts(a, lig, pocket)
                _BACKEND["used"] = "plip"
                return out
            except Exception as e:  # never lose the figure because of PLIP
                if mode == "plip":
                    raise
                print(f"[plip failed: {e}] falling back to built-in detection")
    _BACKEND["used"] = "builtin"
    return builtin_contacts(a, lig, pocket)


class _Nearest:
    """nearest atom of an object to a point -> (name, index, chain, resi, resn)"""
    def __init__(self, sel):
        m = cmd.get_model(sel)
        self.atoms = m.atom
        self.xyz = np.array([at.coord for at in m.atom], float) if m.atom else np.zeros((0, 3))

    def __call__(self, p):
        if not len(self.xyz):
            return None
        k = int(np.argmin(np.linalg.norm(self.xyz - np.asarray(p, float), axis=1)))
        at = self.atoms[k]
        return dict(name=at.name, index=at.index, chain=at.chain, resi=at.resi, resn=at.resn)


def plip_contacts(a, lig="lig", pocket="pocket"):
    import contextlib
    import io
    import tempfile
    from plip.structure.preparation import PDBComplex
    tmp = tempfile.mkdtemp(prefix="plip_")
    cmd.create("_plip_lig", lig)
    cmd.alter("_plip_lig", "type='HETATM'; resn='LIG'; chain='Z'; resi='999'; segi=''")
    sel = "prot or _plip_lig" + (" or (solv and resn HOH+WAT)" if has("solv") else "")
    cmd.set("pdb_conect_all", 1)
    path = os.path.join(tmp, "complex.pdb")
    cmd.save(path, sel)
    cmd.delete("_plip_lig")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
        mol = PDBComplex()
        mol.output_path = tmp
        mol.load_pdb(path)
        mol.analyze()
    keys = [k for k in mol.interaction_sets if k.startswith("LIG:Z:999")]
    if not keys:
        raise RuntimeError("PLIP found no ligand site")
    S = mol.interaction_sets[keys[0]]
    near_l, near_p = _Nearest(lig), _Nearest("prot")
    out = []

    def add(kind, res, c_lig, c_prot, dist, cw=None):
        c_lig, c_prot = [float(x) for x in c_lig], [float(x) for x in c_prot]
        la, pa = near_l(c_lig), near_p(c_prot)
        ring_like = kind.startswith(("pi-stack", "cation", "salt"))
        d = dict(type=kind, chain=str(res.reschain), resi=str(res.resnr), resn=str(res.restype),
                 res_atom=("group" if ring_like else (pa["name"] if pa else "?")),
                 lig_atom=("group" if ring_like else (la["name"] if la else "?")),
                 dist=round(float(dist), 2), c1=c_lig, c2=c_prot, lig_index=la["index"] if la else None)
        if cw is not None:
            d["cw"] = [float(x) for x in cw]
        out.append(d)

    for h in S.hbonds_ldon:
        add("H-bond", h, h.d.coords, h.a.coords, h.distance_ad)
    for h in S.hbonds_pdon:
        add("H-bond", h, h.a.coords, h.d.coords, h.distance_ad)
    for x in S.saltbridge_lneg:
        add("salt bridge", x, x.negative.center, x.positive.center, x.distance)
    for x in S.saltbridge_pneg:
        add("salt bridge", x, x.positive.center, x.negative.center, x.distance)
    for x in S.halogen_bonds:
        add("halogen bond", x, x.don.x.coords, x.acc.o.coords, x.distance)
    for x in S.pistacking:
        add("pi-stack (parallel)" if x.type == "P" else "pi-stack (T-shaped)", x,
            x.ligandring.center, x.proteinring.center, x.distance)
    for x in S.pication_laro:
        add("cation-pi", x, x.ring.center, x.charge.center, x.distance)
    for x in S.pication_paro:
        add("cation-pi", x, x.charge.center, x.ring.center, x.distance)
    for x in S.water_bridges:
        lig_atom, prot_atom = (x.a, x.d) if x.protisdon else (x.d, x.a)
        add("water bridge", x, lig_atom.coords, prot_atom.coords,
            x.distance_aw if x.protisdon else x.distance_dw, cw=x.water.coords)
    for x in S.metal_complexes:
        add("metal", x, x.target.atom.coords, x.metal.coords, x.distance)
    for x in S.hydrophobic_contacts:
        add("hydrophobic", x, x.ligatom.coords, x.bsatom.coords, x.distance)
    return out


def builtin_contacts(a, lig="lig", pocket="pocket"):
    contacts = []
    # H-bonds: PyMOL donor/acceptor typing + angle check (mode=1)
    pairs = cmd.find_pairs(f"{lig} and (donor or acceptor)", f"{pocket} and (donor or acceptor)",
                           mode=1, cutoff=a.hbond_cutoff)
    for (o1, i1), (o2, i2) in pairs:
        info = {}
        cmd.iterate(f"{o2} and index {i2}", "info.update(chain=chain, resi=resi, resn=resn, name=name)",
                    space={"info": info})
        cmd.iterate(f"{o1} and index {i1}", "info.update(lname=name)", space={"info": info})
        d = cmd.get_distance(f"{o1} and index {i1}", f"{o2} and index {i2}")
        contacts.append(dict(type="H-bond", chain=info["chain"], resi=info["resi"], resn=info["resn"],
                             res_atom=info["name"], lig_atom=info["lname"], dist=round(d, 2),
                             a1=f"{o1} and index {i1}", a2=f"{o2} and index {i2}", lig_index=i1))
    # waters that H-bond to both ligand and protein
    if lig == "lig" and a.show_waters and cmd.count_atoms("solv and resn HOH"):
        wl = cmd.find_pairs("solv and resn HOH and name O", "lig and (donor or acceptor)", mode=0, cutoff=3.3)
        wp = cmd.find_pairs("solv and resn HOH and name O", "prot and (donor or acceptor)", mode=0, cutoff=3.3)
        bridging = {w[0][1] for w in wl} & {w[0][1] for w in wp}
        if bridging:
            cmd.create("bridging_waters", "solv and index " + "+".join(map(str, bridging)))
    # pi stacking
    lr = ligand_rings(lig)
    for (chain, resi, resn), pc, pn in protein_rings(pocket):
        for lc, ln, ridx in lr:
            d = float(np.linalg.norm(lc - pc))
            ang = math.degrees(math.acos(min(1.0, abs(float(np.dot(ln, pn))))))
            if (d <= 5.5 and ang <= 30) or (d <= 6.0 and ang >= 60):
                contacts.append(dict(type="pi-stack (parallel)" if ang <= 30 else "pi-stack (T-shaped)",
                                     chain=chain, resi=resi, resn=resn, res_atom="ring", lig_atom="ring",
                                     dist=round(d, 2), c1=lc.tolist(), c2=pc.tolist(), ring_index=ridx))
    # keep only the closest ring contact per residue so the figure stays readable
    best = {}
    for c in contacts:
        if c["type"].startswith("pi"):
            k = (c["chain"], c["resi"])
            if k not in best or c["dist"] < best[k]["dist"]:
                best[k] = c
    return [c for c in contacts if not c["type"].startswith("pi")] + list(best.values())



# ---------------------------------------------------------------- new vs parent
def _rdkit_from_pymol(obj):
    """RDKit mol whose atom i is PyMOL atom index i+1 of obj (molblock export keeps the order)"""
    from rdkit import Chem
    mb = cmd.get_str("mol", obj)
    m = Chem.MolFromMolBlock(mb, removeHs=False, sanitize=True)
    if m is None:
        m = Chem.MolFromMolBlock(mb, removeHs=False, sanitize=False)
        m.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(m)
    return m


def compute_diff():
    """MCS between lig (new) and ref (parent). Returns dict with PyMOL indices of changed/removed atoms."""
    from rdkit import Chem
    from rdkit.Chem import rdFMCS
    new, par = _rdkit_from_pymol("lig"), _rdkit_from_pymol("ref")

    def heavy(m):
        rw = Chem.RWMol(m)
        for at in rw.GetAtoms():
            at.SetIntProp("orig", at.GetIdx())
        for at in sorted((x.GetIdx() for x in rw.GetAtoms() if x.GetAtomicNum() == 1), reverse=True):
            rw.RemoveAtom(at)
        h = rw.GetMol()
        h.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(h)
        return h

    hn, hp = heavy(new), heavy(par)
    res = rdFMCS.FindMCS([hn, hp], atomCompare=rdFMCS.AtomCompare.CompareElements,
                         bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True,
                         completeRingsOnly=True, timeout=20)
    q = Chem.MolFromSmarts(res.smartsString)
    mn, mp = hn.GetSubstructMatch(q), hp.GetSubstructMatch(q)
    orig_n = [a.GetIntProp("orig") for a in hn.GetAtoms()]
    orig_p = [a.GetIntProp("orig") for a in hp.GetAtoms()]
    matched_n = {orig_n[i] for i in mn}
    matched_p = {orig_p[i] for i in mp}
    changed = [i for i in orig_n if i not in matched_n]
    removed = [i for i in orig_p if i not in matched_p]
    # core movement between the two poses (same atoms in the common part)
    cn, cp = new.GetConformer(), par.GetConformer()
    d2 = [(np.array(cn.GetAtomPosition(orig_n[i])) - np.array(cp.GetAtomPosition(orig_p[j]))) ** 2
          for i, j in zip(mn, mp)]
    core_rmsd = float(np.sqrt(np.sum(d2) / len(d2))) if d2 else float("nan")
    def elems(m, idx):
        out = {}
        for i in idx:
            e = m.GetAtomWithIdx(i).GetSymbol()
            out[e] = out.get(e, 0) + 1
        return "".join(f"{e}{n if n > 1 else ''}" for e, n in sorted(out.items())) or "-"
    return dict(changed=[i + 1 for i in changed], removed=[i + 1 for i in removed],
                n_common=len(mn), core_rmsd=core_rmsd,
                added_str=elems(new, changed), removed_str=elems(par, removed))


def contact_key(c):
    kind = contact_kind(c)
    kind = "pi-stack" if kind.startswith("pi-stack") else kind
    atom_level = kind in ("H-bond", "halogen bond", "water bridge", "metal")
    return (kind, c["chain"], c["resi"], c["res_atom"] if atom_level else "group")


def compare_contacts(new_c, par_c):
    kn = {contact_key(c): c for c in new_c}
    kp = {contact_key(c): c for c in par_c}
    rows = []
    for k, c in kn.items():
        rows.append(("kept" if k in kp else "gained", c))
    for k, c in kp.items():
        if k not in kn:
            rows.append(("lost", c))
    return rows


def style_diff(a, diff, cmp_rows):
    hl = a.hl_color
    if diff["changed"]:
        sel = "lig and index " + "+".join(map(str, diff["changed"]))
        cmd.select("changed", f"({sel}) or (lig and hydro and neighbor ({sel}))")
        cmd.color(hl, "changed and elem C")
        cmd.create("glow", "changed and not hydro")
        cmd.show("spheres", "glow")
        cmd.set("sphere_scale", 0.62, "glow")
        cmd.set("sphere_transparency", 0.62, "glow")
        cmd.color(hl, "glow")
    # parent: thin grey; atoms that the new compound no longer has stay visible in parent colour
    cmd.hide("everything", "ref")
    cmd.show("sticks", "ref and not hydro")
    cmd.set("stick_radius", 0.13, "ref")
    cmd.set("stick_transparency", 0.3, "ref")
    util_cbc("ref", PALETTE["parent_c"])
    if diff["removed"]:
        rsel = "ref and index " + "+".join(map(str, diff["removed"]))
        cmd.color(a.ref_color, f"({rsel}) and elem C")
        cmd.create("ref_removed", f"({rsel}) or (ref and not hydro and neighbor ({rsel}))")
        cmd.hide("everything", "ref_removed")
        cmd.show("sticks", "ref_removed")
        cmd.set("stick_radius", 0.15, "ref_removed")
    # interactions only the parent made -> grey dashes
    for k, (status, c) in enumerate(cmp_rows):
        if status != "lost":
            continue
        name = f"lost_{k}"
        if "a1" in c:
            cmd.distance(name, c["a1"], c["a2"])
        else:
            cmd.pseudoatom(f"lp_a{k}", pos=c["c1"])
            cmd.pseudoatom(f"lp_b{k}", pos=c["c2"])
            cmd.hide("everything", f"lp_a{k} or lp_b{k}")
            cmd.distance(name, f"lp_a{k}", f"lp_b{k}")
        cmd.color(PALETTE["lost"], name)
        cmd.set("dash_transparency", 0.3, name)
        cmd.hide("labels", name)


# ---------------------------------------------------------------- selectivity
def setup_offtarget(a):
    """superpose the off-target on the pocket and map pocket residues target -> off-target"""
    cmd.load(a.offtarget, "off_raw")
    cmd.remove("off_raw and alt B+C+D")
    cmd.alter("off_raw", "alt=''")
    cmd.create("off", "off_raw and polymer.protein")
    cmd.delete("off_raw")
    # 1) global superposition: sequence-based align, fall back to structure-based super
    r = cmd.align("off", "prot")
    if r[1] < 30 or r[0] > 3.0:
        r2 = cmd.super("off", "prot")
        if r2[1] >= r[1] * 0.5 and r2[0] < r[0]:
            r = r2

    def ca_map(cutoff, site="pocket"):
        """target CA (chain, resi) -> nearest off-target CA within cutoff, after superposition"""
        t_ca = cmd.get_model(f"{site} and name CA").atom
        o_m = cmd.get_model("off and name CA").atom
        if not o_m:
            return {}
        oxyz = np.array([x.coord for x in o_m])
        out = {}
        for at in t_ca:
            d = np.linalg.norm(oxyz - np.array(at.coord), axis=1)
            k = int(np.argmin(d))
            if d[k] <= cutoff:
                out[(at.chain, at.resi)] = dict(chain=o_m[k].chain, resi=o_m[k].resi, resn=o_m[k].resn,
                                                 index=o_m[k].index, t_index=at.index, d=float(d[k]))
        return out

    # 2) refine on the binding site: pair-fit CA atoms that sit on top of each other near the ligand
    cmd.select("_site", "prot and byres (prot within 10 of lig)")
    rms, n_aln = r[0], r[1]
    for cutoff in (3.0, 2.0):
        m = ca_map(cutoff, "_site")
        if len(m) >= 6:
            args = []
            for v in m.values():
                args += [f"off and index {v['index']}", f"prot and index {v['t_index']}"]
            rms = cmd.pair_fit(*args)
            n_aln = len(m)
    info = ca_map(2.0)
    rows = []
    seen = []
    cmd.iterate("pocket and name CA", "seen.append((chain, resi, resn))", space={"seen": seen})
    for chain, resi, resn in seen:
        ro = info.get((chain, resi))
        one_t = THREE2ONE.get(resn, "X")
        one_o = THREE2ONE.get(ro["resn"], "X") if ro else "-"
        d = cmd.get_distance  # noqa
        dist = min_dist(f"pocket and chain '{chain}' and resi {resi} and not hydro", "lig and not hydro")
        rows.append(dict(chain=chain, resi=resi, resn=resn, one_t=one_t,
                         off_chain=ro["chain"] if ro else "", off_resi=ro["resi"] if ro else "",
                         off_resn=ro["resn"] if ro else "gap", one_o=one_o,
                         same=(one_t == one_o), min_dist_lig=round(dist, 2), clash=""))
    # off-target heavy atoms that would bump into the ligand
    clash_res = {}
    for (o1, i1), (o2, i2) in cmd.find_pairs("off and not hydro", "lig and not hydro", mode=0, cutoff=2.2):
        d = {}
        cmd.iterate(f"{o1} and index {i1}", "d.update(chain=chain, resi=resi, resn=resn)", space={"d": d})
        dd = cmd.get_distance(f"{o1} and index {i1}", f"{o2} and index {i2}")
        k = (d["chain"], d["resi"])
        clash_res[k] = min(clash_res.get(k, 9), dd)
    for row in rows:
        k = (row["off_chain"], row["off_resi"])
        if k in clash_res:
            row["clash"] = f"{clash_res[k]:.2f}"
    extra = [k for k in clash_res if k not in {(r["off_chain"], r["off_resi"]) for r in rows}]
    return dict(rows=rows, rms=rms, n_aln=n_aln, extra_clash=extra, clash_res=clash_res)


def min_dist(s1, s2):
    x1, x2 = cmd.get_coords(s1), cmd.get_coords(s2)
    if x1 is None or x2 is None:
        return float("nan")
    return float(np.min(np.linalg.norm(x1[:, None, :] - x2[None, :, :], axis=2)))


def style_offtarget(a, sel_info):
    if not a.no_cartoon and a.offtarget_cartoon:
        cmd.show("cartoon", "off")
        cmd.set("cartoon_color", PALETTE["off_cartoon"], "off")
        cmd.set("cartoon_transparency", 0.7, "off")
    diff_rows = [r for r in sel_info["rows"] if not r["same"] and r["off_resi"]]
    for r in diff_rows:
        base = f"off and chain '{r['off_chain']}' and resi {r['off_resi']}"
        cmd.show("sticks", f"{base} and not name N+C+O and not hydro")
        util_cbc(base, PALETTE["off_c"])
        # make sure the matching target residue is drawn too
        cmd.show("sticks", f"pocket and chain '{r['chain']}' and resi {r['resi']} and not name N+C+O and not hydro")
    # identical pocket residues step back so the differences carry the picture
    keep = [f"(chain '{r['chain']}' and resi {r['resi']})" for r in sel_info["rows"] if not r["same"] or r["clash"]]
    keep += [f"(chain '{c['chain']}' and resi {c['resi']})" for c in getattr(a, "_contacts", []) if visible(c, a)]
    fade = "pocket" + (" and not (" + " or ".join(keep) + ")" if keep else "")
    cmd.set("stick_transparency", 0.55, fade)
    cmd.color(STYLE["fade_c"], f"({fade}) and elem C")
    for (ch, ri) in sel_info["clash_res"]:
        base = f"off and chain '{ch}' and resi {ri}"
        cmd.show("sticks", f"{base} and not name N+C+O and not hydro")
        util_cbc(base, PALETTE["clash"])


def selectivity_anchors(sel_info, contacts):
    """labels: differing residues (purple, 'T790/M' style), clashes in red"""
    out = []
    multi = len({r["chain"] for r in sel_info["rows"]}) > 1
    for r in sel_info["rows"]:
        if r["same"] and not r["clash"]:
            continue
        if r["off_resi"] == "":
            txt = f"{r['one_t']}{r['resi']}/gap"
        elif r["off_resi"] == r["resi"]:
            txt = f"{r['one_t']}{r['resi']}{r['one_o']}"
        else:
            txt = f"{r['one_t']}{r['resi']}/{r['one_o']}{r['off_resi']}"
        if multi:
            txt += f" ({r['chain']})"
        color = PALETTE["clash"] if r["clash"] else PALETTE["off_c"]
        if r["clash"]:
            txt += " clash"
        base = f"pocket and chain '{r['chain']}' and resi {r['resi']}"
        sel = f"{base} and name {tip_atom(base)}"
        out.append((txt, np.asarray(cmd.get_coords(sel)[0], float), sel, color))
    return out


# ---------------------------------------------------------------- captions / legend
def _font(fs, bold=True):
    from PIL import ImageFont
    try:
        import matplotlib.font_manager as fm
        return ImageFont.truetype(fm.findfont(fm.FontProperties(family="DejaVu Sans",
                                                                weight="bold" if bold else "normal")), fs)
    except Exception:
        try:
            return ImageFont.load_default(size=fs)
        except Exception:
            return ImageFont.load_default()


def hex_rgb(h):
    h = h.replace("0x", "").replace("#", "")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def draw_text_blocks(png, caption, legend, label_size):
    """caption lines top-left (bold), legend lines bottom-left as (text, colour) with a swatch"""
    from PIL import Image, ImageDraw
    if not caption and not legend:
        return
    img = Image.open(png).convert("RGBA")
    W, H = img.size
    d = ImageDraw.Draw(img)
    fs = max(11, int(label_size * 1.15 * W / 640))
    pad = int(fs * 0.8)
    f_b, f_n = _font(fs, True), _font(int(fs * 0.82), False)
    y = pad
    for line in caption:
        d.text((pad, y), line, font=f_b, fill=hex_rgb(STYLE["text"]) + (255,), stroke_width=max(2, fs // 8),
               stroke_fill=hex_rgb(STYLE["halo"]) + (255,))
        y += int(fs * 1.35)
    if legend:
        lh = int(fs * 1.15)
        y = H - pad - lh * len(legend)
        for text, col in legend:
            sw = int(fs * 0.6)
            if col:
                d.rounded_rectangle((pad, y + lh * 0.2, pad + sw * 2, y + lh * 0.2 + sw), radius=sw // 3,
                                    fill=hex_rgb(col) + (255,))
            d.text((pad + sw * 2 + pad // 2, y), text, font=f_n, fill=hex_rgb(STYLE["legend_text"]) + (255,),
                   stroke_width=max(2, fs // 9), stroke_fill=hex_rgb(STYLE["halo"]) + (255,))
            y += lh
    img.save(png, dpi=img.info.get("dpi", (300, 300)))


# ---------------------------------------------------------------- drawing
def style(a, contacts):
    cmd.hide("everything")
    cmd.bg_color(STYLE["bg"])
    s = cmd.set
    s("ray_opaque_background", 0 if a.transparent else 1)
    s("antialias", 2)
    s("ray_trace_mode", 1 if (a.outline or STYLE["outline"]) else 0)  # outline helps in print
    s("ray_trace_gain", STYLE["outline_gain"])
    s("ray_shadows", 0)
    s("ambient", STYLE["ambient"])
    s("direct", STYLE["direct"])
    s("reflect", STYLE["reflect"])
    s("specular", STYLE["specular"])
    s("depth_cue", 1 if STYLE["fog"] else 0)
    s("fog_start", STYLE["fog_start"])
    s("orthoscopic", 1)
    s("two_sided_lighting", 1)
    s("cartoon_transparency", STYLE["cartoon_transparency"])
    s("cartoon_fancy_helices", 1)
    s("stick_radius", STYLE["res_radius"])
    s("valence", 0)
    s("dash_gap", STYLE["dash_gap"])
    s("dash_length", STYLE["dash_length"])
    s("dash_radius", STYLE["dash_radius"])
    s("dash_round_ends", 1)
    s("label_font_id", 7)             # sans bold
    s("label_color", PALETTE["label"])
    s("label_outline_color", "white")
    s("label_shadow_mode", 2)
    s("float_labels", 1)
    s("surface_quality", 1)

    # protein
    if not a.no_cartoon:
        cmd.show("cartoon", "prot")
        cmd.color(PALETTE["cartoon"], "prot")
        cmd.set("cartoon_color", PALETTE["cartoon"], "prot")
        if a.color_by_chain:
            for ch, col in chain_colors().items():
                cmd.set("cartoon_color", col[0], f"prot and chain '{ch}'")
    if a.surface:
        # with a surface, only the residues that make contacts get sticks
        keys = {(c["chain"], c["resi"]) for c in contacts if visible(c, a)}
        if keys:
            cmd.select("contact_res", " or ".join(f"(pocket and chain '{ch}' and resi {r})" for ch, r in keys))
            cmd.show("sticks", "contact_res and not name N+C+O and not hydro")
    else:
        cmd.show("sticks", "pocket and not name N+C+O and not hydro")
    cmd.show("sticks", "pocket and resn PRO and name N")
    util_cbc("pocket", PALETTE["res_c"])
    if STYLE["res_hetero"]:
        cmd.color(STYLE["res_hetero"], "pocket and not elem C")
    if a.color_by_chain:
        for ch, col in chain_colors().items():
            cmd.color(col[1], f"pocket and chain '{ch}' and elem C")
    if a.surface:
        cmd.create("pocket_surf", "prot and byres (prot within 8 of lig)")
        cmd.show("surface", "pocket_surf")
        cmd.color(PALETTE["surface"], "pocket_surf")
        cmd.set("transparency", STYLE["surface_transparency"], "pocket_surf")

    # ligand(s)
    lig_h = "lig and hydro and not (neighbor (elem N+O+S))"
    cmd.show("sticks", "lig and not (%s)" % lig_h)
    cmd.set("stick_radius", STYLE["lig_radius"], "lig")
    util_cbc("lig", a.lig_color)
    if has("ref"):
        cmd.show("sticks", "ref and not hydro")
        cmd.set("stick_radius", STYLE["ref_radius"], "ref")
        util_cbc("ref", a.ref_color)
        cmd.set("stick_transparency", 0.25, "ref")

    if has("bridging_waters"):
        cmd.show("spheres", "bridging_waters")
        cmd.set("sphere_scale", 0.25, "bridging_waters")
        cmd.color("red", "bridging_waters")
        cmd.distance("water_hb", "bridging_waters", "lig or pocket", cutoff=3.3, mode=2)
        cmd.color(PALETTE["hbond"], "water_hb")
        cmd.hide("labels", "water_hb")

    # interactions
    for k, c in enumerate(contacts):
        if not visible(c, a):
            continue
        col = contact_color(c["type"])
        name = f"ix_{k}"
        if "a1" in c:
            cmd.distance(name, c["a1"], c["a2"])
        elif "cw" in c:   # water bridge: ligand - water - protein
            cmd.pseudoatom(f"w_{k}", pos=c["cw"], elem="O")
            cmd.pseudoatom(f"pa_{k}", pos=c["c1"])
            cmd.pseudoatom(f"pb_{k}", pos=c["c2"])
            cmd.hide("everything", f"pa_{k} or pb_{k}")
            cmd.show("spheres", f"w_{k}")
            cmd.set("sphere_scale", 0.22, f"w_{k}")
            cmd.color("0xE8212F", f"w_{k}")
            cmd.distance(name, f"pa_{k}", f"w_{k}")
            cmd.distance(name + "b", f"w_{k}", f"pb_{k}")
            cmd.color(col, name + "b")
            cmd.hide("labels", name + "b")
        else:
            cmd.pseudoatom(f"pa_{k}", pos=c["c1"])
            cmd.pseudoatom(f"pb_{k}", pos=c["c2"])
            cmd.hide("everything", f"pa_{k} or pb_{k}")
            cmd.distance(name, f"pa_{k}", f"pb_{k}")
        cmd.color(col, name)
        cmd.hide("labels", name)
        cmd.show("dashes", name)
        if c["type"] == "hydrophobic":
            cmd.set("dash_radius", STYLE["dash_radius"] * 0.6, name)

    # backbone atoms that take part in an H-bond must be visible
    for c in contacts:
        if c["type"] in ("H-bond", "water bridge", "metal") and c["res_atom"] in ("N", "O", "OXT", "H"):
            cmd.show("sticks", f"pocket and chain '{c['chain']}' and resi {c['resi']} and name N+CA+C+O")
            cmd.show("sticks", f"pocket and chain '{c['chain']}' and resi {c['resi']} and name H and neighbor name N")


def label_anchors(a, contacts):
    """(text, xyz) for residues to label; drawn later on the png so they never hide behind sticks"""
    if a.labels == "none":
        return []
    if a.labels == "contacts":
        keys = {(c["chain"], c["resi"]) for c in contacts if visible(c, a)}
    else:
        keys = set()
        cmd.iterate("pocket and name CA", "keys.add((chain, resi))", space={"keys": keys})
    multi_chain = len({k[0] for k in keys}) > 1 and not a.color_by_chain   # colours say the chain
    ccol = chain_colors() if a.color_by_chain else {}
    out = []
    for chain, resi in sorted(keys, key=lambda k: (k[0], int("".join(ch for ch in k[1] if ch.isdigit()) or 0))):
        base = f"pocket and chain '{chain}' and resi {resi}"
        names = []
        cmd.iterate(f"{base} and name CA", "names.append(resn)", space={"names": names})
        if not names:
            continue
        one = THREE2ONE.get(names[0], names[0])
        txt = f"{one}{resi}" + (f" ({chain})" if multi_chain and chain else "")
        sel = f"{base} and name {tip_atom(base)}"
        col = ccol[chain][1] if chain in ccol else PALETTE["label"]
        out.append((txt, np.asarray(cmd.get_coords(sel)[0], float), sel, col))
    return out


def bond_samples(sel, n=5):
    """points along every bond (and atoms) so labels stay off the drawn sticks"""
    m = cmd.get_model(sel)
    xyz = np.array([at.coord for at in m.atom], float)
    if not len(xyz):
        return xyz
    pts = [xyz]
    for b in m.bond:
        i, j = b.index
        t = np.linspace(0, 1, n + 2)[1:-1, None]
        pts.append(xyz[i] + t * (xyz[j] - xyz[i]))
    return np.vstack(pts)


def project(points, view, width, height):
    """model xyz -> pixel xy for the current PyMOL view (orthoscopic or perspective)"""
    v = np.asarray(view, float)
    rot = v[:9].reshape(3, 3)
    cam = (np.atleast_2d(points) - v[12:15]) @ rot + v[9:12]
    fov = math.radians(cmd.get_setting_float("field_of_view"))
    aspect = width / height
    if cmd.get_setting_int("orthoscopic"):
        half_h = abs(v[11]) * math.tan(fov / 2)
        sx, sy = cam[:, 0] / (half_h * aspect), cam[:, 1] / half_h
    else:
        z = -cam[:, 2]
        half_h = z * math.tan(fov / 2)
        sx, sy = cam[:, 0] / (half_h * aspect), cam[:, 1] / half_h
    return np.c_[(sx + 1) / 2 * width, (1 - sy) / 2 * height]


def draw_labels(png, anchors, view, label_size, avoid_xyz, reserve_top=0, reserve_bottom=0, offsets=None,
                prefer=None):
    """place residue labels; returns per-label (dx, dy) offsets (relative to W) so later frames can reuse them"""
    from PIL import Image, ImageDraw, ImageFont
    img = Image.open(png).convert("RGBA")
    W, H = img.size
    fs = max(10, int(label_size * W / 640))
    font = None
    try:
        import matplotlib.font_manager as fm
        font = ImageFont.truetype(fm.findfont(fm.FontProperties(family="DejaVu Sans", weight="bold")), fs)
    except Exception:
        try:
            font = ImageFont.load_default(size=fs)
        except Exception:
            font = ImageFont.load_default()
    draw = ImageDraw.Draw(img)
    pts = project(np.array([x for _, x, _, _ in anchors]), view, W, H) if anchors else []
    avoid = project(avoid_xyz, view, W, H) if len(avoid_xyz) else np.zeros((0, 2))
    placed = []
    r = fs * 1.2
    halo = max(2, fs // 8)
    chosen = []
    for li, ((txt, _, _, col), (ax, ay)) in enumerate(zip(anchors, pts)):
        l, t, rr, b = draw.textbbox((0, 0), txt, font=font)
        tw, th = rr - l, b - t
        best, best_cost = None, 1e18
        if offsets is not None:
            dx, dy = offsets[li][0] * W, offsets[li][1] * W
            cx, cy = ax + dx, ay + dy
            best = (cx, cy, (cx - tw / 2, cy - th / 2, cx + tw / 2, cy + th / 2))
        for k in (range(16) if offsets is None else ()):
            ang = 2 * math.pi * k / 16
            for rad in (r, 1.8 * r, 2.6 * r, 3.6 * r):
                cx, cy = ax + rad * math.cos(ang), ay + rad * math.sin(ang)
                box = (cx - tw / 2 - 4, cy - th / 2 - 4, cx + tw / 2 + 4, cy + th / 2 + 4)
                if box[0] < 0 or box[1] < reserve_top or box[2] > W or box[3] > H - reserve_bottom:
                    continue
                inside = ((avoid[:, 0] > box[0]) & (avoid[:, 0] < box[2]) &
                          (avoid[:, 1] > box[1]) & (avoid[:, 1] < box[3])).sum()
                over = sum(max(0, min(box[2], q[2]) - max(box[0], q[0])) *
                           max(0, min(box[3], q[3]) - max(box[1], q[1])) for q in placed)
                cost = inside * 400 + over * 2 + rad
                if prefer is not None:      # movie frames: stay close to where the label was last frame
                    px, py = ax + prefer[li][0] * W, ay + prefer[li][1] * W
                    cost += 1.5 * math.hypot(cx - px, cy - py)
                if cost < best_cost:
                    best, best_cost = (cx, cy, box), cost
        if best is None:
            best = (ax, ay, (ax - tw / 2, ay - th / 2, ax + tw / 2, ay + th / 2))
        cx, cy, box = best
        placed.append(box)
        chosen.append(((cx - ax) / W, (cy - ay) / W))
        draw.line([(ax, ay), (cx, cy)], fill=hex_rgb(STYLE["leader"]) + (200,), width=max(1, fs // 14))
        draw.text((cx - tw / 2 - l, cy - th / 2 - t), txt, font=font, fill=hex_rgb(col) + (255,),
                  stroke_width=halo, stroke_fill=hex_rgb(STYLE["halo"]) + (255,))
    img.save(png, dpi=img.info.get("dpi", (300, 300)))
    return chosen


def tip_atom(base):
    for n in ("NZ", "CZ", "NH2", "OH", "NE2", "OD1", "OE1", "SD", "OG", "OG1", "SG", "CD1", "CG2", "CG", "CB", "CA"):
        if cmd.count_atoms(f"{base} and name {n}"):
            return n
    return "CA"


def util_cbc(sel, carbon):
    cmd.color(carbon, f"({sel}) and elem C")
    cmd.color("0x3050F8", f"({sel}) and elem N")
    cmd.color("0xE8212F", f"({sel}) and elem O")
    cmd.color("0xE6C229", f"({sel}) and elem S")
    cmd.color("0x2BB673", f"({sel}) and elem F+Cl")
    cmd.color("0xA52A2A", f"({sel}) and elem Br")
    cmd.color("0x940094", f"({sel}) and elem I")
    cmd.color("0xFF8000", f"({sel}) and elem P")
    cmd.color("white", f"({sel}) and elem H")


FRONT_CLIP = 3.0   # Å kept in front of the nearest ligand atom


def clip_front(margin=FRONT_CLIP, sel="lig"):
    """move the near clipping plane to `margin` Å in front of the closest atom of sel"""
    v = list(cmd.get_view())
    rot = np.asarray(v[:9]).reshape(3, 3)
    cam = (cmd.get_coords(sel) - np.asarray(v[12:15])) @ rot + np.asarray(v[9:12])
    nearest = -cam[:, 2].max()
    v[15] = max(0.1, nearest - margin)
    cmd.set_view(v)


def smart_orient(lig_sel, contacts_sel=None, verbose=True):
    """Starting from orient(), try camera turns (y: full circle, x: ±60°) and keep the one where the
    ligand is least hidden behind protein, is seen broadside, and the contact residues stay visible."""
    base = list(cmd.get_view())
    lig = cmd.get_coords(f"({lig_sel}) and not hydro")
    if lig is None or len(lig) < 3:
        return
    # what can sit in front of the ligand: pocket side chains (opaque sticks) and the cartoon (transparent)
    sticks = cmd.get_coords(f"prot and not hydro and not name N+C+O and (byres (prot within 5 of ({lig_sel})))")
    trace = cmd.get_coords(f"prot and name CA and (prot within 14 of ({lig_sel}))")
    partners = cmd.get_coords(contacts_sel) if contacts_sel and cmd.count_atoms(contacts_sel) else None
    origin = np.asarray(base[12:15])
    first = lig_sel.split(" or ")[0].strip("() ")
    try:
        normals = np.array([n for _, n, _ in ligand_rings(first)])
    except Exception:
        normals = np.zeros((0, 3))
    best, best_score, results = None, None, []
    for ax_x in (-60, -30, 0, 30, 60):
        for ax_y in range(0, 360, 30):
            cmd.set_view(base)
            if ax_y:
                cmd.turn("y", ax_y)
            if ax_x:
                cmd.turn("x", ax_x)
            v = cmd.get_view()
            rot = np.asarray(v[:9]).reshape(3, 3)
            L = (lig - origin) @ rot

            zcut = L[:, 2].max() + FRONT_CLIP     # everything nearer than this is clipped away

            def hidden(points, occ, radius, weight):
                if occ is None or not len(occ):
                    return np.zeros(len(points))
                O = (occ - origin) @ rot
                O = O[O[:, 2] <= zcut]
                if not len(O):
                    return np.zeros(len(points))
                dxy = np.linalg.norm(points[:, None, :2] - O[None, :, :2], axis=2)
                in_front = O[None, :, 2] > points[:, None, 2] + 0.5
                return np.minimum(1.0, weight * ((dxy < radius) & in_front).sum(axis=1))

            occ = np.maximum(hidden(L, sticks, 1.0, 1.0), hidden(L, trace, 2.2, 0.35))
            score = occ.mean() * 10
            cov = np.cov(L[:, :2].T)
            spread = math.sqrt(max(np.linalg.det(cov), 1e-6))
            full = math.sqrt(max(np.linalg.det(np.cov(lig.T)), 1e-6)) ** (2 / 3)
            score -= 2.0 * spread / full
            if len(normals):
                nz = np.abs((normals @ rot)[:, 2])           # 1 = ring faces the camera, 0 = edge-on
                score += 6.0 * float(np.mean(1 - nz))
            if partners is not None:
                P = (partners - origin) @ rot
                ligs_front = hidden(P, lig, 1.2, 1.0)        # contact partner hidden behind the ligand
                score += 2.0 * ligs_front.mean()
            score += 0.004 * (abs(ax_x) + min(ax_y, 360 - ax_y))   # mild preference for the plain orient
            results.append((score, ax_x, ax_y, occ.mean()))
            if best_score is None or score < best_score:
                best, best_score = v, score
    cmd.set_view(best)
    if verbose:
        s0 = [r for r in results if r[1] == 0 and r[2] == 0][0]
        sb = min(results)
        print(f"[view] picked turn x:{sb[1]} y:{sb[2]} — ligand hidden {sb[3]:.0%} (plain orient: {s0[3]:.0%})")


def set_camera(a):
    if a.view:
        txt = open(a.view).read() if os.path.exists(a.view) else a.view
        vals = [float(x) for x in txt.replace(",", " ").replace("(", " ").replace(")", " ").split()]
        if len(vals) != 18:
            sys.exit("--view needs 18 numbers")
        cmd.set_view(vals)
        return
    cmd.orient("lig")
    if a.turn:
        for part in a.turn.split(","):
            ax, deg = part.split(":")
            cmd.turn(ax.strip(), float(deg))
    elif not a.no_smart_view:
        smart_orient("lig" + (" or ref" if has("ref") else ""), contacts_sel=getattr(a, "_contact_sel", None))
    cmd.zoom("lig", a.zoom_buffer, complete=1)
    if not a.no_clip:
        # slab around ligand + pocket so cartoon in front does not hide the ligand
        cmd.clip("atoms", 4.0, "lig or pocket" + (" or ref" if has("ref") else "")
                 + (" or (off within 6 of lig)" if has("off") else ""))
        # cut-away: drop what is in front of the ligand (closer for a surface, which would cover it)
        clip_front(1.0 if a.surface else FRONT_CLIP, "lig" + (" or ref" if has("ref") else ""))



# ---------------------------------------------------------------- movie
_WORKER = r"""
import json, sys
from pymol import cmd
job = json.load(open(sys.argv[1]))
cmd.load(job["pse"])
for i, v in job["frames"]:
    cmd.set_view(v)
    cmd.png(job["pattern"] % i, width=job["w"], height=job["h"], ray=job["ray"])
"""


def make_movie(a, anchors, legend, avoid_xyz, stem):
    """rock (default) or spin around the screen y axis; labels keep the offsets picked on frame 0"""
    import json
    import shutil
    import subprocess
    import tempfile
    W, H = (int(x) for x in a.movie_size.lower().split("x"))
    n = a.movie_frames or (48 if a.movie == "rock" else 72)
    base = list(cmd.get_view())
    views = []
    for i in range(n):
        ang = a.movie_angle * math.sin(2 * math.pi * i / n) if a.movie == "rock" else 360.0 * i / n
        cmd.set_view(base)
        if ang:
            cmd.turn("y", ang)
        if not a.no_clip:
            if a.movie == "spin":
                cmd.clip("atoms", 4.0, "lig or pocket")
            clip_front(1.0 if a.surface else FRONT_CLIP, "lig" + (" or ref" if has("ref") else ""))
        views.append(list(cmd.get_view()))
    cmd.set_view(base)
    tmp = tempfile.mkdtemp(prefix="movie_")
    pse = os.path.join(tmp, "scene.pse")
    cmd.save(pse)
    pattern = os.path.join(tmp, "f%04d.png")
    jobs = max(1, min(a.jobs, n))
    procs = []
    for j in range(jobs):
        job = dict(pse=pse, pattern=pattern, w=W, h=H, ray=0 if a.no_ray else 1,
                   frames=[(i, views[i]) for i in range(j, n, jobs)])
        jf = os.path.join(tmp, f"job{j}.json")
        json.dump(job, open(jf, "w"))
        procs.append(subprocess.Popen([sys.executable, "-c", _WORKER, jf],
                                      stdout=subprocess.DEVNULL, stderr=subprocess.PIPE))
    for p in procs:
        _, err = p.communicate()
        if p.returncode:
            sys.exit("movie frame rendering failed:\n" + err.decode()[-1500:])
    # overlays: labels follow their anchors with the offsets chosen on the first frame
    fs_cap = max(11, int(a.label_size * 1.15 * W / 640))
    top_res = int(fs_cap * 0.8) + int(fs_cap * 1.35) * len(a.caption) if a.caption else 0
    bot_res = int(fs_cap * 0.8) + int(fs_cap * 1.15) * len(legend) if legend else 0
    offsets = None
    for i in range(n):
        f = pattern % i
        offsets = draw_labels(f, anchors, views[i], a.label_size, avoid_xyz, top_res, bot_res, prefer=offsets)
        draw_text_blocks(f, a.caption, legend, a.label_size)
    out = []
    fmts = [x.strip() for x in a.movie_format.split(",")]
    ff = shutil.which("ffmpeg")
    if "mp4" in fmts:
        if ff:
            mp4 = stem + ".mp4"
            subprocess.run([ff, "-y", "-loglevel", "error", "-framerate", str(a.movie_fps), "-i", pattern,
                            "-c:v", "libx264", "-preset", "veryfast", "-crf", "20", "-pix_fmt", "yuv420p",
                            "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-movflags", "+faststart", mp4], check=True)
            out.append(mp4)
        else:
            print("[movie] ffmpeg not found: skipping mp4")
    if "gif" in fmts:
        gif = stem + ".gif"
        if ff:
            pal = os.path.join(tmp, "pal.png")
            subprocess.run([ff, "-y", "-loglevel", "error", "-framerate", str(a.movie_fps), "-i", pattern,
                            "-vf", f"scale={a.gif_width}:-1:flags=lanczos,palettegen=stats_mode=diff", pal], check=True)
            subprocess.run([ff, "-y", "-loglevel", "error", "-framerate", str(a.movie_fps), "-i", pattern,
                            "-i", pal, "-lavfi",
                            f"[0:v]scale={a.gif_width}:-1:flags=lanczos[x];[x][1:v]paletteuse=dither=sierra2_4a",
                            "-loop", "0", gif], check=True)
        else:
            from PIL import Image
            frames = [Image.open(pattern % i).convert("RGB") for i in range(n)]
            frames[0].save(gif, save_all=True, append_images=frames[1:], duration=int(1000 / a.movie_fps), loop=0)
        out.append(gif)
    shutil.rmtree(tmp, ignore_errors=True)
    print(f"[movie] {a.movie}, {n} frames {W}x{H} @ {a.movie_fps} fps -> {', '.join(out)}")
    return out


# ---------------------------------------------------------------- html
def pose_payload(a, contacts, diff, cmp_rows, anchors, view, name=None, value=None):
    """everything the interactive page needs for one pose, taken from the live PyMOL scene"""
    def xyz(sel):
        return [round(float(x), 3) for x in cmd.get_coords(sel)[0]]

    cs = []
    for c in contacts:
        if "a1" in c:
            p1, p2 = xyz(c["a1"]), xyz(c["a2"])
        else:
            p1, p2 = [round(x, 3) for x in c["c1"]], [round(x, 3) for x in c["c2"]]
        d = dict(type=c["type"], kind=contact_kind(c).replace("pi-stack", "π-stack"),
                 color="#" + contact_color(c["type"])[2:], p1=p1, p2=p2,
                 res=f"{THREE2ONE.get(c['resn'], c['resn'])}{c['resi']}" + (f" {c['chain']}" if c["chain"] else ""),
                 atoms=f"{c['lig_atom']}–{c['res_atom']}", dist=c["dist"])
        if "cw" in c:
            d["pw"] = [round(x, 3) for x in c["cw"]]
        cs.append(d)
    if cmp_rows:
        for st, c in cmp_rows:
            if st == "lost":
                p1 = xyz(c["a1"]) if "a1" in c and cmd.count_atoms(c["a1"]) else [round(x, 3) for x in c.get("c1", [0, 0, 0])]
                p2 = xyz(c["a2"]) if "a2" in c and cmd.count_atoms(c["a2"]) else [round(x, 3) for x in c.get("c2", [0, 0, 0])]
                cs.append(dict(type="lost: " + c["type"], kind="lost vs parent", color="#9E9E9E", p1=p1, p2=p2,
                               res=f"{THREE2ONE.get(c['resn'], c['resn'])}{c['resi']}", atoms="(parent)", dist=c["dist"]))
    pocket = []
    cmd.iterate("pocket and name CA", "pocket.append(dict(chain=chain, resi=resi))", space={"pocket": pocket})
    backbone = []
    for c in contacts:
        if c["type"] in ("H-bond", "water bridge", "metal") and c["res_atom"] in ("N", "O", "OXT"):
            backbone.append(dict(chain=c["chain"], resi=c["resi"]))
    labels = [dict(text=t, pos=[round(float(x), 3) for x in p], color="#" + col.replace("0x", "")[-6:])
              for t, p, _, col in anchors]
    changed = []
    if diff and diff["changed"]:
        changed = [[round(float(x), 3) for x in r] for r in
                   cmd.get_coords("lig and not hydro and index " + "+".join(map(str, diff["changed"]))) or []]
    note = None
    if diff:
        g = sorted({f"{THREE2ONE.get(c['resn'], c['resn'])}{c['resi']}" for st, c in cmp_rows if st == "gained"})
        l = sorted({f"{THREE2ONE.get(c['resn'], c['resn'])}{c['resi']}" for st, c in cmp_rows if st == "lost"})
        bits = []
        if diff["changed"]:
            bits.append(f"+{diff['added_str']}")
        if diff["removed"]:
            bits.append(f"−{diff['removed_str']}")
        note = "vs parent: " + (" ".join(bits) or "same compound")
        if diff.get("near"):
            note += f"; new atoms near {', '.join(diff['near'])}"
        if g:
            note += f"; gained {', '.join(g)}"
        if l:
            note += f"; lost {', '.join(l)}"
    return dict(name=name or "pose", value=value, mol=cmd.get_str("mol", "lig"),
                ref=cmd.get_str("mol", "ref") if has("ref") else None,
                contacts=cs, pocket=pocket, backbone=backbone, labels=labels, changed=changed, diff_note=note)


def page_common(a, sel_info, view):
    import html_view
    center, quat = html_view.quat_from_pymol_view(view)
    dark = sum(hex_rgb(STYLE["bg"])) < 384
    pal_dark = resolve_style("dark")[0]
    v = np.asarray(view, float)
    lz = (cmd.get_coords("lig") - v[12:15]) @ v[:9].reshape(3, 3)
    slab_near = -(float(lz[:, 2].max()) + FRONT_CLIP)      # 3Dmol: negative = in front of the center
    common = dict(
        protein=cmd.get_pdbstr("prot"),
        view=dict(center=center, quat=quat, slab_near=round(slab_near, 2), zoom=0.62),
        style=dict(dark=dark, bg="#" + STYLE["bg"][2:], bg_light="#FFFFFF", bg_dark="#14171C",
                   lig_c="#" + a.lig_color[2:], ref_c="#" + (PALETTE["parent_c"] if a.highlight_diff else a.ref_color)[2:],
                   res="#" + PALETTE["res_c"][2:], res_dark="#" + pal_dark["res_c"][2:],
                   cartoon="#" + PALETTE["cartoon"][2:], cartoon_dark="#" + pal_dark["cartoon"][2:],
                   hl="#" + a.hl_color[2:], off_c="#" + PALETTE["off_c"][2:], clash="#" + PALETTE["clash"][2:],
                   label="#" + PALETTE["label"][2:]),
        ref_label="Parent" if a.highlight_diff else "Reference",
        chain_colors={ch: ["#" + c[0][2:], "#" + c[1][2:]] for ch, c in chain_colors().items()} if a.color_by_chain else None,
    )
    if sel_info:
        diff_rows = [r for r in sel_info["rows"] if (not r["same"] or r["clash"]) and r["off_resi"]]
        common["off"] = dict(
            name=a.offtarget_name, target=a.target_name, pdb=cmd.get_pdbstr("off"),
            diff=[dict(chain=r["off_chain"], resi=r["off_resi"], clash=bool(r["clash"])) for r in diff_rows]
                 + [dict(chain=ch, resi=ri, clash=True) for ch, ri in sel_info["clash_res"]
                    if (ch, ri) not in {(r["off_chain"], r["off_resi"]) for r in diff_rows}],
            rows=[dict(t=f"{r['one_t']}{r['resi']}", o=f"{r['one_o']}{r['off_resi']}" if r["off_resi"] else "gap",
                       d=r["min_dist_lig"], clash=bool(r["clash"])) for r in sel_info["rows"] if not r["same"] or r["clash"]])
    return common


def write_html(path, common, poses, title):
    import html_view
    with open(path, "w") as f:
        f.write(html_view.page(common, poses, title))


# ---------------------------------------------------------------- main
def main(argv=None):
    a = parse_args(argv)
    if a.list_styles:
        for k, (desc, _) in STYLE_PRESETS.items():
            print(f"{k:<9} {desc}")
        return
    apply_style(a.style, a.style_file)
    a.lig_color = a.lig_color or PALETTE["lig_c"]
    a.ref_color = a.ref_color or PALETTE["ref_c"]
    a.hl_color = a.hl_color or PALETTE["hl"]
    a.label_size = a.label_size or STYLE["label_size"]
    for k in ("lig_color", "ref_color", "hl_color"):
        v = getattr(a, k)
        if v.startswith("#"):
            setattr(a, k, "0x" + v[1:])
    resolve_mae_inputs(a)
    if a.highlight_diff and not a.ref:
        sys.exit("--highlight-diff needs --ref (the parent compound, in the same frame)")
    load_inputs(a)
    cmd.select("pocket", f"prot and byres (prot within {a.pocket_cutoff} of lig)")
    contacts = find_contacts(a)

    diff, cmp_rows, sel_info = None, [], None
    legend = []
    if a.highlight_diff:
        diff = compute_diff()
        cmd.select("pocket_ref", f"prot and byres (prot within {a.pocket_cutoff} of ref)")
        par_contacts = find_contacts(a, lig="ref", pocket="pocket_ref")
        cmp_rows = compare_contacts([c for c in contacts if visible(c, a)],
                                    [c for c in par_contacts if visible(c, a)])
        if diff["changed"]:
            hv = "lig and not hydro and index " + "+".join(map(str, diff["changed"]))
            near = []
            cmd.iterate(f"byres (prot and not hydro within 4.0 of ({hv})) and name CA",
                        "near.append((chain, resi, resn))", space={"near": near})
            near = sorted(set(near), key=lambda r: int("".join(ch for ch in r[1] if ch.isdigit()) or 0))
            diff["near"] = [f"{THREE2ONE.get(r[2], r[2])}{r[1]}" for r in near]
            diff["near_res"] = near
        if not a.no_legend:
            gained = sorted({f'{THREE2ONE.get(c["resn"], c["resn"])}{c["resi"]}' for st, c in cmp_rows if st == "gained"})
            lost = sorted({f'{THREE2ONE.get(c["resn"], c["resn"])}{c["resi"]}' for st, c in cmp_rows if st == "lost"})
            ch = []
            if diff["changed"]:
                ch.append("+" + diff["added_str"])
            if diff["removed"]:
                ch.append("−" + diff["removed_str"])
            legend.append(("changed atoms: " + ("  ".join(ch) if ch else "none (same compound)"), a.hl_color))
            if diff["changed"]:
                legend.append(("new atoms within 4 Å of: " + (", ".join(diff["near"]) if diff.get("near")
                               else "nothing — solvent-exposed"), a.hl_color))
            legend.append(("parent (grey)", PALETTE["parent_c"]))
            if diff["removed"]:
                legend.append(("atoms only the parent has", a.ref_color))
            if gained:
                legend.append(("gained: " + ", ".join(gained), PALETTE["hbond"]))
            if lost:
                legend.append(("lost: " + ", ".join(lost), PALETTE["lost"]))
            if diff["core_rmsd"] > 1.0:
                legend.append((f"common core moved {diff['core_rmsd']:.1f} Å vs parent", PALETTE["clash"]))
    if a.offtarget:
        sel_info = setup_offtarget(a)
        if not a.no_legend:
            nd = sum(not r["same"] for r in sel_info["rows"])
            legend.append((f"{a.target_name} (grey) vs {a.offtarget_name} (purple): "
                           f"{nd}/{len(sel_info['rows'])} pocket residues differ", PALETTE["off_c"]))
            if sel_info["clash_res"]:
                legend.append((f"{a.offtarget_name} atoms < 2.2 Å from ligand", PALETTE["clash"]))

    a._contacts = contacts
    keys = {(c["chain"], c["resi"]) for c in contacts if visible(c, a)}
    a._contact_sel = (" or ".join(f"(pocket and chain '{ch}' and resi {r} and not hydro and not name N+C+O+CA)"
                                  for ch, r in keys)) or None
    if a.color_by_chain and not a.no_legend:
        names = pdb_chain_names(a.complex or a.protein)
        for ch, col in chain_colors().items():
            if cmd.count_atoms(f"pocket and chain '{ch}'"):
                nm = names.get(ch, "")
                legend.append((f"chain {ch}" + (f" — {nm.title() if nm.isupper() else nm}" if nm else ""), col[1]))
    style(a, contacts)
    if diff:
        style_diff(a, diff, cmp_rows)
    if sel_info:
        style_offtarget(a, sel_info)
    set_camera(a)
    cmd.deselect()

    anchors = label_anchors(a, contacts)
    if diff and a.labels != "none":
        have = {x[2].split(" and name ")[0] for x in anchors}
        multi = len({c["chain"] for c in contacts} | {c["chain"] for _, c in cmp_rows}) > 1
        for st, c in cmp_rows:
            if st != "lost":
                continue
            base = f"prot and chain '{c['chain']}' and resi {c['resi']}"
            if f"pocket and chain '{c['chain']}' and resi {c['resi']}" in have or base in have:
                continue
            have.add(base)
            txt = f"{THREE2ONE.get(c['resn'], c['resn'])}{c['resi']}" + (f" ({c['chain']})" if multi else "")
            sel = f"{base} and name {tip_atom(base)}"
            anchors.append((txt, np.asarray(cmd.get_coords(sel)[0], float), sel, "0x8A8A8A"))
    if diff and diff.get("near_res") and a.labels != "none":
        have = {x[2].split(" and name ")[0] for x in anchors}
        for chain, resi, resn in diff["near_res"]:
            base = f"pocket and chain '{chain}' and resi {resi}"
            if base in have or not cmd.count_atoms(base):
                continue
            sel = f"{base} and name {tip_atom(base)}"
            anchors.append((f"{THREE2ONE.get(resn, resn)}{resi}", np.asarray(cmd.get_coords(sel)[0], float),
                            sel, a.hl_color))
    if sel_info and a.labels != "none":
        sa = selectivity_anchors(sel_info, contacts)
        taken = {x[2].split(" and name ")[0] for x in sa}
        anchors = [x for x in anchors if x[2].split(" and name ")[0] not in taken] + sa
    stem = os.path.splitext(a.out)[0]
    cmd.png(a.out, width=a.width, height=a.height, dpi=a.dpi, ray=0 if a.no_ray else 1)
    view = cmd.get_view()
    avoid = bond_samples("lig and not hydro")
    fs_cap = max(11, int(a.label_size * 1.15 * a.width / 640))
    top_res = int(fs_cap * 0.8) + int(fs_cap * 1.35) * len(a.caption) if a.caption else 0
    bot_res = int(fs_cap * 0.8) + int(fs_cap * 1.15) * len(legend) if legend else 0
    draw_labels(a.out, anchors, view, a.label_size, avoid if avoid is not None else [], top_res, bot_res)
    draw_text_blocks(a.out, a.caption, legend, a.label_size)
    if a.movie:
        make_movie(a, anchors, legend, avoid if avoid is not None else [], stem)
    # put labels in the session too, for hand editing in PyMOL
    for txt, _, sel, _ in anchors:
        cmd.label(sel, json.dumps(txt))
    cmd.set("label_size", a.label_size)
    cmd.save(stem + ".pse")
    with open(stem + "_view.txt", "w") as f:
        f.write(", ".join(f"{x:.6f}" for x in cmd.get_view()) + "\n")

    changed = set(diff["changed"]) if diff else set()
    def on_changed(c):
        if not diff:
            return ""
        if c.get("lig_index") is not None and c["type"] == "H-bond" or "ring_index" not in c:
            return "yes" if c.get("lig_index") in changed else "no"
        return "yes" if set(c.get("ring_index", [])) & changed else "no"
    def resnum(c):
        return int("".join(ch for ch in c["resi"] if ch.isdigit()) or 0)
    with open(stem + "_contacts.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["type", "chain", "resn", "resi", "residue_atom", "ligand_atom", "distance_A"]
                   + (["on_changed_part"] if diff else []))
        for c in sorted(contacts, key=lambda c: (c["type"], c["chain"], resnum(c))):
            w.writerow([c["type"], c["chain"], c["resn"], c["resi"], c["res_atom"], c["lig_atom"], c["dist"]]
                       + ([on_changed(c)] if diff else []))
    if diff:
        with open(stem + "_diff.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["status", "type", "chain", "resn", "resi", "residue_atom", "ligand_atom", "distance_A"])
            order = {"gained": 0, "lost": 1, "kept": 2}
            for st, c in sorted(cmp_rows, key=lambda r: (order[r[0]], resnum(r[1]))):
                w.writerow([st, c["type"], c["chain"], c["resn"], c["resi"], c["res_atom"], c["lig_atom"], c["dist"]])
    if sel_info:
        with open(stem + "_selectivity.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["chain", "resn", "resi", "off_chain", "off_resn", "off_resi", "identical",
                        "min_dist_to_ligand_A", "offtarget_clash_A"])
            for r in sel_info["rows"]:
                w.writerow([r["chain"], r["resn"], r["resi"], r["off_chain"], r["off_resn"], r["off_resi"],
                            "yes" if r["same"] else "no", r["min_dist_lig"], r["clash"]])
    if a.html or a.html_json:
        title = (a.caption[0] if a.caption else os.path.basename(stem))
        pose = pose_payload(a, [c for c in contacts], diff, cmp_rows, anchors, view, name=a.pose_name or title,
                            value=a.pose_value)
        common = page_common(a, sel_info, view)
        if a.html:
            write_html(stem + ".html", common, [pose], title)
        if a.html_json:
            with open(a.html_json, "w") as f:
                json.dump(dict(common=common, pose=pose), f)

    n_res = cmd.count_atoms("pocket and name CA")
    counts = {}
    for c in contacts:
        counts[contact_kind(c)] = counts.get(contact_kind(c), 0) + 1
    summary = ", ".join(f"{n} {k}" for k, n in sorted(counts.items(), key=lambda kv: -kv[1])) or "no contacts"
    print(f"wrote {a.out}  ({n_res} pocket residues; {_BACKEND.get('used', '?')}: {summary})")
    for c in contacts:
        print(f"  {c['type']:<20} {c['resn']}{c['resi']}{(' ' + c['chain']) if c['chain'] else ''}"
              f"  {c['lig_atom']}-{c['res_atom']}  {c['dist']} Å")
    if diff:
        print(f"[diff] common atoms {diff['n_common']}, added {diff['added_str']}, removed {diff['removed_str']}, "
              f"core RMSD {diff['core_rmsd']:.2f} Å")
        if "near" in diff:
            print(f"  new atoms within 4 Å of: {', '.join(diff['near']) or 'nothing (solvent-exposed)'}")
        for st, c in cmp_rows:
            if st != "kept":
                print(f"  {st:<6} {c['type']:<20} {c['resn']}{c['resi']} {c['res_atom']}  {c['dist']} Å")
    if sel_info:
        print(f"[selectivity] pocket superposition RMSD {sel_info['rms']:.2f} Å over {sel_info['n_aln']} atoms")
        for r in sel_info["rows"]:
            if not r["same"] or r["clash"]:
                print(f"  {r['resn']}{r['resi']} -> {r['off_resn']}{r['off_resi']}"
                      f"  (min dist to ligand {r['min_dist_lig']} Å){'  CLASH ' + r['clash'] + ' Å' if r['clash'] else ''}")
    return dict(out=a.out, contacts=contacts, diff=diff, cmp=cmp_rows, sel=sel_info)


if __name__ == "__main__":
    main()
