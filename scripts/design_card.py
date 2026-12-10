#!/usr/bin/env python3
"""
design_card.py - one-slide design card per compound: 3D pose + annotated 2D structure + data + notes.

Layout (16:9, slide-ready): name and data chips on top; the 3D binding mode on the left; on the right the
2D structure with the atoms that make contacts coloured by interaction type and labelled with the residue
(changed atoms vs the parent highlighted too), the interaction list, and the text blocks
(design rationale / med chem feedback / result) - i.e. one MolBook row.

Single card:
  design_card.py --protein rec.pdb --ligand cmpd12.sdf --ref parent.sdf --highlight-diff \
      --name "cmpd-12" --data "IC50=35 nM" --data "LE=0.38" \
      --rationale "fill the S1' pocket with Cl" --feedback "easy, 2 steps" --result "4x more potent" -o card.png

Batch (one card per SDF record / Maestro entry; text and data from SD tags):
  design_card.py --protein rec.pdb --batch series.sdf --ref parent.sdf --highlight-diff \
      --data-tags IC50_nM LE --rationale-tag rationale --feedback-tag feedback --result-tag result \
      -o cards/series.png        # -> cards/series_01_<name>.png ..., plus cards/series.pdf

Every render_pose.py look flag can be passed with --render-args "...". --style also styles the card.
"""
import argparse
import os
import re
import shlex
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import render_pose as RP  # noqa: E402  (loads RDKit before PLIP, see render_pose)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_argument_group("structure")
    s.add_argument("--protein")
    s.add_argument("--ligand", help="one ligand (sdf/mae; --pose picks a record)")
    s.add_argument("--pose", type=int, default=1)
    s.add_argument("--pv", help="Maestro pose viewer file (receptor + poses)")
    s.add_argument("--complex", help="protein + ligand in one file")
    s.add_argument("--ligand-sel")
    s.add_argument("--batch", help="SDF/Maestro file: one card per record")
    s.add_argument("--ref", help="parent / reference ligand")
    s.add_argument("--highlight-diff", action="store_true")
    c = p.add_argument_group("card content")
    c.add_argument("--name", help="compound name (default: record title)")
    c.add_argument("--data", action="append", default=[], help='"key=value", repeatable, e.g. "IC50=35 nM"')
    c.add_argument("--rationale")
    c.add_argument("--feedback", help="med chem feedback")
    c.add_argument("--result")
    c.add_argument("--name-tag")
    c.add_argument("--data-tags", nargs="*", default=[],
                   help='SD tags shown as data chips; "tag:Label" renames, e.g. "IC50_nM:IC50 (nM)"')
    c.add_argument("--rationale-tag", default="rationale")
    c.add_argument("--feedback-tag", default="feedback")
    c.add_argument("--result-tag", default="result")
    c.add_argument("--project", help="small grey header text, e.g. project / target name")
    l = p.add_argument_group("look")
    l.add_argument("-o", "--out", default="card.png")
    l.add_argument("--width", type=int, default=2400)
    l.add_argument("--style", default="clean")
    l.add_argument("--style-file")
    l.add_argument("--render-args", default="", help="extra render_pose.py flags for the 3D panel")
    l.add_argument("--no-pdf", action="store_true", help="batch: skip the combined PDF")
    l.add_argument("--no-ray", action="store_true")
    return p.parse_args()


# ---------------------------------------------------------------- 2D
def heavy_with_map(m):
    """heavy-atom copy; returns (mol, pymol_index -> heavy atom idx)"""
    from rdkit import Chem
    m = Chem.Mol(m)
    for at in m.GetAtoms():
        at.SetIntProp("orig", at.GetIdx() + 1)       # PyMOL index = RDKit idx + 1
    try:
        h = Chem.RemoveHs(m)                         # moves H counts onto the heavy atoms ([nH] stays [nH])
    except Exception:
        h = Chem.RemoveHs(m, sanitize=False)
        h.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(h)
    return h, {a.GetIntProp("orig"): a.GetIdx() for a in h.GetAtoms()}


def ring_of(mol, idx):
    best = None
    for r in mol.GetRingInfo().AtomRings():
        if idx in r and (best is None or len(r) < len(best)):
            best = r
    return best or (idx,)


def draw_2d(mol_h, idx_map, contacts, changed, parent_h, W, H, pal, dark, a):
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D
    m = Chem.Mol(mol_h)
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(m)
    if parent_h is not None:
        try:
            p2 = Chem.Mol(parent_h)
            rdDepictor.Compute2DCoords(p2)
            from rdkit.Chem import rdFMCS
            res = rdFMCS.FindMCS([m, p2], ringMatchesRingOnly=True, completeRingsOnly=True, timeout=10,
                                 bondCompare=rdFMCS.BondCompare.CompareAny)
            core = Chem.MolFromSmarts(res.smartsString)
            mm, pm = m.GetSubstructMatch(core), p2.GetSubstructMatch(core)
            if mm and pm:
                rdDepictor.GenerateDepictionMatching2DStructure(m, p2, atomMap=list(zip(mm, pm)))
        except Exception:
            pass

    def rgb(h):
        return tuple(c / 255 for c in RP.hex_rgb(h))

    hl_atoms, hl_cols, notes = [], {}, {}
    for c in contacts:
        if not RP.visible(c, a) or c.get("lig_index") is None and not c.get("ring_index"):
            continue
        col = rgb(RP.contact_color(c["type"]))
        kind = RP.contact_kind(c)
        if c.get("ring_index"):
            atoms = [idx_map[i] for i in c["ring_index"] if i in idx_map]
        elif c.get("lig_index") in idx_map:
            i = idx_map[c["lig_index"]]
            atoms = list(ring_of(m, i)) if kind.startswith(("pi-stack", "cation")) else [i]
        else:
            # lig_index points at a hydrogen: use its heavy neighbour
            atoms = []
        if not atoms:
            continue
        res = f"{RP.THREE2ONE.get(c['resn'], c['resn'])}{c['resi']}"
        anchor = atoms[0]
        notes.setdefault(anchor, [])
        if res not in notes[anchor]:
            notes[anchor].append(res)
        for i in atoms:
            if i not in hl_cols:
                hl_atoms.append(i)
                hl_cols[i] = col
    for pi in changed:
        if pi in idx_map:
            i = idx_map[pi]
            if i not in hl_cols:
                hl_atoms.append(i)
            hl_cols[i] = rgb(a.hl_color)
    for i, labs in notes.items():
        m.GetAtomWithIdx(i).SetProp("atomNote", " ".join(labs))

    d = rdMolDraw2D.MolDraw2DCairo(W, H)
    o = d.drawOptions()
    if dark:
        rdMolDraw2D.SetDarkMode(o)
    bg = RP.hex_rgb(RP.STYLE["bg"])
    o.setBackgroundColour(tuple(x / 255 for x in bg) + (1,))
    o.annotationFontScale = 0.95
    o.minFontSize = 18
    o.bondLineWidth = 2
    o.highlightRadius = 0.4
    o.padding = 0.04
    o.addStereoAnnotation = False
    rdMolDraw2D.PrepareAndDrawMolecule(d, m, highlightAtoms=hl_atoms, highlightAtomColors=hl_cols,
                                       highlightBonds=[], highlightBondColors={})
    d.FinishDrawing()
    from PIL import Image
    import io
    return Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB"), Chem.MolToSmiles(m)


# ---------------------------------------------------------------- layout helpers
def wrap(draw, text, font, maxw):
    out = []
    for para in str(text).split("\n"):
        words, line = para.split(" "), ""
        for w in words:
            t = (line + " " + w).strip()
            if draw.textlength(t, font=font) <= maxw:
                line = t
            else:
                if line:
                    out.append(line)
                while draw.textlength(w, font=font) > maxw and len(w) > 1:   # very long token (SMILES)
                    k = len(w)
                    while k > 1 and draw.textlength(w[:k], font=font) > maxw:
                        k -= 1
                    out.append(w[:k])
                    w = w[k:]
                line = w
        out.append(line)
    return out


def compose(a, info, img3d, img2d, out):
    from PIL import Image, ImageDraw
    W = a.width
    H = int(W * 9 / 16)
    bg = RP.hex_rgb(RP.STYLE["bg"])
    fg = RP.hex_rgb(RP.STYLE["text"])
    dark = sum(bg) < 384
    sub = (165, 168, 175) if dark else (105, 105, 110)
    rule = (60, 64, 72) if dark else (225, 225, 228)
    chip_bg = (38, 42, 50) if dark else (242, 243, 245)
    C = Image.new("RGB", (W, H), bg)
    d = ImageDraw.Draw(C)
    u = W / 2400
    F = lambda sz, b=False: RP._font(int(sz * u), b)  # noqa: E731
    pad = int(40 * u)

    # header
    y = pad
    if a.project:
        d.text((pad, y), a.project, font=F(26), fill=sub)
        y += int(36 * u)
    d.text((pad, y), info["name"], font=F(54, True), fill=fg)
    x = pad + d.textlength(info["name"], font=F(54, True)) + int(30 * u)
    for k, v in info["data"]:
        txt = f"{k}  {v}"
        tw = d.textlength(txt, font=F(30, True))
        d.rounded_rectangle((x, y + int(8 * u), x + tw + int(32 * u), y + int(58 * u)), radius=int(12 * u), fill=chip_bg)
        d.text((x + int(16 * u), y + int(16 * u)), txt, font=F(30, True), fill=fg)
        x += tw + int(48 * u)
    y += int(78 * u)
    d.line((pad, y, W - pad, y), fill=rule, width=max(1, int(2 * u)))
    top = y + int(20 * u)

    # left: 3D
    lw = int(W * 0.58)
    lh = H - top - pad
    im = img3d.copy()
    im.thumbnail((lw, lh))
    C.paste(im, (pad, top + (lh - im.height) // 2))

    # right column
    rx = pad + lw + int(30 * u)
    rw = W - rx - pad
    im2 = img2d.copy()
    im2.thumbnail((rw, int(H * 0.42)))
    C.paste(im2, (rx + (rw - im2.width) // 2, top))
    y = top + im2.height + int(12 * u)

    # interaction legend line(s)
    f_s = F(24)
    groups = {}
    for c in info["contacts"]:
        if not RP.visible(c, a):
            continue
        kind = RP.contact_kind(c)
        kind = "π-stack" if kind.startswith("pi-stack") else kind
        groups.setdefault((kind, RP.contact_color(c["type"])), []).append(
            f"{RP.THREE2ONE.get(c['resn'], c['resn'])}{c['resi']}")
    for (kind, col), res in groups.items():
        res = sorted(set(res), key=lambda r: int(re.sub(r"\D", "", r) or 0))
        sw = int(20 * u)
        d.rounded_rectangle((rx, y + int(6 * u), rx + sw * 2, y + int(6 * u) + sw), radius=sw // 3,
                            fill=RP.hex_rgb(col))
        for line in wrap(d, f"{kind}: {', '.join(res)}", f_s, rw - sw * 3):
            d.text((rx + sw * 2 + int(12 * u), y), line, font=f_s, fill=fg)
            y += int(32 * u)
    if info.get("diff_note"):
        sw = int(20 * u)
        d.rounded_rectangle((rx, y + int(6 * u), rx + sw * 2, y + int(6 * u) + sw), radius=sw // 3,
                            fill=RP.hex_rgb(a.hl_color))
        for line in wrap(d, info["diff_note"], f_s, rw - sw * 3):
            d.text((rx + sw * 2 + int(12 * u), y), line, font=f_s, fill=fg)
            y += int(32 * u)
    y += int(10 * u)

    # text blocks
    f_h, f_t = F(26, True), F(26)
    bottom_limit = H - pad - int(40 * u)
    for head, body in (("Design rationale", info.get("rationale")), ("Med chem feedback", info.get("feedback")),
                       ("Result", info.get("result"))):
        if not body:
            continue
        if y > bottom_limit - int(60 * u):
            break
        d.line((rx, y, W - pad, y), fill=rule, width=max(1, int(2 * u)))
        y += int(10 * u)
        d.text((rx, y), head.upper(), font=F(20, True), fill=sub)
        y += int(30 * u)
        for line in wrap(d, body, f_t, rw):
            if y > bottom_limit:
                d.text((rx, y - int(34 * u)), "…", font=f_t, fill=fg)
                break
            d.text((rx, y), line, font=f_t, fill=fg)
            y += int(34 * u)
        y += int(8 * u)

    # footer: SMILES
    smi = info.get("smiles", "")
    f_f = F(18)
    smi_line = "SMILES  " + smi
    if d.textlength(smi_line, font=f_f) > W - 2 * pad:
        while smi_line and d.textlength(smi_line + "…", font=f_f) > W - 2 * pad:
            smi_line = smi_line[:-1]
        smi_line += "…"
    d.text((pad, H - pad - int(10 * u)), smi_line, font=f_f, fill=sub)
    C.save(out, dpi=(300, 300))
    return C


# ---------------------------------------------------------------- one card
def make_card(a, lig_file, pose, name, data, texts, out, tmpdir):
    stem = os.path.splitext(out)[0]
    png3d = os.path.join(tmpdir, os.path.basename(stem) + "_3d.png")
    argv = ["-o", png3d, "--width", str(int(a.width * 0.58 * 1.25)), "--height", str(int(a.width * 0.58 * 1.25 * 0.82)),
            "--style", a.style, "--no-legend", "--labels", "contacts"]
    if a.style_file:
        argv += ["--style-file", a.style_file]
    if a.complex:
        argv += ["--complex", a.complex] + (["--ligand-sel", a.ligand_sel] if a.ligand_sel else [])
    else:
        argv += ["--protein", a.protein, "--ligand", lig_file, "--pose", str(pose)]
    if a.ref:
        argv += ["--ref", a.ref] + (["--highlight-diff"] if a.highlight_diff else [])
    if a.no_ray:
        argv += ["--no-ray"]
    argv += shlex.split(a.render_args)
    res = RP.main(argv)
    a.hl_color = RP.PALETTE["hl"]
    mol = RP._rdkit_from_pymol("lig")
    mol_h, idx_map = heavy_with_map(mol)
    parent_h = None
    if RP.has("ref"):
        parent_h, _ = heavy_with_map(RP._rdkit_from_pymol("ref"))
    diff = res.get("diff")
    changed = diff["changed"] if diff else []
    dark = sum(RP.hex_rgb(RP.STYLE["bg"])) < 384
    from PIL import Image
    img3d = Image.open(png3d).convert("RGB")
    img2d, smiles = draw_2d(mol_h, idx_map, res["contacts"], changed, parent_h, 1100, 720, RP.PALETTE, dark, a)
    diff_note = None
    if diff:
        parts = []
        if diff["changed"]:
            parts.append(f"+{diff['added_str']}")
        if diff["removed"]:
            parts.append(f"−{diff['removed_str']}")
        gained = sorted({f"{RP.THREE2ONE.get(c['resn'], c['resn'])}{c['resi']}" for s, c in res["cmp"] if s == "gained"})
        lost = sorted({f"{RP.THREE2ONE.get(c['resn'], c['resn'])}{c['resi']}" for s, c in res["cmp"] if s == "lost"})
        diff_note = "vs parent: " + (" ".join(parts) or "same compound")
        if diff.get("near"):
            diff_note += f"; new atoms near {', '.join(diff['near'])}"
        if gained:
            diff_note += f"; gained {', '.join(gained)}"
        if lost:
            diff_note += f"; lost {', '.join(lost)}"
    info = dict(name=name, data=data, contacts=res["contacts"], smiles=smiles, diff_note=diff_note, **texts)
    compose(a, info, img3d, img2d, out)
    return out


def tag_data(specs, tags):
    import grid_poses as GP
    out = []
    for spec in specs:
        tag, _, label = spec.partition(":")
        if tag in tags:
            out.append((label or tag, GP.fmt_value(tags[tag])))
    return out


def parse_data(items):
    out = []
    for it in items:
        if "=" in it:
            k, v = it.split("=", 1)
            out.append((k.strip(), v.strip()))
        else:
            out.append(("", it))
    return out


def safe(name):
    return re.sub(r"[^\w.\- ]+", "", name).strip().replace(" ", "_")[:40] or "cmpd"


def main():
    a = parse_args()
    RP.apply_style(a.style, a.style_file)
    a.hl_color = RP.PALETTE["hl"]
    import mae_io
    work = os.path.splitext(a.out)[0] + "_mae"
    if a.pv:
        r = mae_io.split_mae(a.pv, work)
        a.protein = a.protein or r["protein"]
        if not a.batch and not a.ligand:
            a.ligand = r["ligands"]
    for attr in ("protein",):
        if getattr(a, attr) and mae_io.is_mae(getattr(a, attr)):
            setattr(a, attr, mae_io.to_pdb(getattr(a, attr), work))
    for attr in ("ligand", "batch", "ref"):
        if getattr(a, attr) and mae_io.is_mae(getattr(a, attr)):
            setattr(a, attr, mae_io.to_sdf(getattr(a, attr), work))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    tmpdir = tempfile.mkdtemp(prefix="card_")

    if not a.batch:
        if not (a.complex or (a.protein and a.ligand)):
            sys.exit("give --complex, --pv, or --protein with --ligand (or --batch)")
        tags, title = {}, None
        if a.ligand and a.ligand.lower().endswith(".sdf"):
            import grid_poses as GP
            recs = GP.read_sdf_records(a.ligand)
            if 0 < a.pose <= len(recs):
                tags, title = recs[a.pose - 1]["tags"], recs[a.pose - 1]["title"]
        name = a.name or (tags.get(a.name_tag) if a.name_tag else None) or title or "compound"
        data = tag_data(a.data_tags, tags) + parse_data(a.data)
        texts = dict(rationale=a.rationale or tags.get(a.rationale_tag), feedback=a.feedback or tags.get(a.feedback_tag),
                     result=a.result or tags.get(a.result_tag))
        make_card(a, a.ligand, a.pose, name, data, texts, a.out, tmpdir)
        print(f"wrote {a.out}")
        return

    if not a.protein:
        sys.exit("--batch needs --protein (or --pv)")
    import grid_poses as GP
    recs = GP.read_sdf_records(a.batch)
    stem = os.path.splitext(a.out)[0]
    outs = []
    for i, r in enumerate(recs):
        tags = r["tags"]
        name = (tags.get(a.name_tag) if a.name_tag else None) or r["title"] or f"cmpd-{i + 1}"
        f = os.path.join(tmpdir, f"rec_{i + 1:03d}.sdf")
        with open(f, "w") as fh:
            fh.write(r["text"])
        data = tag_data(a.data_tags, tags) + parse_data(a.data)
        texts = dict(rationale=tags.get(a.rationale_tag), feedback=tags.get(a.feedback_tag), result=tags.get(a.result_tag))
        out = f"{stem}_{i + 1:02d}_{safe(name)}.png"
        make_card(a, f, 1, name, data, texts, out, tmpdir)
        outs.append(out)
        print(f"[{i + 1}/{len(recs)}] {out}")
    if not a.no_pdf and outs:
        from PIL import Image
        pages = [Image.open(o).convert("RGB") for o in outs]
        pages[0].save(stem + ".pdf", save_all=True, append_images=pages[1:], resolution=150)
        print(f"wrote {stem}.pdf ({len(pages)} pages)")


if __name__ == "__main__":
    main()
