#!/usr/bin/env python3
"""
grid_poses.py - contact sheet of many ligand poses in one protein, all from the same camera.

  grid_poses.py --protein rec.pdb --ligands docked.sdf -o grid.png \
      --value-tag r_i_docking_score --sort asc --top 12 --cols 4

  # analog series vs a parent, changed atoms highlighted in every cell
  grid_poses.py --protein rec.pdb --ligands series.sdf --ref parent.sdf --highlight-diff \
      --value-tag IC50_nM --value-label "IC50 (nM)" --sort asc

Each SDF record becomes one cell (several SDF files are concatenated in order). Under every cell:
name, value, and the H-bond / pi residues (plus gained/lost vs the parent with --highlight-diff).

Outputs: grid.png, grid_summary.csv, grid_view.txt, and grid_cells/ (one png/pse/csv per cell).
Cells are rendered with render_pose.py (same folder), so every render_pose look flag can be
passed through with --render-args "--surface --outline".
"""
import argparse
import concurrent.futures as cf
import csv
import math
import os
import shlex
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RENDER = os.path.join(HERE, "render_pose.py")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pv", help="Glide pose viewer / Maestro file with receptor + poses (.mae/.maegz)")
    p.add_argument("--protein", help="protein file (pdb/cif/mae)")
    p.add_argument("--ligands", nargs="+", default=[], help="SDF or Maestro file(s); every record/entry is one cell")
    p.add_argument("-o", "--out", default="grid.png")
    p.add_argument("--name-tag", help="SD tag holding the compound name (default: the record title line)")
    p.add_argument("--value-tag", help="SD tag shown under each cell, e.g. r_i_docking_score, minimizedAffinity, IC50_nM")
    p.add_argument("--value-label", help="how to call the value in the caption (default: the tag name)")
    p.add_argument("--extra-tags", nargs="*", default=[], help="more SD tags to print under each cell")
    p.add_argument("--sort", choices=["asc", "desc", "none"], default="none",
                   help="sort by --value-tag (auto-picked score tags sort best-first)")
    p.add_argument("--top", type=int, help="keep only the first N cells after sorting")
    p.add_argument("--cols", type=int, default=0, help="columns (default: about square)")
    p.add_argument("--cell", default="900x675", help="cell size in px, WxH")
    p.add_argument("--ref", help="reference / parent ligand drawn in every cell")
    p.add_argument("--highlight-diff", action="store_true", help="with --ref: highlight what changed vs the parent")
    p.add_argument("--labels", choices=["contacts", "all", "none"], default="contacts")
    p.add_argument("--view", help="camera from an earlier *_view.txt (otherwise fitted to all poses)")
    p.add_argument("--zoom-buffer", type=float, default=1.0, help="Å around the union of all poses")
    p.add_argument("--jobs", type=int, default=max(1, min(4, os.cpu_count() or 1)))
    p.add_argument("--style", default="clean", help="look preset (render_pose.py --list-styles)")
    p.add_argument("--style-file", help="JSON style override (see render_pose.py)")
    p.add_argument("--render-args", default="", help='extra flags for render_pose.py, e.g. "--surface"')
    p.add_argument("--no-ray", action="store_true", help="fast draft")
    p.add_argument("--title", help="title line above the grid")
    p.add_argument("--html", action="store_true", help="also write one interactive page with a pose switcher")
    return p.parse_args()


# ---------------------------------------------------------------- sdf
def read_sdf_records(path):
    recs = []
    block = []
    with open(path) as f:
        for line in f:
            block.append(line)
            if line.startswith("$$$$"):
                recs.append("".join(block))
                block = []
    if any(l.strip() for l in block):
        recs.append("".join(block) + "$$$$\n")
    out = []
    for r in recs:
        lines = r.splitlines()
        tags = {}
        for i, l in enumerate(lines):
            if l.startswith(">") and "<" in l and ">" in l[l.index("<"):]:
                key = l[l.index("<") + 1: l.index(">", l.index("<"))]
                val = lines[i + 1].strip() if i + 1 < len(lines) else ""
                tags[key] = val
        out.append(dict(text=r, title=lines[0].strip() if lines else "", tags=tags))
    return out


def as_float(x):
    try:
        return float(str(x).replace(",", ""))
    except (TypeError, ValueError):
        return None


def fmt_value(v):
    f = as_float(v)
    if f is None:
        return str(v)
    if f.is_integer() and "." not in str(v):
        return str(int(f))
    if abs(f) >= 100:
        return f"{f:.0f}"
    if abs(f) >= 10:
        return f"{f:.1f}"
    return f"{f:.2f}"


# ---------------------------------------------------------------- shared camera
def shared_view(a, cell_files, view_path):
    from pymol import cmd
    import numpy as np
    cmd.reinitialize()
    cmd.load(a.protein, "prot")
    cmd.remove("prot and not polymer.protein")
    for i, f in enumerate(cell_files):
        cmd.load(f, f"lig{i}")
    if a.ref:
        cmd.load(a.ref, "ref_all")
        cmd.create("refl", "ref_all", 1, 1)
        cmd.delete("ref_all")
    ligs = " or ".join(f"lig{i}" for i in range(len(cell_files))) + (" or refl" if a.ref else "")
    cmd.select("pk", f"prot and byres (prot within 4.5 of ({ligs}))")
    cmd.orient("refl" if a.ref else "lig0")
    import render_pose as RP
    try:
        RP.smart_orient(f"({ligs})")
    except Exception as e:
        print(f"[view] smart view skipped ({e})")
    cmd.zoom(f"({ligs})", a.zoom_buffer, complete=1)
    cmd.clip("atoms", 4.0, f"({ligs}) or pk")
    RP.clip_front(RP.FRONT_CLIP, f"({ligs})")
    v = cmd.get_view()
    with open(view_path, "w") as f:
        f.write(", ".join(f"{x:.6f}" for x in v) + "\n")
    return view_path


# ---------------------------------------------------------------- rendering
def render_cell(a, i, lig_file, cell_png, view_path, W, H, name=None, value=None):
    args = [sys.executable, RENDER, "--protein", a.protein, "--ligand", lig_file, "-o", cell_png,
            "--view", view_path, "--width", str(W), "--height", str(H), "--labels", a.labels,
            "--no-legend", "--style", a.style]
    if a.style_file:
        args += ["--style-file", a.style_file]
    if "--label-size" not in a.render_args:
        args += ["--label-size", str(int(a._sty["label_size"]) + 2)]
    if a.ref:
        args += ["--ref", a.ref]
        if a.highlight_diff:
            args += ["--highlight-diff"]
    if a.no_ray:
        args += ["--no-ray"]
    if a.html:
        args += ["--html-json", cell_png[:-4] + "_html.json", "--pose-name", str(name or f"pose-{i + 1}")]
        if value not in (None, ""):
            args += ["--pose-value", fmt_value(value)]
    args += shlex.split(a.render_args)
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode != 0:
        return i, False, (r.stderr or r.stdout)[-1500:]
    return i, True, r.stdout


def read_csv(path):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(f))


ABBR = {"pi-stack": "π", "salt bridge": "salt", "halogen bond": "X-bond", "cation-pi": "cat-π",
        "water bridge": "H2O", "metal": "metal"}


def short(rows):
    """H-bond residues, and every other non-hydrophobic contact as 'F330 π', 'D129 salt', ..."""
    hb = sorted({f"{THREE.get(r['resn'], r['resn'])}{r['resi']}" for r in rows if r["type"] == "H-bond"}, key=_num)
    other = set()
    for r in rows:
        kind = r["type"].split(" (")[0]
        if kind in ("H-bond", "hydrophobic"):
            continue
        other.add((f"{THREE.get(r['resn'], r['resn'])}{r['resi']}", ABBR.get(kind, kind)))
    pi = [f"{res} {k}" for res, k in sorted(other, key=lambda x: (_num(x[0]), x[1]))]
    return hb, pi


def _num(s):
    d = "".join(c for c in s if c.isdigit())
    return int(d) if d else 0


THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
         "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
         "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "HSD": "H", "HSE": "H", "HID": "H", "HIE": "H",
         "HIP": "H", "HSP": "H"}


# ---------------------------------------------------------------- assembly
def font(size, bold):
    from PIL import ImageFont
    try:
        import matplotlib.font_manager as fm
        return ImageFont.truetype(fm.findfont(fm.FontProperties(family="DejaVu Sans",
                                                                weight="bold" if bold else "normal")), size)
    except Exception:
        try:
            return ImageFont.load_default(size=size)
        except Exception:
            return ImageFont.load_default()


def fit(draw, text, f, maxw):
    if draw.textlength(text, font=f) <= maxw:
        return text
    while text and draw.textlength(text + "…", font=f) > maxw:
        text = text[:-1]
    return text + "…"


def _rgb(h):
    h = h.replace("0x", "").replace("#", "")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def assemble(a, cells, W, H, out):
    from PIL import Image, ImageDraw
    bg, fg = _rgb(a._sty["bg"]), _rgb(a._sty["text"])
    dark = sum(bg) < 3 * 128
    sub = (170, 170, 170) if dark else (90, 90, 90)
    frame = (70, 74, 80) if dark else (220, 220, 220)
    hb_c, pi_c = _rgb(a._pal["hbond"]), _rgb(a._pal["pi"])
    if not dark:  # darker versions of the dash colours read better as small text on white
        hb_c, pi_c = tuple(int(x * 0.65) for x in hb_c), tuple(int(x * 0.75) for x in pi_c)
    n = len(cells)
    cols = a.cols or max(1, math.ceil(math.sqrt(n)))
    rows = math.ceil(n / cols)
    fs = max(14, W // 30)
    f_b, f_n, f_s = font(fs, True), font(int(fs * 0.85), False), font(int(fs * 0.75), False)
    cap_h = int(fs * 1.4) + int(fs * 1.15) * 3 + fs // 2
    gap = max(6, W // 60)
    title_h = int(fs * 2.2) if a.title else 0
    G = Image.new("RGB", (cols * W + (cols + 1) * gap, title_h + rows * (H + cap_h) + (rows + 1) * gap), bg)
    d = ImageDraw.Draw(G)
    if a.title:
        d.text((gap, gap), a.title, font=font(int(fs * 1.3), True), fill=fg)
    vlabel = a.value_label or a.value_tag
    for k, c in enumerate(cells):
        r, q = divmod(k, cols)
        x = gap + q * (W + gap)
        y = title_h + gap + r * (H + cap_h + gap)
        if c.get("png") and os.path.exists(c["png"]):
            G.paste(Image.open(c["png"]).convert("RGB").resize((W, H)), (x, y))
        else:
            d.rectangle((x, y, x + W, y + H), outline=(200, 0, 0), width=3)
            d.text((x + 10, y + 10), "render failed", font=f_n, fill=(200, 0, 0))
        d.rectangle((x, y, x + W - 1, y + H - 1), outline=frame, width=2)
        # rank badge
        d.rounded_rectangle((x + 8, y + 8, x + 8 + int(fs * 2.2), y + 8 + int(fs * 1.4)), radius=6,
                            fill=bg, outline=frame)
        d.text((x + 8 + fs // 3, y + 8 + fs // 8), f"#{k + 1}", font=f_n, fill=sub)
        ty = y + H + fs // 3
        line1 = c["name"] + (f"   {vlabel} {fmt_value(c['value'])}" if a.value_tag and c["value"] not in (None, "") else "")
        d.text((x + 4, ty), fit(d, line1, f_b, W - 8), font=f_b, fill=fg)
        ty += int(fs * 1.4)
        lines = []
        hb, pi = c["hb"], c["pi"]
        lines.append(("H-bond: " + (", ".join(hb) if hb else "none"), hb_c))
        lines.append(("other: " + (", ".join(pi) if pi else "none"), pi_c))
        if a.highlight_diff:
            g = ", ".join(c["gained"]) or "-"
            l = ", ".join(c["lost"]) or "-"
            lines.append((f"vs parent  gained: {g}   lost: {l}", sub))
        elif c["extra"]:
            lines.append(("   ".join(f"{k} {fmt_value(v)}" for k, v in c["extra"]), sub))
        for t, col in lines[:3]:
            d.text((x + 4, ty), fit(d, t, f_s, W - 8), font=f_s, fill=col)
            ty += int(fs * 1.15)
    G.save(out, dpi=(300, 300))
    return cols, rows


# ---------------------------------------------------------------- main
def main():
    a = parse_args()
    sys.path.insert(0, HERE)
    import render_pose  # same folder; only used to resolve the style
    a._pal, a._sty = render_pose.resolve_style(a.style, a.style_file)
    import mae_io
    stem0 = os.path.splitext(a.out)[0]
    work = stem0 + "_mae"
    if a.pv:
        r = mae_io.split_mae(a.pv, work)
        if not (r["protein"] and r["ligands"]):
            sys.exit(f"{a.pv}: need a receptor entry and ligand entries")
        a.protein = a.protein or r["protein"]
        a.ligands = [r["ligands"]] + a.ligands
    if not a.protein or not a.ligands:
        sys.exit("give --pv, or --protein and --ligands")
    if mae_io.is_mae(a.protein):
        a.protein = mae_io.to_pdb(a.protein, work)
    a.ligands = [mae_io.to_sdf(f, work) if mae_io.is_mae(f) else f for f in a.ligands]
    if a.ref and mae_io.is_mae(a.ref):
        a.ref = mae_io.to_sdf(a.ref, work)
    W, H = (int(x) for x in a.cell.lower().split("x"))
    recs = []
    for f in a.ligands:
        recs += read_sdf_records(f)
    if not recs:
        sys.exit("no SDF records found")
    if not a.value_tag:
        tags = set().union(*(r["tags"].keys() for r in recs))
        pick = mae_io.pick_score_tag(tags)
        if pick:
            a.value_tag = pick[0]
            a.value_label = a.value_label or pick[1]
            if a.sort == "none":
                a.sort = pick[2]
            print(f"[auto] showing {a.value_tag} ({a.value_label}), sorted {a.sort}")
    for i, r in enumerate(recs):
        r["name"] = (r["tags"].get(a.name_tag) if a.name_tag else r["title"]) or f"pose-{i + 1}"
        r["value"] = r["tags"].get(a.value_tag) if a.value_tag else None
        r["extra"] = [(t, r["tags"][t]) for t in a.extra_tags if t in r["tags"]]
    if a.sort != "none":
        if not a.value_tag:
            sys.exit("--sort needs --value-tag")
        missing = [r["name"] for r in recs if as_float(r["value"]) is None]
        if missing:
            print(f"[warn] no numeric {a.value_tag} for: {', '.join(missing[:8])}{' …' if len(missing) > 8 else ''} (put last)")
        sign = 1 if a.sort == "asc" else -1
        recs.sort(key=lambda r: sign * as_float(r["value"]) if as_float(r["value"]) is not None else float("inf"))
    if a.top:
        recs = recs[:a.top]

    stem = os.path.splitext(a.out)[0]
    cdir = stem + "_cells"
    os.makedirs(cdir, exist_ok=True)
    files = []
    for i, r in enumerate(recs):
        fn = os.path.join(cdir, f"cell_{i + 1:03d}.sdf")
        with open(fn, "w") as f:
            f.write(r["text"])
        files.append(fn)

    view_path = stem + "_view.txt"
    if a.view:
        with open(a.view) as src, open(view_path, "w") as dst:
            dst.write(src.read())
    else:
        shared_view(a, files, view_path)

    print(f"rendering {len(files)} cells with {a.jobs} job(s)…", flush=True)
    results = {}
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = [ex.submit(render_cell, a, i, f, f[:-4] + ".png", view_path, W, H, recs[i]["name"], recs[i]["value"])
                for i, f in enumerate(files)]
        for fu in cf.as_completed(futs):
            i, ok, msg = fu.result()
            results[i] = ok
            if not ok:
                print(f"[cell {i + 1} failed]\n{msg}")

    cells = []
    for i, (r, f) in enumerate(zip(recs, files)):
        base = f[:-4]
        cont = read_csv(base + "_contacts.csv")
        hb, pi = short(cont)
        diff = read_csv(base + "_diff.csv")
        gained = sorted({f"{THREE.get(x['resn'], x['resn'])}{x['resi']}" for x in diff if x["status"] == "gained"}, key=_num)
        lost = sorted({f"{THREE.get(x['resn'], x['resn'])}{x['resi']}" for x in diff if x["status"] == "lost"}, key=_num)
        cells.append(dict(name=r["name"], value=r["value"], extra=r["extra"], hb=hb, pi=pi,
                          gained=gained, lost=lost, png=base + ".png" if results.get(i) else None))

    cols, rows = assemble(a, cells, W, H, a.out)
    with open(stem + "_summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        head = ["rank", "name"] + ([a.value_tag] if a.value_tag else []) + ["hbond_residues", "other_contacts"]
        if a.highlight_diff:
            head += ["gained_vs_parent", "lost_vs_parent"]
        head += a.extra_tags + ["cell_png"]
        w.writerow(head)
        for k, (c, r) in enumerate(zip(cells, recs)):
            v = c["value"]
            if as_float(v) is not None and "." in str(v):
                v = f"{as_float(v):.4g}"
            row = [k + 1, c["name"]] + ([v] if a.value_tag else []) + [" ".join(c["hb"]), "; ".join(c["pi"])]
            if a.highlight_diff:
                row += [" ".join(c["gained"]), " ".join(c["lost"])]
            row += [r["tags"].get(t, "") for t in a.extra_tags] + [c["png"] or ""]
            w.writerow(row)
    msg = f"wrote {a.out}  ({len(cells)} cells, {cols}x{rows}); summary {stem}_summary.csv; camera {view_path}"
    if a.html:
        import json
        import render_pose
        common, poses = None, []
        for f in files:
            jf = f[:-4] + "_html.json"
            if not os.path.exists(jf):
                continue
            d = json.load(open(jf))
            common = common or d["common"]
            poses.append(d["pose"])
        if poses:
            common["value_label"] = a.value_label or a.value_tag
            render_pose.write_html(stem + ".html", common, poses, a.title or os.path.basename(stem))
            msg += f"; page {stem}.html ({len(poses)} poses)"
    print(msg)


if __name__ == "__main__":
    main()
