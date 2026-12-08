---
name: cadd-binding-figure
description: Make 3D ligand–protein binding-site figures with PyMOL for CADD work — single binding modes, new-vs-parent overlays with the changed atoms highlighted and gained/lost interactions, same-view contact sheets of many docked poses or an analog series, and target-vs-off-target selectivity views. Use whenever someone wants a picture of how molecules sit in a pocket, a docking pose image or grid, a design overlay, or a selectivity figure.
---

# CADD 3D binding-site figures

Two scripts in `scripts/` do the work. Use them instead of writing PyMOL code from scratch; only drop to
custom PyMOL when a request is outside the flags, and then start from the `.pse` they save.

| figure | script | key flags |
|---|---|---|
| one binding mode (crystal, docked, FEP pose) | `render_pose.py` | `--complex` or `--protein --ligand` |
| **new vs parent** — what changed, what it gained/lost | `render_pose.py` | `--ref parent.sdf --highlight-diff` |
| **many poses / an analog series, same camera** | `grid_poses.py` | `--ligands x.sdf --value-tag ...` |
| **selectivity** — target vs off-target pocket | `render_pose.py` | `--offtarget off.pdb` |

Each script ray-traces the PNG and then draws residue labels, captions and legends on top, so labels never
hide behind sticks.

## Setup (once per environment)

```bash
pip install pymol-open-source-whl rdkit numpy pillow matplotlib   # add --break-system-packages in the cloud workspace
python3 -c "from pymol import cmd; print(cmd.get_version()[0])"
```
RDKit is only needed for `--highlight-diff`. With Schrödinger/conda PyMOL instead of the wheel:
`pymol -cq render_pose.py -- --complex x.pdb -o fig.png`.

Getting structures: the cloud workspace usually cannot reach RCSB. Ask the person to attach files, or work on
their computer if it is connected. Prefer SDF/MOL2 for ligands — bond orders matter for ring detection,
H-bond typing and the MCS in diff mode. All ligands, parents and off-targets must be in (or superposable to)
the same protein frame; docking output and co-crystal files already are.

## 1. Single binding mode — `render_pose.py`

```bash
render_pose.py --complex 4hjo.pdb -o fig.png                       # ligand auto-picked
render_pose.py --complex x.pdb --ligand-sel "resn ERL and chain A" -o fig.png
render_pose.py --protein rec.pdb --ligand poses.sdf --pose 3 -o fig.png
render_pose.py ... --ref xtal_lig.sdf                              # plain overlay (e.g. crystal vs docked)
```

Look/camera flags:
- `--labels contacts|all|none` (default contacts = residues with a drawn interaction)
- `--surface` cut-away pocket surface (everything in front of the ligand clipped, only contact residues as sticks)
- `--color-by-chain` soft colour per chain — ternary complexes (E3 vs target), dimer interfaces
- `--show-waters` waters bridging ligand and protein
- `--caption "cmpd 12   IC50 3 nM"` top-left caption, repeatable for more lines
- `--style clean|paper|slide|dark|maestro|focus`, `--style-file my.json` (see Styles below)
- `--lig-color "#F4A261"`, `--ref-color`, `--hl-color`
- `--turn y:30,x:-15` rotate after the automatic orient; `--zoom-buffer 8` shows more pocket (default 5 Å)
- `--view fig_view.txt` reuse an exact camera (every run writes one)
- `--outline` black outlines (~3× slower), `--transparent` background, `--html` interactive 3Dmol.js page
- `--width/--height/--dpi` default 2000×1500 @300; `--no-ray` fast draft

## 2. New vs parent — `--highlight-diff`

```bash
render_pose.py --protein rec.pdb --ligand new.sdf --ref parent.sdf --highlight-diff \
    --caption "cmpd-2  IC50 35 nM (parent 120 nM)" -o diff.png
```
- RDKit MCS (elements, any bond order, complete rings) between new and parent. Atoms of the new compound
  outside the MCS get magenta carbons and a soft glow; the parent is drawn thin and grey; atoms only the
  parent has stay coral.
- Contacts are computed for both. Interactions only the parent made are drawn as grey dashes and their
  residues get grey labels. A legend (bottom-left) lists added/removed atoms, gained and lost residues, and
  warns when the common core moved > 1 Å (pose flip — the comparison then means something else).
- Also works for the same compound in two poses (docked vs crystal): "changed atoms: none" + core RMSD.
- Extra outputs: `_diff.csv` (gained / lost / kept with distances); `_contacts.csv` gets an
  `on_changed_part` column.

## 3. Contact sheet — `grid_poses.py`

```bash
grid_poses.py --protein rec.pdb --ligands docked.sdf --value-tag r_i_docking_score --value-label score \
    --sort asc --top 12 --cols 4 -o grid.png
grid_poses.py --protein rec.pdb --ligands series.sdf --ref parent.sdf --highlight-diff \
    --value-tag IC50_nM --value-label "IC50 (nM)" --sort asc --title "C-6 series" -o series.png
```
- Every SDF record is one cell (several files are concatenated). Name from the title line or `--name-tag`.
- One camera for all cells, fitted to the union of the poses (or `--view` from an earlier figure).
- Under each cell: name + value, H-bond residues, π residues, and gained/lost vs the parent with
  `--highlight-diff` (or `--extra-tags` values otherwise). Rank badge top-left.
- `--cell 900x675`, `--jobs N` (parallel renders), `--render-args "--surface"` passes look flags through,
  `--no-ray` for a fast draft, `--zoom-buffer` (default 1 Å around the union).
- Outputs: `grid.png`, `grid_summary.csv`, `grid_view.txt`, `grid_cells/` (per-cell png/pse/csv).
- Speed: ~5–10 s per 900×675 cell per core with ray tracing.

## 4. Selectivity — `--offtarget`

```bash
render_pose.py --protein target.pdb --ligand lig.sdf --offtarget offtarget.pdb \
    --target-name JAK1 --offtarget-name JAK2 -o sel.png
```
- Superposes the off-target (sequence `align`, falls back to `super`), then refines with `pair_fit` on Cα
  atoms that sit on top of each other within 10 Å of the ligand. Pocket residues are paired by Cα distance
  ≤ 2 Å — robust to different numbering and multi-chain pockets.
- Residues that differ are drawn in both proteins (off-target carbons purple) and labelled `D129/N141`
  (or `T790M` when the numbering matches); identical residues are faded. Off-target heavy atoms < 2.2 Å
  from the ligand are red and labelled "clash". A legend gives "n/N pocket residues differ".
- `_selectivity.csv`: every pocket residue, its off-target partner (or gap), identical?, distance to ligand,
  clash distance. The off-target is a rigid superposition — a clash means "this conformation would bump",
  not "cannot bind"; say that when reporting.
- Use an off-target structure in a comparable state (same DFG/αC state for kinases, holo if possible).

## Styles — `--style` / `--style-file`

Both scripts take `--style <preset>` (`render_pose.py --list-styles` prints them):

| preset | for |
|---|---|
| `clean` (default) | general use: light cartoon, teal ligand, no outlines |
| `paper` | journal figures: outlines, thinner sticks, smaller labels, no fog |
| `slide` | talks: thick sticks, big labels, stronger colours |
| `dark` | black slide templates: dark background, light text and halos |
| `maestro` | Maestro-like: green ligand, grey ribbon, yellow H-bonds, blue π |
| `focus` | everything grey except the ligand and its interactions |

`--style-file my.json` overrides any key on top of a preset — keep one per group or journal:
```json
{"base": "paper", "lig_c": "#F4A261", "hbond": "#1D4ED8", "label_size": 14}
```
Colour keys: `lig_c ref_c res_c cartoon hbond pi surface label hl parent_c lost off_cartoon off_c clash`.
Render keys: `bg outline outline_gain ambient direct reflect specular fog fog_start cartoon_transparency
res_radius lig_radius ref_radius dash_radius dash_gap dash_length label_size halo text legend_text leader
fade_c surface_transparency res_hetero` (a colour for `res_hetero` greys out residue heteroatoms).
`styles/example_lab.json` is a starting point. Explicit flags (`--lig-color`, `--label-size`, `--outline`)
win over the style. In `grid_poses.py` the style also sets the sheet background and caption colours.

When someone asks for "a different look", "make it darker", "for a poster/paper/slides", pick the preset;
when they describe their own colours, write a style file so later figures match.

## Workflow

1. Pick the figure type from the table above; don't ask when the request already says.
2. Draft small (`--width 1200 --height 900` or `--no-ray`; grids with `--no-ray`). **Open the PNG and look**:
   ligand fully visible, H-bond partners on screen, labels next to the right residues, legend not covering
   anything important. Fix the angle with `--turn` (20–40° steps) or `--zoom-buffer`.
3. Sanity-check the CSVs before stating results. H-bonds: PyMOL donor/acceptor typing + angle check,
   3.5 Å; π: planar ring centroids (parallel ≤ 5.5 Å & ≤ 30°, T-shaped ≤ 6.0 Å & ≥ 60°), closest one per
   residue. Protonation, tautomers and missing hydrogens change what is found — flag unprepared inputs.
4. Final render, deliver the PNG (+ PSE / CSV / HTML when useful), and give the findings as a short list
   (gained/lost, differing residues, clashes).

For a series of separate figures: render the reference first, then pass its `_view.txt` with `--view`.

## Not covered (annotate by hand or use PLIP)

Salt bridges, halogen bonds, cation–π, metal coordination and hydrophobic contacts are not detected.
Growth vectors / empty-pocket maps, property-coloured surfaces and 2D interaction diagrams are other
figure types — not in this skill yet.

## Default look (`clean`)

Light grey-blue semi-transparent cartoon, grey pocket carbons, teal ligand carbons, orange dashed H-bonds,
green dashed π contacts, magenta for changed atoms, purple for off-target, red for clashes, haloed
sans-serif labels with leader lines, orthoscopic camera, light fog, nonpolar H hidden. Okabe-Ito-based,
colour-blind safe. Presets live in `STYLE_PRESETS` in `render_pose.py`; prefer a style file over editing them.
