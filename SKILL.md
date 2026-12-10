---
name: cadd-binding-figure
description: Make 3D ligand–protein binding-site figures with PyMOL for CADD work — binding modes, new-vs-parent overlays with changed atoms and gained/lost interactions, same-view grids of docked poses or an analog series, target-vs-off-target selectivity views, and one-slide 2D+3D design cards; reads PDB/SDF and Maestro/Glide files, interactions via PLIP. Use whenever someone wants a picture of how molecules sit in a pocket, a docking pose image or grid, a design overlay or card, or a selectivity figure.
---

# CADD 3D binding-site figures

Three scripts in `scripts/` do the work. Use them instead of writing PyMOL code from scratch; only drop to
custom PyMOL when a request is outside the flags, and then start from the `.pse` they save.

| figure | script | key flags |
|---|---|---|
| one binding mode (crystal, docked, FEP pose) | `render_pose.py` | `--complex` or `--protein --ligand` |
| **new vs parent** — what changed, what it gained/lost | `render_pose.py` | `--ref parent.sdf --highlight-diff` |
| **many poses / an analog series, same camera** | `grid_poses.py` | `--ligands x.sdf --value-tag ...` |
| **selectivity** — target vs off-target pocket | `render_pose.py` | `--offtarget off.pdb` |
| **design card** — 3D + annotated 2D + data + rationale/feedback/result, one slide per compound | `design_card.py` | `--batch series.sdf --data-tags ...` |

All three take PDB/CIF/SDF/MOL2 and Maestro files (`.mae`, `.maegz`, Glide `*_pv.maegz` via `--pv`).

Each script ray-traces the PNG and then draws residue labels, captions and legends on top, so labels never
hide behind sticks.

## Setup (once per environment)

```bash
pip install pymol-open-source-whl rdkit numpy pillow matplotlib plip openbabel-wheel
# add --break-system-packages in the cloud workspace
python3 -c "from pymol import cmd; print(cmd.get_version()[0])"
```
RDKit is needed for `--highlight-diff`, Maestro files and design cards; PLIP + OpenBabel for the full
interaction set (without them the built-in H-bond + π detection is used). If you write your own script that
imports both, import RDKit **before** PLIP — the other order segfaults (clashing native libraries). With Schrödinger/conda PyMOL instead of the wheel:
`pymol -cq render_pose.py -- --complex x.pdb -o fig.png`.

Getting structures: `curl -O https://files.rcsb.org/download/<ID>.pdb` when RCSB is reachable (it is when
the person has allowed files.rcsb.org); otherwise ask for the files.

**Crystal ligands from PDB files** have no bond orders or hydrogens. With `--complex`, the ligand's ideal
structure is fetched from the RCSB Chemical Component Dictionary (cached in `~/.cache/cadd_figure/ccd`) and
used as a template — crystal coordinates and atom names stay. This matters: without it PLIP can miss donors
(e.g. the pyrrole NH → Glu957 hinge H-bond of tofacitinib in 3EYG). It prints `[ccd] ...`; when the
template does not match (partial density, a non-CCD name like LIG) the ligand is kept as read. `--no-ccd`
turns it off. Prefer SDF/MOL2 for ligands — bond orders matter for ring detection,
H-bond typing and the MCS in diff mode. All ligands, parents and off-targets must be in (or superposable to)
the same protein frame; docking output and co-crystal files already are.

## 1. Single binding mode — `render_pose.py`

```bash
render_pose.py --complex 4hjo.pdb -o fig.png                       # ligand auto-picked
render_pose.py --complex x.pdb --ligand-sel "resn ERL and chain A" -o fig.png
render_pose.py --protein rec.pdb --ligand poses.sdf --pose 3 -o fig.png
render_pose.py ... --ref xtal_lig.sdf                              # plain overlay (e.g. crystal vs docked)
```

Camera: by default the script starts from PyMOL `orient`, tries 60 turns (y full circle × x ±60°) and keeps
the view where the ligand is least hidden by side chains/cartoon, its rings face the camera, and contact
residues are not behind the ligand; it prints `[view] picked turn ... ligand hidden x% (plain orient: y%)`.
The near clipping plane is then put 3 Å in front of the ligand (1 Å with `--surface`), so N-lobe/loops in
front of a kinase hinge binder are cut away. `--turn` or `--view` override this; `--no-smart-view` keeps
plain orient. `--protein-sel "chain A+B+C+D"` keeps one copy of an assembly.

Look/camera flags:
- `--labels contacts|all|none` (default contacts = residues with a drawn interaction)
- `--surface` cut-away pocket surface (everything in front of the ligand clipped, only contact residues as sticks)
- `--color-by-chain` soft colour per chain (chains touching the ligand get the most distinct colours; labels take
  the chain colour; legend names each chain from the PDB COMPND records) — ternary complexes, dimer interfaces
- `--show-waters` waters bridging ligand and protein
- `--caption "cmpd 12   IC50 3 nM"` top-left caption, repeatable for more lines
- `--style clean|paper|slide|dark|maestro|focus`, `--style-file my.json` (see Styles below)
- `--lig-color "#F4A261"`, `--ref-color`, `--hl-color`
- `--turn y:30,x:-15` rotate after the automatic orient; `--zoom-buffer 8` shows more pocket (default 5 Å)
- `--view fig_view.txt` reuse an exact camera (every run writes one)
- `--outline` black outlines (~3× slower), `--transparent` background
- `--html` interactive page (see below), `--movie rock|spin` rotating GIF/MP4 (see below)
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
- Contact residues are never faded; the off-target cartoon is hidden unless `--offtarget-cartoon`.

## Rotating GIF / MP4 — `--movie rock|spin`

```bash
render_pose.py --complex 3EYG.pdb --movie rock -o jak1.png                 # ±30° rock, 48 frames, GIF + MP4
render_pose.py ... --movie spin --movie-frames 72 --movie-size 960x720     # full turn
```
Starts from the final still view (smart camera, clip). Every frame is re-clipped in front of the ligand;
labels are re-placed each frame but kept close to where they were (no jumping); caption/legend stay.
Frames ray-trace in parallel (`--jobs`, default = cores). Rock (48 frames, 960×720) ≈ 1 min on 2 cores,
spin (72) ≈ 2–3 min; `--no-ray` for a draft. `--movie-format gif|mp4|gif,mp4`, `--movie-fps`,
`--movie-angle`, `--gif-width` (default 720, keeps GIFs ~2–5 MB; MP4 is ~10× smaller — prefer it for
slides). Rock reads better in talks; spin views edge-on get crowded.

## Interactive page — `--html`

`render_pose.py ... --html` writes `<out>.html` (3Dmol.js from cdnjs, data embedded, ~0.5–1 MB): opens in
the same orientation as the PNG with the same front clip, and has toggles for clip, cartoon, pocket,
surface, labels, parent/reference, off-target, each interaction type (hydrophobic off by default), dark
mode, reset view and Save PNG; a side table lists the contacts (click a row to center on it), the diff
note, and the target/off-target residue table. `grid_poses.py ... --html` writes ONE page for all cells
with a pose switcher (dropdown, ‹ ›, arrow keys) showing name + score. Good for sending to med chem:
they can turn it themselves. Publish it as an artifact or send the file.

## Maestro / Glide input

```bash
render_pose.py --pv glide_pv.maegz --pose 3 -o pose3.png        # receptor = protein entry, poses = the rest
grid_poses.py  --pv glide_pv.maegz --top 12 -o top12.png         # docking score picked up and sorted automatically
render_pose.py --protein prepped.mae --ligand ligs.maegz --ref xtal.mae ...
```
Read with RDKit's MaeMolSupplier (no Schrödinger needed). Entries are split into protein (mostly amino-acid
residues) and ligands; every Maestro property becomes an SD tag. When no `--value-tag` is given, the grid
uses the first of `r_i_docking_score`, `r_i_glide_gscore`, `r_glide_emodel`, FEP ΔG tags, Vina
`minimizedAffinity`, GNINA `CNNaffinity`/`CNNscore` and sorts best-first. Converted files land in `<out>_mae/`.

## Interactions — `--interactions auto|plip|builtin`

`auto` (default) uses PLIP when installed: H-bonds, salt bridges, halogen bonds, π-stacking, cation–π, water
bridges, metal coordination and hydrophobic contacts, each with its own dash colour (orange, blue, sky,
green, vermillion, light blue, brown, grey). Hydrophobic contacts go to the CSV but are drawn/labelled only
with `--show-hydrophobic`. `builtin` is the PyMOL-only H-bond + π detection (no extra installs).
The two differ: PLIP's π-stacking also requires a small ring offset, so it reports fewer T-shaped
contacts; it does find salt bridges the built-in mode misses. Say which backend was used when reporting
(the run prints it). In diff mode the legend also lists residues within 4 Å of the new atoms
("solvent-exposed" when none), and those residues get magenta labels.

## 5. Design cards — `design_card.py`

One 16:9 slide per compound — a MolBook row: name + data chips on top, the 3D binding mode left, the 2D
structure right with contact atoms coloured by interaction type and labelled with the residue (and changed
atoms vs the parent in magenta, depiction aligned to the parent so a series reads consistently), the
interaction list, then Design rationale / Med chem feedback / Result, and the SMILES at the bottom.

```bash
design_card.py --protein rec.pdb --ligand cmpd12.sdf --ref parent.sdf --highlight-diff \
    --name "cmpd-12" --data "IC50=35 nM" --data "LE=0.38" --rationale "..." --feedback "..." --result "..." -o card.png
design_card.py --protein rec.pdb --batch series.sdf --ref parent.sdf --highlight-diff \
    --data-tags "IC50_nM:IC50 (nM)" LE --project "JAK1 · C-4 series" --style dark -o cards/series.png
```
Batch reads text from SD tags (`rationale`, `feedback`, `result` by default; change with `--rationale-tag`
etc.) and writes one PNG per record plus a combined `series.pdf`. `--style` styles the whole card;
`--render-args` passes 3D flags through. ~20 s per card. Long text is cut with "…" — keep each block to a
couple of sentences. If the person wants these in a deck, the PNGs drop straight onto slides.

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

## Validated on real structures

1M17 (EGFR–erlotinib: Met769 hinge H-bond), 3EYG vs 3FUP (JAK1/JAK2–tofacitinib: Glu957/Leu959 hinge,
4/23 pocket residues differ incl. Phe958/Tyr931), 5T35 (VHL–MZ1–BRD4-BD2: Asn433 and Tyr390 water bridge on
BRD4, Ser111/His115 and Tyr98 on VHL), plus Glide-style `.maegz` round trips.

## Workflow

1. Pick the figure type from the table above; don't ask when the request already says.
2. Draft small (`--width 1200 --height 900` or `--no-ray`; grids with `--no-ray`). **Open the PNG and look**:
   ligand fully visible, H-bond partners on screen, labels next to the right residues, legend not covering
   anything important. Fix the angle with `--turn` (20–40° steps) or `--zoom-buffer`.
3. Sanity-check the CSVs before stating results. PLIP decides charges and protonation itself; the built-in
   mode uses PyMOL donor/acceptor typing + angle check (3.5 Å) and planar ring centroids (parallel ≤ 5.5 Å
   & ≤ 30°, T-shaped ≤ 6.0 Å & ≥ 60°). Protonation, tautomers and missing hydrogens change what is found —
   flag unprepared inputs.
4. Final render, deliver the PNG (+ PSE / CSV / HTML when useful), and give the findings as a short list
   (gained/lost, differing residues, clashes).

For a series of separate figures: render the reference first, then pass its `_view.txt` with `--view`.

## Not covered yet

Growth vectors / empty-pocket maps, property-coloured surfaces and ternary-complex-specific views (Lys
accessibility, PPI interface) are other figure types — not in this skill yet.
Without PLIP installed, salt bridges, halogen bonds, cation–π, metals and hydrophobics are not detected.

## Default look (`clean`)

Light grey-blue semi-transparent cartoon, grey pocket carbons, teal ligand carbons, orange dashed H-bonds,
green dashed π contacts, magenta for changed atoms, purple for off-target, red for clashes, haloed
sans-serif labels with leader lines, orthoscopic camera, light fog, nonpolar H hidden. Okabe-Ito-based,
colour-blind safe. Presets live in `STYLE_PRESETS` in `render_pose.py`; prefer a style file over editing them.
