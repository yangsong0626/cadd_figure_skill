# cadd-binding-figure

3D ligand–protein binding-site figures for CADD work, built on PyMOL. Packaged as a Claude skill
(`SKILL.md` + `scripts/`), but the scripts run fine on their own.

| figure | command |
|---|---|
| binding mode (crystal / docked / FEP pose) | `scripts/render_pose.py --protein rec.pdb --ligand poses.sdf -o fig.png` |
| new vs parent: changed atoms highlighted, gained/lost interactions | `... --ref parent.sdf --highlight-diff` |
| many poses or an analog series, same camera, values under each cell | `scripts/grid_poses.py --protein rec.pdb --ligands series.sdf --value-tag IC50_nM --sort asc` |
| selectivity: target vs off-target pocket, differing residues and clashes | `... --offtarget offtarget.pdb` |
| one-slide design card: 3D + annotated 2D + data + rationale/feedback/result | `scripts/design_card.py --protein rec.pdb --batch series.sdf --data-tags IC50_nM` |

Reads PDB/CIF/SDF/MOL2 and Schrödinger Maestro files (`.mae`, `.maegz`, Glide pose viewer via `--pv`) —
no Schrödinger license needed. Interactions come from PLIP when installed (H-bonds, salt bridges, halogen
bonds, π-stacking, cation–π, water bridges, metals, hydrophobics), otherwise from a built-in H-bond + π check.

Looks: `--style clean|paper|slide|dark|maestro|focus`, or `--style-file my.json` to override any colour or
size on top of a preset (see `styles/example_lab.json`).

`--movie rock|spin` adds a rotating GIF/MP4; `--html` adds a self-contained interactive 3Dmol.js page
(toggles for clip/cartoon/pocket/surface/labels/interaction types, dark mode, Save PNG; `grid_poses.py --html`
gives one page with a pose switcher).

![rock](examples/jak1_rock.gif)

Every run also writes a PyMOL session (`.pse`), the camera (`_view.txt`) and CSVs of the interactions.
See `SKILL.md` for all flags and the workflow.

## Install

```bash
pip install pymol-open-source-whl rdkit numpy pillow matplotlib plip openbabel-wheel
```
PLIP/OpenBabel are optional (full interaction set). RDKit is needed for diffs, Maestro files and cards. Schrödinger/conda PyMOL also works:
`pymol -cq scripts/render_pose.py -- --complex x.pdb -o fig.png`.

## Examples on real structures (RCSB PDB)

| | |
|---|---|
| ![EGFR erlotinib](examples/real_egfr_erlotinib_1M17.png) EGFR–erlotinib (1M17): Met769 hinge H-bond | ![JAK1 vs JAK2](examples/real_jak1_vs_jak2_tofacitinib.png) tofacitinib, JAK1 (3EYG) vs JAK2 (3FUP) |
| ![MZ1 ternary](examples/real_ternary_MZ1_5T35.png) VHL–MZ1–BRD4-BD2 ternary complex (5T35) | ![design card](examples/real_design_card_erlotinib.png) design card |

Crystal ligands get bond orders and hydrogens from the RCSB Chemical Component Dictionary, and the camera
searches for the least occluded view with the rings facing you (front of the protein clipped away).

## Examples on synthetic test data

Rendered from ProLIF's bundled docking test system; the analogs, scores, IC50s and the mutated
"off-target" are synthetic test data.

| | |
|---|---|
| ![binding mode](examples/binding_mode.png) | ![surface cut-away](examples/surface_cutaway.png) |
| ![new vs parent](examples/new_vs_parent.png) | ![selectivity](examples/selectivity.png) |

![series grid](examples/series_grid.png)

Design card (dark style):

![design card](examples/design_card.png)

Style presets (clean, paper, slide / dark, maestro, focus):

![style presets](examples/style_presets.png)

## Limits

Without PLIP only H-bonds and π-stacking are detected. Selectivity
uses a rigid superposition, so a clash means "this conformation would bump", not "cannot bind".

## License

MIT — see `LICENSE`.
