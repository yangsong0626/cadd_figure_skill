# cadd-binding-figure

3D ligand–protein binding-site figures for CADD work, built on PyMOL. Packaged as a Claude skill
(`SKILL.md` + `scripts/`), but the scripts run fine on their own.

| figure | command |
|---|---|
| binding mode (crystal / docked / FEP pose) | `scripts/render_pose.py --protein rec.pdb --ligand poses.sdf -o fig.png` |
| new vs parent: changed atoms highlighted, gained/lost interactions | `... --ref parent.sdf --highlight-diff` |
| many poses or an analog series, same camera, values under each cell | `scripts/grid_poses.py --protein rec.pdb --ligands series.sdf --value-tag IC50_nM --sort asc` |
| selectivity: target vs off-target pocket, differing residues and clashes | `... --offtarget offtarget.pdb` |

Looks: `--style clean|paper|slide|dark|maestro|focus`, or `--style-file my.json` to override any colour or
size on top of a preset (see `styles/example_lab.json`).

Every run also writes a PyMOL session (`.pse`), the camera (`_view.txt`) and CSVs of the interactions.
See `SKILL.md` for all flags and the workflow.

## Install

```bash
pip install pymol-open-source-whl rdkit numpy pillow matplotlib
```
RDKit is only needed for `--highlight-diff`. Schrödinger/conda PyMOL also works:
`pymol -cq scripts/render_pose.py -- --complex x.pdb -o fig.png`.

## Examples

Rendered from ProLIF's bundled docking test system; the analogs, scores, IC50s and the mutated
"off-target" are synthetic test data.

| | |
|---|---|
| ![binding mode](examples/binding_mode.png) | ![surface cut-away](examples/surface_cutaway.png) |
| ![new vs parent](examples/new_vs_parent.png) | ![selectivity](examples/selectivity.png) |

![series grid](examples/series_grid.png)

Style presets (clean, paper, slide / dark, maestro, focus):

![style presets](examples/style_presets.png)

## Limits

Detects H-bonds and π-stacking only (no salt bridges, halogen bonds, cation–π, metals). Selectivity
uses a rigid superposition, so a clash means "this conformation would bump", not "cannot bind".

## License

MIT — see `LICENSE`.
