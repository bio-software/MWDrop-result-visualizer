# CLAUDE.md

Guidance for Claude Code when working in this repository.

## Goal

Make MWDROP (MobyWat) output easy to understand: render the macromolecule with predicted waters
(red), the reference waters they match (blue) and the distance in Å, from several angles at
1920×1080, so the user can pick the best-looking picture. Readability comes first: no clutter,
and nothing that is hidden behind the molecule. See `README.md` for usage.

## Commands

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python visualize.py <MWDROP output folder> [--list IDa|IDe|POS|MER|all] [--count N] [--out DIR]
.venv/bin/python -m pytest
```

## Code

- `visualize.py`: command line.
- `mobywat_files.py`: finds the run, parses and checks its files. Never writes.
- `render.py`: camera, visibility test, PyMOL scene, labels and caption. PyMOL ray-traces the
  picture; Pillow then draws the labels at positions computed by `Camera.to_pixels()`, which must
  stay in step with `Camera.pymol_view()` (covered by `test_projection_matches_pymol`).

Visibility has two modes, both limited to the near half (the user chose this split): `is_visible()`
hides waters behind any atom (protein only or nucleic acid only); `not_behind_cartoon()` hides only
those the drawn cartoon covers, measured from rendered pixels (protein + nucleic acid complexes).

## MobyWat files (in the last iteration's folder, e.g. `<ID>_l5_int0_fin0.1/5/`)

- `O_system_mt<LIST>.lst`: matches. Only rows with `x` in the last column count. MobyWat uses each
  reference water once, with B-factor < 30 and distance < 1.5 Å (its default limits).
- `O_system_pr<LIST>.pdb`: predictions; `Water(pl)#` is the position in this file.
- `O_system_refw.pdb`: reference waters. Look them up by `Ref.atom#` + `Ref.res.#`. **Do not use
  `Ref.#`**: it points at the wrong water in some runs (e.g. 113D).
- `O_system_reft.pdb`: the reference macromolecule, used if no original PDB is found.
- `<ID>_original.pdb` in a parent folder: the original PDB. All of these share one coordinate frame.
- The loader recomputes every distance and stops if it differs from the `.lst`. Keep that check.

## Rules

- Never change or delete existing MWDROP files. Only the `renders/` folder may be written there.
- Red = predicted, blue = reference. Do not use these colours for anything else.
- Style follows a reference figure from the user: cartoon in one pale lavender colour, small red and
  navy spheres, plain black labels with one decimal and no unit, white background. No surface
  around the molecule and no line between the two waters of a pair.
- Always look at rendered pictures after changing `render.py`; try a small case (4U5M) and a large
  complex (2CV5).
- Git: short commit messages; never mention Claude as co-author.
