# MWDrop-result-visualizer

Renders pictures of [MWDROP](https://github.com/bio-software/mwdrop) / MobyWat results: the
macromolecule, the **predicted waters (red)**, the **reference waters (blue)** they were
matched to, and the distance between them in Å. Each 1920×1080 picture shows only the waters
on the side facing the camera. The molecule is turned between pictures, so you can pick the
best view.

## Examples

Protein (2O9S):

![2O9S: predicted and reference waters around a protein](examples/2O9S_IDa_030.png)

DNA (4U5M):

![4U5M: predicted and reference waters around DNA](examples/4U5M_IDa_330.png)

## Install

Needs Python 3.11+ (no separate PyMOL installation).

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Use

Give it the MWDROP output folder of one macromolecule:

```bash
.venv/bin/python visualize.py /path/to/output/4U5M
```

| Option | Default | Meaning |
|---|---|---|
| `--list` | `IDa` | MobyWat match list: `IDa`, `IDe`, `POS`, `MER`, or `all` |
| `--count` | `12` | Pictures per list (1–30), spread over 360° |
| `--out` | `<path>/renders` | Output folder |
| `--no-caption` | off | Leave out the legend and result line at the bottom |

Output goes to `<out>/<list>/`: `4U5M_IDa_030.png` is the view at 30°, and `pairs.csv` lists the
pairs shown in each picture. Running again replaces the earlier pictures of that list.

If the folder holds several MWDROP runs, the newest is used. Pass the folder of a specific run
to choose another.

## What is shown

- Only pairs MobyWat counts as matches (`x` in the `.lst` file): distance below 1.5 Å and
  reference B-factor below 30.
- A pair is drawn only if both waters are in the near half of the molecule and not hidden. The
  caption says how many of the matched pairs are visible. "Hidden" depends on the molecule:
  - protein only, or DNA/RNA only: any atom in front of the water, drawn or not, hides it;
  - protein together with DNA/RNA: only the drawn cartoon hides it. This shows more waters, so
    the labels are smaller.
- The macromolecule is a pale lavender cartoon. Labels are the distances in Å, rounded to one
  decimal; `pairs.csv` has three. A thin line marks the pair where a label could be misread.
- Other predictions, unmatched reference waters, ligands and ions are not drawn.

## Test

```bash
.venv/bin/python -m pytest
```
