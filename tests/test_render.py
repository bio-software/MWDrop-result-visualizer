import csv
import shutil
from pathlib import Path

import numpy as np
import pymol2
from PIL import Image

import render as r
from mobywat_files import load_result

DATA = Path(__file__).parent / "data" / "4U5M"


def test_visibility():
    atoms, radii = np.array([[0.0, 0.0, 5.0]]), np.array([1.7])
    assert not r.is_visible((0, 0, 1), atoms, radii)    # covered by the atom
    assert r.is_visible((0, 0, 8), atoms, radii)        # in front of it
    assert r.is_visible((3, 0, 1), atoms, radii)        # beside it
    assert not r.is_visible((3, 0, -1), atoms, radii)   # far half


def test_labels_do_not_overlap():
    boxes = r.place_labels([(500, 500), (510, 505), (505, 520)], [(80, 28)] * 3, [])
    assert all(r.overlap(a, b) == 0 for i, a in enumerate(boxes) for b in boxes[:i])


def test_projection_matches_pymol(tmp_path):
    """A sphere rendered by PyMOL must appear where to_pixels() says."""
    rng = np.random.default_rng(1)
    camera = r.Camera(rng.normal(size=(200, 3)) * [12, 6, 4] + [30, -20, 10], np.empty((0, 3)))
    point = camera.center + [4.0, 3.0, -2.0]
    with pymol2.PyMOL() as session:
        cmd = session.cmd
        cmd.set("orthoscopic", 1)
        cmd.set("depth_cue", 0)
        cmd.bg_color("white")
        cmd.pseudoatom("p", pos=list(point), vdw=0.5, color="red")
        cmd.hide("everything")
        cmd.show("spheres", "p")
        for angle in (0, 70):
            cmd.set_view(camera.pymol_view(angle))
            file = tmp_path / f"{angle}.png"
            cmd.png(str(file), width=r.WIDTH, height=r.HEIGHT, ray=1)
            pixels = np.asarray(Image.open(file).convert("RGB")).astype(int)
            rows, cols = np.nonzero(pixels[..., 1] < 200)
            expected = camera.to_pixels(camera.to_camera([point], angle))[0]
            assert np.allclose([cols.mean(), rows.mean()], expected, atol=2)
            assert np.isclose(np.ptp(cols) + 1, 2 * 0.5 * camera.scale, atol=3)


def test_render_end_to_end(tmp_path):
    run = shutil.copytree(DATA, tmp_path / "4U5M")
    stale = tmp_path / "out/IDa/4U5M_IDa_090.png"
    stale.parent.mkdir(parents=True)
    stale.touch()
    images = list(r.render(load_result(run, "IDa"), tmp_path / "out", 2))
    assert [f.name for f, _ in images] == ["4U5M_IDa_000.png", "4U5M_IDa_180.png"]
    assert all(Image.open(f).size == (1920, 1080) for f, _ in images)
    assert not stale.exists()
    with open(tmp_path / "out/IDa/pairs.csv") as handle:
        assert len(list(csv.DictReader(handle))) == sum(n for _, n in images)
