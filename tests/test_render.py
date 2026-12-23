import csv
import shutil
from pathlib import Path

import numpy as np
import pymol2
from PIL import Image

import render as r
from mobywat_files import Pair, load_result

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


def test_cartoon_covers_waters():
    """Complexes: only what the drawn cartoon hides is dropped, not what atoms would hide."""
    def pair(x, y, z):
        return Pair(1, 1, 10.0, 0.5, (x, y, z), (x + 0.5, y, z))

    with pymol2.PyMOL() as session:
        cmd = session.cmd
        cmd.fab("A" * 30, "mol", ss=1)
        assert not r.is_complex(cmd)
        coords = cmd.get_coords("mol")
        camera = r.Camera(coords, np.empty((0, 3)))
        # Waters in front of, behind and beside the helix, given in camera space.
        places = [(0, 0, 9), (6, 0, -9), (0, 9, 0)]
        pairs = [pair(*(camera.center + np.array(p) @ camera.axes)) for p in places]
        r.style_scene(cmd, pairs, 0.4)
        cmd.set("cartoon_loop_radius", 3)  # a solid tube without gaps
        cmd.set_view(camera.pymol_view(0))
        names = [f"pred{i}" for i in range(3)]
        cmd.disable("ref*")
        covered = r.water_pixels(cmd, names)
        cmd.disable("mol")
        alone = r.water_pixels(cmd, names)
        assert alone.min() > 0.9 * np.pi * (0.4 * camera.scale / 2) ** 2
        assert covered[0] == alone[0] and covered[2] == alone[2]
        cmd.enable("mol")
        cmd.enable("ref*")
        assert r.not_behind_cartoon(cmd, [0, 1, 2]) == [0, 2]
