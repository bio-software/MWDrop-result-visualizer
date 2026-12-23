"""Render matched waters on a macromolecule, one picture per camera angle.

Camera space: x right, y up, z towards the viewer, origin at the molecule's centre.
"""
import csv
import math
import tempfile
from pathlib import Path

import numpy as np
import pymol2
from PIL import Image, ImageDraw, ImageFont

WIDTH, HEIGHT = 1920, 1080
CAPTION_HEIGHT = 70       # px strip at the bottom, kept free of the molecule
MARGIN = 40               # px around the molecule
FIELD_OF_VIEW = 20.0      # degrees; only sets the scale, the camera is orthographic
WATER_RADIUS = 0.40       # A
MIN_WATER_RADIUS_PX = 9   # keeps waters visible on large complexes
LABEL_SIZE = 38
COMPLEX_LABEL_SIZE = 26   # complexes show more waters
RED, BLUE = (235, 62, 55), (48, 58, 155)
DARK = (30, 30, 30)
MIN_UNCOVERED = 0.5       # share of a water that the cartoon must leave visible (complexes)
LAVENDER = (184, 184, 229)  # macromolecule


# --- geometry -----------------------------------------------------------------

def principal_axes(coords):
    """Rotation matrix that puts the longest axis of the molecule on x."""
    _, _, axes = np.linalg.svd(coords - coords.mean(axis=0), full_matrices=False)
    if np.linalg.det(axes) < 0:
        axes[2] *= -1
    return axes


def rotation_x(degrees):
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def is_visible(water, atoms, radii):
    """True if `water` (camera space) is in the near half and no atom covers it."""
    if water[2] < 0:
        return False
    nearer = atoms[:, 2] > water[2]
    offset = np.hypot(atoms[nearer, 0] - water[0], atoms[nearer, 1] - water[1])
    return not np.any(offset < radii[nearer])


class Camera:
    """Fixed zoom that fits the molecule at every rotation about its long axis."""

    def __init__(self, coords, extra):
        self.axes = principal_axes(coords)
        turned = coords @ self.axes.T
        self.center = self.axes.T @ ((turned.min(axis=0) + turned.max(axis=0)) / 2)
        everything = (np.vstack([coords, extra]) - self.center) @ self.axes.T
        half_width = np.abs(everything[:, 0]).max() + 2
        self.radius = np.hypot(everything[:, 1], everything[:, 2]).max() + 2
        self.scale = min((WIDTH / 2 - MARGIN) / half_width,            # px per A
                         ((HEIGHT - CAPTION_HEIGHT) / 2 - MARGIN) / self.radius)
        self.distance = HEIGHT / self.scale / 2 / math.tan(math.radians(FIELD_OF_VIEW / 2))

    def rotation(self, angle):
        return rotation_x(angle) @ self.axes

    def to_camera(self, points, angle):
        return (np.asarray(points) - self.center) @ self.rotation(angle).T

    def to_pixels(self, camera_points):
        p = np.asarray(camera_points)
        return np.column_stack([WIDTH / 2 + p[:, 0] * self.scale,
                                (HEIGHT - CAPTION_HEIGHT) / 2 - p[:, 1] * self.scale])

    def pymol_view(self, angle):
        depth = self.radius + 5
        return [*self.rotation(angle).flatten(order="F"),
                0, CAPTION_HEIGHT / 2 / self.scale, -self.distance,
                *self.center,
                self.distance - depth, self.distance + depth, FIELD_OF_VIEW]


# --- PyMOL scene ----------------------------------------------------------------

def load_molecule(cmd, structure):
    """Load the macromolecule only and return its (coordinates, vdW radii)."""
    cmd.set("retain_order", 1)
    cmd.load(str(structure), "mol", multiplex=0)
    cmd.remove("mol and not polymer")
    cmd.remove("mol and not (alt '' or alt A)")
    cmd.remove("mol and hydro")
    atoms = cmd.get_model("mol", state=1).atom
    if not atoms:
        raise ValueError(f"No protein or nucleic acid atoms in {structure}")
    return np.array([a.coord for a in atoms]), np.array([a.vdw for a in atoms])


def style_scene(cmd, pairs, water_radius):
    settings = {
        "orthoscopic": 1, "field_of_view": FIELD_OF_VIEW, "antialias": 2,
        "ray_opaque_background": 1, "ray_shadows": 0, "ambient": 0.2, "specular": 0.15,
        "depth_cue": 1, "ray_trace_fog": 1, "fog_start": 0.55,
        "cartoon_ring_mode": 3, "cartoon_ladder_mode": 1, "cartoon_fancy_helices": 1,
    }
    for key, value in settings.items():
        cmd.set(key, value)
    cmd.bg_color("white")
    cmd.hide("everything")
    cmd.show("cartoon", "mol")
    for name, colour in (("mol_lavender", LAVENDER), ("pred_red", RED), ("ref_blue", BLUE)):
        cmd.set_color(name, [c / 255 for c in colour])
    cmd.color("mol_lavender", "mol")
    for i, pair in enumerate(pairs):
        for prefix, xyz, colour in (("pred", pair.pred_xyz, "pred_red"),
                                    ("ref", pair.ref_xyz, "ref_blue")):
            name = f"{prefix}{i}"
            cmd.pseudoatom(name, pos=list(xyz), vdw=water_radius, color=colour)
            cmd.hide("everything", name)
            cmd.show("spheres", name)


def is_complex(cmd):
    """True if the molecule has both protein and nucleic acid."""
    return all(cmd.count_atoms(f"mol and polymer.{kind}") for kind in ("protein", "nucleic"))


def water_pixels(cmd, names):
    """Pixels each water covers in the current view (half size), using flat unique colours."""
    codes = np.array([(40 + i % 6 * 40, 40 + i // 6 % 6 * 40, 40 + i // 36 * 20)
                      for i in range(len(names))])
    flat = {"ambient": 1, "direct": 0, "reflect": 0, "specular": 0, "depth_cue": 0,
            "ray_trace_fog": 0, "antialias": 0}
    before = {key: cmd.get(key) for key in flat}
    for key, value in flat.items():
        cmd.set(key, value)
    for i, (name, code) in enumerate(zip(names, codes)):
        cmd.set_color(f"code{i}", [c / 255 for c in code])
        cmd.color(f"code{i}", name)
    with tempfile.TemporaryDirectory() as folder:
        file = Path(folder) / "codes.png"
        cmd.png(str(file), width=WIDTH // 2, height=HEIGHT // 2, ray=1, quiet=1)
        pixels = np.asarray(Image.open(file).convert("RGB")).astype(int).reshape(-1, 3)
    for key, value in before.items():
        cmd.set(key, value)
    for name in names:
        cmd.color("pred_red" if name.startswith("pred") else "ref_blue", name)
    return np.array([(np.abs(pixels - code).max(axis=1) <= 3).sum() for code in codes])


def not_behind_cartoon(cmd, candidates):
    """Those of the enabled pairs whose waters are both not covered by the drawn cartoon."""
    if not candidates:
        return []
    names = [f"{prefix}{i}" for i in candidates for prefix in ("pred", "ref")]
    with_cartoon = water_pixels(cmd, names)
    cmd.disable("mol")
    alone = water_pixels(cmd, names)  # less than a full disc if another water is in front
    cmd.enable("mol")
    uncovered = with_cartoon >= MIN_UNCOVERED * alone
    return [i for k, i in enumerate(candidates) if uncovered[2 * k] and uncovered[2 * k + 1]]


def enable_pairs(cmd, count, shown):
    for i in range(count):
        for prefix in ("pred", "ref"):
            (cmd.enable if i in shown else cmd.disable)(f"{prefix}{i}")


# --- labels ---------------------------------------------------------------------

def load_font(size):
    """Pillow's bundled sans-serif (Arial-like), so pictures look the same everywhere."""
    return ImageFont.load_default(size)


def overlap(a, b):
    w = min(a[2], b[2]) - max(a[0], b[0])
    h = min(a[3], b[3]) - max(a[1], b[1])
    return w * h if w > 0 and h > 0 else 0.0


def closest_point(point, box):
    return min(max(point[0], box[0]), box[2]), min(max(point[1], box[1]), box[3])


def box_distance(point, box):
    return math.dist(point, closest_point(point, box))


def place_labels(anchors, sizes, obstacles):
    """Boxes (x0, y0, x1, y1) near each anchor, avoiding obstacles and each other."""
    boxes = []
    for (x, y), (w, h) in zip(anchors, sizes):
        best = None
        for reach in range(12, 260, 12):
            for step in range(16):
                angle = math.pi / 4 + step * math.pi / 8
                cx = x + math.cos(angle) * (reach + w / 2)
                cy = y - math.sin(angle) * (reach + h / 2)
                box = (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
                if (box[0] < 5 or box[1] < 5 or box[2] > WIDTH - 5
                        or box[3] > HEIGHT - CAPTION_HEIGHT - 5):
                    continue
                cost = sum(overlap(box, other) for other in obstacles + boxes)
                if best is None or cost < best[0]:
                    best = (cost, box)
                if cost == 0:
                    break
            if best and best[0] == 0:
                break
        boxes.append(best[1])
    return boxes


def draw_labels(image, result, shown, pred_px, ref_px, radius_px, size):
    draw = ImageDraw.Draw(image)
    font = load_font(size)
    anchors = [tuple((pred_px[i] + ref_px[i]) / 2) for i in shown]
    texts = [f"{result.pairs[i].distance:.1f}" for i in shown]
    sizes = [(draw.textlength(t, font=font) + 6, size + 4) for t in texts]
    waters = [(p[0] - radius_px, p[1] - radius_px, p[0] + radius_px, p[1] + radius_px)
              for i in shown for p in (pred_px[i], ref_px[i])]
    boxes = place_labels(anchors, sizes, waters)
    for i, box in enumerate(boxes):
        gap = box_distance(anchors[i], box)
        nearest_other = min((box_distance(a, box) for j, a in enumerate(anchors) if j != i),
                            default=math.inf)
        # A line shows which pair is meant when the label is far off or could be misread.
        if gap > radius_px + 22 or nearest_other < 1.6 * gap:
            end = closest_point(anchors[i], box)
            start = np.array(anchors[i]) + (np.array(end) - anchors[i]) * min(1, radius_px / gap)
            draw.line([tuple(start), end], fill=DARK, width=2)
    for text, box in zip(texts, boxes):
        draw.text(((box[0] + box[2]) / 2, (box[1] + box[3]) / 2), text, font=font,
                  fill="black", anchor="mm")


def draw_caption(image, result, shown):
    draw = ImageDraw.Draw(image)
    top, middle = HEIGHT - CAPTION_HEIGHT, HEIGHT - CAPTION_HEIGHT / 2
    draw.rectangle((0, top, WIDTH, HEIGHT), fill="white")
    draw.line((0, top, WIDTH, top), fill=(200, 200, 200), width=2)
    font = load_font(26)
    x = 40
    for colour, text in ((RED, "Predicted water"), (BLUE, "Reference water")):
        draw.ellipse((x, middle - 11, x + 22, middle + 11), fill=colour)
        draw.text((x + 34, middle), text, font=font, fill=DARK, anchor="lm")
        x += 34 + draw.textlength(text, font=font) + 45
    text = (f"{result.name}  ·  {result.list_name}  ·  SR {result.success_rate:.1f} %  ·  "
            f"{len(shown)} of {len(result.pairs)} matched pairs visible")
    draw.text((WIDTH - 40, middle), text, font=font, fill=DARK, anchor="rm")


# --- main entry -------------------------------------------------------------------

def render(result, out_dir, count, caption=True):
    """Write `count` PNGs and pairs.csv to out_dir/<list>; yields (file, pairs shown)."""
    folder = out_dir / result.list_name
    folder.mkdir(parents=True, exist_ok=True)
    stem = f"{result.name}_{result.list_name}"
    with pymol2.PyMOL() as session:
        cmd = session.cmd
        cmd.feedback("disable", "all", "everything")
        coords, radii = load_molecule(cmd, result.structure)
        pred = np.array([p.pred_xyz for p in result.pairs]).reshape(-1, 3)
        ref = np.array([p.ref_xyz for p in result.pairs]).reshape(-1, 3)
        camera = Camera(coords, np.vstack([pred, ref]))
        water_radius = max(WATER_RADIUS, MIN_WATER_RADIUS_PX / camera.scale)
        style_scene(cmd, result.pairs, water_radius)
        mixed = is_complex(cmd)

        for old in folder.glob(f"{stem}_[0-9][0-9][0-9].png"):
            old.unlink()
        with open(folder / "pairs.csv", "w", newline="") as handle:
            table = csv.writer(handle)
            table.writerow(["image", "angle_deg", "predicted_water", "reference_residue",
                            "reference_b_factor", "distance_A"])
            for k in range(count):
                angle = 360 * k / count
                atoms = camera.to_camera(coords, angle)
                pred_cam, ref_cam = (camera.to_camera(w, angle) for w in (pred, ref))
                cmd.set_view(camera.pymol_view(angle))
                if mixed:
                    shown = [i for i in range(len(result.pairs))
                             if pred_cam[i][2] >= 0 and ref_cam[i][2] >= 0]
                    enable_pairs(cmd, len(result.pairs), shown)
                    shown = not_behind_cartoon(cmd, shown)
                else:
                    shown = [i for i in range(len(result.pairs))
                             if is_visible(pred_cam[i], atoms, radii)
                             and is_visible(ref_cam[i], atoms, radii)]
                enable_pairs(cmd, len(result.pairs), shown)
                file = folder / f"{stem}_{round(angle):03d}.png"
                cmd.png(str(file), width=WIDTH, height=HEIGHT, ray=1, quiet=1)

                image = Image.open(file).convert("RGB")
                draw_labels(image, result, shown, camera.to_pixels(pred_cam),
                            camera.to_pixels(ref_cam), water_radius * camera.scale,
                            COMPLEX_LABEL_SIZE if mixed else LABEL_SIZE)
                if caption:
                    draw_caption(image, result, shown)
                image.save(file, optimize=True)
                for i in shown:
                    p = result.pairs[i]
                    table.writerow([file.name, f"{angle:g}", p.pred_no, p.ref_resi,
                                    p.b_factor, p.distance])
                yield file, len(shown)
