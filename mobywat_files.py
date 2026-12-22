"""Find and read the files of a finished MWDROP / MobyWat run. Nothing here writes."""
import math
import re
from dataclasses import dataclass
from pathlib import Path

LISTS = ("IDa", "IDe", "POS", "MER")
DISTANCE_TOLERANCE = 0.01  # A; .lst distances have 3 decimals
MIN_SHARED_ATOMS = 0.9     # share of MobyWat's target atoms the original PDB must contain
ORIGINAL_SEARCH_LEVELS = 5

# "... |  Ref.# Ref.atom# Ref.res.#  B-factor  Distance | M"
_ROW = re.compile(r"\s*(\d+)\s[^|]*\|\s*\d+\s+(\d+)\s+(-?\d+)\s+(\S+)\s+(\S+)\s*\|\s*(\S)")
# Per-layer working files that also carry the ".original.pdb" suffix.
_WORK_FILE = re.compile(r"^(cycle_input|next_step)|_\d+WAT\.")


class InputError(Exception):
    """A problem with the MWDROP output that the user has to fix."""


@dataclass
class Atom:
    serial: int
    resi: int
    xyz: tuple


@dataclass
class Pair:
    """A predicted water matched to a reference water by MobyWat."""
    pred_no: int
    ref_resi: int
    b_factor: float
    distance: float
    pred_xyz: tuple
    ref_xyz: tuple


@dataclass
class Result:
    name: str
    list_name: str
    run_dir: Path
    structure: Path
    success_rate: float
    pairs: list


def read_pdb(path):
    """Atoms of the first model."""
    atoms = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(("ATOM  ", "HETATM")):
                atoms.append(Atom(int(line[6:11]), int(line[22:26]),
                                  tuple(float(line[i:i + 8]) for i in (30, 38, 46))))
            elif line.startswith("ENDMDL"):
                break
    return atoms


def read_matches(path):
    """Return (rows marked 'x', success rate).

    Rows are (prediction no., reference atom serial, reference residue no.,
    B-factor, distance). Ref.# is skipped on purpose: it is not a reliable index.
    """
    rows, success_rate = [], None
    with open(path) as handle:
        for line in handle:
            if line.startswith("SR"):
                success_rate = float(line.split()[1])
                continue
            m = _ROW.match(line)
            if m and m[6] == "x":
                rows.append((int(m[1]), int(m[2]), int(m[3]), float(m[4]), float(m[5])))
    if success_rate is None:
        raise InputError(f"No SR line in {path}; is the file complete?")
    return rows, success_rate


def find_run(path, list_name):
    """Directory of the most recent run below `path` that has this match list."""
    path = Path(path)
    if not path.is_dir():
        raise InputError(f"Not a directory: {path}")
    found = list(path.rglob(f"O_system_mt{list_name}.lst"))
    if not found:
        raise InputError(f"No O_system_mt{list_name}.lst below {path}. "
                         "The MWDROP run did not finish, or had no reference PDB.")
    return max(found, key=lambda p: p.stat().st_mtime).parent


def find_structure(run_dir):
    """Return (PDB of the macromolecule, its name or None).

    Prefers the original PDB, looked up in the run directory and its parents. It is
    accepted only if it shares its coordinates with MobyWat's reference target.
    """
    target_file = run_dir / "O_system_reft.pdb"
    target = {a.xyz for a in read_pdb(target_file)}
    rejected = []
    for folder in [run_dir, *run_dir.parents][:ORIGINAL_SEARCH_LEVELS]:
        for pattern in ("*_original.pdb", "*.original.pdb"):
            for candidate in sorted(folder.glob(pattern)):
                if _WORK_FILE.search(candidate.name):
                    continue
                shared = target & {a.xyz for a in read_pdb(candidate)}
                if len(shared) >= MIN_SHARED_ATOMS * len(target):
                    return candidate, re.sub(r"[._]original\.pdb$", "", candidate.name)
                rejected.append(str(candidate))
    if rejected:
        raise InputError("The original PDB is not in the coordinate frame of the MobyWat "
                         "reference: " + ", ".join(rejected))
    return target_file, None


def load_result(path, list_name):
    run_dir = find_run(path, list_name)
    match_file = run_dir / f"O_system_mt{list_name}.lst"
    needed = {n: run_dir / f"O_system_{n}.pdb" for n in (f"pr{list_name}", "refw", "reft")}
    for file in needed.values():
        if not file.is_file():
            raise InputError(f"Missing file: {file}")

    predicted = read_pdb(needed[f"pr{list_name}"])  # Water(pl)# is the position in this file
    reference = {(a.serial, a.resi): a.xyz for a in read_pdb(needed["refw"])}
    rows, success_rate = read_matches(match_file)
    pairs = []
    for pred_no, serial, resi, b_factor, distance in rows:
        if pred_no > len(predicted) or (serial, resi) not in reference:
            raise InputError(f"{match_file}: water {pred_no} / reference atom {serial} "
                             "is not in the PDB files of the run")
        pred_xyz, ref_xyz = predicted[pred_no - 1].xyz, reference[serial, resi]
        actual = math.dist(pred_xyz, ref_xyz)
        if abs(actual - distance) > DISTANCE_TOLERANCE:
            raise InputError(f"{match_file}: water {pred_no} is listed at {distance:.3f} A but "
                             f"the PDB files give {actual:.3f} A; files from different runs?")
        pairs.append(Pair(pred_no, resi, b_factor, distance, pred_xyz, ref_xyz))

    structure, name = find_structure(run_dir)
    return Result(name or Path(path).resolve().name, list_name, run_dir, structure,
                  success_rate, pairs)
