import os
import shutil
from pathlib import Path

import pytest

from mobywat_files import InputError, find_run, load_result

DATA = Path(__file__).parent / "data" / "4U5M"
RUN = Path("run/4U5M_l5/5")


@pytest.fixture
def copy(tmp_path):
    return Path(shutil.copytree(DATA, tmp_path / "4U5M"))


def edit(path, old, new):
    text = path.read_text()
    assert old in text
    path.write_text(text.replace(old, new))


def test_only_marked_rows_become_pairs():
    result = load_result(DATA, "IDa")
    assert result.name == "4U5M"
    assert result.structure.name == "4U5M_original.pdb"
    assert result.success_rate == 80.0
    # Row 4 is within 1.5 A but its reference has B-factor 59, so MobyWat did not mark it.
    assert [p.pred_no for p in result.pairs] == [1, 2, 3, 5, 6]
    assert [p.ref_resi for p in result.pairs] == [261, 255, 275, 268, 269]
    assert result.pairs[0].distance == 0.928


def test_ref_number_column_is_not_used(copy):
    edit(copy / RUN / "O_system_mtIDa.lst", "|     53       650", "|     99       650")
    assert load_result(copy, "IDa").pairs[0].ref_resi == 261


def test_wrong_distance_is_an_error(copy):
    edit(copy / RUN / "O_system_mtIDa.lst", "0.928", "0.728")
    with pytest.raises(InputError, match="different runs"):
        load_result(copy, "IDa")


def test_original_in_another_frame_is_an_error(copy):
    original = copy / "run/4U5M_original.pdb"
    lines = original.read_text().splitlines()
    original.write_text("\n".join(f"{l[:30]}{float(l[30:38]) + 5:8.3f}{l[38:]}" for l in lines))
    with pytest.raises(InputError, match="coordinate frame"):
        load_result(copy, "IDa")


def test_falls_back_to_reference_target(copy):
    (copy / "run/4U5M_original.pdb").unlink()
    result = load_result(copy, "IDa")
    assert result.structure.name == "O_system_reft.pdb"
    assert result.name == "4U5M"


def test_newest_run_wins(copy):
    old = Path(shutil.copytree(copy / "run", copy / "a_run"))
    for file in old.rglob("*.lst"):
        os.utime(file, (1, 1))
    assert find_run(copy, "IDa") == copy / RUN
    assert find_run(old, "IDa") == old / "4U5M_l5/5"


def test_missing_output_is_an_error(tmp_path):
    with pytest.raises(InputError, match="did not finish"):
        find_run(tmp_path, "IDa")
    with pytest.raises(InputError, match="Not a directory"):
        find_run(tmp_path / "nope", "IDa")
