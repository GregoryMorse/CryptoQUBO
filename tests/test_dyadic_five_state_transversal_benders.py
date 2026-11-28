import json

import pytest

from scripts.search_dyadic_five_state_transversal_benders import (
  _label_pair_groups,
  _expand_invariant_input_orbits,
  _expand_affine_partner_orbit,
  _expand_full_relation_affine_orbit,
  _relation_affine_automorphisms,
  _setup,
  _project_cut_to_groups,
  _read_imported_cuts,
)


def _write(path, cuts, **updates):
  payload = {
    "format": "cryptoqubo.dyadic-five-state-transversal-benders.v1",
    "variables": 23,
    "cuts": cuts,
  }
  payload.update(updates)
  path.write_text(json.dumps(payload), encoding="utf-8")


def test_read_imported_cuts_validates_and_deduplicates(tmp_path):
  first = tmp_path / "first.json"
  second = tmp_path / "second.json"
  _write(first, [{"rows": [4, 1], "choices": [0, 1]}])
  _write(second, [
    {"rows": [1, 4], "choices": [1, 0]},
    {"rows": [3], "choices": [1]},
  ])
  assert _read_imported_cuts([first, second]) == (
    ((1, 1), (4, 0)),
    ((3, 1),),
  )
  assert _read_imported_cuts([tmp_path]) == _read_imported_cuts([first, second])


def test_label_pair_groups_are_canonical():
  assert _label_pair_groups(((2, 5), (0, 6), (2, 5))) == (
    ((0, 6), (1,)),
    ((2, 5), (0, 2)),
  )


def test_group_projection_collapses_repeated_rows():
  groups = _label_pair_groups(((2, 5), (0, 6), (2, 5)))
  assert _project_cut_to_groups(((0, 1), (2, 1), (1, 0)), groups) == (
    (1, 0),
    (0, 1),
  )
  assert _project_cut_to_groups(((0, 1), (2, 0)), groups) is None


def test_invariant_input_orbit_expansion():
  # The high bit leaves the two label pairs unchanged; the low bit does not.
  labels = ((0, 1), (2, 3), (0, 1), (2, 3))
  expanded, masks = _expand_invariant_input_orbits(
    (((0, 1),),), labels,
  )
  assert masks == (2,)
  assert expanded == (((0, 1),), ((2, 1),))


def test_affine_partner_orbit_expansion():
  records, valid = _expand_affine_partner_orbit(
    (((3, 0),),), ((0, 1), (2, 3)),
  )
  assert valid
  assert records == (((3, 0),), ((3, 1),))


def test_full_relation_affine_orbit_is_sound_on_small_relation():
  labels = ((0, 1), (2, 3), (0, 1), (2, 3))
  records, automorphisms = _expand_full_relation_affine_orbit(
    (((0, 0),),), labels,
  )
  assert automorphisms > 1
  assert all(0 <= row < 4 and selected in (0, 1)
             for record in records for row, selected in record)


def test_r10_relation_has_64_affine_automorphisms():
  assert len(_relation_affine_automorphisms(_setup()[6])) == 64


@pytest.mark.parametrize("cuts", [
  [{"rows": [], "choices": []}],
  [{"rows": [1, 1], "choices": [0, 1]}],
  [{"rows": [512], "choices": [0]}],
  [{"rows": [1], "choices": [2]}],
])
def test_read_imported_cuts_rejects_malformed_records(tmp_path, cuts):
  path = tmp_path / "bad.json"
  _write(path, cuts)
  with pytest.raises(ValueError):
    _read_imported_cuts([path])
