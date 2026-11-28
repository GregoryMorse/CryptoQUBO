from pathlib import Path

import pytest

import scripts.close_complete_window_inventory as closure
import scripts.screen_complete_window_inventory as screen
from scripts.probe_dyadic_coordinate_windows import run as windows


def test_closure_refuses_a_complete_inventory_containing_known_feasible_questions(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(screen,'ROOT',tmp_path);monkeypatch.setattr(closure,'ROOT',tmp_path)
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7)
    windows(8,Path('windows.json'),parent=parent,seconds=5,maximum=4,per_window=0)
    screen.run(Path('windows.json'),Path('screen.json'),seconds=5)
    with pytest.raises(ValueError,match='unresolved question'):
        closure.run(Path('screen.json'),Path('cannot_close.json'))
    assert not Path('cannot_close.json').exists()
