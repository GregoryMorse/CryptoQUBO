import pytest
import numpy as np
from scripts.search_dyadic_selector_value_recodings import recoded_values, general_value_coordinates


@pytest.mark.parametrize('phase', range(8))
def test_low_recode_and_all_high_phases_preserve_the_combined_modular_value(phase):
    old, _ = recoded_values(1, 1, 0)
    for top_phase in range(64):
        new, (scale, constant, linear) = recoded_values(1, phase, top_phase)
        original = 3 * old[:, 5] + 2 * old[:, 6]
        decoded = 3 * scale * new[:, 5] + 2 * new[:, 6] + 3 * constant
        decoded += new[:, :3] @ (3 * np.asarray(linear))
        decoded += 2 * sum((new[:, j] for j in range(6) if top_phase >> j & 1), np.zeros(32, dtype=int))
        assert np.all((original - decoded) % 4 == 0)


@pytest.mark.parametrize('mask', range(32))
def test_general_non_majority_coordinate_and_all_induced_carries(mask):
    old, _ = recoded_values(1, 1, 0)
    for top_phase in range(64):
        new = general_value_coordinates(1, mask, top_phase)
        decoded = 3 * new[:, 5] + 2 * new[:, 6]
        decoded += 3 * sum((new[:, j] for j in range(5) if mask >> j & 1), np.zeros(32, dtype=int))
        decoded += 2 * sum((new[:, j] for j in range(6) if top_phase >> j & 1), np.zeros(32, dtype=int))
        assert np.all((3 * old[:, 5] + 2 * old[:, 6] - decoded) % 4 == 0)
