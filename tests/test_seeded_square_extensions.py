import json
from pathlib import Path

import numpy as np

from scripts.construct_leaf_gap_tree import subset_residues
from scripts.probe_compact_square_radices import square_table
from scripts.probe_fixed_chart_basis_pairs import selected_rows
from scripts.probe_seeded_square_extensions import decoder_extensions, seed_scores


def source():
    path = Path(__file__).resolve().parents[1] / 'research_results/compact_campaign_20261001/round8/square13_polish1.json'
    return json.loads(path.read_text())


def test_seed_scores_recover_zero_chart_on_unchanged_ports():
    seed = source()
    bits, matrix, _margins, groups = square_table(13, seed['left_basis'], seed['right_basis'])
    name, scores = next(seed_scores(bits, seed, len(seed['left_basis'])))
    assert name == 'inherited_cell'
    assert np.array_equal(scores, matrix @ np.asarray(seed['coefficients']))
    selected = selected_rows(groups, scores)
    assert np.all(scores[list(selected)] == 0)


def test_ternary_output_transfer_checks_exact_residue_cover():
    seed = source()
    inputs, outputs = decoder_extensions(29, seed)
    assert inputs and outputs
    assert all(basis[:5] == tuple(seed['left_basis']) for basis in inputs)
    assert all(subset_residues(basis, 29) == set(range(29)) for basis in inputs)
    qr = {x*x % 29 for x in range(29)}
    assert all(qr <= subset_residues(basis, 29) for basis in outputs)
    assert len(outputs) == 2
