from itertools import product
from compiler.cascaded_counter_cells import counter_bits, gate_specs, gate_output, representatives


def test_all_counter_values_and_cascaded_gate_polarities_match_scalar_truth():
    for a, b, first, second in product(range(4), range(4), (0, 1), (0, 1)):
        u, v = counter_bits(a & 1, a >> 1, b & 1, b >> 1, first)
        assert (u, v) == (((a+b+first) >> 1) & 1, ((a+b+first) >> 2) & 1)
        for kind, phase in gate_specs():
            parts = {'and_uv': (u, v), 'and_uw': (u, second), 'and_vw': (v, second),
                     'majority': (u, v, second)}[kind]
            incoming = [bit ^ (phase >> i & 1) for i, bit in enumerate(parts)]
            expected = int(all(incoming)) if len(parts) == 2 else int(sum(incoming) >= 2)
            assert gate_output(u, v, second, kind, phase, 1) == expected
        for kind, phase, truth in representatives(u, v, second, 1):
            assert gate_output(u, v, second, kind, phase, 1) == truth


def test_polarity_pruning_changes_only_allowed_parent_affine_phases():
    # Pack all eight independentu/v/w patterns,not sampled source care.
    u, v, w, mask = 0b10101010, 0b11001100, 0b11110000, 255
    parent_phase = {0, mask, w, mask ^ w}
    reps = representatives(u, v, w, mask)
    for kind, phase in gate_specs():
        truth = gate_output(u, v, w, kind, phase, mask)
        assert any(k == kind and truth ^ r in parent_phase for k, _p, r in reps)
