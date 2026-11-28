"""AND cells on source-verified free affine Boolean readouts.

Use P(w1+w2-2z). Its count has complement-center TWO,not three.
Do not silently restrict every new count to the self-dual MAJ family.
Input complementation changes AND parity only by a free physical-affine
phase,so one literal polarity suffices for feasibility (not metric ties).
"""
from itertools import combinations_with_replacement


def cells(wires, parent_ports, full_mask):
    if (type(parent_ports) is not int or not 1 <= parent_ports <= 40
            or not 1 <= len(wires) <= 320 or type(full_mask) is not int
            or full_mask <= 0 or full_mask & (full_mask+1) or full_mask.bit_length() > 8192):
        raise ValueError('bounded SAME-parent affine Boolean readout bank required')
    for wire in wires:
        form, truth = wire['form'], wire['truth']
        if (len(form) != parent_ports+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**20 or 2*form[0]+sum(form[1:]) != 1
                or type(truth) is not int or truth < 0 or truth & ~full_mask):
            raise ValueError('literal centered readout and complete packed truth required')
    for i, j in combinations_with_replacement(range(len(wires)), 2):
        yield (wires[i]['truth'] & wires[j]['truth'], 1,
               dict(kind='AND_of_verified_free_readouts', wire_indices=[i, j]))


def form(wires, indices, *, phase=0):
    if (len(indices) != 2 or any(type(i) is not int or not 0 <= i < len(wires) for i in indices)
            or type(phase) is not int or not 0 <= phase <= 3):
        raise ValueError('two verified readout indices and Boolean literal polarity required')
    parts = []
    for j, i in enumerate(indices):
        part = wires[i]['form']
        parts.append((1-part[0], *[-v for v in part[1:]]) if phase >> j & 1 else part)
    if len(parts[0]) != len(parts[1]):
        raise ValueError('same-parent readout dimensions required')
    return [a+b for a, b in zip(*parts)]
