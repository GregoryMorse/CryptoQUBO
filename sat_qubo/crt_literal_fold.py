"""Compact computation of a signed single-digit fold using literal adders."""


def _literal_adder(circuit, inputs):
    ports = tuple((circuit.use(v), flip) for v, flip in inputs)
    summation, carry = circuit.builder.auxiliary("ls"), circuit.builder.auxiliary("lc")
    shift, terms = 0, []
    for wire, flip in ports:
        if isinstance(wire, int):
            shift += wire ^ flip
        else:
            shift += flip
            terms.append((wire, 1-2*flip))
    # A flipped input is handled by substitution inside the same nonnegative
    # square: no extra copy is needed merely to materialize its negation.
    circuit.builder.square((*terms, (summation, -1), (carry, -2)), shift)
    circuit.builder.operations.append(("literal_adder", ports, summation, carry))
    return (summation, 0), (carry, 0)


def literal_fold_word(circuit, inputs, coefficients, input_flips=None):
    """Compute sum(abs(w_i) * (x_i XOR flip_i XOR (w_i<0)))."""
    flips = (0,) * len(inputs) if input_flips is None else input_flips
    if len(inputs) != len(coefficients) or len(inputs) != len(flips):
        raise ValueError("single-digit fold has inconsistent input width")
    size = sum(map(abs, coefficients)).bit_length()
    columns = [[] for _ in range(size + 1)]
    for wire, weight, flip in zip(inputs, coefficients, flips):
        magnitude = abs(weight)
        if not magnitude or magnitude & (magnitude - 1):
            raise ValueError("literal fold needs one nonzero signed digit per input")
        if flip not in (0, 1):
            raise ValueError("literal polarity must be a bit")
        columns[magnitude.bit_length()-1].append((wire, flip ^ int(weight < 0)))
    for j in range(size):
        while len(columns[j]) > 2:
            operands = tuple(columns[j].pop() for _ in range(3))
            low, high = _literal_adder(circuit, operands)
            columns[j].append(low)
            columns[j+1].append(high)
    terminal, carry = [], None
    for j in range(size):
        operands = list(columns[j])
        if carry is not None:
            operands.append(carry)
        if len(operands) <= 1:
            terminal.append(operands[0] if operands else (0, 0))
            carry = None
        else:
            low, carry = _literal_adder(circuit, operands)
            terminal.append(low)
    overflow = [*columns[size], *(() if carry is None else (carry,))]
    for wire, flip in overflow:
        if isinstance(wire, int):
            circuit.builder.offset += wire ^ flip
        else:
            port = circuit.use(wire)
            circuit.builder.square(((port, 1),), -flip)
    return tuple(terminal)
