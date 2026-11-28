"""Carry-save CRT with audited affine shared decoders and residue-weight adapters."""

from __future__ import annotations

from collections.abc import Sequence
from functools import lru_cache
import json
import math

from .block_multiplication_qubo import (
    _PortedArithmeticBuilder, _add_bit_equality, _add_zero_auxiliary_qubo_certificate,
    _bounded_unsigned_weights, _encode_bounded_value, _ported_weighted_equality,
)
from .shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, binary_unit_decoder_ports,
    compile_shared_binary_controller_leaf, compile_shared_inverse_leaf, scaled_target,
)
from .signed_carry_binding import add_signed_carry, carry_plan, encode_signed_carry, signed_binary_digits
from .crt_literal_fold import literal_fold_word


@lru_cache(maxsize=8192)
def _naf_weight(value):
    value = abs(value)
    count = 0
    while value:
        if value & 1:
            count += 1
            value -= 2 - (value & 3)
        value >>= 1
    return count


@lru_cache(maxsize=8192)
def _short_residue(value, modulus):
    positive = value % modulus
    return min((positive, positive - modulus), key=lambda v: (_naf_weight(v), abs(v), v))


def _adapter_decoders(leaf, fold_copies, project_decoder_relations=False):
    """Reduce only relations proved on the independently verified leaf zeros."""
    pairs = ()
    if fold_copies and "positive_radix_split" in leaf:
        if leaf["verification"].get("proof_method") != "integer_two_view_radix_split":
            raise ValueError("decoder folding requires the replayed split proof")
        proof = leaf["positive_radix_split"]
        n = proof["parent"]["variables"]
        pairs = tuple((i, n + k) for k, i in enumerate(proof["axes"]))
    weights = {}
    m = leaf["modulus"]
    for side in ("left", "right"):
        row = list(leaf[f"{side}_weights"])
        for anchor, copy in pairs:
            row[anchor] = (row[anchor] + row[copy]) % m
            row[copy] = 0
        weights[side] = (leaf[f"{side}_offset"], tuple(row))
    if project_decoder_relations and ("odd_prime_fourth" in leaf or "odd_prime_fifth" in leaf):
        from compiler.odd_prime_fourth import projected_left_decoder
        weights["left"] = projected_left_decoder(leaf)
    if project_decoder_relations and "odd_prime_affine_elimination" in leaf:
        from compiler.odd_prime_affine_elimination import projected_left_decoder
        weights["left"] = projected_left_decoder(leaf)
    if project_decoder_relations and "ternary_successor" in leaf:
        from compiler.ternary_successor_lift import projected_left_decoder
        weights["left"] = projected_left_decoder(leaf)
    return weights, pairs


def _interval(constant, coefficients):
    return (constant + sum(min(0, a) for a in coefficients),
            constant + sum(max(0, a) for a in coefficients))


def _dyadic_prefix(leaf):
    """Find a directly decodable signed-binary low prefix of either decoder."""
    m = leaf["modulus"]
    if m < 4 or m & (m - 1) or "positive_radix_split" in leaf:
        return None
    for width in range(m.bit_length()-1, 1, -1):
        divisor = 1 << width
        for side in ("left", "right"):
            projected = dict(leaf, modulus=divisor)
            projected[side+"_weights"] = tuple(w % divisor for w in leaf[side+"_weights"])
            projected[side+"_offset"] = leaf[side+"_offset"] % divisor
            try:
                ports = binary_unit_decoder_ports(projected, side)
            except ValueError:
                continue
            return divisor, side, ports
    return None


def _scale_around_prefix(unit, target, prefix):
    if not prefix or prefix[1] == "left":
        return scaled_target(unit, target)
    m = unit["modulus"]
    return dict(unit, target=target % m, left_offset=unit["left_offset"]*target % m,
                left_weights=tuple(w*target % m for w in unit["left_weights"]))


def _prefix_residual(circuit, prefix, width, word, code, offset, weights):
    """Assert the binary prefix; restrict the remaining equation by 2**t."""
    divisor, _, ports = prefix
    t = divisor.bit_length()-1
    lo_offset, lo_weights, copies = 1, [0]*len(code), []
    for bit, index, inverted in ports:
        v = code[index]
        w = 1 << bit
        lo_offset += w * int(inverted)
        lo_weights[index] = -w if inverted else w
        if bit >= width-1:
            fixed = int(bit == width-1) ^ inverted
            circuit.builder.square(((v, 1),), -fixed)
            continue
        port = circuit.use(word[bit-1])
        if inverted:
            circuit.builder.square(((port, 1), (v, 1)), -1)
        else:
            _add_bit_equality(circuit.builder, port, v)
            copies.append((port, v))
    offset, remainder = divmod(offset-lo_offset, divisor)
    rows = [divmod(w-v, divisor) for w, v in zip(weights, lo_weights)]
    if remainder or any(r for _, r in rows):
        raise AssertionError("certified dyadic prefix is not coefficientwise divisible")
    factor_high = (tuple(word[t-1:]), 1 << (width-1-t)) if t < width else ((), 0)
    wires, constant = factor_high
    return (wires, (constant, tuple(1 << j for j in range(len(wires)))), offset,
            tuple(w for w, _ in rows), copies)


def _row_plan(modulus, width, offset, weights, *, project_factors, row_search,
              alternatives=1, factor_lift=None):
    # Odd exact-width factor F=1+2**(width-1)+sum(2**i * f_i).
    # Reducing factor coefficients before summation removes the full-width
    # quotient. A signed lift can be negative, so a shifted finite quotient
    # must be derived from the lift's interval, not the integer factor box.
    if factor_lift is not None:
        factor_constant, factor_weights = factor_lift
    elif project_factors:
        factor_constant = (1 + pow(2, width - 1, modulus)) % modulus
        factor_weights = tuple(pow(2, i, modulus) for i in range(1, width - 1))
    else:
        factor_constant = 1 + (1 << (width - 1))
        factor_weights = tuple(1 << i for i in range(1, width - 1))
    multipliers = (1,)
    if project_factors and row_search:
        # Full unit scan on small moduli; bounded portfolio on large ones.
        multipliers = tuple(s for s in range(1, min(modulus, 128))
                            if math.gcd(s, modulus) == 1)

    def make(multiplier):
        def short(v):
            return _short_residue(multiplier * v % modulus, modulus)

        left = tuple(map(short, factor_weights)) if project_factors else factor_weights
        right = tuple(map(short, weights))
        difference = ((multiplier * (factor_constant - offset)) % modulus
                      if project_factors else factor_constant - offset)
        if project_factors and difference * 2 > modulus:
            difference -= modulus
        lo, hi = _interval(difference, (*left, *(-v for v in right)))
        qlo, qhi = -((-lo) // modulus), hi // modulus
        if qhi < qlo:
            # The intervals alone prove that even the single residue binding
            # is inconsistent. A constant-one penalty preserves that case.
            return dict(multiplier=multiplier, impossible=True)
        qweights = _bounded_unsigned_weights(qhi - qlo)
        spare = difference - modulus * qlo
        # Model shifted quotient port activity; always retain multiplier 1
        # in the candidate set. Reuse this exact plan for witness replay.
        score = (sum(map(_naf_weight, left)) + sum(map(_naf_weight, right))
                 + sum(_naf_weight(modulus * w) for w in qweights)
                 + abs(spare).bit_count(), len(qweights),
                 sum(map(abs, left)) + sum(map(abs, right)), multiplier)
        return dict(multiplier=multiplier, impossible=False, factor_weights=left,
                    code_weights=right, raw_difference=difference,
                    quotient_lower=qlo, quotient_weights=qweights,
                    shifted_constant=spare, score=score)

    rows = []
    for multiplier in multipliers:
        row = make(multiplier)
        if row["impossible"]:
            return dict(row, alternative_plans=()) if alternatives > 1 else row
        rows.append(row)
    rows.sort(key=lambda row: row["score"])
    if alternatives > 1:
        return dict(rows[0], alternative_plans=rows[1:alternatives])
    return rows[0]


def _subtract_binding_row(modulus, row, anchor, multiplier):
    """Replace one congruence by itself minus a multiple of the other.

    Each row is (factor wires, factor affine form, decoder affine form).
    The unchanged anchor makes this a determinant-one operation modulo m.
    """
    wires, (factor_offset, factor_weights), (offset, weights) = row
    base_wires, (base_offset, base_weights), (base, coefficients) = anchor
    terms = {}
    for v, w in zip(wires, factor_weights, strict=True):
        terms[v] = (terms.get(v, 0) + w) % modulus
    for v, w in zip(base_wires, base_weights, strict=True):
        terms[v] = (terms.get(v, 0) - multiplier * w) % modulus
    terms = {v: w for v, w in terms.items() if w % modulus}
    return (tuple(terms), ((factor_offset-multiplier*base_offset)%modulus, tuple(terms.values())),
            ((offset-multiplier*base)%modulus,
             tuple((w-multiplier*a)%modulus for w,a in zip(weights,coefficients,strict=True))))


def _neutral_tap(circuit, source):
    """Tie a fresh port to source without adding binary diagonals or Ising fields."""
    builder = circuit.builder
    dest, mediator = builder.auxiliary("sp"), builder.auxiliary("sm")
    # 1-t-xy+xt+yt: nonnegative, zero exactly at x=y and t=1-x.
    builder.offset += 1
    builder.add_linear(mediator, -1)
    builder.add_quadratic(source, dest, -1)
    builder.add_quadratic(source, mediator, 1)
    builder.add_quadratic(dest, mediator, 1)
    builder.operations.append(("neutral_copy", source, dest, mediator))
    return dest


def _bind_row(circuit, modulus, factor_word, ports, plan, prefix, coefficient_cap,
              direct_degree, binding):
    if plan["impossible"]:
        circuit.builder.offset += 1
        return dict(plan)
    quotient = tuple(circuit.builder.auxiliary(prefix) for _ in plan["quotient_weights"])
    left, right = [], []
    for terms, preferred in (
        (zip(factor_word, plan["factor_weights"]), left),
        (zip(ports, plan["code_weights"]), right),
    ):
        for wire, weight in terms:
            if weight:
                (preferred if weight > 0 else (right if preferred is left else left)).append(
                    (wire, abs(weight)))
    right.extend((wire, modulus * value) for wire, value in zip(quotient, plan["quotient_weights"]))
    value = plan["shifted_constant"]
    blocks = None
    if binding in ("signed-carry", "balanced-carry"):
        row = (*left, *((wire, -weight) for wire, weight in right))
        blocks = add_signed_carry(circuit, carry_plan(row, value, coefficient_cap,
                                                     direct_degree=direct_degree,
                                                     balanced=binding == "balanced-carry"))
    else:
        _ported_weighted_equality(circuit, left, right,
                                  left_constant=max(value, 0), right_constant=max(-value, 0))
    return dict(plan, quotient=quotient, signed_carry=blocks)


def _hybrid_row(circuit, modulus, factor_word, ports, plan, prefix, coefficient_cap, direct_degree):
    """Compare actual local instantiations without copying the assembled QUBO."""
    if plan["impossible"]:
        return _bind_row(circuit, modulus, factor_word, ports, plan, prefix,
                         coefficient_cap, direct_degree, "carry-save")
    external = {*factor_word, *ports}
    inherited = circuit.consumed & external
    last = {v: circuit.last_port[v] for v in inherited}
    boundary = external | set(last.values())
    best = None
    variants = [{k: v for k, v in plan.items() if k != "alternative_plans"},
                *plan["alternative_plans"]]
    for options in variants:
        for backend in ("carry-save", "signed-carry", "balanced-carry"):
            probe = _PortedArithmeticBuilder()
            probe.builder.serial = circuit.builder.serial
            probe.consumed = set(inherited)
            probe.last_port = dict(last)
            row = _bind_row(probe, modulus, factor_word, ports, options, prefix,
                            coefficient_cap, direct_degree, backend)
            pair_terms = {k: v for k, v in probe.builder.quadratic.items() if v}
            linear_terms = {k: v for k, v in probe.builder.linear.items() if v}
            magnitude = max(
                max((abs(v + circuit.builder.linear.get(k, 0))
                     for k, v in linear_terms.items()), default=0),
                max((abs(v + circuit.builder.quadratic.get(k, 0))
                     for k, v in pair_terms.items()), default=0),
            )
            if magnitude > coefficient_cap:
                continue
            nodes = set(linear_terms) | {wire for pair in pair_terms for wire in pair}
            score = (len(nodes - boundary), magnitude, len(pair_terms),
                     sum(map(abs, linear_terms.values())) + sum(map(abs, pair_terms.values())))
            if best is None or score < best[0]:
                best = score, probe, dict(row, signed_binding_choice=backend)
    if best is None:
        raise RuntimeError("no tested residue row fits the coefficient cap")
    _, probe, row = best
    circuit.consumed.update(probe.consumed)
    circuit.last_port.update(probe.last_port)
    circuit.builder.serial = probe.builder.serial
    circuit.builder.offset += probe.builder.offset
    circuit.builder.operations.extend(probe.builder.operations)
    for wire, bias in probe.builder.linear.items():
        circuit.builder.add_linear(wire, bias)
    for (first, second), bias in probe.builder.quadratic.items():
        circuit.builder.add_quadratic(first, second, bias)
    return row


def _terminal_affine(terminal, origin):
    wires, weights = [], []
    for i, (wire, flip) in enumerate(terminal):
        w = 1 << i
        if isinstance(wire, int):
            origin += w * (wire ^ flip)
        else:
            origin += w * flip
            wires.append(wire)
            weights.append(w * (1 - 2*flip))
    return dict(word=tuple(wires), weights=tuple(weights), origin=origin)


def _fold_common_decoder(circuit, code, decoders, modulus, target, coefficient_cap, *, divisor=1,
                         use_remainder=False):
    """Factor a common subexpression of X and the unscaled Y, not their penalties."""
    if type(divisor) is not int or divisor<1 or modulus%divisor:
        raise ValueError("decoder-fold divisor must divide the modulus")
    lo, lw = decoders["left"]
    ro, rw = decoders["right"]
    common = {j:a % modulus for j,(a,b) in enumerate(zip(lw,rw))
              if a % modulus and a % divisor == 0 and (target*a-b) % modulus == 0}
    if len(common) < 4:
        return code, decoders
    g = math.gcd(modulus, *common.values())
    reduced = modulus // g
    bank = {j:a//g for j,a in common.items()}

    def trial(multiplier):
        row = {j:_short_residue(multiplier*a,reduced) for j,a in bank.items()}
        return (sum(map(_naf_weight,row.values())),sum(map(abs,row.values())),multiplier),row

    scales = sorted({*(u for u in range(1,min(128,reduced)) if math.gcd(u,reduced)==1),
                     *(pow(a,-1,reduced) for a in bank.values() if math.gcd(a,reduced)==1)})
    (_,_,multiplier),row = min(trial(scale) for scale in scales)
    unscale = g * pow(multiplier,-1,reduced)
    if use_remainder:
        # Only the common residue mod m/g is observable in either decoder.
        # Compare a bounded remainder word on that smaller ring, rather
        # than sending the exact signed sum (with its high bits) twice.
        sources=tuple(code[j] for j in row)
        signed=tuple(row.values())
        sum_lo,sum_hi=_interval(0,signed)
        qlo,qhi=sum_lo//reduced,sum_hi//reduced
        weights=_bounded_unsigned_weights(reduced-1)
        result=tuple(circuit.builder.auxiliary('scr') for _ in weights)
        plan=dict(impossible=False,factor_weights=signed,code_weights=weights,
                  shifted_constant=-qlo*reduced,quotient_weights=_bounded_unsigned_weights(qhi-qlo),
                  alternative_plans=())
        start=len(circuit.builder.operations)
        binding=_hybrid_row(circuit,reduced,sources,result,plan,'scq',coefficient_cap,12)
        circuit.builder.operations.insert(start,('decoder_remainder',sources,signed,reduced,
                                           result,weights,binding['quotient'],plan['quotient_weights'],qlo))
        folded=dict(word=result,weights=weights,origin=0)
    else:
        wires, digits = [], []
        for j,w in row.items():
            source = code[j]
            # A literal carry can change a binary diagonal by more than one.
            if abs(circuit.builder.linear.get(source,0)) + 4 > coefficient_cap:
                source = _neutral_tap(circuit,source)
            for k,sign in signed_binary_digits(w):
                wires.append(source)
                digits.append(sign << k)
        terminal = literal_fold_word(circuit,wires,digits)
        folded = _terminal_affine(terminal,sum(min(0,w) for w in digits))

    def original(weights):
        return tuple(0 if i in common else w for i,w in enumerate(weights))

    def extension(scale):
        return tuple(scale*w%modulus for w in folded["weights"])

    return (*code,*folded["word"]), {
        "left": ((lo+unscale*folded["origin"])%modulus,original(lw)+extension(unscale)),
        "right": ((ro+target*unscale*folded["origin"])%modulus,
                  original(rw)+extension(target*unscale)),
    }


def _fold_factor_packet(circuit, word, width, stride, sign, coefficient_cap, binding,
                        direct_degree, fold_backend="equality"):
    """Build one exact signed digit fold shared by several CRT residues."""
    def weight(i):
        return (sign ** (i // stride)) << (i % stride)

    constant = weight(0) + weight(width - 1)
    coefficients = tuple(weight(i) for i in range(1, width - 1))
    lo, hi = _interval(constant, coefficients)
    if fold_backend == "literal-sum":
        terminal = literal_fold_word(circuit, word, coefficients)
        return dict(original_word=word, input_constant=constant, input_weights=coefficients,
                    literal_terminal=terminal, lower=lo, **_terminal_affine(terminal, lo))
    weights = _bounded_unsigned_weights(hi - lo)
    folded = tuple(circuit.builder.auxiliary("rf") for _ in weights)
    terms = (*zip(word, coefficients), *((v, -w) for v, w in zip(folded, weights)))
    shift = constant - lo
    if binding in ("signed-carry", "balanced-carry"):
        add_signed_carry(circuit, carry_plan(terms, shift, coefficient_cap,
                                           direct_degree=direct_degree,
                                           balanced=binding == "balanced-carry"))
    else:
        # This fold has one signed digit per input. The usual carry
        # backend already exploits that sparsity before any CRT row.
        _ported_weighted_equality(circuit, [(v, a) for v, a in terms if a > 0],
                                  [(v, -a) for v, a in terms if a < 0],
                                  left_constant=shift)
    return dict(original_word=word, input_constant=constant, input_weights=coefficients,
                word=folded, weights=weights, origin=lo)


MIXED_LAYOUTS = ("both", "inline", "sum-only", "difference-only")


def _combine_folded_words(a, b, scale):
    weights = {}
    for packet, multiplier in ((a, 1), (b, scale)):
        for wire, weight in zip(packet["word"], packet["weights"]):
            weights[wire] = weights.get(wire, 0) + multiplier * weight
    items = tuple((w, v) for w, v in weights.items() if v)
    return dict(origin=a["origin"]+scale*b["origin"], word=tuple(w for w, _ in items),
                weights=tuple(v for _, v in items))


def _mixed_factor_packet(circuit, word, width, stride, layout="both"):
    """Fold alternating chunks once into E and O, then expose E+O and E-O."""
    phase_inputs = [[], []]
    phase_constants = [0, 0]
    for i in (0, width-1):
        phase_constants[(i // stride) & 1] += 1 << (i % stride)
    for i, wire in enumerate(word, 1):
        phase_inputs[(i // stride) & 1].append((wire, 1 << (i % stride)))
    phases = []
    for terms in phase_inputs:
        phases.append(literal_fold_word(circuit, [v for v, _ in terms], [w for _, w in terms]))
    if layout == "inline":
        even, odd = (_terminal_affine(t, c) for t, c in zip(phases, phase_constants))
        return {sign: _combine_folded_words(even, odd, sign) for sign in (1, -1)}
    results = {}
    signs = (1, -1) if layout == "both" else (1,) if layout == "sum-only" else (-1,)
    for sign in signs:
        shift = phase_constants[0] + sign * phase_constants[1]
        wires, weights, flips = [], [], []
        for phase, terminal in enumerate(phases):
            for place, (wire, flip) in enumerate(terminal):
                w = (1 if not phase else sign) << place
                if isinstance(wire, int):
                    shift += w * (wire ^ flip)
                    continue
                wires.append(wire)
                weights.append(w)
                flips.append(flip)
                if w < 0:
                    shift += w
        child = literal_fold_word(circuit, wires, weights, flips)
        results[sign] = _terminal_affine(child, shift)
    if len(signs) == 1:
        sign = signs[0]
        odd = _terminal_affine(phases[1], phase_constants[1])
        # From one materialized word E+sO, the other is E+sO-2sO.
        results[-sign] = _combine_folded_words(results[sign], odd, -2*sign)
    return results


ROOT_LAYOUTS = ("root-inline", "root-words", "cyclotomic-inline", "cyclotomic-words")
ROOT_ORDERS = (3, 4, 6)
_CYCLOTOMIC = {
    1: (-1, 1), 2: (1, 1), 3: (1, 1, 1),
    4: (1, 0, 1), 6: (1, -1, 1),
}


def _valid_cyclotomic(root, modulus, order):
    for index, polynomial in _CYCLOTOMIC.items():
        if order % index == 0 and sum(c*pow(root, i, modulus)
                                      for i, c in enumerate(polynomial)) % modulus == 0:
            return polynomial
    return None


def _power_remainders(polynomial, count):
    """Coefficient rows of 1,t,... modulo a monic integer polynomial."""
    r = (1,) + (0,) * (len(polynomial)-2)
    out = []
    for _ in range(count):
        out.append(r)
        r = tuple(x-r[-1]*p for x, p in zip((0, *r[:-1]), polynomial[:-1]))
    return out


def _materialize_affine_word(circuit, affine):
    wires, weights = [], []
    for wire, value in zip(affine["word"], affine["weights"]):
        for column, sign in signed_binary_digits(value):
            wires.append(wire)
            weights.append(sign << column)
    lower = affine["origin"] + sum(w for w in weights if w < 0)
    return _terminal_affine(literal_fold_word(circuit, wires, weights), lower)


def _root_factor_packet(circuit, word, width, stride, order, moduli, layout):
    """One factor pass for moduli where 2**stride has order dividing order."""
    inputs = [[] for _ in range(order)]
    constants = [0] * order
    for i in (0, width-1):
        constants[(i // stride) % order] += 1 << (i % stride)
    for i, wire in enumerate(word, 1):
        inputs[(i // stride) % order].append((wire, 1 << (i % stride)))
    phases = [_terminal_affine(literal_fold_word(circuit, [wire for wire, _ in terms],
                                                 [v for _, v in terms]), c)
              for terms, c in zip(inputs, constants)]
    unique, bases = {}, {}
    empty = dict(word=(), weights=(), origin=0)
    results = {}
    for m in moduli:
        root = pow(2, stride, m)
        # Exact order alone does NOT imply the cyclotomic identity over
        # Z/mZ: e.g. 4 mod 9 has order 3 but Phi_3(4) != 0 mod 9.
        phi = _valid_cyclotomic(root, m, order) if layout.startswith("cyclotomic") else None
        if phi is not None and phi not in bases:
            rows = _power_remainders(phi, order)
            forms = []
            for j in range(len(phi)-1):
                form = empty
                for phase, row in zip(phases, rows):
                    if row[j]:
                        form = _combine_folded_words(form, phase, row[j])
                forms.append(_materialize_affine_word(circuit, form))
            bases[phi] = forms
        features = bases[phi] if phi is not None else phases
        signature = tuple(_short_residue(pow(root, j, m), m) for j in range(len(features)))
        key = (phi, signature)
        if key not in unique:
            affine = empty
            for phase, v in zip(features, signature):
                affine = _combine_folded_words(affine, phase, v)
            if layout.endswith("-words"):
                affine = _materialize_affine_word(circuit, affine)
            unique[key] = affine
        results[m] = unique[key]
    return results


def possible_residue_packets(moduli, max_stride):
    """Distinct shared power strides, cheapest stride first for each leaf set."""
    if not 1 <= max_stride <= 128:
        raise ValueError("bounded stride range required")
    groups = {}
    for stride in range(1, max_stride + 1):
        for sign in (1, -1):
            group = tuple(m for m in moduli if pow(2, stride, m) == sign % m)
            if len(group) > 1:
                groups.setdefault(group, (stride, sign, group))
    return tuple(groups.values())


def carry_save_shared_crt_factoring_bqm(
    target: int,
    left_bits: int,
    right_bits: int,
    moduli: Sequence[int],
    *,
    coefficient_cap: int = 64,
    fold_copies: bool = True,
    project_factors: bool = True,
    row_search: bool = True,
    binding: str = "carry-save",
    residue_packets=(),
    direct_degree: int = 12,
    fold_backend: str = "equality",
    root_packets=(),
    direct_dyadic: bool = False,
    project_decoder_relations: bool = False,
    shared_decoder_folds: bool = False,
    decoder_fold_tail_trits: int | None = None,
):
    """Compose unit leaves into an exact odd, fixed-width multiplication verifier.

    Each constraint is separately nonnegative. On leaf zeros one may use
    the aligned copy representatives for arithmetic. Congruence on a
    covering LCM then gives integer equality throughout the factor box.
    No primes or factor witnesses are used in model construction.
    """
    return _build(target, left_bits, right_bits, moduli, coefficient_cap=coefficient_cap,
                  fold_copies=fold_copies, project_factors=project_factors, row_search=row_search,
                  require_full_coverage=True, binding=binding, residue_packets=residue_packets,
                  direct_degree=direct_degree, fold_backend=fold_backend, root_packets=root_packets,
                  direct_dyadic=direct_dyadic, project_decoder_relations=project_decoder_relations,
                  shared_decoder_folds=shared_decoder_folds, decoder_fold_tail_trits=decoder_fold_tail_trits)


def _build(target, left_bits, right_bits, moduli, *, coefficient_cap, fold_copies,
           project_factors, row_search, require_full_coverage, binding, residue_packets=(),
           direct_degree=12, unit_loader=compile_shared_inverse_leaf, index_witnesses=True,
           fold_backend="equality", root_packets=(), direct_dyadic=False,
           controller_loader=compile_shared_binary_controller_leaf, project_decoder_relations=False,
           pinned_unit_moduli=(), shared_decoder_folds=False, decoder_fold_tail_trits=None,
           decoder_row_mixes=(), decoder_fold_opposites=False, decoder_fold_remainder=False):
    if target <= 0 or left_bits < 2 or right_bits < 2 or coefficient_cap < 9:
        raise ValueError("positive target, factor widths >= 2, and adapter cap >= 9 required")
    if binding not in ("carry-save", "signed-carry", "balanced-carry", "hybrid-carry"):
        raise ValueError("unknown affine residue binding backend")
    if not 6 <= direct_degree <= 20:
        raise ValueError("direct square port degree budget must be in 6..20")
    if fold_backend not in ("equality", "literal-sum"):
        raise ValueError("unknown residue fold backend")
    if decoder_fold_tail_trits is not None and (
            not shared_decoder_folds or type(decoder_fold_tail_trits) is not int
            or not 1<=decoder_fold_tail_trits<=12):
        raise ValueError("a tail fold requires shared decoder folds and 1..12 trits")
    if (decoder_fold_opposites or decoder_fold_remainder) and not shared_decoder_folds:
        raise ValueError("alternate decoder fold requires shared decoder folds")
    moduli = tuple(dict.fromkeys(moduli))
    mixes = {}
    for m, side, multiplier in decoder_row_mixes:
        if (m not in moduli or m in mixes or side not in ("left", "right")
                or type(multiplier) is not int or not (0 < multiplier < m) or not project_factors):
            raise ValueError("row mix requires a unique projected modulus and a nonzero multiplier")
        mixes[m] = (side, multiplier)
    box_max = ((1 << left_bits) - 1) * ((1 << right_bits) - 1)
    if (target > box_max or not moduli or any(m < 2 for m in moduli)
            or (require_full_coverage and math.lcm(*moduli) <= box_max)):
        raise ValueError("require CRT moduli covering the complete factor box and target")
    if any(math.gcd(target, m) != 1 for m in moduli):
        raise ValueError("shared CRT requires a unit target at every selected modulus")
    words = {"left": tuple(f"p{i}" for i in range(1, left_bits - 1)),
             "right": tuple(f"q{i}" for i in range(1, right_bits - 1))}
    circuit = _PortedArithmeticBuilder()
    packets, by_modulus = [], {}
    for stride, sign, group, *options in residue_packets:
        layout = options[0] if options else "both"
        group = tuple(group)
        if (not 1 <= stride <= 128 or sign not in (-1, 0, 1)
                or len(options) > 1 or layout not in MIXED_LAYOUTS or (sign and options)
                or len(set(group)) != len(group) or len(group) < 2
                or any(m not in moduli or m in by_modulus for m in group)):
            raise ValueError("invalid, overlapping or incongruent fold packet")
        signs = {m: (1 if pow(2, stride, m) == 1
                     else -1 if pow(2, stride, m) == m-1 else 0) for m in group}
        if set(signs.values()) != ({sign} if sign else {-1, 1}):
            raise ValueError("invalid, overlapping or incongruent fold packet")
        if sign:
            folds = {side: _fold_factor_packet(circuit, words[side], width, stride, sign,
                                               coefficient_cap, binding, direct_degree, fold_backend)
                     for side, width in (("left", left_bits), ("right", right_bits))}
            by_modulus.update((m, folds) for m in group)
        else:
            folds = {side: _mixed_factor_packet(circuit, words[side], width, stride, layout)
                     for side, width in (("left", left_bits), ("right", right_bits))}
            by_modulus.update((m, {side: bank[pole] for side, bank in folds.items()})
                              for m, pole in signs.items())
        packets.append(dict(stride=stride, sign=sign, moduli=group, folds=folds, layout=layout))
    roots = []
    for stride, order, group, layout in root_packets:
        group = tuple(group)
        if (not 1 <= stride <= 48 or order not in ROOT_ORDERS or layout not in ROOT_LAYOUTS
                or len(group) < 2 or len(set(group)) != len(group)
                or any(m not in moduli or m in by_modulus or pow(2, stride*order, m) != 1
                       for m in group)
                or all(pow(2, 2*stride, m) == 1 for m in group)):
            raise ValueError("invalid, overlapping or incongruent root packet")
        phase_maps = {side: _root_factor_packet(circuit, words[side], width, stride, order, group, layout)
                      for side, width in (("left", left_bits), ("right", right_bits))}
        by_modulus.update((m, {side: branch[m] for side, branch in phase_maps.items()}) for m in group)
        # Root packets need no result-bit seeds in witness construction;
        # they are entirely computed by replaying the same prefix gates.
        roots.append(dict(stride=stride, order=order, moduli=group, layout=layout))
    fold_operation_count = len(circuit.builder.operations)
    leaves, prefix_copy_edges = [], []
    for index, modulus in enumerate(moduli):
        unit = unit_loader(modulus, coefficient_cap=coefficient_cap)
        prefix = _dyadic_prefix(unit) if direct_dyadic and modulus not in by_modulus else None
        if (direct_dyadic and modulus not in pinned_unit_moduli
                and modulus not in by_modulus and 4 <= modulus <= 4096
                and not modulus & (modulus-1) and (not prefix or prefix[0] < modulus)):
            try:
                controller = controller_loader(modulus)
            except ValueError as error:
                if "no published finite binary-controller" not in str(error):
                    raise
            else:
                other_prefix = _dyadic_prefix(controller)
                if other_prefix and max(map(abs, controller["coefficients"])) <= coefficient_cap:
                    unit, prefix = controller, other_prefix
        leaf = _scale_around_prefix(unit, target, prefix)
        (decoders, pairs) = _adapter_decoders(leaf, fold_copies, project_decoder_relations)
        code = tuple(circuit.builder.auxiliary(f"sc{index}_") for _ in range(leaf["variables"]))
        _add_zero_auxiliary_qubo_certificate(circuit.builder, code, unit["coefficients"])
        binding_code = code
        fold_start = len(circuit.builder.operations)
        if shared_decoder_folds and prefix is None and "ternary_shifted_series" in leaf:
            exponent = leaf["ternary_shifted_series"]["exponent"]
            divisor = 1 if decoder_fold_tail_trits is None else 3**max(0,exponent-decoder_fold_tail_trits)
            binding_code, decoders = _fold_common_decoder(
                circuit, code, decoders, modulus, leaf["target"], coefficient_cap,divisor=divisor,
                use_remainder=decoder_fold_remainder)
            if decoder_fold_opposites:
                # On the other shared group Y uses the negative of the same
                # literal sum. Same-sign terms already folded are untouched
                # for these odd prime powers. This also preserves the offset.
                binding_code, decoders = _fold_common_decoder(
                    circuit, binding_code, decoders, modulus, -leaf["target"], coefficient_cap,
                    divisor=divisor,use_remainder=decoder_fold_remainder)
        decoder_fold = (fold_start,len(circuit.builder.operations))
        plans, binding_moduli = {}, {}
        factor_words, lifts, decoder_rows = {}, {}, {}
        for side, width in (("left", left_bits), ("right", right_bits)):
            offset, weights = decoders[side]
            fold = by_modulus.get(modulus, {}).get(side)
            factor_words[side] = fold["word"] if fold else words[side]
            lift = (fold["origin"], fold["weights"]) if fold else None
            side_modulus = modulus
            if prefix and side == prefix[1]:
                wires, lift, offset, weights, copies = _prefix_residual(
                    circuit, prefix, width, words[side], code, offset, weights)
                factor_words[side] = wires
                prefix_copy_edges.extend(copies)
                side_modulus //= prefix[0]
            binding_moduli[side] = side_modulus
            lifts[side], decoder_rows[side] = lift, (offset, weights)
        if modulus in mixes:
            if prefix is not None:
                raise ValueError("row mix cannot replace a truncated binary prefix row")
            side, multiplier = mixes[modulus]
            other = "left" if side == "right" else "right"
            for s, width in (("left", left_bits), ("right", right_bits)):
                if lifts[s] is None:
                    lifts[s] = ((1 + pow(2, width-1, modulus)) % modulus,
                                tuple(pow(2,i,modulus) for i in range(1,width-1)))
            factor_words[side], lifts[side], decoder_rows[side] = _subtract_binding_row(
                modulus, (factor_words[side],lifts[side],decoder_rows[side]),
                (factor_words[other],lifts[other],decoder_rows[other]),multiplier)
        for side, width in (("left", left_bits), ("right", right_bits)):
            side_modulus = binding_moduli[side]
            if side_modulus == 1:
                continue
            plans[side] = _row_plan(side_modulus, width, *decoder_rows[side],
                                    project_factors=project_factors, row_search=row_search,
                                    alternatives=4 if binding == "hybrid-carry" else 1,
                                    factor_lift=lifts[side])
        used = {i for plan in plans.values() if not plan["impossible"]
                for i, w in enumerate(plan["code_weights"]) if w}
        ports = list(binding_code)
        neutral = 0
        for i in sorted(used):
            # An ordinary equality adds one to the binary diagonal. Use
            # the field-neutral copy cell only where that would exceed cap.
            if circuit.builder.linear.get(binding_code[i], 0) + 1 > coefficient_cap:
                ports[i] = _neutral_tap(circuit, binding_code[i])
                neutral += 1
            else:
                circuit.use(binding_code[i])
        bindings = {}
        for side, plan in plans.items():
            args = (circuit, binding_moduli[side], factor_words[side], ports, plan, f"sq{index}_",
                    coefficient_cap, direct_degree)
            bindings[side] = (_hybrid_row(*args) if binding == "hybrid-carry"
                              else _bind_row(*args, binding))
        # Index the unchanged zero chart by its potentially scaled left
        # decoder. One exact word per unit residue is sufficient.
        seen = {}
        if index_witnesses:
            for value in unit["verification"]["all_zero_words"]:
                residue = (leaf["left_offset"] + sum(w for j, w in enumerate(leaf["left_weights"])
                                                      if value >> j & 1)) % modulus
                seen.setdefault(residue, value)
            if len(seen) != unit["verification"]["unit_pairs"]:
                raise ValueError("shared leaf zero chart lacks certified coverage")
        leaves.append(dict(modulus=modulus, code=code, decoders=decoders, bindings=bindings,
                           binding_code=binding_code, decoder_fold=decoder_fold,
                           factor_words=factor_words,
                           decoder_row_mix=mixes.get(modulus),
                           binding_moduli=binding_moduli, dyadic_prefix=prefix,
                           words_by_left_residue=seen, folded_pairs=pairs,
                           adapter_port_indices=sorted(used), neutral_taps=neutral))
    bqm = circuit.builder.bqm()
    if max(max(map(abs, bqm.linear.values()), default=0),
           max(map(abs, bqm.quadratic.values()), default=0)) > coefficient_cap:
        raise RuntimeError("assembled shared CRT exceeds the requested binary coefficient cap")
    for leaf in leaves:
        leaf["leaf_degree"] = max((bqm.degree(v) for v in leaf["code"] if v in bqm.variables), default=0)
    return bqm, dict(target=target, factor_bits=(left_bits, right_bits), words=words,
                     prefix_copy_edges=tuple(prefix_copy_edges),
                     operations=circuit.builder.operations, variables=tuple(bqm.variables),
                     moduli=moduli, leaves=leaves, binding=binding, residue_packets=packets,
                     direct_degree=direct_degree, fold_backend=fold_backend,
                     fold_operation_count=fold_operation_count, root_packets=roots)


def _weighted_power_cover(groups, coverage_needed):
    """Exact integer capacity DP. One largest power per distinct prime."""
    # capacity -> (sum standalone prices, block count, selected moduli)
    frontier = {1: (0, 0, ())}
    for choices in groups:
        candidates = dict(frontier)
        for modulus, variables in choices:
            for covered, rank in frontier.items():
                coverage = min(coverage_needed, covered * modulus)
                new = (rank[0] + variables, rank[1] + 1, (*rank[2], modulus))
                if coverage not in candidates or new < candidates[coverage]:
                    candidates[coverage] = new
        frontier = {}
        best = None
        for capacity in sorted(candidates, reverse=True):
            rank = candidates[capacity]
            if best is None or rank < best:
                frontier[capacity] = best = rank
    if coverage_needed not in frontier:
        raise ValueError("shared catalog does not cover the requested factor box at this cap")
    return frontier[coverage_needed]


def shared_crt_atomic_inventory(target, coefficient_cap=64, exclude_moduli=()):
    """Return canonical unit modulus -> prime base for cap-eligible rows."""
    from sympy import factorint
    moduli, excluded = set(), set(exclude_moduli)
    for path in (SHARED_CATALOG, SHARED_MAXQ2_CATALOG):
        payload = json.loads(path.read_bytes())
        for entry in (*payload["entries"], *payload.get("coefficient_frontier_variants", ())):
            m = entry["modulus"]
            if (m not in excluded and math.gcd(m, target) == 1
                    and max(map(abs, entry["coefficients"])) <= coefficient_cap):
                moduli.add(m)
    priced = {}
    for m in sorted(moduli):
        factors = factorint(m)
        if len(factors) == 1:
            priced[m] = int(next(iter(factors)))
    return priced


def plan_shared_crt_cover(target, left_bits, right_bits, *, coefficient_cap=64,
                          exclude_moduli=(), binding="carry-save", direct_degree=12):
    """Price audited unit blocks, including their adapters, before choosing a cover.

    Selection minimizes the sum of the actual standalone logical counts in the
    atomic shared catalog, not the leaf widths or floating-point log coverage.
    Assembly still independently checks actual coverage and coefficient bounds.
    """
    needed = ((1 << left_bits) - 1) * ((1 << right_bits) - 1) + 1
    priced = shared_crt_atomic_inventory(target, coefficient_cap, exclude_moduli)
    if math.lcm(*priced) < needed:
        raise ValueError("shared catalog does not cover the requested factor box at this cap")
    groups = {}
    costs = {}
    for m, prime in priced.items():
        block, _ = _build(target, left_bits, right_bits, (m,), coefficient_cap=coefficient_cap,
                        fold_copies=True, project_factors=True, row_search=True,
                        require_full_coverage=False, binding=binding, direct_degree=direct_degree,
                        index_witnesses=False)
        cost = len(block.variables)
        costs[m] = cost
        groups.setdefault(prime, []).append((m, cost))
    bound, _, selected = _weighted_power_cover(groups.values(), needed)
    if math.lcm(*selected) < needed:
        raise AssertionError("exact capacity planner produced insufficient cover")
    return selected, dict(standalone_variable_price=bound, required_lcm=needed, prices=costs)


def _replay_witness_operations(sample, operations):
    def value_of(wire):
        return wire if isinstance(wire, int) else sample[wire]

    for kind, *args in operations:
        if kind == "copy":
            old, new = args
            sample[new] = value_of(old)
        elif kind == "neutral_copy":
            old, new, middle = args
            sample[new] = value_of(old)
            sample[middle] = 1 - sample[new]
        elif kind == "adder":
            inputs, low, high = args
            value = sum(map(value_of, inputs))
            sample[low], sample[high] = value & 1, value >> 1
        elif kind == "literal_adder":
            inputs, low, high = args
            value = sum(value_of(v) ^ flip for v, flip in inputs)
            if (sample.setdefault(low, value & 1) != (value & 1)
                    or sample.setdefault(high, value >> 1) != (value >> 1)):
                raise ValueError("literal carry witness contradicts the folded word")
        elif kind == 'decoder_remainder':
            wires,coefficients,m,output,weights,quotient,qweights,qlo=args
            q,r=divmod(sum(value_of(v)*w for v,w in zip(wires,coefficients,strict=True)),m)
            for ports, value, radix in ((output,r,weights),(quotient,q-qlo,qweights)):
                for v,b in zip(ports,_encode_bounded_value(value,radix),strict=True):
                    if sample.setdefault(v,b)!=b:
                        raise ValueError('inconsistent modular decoder witness')
        elif kind == "signed_block_carry":
            row, c, base, incoming, incoming_weights, origin, out, weights, out_origin = args
            total = c + origin + sum(value_of(w)*v for w, v in (*row, *zip(incoming, incoming_weights)))
            value, remainder = divmod(total, base)
            if remainder:
                raise ValueError("witness violates carry-chain integrality")
            sample.update(zip(out, encode_signed_carry(value, out_origin, weights)))
        else:
            raise AssertionError(f"unexpected binding operation: {kind}")


def carry_save_shared_crt_witness(metadata, left_value, right_value):
    """Construct a zero-energy witness; only this path knows the factors."""
    if left_value * right_value != metadata["target"]:
        raise ValueError("witness factors do not multiply to target")
    sample = {}
    for value, width, side in zip((left_value, right_value), metadata["factor_bits"], ("left", "right")):
        if value < 0 or value % 2 != 1 or value.bit_length() != width:
            raise ValueError("witness is not odd exact-width")
        sample.update((v, value >> i & 1) for i, v in enumerate(metadata["words"][side], 1))
    for packet in metadata.get("residue_packets", ()):
        if not packet["sign"]:
            # Mixed folds are computed by their literal circuit, which
            # has no externally seeded result digits.
            continue
        for fold in packet["folds"].values():
            total = fold["input_constant"] + sum(
                sample[v] * w for v, w in zip(fold["original_word"], fold["input_weights"]))
            if "literal_terminal" not in fold:
                sample.update(zip(fold["word"], _encode_bounded_value(total-fold["origin"], fold["weights"])))
            else:
                folded = total - fold["lower"]
                for j, (wire, flip) in enumerate(fold["literal_terminal"]):
                    bit = ((folded >> j) & 1) ^ flip
                    if isinstance(wire, int):
                        if bit != wire:
                            raise ValueError("literal fold witness contradicts an output constant")
                    elif sample.setdefault(wire, bit) != bit:
                        raise ValueError("literal fold reused an incompatible input bit")
    pivot = metadata.get("fold_operation_count", 0)
    operations = metadata["operations"]
    _replay_witness_operations(sample, operations[:pivot])
    for leaf in metadata["leaves"]:
        m = leaf["modulus"]
        word = leaf["words_by_left_residue"][left_value % m]
        bits = tuple(word >> i & 1 for i in range(len(leaf["code"])))
        sample.update(zip(leaf["code"], bits))
        if leaf.get("decoder_fold"):
            start,stop = leaf["decoder_fold"]
            _replay_witness_operations(sample,operations[start:stop])
        binding_bits = tuple(sample[v] for v in leaf.get("binding_code",leaf["code"]))
        for side, row in leaf["bindings"].items():
            if row["impossible"]:
                raise ValueError("certified factor contradicts the binding interval")
            total = row["shifted_constant"]
            total += sum(sample[wire] * w for wire, w in zip(leaf["factor_words"][side], row["factor_weights"]))
            total -= sum(bit * w for bit, w in zip(binding_bits, row["code_weights"]))
            quotient, remainder = divmod(total, leaf.get("binding_moduli", {}).get(side, m))
            if remainder:
                raise ValueError("certified word does not match factor residues")
            sample.update(zip(row["quotient"], _encode_bounded_value(quotient, row["quotient_weights"])))

    _replay_witness_operations(sample, operations[pivot:])
    return {wire: sample[wire] for wire in metadata["variables"]}
