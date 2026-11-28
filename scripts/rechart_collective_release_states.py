"""Use two measured root cells as coordinates, then retire decoder-zero states.

All unimodular two-coordinate pivots of these TWO fixed forms are enumerated.
This is a finite rechart grammar, not all possible coordinates. Retained zeros
are preserved exactly; they are only a partial inverse teacher. Direct native
quadratic cube certificates exclude a teacher, not other transversals/compilers.
No coefficient cap is imposed in this screening and no catalog is mutated.
"""
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction, replay_farkas


def root_form(cell, width):
    specs={'signed_NAE3':(3,1),'signed_central5_count2or3':(5,2),'weighted6_count3or4':(6,3),
           'signed_MAJ3_output':(4,0)}
    if cell['kind'] not in specs:raise ValueError('a known two-adjacent-root cell is required')
    size,root=specs[cell['kind']]
    axes = cell['axes']; flips = cell['flips']
    weights=cell.get('weights',(1,1,1,-2) if cell['kind']=='signed_MAJ3_output' else [1]*size)
    if len(axes) != size or len(set(axes)) != size or len(flips) != size or len(weights)!=size:
        raise ValueError('aligned distinct literal axes required')
    row = [0] * width
    for axis, flip,weight in zip(axes, flips,weights):
        if not 0 <= axis < width or flip not in (0, 1):
            raise ValueError('bounded literal axis required')
        row[axis] = weight*(1 - 2 * flip)
    return sum(w*f for w,f in zip(weights,flips)) - root, tuple(row)


def transform_word(word, pivots, forms, kept_axes):
    values = [(word >> i) & 1 for i in range(len(forms[0][1]))]
    replacements = [constant + sum(a * b for a, b in zip(row, values))
                    for constant, row in forms]
    if any(value not in (0, 1) for value in replacements):
        raise ValueError('required zero is outside the binary root-cell chart')
    for axis, value in zip(pivots, replacements):
        values[axis] = value
    return sum(values[axis] << i for i, axis in enumerate(kept_axes))


def rewrite_decoder(weights, offset, modulus, pivots, forms):
    """Exact integer change of coordinates; both forward identities replay."""
    if len(forms)==len(pivots)==1:
        i=pivots[0];constant,A=forms[0]
        if abs(A[i])!=1:raise ValueError('integer unimodular pivot required')
        factor=weights[i]//A[i];new=tuple((factor if j==i else w-factor*A[j])%modulus for j,w in enumerate(weights))
        new_offset=(offset-factor*constant)%modulus
        if (any(((new[j] if j!=i else 0)+new[i]*A[j]-weights[j])%modulus for j in range(len(weights)))
                or (new_offset+new[i]*constant-offset)%modulus):raise ValueError('exact affine decoder identity failed')
        return new,new_offset
    i, j = pivots
    c0, A = forms[0]; c1, B = forms[1]
    determinant = A[i] * B[j] - A[j] * B[i]
    if abs(determinant) != 1:
        raise ValueError('integer unimodular pivot required')
    # row = (w_i,w_j) times the inverse of the two-by-two pivot matrix.
    row0 = (weights[i] * B[j] - weights[j] * B[i]) // determinant
    row1 = (-weights[i] * A[j] + weights[j] * A[i]) // determinant
    new = [(w - row0 * a - row1 * b) % modulus for w, a, b in zip(weights, A, B)]
    new[i] = row0 % modulus; new[j] = row1 % modulus
    new_offset = (offset - row0 * c0 - row1 * c1) % modulus
    reconstructed = [new[k] if k not in pivots else 0 for k in range(len(weights))]
    for k in range(len(weights)):
        reconstructed[k] = (reconstructed[k] + new[i] * A[k] + new[j] * B[k]) % modulus
    if tuple(reconstructed) != tuple(weights) or (new_offset + new[i]*c0 + new[j]*c1) % modulus != offset:
        raise ValueError('exact affine decoder identity failed')
    return tuple(new), new_offset


def rechart_cases(base, forms, *, require_retirement=True):
    """Enumerate finite coordinate changes, optionally including COPY-only savings.

    A shared state becoming single-operand can save a counted port without
    retiring a native coordinate. Keep the historical retirement-only default
    for reproducible old censuses; explicitly opt in to the broader grammar.
    """
    n = base['width']; m = base['modulus']; old_words = tuple(base['selected'])
    if len(forms) not in (1,2) or any(len(row) != n for _, row in forms):
        raise ValueError('one or two aligned affine forms required')
    live = tuple(i for i in range(n) if any(row[i] for _, row in forms))
    answers = {}; statistics = dict(pivot_pairs=0,unimodular_pairs=0,retiring_derivations=0)
    for pivots in combinations(live, len(forms)):
        statistics['pivot_pairs'] += 1
        A=forms[0][1]
        determinant=A[pivots[0]] if len(forms)==1 else A[pivots[0]]*forms[1][1][pivots[1]]-A[pivots[1]]*forms[1][1][pivots[0]]
        if abs(determinant)!=1:
            continue
        statistics['unimodular_pairs'] += 1
        L, lo = rewrite_decoder(base['left_weights'],base['left_offset'],m,pivots,forms)
        R, ro = rewrite_decoder(base['right_weights'],base['right_offset'],m,pivots,forms)
        retired = tuple(i for i in range(n) if not L[i] and not R[i])
        if require_retirement and not retired:
            continue
        statistics['retiring_derivations'] += bool(retired)
        kept = tuple(i for i in range(n) if i not in retired)
        mapped = tuple(transform_word(w,pivots,forms,kept) for w in old_words)
        L = tuple(L[i] for i in kept); R = tuple(R[i] for i in kept)
        # Canonicalize axis permutations, preserving exact old-row correspondence.
        columns = tuple(sum((w >> i & 1) << j for j,w in enumerate(mapped)) for i in range(len(kept)))
        order = tuple(sorted(range(len(kept)),key=lambda i:(L[i],R[i],columns[i])))
        selected = tuple(sorted({sum((w >> i & 1) << j for j,i in enumerate(order)) for w in mapped}))
        case = dict(modulus=m,width=len(kept),left_offset=lo,right_offset=ro,
                    left_weights=tuple(L[i] for i in order),right_weights=tuple(R[i] for i in order),selected=selected)
        key = hashlib.sha256(json.dumps(case,sort_keys=True).encode()).hexdigest()
        derivation = dict(pivots=pivots,retired_axes=retired,kept_old_axes=tuple(kept[i] for i in order))
        if key in answers:
            answers[key]['derivations'].append(derivation)
            continue
        answers[key] = dict(id=key,case=case,derivations=[derivation],
            target_counted_variables=8+sum(bool(v) for v in L)+sum(bool(v) for v in R),
            actual_required_zero_words=len(selected))
    return sorted(answers.values(),key=lambda d:(d['target_counted_variables'],d['id'])),statistics


def run(source,face_proof,mode_proof,cells,output,*,maximum_triples=500000):
    started = time.monotonic()
    face = json.loads(face_proof.read_text()); mode = json.loads(mode_proof.read_text()); library = json.loads(cells.read_text())
    if (face['source_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest()
            or library['source_face_sha256'] != hashlib.sha256(face_proof.read_bytes()).hexdigest()
            or library['mode_sha256'] != hashlib.sha256(mode_proof.read_bytes()).hexdigest()):
        raise ValueError('different frozen source, face or root-cell census')
    base = dict(face['core_decoder']); removed = set(mode['released_words'])
    base['selected'] = tuple(sorted(set(face['zero_face']['selected_zero_words'])-removed))
    if base['width'] != 25 or len(base['selected']) != 496 or len(library['matching_release_cells']) != 2:
        raise ValueError('current measured25-state/496-zero/two-cell experiment required')
    forms = tuple(root_form(cell,base['width']) for cell in library['matching_release_cells'])
    cases,statistics = rechart_cases(base,forms)
    report = dict(format='cryptoqubo.collective-root-cell-recharts.v1',status='screening',
        source_sha256=face['source_sha256'],source_face_sha256=library['source_face_sha256'],
        forms=forms,grammar='all unimodular pivot pairs for these two fixed forms; retire all decoder-zero axes; quotient axis permutations',
        statistics=statistics,cases=cases,public_catalog_mutated=False,
        complete_inverse_leaf_and_uniform_compiler_NOT_claimed=True)
    def save():
        report['seconds'] = time.monotonic()-started; atomic_json(output,report)
    save()
    for record in cases:
        case = record['case']; m = case['modulus']
        if len(case['selected']) != 496:
            raise ValueError('different inverse prefixes collided under the rechart')
        for word in case['selected']:
            operands = [(case[side+'_offset']+sum(v*(word>>i&1) for i,v in enumerate(case[side+'_weights'])))%m for side in ('left','right')]
            if operands[0]*operands[1]%m != 1:
                raise ValueError('required zero became arithmetically invalid')
        proof = find_parity_cube_obstruction(case,maximum_triples=maximum_triples,maximum_width=25,require_all_invalid=False)
        record.update(status='exact_retained_teacher_excluded' if proof else 'native_cube_screen_survivor_NOT_LP_feasible',exact_proof=proof)
        if proof is not None:
            record['independent_scalar_replay'] = replay_farkas(case,proof)
        save()
    report['status'] = 'finite_rechart_screen_complete'; save()
    print(dict(status=report['status'],statistics=statistics,cases=len(cases),
               survivors=sum(c['exact_proof'] is None for c in cases),seconds=report['seconds']),flush=True)
    return report


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','mode-proof','cells','output'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-triples',type=int,default=500000);a=p.parse_args()
    run(a.source,a.face_proof,a.mode_proof,a.cells,a.output,maximum_triples=a.maximum_triples)
