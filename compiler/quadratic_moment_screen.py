"""Exact moment obstruction and spectral seeds for a two-count-bit band.

Gray(S)=bit1(S) XOR bit2(S),0<=S<=7,is1exactly for2<=S<=5.
Its sign is the sign of(2S-3)*(11-2S),a quadratic in the input
features when S is affine. Equal conditional moments through degree2
therefore exclude this fixed-label band family,not all two-output QUBOs.
Spectral directions are heuristic seeds;every positive is integer-replayed.
"""
from itertools import combinations
import numpy as np


def features(B):
    B = np.asarray(B, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
            or np.any((B != 0) & (B != 1))):
        raise ValueError('bounded literal Boolean care required')
    cols = [int.from_bytes(np.packbits(v.astype(np.uint8), bitorder='little').tobytes(), 'little') for v in B.T]
    pairs = list(combinations(range(B.shape[1]), 2))
    return dict(rows=len(B), variables=B.shape[1], columns=cols, pairs=pairs,
                products=[cols[i] & cols[j] for i, j in pairs])


def analyze(data, labels):
    rows = data['rows']; n = data['variables']
    if type(labels) is not int or not 0 <= labels < 1 << rows:
        raise ValueError('literal aligned Boolean labels required')
    n1 = labels.bit_count(); n0 = rows-n1
    if not n0 or not n1:
        raise ValueError('both classes required for a moment discriminator')
    first = [n1*c.bit_count()-rows*(c & labels).bit_count() for c in data['columns']]
    second = [n1*c.bit_count()-rows*(c & labels).bit_count() for c in data['products']]
    equal = not any(first) and not any(second)
    K = np.zeros((n, n), dtype=np.int64)
    for (i, j), value in zip(data['pairs'], second):
        K[i, j] = K[j, i] = 4*value-2*first[i]-2*first[j]
    score = float(np.linalg.norm(K.astype(float)))/(n0*n1)
    return dict(status=('exact_equal_degree2_class_moments' if equal else 'nonzero_moments_NOT_band_feasibility'),
        class_sizes=[n0, n1], first_moment_numerators=first, second_moment_numerators=second,
        first_nonzero_moment_degree=(1 if any(first) else 2 if any(second) else None),
        centered_spin_contrast=K, normalized_spin_contrast_Frobenius=score,
        strict_quadratic_separator_excluded=equal,
        two_bit_affine_count_band_excluded=equal,
        arbitrary_multioutput_QUBOs_excluded=False)


def spectral_candidates(B, H, *, directions=4, scales=12):
    B = np.asarray(B, dtype=np.int64); H = np.asarray(H, dtype=np.int64)
    if H.shape != (len(B),) or np.any((H != 0) & (H != 1)) or not 1 <= directions <= 8 or not 1 <= scales <= 32:
        raise ValueError('bounded aligned spectral seed search required')
    data = features(B)
    labels = int.from_bytes(np.packbits(H.astype(np.uint8), bitorder='little').tobytes(), 'little')
    audit = analyze(data, labels)
    if audit['two_bit_affine_count_band_excluded']:
        return dict(status='exact_moment_band_exclusion', seeds=[], positive=None)
    eigenvalues, vectors = np.linalg.eigh(audit['centered_spin_contrast'].astype(float))
    order = sorted(range(len(eigenvalues)), key=lambda i:abs(eigenvalues[i]), reverse=True)[:directions]
    seeds = []; seen = set(); positive = None
    for index in order:
        v = vectors[:, index]; largest = float(np.max(np.abs(v)))
        if largest < 1e-12:
            continue
        for scale in range(1, scales+1):
            rounded = np.rint(v*scale/largest).astype(np.int64)
            for sign in (1, -1):
                weights = sign*rounded
                for center in range(1, 14):
                    if (center-int(weights.sum())) % 2:
                        continue
                    offset = (center-int(weights.sum()))//2
                    f = (offset, *map(int, weights))
                    if f in seen:
                        continue
                    seen.add(f); S = offset+B @ weights
                    if np.any((S < 0) | (S > 7)):
                        continue
                    output = ((S//2) ^ (S//4)) & 1
                    errors = min(int(np.count_nonzero(output != H)), int(np.count_nonzero((1-output) != H)))
                    item = dict(form=list(f), mismatches=errors, source_eigenvalue=float(eigenvalues[index]), center=center)
                    seeds.append(item)
                    if errors == 0:
                        phase = int(np.any(output != H))
                        positive = dict(form=list(f), output_phase=phase, physical_output_cost=2,
                            complete_care_integer_range_and_Gray_labels_verified=True)
                        break
                if positive is not None:
                    break
            if positive is not None:
                break
        if positive is not None:
            break
    seeds.sort(key=lambda row:(row['mismatches'], sum(map(abs,row['form'])), tuple(row['form'])))
    return dict(status='exact_full_care_spectral_band_positive' if positive is not None else 'spectral_seeds_NOT_infeasibility',
                seeds=seeds[:16], positive=positive)
