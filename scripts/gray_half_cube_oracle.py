"""Exact bounded-memory half-cube separation using Gray-code updates.

Updating the right half flips one bit, so the left-dependent cross energy
changes by one cached vector. This avoids a dense cross matrix product for
each energy batch. Width30 uses at most32768 rows per half and262144 scalar
energies per batch; it never allocates the full cube or its feature matrix.
Explicit31/32-bit opt-ins permit65536 rows per half but keep exactly
the same262144-energy batch ceiling. The default30-bit guard is unchanged.
"""
from itertools import combinations
import time
import numpy as np
from scripts.polish_streaming_fixed_leaf import features


class GrayHalfCubeOracle:
    def __init__(self, case, batch=8, *, maximum_width=30):
        n = case['width']
        if maximum_width not in (30,31,32) or type(n) is not int or not 1 <= n <= maximum_width or not 1 <= batch <= 32:
            raise ValueError('finite30-bit Gray half-cube guard required')
        m = case['modulus']
        if not 2 <= m <= 65536:
            raise ValueError('finite arithmetic-label modulus required')
        for side in ('left', 'right'):
            weights = case[side+'_weights']
            if len(weights) != n or any(int(v) != v or not 0 <= v < m for v in weights):
                raise ValueError('bounded exact arithmetic decoder weights required')
            if not 0 <= case[side+'_offset'] < m:
                raise ValueError('canonical offset required')
        self.case = case
        self.a = (n+1)//2
        self.b = n-self.a
        self.batch = min(batch, 262144//(1 << self.a))
        self.lb, self.lf = features(np.arange(1 << self.a, dtype=np.uint64), self.a)
        self.rb, self.rf = features(np.arange(1 << self.b, dtype=np.uint64), self.b)
        self.lb = self.lb.astype(np.int64)
        self.rb = self.rb.astype(np.int64)
        self.lf = self.lf.astype(np.int64)
        self.rf = self.rf.astype(np.int64)
        self.lL = self.lb@np.asarray(case['left_weights'][:self.a], dtype=np.int64)
        self.rL = self.rb@np.asarray(case['left_weights'][self.a:], dtype=np.int64)
        self.lR = self.lb@np.asarray(case['right_weights'][:self.a], dtype=np.int64)
        self.rR = self.rb@np.asarray(case['right_weights'][self.a:], dtype=np.int64)

    def scan(self, q, *, exact=False, batch=512, deadline=None, early_violations=False):
        n = self.case['width']
        if len(q) != n*(n+1)//2+1 or not 1 <= batch <= 2048 or not np.all(np.isfinite(q)):
            raise ValueError('complete finite quadratic point and bounded cut batch required')
        if exact and (any(int(v) != v for v in q) or sum(map(abs, map(int, q))) >= 2**60):
            raise ValueError('safe exact integer point required')
        dtype = np.int64 if exact else float
        pairs = dict(zip(combinations(range(n), 2), q[n:-1]))
        cross = np.zeros((self.a, self.b), dtype=dtype)
        lp = {}
        rp = {}
        for (i, j), value in pairs.items():
            if j < self.a:
                lp[i, j] = value
            elif i >= self.a:
                rp[i-self.a, j-self.a] = value
            else:
                cross[i, j-self.a] = value
        ql = np.asarray([*q[:self.a], *(lp.get(ij, 0) for ij in combinations(range(self.a), 2)), q[-1]], dtype=dtype)
        qr = np.asarray([*q[self.a:n], *(rp.get(ij, 0) for ij in combinations(range(self.b), 2)), 0], dtype=dtype)
        el = self.lf@ql
        er = self.rf@qr
        coupled = self.lb.astype(dtype)@cross
        current = np.zeros(len(self.lb), dtype=dtype)
        energy_buffer = np.empty((len(self.lb), self.batch), dtype=dtype)
        previous = 0
        bad = []
        zeros = []
        minimum = None
        invalid_min = None
        visited = 0
        m = self.case['modulus']
        for start in range(0, 1 << self.b, self.batch):
            if deadline is not None and time.monotonic() >= deadline:
                return None, dict(status='verification_timeout', assignments=visited)
            stop = min(start+self.batch, 1 << self.b)
            gray_words = [word ^ (word >> 1) for word in range(start, stop)]
            energy = energy_buffer[:, :stop-start]
            for j, word in enumerate(gray_words):
                flipped = word ^ previous
                if flipped:
                    axis = flipped.bit_length()-1
                    if word & flipped:
                        current += coupled[:, axis]
                    else:
                        current -= coupled[:, axis]
                energy[:, j] = el+er[word]+current
                previous = word
            left = (self.case['left_offset']+self.lL[:, None]+self.rL[gray_words]) % m
            right = (self.case['right_offset']+self.lR[:, None]+self.rR[gray_words]) % m
            bounds = (left*right % m != 1).astype(np.int8)
            deficit = bounds-energy
            ii, jj = np.nonzero(deficit > (0 if exact else 1e-7))
            if len(ii) > batch:
                pick = np.argpartition(deficit[ii, jj], -batch)[-batch:]
                ii, jj = ii[pick], jj[pick]
            bad.extend((float(deficit[i, j]), int(i)+(gray_words[int(j)] << self.a)) for i, j in zip(ii, jj))
            bad = sorted(bad, reverse=True)[:batch]
            if early_violations and len(bad) >= batch:
                # A refutation needs only valid counterexamples. A positive
                # still traverses every batch and returns assignments==2**n.
                return [w for _, w in bad], dict(status='violated', assignments=visited+energy.size,
                    integer_arithmetic=exact, complete_cube_scanned=False,
                    early_counterexample_return=True, complete_feature_matrix_allocated=False,
                    maximum_half_cube_rows=max(len(self.lb),len(self.rb)),
                    maximum_energy_batch_rows=len(self.lb)*self.batch)
            low = float(energy.min())
            minimum = low if minimum is None else min(minimum, low)
            invalid = energy[bounds != 0]
            if len(invalid):
                low = float(invalid.min())
                invalid_min = low if invalid_min is None else min(invalid_min, low)
            if exact:
                zi, zj = np.nonzero(energy == 0)
                zeros.extend(int(i)+(gray_words[int(j)] << self.a) for i, j in zip(zi, zj))
                if len(zeros) > 65536:
                    raise ValueError('finite zero-witness guard exceeded')
            visited += energy.size
        return [w for _, w in bad], dict(status='violated' if bad else 'verified', assignments=visited,
            integer_arithmetic=exact, minimum_energy=minimum, minimum_invalid_energy=invalid_min,
            all_zero_words=sorted(zeros) if exact else [], complete_feature_matrix_allocated=False,
            maximum_half_cube_rows=max(len(self.lb), len(self.rb)),
            maximum_energy_batch_rows=len(self.lb)*self.batch,
            cross_energy_method='one_exact_cached_vector_per_Gray_bit_flip')
