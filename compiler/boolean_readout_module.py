"""Exact fast affine readout module on a finite Boolean word chart.

Choose a full-mod-2-rank row minor, invert that small matrix using the
existing exact implementation, and verify BOTH inverse identities. Full
chart membership is then an integer vectorized residual check. No Boolean
columns are dropped on a mod-2 dependence; deficient modules are deferred.
"""
import numpy as np
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient


def packed(bits):
    values = np.asarray(bits)
    if values.ndim != 1 or np.any((values != 0) & (values != 1)):
        raise ValueError('exact Boolean column required')
    return int.from_bytes(np.packbits(values.astype(np.uint8), bitorder='little').tobytes(), 'little')


def unpacked(column, count):
    if type(column) is not int or column < 0 or column >> count:
        raise ValueError('bounded exact packed Boolean column required')
    data = np.frombuffer(column.to_bytes((count + 7) // 8, 'little'), dtype=np.uint8)
    return np.unpackbits(data, bitorder='little')[:count].astype(np.int64)


class BooleanReadoutModule:
    def __init__(self, words, variables, modulus):
        if (type(variables) is not int or not 1 <= variables <= 48
                or type(modulus) is not int or not 2 <= modulus <= 32768 or modulus & (modulus - 1)):
            raise ValueError('bounded finite dyadic Boolean readout required')
        raw = tuple(map(int, words))
        if not 1 <= len(raw) <= 8192 or any(w < 0 or w >= 1 << variables for w in raw):
            raise ValueError('bounded complete physical word chart required')
        self.words = np.asarray(raw, dtype=np.uint64)
        self.variables = variables; self.modulus = modulus; self.count = len(raw)
        self.matrix = np.column_stack((np.ones(len(raw), dtype=np.int64),
            ((self.words[:, None] >> np.arange(variables, dtype=np.uint64)) & 1).astype(np.int64)))
        basis = {}; selected = []
        for row, word in enumerate(raw):
            vector = 1 | (word << 1)
            while vector:
                axis = vector.bit_length() - 1
                if axis not in basis:
                    basis[axis] = vector; selected.append(row); break
                vector ^= basis[axis]
            if len(selected) == variables + 1:
                break
        if len(selected) != variables + 1:
            raise ValueError('matrix is not full column rank modulo two')
        self.pivot_rows = tuple(selected)
        minor = self.matrix[selected]
        small = compile_full_rank_power_two_quotient(minor.tolist(), modulus)
        self.inverse = np.asarray(small.inverse_pivot_matrix, dtype=np.int64)
        identity = np.eye(variables + 1, dtype=np.int64)
        if not np.array_equal(minor @ self.inverse % modulus, identity) or not np.array_equal(self.inverse @ minor % modulus, identity):
            raise ValueError('exact odd-minor inverse check failed')
        self.packed_columns = tuple(packed(self.matrix[:, j]) for j in range(variables + 1))

    def coefficients(self, values):
        values = np.asarray(values)
        if values.shape != (self.count,) or values.dtype.kind not in 'iub':
            raise ValueError('complete exact integer target column required')
        # Bounds here and at construction keep every intermediate <2**50.
        values = values.astype(np.int64) % self.modulus
        return tuple(map(int, self.inverse @ values[list(self.pivot_rows)] % self.modulus))

    def residual(self, values):
        weights = self.coefficients(values)
        return (np.asarray(values, dtype=np.int64) % self.modulus - self.matrix @ np.asarray(weights, dtype=np.int64)) % self.modulus

    def parity_signature(self, column):
        if type(column) is not int or column < 0 or column >> self.count:
            raise ValueError('bounded Boolean column required')
        pivot = np.asarray([(column >> r) & 1 for r in self.pivot_rows], dtype=np.int64)
        weights = self.inverse @ pivot % 2
        result = column
        for value, vector in zip(weights, self.packed_columns):
            if value:
                result ^= vector
        return result

    def scalar_extension(self, column, target_residual):
        """Find ANY weight w with w*[column]=[target], including even torsion.

        The minimum valuation of the column syndrome supplies one congruence
        determining w modulo its full effective modulus. All other rows are
        checked exactly. This is not a field/rank shortcut.
        """
        signature = self.residual(unpacked(column, self.count))
        target = np.asarray(target_residual, dtype=np.int64) % self.modulus
        nonzero = np.flatnonzero(signature)
        if not len(nonzero):
            return 0 if not np.any(target) else None
        pivot = min(map(int, nonzero), key=lambda i: int(signature[i]) & -int(signature[i]))
        divisor = int(signature[pivot]) & -int(signature[pivot])
        if np.any(target % divisor):
            return None
        effective = self.modulus // divisor
        weight = (int(target[pivot]) // divisor * pow(int(signature[pivot]) // divisor, -1, effective)) % effective
        return weight if np.array_equal(signature * weight % self.modulus, target) else None
