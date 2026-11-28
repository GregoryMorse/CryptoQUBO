"""Reified signed integer intervals via logarithmic-weight Boolean adders.

These are auxiliaries of the SEARCH SAT instance, not of the output QUBO.
Reuse the separately tested WeightedCNF cells; avoid RangeBDD's potentially
pseudo-polynomial expansion when exact affine-minor coefficients grow.
"""
from scripts.weighted_interval_cnf import WeightedCNF


class WeightedRangeCNF(WeightedCNF):
    def __init__(self, variables, maximum_variables=500000):
        super().__init__(variables, maximum_variables=maximum_variables)
        self.range_cache = {}
        self.sum_cache = {}

    @property
    def next_id(self):
        return self.top+1

    @next_id.setter
    def next_id(self, value):
        if value-1 >= self.maximum:
            raise ValueError('binary range node RAM guard reached; not infeasibility')
        self.top = value-1

    @property
    def nodes(self):
        return self.cache

    def allocate(self):
        try:
            return super().allocate()
        except MemoryError as error:
            raise ValueError('binary range node RAM guard reached; not infeasibility') from error

    def add(self, clause):
        values = set(map(int, clause))
        if self.truth in values or any(-v in values for v in values):
            return
        values.discard(-self.truth)
        self.clauses.append(sorted(values, key=lambda v: (abs(v), v)))

    def _weighted_bits(self, terms):
        if terms in self.sum_cache:
            return self.sum_cache[terms]
        offset = sum(min(0, w) for _, w in terms)
        total = sum(abs(w) for _, w in terms)
        width = max(1, total.bit_length())
        heap = [[] for _ in range(width+1)]
        for variable, weight in terms:
            literal = variable if weight > 0 else -variable
            for bit in range(abs(weight).bit_length()):
                if abs(weight) >> bit & 1:
                    heap[bit].append(literal)
        for bit in range(width):
            while len(heap[bit]) >= 3:
                a, b, c = (heap[bit].pop() for _ in range(3))
                heap[bit].append(self.xor(self.xor(a, b), c))
                heap[bit+1].append(self.majority(a, b, c))
        carry = -self.truth
        bits = []
        for entries in heap:
            if len(entries) > 2:
                raise ValueError('weighted bit-heap compression left too many terms')
            a = entries[0] if entries else -self.truth
            b = entries[1] if len(entries) == 2 else -self.truth
            bits.append(self.xor(self.xor(a, b), carry))
            carry = self.majority(a, b, carry)
        self.add([-carry])
        result = tuple(bits), offset, total
        self.sum_cache[terms] = result
        return result

    def _at_most(self, bits, bound, total):
        if bound < 0:
            return -self.truth
        if bound >= total:
            return self.truth
        result = self.truth
        # Build from low to high: at a zero bound bit, the input bit must
        # be zero AND its lower suffix <= the bound's suffix; at a one,
        # a zero input bit makes the lower suffix irrelevant (OR).
        for bit, literal in enumerate(bits):
            if bound >> bit & 1:
                result = -self.conjunction(literal, -result)
            else:
                result = self.conjunction(-literal, result)
        return result

    def encode(self, terms, lo, hi):
        terms = tuple(sorted((int(v), int(w)) for v, w in terms if w))
        if (len({v for v, _ in terms}) != len(terms)
                or any(v <= 0 for v, _ in terms)
                or sum(abs(w) for _, w in terms) >= 2**48):
            raise ValueError('bounded distinct positive input variables and signed integer weights required')
        key = terms, int(lo), int(hi)
        if key in self.range_cache:
            return self.range_cache[key]
        minimum = sum(min(0, w) for _, w in terms)
        maximum = sum(max(0, w) for _, w in terms)
        if hi < minimum or lo > maximum or lo > hi:
            return -self.truth
        if lo <= minimum and hi >= maximum:
            return self.truth
        bits, offset, total = self._weighted_bits(terms)
        upper = self._at_most(bits, int(hi)-offset, total)
        below = self._at_most(bits, int(lo)-offset-1, total)
        result = self.conjunction(upper, -below)
        self.range_cache[key] = result
        return result
