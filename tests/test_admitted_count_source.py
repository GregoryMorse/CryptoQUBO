import numpy as np
import pytest
from scripts.admitted_count_source import count_fields


def test_count_transfer_merges_only_reflections_and_replays_complete_integer_values():
    B = np.asarray([[w >> i & 1 for i in range(3)] for w in range(8)], dtype=np.int64)
    f = [0, 1, 1, 1]
    fields = count_fields(B, [f, [3, -1, -1, -1]], [f])
    assert len(fields) == 1 and fields[0]['current']
    assert fields[0]['high'] == sum(1 << w for w in range(8) if w.bit_count() >= 2)


def test_poisoned_count_or_missing_current_count_cannot_transfer():
    B = np.asarray([[w >> i & 1 for i in range(3)] for w in range(8)], dtype=np.int64)
    for forms, required in (([[0, 3, 1, -1]], [[0, 3, 1, -1]]),
                            ([[0, 1, 1, 0]], [[0, 1, 1, 0]]),
                            ([[0, 1, 1, 1]], [[1, 1, 0, 0]])):
        with pytest.raises(ValueError):
            count_fields(B, forms, required)
