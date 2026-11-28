import numpy as np

from compiler.quotient_pin_sections import common_sections,shrink
from compiler.quotient_witness_separator import word_labels


def test_common_constant_sections_preserve_offsets_and_every_fiber():
    decoder=dict(modulus=3,variables=4,left_offset=0,right_offset=0,left_weights=[1,0,1,0],right_weights=[0,1,1,0])
    labels=word_labels(decoder);sections=list(common_sections(labels,4,1))
    assert sections
    for axes,bits,seed,_ in sections:
        want=labels[seed]
        child,reduced=shrink(decoder,axes,bits,seed)
        assert child['variables']==3 and np.array_equal(want,word_labels(child)[reduced])
        assert set(want)=={1,2}
