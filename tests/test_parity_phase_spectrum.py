from itertools import product
from compiler.parity_phase_spectrum import rank


def columns(n):
    words=list(product((0,1),repeat=n))
    return [sum(row[j]<<i for i,row in enumerate(words)) for j in range(n)],len(words)


def test_a_cubic_free_phase_is_found_without_a_solver():
    cols,rows=columns(4);target=cols[0]^cols[1]^cols[2]
    result=rank(cols,target,rows,support_sizes=(2,3))
    assert result['scanned']==10
    first=result['candidates'][0]
    assert first['indices']==[0,1,2] and first['direct_affine_phase']
    assert first['correlation_numerator']==rows


def test_exact_correlations_and_complement_ranking_are_replayed():
    cols,rows=columns(5);target=(cols[0]&cols[1])^cols[2];full=(1<<rows)-1
    first=rank(cols,target,rows);other=rank(cols,target^full,rows)
    assert [(v['indices'],v['absolute_numerator']) for v in first['candidates']]==[(v['indices'],v['absolute_numerator']) for v in other['candidates']]
    for item in first['candidates']:
        phase=0
        for i in item['indices']:phase^=cols[i]
        assert item['correlation_numerator']==sum(1-2*((target^phase)>>i&1) for i in range(rows))
