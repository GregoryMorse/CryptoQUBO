import copy,json
from pathlib import Path
import gurobipy as gp
import numpy as np
import pytest
from scripts.search_dyadic_smaller_digit_faces import energy_face_lp
from scripts.probe_native_energy_ANY import search_chart,replay_chart,native_chart
from scripts.probe_small_NAE_merge_charts import cube
from scripts.solve_active_native_chart import solve
from compiler.order_two_decoder_quotient import recode_pure_cyclic_block
from tests.test_cyclic_radix_lineage import parents


def test_refuted_teacher_rows_are_only_an_objective_not_zero_constraints():
    parent,_=parents()
    chart,_=recode_pure_cyclic_block(parent,[1,3],mode='radix',local_radix=[1,1])
    _,F,valid,groups,_=native_chart(chart)
    care=set(chart['mapped_source_zero_words'])
    preferred=[next(int(w)for w in g if w in care)for g in groups]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        fixed=solve(chart,env,seconds=2)
        assert fixed['exact_farkas']is not None
        result=energy_face_lp(F,(~valid).astype(np.int64),groups,env,seconds=3,iterations=16,
            initial_preferred_rows=preferred)
        wrapped=search_chart(chart,env,seconds=4,restarts=3,prefer_source_objective=True)
    assert result['frozen_zero_equations']==0
    assert result['preferences_are_objective_NOT_constraints']
    assert np.all(F@result['best']['values']>=(~valid).astype(np.int64)-1e-7)
    assert wrapped['unforced_representatives_fixed_as_zeros']is False
    assert replay_chart(wrapped)['integer_positive_verified']
    changed=copy.deepcopy(wrapped)
    changed['attempts'][0]['initial_preferred_energy_rows'][0]=-1
    with pytest.raises(ValueError,match='preference rows changed'):replay_chart(changed)


def test_preferred_objective_rejects_rows_outside_their_fibers():
    with pytest.raises(ValueError,match='preferred row'):
        energy_face_lp(np.asarray([[1],[1]]),np.zeros(2,dtype=np.int64),[[0]],None,
            initial_preferred_rows=[1])


def test_source_objective_wrapper_binds_mode_and_preserves_legacy_default(tmp_path,monkeypatch):
    import scripts.compare_native_ANY_methods as comparison
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(comparison,'ROOT',tmp_path)
    parent,_=parents()
    chart,_=recode_pure_cyclic_block(parent,[1,3],mode='radix',local_radix=[1,1])
    source=Path('source.json');source.write_text(json.dumps(dict(records=[dict(chart=chart)])))
    result=comparison.run(source,Path('report.json'),'energy',0,seconds=4,prefer_source_objective=True)
    assert comparison.replay(result)['integer_positives']==1
    changed=copy.deepcopy(result);changed.pop('prefer_source_objective')
    with pytest.raises(ValueError,match='mode changed'):comparison.replay(changed)
    with pytest.raises(ValueError,match='requires energy'):
        comparison.run(source,Path('bad.json'),'indicator',0,seconds=2,prefer_source_objective=True)
