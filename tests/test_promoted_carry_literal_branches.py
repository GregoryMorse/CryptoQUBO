import json
from pathlib import Path
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.probe_promoted_orbit_vector_carry import CarryTile,compile_core
from scripts.search_promoted_carry_literal_branches import literal_shape,literal_variants
from scripts.audit_promoted_orbit_carry_chain import parsed_tile,audit_step


def source_case():
    path=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round465/vector4096.json'
    data=json.loads(path.read_text());base=audited_active_core(data['source'])
    return data,base,promoted_geometry(base)


def test_all_literal_variants_stay_in_present_coset_but_are_distinct_functions():
    data,base,g=source_case()
    for raw in data['tiles']:
        tile=parsed_tile(raw);kind,inputs=literal_shape(tile)
        variants=literal_variants(tile,g['columns'],len(g['words']))
        assert len(variants)==4 and kind=='majority'
        assert len({t.column for t in variants})==4
        assert all(g['span'].reduce(tile.column^v.column)[0]==0 for v in variants)


def test_changed_parent_realization_still_has_full_compositional_proof():
    data,base,g=source_case()
    tiles=[literal_variants(parsed_tile(raw),g['columns'],len(g['words']))[i%4] for i,raw in enumerate(data['tiles'])]
    child=compile_core(g,tiles)
    from dataclasses import asdict
    checked=audit_step(base,[asdict(t) for t in tiles],child)
    assert checked['unit_pairs']==2048 and checked['disjoint_variables']==37
