"""Enrich the current two-output alphabet using the existing CUT7 cache."""
from pathlib import Path
import argparse,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
import numpy as np
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.six_cell_pair_graphs import facet_representatives,pair_graph_seeds,enrich
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha


def run(output,seconds):
    if output.exists()or not 5<=seconds<=280:raise ValueError('fresh bounded pair-facet enrichment required')
    started=time.monotonic();deadline=started+seconds;catalog=FiniteRelationCellCatalog()
    cache=ROOT/'compiler/data/six_coordinate_facets.npz'
    with np.load(cache,allow_pickle=False)as arrays:families=arrays['families'].copy()
    old_paths=[ROOT/'sat_qubo/data/qubo_popcount_relation_cells.json',ROOT/'sat_qubo/data/qubo_zero_field_relation_cells.json']
    old_ids={r['id']for p in old_paths for r in json.loads(p.read_bytes())['entries']}
    reps=facet_representatives(catalog.Q,catalog.Z)
    print('FACET_PORT_ORBITS',len(reps),flush=True)
    seeds,screen=pair_graph_seeds(catalog.Q,catalog.Z,families,reps,deadline=deadline)
    print('PAIR_GRAPH_SEEDS',screen,flush=True)
    # Prefer genuinely non-root positive seeds before restoring literal orbits.
    seeds=dict(sorted(seeds.items(),key=lambda p:(not bool(p[1]['nonroot_families']),p[1]['score'])))
    entries,expansion=enrich(seeds,old_ids,deadline=deadline)
    report=dict(schema='cryptoqubo.six-native-pair-facet-graph-enrichment.v1',
        status='bounded_pair_facet_graph_enrichment_finished',source_cache_sha256=sha(cache),
        source_technology_hashes={p.relative_to(ROOT).as_posix():sha(p)for p in old_paths},
        seed_screen=screen,literal_expansion=expansion,entries=entries,seconds=time.monotonic()-started,
        seeds=[dict(graph_code=r['code'],coefficients=r['coefficients'],facet_ids=r['facet_ids'],
                    common_divisor=r['divisor'],nonroot_families=r['nonroot_families'])for r in seeds.values()],
        arbitrary_six_variable_graph_completeness_NOT_claimed=True,coefficient_optimality_NOT_claimed=True,
        modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report);print('NEW_SIX_NATIVE_GRAPH_CLASSES',len(entries),expansion,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=220);a=p.parse_args();run(a.output.resolve(),a.seconds)
