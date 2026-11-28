"""Generate a complete small ZERO-FIELD multi-output graph technology catalog."""
from pathlib import Path
import argparse,sys,time,json
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.zero_field_relation_cells import build,verify
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text


def run(output,exact,hull_receipt=None):
    if output.exists():raise ValueError('fresh graph technology artifact required')
    started=time.monotonic();payload=build(replay_exact_hull=exact,
        hull_receipt=json.loads(hull_receipt.read_bytes())if hull_receipt else None)
    payload['independent_identity_replay']=verify(payload);payload['generation_seconds']=time.monotonic()-started
    atomic_json(output,payload)
    lines=['# ZERO-FIELD6-spin4-input2-output deterministic graph cells. NOT modular leaves.',
        '# No Ising fields. Every entry has6 physical variables and2 charged outputs.',
        f'# Graphs tested65536;feasible={payload["feasible_graphs"]};integer-affine classes={payload["affine_classes"]}.',
        '# All positive polynomials are sums of independently verified odd-form CUT6 facets;all64 assignments checked.',
        '# Completeness applies ONLY to zero-field,deterministic,full-input-domain graphs.']
    lines.extend(f'id={e["id"][:16]} graph={e["graph_code"]} vars=6 outputs=2 maxQ={e["maxQ"]} '
        f'nnz={e["nnz"]} facets={tuple(e["positive_facet_ids"])} members={e["raw_members"]} Q={tuple(e["coefficients"])}'for e in payload['entries'])
    atomic_text(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    print('ZERO_FIELD_RELATION_CELLS',payload['feasible_graphs'],payload['affine_classes'],payload['generation_seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--exact-hull',action='store_true');p.add_argument('--hull-receipt',type=Path)
    a=p.parse_args();run(a.output.resolve(),a.exact_hull,a.hull_receipt)
