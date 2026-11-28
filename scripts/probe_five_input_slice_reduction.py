"""Check whether each five-input extension really escapes its four-input anchor."""
from pathlib import Path
import argparse,json,sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.arithmetic_graph_cells import problem
from compiler.local_function_scope import constant_slice_reduction
from compiler.semantic_cell_replacement import prepare_projection
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    validate_current_catalog()
    old=json.loads((ROOT/'research_results/compact_campaign_20261001/round2564/locality.json').read_bytes())
    if output.exists() or old['source_catalog_sha256']!=EXPECTED or not old['all_selected_blocks_visited']:
        raise ValueError('fresh output and complete anchor census required')
    records=[]
    for row in old['records']:
        if not row['arithmetic_possible_scopes']:continue
        parent=compile_shared_inverse_leaf(row['modulus'])
        projection=prepare_projection(parent,row['axes'],joint=True)
        for anchor in row['arithmetic_possible_scopes']:
            inputs=anchor['inputs']
            # Replay that the full arithmetic target is a function of these
            # four inputs plus a single common affine readout on the chart.
            problem(projection,inputs,anchor['nonlinear_monomial_coefficients'],scale=1)
            for extra in range(projection['bits'].shape[1]):
                if extra in inputs:continue
                slices=constant_slice_reduction(projection,inputs,extra)
                records.append(dict(modulus=row['modulus'],axes=row['axes'],anchor=inputs,extra_input=extra,
                    slices=slices,reduces_to_anchor=any(r['transfer_proved'] for r in slices)))
    report=dict(source_catalog_sha256=EXPECTED,scopes=len(records),
        reductions=sum(r['reduces_to_anchor'] for r in records),records=records,
        scope='Only five-input supersets of the three known four-input anchors. A failed reduction is not a lower bound.')
    atomic_json(output,report);print('FIVE_INPUT_SLICE_REDUCTION',len(records),report['reductions'],flush=True)
    validate_current_catalog()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
