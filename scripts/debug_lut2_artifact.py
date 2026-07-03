"""Validate and summarize a saved LUT2 artifact."""

import argparse
import json
import os
import sys

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
  sys.path.insert(0, REPO_ROOT)

from sat_qubo import xag_lut2


def load_artifact(path):
  with open(path, encoding='utf-8') as handle:
    result = json.load(handle)
  if 'outputs' not in result:
    result['outputs'] = [False] * (
      result['numluts'] * result['neededlayers'])
    for output in result.get('selected_outputs', ()):
      result['outputs'][output['index']] = bool(output['value'])
  return result


def summarize_selector_usage(result):
  counts = {}
  out_of_range = set()
  max_selector_index = result.get('max_selector_index', result['num_regs'] - 1)
  for value in range(1 << result['n']):
    bits = xag_lut2.int_minterm(value, result['n'])
    trace = xag_lut2.trace_lut2_result(result, bits)
    for layer in trace['layers']:
      for lut in layer['luts']:
        for _sel, index in lut['selectors']:
          counts[index] = counts.get(index, 0) + 1
          if index > max_selector_index:
            out_of_range.add(index)
  return counts, out_of_range


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument('artifact')
  args = parser.parse_args()

  result = load_artifact(args.artifact)
  target = xag_lut2.primality_func(result['n'])
  ok, details = xag_lut2.manual_validate_lut2_result(
    result['n'], target, result, stop_on_error=False)
  counts, out_of_range = summarize_selector_usage(result)
  summary = {
    'artifact': args.artifact,
    'valid': ok,
    'failures': len(details.get('failures', ())),
    'n': result['n'],
    'mux': result['mux'],
    'numluts': result['numluts'],
    'neededlayers': result['neededlayers'],
    'switch_xag_ands': result.get('switch_xag_ands'),
    'switch_xag_used_ands': result.get('switch_xag_used_ands'),
    'actual_num_regs': result.get('actual_num_regs'),
    'num_regs': result['num_regs'],
    'max_selector_index': result.get('max_selector_index', result['num_regs'] - 1),
    'selected_regs': sorted(counts),
    'out_of_range_selected': sorted(out_of_range),
    'selector_counts': {str(key): counts[key] for key in sorted(counts)},
    'mux_model_notes': result.get(
      'mux_model_notes', xag_lut2.lut2_mux_model_notes(result)),
  }
  print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == '__main__':
  main()
