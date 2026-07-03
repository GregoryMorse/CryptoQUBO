"""Export known LUT2/XAG primality solutions as JSON and text equations."""

import argparse
import json
import os
import sys
import time

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
  sys.path.insert(0, REPO_ROOT)

from sat_qubo import xag_lut2


def const_reg_values_from_args(args):
  if args.const_regs is None:
    return (False, True) if args.include_const_regs else ()
  return {
    'none': (),
    'one': (True,),
    'both': (False, True),
  }[args.const_regs]


def const_reg_label(values):
  return {
    (): 'noconst',
    (True,): 'const1',
    (False, True): 'const',
  }.get(tuple(values), 'constcustom')

def init_lutvars_mode_from_args(args):
  if args.init_lutvars is not None:
    return args.init_lutvars
  return 'free' if args.free_init_lutvars else 'alternating'

def init_lutvars_label(mode):
  return {
    'free': 'freeinit',
    'zero': 'zeroinit',
    'alternating': 'fixedinit',
  }.get(mode, 'custominit')


def write_text(path, artifact):
  with open(path, 'w', encoding='utf-8') as handle:
    handle.write(f"n={artifact['n']}\n")
    handle.write(f"numluts={artifact['numluts']}\n")
    handle.write(f"neededlayers={artifact['neededlayers']}\n")
    handle.write(f"switch_xag_ands={artifact['switch_xag_ands']}\n")
    handle.write(f"switch_xag_used_ands={artifact['switch_xag_used_ands']}\n")
    handle.write(f"num_regs={artifact['num_regs']}\n")
    handle.write(f"actual_num_regs={artifact['actual_num_regs']}\n")
    handle.write(f"max_selector_index={artifact['max_selector_index']}\n")
    handle.write(f"mux={artifact['mux']}\n")
    handle.write(f"use_counter={artifact['use_counter']}\n")
    handle.write(f"output_layer={artifact['output_layer']}\n")
    handle.write(f"allowed_outputs={artifact['allowed_outputs']}\n")
    handle.write(f"free_init_lutvars={artifact['free_init_lutvars']}\n")
    handle.write(f"init_lutvars_mode={artifact.get('init_lutvars_mode')}\n")
    handle.write(f"include_const_regs={artifact['include_const_regs']}\n")
    handle.write(f"const_reg_values={artifact['const_reg_values']}\n")
    handle.write(f"init_lutvars={artifact['init_lutvars']}\n")
    handle.write(f"logregs={artifact['logregs']}\n")
    handle.write(f"selected_outputs={artifact['selected_outputs']}\n")
    handle.write(f"order_address_ports={artifact.get('order_address_ports')}\n")
    handle.write(f"canonical_output_lut={artifact.get('canonical_output_lut')}\n")
    handle.write(f"minterms={artifact['minterms']}\n")
    handle.write('\n[registers]\n')
    summary = artifact.get('register_summary', {})
    handle.write(
      f"input_little_endian={summary.get('input_little_endian', [])}\n")
    handle.write(
      f"input_display_msb_first={summary.get('input_display_msb_first', [])}\n")
    handle.write(
      f"counter_little_endian={summary.get('counter_little_endian', [])}\n")
    for line in summary.get('lut_state', []):
      handle.write(line)
      handle.write('\n')
    for line in summary.get('constants', []):
      handle.write(line)
      handle.write('\n')
    handle.write('\n[mux model]\n')
    mux_notes = artifact.get('mux_model_notes', {})
    for key in sorted(mux_notes):
      handle.write(f"{key}={mux_notes[key]}\n")
    handle.write('\n[switch xag]\n')
    for line in artifact['switch_formulae']:
      handle.write(line)
      handle.write('\n')
    handle.write('\n[switch selector outputs]\n')
    for row in artifact['switch_equations']:
      handle.write(
        f"sw_{row['index']} lut={row['lut']} port={row['port']} "
        f"selector_bit={row['selector_bit']} :: {row['equation']}\n")


def export_one(nbits, args):
  out_dir = os.path.abspath(args.out_dir)
  os.makedirs(out_dir, exist_ok=True)
  const_reg_values = const_reg_values_from_args(args)
  variant = args.variant or (
    f"{args.mux}_{'counter' if args.use_counter else 'nocounter'}"
    f"_{args.output_layer}"
    f"_{const_reg_label(const_reg_values)}"
    f"_{init_lutvars_label(args.init_lutvars_mode)}"
    f"{'_' + args.map_strategy if args.map_strategy != 'xag' else ''}"
    f"{'_addrord' if args.order_address_ports else ''}"
    f"{'_out0' if args.canonical_output_lut else ''}"
    f"{'_nosubset' if args.no_subset_fanins else ''}")
  json_path = os.path.join(out_dir, f'lut2_prime_n{nbits}_{variant}.json')
  text_path = os.path.join(out_dir, f'lut2_prime_n{nbits}_{variant}_switch_equations.txt')
  if args.skip_existing and os.path.exists(json_path) and os.path.exists(text_path):
    print('skip_existing', {'n': nbits, 'json': json_path, 'text': text_path},
          flush=True)
    return

  start = time.time()
  runtime_kwargs = {
    'solver': 'pycryptosat',
    'pycryptosat_threads': args.threads,
    'pycryptosat_time_limit': args.time_limit,
    'mux': args.mux,
    'use_counter': args.use_counter,
    'output_layer': args.output_layer,
    'free_init_lutvars': args.free_init_lutvars,
    'init_lutvars': args.init_lutvars_mode,
    'include_const_regs': bool(const_reg_values),
    'const_reg_values': const_reg_values,
    'map_strategy': args.map_strategy,
    'order_address_ports': args.order_address_ports,
    'canonical_output_lut': args.canonical_output_lut,
    'require_all_xag_ands': args.require_all_xag_ands,
    'switch_xag_no_subset_fanins': args.no_subset_fanins,
    'print_formulae': args.print_formulae,
  }
  if args.auto:
    search = xag_lut2.lut2_prime_min(
      nbits,
      max_luts=args.max_luts,
      max_layers=args.max_layers,
      max_switch_xag_ands=args.max_ands,
      **runtime_kwargs)
    if search is None:
      raise RuntimeError(f'no solution found for n={nbits}')
    result = search[3]
  elif args.numluts is not None:
    result = xag_lut2.lut2_min(
      nbits,
      args.numluts,
      lutlayers=args.lutlayers,
      switch_xag_ands=args.ands,
      f=xag_lut2.primality_func(nbits),
      **runtime_kwargs)
    if result is None:
      raise RuntimeError(f'shape was UNSAT for n={nbits}')
  else:
    result = xag_lut2.lut2_prime_known_solution(nbits, **runtime_kwargs)
  ok, details = xag_lut2.manual_validate_lut2_result(
    nbits, xag_lut2.primality_func(nbits), result, stop_on_error=False)
  if not ok:
    raise AssertionError((nbits, details['failures'][:1]))

  artifact = xag_lut2.lut2_result_artifact(result)
  artifact['solve_elapsed_seconds'] = time.time() - start
  with open(json_path, 'w', encoding='utf-8') as handle:
    json.dump(artifact, handle, indent=2, sort_keys=True)
    handle.write('\n')
  write_text(text_path, artifact)
  print('exported', {
    'n': nbits,
    'json': json_path,
    'text': text_path,
    'elapsed_seconds': artifact['solve_elapsed_seconds'],
  }, flush=True)


def parse_nbits(args):
  if args.only:
    return [int(x) for x in args.only.split(',') if x.strip()]
  return list(range(args.start, args.stop + 1))


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument('--start', type=int, default=1)
  parser.add_argument('--stop', type=int, default=8)
  parser.add_argument('--only', default=None,
                      help='comma-separated n values, overriding start/stop')
  parser.add_argument('--threads', type=int, default=8)
  parser.add_argument('--time-limit', type=float, default=28800.0)
  parser.add_argument('--mux', choices=('binary', 'onehot'), default='binary')
  parser.add_argument('--map-strategy', choices=('xag', 'xor', 'direct'),
                      default='xag')
  parser.add_argument('--use-counter', action='store_true')
  parser.add_argument('--output-layer', choices=('any', 'final'), default='any')
  parser.add_argument('--fixed-init-lutvars', dest='free_init_lutvars',
                      action='store_false')
  parser.set_defaults(free_init_lutvars=True)
  parser.add_argument('--init-lutvars',
                      choices=('free', 'zero', 'alternating'), default=None,
                      help=('initial LUT state policy; overrides '
                            '--fixed-init-lutvars when provided'))
  parser.add_argument('--include-const-regs', action='store_true')
  parser.add_argument('--const-regs', choices=('none', 'one', 'both'),
                      default=None,
                      help='override constant register set; one means const 1 only')
  parser.add_argument('--allow-unused-ands', dest='require_all_xag_ands',
                      action='store_false')
  parser.set_defaults(require_all_xag_ands=True)
  parser.add_argument('--order-address-ports', action='store_true',
                      help='symmetry break by ordering each LUT address port pair')
  parser.add_argument('--canonical-output-lut', action='store_true',
                      help='symmetry break by allowing only LUT 0 as output per allowed layer')
  parser.add_argument('--no-subset-fanins', action='store_true',
                      help='use the paper no-subset fanin symmetry breaker')
  parser.add_argument('--variant', default=None)
  parser.add_argument('--auto', action='store_true')
  parser.add_argument('--max-luts', type=int, default=3)
  parser.add_argument('--max-layers', type=int, default=2)
  parser.add_argument('--max-ands', type=int, default=3)
  parser.add_argument('--numluts', type=int, default=None)
  parser.add_argument('--lutlayers', type=int, default=1)
  parser.add_argument('--ands', type=int, default=0)
  parser.add_argument('--out-dir', default=os.path.join(
    REPO_ROOT, 'artifacts', 'lut2_prime'))
  parser.add_argument('--skip-existing', action='store_true')
  parser.add_argument('--print-formulae', action='store_true')
  args = parser.parse_args()
  if args.map_strategy == 'xor':
    args.ands = 0
    args.max_ands = 0
  args.init_lutvars_mode = init_lutvars_mode_from_args(args)
  args.free_init_lutvars = args.init_lutvars_mode == 'free'

  for nbits in parse_nbits(args):
    export_one(nbits, args)


if __name__ == '__main__':
  main()
