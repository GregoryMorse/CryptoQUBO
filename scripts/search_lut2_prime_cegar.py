"""Resumeable LUT2/XAG CEGAR search for n-bit primality.

Example:

    python scripts/search_lut2_prime_cegar.py --nbits 8 --numluts 3 --lutlayers 2 --ands 3 --time-limit 1800
"""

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


def bits_from_int(value, nbits):
  return tuple(bool((value >> i) & 1) for i in range(nbits))


def int_from_bits(bits):
  return xag_lut2.bits_to_integer(tuple(bool(x) for x in bits))


def default_state_path(args):
  return os.path.join(
    REPO_ROOT, 'artifacts', 'lut2_prime_cegar',
    f'lut2_prime_n{args.nbits}_{args.numluts}x{args.lutlayers}x{args.ands}'
    f'_{args.mux}_{"counter" if args.use_counter else "nocounter"}'
    f'_{args.output_layer}'
    f'_{const_reg_label(args.const_reg_values)}'
    f'_{init_lutvars_label(args.init_lutvars_mode)}'
    f'{"_" + args.map_strategy if args.map_strategy != "xag" else ""}'
    f'{"_addrord" if args.order_address_ports else ""}'
    f'{"_out0" if args.canonical_output_lut else ""}'
    f'{"_nosubset" if args.no_subset_fanins else ""}'
    f'_b{args.counterexample_batch}_{args.counterexample_strategy}'
    f'_i{args.initial_order}{args.initial_prefix or 0}.json')


def load_minterms(path, nbits):
  if path is None or not os.path.exists(path):
    return None, {}
  with open(path, 'r', encoding='utf-8') as handle:
    state = json.load(handle)
  minterms = [bits_from_int(value, nbits) for value in state['minterms']]
  return minterms, state


def save_state(path, args, result, elapsed):
  os.makedirs(os.path.dirname(path), exist_ok=True)
  minterms = result.get('cegar_minterms', ())
  state = {
    'status': result.get('status', 'sat'),
    'unknown_reason': result.get('unknown_reason'),
    'nbits': args.nbits,
    'numluts': args.numluts,
    'lutlayers': args.lutlayers,
    'switch_xag_ands': args.ands,
    'counterexample_batch': args.counterexample_batch,
    'counterexample_strategy': args.counterexample_strategy,
    'mux': args.mux,
    'use_counter': args.use_counter,
    'output_layer': args.output_layer,
    'free_init_lutvars': args.free_init_lutvars,
    'init_lutvars_mode': args.init_lutvars_mode,
    'include_const_regs': bool(args.const_reg_values),
    'const_reg_values': args.const_reg_values,
    'map_strategy': args.map_strategy,
    'order_address_ports': args.order_address_ports,
    'canonical_output_lut': args.canonical_output_lut,
    'require_all_xag_ands': args.require_all_xag_ands,
    'switch_xag_no_subset_fanins': args.no_subset_fanins,
    'incremental': args.incremental,
    'initial_order': args.initial_order,
    'initial_prefix': args.initial_prefix,
    'time_limit': args.time_limit,
    'threads': args.threads,
    'cegar_iterations': result.get('cegar_iterations'),
    'elapsed_seconds': elapsed,
    'minterms': [int_from_bits(bits) for bits in minterms],
  }
  with open(path, 'w', encoding='utf-8') as handle:
    json.dump(state, handle, indent=2, sort_keys=True)
    handle.write('\n')
  return state


def save_progress_state(path, args, event, elapsed):
  os.makedirs(os.path.dirname(path), exist_ok=True)
  minterms = event.get('minterms', ())
  state = {
    'status': event.get('status', 'progress'),
    'nbits': args.nbits,
    'numluts': args.numluts,
    'lutlayers': args.lutlayers,
    'switch_xag_ands': args.ands,
    'counterexample_batch': args.counterexample_batch,
    'counterexample_strategy': args.counterexample_strategy,
    'mux': args.mux,
    'use_counter': args.use_counter,
    'output_layer': args.output_layer,
    'free_init_lutvars': args.free_init_lutvars,
    'init_lutvars_mode': args.init_lutvars_mode,
    'include_const_regs': bool(args.const_reg_values),
    'const_reg_values': args.const_reg_values,
    'map_strategy': args.map_strategy,
    'order_address_ports': args.order_address_ports,
    'canonical_output_lut': args.canonical_output_lut,
    'require_all_xag_ands': args.require_all_xag_ands,
    'switch_xag_no_subset_fanins': args.no_subset_fanins,
    'incremental': args.incremental,
    'initial_order': args.initial_order,
    'initial_prefix': args.initial_prefix,
    'time_limit': args.time_limit,
    'threads': args.threads,
    'cegar_iterations': event.get('iteration'),
    'added': event.get('added'),
    'selected': [int_from_bits(bits) for bits in event.get('selected', ())],
    'elapsed_seconds': elapsed,
    'minterms': [int_from_bits(bits) for bits in minterms],
  }
  with open(path, 'w', encoding='utf-8') as handle:
    json.dump(state, handle, indent=2, sort_keys=True)
    handle.write('\n')
  return state


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument('--nbits', type=int, default=8)
  parser.add_argument('--numluts', type=int, default=3)
  parser.add_argument('--lutlayers', type=int, default=2)
  parser.add_argument('--ands', type=int, default=3)
  parser.add_argument('--threads', type=int, default=8)
  parser.add_argument('--time-limit', type=float, default=600.0)
  parser.add_argument('--mux', choices=('binary', 'onehot'), default='binary')
  parser.add_argument('--map-strategy', choices=('xag', 'xor'), default='xag')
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
  parser.add_argument('--no-incremental', dest='incremental',
                      action='store_false',
                      help='rebuild the SAT instance each CEGAR iteration')
  parser.set_defaults(incremental=True)
  parser.add_argument('--max-iterations', type=int, default=64)
  parser.add_argument('--counterexample-batch', type=int, default=8)
  parser.add_argument('--counterexample-strategy',
                      choices=('spread', 'first', 'numeric', 'bit-reversal',
                               'gray', 'bit-reversed-gray'),
                      default='spread')
  parser.add_argument('--initial-order',
                      choices=('primality', 'numeric', 'bit-reversal', 'gray',
                               'bit-reversed-gray'),
                      default='primality')
  parser.add_argument('--initial-prefix', type=int, default=None)
  parser.add_argument('--state', default=None)
  parser.add_argument('--fresh', action='store_true')
  parser.add_argument('--print-formulae', action='store_true')
  args = parser.parse_args()
  if args.map_strategy == 'xor':
    args.ands = 0
  args.init_lutvars_mode = init_lutvars_mode_from_args(args)
  args.free_init_lutvars = args.init_lutvars_mode == 'free'
  args.const_reg_values = const_reg_values_from_args(args)
  args.include_const_regs = bool(args.const_reg_values)

  state_path = args.state or default_state_path(args)
  initial_minterms = None
  previous_state = {}
  if not args.fresh:
    initial_minterms, previous_state = load_minterms(state_path, args.nbits)
  if initial_minterms is None and args.initial_order != 'primality':
    initial_minterms = xag_lut2.ordered_minterms(
      args.nbits, args.initial_order, args.initial_prefix)
  print('state_path', state_path, flush=True)
  if previous_state:
    print('loaded_state', {
      'status': previous_state.get('status'),
      'minterms': len(previous_state.get('minterms', ())),
      'cegar_iterations': previous_state.get('cegar_iterations'),
    }, flush=True)

  start = time.time()
  def progress_callback(event):
    state = save_progress_state(state_path, args, event, time.time() - start)
    print('PROGRESS', {
      'status': state['status'],
      'iteration': state['cegar_iterations'],
      'minterms': len(state['minterms']),
      'added': state.get('added'),
      'selected': state.get('selected'),
    }, flush=True)

  result = xag_lut2.lut2_prime_min_cegar(
    args.nbits,
    numluts=args.numluts,
    lutlayers=args.lutlayers,
    switch_xag_ands=args.ands,
    initial_minterms=initial_minterms,
    solver='pycryptosat',
    pycryptosat_threads=args.threads,
    pycryptosat_time_limit=args.time_limit,
    mux=args.mux,
    use_counter=args.use_counter,
    output_layer=args.output_layer,
    free_init_lutvars=args.free_init_lutvars,
    init_lutvars=args.init_lutvars_mode,
    include_const_regs=args.include_const_regs,
    const_reg_values=args.const_reg_values,
    map_strategy=args.map_strategy,
    order_address_ports=args.order_address_ports,
    canonical_output_lut=args.canonical_output_lut,
    require_all_xag_ands=args.require_all_xag_ands,
    switch_xag_no_subset_fanins=args.no_subset_fanins,
    print_formulae=args.print_formulae,
    max_iterations=args.max_iterations,
    counterexample_batch=args.counterexample_batch,
    counterexample_strategy=args.counterexample_strategy,
    return_unknown_state=True,
    incremental=args.incremental,
    progress_callback=progress_callback)
  elapsed = time.time() - start

  if result is None:
    print('RESULT none', {'elapsed_seconds': elapsed}, flush=True)
    return

  state = save_state(state_path, args, result, elapsed)
  print('RESULT', {
    'status': state['status'],
    'minterms': len(state['minterms']),
    'cegar_iterations': state['cegar_iterations'],
    'elapsed_seconds': elapsed,
  }, flush=True)

  if state['status'] != 'unknown':
    ok, details = xag_lut2.manual_validate_lut2_result(
      args.nbits, xag_lut2.primality_func(args.nbits), result,
      stop_on_error=False)
    print('VALID', ok, details.get('failures', [])[:1], flush=True)


if __name__ == '__main__':
  main()
