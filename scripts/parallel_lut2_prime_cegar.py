"""Process-parallel LUT2/XAG CEGAR search.

Each worker runs an independent CEGAR loop with its own pycryptosat solver.
Workers share counterexample minterms between SAT calls.  This is intended for
NUMA/many-core machines where several independent single/few-thread solver
processes can outperform one large shared-memory solver.
"""

import argparse
import json
import multiprocessing as mp
import os
import random
import sys
import time
import traceback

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


def parse_cpu_list(text):
  cpus = []
  for part in text.strip().split(','):
    if not part:
      continue
    if '-' in part:
      lo, hi = part.split('-', 1)
      cpus.extend(range(int(lo), int(hi) + 1))
    else:
      cpus.append(int(part))
  return cpus


def read_cpu_list(path):
  try:
    with open(path, 'r', encoding='utf-8') as handle:
      return parse_cpu_list(handle.read())
  except OSError:
    return []


def read_mem_available_gib():
  try:
    with open('/proc/meminfo', 'r', encoding='utf-8') as handle:
      for line in handle:
        if line.startswith('MemAvailable:'):
          return int(line.split()[1]) / (1024 * 1024)
  except OSError:
    pass
  return None


def cpu_topology():
  node_root = '/sys/devices/system/node'
  nodes = []
  if os.path.isdir(node_root):
    for name in sorted(os.listdir(node_root)):
      if not name.startswith('node'):
        continue
      cpus = read_cpu_list(os.path.join(node_root, name, 'cpulist'))
      if cpus:
        nodes.append({'node': int(name[4:]), 'cpus': cpus})
  if not nodes:
    nodes = [{'node': 0, 'cpus': list(range(os.cpu_count() or 1))}]

  sibling_seen = set()
  physical_by_node = []
  for node in nodes:
    groups = []
    for cpu in node['cpus']:
      siblings = read_cpu_list(
        f'/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list')
      if not siblings:
        siblings = [cpu]
      siblings = tuple(sorted(x for x in siblings if x in node['cpus']))
      if siblings in sibling_seen:
        continue
      sibling_seen.add(siblings)
      groups.append(siblings)
    physical_by_node.append({'node': node['node'], 'cores': groups})
  return physical_by_node


def round_robin_cores(nodes):
  out = []
  max_len = max((len(node['cores']) for node in nodes), default=0)
  for idx in range(max_len):
    for node in nodes:
      if idx < len(node['cores']):
        out.append((node['node'], node['cores'][idx]))
  return out


def choose_resources(args):
  nodes = cpu_topology()
  physical_cores = sum(len(node['cores']) for node in nodes)
  logical_cpus = sum(len(core) for node in nodes for core in node['cores'])
  mem_available_gib = read_mem_available_gib()

  solver_threads = args.solver_threads
  if solver_threads is None:
    # CryptoMiniSat usually benefits from a small thread team per hard formula,
    # while many independent CEGAR runs keep NUMA machines busier.
    solver_threads = 2 if physical_cores >= 16 else 1
  solver_threads = max(1, solver_threads)

  workers = args.workers
  if workers is None:
    cpu_limited = max(1, physical_cores // solver_threads)
    # n=8 CEGAR instances are large but not full-system large; reserve memory
    # headroom and cap worker count to avoid manager/log churn.
    if mem_available_gib is None:
      mem_limited = cpu_limited
    else:
      mem_limited = max(1, int(mem_available_gib // args.mem_gib_per_worker))
    workers = min(cpu_limited, mem_limited, args.max_auto_workers)
  workers = max(1, workers)

  core_order = round_robin_cores(nodes)
  assignments = []
  for worker_id in range(workers):
    start = worker_id * solver_threads
    selected = [core_order[(start + offset) % len(core_order)]
                for offset in range(solver_threads)]
    cpus = []
    selected_nodes = []
    for node, siblings in selected:
      if node not in selected_nodes:
        selected_nodes.append(node)
      cpus.append(siblings[0])
    if args.use_smt_affinity:
      for _, siblings in selected:
        cpus.extend(siblings[1:])
    assignments.append({
      'worker': worker_id,
      'nodes': selected_nodes,
      'cpus': sorted(set(cpus)),
    })

  return {
    'nodes': [{'node': node['node'], 'physical_cores': len(node['cores'])}
              for node in nodes],
    'physical_cores': physical_cores,
    'logical_cpus': logical_cpus,
    'mem_available_gib': mem_available_gib,
    'workers': workers,
    'solver_threads': solver_threads,
    'affinity': assignments,
  }


def apply_worker_affinity(worker_id, resources):
  affinity = resources.get('affinity', ())
  if worker_id >= len(affinity):
    return None
  cpus = affinity[worker_id].get('cpus', ())
  if not cpus or not hasattr(os, 'sched_setaffinity'):
    return None
  try:
    os.sched_setaffinity(0, set(cpus))
    return sorted(os.sched_getaffinity(0))
  except OSError:
    return None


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


def bits_from_int(value, nbits):
  return tuple(bool((value >> i) & 1) for i in range(nbits))


def int_from_bits(bits):
  return xag_lut2.bits_to_integer(tuple(bool(x) for x in bits))


def select_counterexamples(failures, known, batch, policy, rng):
  candidates = []
  seen = set()
  for failure in failures:
    value = int_from_bits(failure['bits'])
    if value not in known and value not in seen:
      candidates.append(value)
      seen.add(value)
  if policy == 'random':
    rng.shuffle(candidates)
    return candidates[:batch]
  if policy == 'first':
    return candidates[:batch]
  if policy in ('numeric', 'bit-reversal', 'gray', 'bit-reversed-gray'):
    if len(candidates) == 0:
      return []
    nbits = len(failures[0]['bits'])
    rank = {value: idx for idx, value in enumerate(
      xag_lut2.minterm_order_ints(nbits, policy))}
    return sorted(candidates, key=lambda value: rank[value])[:batch]
  if len(candidates) == 0:
    return []
  candidates = sorted(candidates)
  count = min(batch, len(candidates))
  return [
    candidates[0 if count == 1 else round(i * (len(candidates) - 1) / (count - 1))]
    for i in range(count)
  ]


def seed_minterms(nbits, worker_id, seed_size, policy):
  base = {int_from_bits(bits) for bits in xag_lut2.primality_initial_minterms(nbits)}
  order_policy = policy if policy in (
    'numeric', 'bit-reversal', 'gray', 'bit-reversed-gray') else 'numeric'
  universe = xag_lut2.minterm_order_ints(nbits, order_policy)
  if seed_size <= len(base):
    return sorted(base)
  rng = random.Random(0xC0DEC0DE + worker_id)
  if policy == 'first':
    extras = universe
  elif policy == 'spread':
    step_count = max(1, seed_size - len(base))
    extras = [
      round(i * (len(universe) - 1) / max(1, step_count - 1))
      for i in range(step_count)
    ]
  else:
    extras = universe[:]
    rng.shuffle(extras)
  out = set(base)
  for value in extras:
    out.add(value)
    if len(out) >= seed_size:
      break
  return sorted(out)


def worker_minterm_window(nbits, minterm_ints, worker_id, iteration, cap, policy, rng):
  minterm_ints = sorted(set(minterm_ints))
  if cap is None or cap <= 0 or len(minterm_ints) <= cap:
    return minterm_ints

  base = [
    int_from_bits(bits) for bits in xag_lut2.primality_initial_minterms(nbits)
    if int_from_bits(bits) in minterm_ints
  ]
  out = []
  seen = set()
  for value in base:
    if value not in seen:
      out.append(value)
      seen.add(value)
      if len(out) >= cap:
        return sorted(out)

  remaining = [value for value in minterm_ints if value not in seen]
  if policy in ('numeric', 'first'):
    ordered = remaining
  elif policy in ('bit-reversal', 'gray', 'bit-reversed-gray'):
    rank = {value: idx for idx, value in enumerate(
      xag_lut2.minterm_order_ints(nbits, policy))}
    ordered = sorted(remaining, key=lambda value: rank[value])
  elif policy == 'spread':
    if not remaining:
      ordered = []
    else:
      count = min(cap - len(out), len(remaining))
      offset = ((worker_id + 1) * (iteration + 1) * 17) % len(remaining)
      rotated = remaining[offset:] + remaining[:offset]
      ordered = [
        rotated[0 if count == 1 else round(i * (len(rotated) - 1) / (count - 1))]
        for i in range(count)
      ]
  else:
    ordered = remaining[:]
    local_rng = random.Random(rng.randrange(1 << 62) ^ (worker_id << 16) ^ iteration)
    local_rng.shuffle(ordered)

  if policy in ('numeric', 'first', 'bit-reversal', 'gray', 'bit-reversed-gray') and ordered:
    offset = ((worker_id + 1) * (iteration + 1) * 17) % len(ordered)
    ordered = ordered[offset:] + ordered[:offset]

  for value in ordered:
    if value not in seen:
      out.append(value)
      seen.add(value)
      if len(out) >= cap:
        break
  return sorted(out)


def shared_snapshot(shared_minterms, lock):
  with lock:
    return sorted(set(shared_minterms))


def add_shared(shared_minterms, lock, values):
  with lock:
    current = set(shared_minterms)
    added = [value for value in values if value not in current]
    if added:
      shared_minterms.extend(added)
    return added, len(current) + len(added)


def worker_main(worker_id, args, resources, shared_minterms, lock, stop_event, out_queue):
  applied_affinity = apply_worker_affinity(worker_id, resources)
  rng = random.Random(args.seed + worker_id)
  policy_cycle = ['bit-reversal', 'bit-reversed-gray', 'gray', 'first', 'spread', 'random']
  policy = args.counterexample_strategy
  if policy == 'mixed':
    policy = policy_cycle[worker_id % len(policy_cycle)]
  try:
    target = xag_lut2.primality_func(args.nbits)
    incremental_solver = None
    incremental_model = None
    incremental_added = set()
    incremental_clause_count = 0
    incremental_xorclause_count = 0
    if args.incremental:
      from pycryptosat import Solver
      incremental_model = xag_lut2._lut2_incremental_model(
        args.nbits,
        target,
        args.numluts,
        lutlayers=args.lutlayers,
        switch_xag_ands=args.ands,
        map_strategy=args.map_strategy,
        mux=args.mux,
        use_counter=args.use_counter,
        output_layer=args.output_layer,
        free_init_lutvars=args.free_init_lutvars,
        init_lutvars=args.init_lutvars_mode,
        include_const_regs=args.include_const_regs,
        const_reg_values=args.const_reg_values,
        require_all_xag_ands=args.require_all_xag_ands,
        print_formulae=False,
        order_address_ports=args.order_address_ports,
        canonical_output_lut=args.canonical_output_lut,
        switch_xag_disjoint_fanins=args.disjoint_fanins,
        switch_xag_no_subset_fanins=args.no_subset_fanins,
        switch_xag_subset_constraints=args.subset_constraints)
      solver_kwargs = {'threads': resources['solver_threads']}
      if args.time_limit is not None:
        solver_kwargs['time_limit'] = args.time_limit
      incremental_solver = Solver(**solver_kwargs)
      incremental_solver.add_clauses(incremental_model['base_cnf'])
      for xorclause, ispos in incremental_model['base_xorclauses']:
        incremental_solver.add_xor_clause(xorclause, ispos)
      incremental_clause_count = len(incremental_model['base_cnf'])
      incremental_xorclause_count = len(incremental_model['base_xorclauses'])
    for iteration in range(args.max_iterations):
      if stop_event.is_set():
        return
      shared_minterm_ints = shared_snapshot(shared_minterms, lock)
      minterm_ints = worker_minterm_window(
        args.nbits, shared_minterm_ints, worker_id, iteration,
        args.worker_minterms, policy, rng)
      minterms = [bits_from_int(value, args.nbits) for value in minterm_ints]
      out_queue.put({
        'type': 'start',
        'worker': worker_id,
        'iteration': iteration + 1,
        'minterms': len(minterms),
        'shared_minterms': len(shared_minterm_ints),
        'policy': policy,
        'solver_threads': resources['solver_threads'],
        'affinity': applied_affinity,
      })
      try:
        if args.incremental:
          for bits in sorted(set(minterms) - incremental_added,
                             key=xag_lut2.bits_to_integer):
            cnf, xorclauses = xag_lut2._remap_incremental_formula(
              incremental_model['minterm_formula'](bits),
              incremental_model)
            incremental_solver.add_clauses(cnf)
            for xorclause, ispos in xorclauses:
              incremental_solver.add_xor_clause(xorclause, ispos)
            incremental_clause_count += len(cnf)
            incremental_xorclause_count += len(xorclauses)
            incremental_added.add(bits)
          out_queue.put({
            'type': 'solver_stats',
            'worker': worker_id,
            'iteration': iteration + 1,
            'minterms': len(incremental_added),
            'clauses': incremental_clause_count,
            'xorclauses': incremental_xorclause_count,
            'vars': max(incremental_model['varmap'].values()),
          })
          sat, sol = incremental_solver.solve()
          if sat is None:
            raise xag_lut2.SolveUnknown('pycryptosat returned UNKNOWN')
          result = (None if not sat else
                    xag_lut2._lut2_result_from_incremental_solution(
                      incremental_model, sol,
                      tuple(sorted(incremental_added,
                                   key=xag_lut2.bits_to_integer)),
                      incremental_clause_count,
                      incremental_xorclause_count))
        else:
          result = xag_lut2.lut2_min(
            args.nbits,
            args.numluts,
            lutlayers=args.lutlayers,
            switch_xag_ands=args.ands,
            map_strategy=args.map_strategy,
            f=target,
            minterms=minterms,
            solver='pycryptosat',
            pycryptosat_threads=resources['solver_threads'],
            pycryptosat_time_limit=args.time_limit,
            mux=args.mux,
            use_counter=args.use_counter,
            output_layer=args.output_layer,
            free_init_lutvars=args.free_init_lutvars,
            init_lutvars=args.init_lutvars_mode,
            include_const_regs=args.include_const_regs,
            const_reg_values=args.const_reg_values,
            require_all_xag_ands=args.require_all_xag_ands,
            print_formulae=False,
            order_address_ports=args.order_address_ports,
            canonical_output_lut=args.canonical_output_lut,
            switch_xag_disjoint_fanins=args.disjoint_fanins,
            switch_xag_no_subset_fanins=args.no_subset_fanins,
            switch_xag_subset_constraints=args.subset_constraints)
      except xag_lut2.SolveUnknown as exc:
        out_queue.put({
          'type': 'unknown',
          'worker': worker_id,
          'iteration': iteration + 1,
          'minterms': len(minterms),
          'reason': str(exc),
        })
        return
      if result is None:
        out_queue.put({
          'type': 'unsat',
          'worker': worker_id,
          'iteration': iteration + 1,
          'minterms': len(minterms),
        })
        return
      ok, details = xag_lut2.manual_validate_lut2_result(
        args.nbits, target, result, stop_on_error=False)
      if ok:
        stop_event.set()
        out_queue.put({
          'type': 'solution',
          'worker': worker_id,
          'iteration': iteration + 1,
          'minterms': len(minterms),
          'result': result,
        })
        return
      selected = select_counterexamples(
        details['failures'], set(shared_minterm_ints), args.counterexample_batch,
        policy, rng)
      added, total = add_shared(shared_minterms, lock, selected)
      out_queue.put({
        'type': 'counterexamples',
        'worker': worker_id,
        'iteration': iteration + 1,
        'added': added,
        'shared_minterms': total,
        'failures': len(details['failures']),
      })
  except BaseException:
    stop_event.set()
    out_queue.put({
      'type': 'error',
      'worker': worker_id,
      'traceback': traceback.format_exc(),
    })


def save_shared_state(path, args, minterms, events):
  os.makedirs(os.path.dirname(path), exist_ok=True)
  state = {
    'nbits': args.nbits,
    'numluts': args.numluts,
    'lutlayers': args.lutlayers,
    'switch_xag_ands': args.ands,
    'workers': args.workers,
    'solver_threads': args.solver_threads,
    'resolved_workers': getattr(args, 'resolved_workers', args.workers),
    'resolved_solver_threads': getattr(
      args, 'resolved_solver_threads', args.solver_threads),
    'resource_plan': getattr(args, 'resource_plan', {}),
    'mux': args.mux,
    'map_strategy': args.map_strategy,
    'order_address_ports': args.order_address_ports,
    'canonical_output_lut': args.canonical_output_lut,
    'use_counter': args.use_counter,
    'output_layer': args.output_layer,
    'free_init_lutvars': args.free_init_lutvars,
    'init_lutvars_mode': args.init_lutvars_mode,
    'include_const_regs': bool(args.const_reg_values),
    'const_reg_values': args.const_reg_values,
    'require_all_xag_ands': args.require_all_xag_ands,
    'switch_xag_disjoint_fanins': args.disjoint_fanins,
    'switch_xag_no_subset_fanins': args.no_subset_fanins,
    'switch_xag_subset_constraints': args.subset_constraints,
    'incremental': args.incremental,
    'time_limit': args.time_limit,
    'wall_time_limit': args.wall_time_limit,
    'effective_time_limit': args.effective_time_limit,
    'counterexample_batch': args.counterexample_batch,
    'counterexample_strategy': args.counterexample_strategy,
    'worker_minterms': args.worker_minterms,
    'minterms': sorted(set(minterms)),
    'events': events[-200:],
  }
  with open(path, 'w', encoding='utf-8') as handle:
    json.dump(state, handle, indent=2, sort_keys=True)
    handle.write('\n')


def default_state_path(args):
  variant = (
    f'{args.numluts}x{args.lutlayers}x{args.ands}'
    f'_{args.mux}_{"counter" if args.use_counter else "nocounter"}'
    f'_{args.output_layer}'
    f'_{const_reg_label(args.const_reg_values)}'
    f'_{init_lutvars_label(args.init_lutvars_mode)}'
    f'{"_" + args.map_strategy if args.map_strategy != "xag" else ""}'
    f'{"_addrord" if args.order_address_ports else ""}'
    f'{"_out0" if args.canonical_output_lut else ""}'
    f'{"_nosubset" if args.no_subset_fanins else ""}'
    f'_range')
  return os.path.join(
    REPO_ROOT, 'artifacts', 'lut2_prime_cegar',
    f'parallel_lut2_prime_n{args.nbits}_{variant}_cegar_state.json')


def write_solution_artifacts(args, result):
  os.makedirs(args.out_dir, exist_ok=True)
  artifact = xag_lut2.lut2_result_artifact(result)
  variant = (
    f'{args.numluts}x{args.lutlayers}x{args.ands}'
    f'_{args.mux}_{"counter" if args.use_counter else "nocounter"}'
    f'_{args.output_layer}'
    f'_{const_reg_label(args.const_reg_values)}'
    f'_{init_lutvars_label(args.init_lutvars_mode)}'
    f'{"_" + args.map_strategy if args.map_strategy != "xag" else ""}'
    f'{"_addrord" if args.order_address_ports else ""}'
    f'{"_out0" if args.canonical_output_lut else ""}'
    f'{"_nosubset" if args.no_subset_fanins else ""}'
    f'_range')
  json_path = os.path.join(
    args.out_dir, f'parallel_lut2_prime_n{args.nbits}_{variant}.json')
  text_path = os.path.join(
    args.out_dir,
    f'parallel_lut2_prime_n{args.nbits}_{variant}_switch_equations.txt')
  with open(json_path, 'w', encoding='utf-8') as handle:
    json.dump(artifact, handle, indent=2, sort_keys=True)
    handle.write('\n')
  write_text(text_path, artifact)
  return json_path, text_path


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument('--nbits', type=int, default=8)
  parser.add_argument('--numluts', type=int, default=3)
  parser.add_argument('--lutlayers', type=int, default=2)
  parser.add_argument('--ands', type=int, default=3)
  parser.add_argument('--workers', type=int, default=None,
                      help='worker processes; default auto-detects from CPU/RAM')
  parser.add_argument('--solver-threads', type=int, default=None,
                      help='pycryptosat threads per worker; default auto-detects')
  parser.add_argument('--max-auto-workers', type=int, default=32)
  parser.add_argument('--mem-gib-per-worker', type=float, default=6.0)
  parser.add_argument('--use-smt-affinity', action='store_true',
                      help='include SMT siblings in each worker affinity mask')
  parser.add_argument('--time-limit', type=float, default=1800.0)
  parser.add_argument('--wall-time-limit', type=float, default=None,
                      help=('desired per-solve wall-time budget; translated to '
                            'pycryptosat time_limit by multiplying by solver threads'))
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
  parser.add_argument('--max-iterations', type=int, default=64)
  parser.add_argument('--counterexample-batch', type=int, default=8)
  parser.add_argument('--worker-minterms', type=int, default=None,
                      help='optional per-worker cap sampled from shared minterms')
  parser.add_argument('--counterexample-strategy',
                      choices=('mixed', 'first', 'spread', 'random',
                               'numeric', 'bit-reversal', 'gray',
                               'bit-reversed-gray'),
                      default='mixed')
  parser.add_argument('--seed-size', type=int, default=32)
  parser.add_argument('--seed', type=int, default=12345)
  parser.add_argument('--state', default=None)
  parser.add_argument('--load-state', default=None,
                      help='optional JSON state to import minterms from')
  parser.add_argument('--out-dir', default=os.path.join(
    REPO_ROOT, 'artifacts', 'lut2_prime'))
  parser.add_argument('--fresh', action='store_true')
  parser.add_argument('--disjoint-fanins', action='store_true')
  parser.add_argument('--no-subset-fanins', action='store_true',
                      help='use the paper no-subset fanin symmetry breaker')
  parser.add_argument('--subset-constraints', action='store_true')
  parser.add_argument('--no-incremental', dest='incremental',
                      action='store_false',
                      help='rebuild the SAT instance each worker iteration')
  parser.set_defaults(incremental=True)
  args = parser.parse_args()
  if args.map_strategy == 'xor':
    args.ands = 0
  args.init_lutvars_mode = init_lutvars_mode_from_args(args)
  args.free_init_lutvars = args.init_lutvars_mode == 'free'
  args.const_reg_values = const_reg_values_from_args(args)
  args.include_const_regs = bool(args.const_reg_values)
  if args.state is None:
    args.state = default_state_path(args)

  resources = choose_resources(args)
  args.workers = resources['workers']
  args.solver_threads = resources['solver_threads']
  if args.wall_time_limit is not None:
    args.time_limit = args.wall_time_limit * args.solver_threads
  args.effective_time_limit = args.time_limit
  args.resolved_workers = resources['workers']
  args.resolved_solver_threads = resources['solver_threads']
  args.resource_plan = resources
  print('resource_plan', resources, flush=True)

  ctx = mp.get_context('spawn')
  manager = ctx.Manager()
  lock = manager.Lock()
  stop_event = manager.Event()
  out_queue = manager.Queue()
  shared_minterms = manager.list()

  initial = set()
  load_paths = []
  if not args.fresh:
    load_paths.append(args.state)
    if args.load_state is not None:
      load_paths.append(args.load_state)
  for load_path in load_paths:
    if load_path and os.path.exists(load_path):
      with open(load_path, 'r', encoding='utf-8') as handle:
        initial.update(json.load(handle).get('minterms', ()))
  if not initial:
    for worker_id in range(args.workers):
      initial.update(seed_minterms(
        args.nbits, worker_id, args.seed_size,
        'random' if args.counterexample_strategy == 'mixed'
        else args.counterexample_strategy))
  shared_minterms.extend(sorted(initial))

  events = []
  processes = [
    ctx.Process(target=worker_main,
                args=(worker_id, args, resources, shared_minterms, lock,
                      stop_event, out_queue))
    for worker_id in range(args.workers)
  ]
  start = time.time()
  for process in processes:
    process.start()
  try:
    while any(process.is_alive() for process in processes):
      try:
        event = out_queue.get(timeout=5)
      except Exception:
        save_shared_state(args.state, args, list(shared_minterms), events)
        continue
      events.append({k: v for k, v in event.items() if k != 'result'})
      print(event if event.get('type') != 'solution'
            else {k: v for k, v in event.items() if k != 'result'},
            flush=True)
      save_shared_state(args.state, args, list(shared_minterms), events)
      if event.get('type') == 'solution':
        json_path, text_path = write_solution_artifacts(args, event['result'])
        print('solution_artifacts', {'json': json_path, 'text': text_path},
              flush=True)
        stop_event.set()
        break
      if event.get('type') == 'error':
        break
  finally:
    stop_event.set()
    for process in processes:
      if process.is_alive():
        process.terminate()
    for process in processes:
      process.join()
    save_shared_state(args.state, args, list(shared_minterms), events)
    print('done', {
      'elapsed_seconds': time.time() - start,
      'shared_minterms': len(set(shared_minterms)),
    }, flush=True)


if __name__ == '__main__':
  main()
