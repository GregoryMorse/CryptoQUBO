#!/usr/bin/env python3
"""Read-only resource and solver preflight for the authorized research hosts."""

from __future__ import annotations

import argparse
import importlib.metadata
import json
from pathlib import Path
import socket


def memory_info():
  result = {}
  for line in Path('/proc/meminfo').read_text().splitlines():
    key, value = line.split(':', 1)
    fields = value.split()
    result[key] = int(fields[0]) * (1024 if len(fields) > 1 else 1)
  return result


def cgroup_limits():
  relative = next(
    line.split(':', 2)[2] for line in Path('/proc/self/cgroup').read_text().splitlines()
    if line.startswith('0::')
  )
  root = Path('/sys/fs/cgroup') / relative.lstrip('/')
  return {
    'path': str(root),
    **{
      name: (root / name).read_text().strip() if (root / name).exists() else None
      for name in ('memory.max', 'memory.high', 'memory.swap.max',
                   'memory.current', 'memory.events', 'cpu.max', 'pids.max')
    },
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('--solver', action='store_true')
  parser.add_argument('--expect-memory-bytes', type=int)
  args = parser.parse_args()
  memory = memory_info()
  limits = cgroup_limits()
  report = {
    'hostname': socket.gethostname(),
    'memory_total_bytes': memory['MemTotal'],
    'memory_available_bytes': memory['MemAvailable'],
    'swap_used_bytes': memory['SwapTotal'] - memory['SwapFree'],
    'cgroup': limits,
    'packages': {},
  }
  for name in ('numpy', 'scipy', 'sympy', 'gurobipy', 'pytest', 'dimod',
               'bitarray', 'python-sat', 'networkx', 'minorminer'):
    try:
      report['packages'][name] = importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
      report['packages'][name] = None
  if args.expect_memory_bytes is not None:
    assert limits['memory.max'] == str(args.expect_memory_bytes), limits
    assert limits['memory.swap.max'] == '0', limits
    assert args.expect_memory_bytes <= memory['MemTotal'] // 2
    report['hard_memory_limit_verified'] = True
  if args.solver:
    try:
      import gurobipy as gp
      with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.start()
        with gp.Model(env=env) as model:
          model.Params.Threads = 1
          model.Params.SoftMemLimit = 0.25
          variable = model.addVar(vtype=gp.GRB.BINARY)
          model.setObjective(variable, gp.GRB.MAXIMIZE)
          model.optimize()
          report['gurobi_control'] = {'status': model.Status,
                                      'objective': model.ObjVal}
    except Exception as error:
      report['gurobi_control'] = {'error_type': type(error).__name__,
                                  'message': str(error)}
  print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
  main()
