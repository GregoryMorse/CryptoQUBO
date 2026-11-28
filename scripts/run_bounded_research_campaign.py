#!/usr/bin/env python3
"""Run a finite research manifest inside a verified Linux memory cgroup.

Each child also receives its own address-space limit and the whole process
tree shares a small CPU affinity set.  Low system memory aborts this campaign
only; unrelated university jobs are never touched.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import resource
import signal
import socket
import subprocess
import sys
import time

try:
  from .research_server_preflight import cgroup_limits, memory_info
except ImportError:
  from research_server_preflight import cgroup_limits, memory_info


ALLOWED_HOSTS = {'dfe1.elte.hu', 'dfe2.elte.hu'}
GIB = 1 << 30


def validate_budget(total_memory, hard_limit, swap_limit, child_limit,
                    parallel, cpu_count, host_cpu_count):
  if hard_limit is None or hard_limit > total_memory // 2:
    raise ValueError('a finite aggregate memory.max <= half host RAM is required')
  if swap_limit != 0:
    raise ValueError('campaign swap must be disabled')
  if parallel < 1 or child_limit < GIB:
    raise ValueError('invalid child memory or concurrency limit')
  if parallel * child_limit + GIB > hard_limit:
    raise ValueError('child address-space budgets must leave 1 GiB headroom')
  if not 1 <= cpu_count <= host_cpu_count // 2:
    raise ValueError('CPU affinity must use at most half host CPUs')


def validate_aggregate_memory(total_memory, limits):
  """Fail closed if simultaneous owned campaign caps exceed half host RAM."""
  if any(limit is None or limit == 'max' for limit in limits):
    raise ValueError('every simultaneous owned campaign needs a finite RAM cap')
  if sum(map(int, limits)) > total_memory // 2:
    raise ValueError('combined owned campaign RAM caps exceed half host RAM')


def simultaneous_memory_caps(cgroup_path):
  result = {}
  for sibling in Path(cgroup_path).parent.iterdir():
    if not sibling.name.startswith('cryptoqubo-'):
      continue
    try:
      result[sibling.name] = (sibling / 'memory.max').read_text().strip()
    except FileNotFoundError:
      # A stopped systemd unit can disappear between directory listing/read.
      continue
  return result


def atomic_json(path, value):
  temporary = path.with_suffix(path.suffix + '.tmp')
  temporary.write_text(json.dumps(value, indent=2) + '\n')
  temporary.replace(path)


def terminate_children(active):
  for process, _stream, _job, _started in active:
    if process.poll() is None:
      os.killpg(process.pid, signal.SIGTERM)
  deadline = time.monotonic() + 5
  while time.monotonic() < deadline and any(p.poll() is None for p, *_ in active):
    time.sleep(0.2)
  for process, stream, _job, _started in active:
    if process.poll() is None:
      os.killpg(process.pid, signal.SIGKILL)
    process.wait()
    stream.close()


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('--manifest', type=Path, required=True)
  parser.add_argument('--parallel', type=int, default=4)
  parser.add_argument('--cpus', type=int, default=16)
  parser.add_argument('--child-memory-gib', type=int, default=6)
  parser.add_argument('--max-seconds', type=int, default=1800)
  args = parser.parse_args()
  if socket.getfqdn() not in ALLOWED_HOSTS:
    raise SystemExit('this launcher permits only the authorized .78 and .111 hosts')
  memory = memory_info()
  limits = cgroup_limits()
  hard = limits['memory.max']
  hard = None if hard in (None, 'max') else int(hard)
  swap = limits['memory.swap.max']
  swap = None if swap in (None, 'max') else int(swap)
  child_bytes = args.child_memory_gib * GIB
  available_cpus = sorted(os.sched_getaffinity(0))
  validate_budget(memory['MemTotal'], hard, swap, child_bytes,
                  args.parallel, args.cpus, len(available_cpus))
  concurrent_caps = simultaneous_memory_caps(limits['path'])
  validate_aggregate_memory(memory['MemTotal'], concurrent_caps.values())
  selected_cpus = available_cpus[-args.cpus:]
  os.sched_setaffinity(0, selected_cpus)
  manifest = json.loads(args.manifest.read_text())
  jobs = list(manifest['jobs'])
  if any(int(job.get('threads', 1)) > args.cpus // args.parallel for job in jobs):
    raise SystemExit('worker threads exceed the declared CPU budget')
  output = Path(manifest['output_directory'])
  output.mkdir(parents=True, exist_ok=True)
  summary = {
    'format': 'cryptoqubo.bounded-research-campaign.v1',
    'status': 'running', 'hostname': socket.getfqdn(), 'limits': limits,
    'affinity': selected_cpus, 'parallel': args.parallel,
    'child_address_space_bytes': child_bytes, 'jobs': [],
    'minimum_system_available_bytes': memory['MemAvailable'],
    'peak_cgroup_bytes': 0,
    'concurrent_owned_memory_caps': concurrent_caps,
  }
  summary_path = output / 'campaign_summary.json'
  environment = dict(os.environ)
  for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
               'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    environment[name] = '1'
  environment['PYTHONUNBUFFERED'] = '1'

  def child_limits():
    resource.setrlimit(resource.RLIMIT_AS, (child_bytes, child_bytes))
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

  active = []
  started = time.monotonic()
  reserve = max(memory['MemTotal'] // 4, hard)
  try:
    while jobs or active:
      available = memory_info()['MemAvailable']
      concurrent_caps = simultaneous_memory_caps(limits['path'])
      try:
        validate_aggregate_memory(memory['MemTotal'], concurrent_caps.values())
      except ValueError:
        summary['status'] = 'stopped_aggregate_memory_budget'
        summary['concurrent_owned_memory_caps'] = concurrent_caps
        break
      summary['minimum_system_available_bytes'] = min(
        summary['minimum_system_available_bytes'], available)
      current = int(Path(limits['path'], 'memory.current').read_text())
      summary['peak_cgroup_bytes'] = max(summary['peak_cgroup_bytes'], current)
      if available < reserve:
        summary['status'] = 'stopped_low_system_memory'
        break
      if time.monotonic() - started >= args.max_seconds:
        summary['status'] = 'stopped_wall_limit'
        break
      while jobs and len(active) < args.parallel:
        job = jobs.pop(0)
        name = job['name']
        if Path(name).name != name:
          raise ValueError('job name must be a filename component')
        stream = (output / (name + '.log')).open('w')
        command = [sys.executable, *job['args']]
        process = subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT,
                                   env=environment, preexec_fn=child_limits,
                                   start_new_session=True)
        active.append((process, stream, job, time.monotonic()))
        print(json.dumps({'event': 'launched', 'name': name, 'pid': process.pid}), flush=True)
      for item in tuple(active):
        process, stream, job, job_started = item
        returncode = process.poll()
        if returncode is None:
          continue
        stream.close()
        active.remove(item)
        record = {'name': job['name'], 'returncode': returncode,
                  'seconds': time.monotonic() - job_started}
        summary['jobs'].append(record)
        print(json.dumps({'event': 'completed', **record}), flush=True)
      summary['elapsed_seconds'] = time.monotonic() - started
      atomic_json(summary_path, summary)
      time.sleep(1)
    else:
      summary['status'] = ('complete_with_failed_jobs' if any(
        job['returncode'] != 0 for job in summary['jobs']) else 'complete')
  finally:
    terminate_children(active)
    summary['unstarted_jobs'] = [job['name'] for job in jobs]
    summary['elapsed_seconds'] = time.monotonic() - started
    summary['final_memory_events'] = Path(limits['path'], 'memory.events').read_text()
    atomic_json(summary_path, summary)
    print(json.dumps({'event': 'campaign_finished', 'status': summary['status'],
                      'jobs_completed': len(summary['jobs'])}), flush=True)


if __name__ == '__main__':
  main()
