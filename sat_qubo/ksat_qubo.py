from .qubo_encoding import *

def clause_sort_key(clause):
  return (len(clause), tuple(sorted(clause)))
def normalize_cnf(cnf):
  return sorted({frozenset(clause) for clause in cnf}, key=clause_sort_key)

def _xor_row_proxy(support):
  weight = len(support)
  auxiliaries = 0 if weight <= 1 else (weight - 1).bit_length() - 1
  return (
    auxiliaries,
    weight * (weight + 1) // 2 + weight * auxiliaries,
    weight,
  )

def _project_affine_outputs(rows, temporary_groups):
  """Existentially eliminate temporary affine outputs by sparse GF(2) pivots."""
  row_data = {
    index: [set(support), parity, preferred]
    for index, (support, parity, preferred) in enumerate(rows)
  }
  incidence = {}
  for row_index, (support, _parity, _preferred) in row_data.items():
    for variable in support:
      incidence.setdefault(variable, set()).add(row_index)

  def eliminate(variable):
    incident = tuple(incidence.get(variable, ()))
    if not incident:
      return
    if len(incident) < 2:
      raise AssertionError(("unconstrained affine output", variable))
    pivot = min(
      incident,
      key=lambda candidate: (
        tuple(sum(values) for values in zip(*(
          _xor_row_proxy(
            row_data[row_index][0] ^ row_data[candidate][0]
          )
          for row_index in incident
          if row_index != candidate
        ))),
        _xor_row_proxy(row_data[candidate][0]),
        candidate,
      ),
    )
    pivot_support, pivot_parity, _pivot_preferred = row_data[pivot]
    for member in tuple(pivot_support):
      incidence[member].remove(pivot)
    del row_data[pivot]
    for row_index in incident:
      if row_index == pivot:
        continue
      support, parity, preferred = row_data[row_index]
      for member in tuple(support):
        incidence[member].remove(row_index)
      support.symmetric_difference_update(pivot_support)
      parity ^= pivot_parity
      if preferred not in support:
        preferred = None
      row_data[row_index] = [support, parity, preferred]
      for member in support:
        incidence.setdefault(member, set()).add(row_index)
    incidence.pop(variable, None)

  # Minimum-degree elimination across all S-box groups avoids catastrophic
  # fill-in when a MixColumns row touches outputs from four different boxes.
  remaining = {variable for group in temporary_groups for variable in group}
  while remaining:
    variable = min(
      remaining,
      key=lambda candidate: (
        len(incidence.get(candidate, ())),
        repr(candidate),
      ),
    )
    eliminate(variable)
    remaining.remove(variable)

  unique = {}
  for support, parity, preferred in row_data.values():
    if not support:
      if parity:
        raise ValueError("affine output projection produced an inconsistency")
      continue
    key = frozenset(support)
    if key in unique:
      if unique[key][0] != parity:
        raise ValueError("affine output projection produced opposite rows")
      continue
    unique[key] = (parity, preferred)
  return [
    (set(support), parity, preferred)
    for support, (parity, preferred) in unique.items()
  ]

def expand_affine_output_bases(qubomaps, protected=()):
  """Expand tagged affine systems and project internal output wires."""
  protected = set(protected)
  referenced = set()
  for outputs, relation in qubomaps:
    if relation[0] == AFFINEOUTPUTBASIS:
      continue
    if relation[0] in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR):
      referenced.update(relation[1][1])
  temporary_groups = []
  expanded = []
  for outputs, relation in qubomaps:
    if relation[0] != AFFINEOUTPUTBASIS:
      expanded.append((outputs, relation))
      continue
    specification, inputs = relation[1]
    source_masks, source_constants, equation_basis = specification
    if not (
      len(outputs)
      == len(source_masks)
      == len(source_constants)
      == len(equation_basis)
    ):
      raise ValueError("malformed affine output-basis relation")
    source_count = len(source_masks)
    projectable = tuple(
      output
      for output in outputs
      if output in referenced and output not in protected
    )
    if projectable:
      if len(projectable) != len(outputs):
        raise ValueError("an affine output group is only partially internal")
      temporary_groups.append(projectable)
    selected_masks = []
    for row_mask, preferred_pivot in equation_basis:
      if row_mask <= 0 or row_mask >= (1 << source_count):
        raise ValueError("affine output-basis row mask is out of range")
      selected_masks.append(row_mask)
      input_mask = 0
      parity = 0
      support = []
      for source_index in range(source_count):
        if not row_mask & (1 << source_index):
          continue
        support.append(outputs[source_index])
        input_mask ^= source_masks[source_index]
        parity ^= source_constants[source_index]
      support.extend(
        inputs[position]
        for position in range(len(inputs))
        if input_mask & (1 << position)
      )
      if preferred_pivot is not None:
        if not row_mask & (1 << preferred_pivot):
          raise ValueError("preferred affine output pivot is absent from its row")
        output = outputs[preferred_pivot]
      else:
        output = support[0]
      row_inputs = tuple(variable for variable in support if variable != output)
      expanded.append((
        (output,),
        (
          MULTIXNOR if parity else MULTIXOR,
          ((), row_inputs),
        ),
      ))
    # Full GF(2) rank is required for equivalence to the direct output system.
    basis = {}
    for original in selected_masks:
      value = original
      while value:
        pivot = value.bit_length() - 1
        if pivot in basis:
          value ^= basis[pivot]
        else:
          basis[pivot] = value
          break
    if len(basis) != source_count:
      raise ValueError("affine output equation basis is singular")
  non_xor = [
    relation
    for relation in expanded
    if relation[1][0] not in (MULTIXOR, MULTIXNOR)
  ]
  xor_rows = [
    (
      set(relation[0]) | set(relation[1][1][1]),
      relation[1][0] == MULTIXNOR,
      relation[0][0],
    )
    for relation in expanded
    if relation[1][0] in (MULTIXOR, MULTIXNOR)
  ]
  if temporary_groups:
    xor_rows = _project_affine_outputs(xor_rows, temporary_groups)
  projected = []
  for support, parity, preferred in xor_rows:
    output = preferred if preferred in support else min(
      support,
      key=lambda value: (type(value).__name__, repr(value)),
    )
    projected.append((
      (output,),
      (
        MULTIXNOR if parity else MULTIXOR,
        (
          (),
          tuple(sorted(
            support - {output},
            key=lambda value: (type(value).__name__, repr(value)),
          )),
        ),
      ),
    ))
  return non_xor + projected

def max_three_sat_qubo(clauses, key, varidx, idx, varmap, bqm, const, submap, nusslein=False):
  import numpy as np
  clauses = normalize_cnf(clauses)
  #def check(validsub, correct, computed): return (correct == 0) == (computed == 0) if validsub else correct <= computed
  if nusslein:
    #Nusslein - a, b, c: [check(s == (x_i or x_j), 1-(x_i or x_j or x_k), 1+2*x_i*x_j-2*x_i*s-2*x_j*s-x_k+x_k*s+s) for x_i, x_j, x_k, s in [(x_i,x_j,x_k,gen(x_i or x_j)) for gen in (lambda z: z, lambda z: 1-z) for x_i, x_j, x_k in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1))]]
    #Nusslein - a, b, ~c: [2*x_i*x_j-2*x_i*s-2*x_j*s+x_k-x_k*s+2*s for x_i, x_j, x_k, s in [(x_i,x_j,x_k,gen(x_i or x_j)) for gen in (lambda z: z, lambda z: 1-z) for x_i, x_j, x_k in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1))]]
    #Nusslein - a, ~b, ~c: [2*x_i-2*x_i*x_j-2*x_i*s+2*x_j*s+x_k-x_k*s for x_i, x_j, x_k, s in [(x_i,x_j,x_k,gen(x_i or (1-x_j))) for gen in (lambda z: z, lambda z: 1-z) for x_i, x_j, x_k in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1))]]
    #Nusslein - ~a, ~b, ~c: [1-x_i+x_i*x_j+x_i*x_k+x_i*s-x_j+x_j*x_k+x_j*s-x_k+x_k*s-s for x_i, x_j, x_k, s in [(x_i,x_j,x_k,gen((1-x_i) and (1-x_j) and (1-x_k))) for gen in (lambda z: z, lambda z: 1-z) for x_i, x_j, x_k in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1))]]
    o3 = [0,0,-1,2,0,0,-2,-2,1,1,1] #a or b
    o2m1 = [0,0,1,2,0,0,-2,-2,-1,2,0] #a or b
    o1m2 = [2,0,1,-2,0,0,-2,2,-1,0,0] #a or not b
    om3 = [-1,-1,-1,1,1,1,1,1,1,-1,1] #not a and not b and not c
    reclauses, encodings = [], []
    for b, clause in enumerate(clauses):
      s = 's' + str(idx+b)
      varmap[varidx + idx + 1 + b] = s
      i, j, k = clause
      if i > 0 and j > 0 and k > 0: reclauses.append((i, j, k)); encodings.append(o3); subst = nary_func_to_num(lambda a, b: a | b, 2)
      elif i < 0 and j < 0 and k < 0: reclauses.append((i, j, k)); encodings.append(om3); subst = nary_func_to_num(lambda a, b, c: (1-a) & (1-b) & (1-c), 3)
      elif i > 0 and j > 0 and k < 0: reclauses.append((i, j, k)); encodings.append(o2m1); subst = nary_func_to_num(lambda a, b: a | b, 2)
      elif i > 0 and j < 0 and k < 0: reclauses.append((i, j, k)); encodings.append(o1m2); subst = nary_func_to_num(lambda a, b: a | (1-b), 2)

      elif i > 0 and j < 0 and k > 0: reclauses.append((i, k, j)); encodings.append(o2m1); subst = nary_func_to_num(lambda a, b: a | b, 2)
      elif i < 0 and j > 0 and k > 0: reclauses.append((k, j, i)); encodings.append(o2m1); subst = nary_func_to_num(lambda a, b: a | b, 2)
      elif i < 0 and j > 0 and k < 0: reclauses.append((j, i, k)); encodings.append(o1m2); subst = nary_func_to_num(lambda a, b: a | (1-b), 2)
      elif i < 0 and j < 0 and k > 0: reclauses.append((k, j, i)); encodings.append(o1m2); subst = nary_func_to_num(lambda a, b: a | (1-b), 2)
      else: assert False
      i, j, k = reclauses[-1]
      submap[s] = ((varmap[abs(i)], varmap[abs(j)], varmap[abs(k)]) if i < 0 and j < 0 and k < 0 else (varmap[abs(i)], varmap[abs(j)]), NARYFUNC, subst)
  else:
    opt3, opt2m1_1, opt2m1_2, opt2m1_3, opt1m2_1, opt1m2_2, opt1m2_3, optm3 = [all_ternary_qubo[0][nary_func_to_num(ternsat, 3)][1:len(allbinarysubs)+1] for ternsat in allternarysat]
    s = 's' + str(idx)
    varmap[varidx + idx + 1] = s
    reclauses, encodings = [], []
    for clause in clauses:
      i, j, k = clause
      i, j, k = abs(i), abs(j), abs(k)
      if (i, j) == key: i, j, k = clause #nothing
      elif (j, i) == key: j, i, k = clause #swap i,j
      elif (i, k) == key: i, k, j = clause #swap j,k
      elif (k, i) == key: j, k, i = clause #i=k,j=i
      elif (j, k) == key: k, i, j = clause #i=j,j=k
      elif (k, j) == key: k, j, i = clause #swap i,k
      else: assert False
      reclauses.append((i, j, k))
      if i > 0 and j > 0 and k > 0: encodings.append(opt3)
      elif i < 0 and j < 0 and k < 0: encodings.append(optm3)
      elif i > 0 and j > 0 and k < 0: encodings.append(opt2m1_1)
      elif i > 0 and j < 0 and k < 0: encodings.append(opt1m2_1)

      elif i > 0 and j < 0 and k > 0: encodings.append(opt2m1_2)
      elif i < 0 and j > 0 and k > 0: encodings.append(opt2m1_3)
      elif i < 0 and j > 0 and k < 0: encodings.append(opt1m2_2)
      elif i < 0 and j < 0 and k > 0: encodings.append(opt1m2_3)
      else: assert False
    #ours - a, b, c: [1-x_k+x_i*x_j-x_i*s-x_j*s+x_k*s for x_i, x_j, x_k, s in [(x_i,x_j,x_k,gen(x_i or x_j)) for gen in (lambda z: z, lambda z: 1-z) for x_i, x_j, x_k in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1))]]
    #ours - ~a, ~b, ~c: [x_i*x_j-x_i*s-x_j*s+x_k*s+s for x_i, x_j, x_k, s in [(x_i,x_j,x_k,gen(x_i and x_j)) for gen in (lambda z: z, lambda z: 1-z) for x_i, x_j, x_k in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1))]]
    summed = [(i, np.sum(np.vstack([encoding[i] for encoding in encodings]), axis=0)) for i in range(len(allbinarysubs)) if all(not encoding[i] is None for encoding in encodings)]
    optidx = max((x for x in summed), key=lambda x: np.count_nonzero(x[1][:-1] == 0))[0]
    encodings = [encoding[optidx] for encoding in encodings]
    submap[s] = ((varmap[key[0]], varmap[key[1]]), NARYFUNC, nary_func_to_num(lambda a, b: allbinarysubs[optidx](a, b, None), 2))
  for b, clause in enumerate(reclauses):
    s = varidx+idx+1+(b if nusslein else 0)
    i, j, k = clause    
    i, j, k = abs(i), abs(j), abs(k)
    C = encodings[b]
    bqm, const, submap, idx = ilp_to_bqm(bqm, const, submap, idx, (varmap[i], varmap[j], varmap[k]), C, [submap[varmap[s]][2]], subs=[varmap[s]])
  return bqm, const, idx+len(clauses) if nusslein else idx+1
def find_two_sat_in_three(cnf):
  import itertools
  two_clause = {}
  for clause in normalize_cnf(cnf):
    if len(clause) != 2: continue
    key = frozenset(abs(x) for x in clause)
    if not key in two_clause: two_clause[key] = []
    two_clause[key].append(clause)
  clause_groups = []
  for clause in normalize_cnf(cnf):
    if len(clause) <= 2: continue
    a, b, c = clause
    a, b, c = abs(a), abs(b), abs(c)
    key1, key2, key3 = frozenset((a, b)), frozenset((b, c)), frozenset((a, c))
    clause_group = [clause]
    if key1 in two_clause: clause_group.extend(two_clause[key1])
    if key2 in two_clause: clause_group.extend(two_clause[key2])
    if key3 in two_clause: clause_group.extend(two_clause[key3])
    if len(clause_group) >= 2: clause_groups.append(clause_group)
  return clause_groups
def find_three_sat_common_two(cnf, excluded):
  mp, revmap, clause_map = {}, {}, {}
  def add_map(key):
    if key[0] > key[1]: key = (key[1], key[0])
    if not key in mp: mp[key] = 0
    mp[key] += 1
  def add_clause_map(key, val):
    if key[0] > key[1]: key = (key[1], key[0])
    if not key in clause_map: clause_map[key] = []
    clause_map[key].append(val)
  def del_clause_map(key, clause, exclude):
    if key[0] > key[1]: key = (key[1], key[0])
    if key != exclude:
      clause_map[key].remove(clause)
      revmap[mp[key]].remove(key)
      if len(revmap[mp[key]]) == 0: del revmap[mp[key]]
      if mp[key]-1 != 0:
        if not mp[key]-1 in revmap: revmap[mp[key]-1] = []
        revmap[mp[key]-1].append(key)
      mp[key] -= 1
  for clause in normalize_cnf(cnf):
    if len(clause) <= 2 or clause in excluded: continue
    a, b, c = clause
    a, b, c = abs(a), abs(b), abs(c)
    add_map((a,b)); add_map((b,c)); add_map((a,c))
    add_clause_map((a,b), clause); add_clause_map((b,c), clause); add_clause_map((a,c), clause)
  for key in mp:
    if not mp[key] in revmap: revmap[mp[key]] = []
    revmap[mp[key]].append(key)
  clause_groups = []
  while True:
    if len(revmap) == 0: break
    mx = max(revmap)
    clause_group = revmap[mx].pop()
    if len(revmap[mx]) == 0: del revmap[mx]
    clause_groups.append((clause_group, clause_map[clause_group]))
    for del_clause in clause_map[clause_group]:
      a, b, c = del_clause
      a, b, c = abs(a), abs(b), abs(c)
      del_clause_map((a, b), del_clause, clause_group)
      del_clause_map((b, c), del_clause, clause_group)
      del_clause_map((a, c), del_clause, clause_group)
  return clause_groups
def random_k_sat(n, clauses, k=3):
  import numpy as np
  return ((np.random.randint(0, 2, (clauses, k))*2-1) * np.vstack([np.random.choice(np.arange(1, n+1), (k,), replace=False) for _ in range(clauses)])).tolist()
def check_random_three_sat():
  vs, subvars, subvarsold, nzeros, nzerosold, physqbits, physqbitsold, qbsolvs, qbsolvsold, dwaves, dwavesold = [], [], [], [], [], [], [], [], [], [], []
  import dwavelic #export DWAVE_API_TOKEN=<token>
  from dwave.system import DWaveSampler, FixedEmbeddingComposite
  from dwave.preprocessing import ScaleComposite  
  import minorminer, dimod
  adv_sampler = DWaveSampler(solver=dict(topology__type="pegasus"), token=None)
  iterations = 20
  k = 8
  nusslein_vars = lambda x: (1 if x==3 else 0) if x <= 3 else x.bit_length()+nusslein_vars(x.bit_length())
  #n+int(4.26*n)*nusslein_vars(k)=5614/8 or n(1+4.26*nusslein_vars(k))=5614/8
  experiment_sizes = [8, 16, 32, 48, 64, 80, 96, 112, 128, 136] if k == 3 else [x for x in range(k, int(5614/8/(1+4.26*nusslein_vars(k)))+1, 2)]
  qbsolvminer_sizes = experiment_sizes #list(range(3, 96+1))
  import os
  fname = "qubosat" + str(k)
  if os.path.exists(fname + ".p"):
    with open(fname + ".p", 'rb') as f:
      import pickle
      vs, subvars, subvarsold, nzeros, nzerosold, physqbits, physqbitsold, qbsolvs, qbsolvsold, dwaves, dwavesold = pickle.load(f)
  for n in range(k if len(vs)==0 else vs[-1]+1, 384+1):
    vs.append(n)
    subvar, subvarold, nzero, nzeroold, countsat, countsatold, physqbit, physqbitold, dcountsat, dcountsatold = 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
    print("Starting", n)
    for _ in range(iterations):
      #3-SAT: var*cvr=clauses
      while True:
        cnf = random_k_sat(n, int(4.26*n), k)
        #solved_vars, elimvars, cnf = reduce_sat(cnf)
        if len(cnf) != 0 and all(len(clause)!=0 for clause in cnf): break
      #clause_groups = find_three_sat_common_two(cnf, [])
      #subvar += len(clause_groups)
      #subvarold += sum(1 for clause in cnf if len(clause)==3)
      #varmap = {i+1: str('x') + str(i) for i in range(n)}
      #bqm, const, varmap, submap = max_three_sat_to_qubo(cnf, varmap, False)
      #nzero += sum(1 for x in bqm if bqm[x] != 0)
      #varmapold = {i+1: str('x') + str(i) for i in range(n)}
      #bqmold, constold, varmapold, submapold = max_three_sat_to_qubo(cnf, varmapold, True)
      #nzeroold += sum(1 for x in bqmold if bqmold[x] != 0)
      varmap = {i+1: str('x') + str(i) for i in range(n)}
      bqm, const, varmap, submap = max_ksat_to_qubo(cnf, varmap, False)
      subvar += len(varmap)-n
      nzero += sum(1 for x in bqm if bqm[x] != 0)
      varmapold = {i+1: str('x') + str(i) for i in range(n)}
      bqmold, constold, varmapold, submapold = max_ksat_to_qubo(cnf, varmapold, True)
      subvarold += len(varmapold)-n
      nzeroold += sum(1 for x in bqmold if bqmold[x] != 0)
      
      revvarmap = {str('x') + str(i): i+1 for i in range(n)}
      if n in qbsolvminer_sizes:
        sat, sol = do_qbsolv(bqm, None) #const
        checkmaxsat = {revvarmap[x] if not x in sol or sol[x]!=0 else -revvarmap[x] for x in revvarmap}
        countsat += sum(1 for clause in cnf if any(x in checkmaxsat for x in clause))
        sat, sol = do_qbsolv(bqmold, None) #constold
        checkmaxsat = {revvarmap[x] if not x in sol or sol[x]!=0 else -revvarmap[x] for x in revvarmap}
        countsatold += sum(1 for clause in cnf if any(x in checkmaxsat for x in clause))
        print("qbsolv", n, countsat, countsatold, subvar, subvarold, nzero, nzeroold)

      if n in qbsolvminer_sizes and not adv_sampler is None:
        dwavebqm = dimod.binary.as_bqm(bqm, 'BINARY')
        embedding = minorminer.find_embedding(
          dimod.to_networkx_graph(dwavebqm), adv_sampler.to_networkx_graph())
        physqbit += len(set.union(*(set(embedding[x]) for x in embedding)))
        dwavebqmold = dimod.binary.as_bqm(bqmold, 'BINARY')
        embeddingold = minorminer.find_embedding(
          dimod.to_networkx_graph(dwavebqmold), adv_sampler.to_networkx_graph())
        physqbitold += len(set.union(*(set(embeddingold[x]) for x in embeddingold)))
        if n in experiment_sizes:
          chain_strength = max(abs(bqm[x]) for x in bqm)
          sampleset = FixedEmbeddingComposite(
                      ScaleComposite(adv_sampler),
                      embedding=embedding,
                  ).sample(
                      dwavebqm,
                      quadratic_range=adv_sampler.properties["extended_j_range"],
                      bias_range=adv_sampler.properties["h_range"],
                      chain_strength=chain_strength,
                      num_reads=100,
                      auto_scale=False,
                      label="Max-3-SAT",
                  )
          sol = sampleset.samples(1)[0]
          checkmaxsat = {revvarmap[x] if not x in sol or sol[x]!=0 else -revvarmap[x] for x in revvarmap}
          dcountsat += sum(1 for clause in cnf if any(x in checkmaxsat for x in clause))

          chain_strength = max(abs(bqmold[x]) for x in bqmold)
          sampleset = FixedEmbeddingComposite(
                      ScaleComposite(adv_sampler),
                      embedding=embeddingold,
                  ).sample(
                      dwavebqmold,
                      quadratic_range=adv_sampler.properties["extended_j_range"],
                      bias_range=adv_sampler.properties["h_range"],
                      chain_strength=chain_strength,
                      num_reads=100,
                      auto_scale=False,
                      label="Max-3-SAT",
                  )
          sol = sampleset.samples(1)[0]
          checkmaxsat = {revvarmap[x] if not x in sol or sol[x]!=0 else -revvarmap[x] for x in revvarmap}
          dcountsatold += sum(1 for clause in cnf if any(x in checkmaxsat for x in clause))
          print("dwave", n, dcountsat, dcountsatold, physqbit, physqbitold)
    subvars.append(subvar/iterations); subvarsold.append(subvarold/iterations)
    nzeros.append(nzero/iterations); nzerosold.append(nzeroold/iterations)
    if n in qbsolvminer_sizes:
      qbsolvs.append(countsat/iterations); qbsolvsold.append(countsatold/iterations)
      physqbits.append(physqbit/iterations); physqbitsold.append(physqbitold/iterations)
    if n in experiment_sizes: dwaves.append(dcountsat/iterations); dwavesold.append(dcountsatold/iterations)    
    with open(fname + ".p", 'wb') as f:
      import pickle
      pickle.dump((vs, subvars, subvarsold, nzeros, nzerosold, physqbits, physqbitsold, qbsolvs, qbsolvsold, dwaves, dwavesold), f)
def random_sat_plots():
  import os
  nusslein_vars = lambda x: (1 if x==3 else 0) if x <= 3 else x.bit_length()+nusslein_vars(x.bit_length())
  k = 3
  experiment_sizes = [8, 16, 32, 48, 64, 80, 96, 112, 128, 136] if k == 3 else [x for x in range(k, int(5614/8/(1+4.26*nusslein_vars(k)))+1, 2)]
  qbsolvminer_sizes = experiment_sizes  
  fname = "qubosat" + str(k)
  if os.path.exists(fname + ".p"):
    with open(fname + ".p", 'rb') as f:
      import pickle
      vs, subvars, subvarsold, nzeros, nzerosold, physqbits, physqbitsold, qbsolvs, qbsolvsold, dwaves, dwavesold = pickle.load(f)
  k = 8
  experiment_sizes8 = [8, 16, 32, 48, 64, 80, 96, 112, 128, 136] if k == 3 else [x for x in range(k, int(5614/8/(1+4.26*nusslein_vars(k)))+1, 2)]
  qbsolvminer_sizes8 = experiment_sizes8
  fname = "qubosat" + str(k)
  if os.path.exists(fname + ".p"):
    with open(fname + ".p", 'rb') as f:
      import pickle
      vs8, subvars8, subvarsold8, nzeros8, nzerosold8, physqbits8, physqbitsold8, qbsolvs8, qbsolvsold8, dwaves8, dwavesold8 = pickle.load(f)
  import matplotlib.pyplot as plt
  fig, (ax1,ax2) = plt.subplots(1, 2, figsize=(7,3.6))
  #ax.set_title("Comparison of Variables in QUBO Encoding")
  ax1.set_xlabel("SAT Variables")
  ax1.set_ylabel("Substitution Variables")
  ax1.plot(vs[::16], subvarsold[::16], label="Old 3-SAT", marker="o")
  ax1.plot(vs[::16], subvars[::16], label="New 3-SAT", marker="*")
  ax1.plot(vs8[::16], subvarsold8[::16], label="Old 8-SAT", marker="+")
  ax1.plot(vs8[::16], subvars8[::16], label="New 8-SAT", marker="x")
  ax1.legend()
  #fig.savefig("qubosatvar.png", format='png')
  #fig.savefig("qubosatvar.svg", format='svg')
  #fig, ax = plt.subplots()
  #ax.set_title("Comparison of Couplings in QUBO")
  ax2.set_xlabel("SAT Variables")
  ax2.set_ylabel("Non-Zero Couplings")
  ax2.plot(vs[::16], nzerosold[::16], label="Old 3-SAT", marker="o")
  ax2.plot(vs[::16], nzeros[::16], label="New 3-SAT", marker="*")
  ax2.plot(vs8[::16], nzerosold8[::16], label="Old 8-SAT", marker="+")
  ax2.plot(vs8[::16], nzeros8[::16], label="New 8-SAT", marker="x")
  ax2.legend()
  #fig.savefig("qubosatcoupling.png", format='png')
  #fig.savefig("qubosatcoupling.svg", format='svg')
  fig.tight_layout()
  fig.savefig("qubosatqubits.png", format='png')
  fig.savefig("qubosatqubits.svg", format='svg')
  fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7,3.6))
  #ax.set_title("Comparison of Physical Qubits Required")
  ax1.set_xlabel("SAT Variables")
  ax1.set_ylabel("Physical Qubits")
  ax1.plot(qbsolvminer_sizes, physqbitsold, label="Old 3-SAT", marker="o")
  ax1.plot(qbsolvminer_sizes, physqbits, label="New 3-SAT", marker="*")
  ax1.plot(qbsolvminer_sizes8, physqbitsold8, label="Old 8-SAT", marker="+")
  ax1.plot(qbsolvminer_sizes8, physqbits8, label="New 8-SAT", marker="x")
  ax1.legend()
  ax2.set_xlabel("SAT Variables")
  ax2.set_ylabel("Satisfied Clauses")
  ax2.plot(qbsolvminer_sizes, qbsolvsold, label="Old QbSolv 3-SAT", marker="o")
  ax2.plot(qbsolvminer_sizes, qbsolvs, label="New QbSolv 3-SAT", marker="*")
  ax2.plot(experiment_sizes, dwavesold, label="Old DWave 3-SAT", marker="+")
  ax2.plot(experiment_sizes, dwaves, label="New DWave 3-SAT", marker="x")
  #ax2.plot(qbsolvminer_sizes8, qbsolvsold8, label="Old QbSolv 8-SAT", marker="1")
  #ax2.plot(qbsolvminer_sizes8, qbsolvs8, label="New QbSolv 8-SAT", marker="2")
  ax2.plot(experiment_sizes8, dwavesold8, label="Old DWave 8-SAT", marker="v")
  ax2.plot(experiment_sizes8, dwaves8, label="New DWave 8-SAT", marker="^")
  ax2.legend(fontsize=8)
  fig.tight_layout()
  fig.savefig("qubosatexp.png", format='png')
  fig.savefig("qubosatexp.svg", format='svg')
def find_covering_clause_groups(cnf, formmaps):
  cnf = normalize_cnf(cnf)
  try:
    import settrie
  except ModuleNotFoundError:
    trie = None
    remaining = []
    for clause in cnf:
      key = frozenset(abs(x) for x in clause)
      for i, (stored_key, clauses) in enumerate(remaining):
        if stored_key == key:
          clauses.add(clause)
          break
      else:
        remaining.append((key, {clause}))
  else:
    trie = settrie.SetTrieMap()
    for clause in cnf:
      key = set(abs(x) for x in clause)
      if not key in trie:
        trie.add((key, set()))
      trie.get(key).add(clause)
  clausegroups = []
  for formmap in formmaps:
    clausegroup = []
    if trie is None:
      formmap = set(formmap)
      kept = []
      for key, val in remaining:
        if set(key).issubset(formmap):
          clausegroup.extend(sorted(val, key=clause_sort_key))
        else:
          kept.append((key, val))
      remaining = kept
    else:
      for k, val in sorted(list(trie.itersubsets(formmap)), key=lambda item: (len(item[0]), tuple(sorted(item[0])))):
        trie.remove(k)
        for c in sorted(val, key=clause_sort_key):
          clausegroup.append(c)
    clausegroups.append(clausegroup)
  """
  clausesizes = {}
  for clause in cnf:
    if not len(clause) in clausesizes: clausesizes[len(clause)] = set()
    clausesizes[len(clause)].add(clause)
  for size in sorted(clausesizes, reverse=True):
    while len(clausesizes[size]) != 0:
      clause = next(iter(clausesizes[size]))
      key, excludekey = set(abs(x) for x in clause), set()
      excludekey |= key
      clausegroup = []
      while len(key) != 0:
        subkey = key.pop()
        allsupers = trie.itersupersets({subkey})
        supkeys = []
        for k, val in allsupers:
          if len(k.intersection(excludekey)) == 1: continue
          trie.remove(k)
          supkeys.append(k)
          for c in val:
            clausesizes[len(c)].remove(c)
            clausegroup.append(c)
        for supkey in supkeys:
          allsubsets = trie.itersubsets(supkey)
          for k, val in allsubsets:
            trie.remove(k)
            key |= k - excludekey
            excludekey |= k
            for c in val:
              clausesizes[len(c)].remove(c)
              clausegroup.append(c)
      #print(len(clausegroup), len(excludekey))
      clausegroups.append(clausegroup)
  """
  return clausegroups
def max_ksat_to_qubo(
  cnf,
  varmap,
  nusslein=False,
  formmaps=None,
  qubomaps=(),
  nf_limit=None,
  xor_iterations=100_000,
  xor_seed=0,
  xor_fixed_point=True,
):
  cnf = normalize_cnf(cnf)
  protected = {
    varmap[abs(literal)]
    for clause in cnf
    for literal in clause
    if abs(literal) in varmap
  }
  qubomaps = expand_affine_output_bases(qubomaps, protected)
  bqm, const, idx, varidx = {}, 0, 0, max(
    max((abs(y) for x in cnf for y in x), default=0),
    max(varmap, default=0),
  )
  submap = {}
  qubomaps = simplify_xor_system(
    qubomaps,
    optimize=False,
    fixed_point=xor_fixed_point,
  )
  xor_qubomaps = [
    qubomap for qubomap in qubomaps
    if qubomap[1][0] in (MULTIXOR, MULTIXNOR)
  ]
  if len(xor_qubomaps) > 1 and xor_iterations > 0:
    non_xor_qubomaps = [
      qubomap for qubomap in qubomaps
      if qubomap[1][0] == QUBOLOGICMARKER
    ]
    background_bqm, _, _, _ = max_ksat_to_qubo(
      cnf,
      varmap.copy(),
      nusslein,
      formmaps,
      non_xor_qubomaps,
      nf_limit,
      xor_iterations=0,
      xor_seed=xor_seed,
    )
    optimized_xor_qubomaps = iter(simplify_xor_system(
      xor_qubomaps,
      background_bqm=background_bqm,
      iterations=xor_iterations,
      seed=xor_seed,
      fixed_point=False,
      partition_limit=nf_limit,
    ))
    qubomaps = [
      next(optimized_xor_qubomaps)
      if qubomap[1][0] in (MULTIXOR, MULTIXNOR)
      else qubomap
      for qubomap in qubomaps
    ]
  for qubomap in qubomaps:
    if qubomap[1][0] == QUBOLOGICMARKER:
      vs = qubomap[0]
      coeffs, subfuncs, outfuncs = qubomap[1][1][0]
      bqm, const, submap, idx = ilp_to_bqm(bqm, const, submap, idx, qubomap[1][1][1] + vs, coeffs, subfuncs)
    elif qubomap[1][0] in (MULTIXOR, MULTIXNOR):
      C = [(False, x) for x in qubomap[1][1][1]] + [(qubomap[1][0]==MULTIXOR, qubomap[0][0])]
      if not nf_limit is None:
        while len(C) > nf_limit:
          eqvar = varidx+idx+1
          varmap[eqvar] = 'a' + str(idx); idx += 1
          submap[varmap[eqvar]] = (C[:nf_limit-1], NARYCOUNTFUNC, set(range(1, nf_limit, 2)))
          bqm, const, submap, idx = nf_to_bqm(bqm, const, submap, idx, [(True, varmap[eqvar])] + C[:nf_limit-1], is_anf=True)
          C = C[nf_limit-1:] + [(False, varmap[eqvar])]
      bqm, const, submap, idx = nf_to_bqm(bqm, const, submap, idx, C, is_anf=True)
    else: assert False
  if nusslein:
    cnf3 = [x for x in cnf if len(x)<=3]
    s = [x for x in cnf if len(x)>3]
    while len(s) != 0:
      C = s.pop()
      h = (len(C)+1).bit_length()
      X = ['a' + str(idx+b) for b in range(h)]
      newC = [varidx + idx + 1 + b for b in range(h)]
      for b in range(h):
        varmap[varidx + idx + 1 + b] = X[b]
        submap[X[b]] = ([varmap[x if x > 0 else -x] for x in C], NARYFUNC, nary_func_to_num(lambda *args: get_nary_count_func({z for z in range(1,len(C)+1) if ((1<<b)&z)!=0})(*(y if x > 0 else 1-y for x, y in zip(C, args))), len(C)))
      idx += h
      nC = sum(1 for x in C if x < 0)
      terms = [(nC, None)] + [(1 if x > 0 else -1, varmap[x if x > 0 else -x]) for x in C] + [(-(1<<i), x) for i, x in enumerate(X)]
      for t1 in terms: #squaring
        for t2 in terms:
          if t1[1] is None and t2[1] is None: const += t1[0]*t2[0]
          elif t1[1] is None:
            add_bqm(bqm, (t2[1], t2[1]), t1[0]*t2[0])
          elif t2[1] is None:
            add_bqm(bqm, (t1[1], t1[1]), t1[0]*t2[0])
          else:
            add_bqm(bqm, (t1[1], t2[1]), t1[0]*t2[0])
      if h > 3: s.append(newC)
      else: cnf3.append(newC)
  else:
    if not formmaps is None:
      clausegroups = find_covering_clause_groups(cnf, formmaps)
      ilpdict = {}
      for clausegroup in clausegroups:
        allvars = {abs(x) for c in clausegroup for x in c}
        cglen = len(allvars)
        vardict = {v: i for i, v in enumerate(sorted(allvars))}
        naryfunc = lambda *args: int(all(any(1-args[vardict[-x]] if x < 0 else args[vardict[x]] for x in c) for c in clausegroup))
        funckey = (nary_func_to_num(naryfunc, cglen), cglen)
        #print(len(clausegroups), cglen, funckey) #clausegroup)
        if not funckey in ilpdict:
          ilpdict[funckey] = ilp_ideal_qubo_encoding(naryfunc, cglen, [[]])[0]
          if ilpdict[funckey] is None:
            ilpdict[funckey] = ilp_ideal_qubo_encoding_allsubs(naryfunc, cglen, 1)
            assert not ilpdict[funckey] is None
            optencoding = ilp_ideal_qubo_encoding(naryfunc, cglen, [[get_nary_func(x, cglen) for x in ilpdict[funckey][1]]])[0]
            ilpdict[funckey] = (optencoding, ilpdict[funckey][1])
        encoding = ilpdict[funckey]
        if isinstance(encoding, tuple): encoding, subfuncs = encoding
        else: subfuncs = []
        bqm, const, submap, idx = ilp_to_bqm(bqm, const, submap, idx, [varmap[-x if x < 0 else x] for x in sorted(allvars)], encoding, subfuncs)
        for c in clausegroup:
          cnf.remove(c)        
    cnf3 = [x for x in cnf if len(x)<=3]
    s = [x for x in cnf if len(x)>3]
    for C in s:
      if not nf_limit is None:
        C = list(C)
        while len(C) > nf_limit: #z==OR(x0,...) (a XOR b)==(a OR b) and (not a or not b) so (1-z OR OR(x0...)) and z OR (not OR(x0...))
          eqvar = varidx+idx+1
          varmap[eqvar] = 'a' + str(idx); idx += 1
          submap[varmap[eqvar]] = ([(x < 0, varmap[-x if x < 0 else x]) for x in C[:nf_limit-1]], NARYCOUNTFUNC, set(range(1, nf_limit)))
          for x in C[:nf_limit-1]:
            bqm, const = max_two_sat_qubo([eqvar, -x], varmap, bqm, const)
          bqm, const, submap, idx = nf_to_bqm(bqm, const, submap, idx, [(True, varmap[eqvar])] + [(x < 0, varmap[-x if x < 0 else x]) for x in C[:nf_limit-1]])
          C = C[nf_limit-1:] + [eqvar]
      bqm, const, submap, idx = nf_to_bqm(bqm, const, submap, idx, [(x < 0, varmap[-x if x < 0 else x]) for x in C])
  if len(cnf3) != 0:
    bqm3, const3, varmap, submap3 = max_three_sat_to_qubo(cnf3, varmap, nusslein)
    for k in bqm3: add_bqm(bqm, k, bqm3[k])
    const += const3
    submap.update(submap3)
  return bqm, const, varmap, submap
def max_three_sat_to_qubo(cnf, varmap, nusslein=False):
  import itertools
  global all_ternary_qubo
  cnf = normalize_cnf(cnf)
  has_ternary = any(len(clause) == 3 for clause in cnf)
  if (
    has_ternary
    and not nusslein
    and 'all_ternary_qubo' not in globals()
  ):
    all_ternary_qubo = get_all_ternary_qubo_encoding()
  num_vars, num_clauses = len({abs(y) for x in cnf for y in x}), len(cnf)
  num_two_sat_clauses = sum(1 for clause in cnf if len(clause) == 2)
  clause_groups = find_two_sat_in_three(cnf)
  clause_groups3 = find_three_sat_common_two(cnf, clause_groups)
  encodings, best = (
    all_ternary_qubo
    if has_ternary and not nusslein
    else (None, None)
  )
  #print("Vars:", num_vars, "Clauses:", num_clauses, "2-Var Clauses:", num_two_sat_clauses,
  #      "3-Var Consumed by 2-Var", len(clause_groups), "3-Var with Common 2-Var Clause Groups:", len(clause_groups3))
  #print(sum(len(x) for _, x in clause_groups))
  bqm, const, idx, varidx = {}, 0, 0, max(max({abs(y) for x in cnf for y in x}), max(varmap))
  excluded = set()
  for clause_group in clause_groups:
    i, j, k = clause_group[0]
    i, j, k = abs(i), abs(j), abs(k)
    idx = sum([(1 if all(len(cl.intersection({i if a else -i, j if b else -j, k if c else -k})) != 0 for cl in clause_group) else 0)<<(4*a+2*b+c) for a, b, c in itertools.product((0,1), repeat=3)])
    C = encodings[idx][best[idx]]
    #assert (C[6:10] == 0).all()
    #c_0, c_1, c_2, c_3, c_4, c_5, _, _, _, _, c_10 = C
    c_0, c_1, c_2, c_3, c_4, c_5, c_10 = C
    add_bqm(bqm, (varmap[i], varmap[i]), c_0)
    add_bqm(bqm, (varmap[j], varmap[j]), c_1)
    add_bqm(bqm, (varmap[k], varmap[k]), c_2)
    add_bqm(bqm, (varmap[i], varmap[j]), c_3)
    add_bqm(bqm, (varmap[i], varmap[k]), c_4)
    add_bqm(bqm, (varmap[j], varmap[k]), c_5)
    const += c_10
    excluded.update(clause_group)
  submap = {}
  for key, clauses in clause_groups3:
    bqm, const, idx = max_three_sat_qubo(clauses, key, varidx, idx, varmap, bqm, const, submap, nusslein=nusslein)
  for clause in cnf:
    if len(clause) >= 2 or clause in excluded: continue
    if len(clause) == 1: bqm, const = max_one_sat_qubo(clause, varmap, bqm, const)
    else: bqm, const = max_two_sat_qubo(clause, varmap, bqm, const)
  return bqm, const, varmap, submap
def do_qbsolvq(bqm, const):
    from strategies.Ratchet import Ratchet
    from qubo_ising import get_Q_from_BQM
    import numpy as np
    if isinstance(bqm, str): Q = bqm
    else:
      Q, h_qubo, Qvarmap = get_Q_from_BQM(bqm)
      Q = Q + np.diag(h_qubo)
    solver = Ratchet(Q, QLEN=256, threads=80, py_target=None if const is None else float(-const), repeats=100000, verbosity_level=2)
    response = solver.run()
    solutions, energy, solcounts = response
    #print("samples=" + str(list(response.samples())))
    print("energies=", energy)
    energy = energy[0]
    smpl = solutions[0]
    smpl = {x: smpl[Qvarmap[x]] for x in Qvarmap}
    if const is None: return None, smpl
    print(energy + const, smpl)
    sat = energy + const == 0
    return sat, smpl
def do_qbsolv(bqm, const):
    from dwave_qbsolv import QBSolv
    response = QBSolv().sample_qubo(bqm, target=None if const is None else -const, algorithm=None, num_repeats=1000)
    #print("samples=" + str(list(response.samples())))
    print("energies=" + str(list(response.data_vectors['energy'])))
    energy = response.data_vectors['energy'][0]
    smpl = dict(response.samples()[0])    
    if const is None: return None, smpl
    print(energy + const, smpl)
    sat = energy + const == 0
    return sat, smpl
#check_random_three_sat(); assert False
#random_sat_plots(); assert False
def get_factoring_sat_qubo(p, q):
    import numpy as np
    cnf, solved_vars, num1, num2, cnfvarmap, revcnfvarmap = get_factoring_sat(p, q)
    bqm, const, variable_map, submap = max_three_sat_to_qubo(cnf, {x: revcnfvarmap[x] for x in revcnfvarmap if (not x in solved_vars) and (not -x in solved_vars)})
    from qubo_ising import get_Q_from_BQM
    Q, h_qubo, Qvarmap = get_Q_from_BQM(bqm)
    Q = Q + np.diag(h_qubo)
    #return Q, const, ([x[0] for x in num1], [x[0] for x in num2])
    sat, bqm_sol = do_qbsolv(bqm, const)
    resolution = [None] + [True if (i+1) in solved_vars or (not (-i-1) in solved_vars and (i+1) in revcnfvarmap and bqm_sol[revcnfvarmap[i+1]]) else False for i in range(len(variable_map))]
    if sat: print(recover_sat_factors([x[0] for x in num1], [x[0] for x in num2], cnfvarmap, resolution))
def get_factoring_sat(p, q):
    n = p * q
    num1, num2 = var_to_bits('p', p.bit_length()), var_to_bits('q', q.bit_length())
    #expr = diff_squares_to_cnf(num1, num2, integer_to_bits(n))
    expr = multiply_to_cnf(num1, num2, integer_to_bits(n)) #.simplify()
    cnf, cnfvarmap, _, _ = wff_to_cnf(expr)
    #sat, solution = do_pycryptosat(cnf)
    #if sat: print(recover_sat_factors([x[0] for x in num1], [x[0] for x in num2], cnfvarmap, solution))
    revcnfvarmap = {cnfvarmap[x]: x for x in cnfvarmap}
    solved_vars, elimvars, cnf = reduce_sat(cnf)

    return cnf, solved_vars, num1, num2, cnfvarmap, revcnfvarmap

    #num_vars = len({abs(y) for x in cnf for y in x})
    #cnf, remap, revremap = renumber_sat(cnf)

    #sat, solution = do_pycryptosat(cnf)
    #resolution = [None] + [True if (i+1) in solved_vars or (not (-i-1) in solved_vars and solution[abs(remap[i+1])]) else False for i in range(num_vars)]
    #if sat: print(recover_sat_factors([x[0] for x in num1], [x[0] for x in num2], cnfvarmap, resolution))
    #return cnf
#p, q = 229, 197
#p, q = 17, 19
#p, q = 7, 11
#p, q = 3, 2
#p, q = 22027, 31957; n = p * q
#get_factoring_sat_qubo(p, q)

def getBitSize(num): return num.bit_length()
def extended_euclid_gcd(a, b):
    """
    Returns a list `result` of size 3 where:
    Referring to the equation ax + by = gcd(a, b)
        result[0] is gcd(a, b)
        result[1] is x
        result[2] is y 
    """
    s = 0; old_s = 1
    t = 1; old_t = 0
    r = b; old_r = a
    while r != 0:
        quotient = old_r//r # In Python, // operator performs integer or floored division
        # This is a pythonic way to swap numbers
        # See the same part in C++ implementation below to know more
        old_r, r = r, old_r - quotient*r
        old_s, s = s, old_s - quotient*s
        old_t, t = t, old_t - quotient*t
    return [old_r, old_s, old_t]
def montgomeryBound(T, N, issub=False):
  return (T + N if T < 0 else T) if issub else (T - N if T >= N else T)
#https://en.wikipedia.org/wiki/Montgomery_modular_multiplication
def montgomeryREDC(T, B, R, N, Np):
  #REDC algorithm
  if B == 0:
    m = ((T % R) * Np) % R
    t = (T + m * N) // R
  else:
    m = ((T & (R-1)) * Np) & (R-1)
    t = (T + m * N) >> B
  return montgomeryBound(t, N) #t - N if t >= N else t
def montgomeryREDC_eff(T, B, R, N, Np):
  x = T
  for i in range(B):
    x = (x + (N if (1 & x) != 0 else 0)) >> 1
  return montgomeryBound(x, N)
def montgomeryREDC_mul_eff(T0, T1, B, R, N, Np): #1990 Dusse and Kaliski
  #Rp = mul_inv(R, N)
  x = 0
  #n0p = 1 #-mul_inv(N & 1, 2) % 2 #R, N are coprime and R is power of 2 so N always odd, e.g. fix this at 1
  for i in range(B):
    x += T1 if ((T0 >> i) & 1) == 1 else 0
    #y = n0p & x
    x = (x + (N if (1 & x) != 0 else 0)) >> 1
  #print((T0 * T1 * mul_inv(R, N)) % N, x)
  #print(x, (T0 * T1 * pow(R, -1, N)) % N)
  return montgomeryBound(x, N) #p1*p+(p0*p[1:]+p0*p0*N//2)
  #a%2=a, (a+b)%2 == a + b - ab, a+b+c % 2==in QUBO a+b+c-2(ab(1-c))-2(ac(1-b))-2(bc(1-a))-2abc=a+b+c-2*a*b-2*a*c-2*b*c+4*a*b*c
def toMontgomery(m):
  B = getBitSize(m)
  R = 1 << B
  Rp, Np = extended_euclid_gcd(R, m)[1:]
  Np = -Np % R
  R2 = (R*R) % m
  return B, R, Np, R2
def proof_montgomery(N):
    B, R, Np, R2 = toMontgomery(N)
    Rp = pow(R, -1, N)
    for q in range(1<<(N.bit_length()//2)):
      for p in range(1<<(N.bit_length()-1)):
        #pmod, qmod = montgomeryREDC_mul_eff(p, p, B, R, N, Np), montgomeryREDC_mul_eff(q, q, B, R, N, Np)
        pmod, qmod = montgomeryREDC(p * p, B, R, N, Np), montgomeryREDC(q * q, B, R, N, Np)
        #prec, qrec = montgomeryREDC(p, B, R, N, Np), montgomeryREDC(q, B, R, N, Np)
        if p != q and p != N-q and pmod == qmod:
          import math
          if not math.gcd(p-q, N) in (0, 1) and not math.gcd(p+q, N) in (0, 1): print(p, q, pmod, qmod, math.gcd(p-q, N), math.gcd(p+q, N))
          else: assert False, ("bad",p, q, pmod, qmod)
          #else: print(p, q)
          #return p, q, math.gcd(p-q, N), math.gcd(p+q, N)
#print(proof_montgomery(45113))

def cnf_to_dimacs_file(cnf, filename, comments):
  nvars = max(abs(x) for clause in cnf for x in clause)
  with open(filename, 'w') as f:
    f.writelines(['c ' + c + '\n' for c in comments] + [f'p cnf {nvars} {len(cnf)}\n'] + [' '.join([str(x) for x in clause]) + ' 0\n' for clause in cnf])
def bqm_to_qubo_file(bqm, variable_map, filename, comments):
  allkeys, nodes, links = set(), [], []
  for key in bqm:
    allkeys.add(key[0]); allkeys.add(key[1])
    if key[0]==key[1]: nodes.append((variable_map[key[0]], key))
    else:
      a, b = variable_map[key[0]], variable_map[key[1]]
      if a > b: a, b = b, a
      links.append((a, b, key))
  nodes = [f'{a} {a} {bqm[key]}\n' for a, key in sorted(nodes)]
  links = [f'{a} {b} {bqm[key]}\n' for a, b, key in sorted(links)]
  with open(filename, 'w') as f:
    f.writelines(['c ' + c + '\n' for c in comments] + [f'p qubo {0} {len(allkeys)} {len(nodes)} {len(links)}\n'] + nodes + links)
def qubo_submap_to_sol(solmap, submap):
  for s in submap:
    vs, t, n = submap[s]
    if t == NARYFUNC: solmap[s] = get_nary_func(n, len(vs))(*(solmap[v] for v in vs))
    elif t == NARYCOUNTFUNC: solmap[s] = sum(1-solmap[v[1]] if v[0] else solmap[v[1]] for v in vs) in n
  return solmap
def get_qubo_formula_library(): #coeffs, subfuncs
    return {TERNARYSELECTION: ([-2, -2, -1,  5,  3,  1, -2,  2, -4, -2,  4,  6,  2, -4, -2,  2], [nary_func_to_num(lambda a,b,c,d: a+b+c+1-d in {1}, 4)]),
            MAJORITY: ([ 0,  0,  0,  3,  1,  1, -2,  1, -2, -2,  0], []),
            XORCIMPLY: ([ -7,  -8,  -5,  -7,   4,   2,   4,   3,   4,   2,   6,   8,   4, 6, -10,  11], [nary_func_to_num(lambda a,b,c,d: ~b & (a+c+d==1), 4)]),
            #MODINV_GF2_4: ([32, -13, 31, 73, 0, -3, 0, -17, 21, -49, -32, 65, 10, -59, -38, -13, -19, 26, 4, -9, 2, 26, -58, -12, 38, 18, -59, -8, 0, -20, 14, -27, 0, -6, 0, 54, 0, 32, 0, -72, 59, 10, 59, 75, -28, 28], [nary_func_to_num(lambda a,b,c,d,e,f,g,h: (1-a)&(1-b)&(1-g)&(1-h)&((1-c)&(1-d)&(1-e)&(1-f)|c&d&e&(1-f)|(1-c)&d&(1-e)&f), 8)]),
            MODINV_GF2_4: ([-3, -9, 36, 35, -7, -3, 32, -3, 35, -26, -22, 38, 8, -38, -3, -12, -14, 21, 3, -27, 2, 17, -38, -17, 16, 0, -31, -7, 9, -6, 19, -19, 3, -5, 1, 5, 38, 38, -16, -34, 38, 9, 38, 38, -10, 10], [nary_func_to_num(lambda a, b, c, d, e, f, g, h: (1-a) & (1-b) & (1-g) & (1-h) & ((1-c) & (1-d) & (1-e) & (1-f) | c & d & e & (1-f) | (1-c) & d & (1-e) & f), 8,)]),
            MUL_GF2_2: ([4, 0, 0, 0, 3, 17, -4, 0, -3, -4, 6, 1, 4, 2, -7, 0, -2, -10, 2, -5, -4, 8, -7, 11, -7, -8, 0, -15, 13, 5, 9, 10, -18, 11, 11, -17, 0], [nary_func_to_num(lambda a,b,c,d,e,f: (1-a)&b&(1-c)&d&e&(1-f)|a&(1-b)&(1-c)&d&e&f|a&b&(1-c)&d&(1-e)&f, 6), nary_func_to_num(lambda a,b,c,d,e,f: a&(1-b)&c&(1-d)&(1-e)&f|a&(1-b)&(1-c)&d&e&f|a&(1-b)&(1-c)&(1-d)&(1-e)&(1-f)|a&b&(1-c)&d&(1-e)&f, 6)])}
qubo_formula_lib = get_qubo_formula_library()
