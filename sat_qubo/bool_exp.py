#helper functions for Conjunctive Normal Form (CNF)
#True, False represent hardcoded bit values, and integers or their negatives represent SAT variables and their negations

class BoolExp:
  VAR, FALSE, TRUE, AND, OR, XOR, NOT = 1, 2, 3, 4, 5, 6, 7 #NAND, NOR, XNOR
  def __init__(self, op, nodes):
    while (op == BoolExp.AND or op == BoolExp.OR or op == BoolExp.XOR) and len(nodes) == 1:
      op, nodes = nodes[0].op, nodes[0].nodes
    if op == BoolExp.VAR or op == BoolExp.NOT: assert len(nodes) == 1
    elif op == BoolExp.FALSE or op == BoolExp.TRUE: assert len(nodes) == 0
    elif op == BoolExp.AND and len(nodes) == 0: op = BoolExp.TRUE #similar to all([])
    elif op == BoolExp.OR and len(nodes) == 0: op = BoolExp.FALSE #similar to any([])
    elif op == BoolExp.XOR and len(nodes) == 0: op = BoolExp.FALSE #empty sum mod 2
    self.op, self.nodes = op, tuple(nodes)
  def isTrue(self):
    return self.simplify().op == BoolExp.TRUE
  def isFalse(self):
    return self.simplify().op == BoolExp.FALSE
  def doubleOrLiteralNegation(self):
    #Double Negation: NOT NOT ... -> ...
    if self.op == BoolExp.NOT and self.nodes[0].op == BoolExp.NOT:
      return self.nodes[0].nodes[0]
    elif self.op == BoolExp.NOT and self.nodes[0].op == BoolExp.TRUE:
      return BoolExp(BoolExp.FALSE, [])
    elif self.op == BoolExp.NOT and self.nodes[0].op == BoolExp.FALSE:
      return BoolExp(BoolExp.TRUE, [])
    return self
  def annulment(self):
    #Annulment: A+1=1 A.0=0
    if self.op == BoolExp.OR and any(x.op == BoolExp.TRUE for x in self.nodes):
      return BoolExp(BoolExp.TRUE, [])
    elif self.op == BoolExp.AND and any(x.op == BoolExp.FALSE for x in self.nodes):
      return BoolExp(BoolExp.FALSE, [])      
    elif self.op == BoolExp.XOR: #Annulment: A XOR A=0
      s = set()
      for x in self.nodes:
        if x in s: s.remove(x)
        else: s.add(x)
      if len(s) != len(self.nodes): return BoolExp(self.op, list(s))
    return self
  def associativity(self):
    import itertools
    #Associativity: BOP (BOP ...) (...) -> BOP ... (...) where BOP=AND/OR/XOR
    if self.op == BoolExp.AND or self.op == BoolExp.OR or self.op == BoolExp.XOR:
      t1, t2 = itertools.tee(self.nodes)
      pred = lambda x: x.op == self.op
      p1, p2 = itertools.filterfalse(pred, t1), list(filter(pred, t2))
      if len(p2) != 0: return BoolExp(self.op, [*p1, *(y for x in p2 for y in x.nodes)])
    return self
  def idempotency(self):
    #Idempotency: A+A=A, A.A=A
    if self.op == BoolExp.OR or self.op == BoolExp.AND:
      s = set(self.nodes)
      if len(s) != len(self.nodes): return BoolExp(self.op, list(s))
    return self
  def identity(self):
    #Identity: A+0=A, A.1=A, A XOR 0=A
    if self.op == BoolExp.OR or self.op == BoolExp.XOR:
      nodes = list(filter(lambda x: x.op != BoolExp.FALSE, self.nodes))
      if len(nodes) != len(self.nodes): return BoolExp(self.op, nodes)
    elif self.op == BoolExp.AND:
      nodes = list(filter(lambda x: x.op != BoolExp.TRUE, self.nodes))
      if len(nodes) != len(self.nodes): return BoolExp(self.op, nodes)
    return self
  def complement(self):
    #Complement: A+!A=1, A.!A=0
    if self.op == BoolExp.AND or self.op == BoolExp.OR:
      s = set(self.nodes)
      if any(BoolExp(BoolExp.NOT, [x]).simplifyNot() in s for x in self.nodes):
        return BoolExp(BoolExp.TRUE if self.op == BoolExp.OR else BoolExp.FALSE, [])
    elif self.op == BoolExp.XOR: #A XOR !A XOR ...=1 XOR ...
      s = set(self.nodes)
      dups = 0
      for x in self.nodes:
        nx = BoolExp(BoolExp.NOT, [x]).simplifyNot()
        if nx in s: s.remove(nx); s.remove(x); dups += 1
      if len(s) != len(self.nodes):
        return BoolExp(self.op, list(s) if (dups & 1) == 0 else [BoolExp(BoolExp.TRUE, []), *s])
    return self
  def absorptive(self):
    #Absorptive: A+(A.B)=A A(A+B)=A
    if self.op == BoolExp.AND or self.op == BoolExp.OR:
      s = set(self.nodes)
      for x in self.nodes:
        if x.op == (BoolExp.OR if self.op == BoolExp.AND else BoolExp.AND):
          if len(s.intersection(set(x.nodes))) != 0:
            s.remove(x)
      if len(s) != len(self.nodes): return BoolExp(self.op, list(s))
    return self
  def deMorgan(self):
    #DeMorgan's law (NAND, NOR): !(A.B)=!A+!B, !(A+B)=!A.!B
    if self.op == BoolExp.NOT and self.nodes[0].op == BoolExp.AND:
      return BoolExp(BoolExp.OR, [BoolExp(BoolExp.NOT, [x]).simplifyNot() for x in self.nodes[0].nodes])
    elif self.op == BoolExp.NOT and self.nodes[0].op == BoolExp.OR:
      return BoolExp(BoolExp.AND, [BoolExp(BoolExp.NOT, [x]).simplifyNot() for x in self.nodes[0].nodes])
    elif self.op == BoolExp.NOT and self.nodes[0].op == BoolExp.XOR: #!(A XOR B XOR ...) = !A XOR B XOR ...
      return BoolExp(BoolExp.XOR, [BoolExp(BoolExp.NOT, [self.nodes[0].nodes[0]]).simplifyNot(), *self.nodes[0].nodes[1:]])
    return self
  def nonExpansiveDistributive(self):
    #Non-expansive distributive: A(!A+B)=AB, A+(!A.B)=A+B
    if self.op == BoolExp.AND:
      s = set(self.nodes)
      for x in self.nodes:
        search = BoolExp(BoolExp.NOT, [x]).simplifyNot()
        for y in self.nodes:
          if y.op == BoolExp.OR and search in y.nodes:
            s.remove(y)
            return BoolExp(self.op, [BoolExp(y.op, [z for z in y.nodes if z != search]), *s])
    elif self.op == BoolExp.OR:
      s = set(self.nodes)
      for x in self.nodes:
        search = BoolExp(BoolExp.NOT, [x]).simplifyNot()
        for y in self.nodes:
          if y.op == BoolExp.AND and search in y.nodes:
            s.remove(y)
            return BoolExp(self.op, [BoolExp(y.op, [z for z in y.nodes if z != search]), *s])
    return self
  def isFinalNode(self):
    return self.op in (BoolExp.TRUE, BoolExp.FALSE, BoolExp.VAR)
  def isSingleDepth(self):
    return all(x.isFinalNode or x.op == BoolExp.NOT and len(x.nodes) == 1 and x.nodes[0].isFinalNode() for x in self.nodes)
  def isDNF(self):
    return self.op == BoolExp.TRUE or self.op == BoolExp.FALSE or self.op == BoolExp.OR and all(x.op == BoolExp.AND and x.isSingleDepth() for x in self.nodes)
  def isCNF(self):
    return self.op == BoolExp.TRUE or self.op == BoolExp.FALSE or self.op == BoolExp.AND and all(x.op == BoolExp.OR and x.isSingleDepth() for x in self.nodes)
  def isANF(self):
    return self.op == BoolExp.TRUE or self.op == BoolExp.FALSE or self.op == BoolExp.XOR and all(x.op == BoolExp.AND and x.isSingleDepth() for x in self.nodes)
  def distributive(self):
    if self.op == BoolExp.AND: #A(B+C)=AB+AC
      pass
    elif self.op == BoolExp.OR: #A+BC=(A+B)(B+C)
      pass
    elif self.op == BoolExp.XOR:
      pass
  def expand(self, form):
    #eliminate non-allowed operator
    if self.op == BoolExp.XOR and form in (BoolExp.CNF, BoolExp.DNF): #XOR: A XOR B=A!B+!AB=(A+B)(!A+!B)
      remain = BoolExp(exp.op, exp.nodes[1:])
      if form == BoolExp.DNF:
        exp = BoolExp(BoolExp.OR, [BoolExp(BoolExp.AND, [exp.nodes[0], BoolExp(BoolExp.NOT, [remain])]), BoolExp(BoolExp.AND, [BoolExp(BoolExp.NOT, [exp.nodes[0]]), remain])])
      else: 
        exp = BoolExp(BoolExp.AND, [BoolExp(BoolExp.OR, [exp.nodes[0], remain]), BoolExp(BoolExp.OR, [BoolExp(BoolExp.NOT, [exp.nodes[0]]), BoolExp(BoolExp.NOT, [remain])])]).toCNF()
    elif self.op == BoolExp.OR and form == BoolExp.ANF: #A OR B -> A XOR B XOR AB      
      exp = BoolExp(exp.op, [BoolExp(BoolExp.XOR, [exp.nodes[0], exp.nodes[1], BoolExp(BoolExp.AND, exp.nodes[:2])]), *exp.nodes[2:]])
    elif self.op == BoolExp.NOT and form == BoolExp.ANF:
      exp = BoolExp(BoolExp.XOR, [BoolExp(BoolExp.TRUE, []), exp.nodes[0]])
    else: exp = self
    exp = BoolExp(exp.op, [x.expand(self, form) for x in exp.nodes])
    if form != BoolExp.ANF: exp = exp.simplifyNot()
    exp = exp.distributive()
    exp = exp.associativity()
    return exp
  def toDNF(self): #disjunctive normal form
    if self.isDNF(): return self
    exp = BoolExp(self.op, [x.toDNF() if isinstance(x, BoolExp) else x for x in self.nodes])
    exp = exp.simplifyNot()
    exp = exp.annulment()
    exp = exp.associativity()
    exp = exp.idempotency()
    exp = exp.identity()
    exp = exp.complement()
    exp = exp.absorptive()
    #exp = exp.nonExpansiveDistributive()
    #XOR: A XOR B=A!B+!AB=(A+B)(!A+!B)
    if exp.op == BoolExp.XOR:
      remain = BoolExp(exp.op, exp.nodes[1:]).toDNF()
      exp = BoolExp(BoolExp.OR, [BoolExp(BoolExp.AND, [exp.nodes[0], BoolExp(BoolExp.NOT, [remain])]), BoolExp(BoolExp.AND, [BoolExp(BoolExp.NOT, [exp.nodes[0]]), remain])]).toDNF()
    #Distributive: A(B+C)=AB+AC
    if exp.op == BoolExp.AND:
      s = set(exp.nodes)
      for x in exp.nodes:
        if x.op == BoolExp.OR:
          s.remove(x)
          exp = BoolExp(x.op, [BoolExp(exp.op, [y, *s]) for y in x.nodes]).toDNF()
          break
    return exp
  def toCNF(self): #conjunctive normal form
    if self.isCNF(): return self
    exp = BoolExp(self.op, [x.toCNF() if isinstance(x, BoolExp) else x for x in self.nodes])
    exp = exp.simplifyNot()
    exp = exp.annulment()
    exp = exp.associativity()
    exp = exp.idempotency()
    exp = exp.identity()
    exp = exp.complement()
    exp = exp.absorptive()
    #exp = exp.nonExpansiveDistributive()
    #XOR: A XOR B=A!B+!AB=(A+B)(!A+!B)
    if exp.op == BoolExp.XOR:
      remain = BoolExp(exp.op, exp.nodes[1:]).toCNF()
      exp = BoolExp(BoolExp.AND, [BoolExp(BoolExp.OR, [exp.nodes[0], remain]), BoolExp(BoolExp.OR, [BoolExp(BoolExp.NOT, [exp.nodes[0]]), BoolExp(BoolExp.NOT, [remain])])]).toCNF()
    #Distributive: A+(BC)=(A+B)(A+C)
    if exp.op == BoolExp.OR:
      s = set(exp.nodes)
      for x in exp.nodes:
        if x.op == BoolExp.AND:
          s.remove(x)
          exp = BoolExp(x.op, [BoolExp(exp.op, [y, *s]) for y in x.nodes]).toCNF()
          break
    return exp
  def toANF(self): #algebraic normal form
    if self.isANF(): return self
    exp = BoolExp(self.op, [x.toANF() if isinstance(x, BoolExp) else x for x in self.nodes])
    #NOT A -> 1 XOR A
    if exp.op == BoolExp.NOT:
      exp = BoolExp(BoolExp.XOR, [BoolExp(BoolExp.TRUE, []), exp.nodes[0]])
    #A OR B -> A XOR B XOR AB
    if exp.op == BoolExp.OR:
      exp = BoolExp(exp.op, [BoolExp(BoolExp.XOR, [exp.nodes[0], exp.nodes[1], BoolExp(BoolExp.AND, exp.nodes[:2])]), *exp.nodes[2:]]).toANF()
    #Distributive: A(B XOR C)=AB XOR AC
    if exp.op == BoolExp.AND:
      s = set(exp.nodes)
      for x in exp.nodes:
        if x.op == BoolExp.XOR:
          s.remove(x)
          exp = BoolExp(x.op, [BoolExp(exp.op, [y, *s]) for y in x.nodes]).toANF()
          break
    exp = exp.annulment()
    exp = exp.idempotency()
    exp = exp.identity()
    exp = exp.complement()
    exp = exp.associativity()          
    return exp
  def simplifyNot(self):
    exp = self
    exp = exp.doubleOrLiteralNegation()
    exp = exp.deMorgan()
    return exp
  def simplify(self):
    if self.op == BoolExp.TRUE or self.op == BoolExp.FALSE: return self
    exp = BoolExp(self.op, [x.simplify() if isinstance(x, BoolExp) else x for x in self.nodes])
    exp = exp.simplifyNot()
    exp = exp.annulment()
    exp = exp.associativity()
    exp = exp.idempotency()
    exp = exp.identity()
    exp = exp.complement()
    exp = exp.absorptive()
    exp = exp.nonExpansiveDistributive()
    #XOR: A!B+!AB=(A+B)(!A+!B)=A XOR B
    #XNOR: AB+!A!B=(A+!B)(!A+B)=A XNOR B=NOT (A XOR B)
    #Material conditional: x->y=!x+y
    #Distributive (only one can be applied so only for normal forms otherwise infinite expansion): A(B+C)=AB+AC A+(B.C)=(A+B).(A+C) A(B XOR C)=AB XOR AC
    #Tseytin transformation
    return exp
  def factor(a, b):
    pass #return common, left, right
  def __hash__(self):
    return hash((self.op, frozenset(self.nodes)))
  ANF, CNF, DNF = 1, 2, 3 #disjunctive (OR of AND with NOT), conjunctive (AND of OR with NOT) and algebraic (XOR of AND without NOT) normal forms
  def checkEq(self, other): #, form=ANF):
    if self.isCNF():
      a, b = self, other.toCNF()
    elif self.isDNF():
      a, b = self, other.toDNF()
    else:
      a, b = self.toANF(), other.toANF()
    return a.op == b.op and set(a.nodes) == set(b.nodes)
  def __eq__(self, other):
    if isinstance(other, BoolExp):
      return self.checkEq(other)
    return NotImplemented
  def __rep__(self): return str(self)
  def opPriority(op):
    if op == BoolExp.NOT: return 1
    elif op == BoolExp.AND: return 2
    elif op == BoolExp.XOR: return 3
    elif op == BoolExp.OR: return 4
    else: return 0 #TRUE, FALSE, VAR
  def paren(self, innerop, innertext):
    return innertext if BoolExp.opPriority(self.op) >= BoolExp.opPriority(innerop) else "(" + innertext + ")"
  def __str__(self): #precedence: NOT > AND > XOR > OR
    if self.op == BoolExp.VAR: return str(self.nodes[0])
    if self.op == BoolExp.TRUE: return "1"
    elif self.op == BoolExp.FALSE: return "0"
    elif self.op == BoolExp.NOT: return "¬" + self.paren(self.nodes[0].op, str(self.nodes[0])) #"!"
    elif self.op == BoolExp.AND: return "⋅".join(self.paren(self.nodes[0].op, str(x)) for x in self.nodes) #"."
    elif self.op == BoolExp.OR: return "+".join(self.paren(self.nodes[0].op, str(x)) for x in self.nodes)
    elif self.op == BoolExp.XOR: return "⊕ ".join(self.paren(self.nodes[0].op, str(x)) for x in self.nodes) #Unicode Character Circled Plus “⊕” (U+2295)

BOOLEXP, SYMPY, PYEDA, WFF = 1, 2, 3, 4
BOOL_SYS = WFF

if BOOL_SYS == SYMPY:
  from sympy import *
  from sympy.logic.boolalg import to_cnf, to_dnf, to_anf, simplify_logic, gateinputcount, BooleanFalse, BooleanTrue
  def not_(a): return ~a
  def xor(a, b): return a ^ b
  def and_(a, b): return a & b
  def or_(a, b): return a | b
  def get_false(): return false
  def get_true(): return true
  def make_sym(sym): return Symbol(sym)
  def do_simplify(sym): return simplify_logic(sym)
  def do_cnf(sym): return to_cnf(sym, False, True)
  def gate_count(sym): return gateinputcount(sym)
  def sympy_to_sat(expr):
    assert isinstance(expr, And)
    symmap = {}
    cnf = []
    for clause in expr.args:
      inner = clause.args if isinstance(clause, Or) else [clause]
      cnfclause = []
      for literal in inner:
        if isinstance(literal, Not):
          assert isinstance(literal.args[0], Symbol)
          if not literal.args[0] in symmap: symmap[literal.args[0]] = len(symmap)+1
          cnfclause.append(-symmap[literal.args[0]])
        else:
          assert isinstance(literal, Symbol)
          if not literal in symmap: symmap[literal] = len(symmap)+1
          cnfclause.append(symmap[literal])
      cnf.append(cnfclause)
    cnf = {frozenset(c) for c in cnf}
    mp = getsatmap(cnf)
    tautology(cnf, mp)
    removesubsets(cnf, mp)
    pure_literal(cnf, mp)
    print(unit_prop(cnf, mp))
    cnf = sat_to_tsat_clauses([list(x) for x in cnf], parsimonius=False)
    return cnf, symmap
elif BOOL_SYS == PYEDA:
  from pyeda.inter import *
  def not_(a): return Not(a, simplify=False)
  def xor(a, b): return Xor(a, b, simplify=False)
  def and_(a, b): return And(a, b, simplify=False)
  def or_(a, b): return Or(a, b, simplify=False)
  def get_false(): return expr(False)
  def get_true(): return expr(True)
  def make_sym(sym): return exprvar(sym)
  def do_simplify(sym): return sym.simplify()
  def do_cnf(sym): return sym.to_cnf()
  def gate_count(sym): return sym.depth
elif BOOL_SYS == WFF:
  NOT, ALWAYSFALSE, ALWAYSTRUE, ALWAYSLEFT, ALWAYSNOTLEFT, ALWAYSRIGHT, ALWAYSNOTRIGHT = 0, 1, 2, 3, 4, 5, 6 #trivial boolean operators
  AND, NAND, OR, NOR, NIMPLY, IMPLY, CNIMPLY, CIMPLY, XNOR, XOR = 7, 8, 9, 10, 11, 12, 13, 14, 15, 16 #non-trivial boolean operators
  LOGICMARKER, QUBOLOGICMARKER, MULTIAND, MULTIOR, MULTIXOR, MULTIXNOR, AFFINEOUTPUTBASIS = 17, 18, 19, 20, 21, 22, 23 #multi-input only on AND (NIMPLY/CNIMPLY), OR (IMPLY/CIMPLY) and XOR (XNOR) due to associativity and symmetry
  NARYFUNC, NARYCOUNTFUNC, SUMFUNC, TERNARYSELECTION, MAJORITY, XORCIMPLY, MODINV_GF2_4, MUL_GF2_2, TRUTHTABLE = 0, 1, 2, 3, 4, 5, 6, 7, 8
  def dont_care(x): return 0 if x is None else x
  def nary_func_to_num(f, n):
    import itertools    
    return sum(dont_care(f(*x))<<i for i, x in enumerate(itertools.product((0,1), repeat=n)))  
  def sumfunc(j, coeffs, C, *args):
    return True if ((C+sum(x*y for x, y in zip(coeffs, args))) & (1<<j)) != 0 else False
  def ternaryselection(a, b, c): return True if (b if a else c) else False
  def majority(a, b, c): return (a+b+c) >= 2
  def xorcimply(a, b, c): return True if a ^ (b | (1-c)) else False
  def qubologicmarker(coeffs, subfuncs, vs, outfuncs, altoutfuncs):
    if False in vs or True in vs: return [f(*vs) for f in altoutfuncs]
    return [[QUBOLOGICMARKER, idx, (tuple(coeffs), tuple(subfuncs), tuple(outfuncs)), vs] for idx in range(len(outfuncs))]
  def affine_output_basis(vs, source_masks, source_constants, equation_basis):
    """Return jointly constrained affine outputs without expanding a cyclic DAG.

    ``source_masks[j]`` and ``source_constants[j]`` define direct output bit
    ``j`` as an affine function of ``vs``.  ``equation_basis`` is an
    invertible set of ``(source_row_mask, preferred_pivot)`` combinations.
    The WFF-to-QUBO boundary expands the marker into the selected equivalent
    parity equations before the global XOR-basis optimizer runs.
    """
    source_masks = tuple(int(mask) for mask in source_masks)
    source_constants = tuple(int(bit) for bit in source_constants)
    equation_basis = tuple(
      (int(mask), None if pivot is None else int(pivot))
      for mask, pivot in equation_basis
    )
    if len(source_masks) != len(source_constants):
      raise ValueError("affine output masks and constants must have equal length")
    if len(equation_basis) != len(source_masks):
      raise ValueError("an affine output basis must contain one row per output")
    if all(value is True or value is False for value in vs):
      return [
        bool(source_constants[index] ^ sum(
          int(vs[position])
          for position in range(len(vs))
          if source_masks[index] & (1 << position)
        ) % 2)
        for index in range(len(source_masks))
      ]
    # Flatten affine WFF inputs before the tokenizer gives intermediate XORs
    # physical output symbols.  This is the support-set representation used by
    # the offline optimizer and preserves cross-equation cancellation.
    def freeze(value):
      # A QUBO marker output is atomic to the surrounding affine map.  Its
      # relation carries large coefficient and auxiliary truth-table payloads;
      # recursively copying those payloads into a key once per output made
      # full AES compiler-core construction consume many gigabytes.  Repeated
      # uses retain the same WFF object within this local flattening pass.
      if (
          isinstance(value, list)
          and len(value) == 4
          and value[0] == QUBOLOGICMARKER
      ):
        return (QUBOLOGICMARKER, id(value))
      if isinstance(value, (list, tuple)):
        return tuple(freeze(item) for item in value)
      return value
    atoms = {}
    input_supports = []
    input_constants = []
    for value in vs:
      support = {}
      constant = 0
      pending = [value]
      while pending:
        term = pending.pop()
        if term is False:
          continue
        if term is True:
          constant ^= 1
          continue
        if len(term) == 2 and term[0] == NOT:
          constant ^= 1
          pending.append(term[1])
          continue
        if len(term) == 3 and term[1] in (XOR, XNOR):
          if term[1] == XNOR:
            constant ^= 1
          pending.extend((term[0], term[2]))
          continue
        if len(term) == 4 and term[0] in (MULTIXOR, MULTIXNOR):
          if term[0] == MULTIXNOR:
            constant ^= 1
          pending.extend(term[3])
          continue
        key = freeze(term)
        if key in support:
          del support[key]
        else:
          support[key] = term
          atoms.setdefault(key, term)
      input_supports.append(set(support))
      input_constants.append(constant)
    atom_keys = tuple(atoms)
    atom_positions = {key: position for position, key in enumerate(atom_keys)}
    flattened_masks = []
    flattened_constants = []
    for source_mask, source_constant in zip(
        source_masks,
        source_constants,
    ):
      support = set()
      constant = source_constant
      for input_index in range(len(vs)):
        if not source_mask & (1 << input_index):
          continue
        support.symmetric_difference_update(input_supports[input_index])
        constant ^= input_constants[input_index]
      flattened_masks.append(sum(
        1 << atom_positions[key] for key in support
      ))
      flattened_constants.append(constant)
    vs = [atoms[key] for key in atom_keys]
    source_masks = tuple(flattened_masks)
    source_constants = tuple(flattened_constants)
    specification = (source_masks, source_constants, equation_basis)
    return [
      [AFFINEOUTPUTBASIS, index, specification, vs]
      for index in range(len(source_masks))
    ]
  def logicmarker(naryfuncs, vs):
    #print([nary_func_to_num(x, 0) for x in [lambda: 0, lambda: 1]],
    #  [nary_func_to_num(x, 1) for x in [lambda a: 0, lambda a: 1-a, lambda a: a, lambda a: 1]],
    #  [nary_func_to_num(x, 2) for x in [lambda a, b: 0, lambda a, b: 1-(a|b), lambda a, b: (1-a)&b, lambda a, b: 1-a, lambda a, b: a&(1-b), lambda a, b: 1-b, lambda a, b: a^b, lambda a, b: 1-(a&b),
    #     lambda a, b: a&b, lambda a, b: 1-(a^b), lambda a, b: b, lambda a, b: (1-a)|b, lambda a, b: a, lambda a, b: a|(1-b), lambda a, b: a|b, lambda a, b: 1]])
    fix, idx, idxs = 0, 0, []
    for i in range(len(vs)):
      if vs[i] is True or vs[i] is False: idxs.append(vs[i]); fix += 1; continue
      for j in range(i+1, len(vs)):
        pass #if not vs[j] is True and not vs[j] is False and len(vs[i]) == 2 and vs[i] == not_(vs[j]): idxs.append((None, j)); break #placeholder
      else:
        for j in range(0, i):
          if vs[i] == vs[j]: idxs.append((False, idxs[j])); fix += 1; break
          elif not vs[j] is True and not vs[j] is False and len(vs[j]) != 2 and not_(vs[i]) == vs[j]: idxs.append((True, idxs[j])); fix += 1; break
        else: idxs.append(idx); idx += 1
    for i in range(len(vs)):
      if isinstance(idxs[i], tuple) and idxs[i][0] is None:
        assert False
        idxs[i] = idxs[idxs[i][1]]
    if fix != 0:
      naryfuncs = [nary_func_to_num(lambda *args: get_nary_func(func, len(vs))
        (*(int(z) if z is True or z is False else
          (((1-args[z[1]]) if z[0] is True else args[z[1]]) if isinstance(z, tuple) else
            args[z]) for z in idxs)), len(vs)-fix) for func in naryfuncs]
      #if any(isinstance(x, tuple) for x in idxs): print(fix, len(vs), idxs, vs, naryfuncs)
      vs = [vs[i] for i, j in enumerate(idxs) if not j is False and not j is True and not isinstance(j, tuple)]
    if len(vs) == 0: return [[False, True][naryfuncs[idx]] for idx in range(len(naryfuncs))]
    elif len(vs) == 1:
      allfuncs = [False, not_(vs[0]), vs[0], True]
      return [allfuncs[naryfuncs[idx]] for idx in range(len(naryfuncs))]
    elif len(vs) == 2:
      allfuncs = [False, nor(vs[0], vs[1]), cnimplies(vs[0], vs[1]), not_(vs[0]), nimplies(vs[0], vs[1]), not_(vs[1]), xor(vs[0], vs[1]), nand(vs[0], vs[1]),
                                and_(vs[0], vs[1]), xnor(vs[0], vs[1]), vs[1], implies(vs[0], vs[1]), vs[0], cimplies(vs[0], vs[1]), or_(vs[0], vs[1]), True]
      realbins = [idx for idx in range(len(naryfuncs)) if not naryfuncs[idx] in (0,3,5,10,12,15)] #non-Boolean are 0,3,5,10,12,15
      if len(realbins) >= 2 and False: #this can actually raise the number of literals...
        binaryfuncs = [naryfuncs[idx] for idx in realbins]
        for i, idx in enumerate(realbins):
          allfuncs[naryfuncs[idx]] = [LOGICMARKER, i, binaryfuncs, vs]
      return [allfuncs[naryfuncs[idx]] for idx in range(len(naryfuncs))]
    return [[LOGICMARKER, idx, naryfuncs, vs] for idx in range(len(naryfuncs))]
  
  def multi_input_reduce(exp):
    if exp is False or exp is True or len(exp) != 3: return exp
    if exp[1] in (AND, NOR, NIMPLY, CNIMPLY): gate = MULTIAND
    elif exp[1] in (OR, NAND, IMPLY, CIMPLY): gate = MULTIOR
    elif exp[1] in (XOR, XNOR): gate = MULTIXOR
    else: assert False
    S = [exp]
    inputs = {} if gate == MULTIXOR else []
    while len(S) != 0:
      exp = S.pop()
      isbin = not exp is True and not exp is False and len(exp) == 3
      if isbin and exp[1] in (AND, NOR, NIMPLY, CNIMPLY) and gate == MULTIAND:
        S.append(not_(exp[2]) if exp[1] in (NOR, NIMPLY) else exp[2])
        S.append(not_(exp[0]) if exp[1] in (NOR, CNIMPLY) else exp[0])
      elif isbin and exp[1] in (OR, NAND, IMPLY, CIMPLY) and gate == MULTIOR:
        S.append(not_(exp[2]) if exp[1] in (NAND, CIMPLY) else exp[2])
        S.append(not_(exp[0]) if exp[1] in (NAND, IMPLY) else exp[0])
      elif isbin and exp[1] in (XOR, XNOR) and gate == MULTIXOR:
        S.append(exp[2])
        S.append(exp[0])
        if exp[1] == XNOR: S.append(True)
      else:
        if gate == MULTIAND and not_(exp) in inputs: return False
        if gate == MULTIOR and not_(exp) in inputs: return True 
        if gate == MULTIXOR and not exp is True and not exp is False and len(exp) == 2:
          if id(True) in inputs: del inputs[id(True)]
          else: inputs[id(True)] = True
          exp = not_(exp)
        if gate == MULTIXOR:
          if id(exp) in inputs: del inputs[id(exp)]
          else: inputs[id(exp)] = exp
        elif exp in inputs: inputs.remove(exp)
        else: inputs.append(exp)
    if gate == MULTIXOR: inputs = list(inputs.values())
    if len(inputs) == 0: assert gate == MULTIXOR; return False
    if True in inputs: inputs.remove(True); gate = MULTIXNOR
    if len(inputs) == 1: return not_(inputs[0]) if gate == MULTIXNOR else inputs[0]
    if len(inputs) == 2:
      if gate == MULTIAND: return and_(inputs[0], inputs[1])
      if gate == MULTIOR: return or_(inputs[0], inputs[1])
      #if gate == MULTIXOR: return xor(inputs[0], inputs[1])
      #if gate == MULTIXNOR: return xnor(inputs[0], inputs[1])
    return [gate, 0, (), inputs]
  def not_(a):
    if a is False: return True
    elif a is True: return False
    elif len(a) == 2 and a[0] == NOT: return a[1] #double not is the only thing not allowed in a WFF
    elif len(a) == 3:
      if a[1] == XOR: return [a[0], XNOR, a[2]]
      elif a[1] == XNOR: return [a[0], XOR, a[2]]
      elif a[1] == AND: return [a[0], NAND, a[2]]
      elif a[1] == NAND: return [a[0], AND, a[2]]
      elif a[1] == OR: return [a[0], NOR, a[2]]
      elif a[1] == NOR: return [a[0], OR, a[2]]
      elif a[1] == IMPLY: return [a[0], NIMPLY, a[2]]
      elif a[1] == NIMPLY: return [a[0], IMPLY, a[2]]
      elif a[1] == CIMPLY: return [a[0], CNIMPLY, a[2]]
      elif a[1] == CNIMPLY: return [a[0], CIMPLY, a[2]]
      else: assert False
    return [NOT, a]
  def compress_binary_op(x): #x must be a binary op, single level logic minimization
    def get_bin_op(a, b, op):
      return [False, nor(a, b), cnimplies(a, b), not_(a), nimplies(a, b), not_(b), xor(a, b), nand(a, b),
                                and_(a, b), xnor(a, b), b, implies(a, b), a, cimplies(a, b), or_(a, b), True][op]
    allbinops = {AND: lambda a, b: a&b,
      NAND: lambda a, b: 1-(a&b),
      OR: lambda a, b: a|b,
      NOR: lambda a, b: 1-(a|b),
      NIMPLY: lambda a, b: a&(1-b),
      IMPLY: lambda a, b: (1-a)|b,
      CNIMPLY: lambda a, b: (1-a)&b,
      CIMPLY: lambda a, b: a|(1-b),
      XNOR: lambda a, b: 1-(a^b),
      XOR: lambda a, b: a^b}
    if len(x[0]) == 3 and x[0][0] == x[2]:
      newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), a), 2)
      return get_bin_op(x[0][0], x[0][2], newop)
    elif len(x[0]) == 3 and (x[0][0] == not_(x[2]) or not_(x[0][0]) == x[2]):
      newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), 1-a), 2)
      return get_bin_op(x[0][0], x[0][2], newop)
    elif len(x[0]) == 3 and x[0][2] == x[2]:
      newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), b), 2)
      return get_bin_op(x[0][0], x[0][2], newop)
    elif len(x[0]) == 3 and (x[0][2] == not_(x[2]) or not_(x[0][2]) == x[2]):
      newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), 1-b), 2)
      return get_bin_op(x[0][0], x[0][2], newop)
    elif len(x[2]) == 3 and x[2][0] == x[0]:
      newop = nary_func_to_num(lambda a, b: allbinops[x[1]](a, allbinops[x[2][1]](a,b)), 2)
      return get_bin_op(x[2][0], x[2][2], newop)
    elif len(x[2]) == 3 and (x[2][0] == not_(x[0]) or not_(x[2][0]) == x[0]):
      newop = nary_func_to_num(lambda a, b: allbinops[x[1]](1-a, allbinops[x[2][1]](a,b)), 2)
      return get_bin_op(x[2][0], x[2][2], newop)
    elif len(x[2]) == 3 and x[2][2] == x[0]:
      newop = nary_func_to_num(lambda a, b: allbinops[x[1]](b, allbinops[x[2][1]](a,b)), 2)
      return get_bin_op(x[2][0], x[2][2], newop)
    elif len(x[2]) == 3 and (x[2][2] == not_(x[0]) or not_(x[2][2]) == x[0]):
      newop = nary_func_to_num(lambda a, b: allbinops[x[1]](1-b, allbinops[x[2][1]](a,b)), 2)
      return get_bin_op(x[2][0], x[2][2], newop)
    elif len(x[0]) == 3 and len(x[2]) == 3:
      if x[0][0] == x[2][0] and x[0][2] == x[2][2]:
        newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), allbinops[x[2][1]](a,b)), 2)
        return get_bin_op(x[0][0], x[0][2], newop)
      elif x[0][0] == x[2][2] and x[0][2] == x[2][0]:
        newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), allbinops[x[2][1]](b,a)), 2)
        return get_bin_op(x[0][0], x[0][2], newop)
      elif x[0][0] == not_(x[2][0]) and x[0][2] == x[2][2]:
        newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), allbinops[x[2][1]](1-a,b)), 2)
        return get_bin_op(x[0][0], x[0][2], newop)
      elif x[0][0] == x[2][0] and x[0][2] == not_(x[2][2]):
        newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), allbinops[x[2][1]](a,1-b)), 2)
        return get_bin_op(x[0][0], x[0][2], newop)
      elif x[0][0] == not_(x[2][0]) and x[0][2] == not_(x[2][2]):
        newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), allbinops[x[2][1]](1-a,1-b)), 2)
        return get_bin_op(x[0][0], x[0][2], newop)
      elif x[0][0] == not_(x[2][2]) and x[0][2] == x[2][0]:
        newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), allbinops[x[2][1]](b,1-a)), 2)
        return get_bin_op(x[0][0], x[0][2], newop)
      elif x[0][0] == x[2][2] and x[0][2] == not_(x[2][0]):
        newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), allbinops[x[2][1]](1-b,a)), 2)
        return get_bin_op(x[0][0], x[0][2], newop)
      elif x[0][0] == not_(x[2][2]) and x[0][2] == not_(x[2][0]):
        newop = nary_func_to_num(lambda a, b: allbinops[x[1]](allbinops[x[0][1]](a,b), allbinops[x[2][1]](1-b,1-a)), 2)
        return get_bin_op(x[0][0], x[0][2], newop)
    return x
  def xor(a, b):
    if a is False: return b
    elif a is True: return not_(b)
    elif b is False: return a
    elif b is True: return not_(a)
    elif a == b: return False
    elif a == not_(b) or not_(a) == b: return True
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), XOR, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), XNOR, b])
    elif len(b) == 2: return compress_binary_op([a, XNOR, not_(b)])
    return compress_binary_op([a, XOR, b])
  def and_(a, b):
    if a is False: return False
    elif a is True: return b
    elif b is False: return False
    elif b is True: return a
    elif a == b: return a
    elif a == not_(b) or not_(a) == b: return False
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), NOR, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), CNIMPLY, b])
    elif len(b) == 2: return compress_binary_op([a, NIMPLY, not_(b)])
    return compress_binary_op([a, AND, b])
  def or_(a, b):
    if a is False: return b
    elif a is True: return True
    elif b is False: return a
    elif b is True: return True
    elif a == b: return a
    elif a == not_(b) or not_(a) == b: return True
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), NAND, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), IMPLY, b])
    elif len(b) == 2: return compress_binary_op([a, CIMPLY, not_(b)])
    return compress_binary_op([a, OR, b])
  def xnor(a, b):
    if a is False: return not_(b)
    elif a is True: return b
    elif b is False: return not_(a)
    elif b is True: return a
    elif a == b: return True
    elif a == not_(b) or not_(a) == b: return False
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), XNOR, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), XOR, b])
    elif len(b) == 2: return compress_binary_op([a, XOR, not_(b)])
    return compress_binary_op([a, XNOR, b])
  def nand(a, b):
    if a is False: return True
    elif a is True: return not_(b)
    elif b is False: return True
    elif b is True: return not_(a)
    elif a == b: return not_(a)
    elif a == not_(b) or not_(a) == b: return True
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), OR, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), CIMPLY, b])
    elif len(b) == 2: return compress_binary_op([a, IMPLY, not_(b)])
    return compress_binary_op([a, NAND, b])
  def nor(a, b):
    if a is False: return not_(b)
    elif a is True: return False
    elif b is False: return not_(a)
    elif b is True: return False
    elif a == b: return not_(a)
    elif a == not_(b) or not_(a) == b: return False
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), AND, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), NIMPLY, b])
    elif len(b) == 2: return compress_binary_op([a, CNIMPLY, not_(b)])
    return compress_binary_op([a, NOR, b])
  def implies(a, b): #~a or b
    if a is False: return True
    elif a is True: return b
    elif b is False: return not_(a)
    elif b is True: return True
    elif a == b: return True
    elif a == not_(b) or not_(a) == b: return b
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), CIMPLY, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), OR, b])
    elif len(b) == 2: return compress_binary_op([a, NAND, not_(b)])
    return compress_binary_op([a, IMPLY, b])
  def cimplies(a, b): #a or ~b
    if a is False: return not_(b)
    elif a is True: return True
    elif b is False: return True
    elif b is True: return a
    elif a == b: return True
    elif a == not_(b) or not_(a) == b: return a
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), IMPLY, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), NAND, b])
    elif len(b) == 2: return compress_binary_op([a, OR, not_(b)])
    return compress_binary_op([a, CIMPLY, b])
  def nimplies(a, b): #a and ~b
    if a is False: return False
    elif a is True: return not_(b)
    elif b is False: return a
    elif b is True: return False
    elif a == b: return False
    elif a == not_(b) or not_(a) == b: return a
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), CNIMPLY, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), NOR, b])
    elif len(b) == 2: return compress_binary_op([a, AND, not_(b)])
    return compress_binary_op([a, NIMPLY, b])
  def cnimplies(a, b): #~a and b
    if a is False: return b
    elif a is True: return False
    elif b is False: return False
    elif b is True: return not_(a)
    elif a == b: return False
    elif a == not_(b) or not_(a) == b: return b
    elif len(a) == 2 and len(b) == 2: return compress_binary_op([not_(a), NIMPLY, not_(b)])
    elif len(a) == 2: return compress_binary_op([not_(a), AND, b])
    elif len(b) == 2: return compress_binary_op([a, NOR, not_(b)])
    return compress_binary_op([a, CNIMPLY, b])
  def get_false(): return False #[[False], ALWAYSFALSE, [False]]
  def get_true(): return True #[[True], ALWAYSTRUE, [True]]
  def make_sym(sym): return [sym]
else:
  def not_(a):
    return BoolExp(BoolExp.NOT, [a]) #not a if a in (True, False) else -a
  def xor(a, b): return BoolExp(BoolExp.XOR, [a, b]) #a ^ b
  def and_(a, b): return BoolExp(BoolExp.AND, [a, b]) #a and b
  def or_(a, b): return BoolExp(BoolExp.OR, [a, b]) #a or b
  def get_false(): return BoolExp(BoolExp.FALSE, [])
  def get_true(): return BoolExp(BoolExp.TRUE, [])
  def make_sym(sym): return BoolExp(BoolExp.VAR, [sym])
  def do_simplify(sym): return sym.simplify()
  def do_cnf(sym): return sym.to_cnf()
  def gate_count(sym): return sym.gatecount()
