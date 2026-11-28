module
public import CryptoQUBO.QuboBlockComposition
public import CryptoQUBO.XorOutput
public import CryptoQUBO.XagLinearRows
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem xag_support_fin_range_parity (n : Nat) (x : Assignment n) :
    xagSupportParity (List.finRange n) x=parity n x := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.finRange_succ,xagSupportParity,xag_support_reindex,ih]
    rfl

def quboRowWires {n m k : Nat} (lookup : Fin m → Fin k → Fin n)
    (row : Fin m) : Fin (k+1) → Fin (n+m) :=
  Fin.cases (auxIndex n m row) (fun j => inputIndex n m (lookup row j))

theorem qubo_row_wires_join {n m k : Nat} (lookup : Fin m → Fin k → Fin n)
    (row : Fin m) (x : Assignment n) (y : Assignment m) :
    (fun i => joinAssignment x y (quboRowWires lookup row i))=
      Fin.cases (y row) (fun j => x (lookup row j)) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · simp only [quboRowWires,Fin.cases_zero,joinAssignment_aux]
  · simp only [quboRowWires,Fin.cases_succ,joinAssignment_input]

def quboRowApply {n m k : Nat} (lookup : Fin m → Fin k → Fin n)
    (x : Assignment n) : Assignment m :=
  fun row => parity k (fun j => x (lookup row j))

def quboRowQubo {n m k : Nat} (lookup : Fin m → Fin k → Fin n) :
    Quadratic ((n+m)+xorOutputAuxiliaryCount k*m) :=
  quboBlockQubo (quboRowWires lookup) (fun _ : Fin m => xorOutputQubo k)

theorem qubo_row_logical_at {n m k : Nat} (lookup : Fin m → Fin k → Fin n)
    (row : Fin m) (x : Assignment n) (y : Assignment m) :
    ((fun i => joinAssignment x y (quboRowWires lookup row i)) 0=
      parity k (fun j => joinAssignment x y (quboRowWires lookup row j.succ))) ↔
        y row=quboRowApply lookup x row := by
  simp only [quboRowWires,Fin.cases_zero,Fin.cases_succ,
    joinAssignment_aux,joinAssignment_input,quboRowApply]

theorem qubo_row_qubo_encodes {n m k : Nat} (lookup : Fin m → Fin k → Fin n) :
    Encodes
      (fun (xy : Assignment n × Assignment m) (s : Assignment (xorOutputAuxiliaryCount k*m)) =>
        (quboRowQubo lookup).eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => xy.2=quboRowApply lookup xy.1) := by
  have hb := qubo_block_qubo_encodes (quboRowWires lookup)
    (fun _ : Fin m => xorOutputQubo k)
    (fun _ x => x 0=parity k (fun j => x j.succ))
    (fun _ => xor_output_encodes_assignments k)
  refine ⟨fun xy s => hb.nonnegative (joinAssignment xy.1 xy.2) s,?_⟩
  intro xy
  have h := hb.zero_iff (joinAssignment xy.1 xy.2)
  constructor
  · intro hz
    funext row
    exact (qubo_row_logical_at lookup row xy.1 xy.2).mp (h.mp hz row)
  · intro he
    apply h.mpr
    intro row
    apply (qubo_row_logical_at lookup row xy.1 xy.2).mpr
    exact congrFun he row

theorem qubo_row_qubo_global_nonnegative {n m k : Nat}
    (lookup : Fin m → Fin k → Fin n)
    (z : Assignment ((n+m)+xorOutputAuxiliaryCount k*m)) :
    0≤(quboRowQubo lookup).eval z := by
  have hn : ∀ (row : Fin m) (zBlock : Assignment ((k+1)+xorOutputAuxiliaryCount k)),
      0≤(xorOutputQubo k).eval zBlock := by
    intro _ zBlock
    have he := (xor_output_encodes_assignments k).nonnegative
      (fun i => zBlock (inputIndex (k+1) (xorOutputAuxiliaryCount k) i))
      (fun i => zBlock (auxIndex (k+1) (xorOutputAuxiliaryCount k) i))
    rw [join_assignment_split] at he
    exact he
  exact qubo_block_qubo_global_nonnegative (quboRowWires lookup)
    (fun _ : Fin m => xorOutputQubo k) hn z

end CryptoQUBO
