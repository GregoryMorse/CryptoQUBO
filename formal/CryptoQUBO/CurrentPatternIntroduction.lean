module
public import CryptoQUBO.CurrentRangeSummary
public import CryptoQUBO.CurrentParitySource
public import CryptoQUBO.RealParityPhase
public import CryptoQUBO.ParityMinimum
public import CryptoQUBO.CurrentNormalFormDefinitions
public import Mathlib.Algebra.Order.Floor.Ring
public import Mathlib.Algebra.Order.Archimedean.Real.Basic
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def currentPatternUnaryParityQubo (phase : Bool) : Quadratic 1 :=
  termsCompile [.constant (bit phase),.linear (1-2*bit phase) 0]

theorem current_pattern_unary_parity_energy (phase : Bool)
    (x : Assignment 1) (s : Assignment 0) :
    (currentPatternUnaryParityQubo phase).eval (joinAssignment x s)=
      if parity 1 x=phase then 0 else 1 := by
  rw [currentPatternUnaryParityQubo,termsCompile_correct]
  have hx : joinAssignment x s 0=x 0 := by simp [joinAssignment]
  simp only [termsEval,termEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,hx]
  cases phase <;> cases h : x 0 <;> simp [parity,bit,h]

theorem current_pattern_empty_phase_unit_cost (phase : Bool) :
    RealizesCost
      (fun (x : Assignment 0) (s : Assignment 0)=>
        (quadConstant 0 (bit phase)).eval (joinAssignment x s))
      (fun x=>if parity 0 x=phase then 0 else 1) := by
  refine ⟨?_,?_⟩
  · intro x s
    change (if parity 0 x=phase then 0 else 1)≤
      (quadConstant 0 (bit phase)).eval (joinAssignment x s)
    cases phase <;> simp [quadConstant_eval,parity,bit]
  · intro x
    refine ⟨Fin.elim0,?_⟩
    cases phase <;> simp [quadConstant_eval,parity,bit]

theorem current_pattern_unary_phase_unit_cost (phase : Bool) :
    RealizesCost
      (fun (x : Assignment 1) (s : Assignment 0)=>
        (currentPatternUnaryParityQubo phase).eval (joinAssignment x s))
      (fun x=>if parity 1 x=phase then 0 else 1) := by
  refine ⟨?_,?_⟩
  · intro x s
    rw [current_pattern_unary_parity_energy]
  · intro x
    exact ⟨Fin.elim0,current_pattern_unary_parity_energy phase x Fin.elim0⟩

theorem current_pattern_all_phase_unit_cost (n : Nat) (phase : Bool) :
    ∃ q : Quadratic (n+(n-1).log2),
      RealizesCost (fun (x : Assignment n) (s : Assignment (n-1).log2)=>
        q.eval (joinAssignment x s)) (fun x=>if parity n x=phase then 0 else 1) := by
  cases n with
  | zero => exact ⟨quadConstant 0 (bit phase),current_pattern_empty_phase_unit_cost phase⟩
  | succ n =>
    cases n with
    | zero => exact ⟨currentPatternUnaryParityQubo phase,current_pattern_unary_phase_unit_cost phase⟩
    | succ n => exact parity_minimum_unit_cost (n+2) phase (by omega)

theorem current_pattern_all_phase_encodes (n : Nat) (phase : Bool) :
    ∃ q : Quadratic (n+(n-1).log2),
      Encodes (fun (x : Assignment n) (s : Assignment (n-1).log2)=>
        q.eval (joinAssignment x s)) (fun x=>parity n x=phase) := by
  obtain ⟨q,hq⟩:=current_pattern_all_phase_unit_cost n phase
  refine ⟨q,?_⟩
  have hh:=unit_cost_encodes (fun x s=>q.eval (joinAssignment x s))
    (fun x=>decide (parity n x=phase)) (by simpa using hq)
  simpa using hh

theorem current_pattern_all_phase_real_minimum (n : Nat) (phase : Bool) :
    (∃ q : Quadratic (n+(n-1).log2),
      RealizesCost (fun (x : Assignment n) (s : Assignment (n-1).log2)=>
        q.eval (joinAssignment x s)) (fun x=>if parity n x=phase then 0 else 1)) ∧
    (∀ (m : Nat) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes (fun (x : Assignment n) (s : Assignment m)=>
        c+realBoolMatrixEnergy Q (joinAssignment x s)) (fun x=>parity n x=phase) →
      (n-1).log2≤m) := by
  refine ⟨current_pattern_all_phase_unit_cost n phase,?_⟩
  intro m c Q h
  exact real_XOR_phase_arbitrary_real_auxiliary_log_lower_bound c Q phase
    h.nonnegative h.zero_iff

theorem current_pattern_unrestricted_optimality_certificate (n k : Nat)
    (r : Assignment n → Prop)
    (upper : ∃ q : Quadratic (n+k),
      Encodes (fun (x : Assignment n) (s : Assignment k)=>q.eval (joinAssignment x s)) r)
    (exclude : ∀ m : Nat,m<k → ¬∃ (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes (fun (x : Assignment n) (s : Assignment m)=>
        c+realBoolMatrixEnergy Q (joinAssignment x s)) r) :
    (∃ q : Quadratic (n+k),
      Encodes (fun (x : Assignment n) (s : Assignment k)=>q.eval (joinAssignment x s)) r) ∧
    (∀ (m : Nat) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes (fun (x : Assignment n) (s : Assignment m)=>
        c+realBoolMatrixEnergy Q (joinAssignment x s)) r → k≤m) := by
  refine ⟨upper,?_⟩
  intro m c Q h
  by_contra hn
  exact exclude m (by omega) ⟨c,Q,h⟩

theorem current_pattern_zero_box_not_odd_encoding (q : Quadratic 1)
    (hc : q.constant=0) (hl : ∀ i,q.linear i=0) (hp : ∀ i j,q.pair i j=0) :
    ¬ Encodes (fun (x : Assignment 1) (s : Assignment 0)=>
      q.eval (joinAssignment x s)) (fun x=>parity 1 x=true) := by
  intro he
  have hz : q.eval (joinAssignment (fun (_ : Fin 1)=>false) (Fin.elim0 : Assignment 0))=0 := by
    simp [Quadratic.eval,hc,hl,hp]
  have hh:=(he.zero_iff (fun _=>false)).mp ⟨Fin.elim0,hz⟩
  simp [parity] at hh

theorem current_pattern_bounded_failure_not_auxiliary_minimum :
    (¬ Encodes (fun (x : Assignment 1) (s : Assignment 0)=>
      (quadZero 1).eval (joinAssignment x s)) (fun x=>parity 1 x=true)) ∧
    (∃ q : Quadratic (1+0),
      Encodes (fun (x : Assignment 1) (s : Assignment 0)=>
        q.eval (joinAssignment x s)) (fun x=>parity 1 x=true)) := by
  exact ⟨current_pattern_zero_box_not_odd_encoding (quadZero 1) rfl
    (fun _=>rfl) (fun _ _=>rfl),current_pattern_all_phase_encodes 1 true⟩

theorem current_pattern_printed_XOR_width (n : Nat) :
    registerWidth ((n-1)/2)=(n-1).log2 := by
  by_cases hn : 2≤n
  · exact odd_register_minimum_width n hn
  · have hh : n=0 ∨ n=1 := by omega
    rcases hh with hh|hh <;> subst n <;> decide

theorem current_pattern_printed_XOR_real_minimum (n : Nat) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (registerWidth ((n-1)/2)))=>
        (parityBitsQubo n ((n-1)/2) 1).eval (joinAssignment x s))
      (fun x=>if parity n x then 0 else 1) ∧
    (∀ (m : Nat) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes (fun (x : Assignment n) (s : Assignment m)=>
        c+realBoolMatrixEnergy Q (joinAssignment x s)) (fun x=>parity n x=true) →
      registerWidth ((n-1)/2)≤m) := by
  refine ⟨odd_bits_qubo_realizes_unit_cost n,?_⟩
  intro m c Q h
  rw [current_pattern_printed_XOR_width]
  exact (current_pattern_all_phase_real_minimum n true).2 m c Q h

theorem current_pattern_real_interval_integer_cut (n : Nat) (lower upper : ℝ)
    (x : Assignment n) :
    (lower≤(population n x : ℝ) ∧ (population n x : ℝ)≤upper) ↔
    (⌈lower⌉≤(population n x : Int) ∧ (population n x : Int)≤⌊upper⌋) := by
  rw [Int.ceil_le,Int.le_floor]
  simp only [Int.cast_natCast]

theorem current_pattern_all_real_interval_optimal (n : Nat) (lower upper : ℝ) :
    (∃ q : Quadratic (n+currentSummaryIntervalMinimum n ⌈lower⌉ ⌊upper⌋),
      Encodes (fun (x : Assignment n)
        (s : Assignment (currentSummaryIntervalMinimum n ⌈lower⌉ ⌊upper⌋))=>
        q.eval (joinAssignment x s))
        (fun x=>lower≤(population n x : ℝ) ∧ (population n x : ℝ)≤upper)) ∧
    (∀ (m : Nat) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes (fun (x : Assignment n) (s : Assignment m)=>
        c+realBoolMatrixEnergy Q (joinAssignment x s))
        (fun x=>lower≤(population n x : ℝ) ∧ (population n x : ℝ)≤upper) →
      currentSummaryIntervalMinimum n ⌈lower⌉ ⌊upper⌋≤m) := by
  obtain ⟨⟨q,hq⟩,hl⟩:=current_summary_all_signed_interval_optimal n ⌈lower⌉ ⌊upper⌋
  constructor
  · refine ⟨q,⟨hq.nonnegative,?_⟩⟩
    intro x
    exact (hq.zero_iff x).trans (current_pattern_real_interval_integer_cut n lower upper x).symm
  · intro m c Q h
    apply hl m c Q
    refine ⟨h.nonnegative,?_⟩
    intro x
    exact (h.zero_iff x).trans (current_pattern_real_interval_integer_cut n lower upper x)

end CryptoQUBO
