module
public import CryptoQUBO.OrOutput
public import CryptoQUBO.ParityMinimum
@[expose] public section
namespace CryptoQUBO

abbrev xorOutputAuxiliaryCount (k : Nat) := registerWidth (k/2)

theorem xor_output_boolean_equivalence (k : Nat) (r : Bool) (x : Assignment k) :
    Bool.xor (!r) (parity k x) = true ↔ r = parity k x := by
  cases r <;> cases parity k x <;> decide

def xorOutputQubo (k : Nat) : Quadratic ((k+1)+xorOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (xorOutputAuxiliaryCount k) (orOutputFlags k)
    (parityBitsQubo (k+1) (k/2) 1)

theorem xor_output_flipped_parity (k : Nat) (r : Bool) (x : Assignment k) :
    parity (k+1)
      (clauseLiteralAssignment (orOutputFlags k) (Fin.cases r x)) =
      Bool.xor (!r) (parity k x) := by
  have he : clauseLiteralAssignment (orOutputFlags k) (Fin.cases r x) =
      Fin.cases (!r) x := by
    funext i
    refine Fin.cases ?_ (fun j => ?_) i
    · cases r <;> rfl
    · simp [clauseLiteralAssignment,orOutputFlags]
  rw [he]
  rfl

theorem xor_output_realizes_unit_cost (k : Nat) :
    RealizesCost
      (fun (rx : Bool × Assignment k) (s : Assignment (xorOutputAuxiliaryCount k)) =>
        (xorOutputQubo k).eval (joinAssignment (Fin.cases rx.1 rx.2) s))
      (fun rx => if rx.1 = parity k rx.2 then 0 else 1) := by
  have he : RealizesCost
      (fun (z : Assignment (k+1)) (s : Assignment (xorOutputAuxiliaryCount k)) =>
        (parityBitsQubo (k+1) (k/2) 1).eval (joinAssignment z s))
      (fun z => if parity (k+1) z then 0 else 1) := by
    simpa using odd_bits_qubo_realizes_unit_cost (k+1)
  refine ⟨?_,?_⟩
  · intro rx s
    rw [xorOutputQubo,flip_input_qubo_eval]
    have hh := he.lower_bound
      (clauseLiteralAssignment (orOutputFlags k) (Fin.cases rx.1 rx.2)) s
    rw [xor_output_flipped_parity] at hh
    cases hr : rx.1 <;> cases hp : parity k rx.2 <;> simpa [hr,hp] using hh
  · intro rx
    obtain ⟨s,hs⟩ := he.attained
      (clauseLiteralAssignment (orOutputFlags k) (Fin.cases rx.1 rx.2))
    refine ⟨s,?_⟩
    rw [xorOutputQubo,flip_input_qubo_eval,hs,xor_output_flipped_parity]
    cases rx.1 <;> cases parity k rx.2 <;> rfl

theorem xor_output_encodes_equivalence (k : Nat) :
    Encodes
      (fun (rx : Bool × Assignment k) (s : Assignment (xorOutputAuxiliaryCount k)) =>
        (xorOutputQubo k).eval (joinAssignment (Fin.cases rx.1 rx.2) s))
      (fun rx => rx.1 = parity k rx.2) := by
  have he := unit_cost_encodes _
    (fun rx : Bool × Assignment k => decide (rx.1 = parity k rx.2))
    (by simpa using xor_output_realizes_unit_cost k)
  simpa using he

theorem xor_output_encodes_assignments (k : Nat) :
    Encodes
      (fun (z : Assignment (k+1)) (s : Assignment (xorOutputAuxiliaryCount k)) =>
        (xorOutputQubo k).eval (joinAssignment z s))
      (fun z => z 0 = parity k (fun i => z i.succ)) := by
  have he := xor_output_encodes_equivalence k
  refine ⟨?_,?_⟩
  · intro z s
    have hn := he.nonnegative (z 0,fun i => z i.succ) s
    change 0 ≤ (xorOutputQubo k).eval
      (joinAssignment (Fin.cases (z 0) (fun i => z i.succ)) s) at hn
    rw [head_tail_assignment] at hn
    exact hn
  · intro z
    have hz := he.zero_iff (z 0,fun i => z i.succ)
    change (∃ s, (xorOutputQubo k).eval
      (joinAssignment (Fin.cases (z 0) (fun i => z i.succ)) s) = 0) ↔
      z 0 = parity k (fun i => z i.succ) at hz
    rw [head_tail_assignment] at hz
    exact hz

theorem xor_output_auxiliary_count (k : Nat) (hk : 1 ≤ k) :
    xorOutputAuxiliaryCount k = k.log2 := by
  have he := odd_register_minimum_width (k+1) (by omega)
  simpa [xorOutputAuxiliaryCount] using he

theorem xor_output_auxiliary_minimum (k m : Nat) (hk : 1 ≤ k)
    (q : Quadratic ((k+1)+m))
    (he : Encodes
      (fun (z : Assignment (k+1)) (s : Assignment m) =>
        q.eval (joinAssignment z s))
      (fun z => z 0 = parity k (fun i => z i.succ))) :
    k.log2 ≤ m := by
  have hr : (fun z : Assignment (k+1) => z 0 = parity k (fun i => z i.succ)) =
      (fun z => parity (k+1) z = false) := by
    funext z
    apply propext
    change (z 0 = parity k (fun i => z i.succ)) ↔
      Bool.xor (z 0) (parity k (fun i => z i.succ)) = false
    cases z 0 <;> cases parity k (fun i => z i.succ) <;> simp
  rw [hr] at he
  simpa using parity_auxiliary_log_lower_bound (k+1) m false (by omega) q he

end CryptoQUBO
