module
public import CryptoQUBO.SignedGeneralClause
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Finset.Lattice.Basic
@[expose] public section
namespace CryptoQUBO

/-- The manuscript's `iscount`: membership of the Boolean population in X. -/
def olderIsCount {n : Nat} (X : Finset Nat) (x : Assignment n) : Bool :=
  decide (population n x ∈ X)

/-- A family of count sets defines the substitution bits, with no disjointness premise. -/
def olderCountAssignment {n m : Nat} (X : Fin m → Finset Nat)
    (x : Assignment n) : Assignment m := fun i => olderIsCount (X i) x

theorem older_iscount_iff {n : Nat} (X : Finset Nat) (x : Assignment n) :
    olderIsCount X x = true ↔ population n x ∈ X := by
  simp [olderIsCount]

theorem older_iscount_sum_iff {n : Nat} (X : Finset Nat) (x : Assignment n) :
    olderIsCount X x = true ↔ (List.ofFn fun i => natBit (x i)).sum ∈ X := by
  rw [older_iscount_iff,population_sum]

/-- z_0,...,z_n has n+1 inputs and count range 0,...,n+1. -/
theorem older_printed_count_range (n : Nat) (x : Assignment (n+1)) :
    population (n+1) x ∈ Finset.range (n+2) := by
  simp only [Finset.mem_range]
  have h := population_bound (n+1) x
  omega

/-- Restricting an arbitrary count set to the reachable range changes no output. -/
theorem older_iscount_restrict {n : Nat} (X : Finset Nat) (x : Assignment n) :
    olderIsCount (X ∩ Finset.range (n+1)) x = olderIsCount X x := by
  have h : population n x ∈ Finset.range (n+1) := by
    simp only [Finset.mem_range]
    have hb := population_bound n x
    omega
  simp [olderIsCount,h]

theorem older_count_assignment_iff {n m : Nat} (X : Fin m → Finset Nat)
    (x : Assignment n) (i : Fin m) :
    olderCountAssignment X x i = true ↔ population n x ∈ X i :=
  older_iscount_iff (X i) x

theorem older_count_assignment_bit {n m : Nat} (X : Fin m → Finset Nat)
    (x : Assignment n) (i : Fin m) :
    bit (olderCountAssignment X x i) = if population n x ∈ X i then 1 else 0 := by
  by_cases h : population n x ∈ X i <;>
    simp [olderCountAssignment,olderIsCount,h,bit]

theorem older_printed_signed_literal {n : Nat} (flags x : Assignment n) (i : Fin n) :
    bit (clauseLiteralAssignment flags x i) =
      if flags i then 1-bit (x i) else bit (x i) := by
  cases hf : flags i <;> cases hx : x i <;>
    simp [clauseLiteralAssignment,hf,hx,bit]

theorem older_signed_iscount_sum_iff {n : Nat} (X : Finset Nat)
    (flags x : Assignment n) :
    olderIsCount X (clauseLiteralAssignment flags x) = true ↔
      (List.ofFn fun i => if flags i then 1-natBit (x i) else natBit (x i)).sum ∈ X := by
  have he : (fun i : Fin n => natBit (clauseLiteralAssignment flags x i)) =
      (fun i => if flags i then 1-natBit (x i) else natBit (x i)) := by
    funext i
    cases hf : flags i <;> cases hx : x i <;>
      simp [clauseLiteralAssignment,hf,hx,natBit]
  simpa only [he] using older_iscount_sum_iff X (clauseLiteralAssignment flags x)

/-- Use the same complemented input for both the QUBO and its count-set witnesses. -/
theorem older_signed_count_witness_eval {n m : Nat} (X : Fin m → Finset Nat)
    (flags x : Assignment n) (q : Quadratic (n+m)) :
    (flipInputQubo n m flags q).eval
      (joinAssignment x (olderCountAssignment X (clauseLiteralAssignment flags x))) =
    q.eval (joinAssignment (clauseLiteralAssignment flags x)
      (olderCountAssignment X (clauseLiteralAssignment flags x))) :=
  flip_input_qubo_eval n m flags x q _

/-- Arbitrary Boolean relations and all auxiliary assignments, not just clauses. -/
theorem older_signed_arbitrary_relation {n m : Nat} (flags : Assignment n)
    (q : Quadratic (n+m)) (P : Assignment n → Prop)
    (h : Encodes (fun x s => q.eval (joinAssignment x s)) P) :
    Encodes (fun x s => (flipInputQubo n m flags q).eval (joinAssignment x s))
      (fun x => P (clauseLiteralAssignment flags x)) :=
  flip_input_encodes n m flags q P h

end CryptoQUBO
