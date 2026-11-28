module
public import CryptoQUBO.AesTowerMergedCoefficientBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO

-- Keep large compiler bodies folded during elaboration;the kernel is unchanged.
attribute [local irreducible] flipInputQubo termsCompile

theorem coefficient_sumFn_mul (n : Nat) (v : Int) (f : Fin n → Int) :
    sumFn n (fun i => v*f i)=v*sumFn n f := by
  induction n with
  | zero => simp [sumFn]
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons,Int.mul_add]
    have h := ih (fun i => f i.succ)
    unfold sumFn at h
    rw [h]

/-- Fold the canonical double incidence sum to the single actual coefficient row. -/
theorem complemented_incident_row {n : Nat} (f : Assignment n) (q : Quadratic n) (i : Fin n) :
    complementedIncidentSum f q i=complementCoefficientSign (f i)*
      sumFn n (fun j =>
        if i.val<j.val then q.pair i j*bit (f j)
        else if j.val<i.val then q.pair j i*bit (f j) else 0) := by
  let s := complementCoefficientSign (f i)
  have hrow (u : Fin n) :
      sumFn n (fun v => if u.val<v.val then
        (if i=u then s*q.pair u v*bit (f v) else 0)+
        (if i=v then s*q.pair u v*bit (f u) else 0) else 0)=
      (if u=i then sumFn n (fun v => if i.val<v.val then s*q.pair i v*bit (f v) else 0) else 0)+
      (if u.val<i.val then s*q.pair u i*bit (f u) else 0) := by
    have hp (v : Fin n) :
        (if u.val<v.val then
          (if i=u then s*q.pair u v*bit (f v) else 0)+
          (if i=v then s*q.pair u v*bit (f u) else 0) else 0)=
        (if u=i then (if i.val<v.val then s*q.pair i v*bit (f v) else 0) else 0)+
        (if v=i then (if u.val<i.val then s*q.pair u i*bit (f u) else 0) else 0) := by
      by_cases hu : u=i <;> by_cases hv : v=i <;> simp_all [eq_comm]
    rw [sumFn_congr _ _ _ hp,sumFn_add,sumFn_single]
    by_cases hu : u=i <;> simp [hu,sumFn_zero]
  unfold complementedIncidentSum
  change sumFn n (fun u => sumFn n (fun v => if u.val<v.val then
    (if i=u then s*q.pair u v*bit (f v) else 0)+
    (if i=v then s*q.pair u v*bit (f u) else 0) else 0))=_
  rw [sumFn_congr _ _ _ hrow,sumFn_add,sumFn_single,←sumFn_add,←coefficient_sumFn_mul]
  apply sumFn_congr
  intro j
  by_cases hu : i.val<j.val
  · have hv : ¬j.val<i.val := by omega
    simp [hu,hv,Int.mul_assoc,s]
  · by_cases hv : j.val<i.val <;> simp [hu,hv,Int.mul_assoc,s]

def properCrossCoefficient {n : Nat} (q : Quadratic n) (i j : Fin n) : Int :=
  if i.val<j.val then q.pair i j else if j.val<i.val then q.pair j i else 0

theorem flip_input_linear_row (n m : Nat) (f : Assignment n) (q : Quadratic (n+m))
    (i : Fin (n+m)) :
    (flipInputQubo n m f q).linear i=
      complementCoefficientSign (joinAssignment f (coefficientZeroAssignment m) i)*
        (q.linear i+sumFn (n+m) (fun j => properCrossCoefficient q i j*
          bit (joinAssignment f (coefficientZeroAssignment m) j))) := by
  rw [flip_input_linear_incidence,complemented_incident_row,Int.mul_add]
  congr 1
  congr 1
  apply sumFn_congr
  intro j
  simp only [properCrossCoefficient]
  split_ifs <;> simp

/-- A coefficient-row budget bounds every Boolean mask,without enumerating masks. -/
theorem coefficient_masked_sum_bound (n : Nat) (a : Fin n → Int) (f : Assignment n) :
    (sumFn n (fun i => a i*bit (f i))).natAbs≤(List.ofFn (fun i => (a i).natAbs)).sum := by
  induction n with
  | zero => simp [sumFn]
  | succ n ih =>
    have h := ih (fun i => a i.succ) (fun i => f i.succ)
    have hz : (a 0*bit (f 0)).natAbs≤(a 0).natAbs := by
      cases f 0 <;> simp [bit]
    have ht := Int.natAbs_add_le (a 0*bit (f 0))
      (sumFn n (fun i => a i.succ*bit (f i.succ)))
    simpa only [sumFn,List.ofFn_succ,List.sum_cons] using
      (Nat.le_trans ht (Nat.add_le_add hz h))

/-- Physical output bits8..15 are the only flags of a byte's Rcon operation. -/
def aesPhysicalOutputFlags (a : Nat) (c : Assignment 8) : Assignment (16+a) :=
  joinAssignment (joinAssignment (coefficientZeroAssignment 8) c) (coefficientZeroAssignment a)

theorem coefficient_sumFn_split (n m : Nat) (f : Fin (n+m) → Int) :
    sumFn (n+m) f=sumFn n (fun i => f (inputIndex n m i))+
      sumFn m (fun j => f (auxIndex n m j)) := by
  simp only [sumFn,List.ofFn_add,List.sum_append]
  rfl

/-- Flags vanish off the eight actual byte outputs,including all private wires. -/
theorem physical_output_incident_sum (a : Nat) (c : Assignment 8)
    (r : Fin (16+a) → Int) :
    sumFn (16+a) (fun j => r j*bit (aesPhysicalOutputFlags a c j))=
      sumFn 8 (fun j => r ⟨8+j.val,by omega⟩*bit (c j)) := by
  rw [coefficient_sumFn_split 16 a]
  simp only [aesPhysicalOutputFlags,joinAssignment_input,joinAssignment_aux]
  simp only [coefficientZeroAssignment,bit,Bool.false_eq_true,↓reduceIte,
    Int.mul_zero,sumFn_zero,Int.add_zero]
  rw [coefficient_sumFn_split 8 8]
  simp only [joinAssignment_input,joinAssignment_aux]
  simp only [coefficientZeroAssignment,Bool.false_eq_true,↓reduceIte,
    Int.mul_zero,sumFn_zero,Int.zero_add]
  rfl

theorem byte_output_flip_diagonal_budget (a : Nat) (c : Assignment 8)
    (q : Quadratic (16+a)) (i : Fin (16+a)) :
    ((flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear i).natAbs≤
      (q.linear i).natAbs+
        (List.ofFn (fun j : Fin 8 => (properCrossCoefficient q i ⟨8+j.val,by omega⟩).natAbs)).sum := by
  rw [flip_input_linear_row,Int.natAbs_mul,complement_coefficient_sign_natAbs,Nat.one_mul]
  change (q.linear i+sumFn (16+a) (fun j =>
    properCrossCoefficient q i j*bit (aesPhysicalOutputFlags a c j))).natAbs≤_
  rw [physical_output_incident_sum]
  exact Nat.le_trans (Int.natAbs_add_le _ _) (Nat.add_le_add_left
    (coefficient_masked_sum_bound 8 (fun j => properCrossCoefficient q i ⟨8+j.val,by omega⟩) c) _)

/-- Apply an exact sparse row certificate without unfolding the compiled polynomial. -/
theorem byte_output_flip_from_contributions (a : Nat) (c : Assignment 8)
    (q : Quadratic (16+a)) (i : Fin (16+a)) (l : Int) (p : Fin 8 → Int) (b : Nat)
    (hl : q.linear i=l)
    (hp : ∀ j : Fin 8, properCrossCoefficient q i ⟨8+j.val,by omega⟩=p j)
    (hb : l.natAbs+(List.ofFn (fun j => (p j).natAbs)).sum≤b) :
    ((flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear i).natAbs≤b := by
  have h := byte_output_flip_diagonal_budget a c q i
  conv at h => rhs; rw [hl]; simp only [hp]
  exact Nat.le_trans h hb

/-- A wire outside every output incidence retains its signed diagonal. -/
theorem byte_output_flip_diagonal_unchanged (a : Nat) (c : Assignment 8)
    (q : Quadratic (16+a)) (i : Fin (16+a))
    (hf : aesPhysicalOutputFlags a c i=false)
    (hz : ∀ j : Fin 8, properCrossCoefficient q i ⟨8+j.val,by omega⟩=0) :
    (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear i=q.linear i := by
  rw [flip_input_linear_row]
  change complementCoefficientSign (aesPhysicalOutputFlags a c i)*
    (q.linear i+sumFn (16+a) (fun j => properCrossCoefficient q i j*
      bit (aesPhysicalOutputFlags a c j)))=q.linear i
  rw [hf,physical_output_incident_sum a c (fun j => properCrossCoefficient q i j)]
  simp only [hz,Int.zero_mul,sumFn_zero,Int.add_zero,complementCoefficientSign,
    Bool.false_eq_true,↓reduceIte,Int.one_mul]

/-- The coefficient convention includes a witnessing diagonal for an exact bound. -/
theorem coefficient_twice_symmetric_bound_attained (n b : Nat) (p : Quadratic n)
    (hd : ∀ i, (p.linear i).natAbs≤b)
    (hp : ∀ i j : Fin n, i.val<j.val → (p.pair i j).natAbs≤2*b)
    (w : Fin n) (ha : p.linear w=(b : Int)) :
    (∀ i j : Fin n, (if i=j then 2*p.linear i else if i.val<j.val then p.pair i j
      else p.pair j i).natAbs≤2*b) ∧ 2*p.linear w=2*(b : Int) := by
  constructor
  · intro i j
    split_ifs with he ho
    · rw [Int.natAbs_mul]
      have h := hd i
      change 2*(p.linear i).natAbs≤2*b
      omega
    · exact hp i j ho
    · have hne : i.val≠j.val := fun h => he (Fin.ext h)
      exact hp j i (by omega)
  · rw [ha]

def towerForward4ProgramCross (i j : Fin 110) : Int :=
  if i.val<j.val then (towerForward4Blocks.map (fun b => towerBlockPairContribution b i j)).sum
  else if j.val<i.val then (towerForward4Blocks.map (fun b => towerBlockPairContribution b j i)).sum else 0

def towerForward4OutputBudget (i : Fin 110) : Nat :=
  ((towerForward4Blocks.map (fun b => towerBlockLinearContribution b i)).sum).natAbs+
    (List.ofFn (fun j : Fin 8 => (towerForward4ProgramCross i ⟨8+j.val,by omega⟩).natAbs)).sum

theorem tower_forward4_program_cross_exact (i j : Fin 110) :
    properCrossCoefficient (termsCompile (towerSourceProgramTerms towerForward4Blocks)) i j=
      towerForward4ProgramCross i j := by
  unfold properCrossCoefficient towerForward4ProgramCross
  split_ifs with hij hji
  · exact tower_program_pair_contributions _ _ _ hij
  · exact tower_program_pair_contributions _ _ _ hji
  · rfl

/-- This actual eight-output incidence budget holds at every shared program wire. -/
theorem tower_forward4_output_budget_bound :
    ∀ i : Fin 110, towerForward4OutputBudget i≤49 := by
  intro i
  fin_cases i <;> decide +kernel

theorem tower_forward4_all_output_flip_diagonal_bound (c : Assignment 8) (i : Fin 110) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear i).natAbs≤49 := by
  exact byte_output_flip_from_contributions 94 c
    (termsCompile (towerSourceProgramTerms towerForward4Blocks)) i
    ((towerForward4Blocks.map (fun b => towerBlockLinearContribution b i)).sum)
    (fun j => towerForward4ProgramCross i ⟨8+j.val,by omega⟩) 49
    (tower_program_linear_contributions towerForward4Blocks i)
    (fun j => tower_forward4_program_cross_exact i ⟨8+j.val,by omega⟩)
    (tower_forward4_output_budget_bound i)

/-- The attaining private wire has no incident edge to any flipped byte output. -/
theorem tower_forward4_attaining_wire_output_disjoint :
    ∀ j : Fin 8, towerForward4ProgramCross 82 ⟨8+j.val,by omega⟩=0 := by
  decide +kernel

theorem tower_forward4_all_output_flip_diagonal_attained (c : Assignment 8) :
    (flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear 82=49 := by
  have hz (j : Fin 8) : properCrossCoefficient
      (termsCompile (towerSourceProgramTerms towerForward4Blocks)) 82 ⟨8+j.val,by omega⟩=0 :=
    (tower_forward4_program_cross_exact 82 ⟨8+j.val,by omega⟩).trans
      (tower_forward4_attaining_wire_output_disjoint j)
  exact (byte_output_flip_diagonal_unchanged 94 c
    (termsCompile (towerSourceProgramTerms towerForward4Blocks)) 82 rfl hz).trans
      tower_forward4_compiled_program_diagonal_attained

/-- Every possible Rcon byte mask retains the same sharp symmetric maxQ49. -/
theorem tower_forward4_all_output_flip_twice_symmetric_maximum (c : Assignment 8) :
    (∀ i j : Fin 110,
      (if i=j then 2*(flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
          (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear i
       else if i.val<j.val then (flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
          (termsCompile (towerSourceProgramTerms towerForward4Blocks))).pair i j
       else (flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
          (termsCompile (towerSourceProgramTerms towerForward4Blocks))).pair j i).natAbs≤98) ∧
    2*(flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear 82=98 := by
  have hp (i j : Fin 110) (hij : i.val<j.val) :
      ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
        (termsCompile (towerSourceProgramTerms towerForward4Blocks))).pair i j).natAbs≤98 := by
    rw [flip_input_pair_magnitude _ _ _ _ _ _ hij,tower_program_pair_contributions _ _ _ hij]
    exact tower_forward4_program_pair_bound i j hij
  exact coefficient_twice_symmetric_bound_attained 110 49
    (flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks)))
    (tower_forward4_all_output_flip_diagonal_bound c) hp 82
    (tower_forward4_all_output_flip_diagonal_attained c)

end CryptoQUBO
