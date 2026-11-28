module
public import CryptoQUBO.CurrentCnfShortDispatch
public import CryptoQUBO.TernaryClassification
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfGroupTruth (rows : List (List (Bool × Fin 3))) (a b c : Bool) : Bool :=
  rows.all (fun C => C.any (fun p => Bool.xor (ternaryAssignment a b c p.2) p.1))

def cnfGroupMask (rows : List (List (Bool × Fin 3))) : TernaryMask :=
  ternaryMaskFromFunction (cnfGroupTruth rows)

def cnfGroupSourceMaskValue (rows : List (List (Bool × Fin 3))) : Nat :=
  ([((false,false,false),1),((false,false,true),2),((false,true,false),4),
    ((false,true,true),8),((true,false,false),16),((true,false,true),32),
    ((true,true,false),64),((true,true,true),128)] : List ((Bool × Bool × Bool) × Nat)).foldl
    (fun idx row => idx + if cnfGroupTruth rows row.1.1 row.1.2.1 row.1.2.2 then row.2 else 0) 0

theorem current_cnf_group_mask_truth (rows : List (List (Bool × Fin 3))) (a b c : Bool) :
    ternaryTruth (cnfGroupMask rows) a b c=cnfGroupTruth rows a b c := by
  have h := ternary_mask_bits_inverse
    (cnfGroupTruth rows false false false) (cnfGroupTruth rows false false true)
    (cnfGroupTruth rows false true false) (cnfGroupTruth rows false true true)
    (cnfGroupTruth rows true false false) (cnfGroupTruth rows true false true)
    (cnfGroupTruth rows true true false) (cnfGroupTruth rows true true true) a b c
  cases a <;> cases b <;> cases c <;> exact h

theorem current_cnf_group_source_mask (rows : List (List (Bool × Fin 3))) :
    cnfGroupSourceMaskValue rows=(cnfGroupMask rows).val := by
  simp only [cnfGroupSourceMaskValue,List.foldl_cons,List.foldl_nil,cnfGroupMask,
    ternaryMaskFromFunction,ternaryMaskFromBits,ternaryPackBits]
  omega

theorem current_cnf_group_source_mask_bound (rows : List (List (Bool × Fin 3))) :
    cnfGroupSourceMaskValue rows<256 := by
  rw [current_cnf_group_source_mask]
  exact (cnfGroupMask rows).isLt

theorem current_cnf_group_truth_clauses (rows : List (List (Bool × Fin 3))) (a b c : Bool) :
    cnfGroupTruth rows a b c=true ↔
      ∀ C∈rows,∃ p∈C,Bool.xor (ternaryAssignment a b c p.2) p.1=true := by
  simp only [cnfGroupTruth,List.all_eq_true,List.any_eq_true]

theorem current_cnf_group_named_truth (rows : List (List (Bool × Fin 3)))
    (names : Fin 3 → String) (x : String → Bool) :
    cnfGroupTruth rows (x (names 0)) (x (names 1)) (x (names 2))=true ↔
      ∀ C∈rows,CnfSourceClause (C.map (fun p => (p.1,names p.2))) x := by
  rw [current_cnf_group_truth_clauses]
  have he : ∀ i : Fin 3,ternaryAssignment (x (names 0)) (x (names 1)) (x (names 2)) i=x (names i) := by
    intro i; fin_cases i <;> rfl
  simp only [he,current_cnf_source_clause_exists,List.mem_map]
  constructor
  · intro h C hC
    obtain ⟨p,hp,hv⟩ := h C hC
    exact ⟨(p.1,names p.2),⟨p,hp,rfl⟩,hv⟩
  · intro h C hC
    obtain ⟨p,⟨q,hq,rfl⟩,hv⟩ := h C hC
    exact ⟨q,hq,hv⟩

end CryptoQUBO
