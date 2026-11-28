module
public import CryptoQUBO.CurrentPesLiteralFamilyEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

abbrev CnfSourceClause (C : List (Bool × String)) (x : String → Bool) : Prop :=
  0<pesCallerSignedCount C x

def cnfSourceImplicationRow (eqname : String) (p : Bool × String) : List (Bool × String) :=
  [(false,eqname),(!p.1,p.2)]

def cnfSourceSplitRows (front : List (Bool × String)) (eqname : String) :
    List (List (Bool × String)) :=
  front.map (cnfSourceImplicationRow eqname) ++ [((true,eqname)::front)]

theorem current_cnf_source_clause_exists (C : List (Bool × String)) (x : String → Bool) :
    CnfSourceClause C x ↔ ∃ p∈C,Bool.xor (x p.2) p.1=true := by
  induction C with
  | nil => simp [CnfSourceClause,pesCallerSignedCount]
  | cons p rest ih =>
    have hc : pesCallerSignedCount (p::rest) x=
        natBit (Bool.xor (x p.2) p.1)+pesCallerSignedCount rest x := by
      simp [pesCallerSignedCount,current_pes_reconstruction_signed_bit]
    change 0<pesCallerSignedCount (p::rest) x ↔ _
    rw [hc]
    have hp : (0<natBit (Bool.xor (x p.2) p.1)+pesCallerSignedCount rest x) ↔
        Bool.xor (x p.2) p.1=true ∨ CnfSourceClause rest x := by
      cases hb : Bool.xor (x p.2) p.1 <;> simp [hb,natBit,CnfSourceClause]
    rw [hp,ih]
    simp only [List.mem_cons,or_and_right,exists_or,exists_eq_left]

theorem current_cnf_source_implication (eqname : String) (p : Bool × String)
    (x : String → Bool) :
    CnfSourceClause (cnfSourceImplicationRow eqname p) x ↔
      (Bool.xor (x p.2) p.1=true → x eqname=true) := by
  cases hf : p.1 <;> cases hx : x p.2 <;> cases he : x eqname <;>
    simp [CnfSourceClause,cnfSourceImplicationRow,pesCallerSignedCount,hf,hx,he,natBit]

-- Both directions of equality require the entire implication loop AND the
-- default NF clause. The last clause alone does not define the OR output.
theorem current_cnf_source_split_rows (front : List (Bool × String))
    (eqname : String) (x : String → Bool) :
    (∀ row∈cnfSourceSplitRows front eqname,CnfSourceClause row x) ↔
      x eqname=decide (CnfSourceClause front x) := by
  have hi : (∀ row∈front.map (cnfSourceImplicationRow eqname),CnfSourceClause row x) ↔
      (CnfSourceClause front x → x eqname=true) := by
    simp_rw [List.forall_mem_map,current_cnf_source_implication]
    rw [current_cnf_source_clause_exists]
    constructor
    · intro h ⟨p,hp,hx⟩; exact h p hp hx
    · intro h p hp hx; exact h ⟨p,hp,hx⟩
  have hn : CnfSourceClause ((true,eqname)::front) x ↔
      x eqname=false ∨ CnfSourceClause front x := by
    simp only [CnfSourceClause,pesCallerSignedCount,List.map_cons,List.sum_cons]
    cases he : x eqname <;> simp [he,natBit]
  simp only [cnfSourceSplitRows,List.forall_mem_append,List.forall_mem_cons,List.not_mem_nil,forall_const,and_true]
  rw [hi,hn]
  by_cases hc : CnfSourceClause front x <;> cases he : x eqname <;> simp [hc,he]

theorem current_cnf_source_split_residual (front tail : List (Bool × String))
    (eqname : String) (x : String → Bool)
    (he : x eqname=decide (CnfSourceClause front x)) :
    CnfSourceClause (tail++[(false,eqname)]) x ↔ CnfSourceClause (front++tail) x := by
  simp only [CnfSourceClause,current_pes_split_signed_append]
  have hc : pesCallerSignedCount [(false,eqname)] x=natBit (x eqname) := by
    simp [pesCallerSignedCount]
  rw [hc,he]
  by_cases hf : CnfSourceClause front x
  · have hp : 0<pesCallerSignedCount front x := hf
    simp [hf,natBit]
  · have hp : pesCallerSignedCount front x=0 := by unfold CnfSourceClause at hf;omega
    simp [hf,natBit,hp]

def cnfSourcePositiveCounts (limit : Nat) : Finset Nat := Finset.Ico 1 limit

def cnfSourceEqualityPayload (C : List (Bool × String)) (limit : Nat) : PesTaggedMetadata :=
  ⟨1,[],0,C.take (limit-1),cnfSourcePositiveCounts limit⟩

theorem current_cnf_source_payload_value (C : List (Bool × String)) (limit : Nat)
    (x : String → Bool) (hl : 1≤limit) :
    pesTaggedValue (cnfSourceEqualityPayload C limit) x=
      some (decide (CnfSourceClause (C.take (limit-1)) x)) := by
  have hb := current_pes_split_signed_bound (C.take (limit-1)) x
  have hn : (C.take (limit-1)).length≤limit-1 := by simp [List.length_take]
  have hc : pesCallerSignedCount (C.take (limit-1)) x<limit := by omega
  simp [pesTaggedValue,cnfSourceEqualityPayload,pesCallerCountReconstruct,
    cnfSourcePositiveCounts,CnfSourceClause,hc,Nat.succ_le_iff]

noncomputable def cnfSourceEqualitySolution (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (x : String → Bool) : String → Bool :=
  Function.update x (pesFreshName used candidate)
    (decide (CnfSourceClause (C.take (limit-1)) x))

theorem current_cnf_source_solution_frame (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (x : String → Bool)
    (name : String) (hn : name∈used) :
    cnfSourceEqualitySolution C limit used candidate x name=x name := by
  have he : name≠pesFreshName used candidate := by
    intro he;exact current_pes_fresh_unused used candidate (he ▸ hn)
  simp [cnfSourceEqualitySolution,he]

theorem current_cnf_source_solution_prefix (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (x : String → Bool)
    (hi : ∀ p∈C,p.2∈used) :
    pesCallerSignedCount (C.take (limit-1)) (cnfSourceEqualitySolution C limit used candidate x)=
      pesCallerSignedCount (C.take (limit-1)) x := by
  exact current_pes_split_signed_frame _ _ _ (fun p hp =>
    current_cnf_source_solution_frame C limit used candidate x p.2 (hi p (List.mem_of_mem_take hp)))

theorem current_cnf_source_solution_head (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (x : String → Bool)
    (hi : ∀ p∈C,p.2∈used) :
    ∀ row∈cnfSourceSplitRows (C.take (limit-1)) (pesFreshName used candidate),
      CnfSourceClause row (cnfSourceEqualitySolution C limit used candidate x) := by
  apply (current_cnf_source_split_rows _ _ _).mpr
  unfold CnfSourceClause
  rw [current_cnf_source_solution_prefix C limit used candidate x hi]
  simp [cnfSourceEqualitySolution,CnfSourceClause]

theorem current_cnf_source_solution_residual (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (x : String → Bool)
    (hi : ∀ p∈C,p.2∈used) :
    CnfSourceClause (C.drop (limit-1)++[(false,pesFreshName used candidate)])
      (cnfSourceEqualitySolution C limit used candidate x) ↔ CnfSourceClause C x := by
  have he := (current_cnf_source_split_rows _ _ _).mp
    (current_cnf_source_solution_head C limit used candidate x hi)
  rw [current_cnf_source_split_residual _ _ _ _ he,List.take_append_drop]
  unfold CnfSourceClause
  rw [current_pes_split_signed_frame C _ x (fun p hp =>
    current_cnf_source_solution_frame C limit used candidate x p.2 (hi p hp))]

theorem current_cnf_source_solution_metadata (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (x : String → Bool)
    (hl : 1≤limit) (hi : ∀ p∈C,p.2∈used) :
    some (cnfSourceEqualitySolution C limit used candidate x (pesFreshName used candidate))=
      pesTaggedValue (cnfSourceEqualityPayload C limit)
        (cnfSourceEqualitySolution C limit used candidate x) := by
  rw [current_cnf_source_payload_value C limit _ hl]
  unfold CnfSourceClause
  rw [current_cnf_source_solution_prefix C limit used candidate x hi]
  simp [cnfSourceEqualitySolution,CnfSourceClause]

end CryptoQUBO
