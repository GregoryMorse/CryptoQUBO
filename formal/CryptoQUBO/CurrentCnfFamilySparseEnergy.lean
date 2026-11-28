module
public import CryptoQUBO.CurrentCnfFamilyWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_family_sparse_energy {N : Nat} (names : Fin N ↪o String)
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (x : String → Bool) (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used)
    (hc : ∀ name∈(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used,∃ i,names i=name) :
    pesNamedFiniteEnergy names (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2 x=
      pesNamedFiniteEnergy names cursor.2 x+cnfFamilyPenalty limit hl eqCandidate nfCandidate cursor rows x := by
  induction rows generalizing cursor with
  | nil => simp only [cnfFamilyExecute,cnfFamilyPenalty,add_zero]
  | cons C rest ih =>
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C
    have hitail : ∀ row∈rest,∀ p∈row,p.2∈next.1.used := by
      intro row hr p hp
      exact current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C p.2
        (hi row (List.mem_cons_of_mem _ hr) p hp)
    have hcnext : ∀ name∈next.1.used,∃ i,names i=name := by
      intro name hn
      exact hc name (current_cnf_family_used_mono limit hl eqCandidate nfCandidate next rest name hn)
    change pesNamedFiniteEnergy names (cnfFamilyExecute limit hl eqCandidate nfCandidate next rest).2 x=
      pesNamedFiniteEnergy names cursor.2 x+(cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x+
        cnfFamilyPenalty limit hl eqCandidate nfCandidate next rest x)
    rw [ih next hitail hc,current_cnf_literal_execution_sparse_energy names limit hl eqCandidate nfCandidate cursor C x
      (hi C List.mem_cons_self) hcnext]
    exact add_assoc _ _ _

def cnfFamilyInventory (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String))) : Finset String :=
  (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used.toFinset

noncomputable def cnfFamilyPhysicalNames (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String))) :
    Fin (cnfFamilyInventory limit hl eqCandidate nfCandidate cursor rows).card ↪o String :=
  (cnfFamilyInventory limit hl eqCandidate nfCandidate cursor rows).orderEmbOfFin rfl

theorem current_cnf_family_inventory_covers (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (name : String) (hn : name∈(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used) :
    ∃ i,cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows i=name := by
  have hm : name∈cnfFamilyInventory limit hl eqCandidate nfCandidate cursor rows := List.mem_toFinset.mpr hn
  have hr : name∈Set.range (cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows) := by
    simpa only [cnfFamilyPhysicalNames,Finset.range_orderEmbOfFin,Finset.mem_coe] using hm
  exact hr

theorem current_cnf_family_concrete_sparse_energy (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (x : String → Bool) (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used) :
    let names := cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows
    pesNamedFiniteEnergy names (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2 x=
      pesNamedFiniteEnergy names cursor.2 x+cnfFamilyPenalty limit hl eqCandidate nfCandidate cursor rows x :=
  current_cnf_family_sparse_energy _ limit hl eqCandidate nfCandidate cursor rows x hi
    (current_cnf_family_inventory_covers limit hl eqCandidate nfCandidate cursor rows)

theorem current_cnf_family_concrete_projected_zero (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (original : String → Bool) (hn : ∀ C∈rows,2≤C.length)
    (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used) :
    let names := cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows
    (∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2 x=
        pesNamedFiniteEnergy names cursor.2 x) ↔ ∀ C∈rows,CnfSourceClause C original := by
  dsimp only
  simp only [current_cnf_family_concrete_sparse_energy limit hl eqCandidate nfCandidate cursor rows _ hi,add_eq_left]
  exact current_cnf_family_projected_zero limit hl eqCandidate nfCandidate cursor rows original hn hi

theorem current_cnf_family_concrete_projected_energy (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (original : String → Bool) (hn : ∀ C∈rows,2≤C.length)
    (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used)
    (hs : ∀ a b,(cursor.2.entries (a,b)).getD 0≠0 → a∈cursor.1.used ∧ b∈cursor.1.used) :
    let names := cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows
    (∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2 x=
        pesNamedFiniteEnergy names cursor.2 original) ↔ ∀ C∈rows,CnfSourceClause C original := by
  dsimp only
  have hz := current_cnf_family_concrete_projected_zero limit hl eqCandidate nfCandidate cursor rows original hn hi
  dsimp only at hz
  rw [←hz]
  constructor <;> rintro ⟨x,hx,he⟩ <;> refine ⟨x,hx,?_⟩
  · rw [current_pes_named_initial_energy_frame _ cursor.2 cursor.1.used x original hs hx]
    exact he
  · rw [←current_pes_named_initial_energy_frame _ cursor.2 cursor.1.used x original hs hx]
    exact he

theorem current_cnf_family_ordered_sparse_zero (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hn : ∀ C∈rows,2≤C.length) (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun cursor.1.dictionary.values cursor.1.dictionary.keys seed=some completed)
    (hs : ∀ C∈rows,∀ p∈C,completed p.2=some ((completed p.2).getD false)) :
    let next := cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows
    let names := cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows
    (∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      pesNamedFiniteEnergy names next.2 (fun name => (final name).getD false)=
        pesNamedFiniteEnergy names cursor.2 (fun name => (final name).getD false)) ↔
      ∀ C∈rows,CnfSourceClause C (fun name => (completed name).getD false) := by
  dsimp only
  constructor
  · rintro ⟨final,hfinal,hframe,he⟩
    have hz := current_cnf_family_concrete_projected_zero limit hl eqCandidate nfCandidate cursor rows
      (fun name => (completed name).getD false) hn hi
    exact hz.mp ⟨(fun name => (final name).getD false),(fun name hn => congrArg (fun v : Option Bool => v.getD false) (hframe name hn)),he⟩
  · intro ho
    obtain ⟨final,hfinal,hframe,hzero⟩ := current_cnf_family_ordered_zero_witness limit hl eqCandidate nfCandidate
      cursor rows hn hi hk seed completed hp hs ho
    refine ⟨final,hfinal,hframe,?_⟩
    have he := current_cnf_family_concrete_sparse_energy limit hl eqCandidate nfCandidate cursor rows
      (fun name => (final name).getD false) hi
    dsimp only at he
    rw [hzero,add_zero] at he
    exact he

end CryptoQUBO
