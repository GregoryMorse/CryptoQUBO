module
public import CryptoQUBO.CurrentCnfFamilyIncomingFrame
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_family_incoming_joint_witness
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hn : ∀ C∈rows,2≤C.length) (seeds : List String)
    (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (hv : cnfPreludeDictionaryValid cursor.1.dictionary)
    (ha : ∀ C∈rows,∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds)
    (hs : ∀ u v,(cursor.2.entries (u,v)).getD 0≠0 → u∈cursor.1.used ∧ v∈cursor.1.used)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent cursor.1.dictionary.values original)
    (ho : ∀ C∈rows,CnfSourceClause C original) :
    let next := cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows
    ∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      cnfPreludeTaggedConsistent next.1.dictionary.values x ∧
      ∀ (N : Nat) (names : Fin N ↪o String),
        (∀ name∈next.1.used,∃ i,names i=name) →
        pesNamedFiniteEnergy names next.2 x=pesNamedFiniteEnergy names cursor.2 original := by
  intro next
  have hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used := by
    intro C hC p hp
    have hb := current_pes_tagged_available_names_bound _ _ _ p.2 (ha C hC p hp)
    rcases List.mem_append.mp hb with hs | hk
    · exact h.seedsReserved p.2 hs
    · exact h.keysReserved p.2 hk
  have hp := current_pes_tagged_ordered_run_exact cursor.1.dictionary.values cursor.1.dictionary.keys seeds
    (fun name => some (original name)) h.ordered (by intro name hm; simp)
  rw [current_cnf_prelude_reference_identity _ _ original (fun name _ value he => hc name value he)] at hp
  obtain ⟨final,hfinal,hframe,hzero⟩ := current_cnf_family_ordered_zero_witness limit hl eqCandidate nfCandidate
    cursor rows hn hi h.keysReserved (fun name => some (original name)) (fun name => some (original name)) hp
    (by intro C hC p hp; rfl) (by simpa only [Option.getD_some] using ho)
  have hready := current_cnf_family_ready limit hl eqCandidate nfCandidate cursor rows seeds h ha
  have hvalid := current_cnf_family_dictionary_valid limit hl eqCandidate nfCandidate cursor rows hv
  have href := current_pes_tagged_ordered_run_exact next.1.dictionary.values next.1.dictionary.keys seeds
    (fun name => some (original name)) hready.ordered (by intro name hm; simp)
  have heq := Option.some.inj (hfinal.symm.trans href)
  let x := fun name => (final name).getD false
  have hsol : final=(fun name => some (x name)) := by
    funext name
    apply current_pes_partial_completion_available [name] final
    · rw [heq]
      exact current_pes_tagged_reference_run_domain _ _ [name] _ (by intro name hm; simp)
    · exact List.mem_singleton_self _
  have hconsistent : PesTaggedConsistent next.1.dictionary.values next.1.dictionary.keys final := by
    rw [heq]
    exact current_pes_tagged_reference_run_consistent _ _ _ hready.distinct
      (current_pes_tagged_order_stable _ _ seeds hready.ordered hready.distinct hready.seedDisjoint)
  have hfix : ∀ name∈cursor.1.used,x name=original name := by
    intro name hm
    exact congrArg (fun value : Option Bool => value.getD false) (hframe name hm)
  refine ⟨x,hfix,?_,?_⟩
  · apply current_cnf_prelude_tagged_total_consistency _ _ x
      (fun name value he => (hvalid name value he).1) (fun name value he => (hvalid name value he).2)
    rw [←hsol]
    exact hconsistent
  · intro N names hcover
    have henergy := current_cnf_family_sparse_energy names limit hl eqCandidate nfCandidate cursor rows x hi hcover
    rw [hzero,add_zero] at henergy
    exact henergy.trans (current_pes_named_initial_energy_frame names cursor.2 cursor.1.used x original hs hfix)

theorem current_cnf_family_incoming_lower {N : Nat} (names : Fin N ↪o String)
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hn : ∀ C∈rows,2≤C.length) (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used)
    (hcover : ∀ name∈(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used,∃ i,names i=name)
    (x : String → Bool) :
    pesNamedFiniteEnergy names cursor.2 x≤
      pesNamedFiniteEnergy names (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2 x := by
  rw [current_cnf_family_sparse_energy names limit hl eqCandidate nfCandidate cursor rows x hi hcover]
  have hp := current_cnf_family_penalty_nonnegative limit hl eqCandidate nfCandidate cursor rows x hn
  omega

theorem current_cnf_family_incoming_zero_sound {N : Nat} (names : Fin N ↪o String)
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hn : ∀ C∈rows,2≤C.length) (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used)
    (hcover : ∀ name∈(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used,∃ i,names i=name)
    (x : String → Bool)
    (hz : pesNamedFiniteEnergy names (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2 x=
      pesNamedFiniteEnergy names cursor.2 x) :
    ∀ C∈rows,CnfSourceClause C x := by
  have he := current_cnf_family_sparse_energy names limit hl eqCandidate nfCandidate cursor rows x hi hcover
  exact current_cnf_family_penalty_sound limit hl eqCandidate nfCandidate cursor rows x hn (by omega)

theorem current_cnf_family_incoming_projected_zero {N : Nat} (names : Fin N ↪o String)
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hn : ∀ C∈rows,2≤C.length) (seeds : List String)
    (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (hv : cnfPreludeDictionaryValid cursor.1.dictionary)
    (ha : ∀ C∈rows,∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds)
    (hs : ∀ u v,(cursor.2.entries (u,v)).getD 0≠0 → u∈cursor.1.used ∧ v∈cursor.1.used)
    (hcover : ∀ name∈(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used,∃ i,names i=name)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent cursor.1.dictionary.values original) :
    (∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2 x=
        pesNamedFiniteEnergy names cursor.2 original) ↔ ∀ C∈rows,CnfSourceClause C original := by
  constructor
  · rintro ⟨x,hx,henergy⟩
    have hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used := by
      intro C hC p hp
      have hb := current_pes_tagged_available_names_bound _ _ _ p.2 (ha C hC p hp)
      rcases List.mem_append.mp hb with hs | hk
      · exact h.seedsReserved p.2 hs
      · exact h.keysReserved p.2 hk
    have hf := current_pes_named_initial_energy_frame names cursor.2 cursor.1.used x original hs hx
    have hz := current_cnf_family_incoming_zero_sound names limit hl eqCandidate nfCandidate cursor rows hn hi hcover x
      (henergy.trans hf.symm)
    intro C hC
    unfold CnfSourceClause at hz ⊢
    rw [←current_pes_split_signed_frame C x original (fun p hp => hx p.2 (hi C hC p hp))]
    exact hz C hC
  · intro ho
    obtain ⟨x,hx,_,henergy⟩ := current_cnf_family_incoming_joint_witness limit hl eqCandidate nfCandidate
      cursor rows hn seeds h hv ha hs original hc ho
    exact ⟨x,hx,henergy N names hcover⟩

end CryptoQUBO
