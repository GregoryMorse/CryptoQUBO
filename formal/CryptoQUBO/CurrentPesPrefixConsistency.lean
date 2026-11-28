module
public import CryptoQUBO.CurrentPesTaggedAppend
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def PesTaggedStableOrder (metadata : String → Option PesTaggedMetadata) : List String → Prop
  | [] => True
  | key::rest => ∃ value, metadata key=some value ∧
      (∀ name∈pesTaggedDependencies value, name∉key::rest) ∧ PesTaggedStableOrder metadata rest

def PesTaggedConsistent (metadata : String → Option PesTaggedMetadata)
    (keys : List String) (sol : String → Option Bool) : Prop :=
  ∀ key∈keys, ∀ value, metadata key=some value → pesTaggedRecognized value →
    sol key=pesTaggedValue value (fun name => (sol name).getD false)

theorem current_pes_tagged_value_local (value : PesTaggedMetadata)
    (first other : String → Bool)
    (h : ∀ name∈pesTaggedDependencies value, first name=other name) :
    pesTaggedValue value first=pesTaggedValue value other := by
  unfold pesTaggedValue
  by_cases hf : value.tag=0
  · have hm : value.functionInputs.map first=value.functionInputs.map other := by
      apply List.map_congr_left
      intro name hn
      exact h name (by simp [pesTaggedDependencies,hf,hn])
    simp [hf,hm]
  · by_cases hc : value.tag=1
    · have hm : value.literals.map (fun p => if p.1 then 1-natBit (first p.2) else natBit (first p.2)) =
          value.literals.map (fun p => if p.1 then 1-natBit (other p.2) else natBit (other p.2)) := by
        apply List.map_congr_left
        intro p hp
        rw [h p.2 (by simp only [pesTaggedDependencies,if_neg hf,if_pos hc];exact List.mem_map.mpr ⟨p,hp,rfl⟩)]
      have he : pesCallerSignedCount value.literals first=pesCallerSignedCount value.literals other := congrArg List.sum hm
      have hr : pesCallerCountReconstruct ⟨value.literals,1,value.counts⟩ first=
          pesCallerCountReconstruct ⟨value.literals,1,value.counts⟩ other :=
        congrArg (fun count => decide (count∈value.counts)) he
      simpa [hf,hc] using congrArg some hr
    · simp [hf,hc]

theorem current_pes_tagged_order_stable (metadata : String → Option PesTaggedMetadata)
    (keys seeds : List String) (ho : PesTaggedOrder metadata keys seeds)
    (hn : keys.Nodup) (hd : ∀ name∈seeds, name∉keys) : PesTaggedStableOrder metadata keys := by
  induction keys generalizing seeds with
  | nil => trivial
  | cons key rest ih =>
    obtain ⟨value,hm,hdeps,hrest⟩ := ho
    refine ⟨value,hm,fun name hname => hd name (hdeps name hname),?_⟩
    apply ih _ hrest (List.nodup_cons.mp hn).2
    intro name hname
    by_cases hr : pesTaggedRecognized value
    · rw [if_pos hr] at hname
      rcases List.mem_cons.mp hname with he | hs
      · subst name;exact (List.nodup_cons.mp hn).1
      · exact fun h => hd name hs (by simp [h])
    · rw [if_neg hr] at hname
      exact fun h => hd name hname (by simp [h])

theorem current_pes_tagged_reference_step_equation (metadata : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key : String) (value : PesTaggedMetadata)
    (hm : metadata key=some value) (hr : pesTaggedRecognized value)
    (hd : key∉pesTaggedDependencies value) :
    let next := pesTaggedReferenceStep metadata sol key
    next key=pesTaggedValue value (fun name => (next name).getD false) := by
  have hl : pesTaggedValue value (fun name => (pesTaggedReferenceStep metadata sol key name).getD false)=
      pesTaggedValue value (fun name => (sol name).getD false) := by
    apply current_pes_tagged_value_local
    intro name hn
    rw [current_pes_tagged_reference_frame metadata sol key name (fun he => hd (he ▸ hn))]
  dsimp only
  rw [hl]
  have hs := (current_pes_tagged_value_recognized value (fun name => (sol name).getD false)).mpr hr
  cases hv : pesTaggedValue value (fun name => (sol name).getD false) with
  | none => simp [hv] at hs
  | some b => simp [pesTaggedReferenceStep,hm,hv]

theorem current_pes_tagged_reference_run_consistent (metadata : String → Option PesTaggedMetadata)
    (keys : List String) (sol : String → Option Bool)
    (hn : keys.Nodup) (ho : PesTaggedStableOrder metadata keys) :
    PesTaggedConsistent metadata keys (pesTaggedReferenceRun metadata keys sol) := by
  induction keys generalizing sol with
  | nil => simp [PesTaggedConsistent]
  | cons key rest ih =>
    obtain ⟨value,hm,hdeps,hrest⟩ := ho
    have hd : key∉pesTaggedDependencies value := by
      intro hk;exact hdeps key hk (by simp)
    have hnrest := (List.nodup_cons.mp hn).2
    let next := pesTaggedReferenceStep metadata sol key
    have he : pesTaggedReferenceRun metadata (key::rest) sol=pesTaggedReferenceRun metadata rest next := rfl
    rw [he]
    intro name hname payload hp hr
    rcases List.mem_cons.mp hname with hekey | hin
    · subst name
      have hpv : payload=value := Option.some.inj (hp.symm.trans hm)
      subst payload
      rw [current_pes_tagged_reference_run_frame metadata rest next key (List.nodup_cons.mp hn).1]
      change pesTaggedReferenceStep metadata sol key key=_
      rw [current_pes_tagged_reference_step_equation metadata sol key value hm hr hd]
      apply current_pes_tagged_value_local
      intro dep hdep
      rw [current_pes_tagged_reference_run_frame metadata rest next dep]
      exact fun h => hdeps dep hdep (by simp [h])
    · exact ih next hnrest hrest name hin payload hp hr

theorem current_pes_tagged_ordered_run_consistent (metadata : String → Option PesTaggedMetadata)
    (keys seeds : List String) (sol : String → Option Bool)
    (hn : keys.Nodup) (hd : ∀ name∈seeds, name∉keys)
    (ho : PesTaggedOrder metadata keys seeds) (hs : PesSolutionAvailable seeds sol) :
    ∃ final, pesTaggedRun metadata keys sol=some final ∧
      PesTaggedConsistent metadata keys final ∧ (∀ name∈seeds, final name=sol name) := by
  refine ⟨pesTaggedReferenceRun metadata keys sol,
    current_pes_tagged_ordered_run_exact metadata keys seeds sol ho hs,
    current_pes_tagged_reference_run_consistent metadata keys sol hn
      (current_pes_tagged_order_stable metadata keys seeds ho hn hd),?_⟩
  intro name hname
  exact current_pes_tagged_reference_run_frame metadata keys sol name (hd name hname)

theorem current_pes_tagged_consistency_transport (metadata other : String → Option PesTaggedMetadata)
    (keys : List String) (sol final : String → Option Bool) (h : PesTaggedConsistent metadata keys sol)
    (hm : ∀ key∈keys, metadata key=other key) (hk : ∀ key∈keys, final key=sol key)
    (hd : ∀ key∈keys, ∀ value, metadata key=some value → pesTaggedRecognized value →
      ∀ name∈pesTaggedDependencies value, final name=sol name) :
    PesTaggedConsistent other keys final := by
  intro key hkey value hv hr
  have hp : metadata key=some value := (hm key hkey).trans hv
  rw [hk key hkey,h key hkey value hp hr]
  apply current_pes_tagged_value_local
  intro name hn
  rw [hd key hkey value hp hr name hn]

theorem current_pes_tagged_fresh_consistent_old {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool)
    (metadata : String → Option PesTaggedMetadata) (keys : List String) (sol : String → Option Bool)
    (h : PesTaggedConsistent metadata keys sol) (hk : ∀ key∈keys, key∈used)
    (hd : ∀ key∈keys, ∀ value, metadata key=some value → pesTaggedRecognized value →
      ∀ name∈pesTaggedDependencies value, name∈used) :
    PesTaggedConsistent
      (pesTaggedFresh (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
        (pesFreshAuxLabels used candidates) metadata) keys
      (pesFreshOrderedSolution used candidates flags wires original sol) := by
  apply current_pes_tagged_consistency_transport metadata _ keys sol _ h
  · intro key hkey
    exact (current_pes_tagged_fresh_reserved_frame _ _ used candidates metadata key (hk key hkey)).symm
  · intro key hkey
    exact current_pes_fresh_reconstructed_writes_used used candidates flags wires original sol key (hk key hkey)
  · intro key hkey value hv hr name hn
    exact current_pes_fresh_reconstructed_writes_used used candidates flags wires original sol name (hd key hkey value hv hr name hn)

theorem current_pes_tagged_fresh_consistent_new {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i∈used)
    (metadata : String → Option PesTaggedMetadata) (sol : String → Option Bool)
    (hs : ∀ i, sol (wires i)=some (original (wires i))) :
    PesTaggedConsistent
      (pesTaggedFresh (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
        (pesFreshAuxLabels used candidates) metadata)
      (List.ofFn (pesFreshAuxLabels used candidates))
      (pesFreshOrderedSolution used candidates flags wires original sol) := by
  intro key hk value hv hr
  obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hk
  have hp := current_pes_tagged_fresh_lookup (List.ofFn (fun i => (flags i,wires i)))
    (pesProducerReturnedSet n) (pesFreshAuxLabels used candidates)
    (current_pes_fresh_aux_injective used candidates) metadata j
  have he : value=pesTaggedCount ⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩ :=
    Option.some.inj (hv.symm.trans hp)
  subst value
  have hl : pesTaggedValue
      (pesTaggedCount ⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩)
      (fun name => (pesFreshOrderedSolution used candidates flags wires original sol name).getD false) =
      pesTaggedValue
      (pesTaggedCount ⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩) original := by
    apply current_pes_tagged_value_local
    intro name hn
    simp only [pesTaggedDependencies,pesTaggedCount,Int.reduceEq,↓reduceIte,List.map_ofFn] at hn
    obtain ⟨i,hi⟩ := List.mem_ofFn.mp hn
    have he : name=wires i := hi.symm
    subst name
    change (pesFreshOrderedSolution used candidates flags wires original sol (wires i)).getD false=original (wires i)
    have hf : pesFreshOrderedSolution used candidates flags wires original sol (wires i)=sol (wires i) :=
      current_pes_fresh_reconstructed_writes_used used candidates flags wires original sol (wires i) (hw i)
    rw [hf,hs i]
    rfl
  rw [hl]
  simp only [pesFreshOrderedSolution,current_pes_fresh_reconstructed_writes_aux,pesTaggedValue,pesTaggedCount]
  simp

theorem current_pes_tagged_consistent_append (metadata : String → Option PesTaggedMetadata)
    (first rest : List String) (sol : String → Option Bool) :
    PesTaggedConsistent metadata (first++rest) sol ↔
      PesTaggedConsistent metadata first sol ∧ PesTaggedConsistent metadata rest sol := by
  simp only [PesTaggedConsistent,List.mem_append]
  constructor
  · intro h;exact ⟨fun key hk => h key (Or.inl hk),fun key hk => h key (Or.inr hk)⟩
  · intro h key hk;rcases hk with hf | hr
    · exact h.1 key hf
    · exact h.2 key hr

theorem current_pes_tagged_fresh_consistent_all {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i∈used)
    (metadata : String → Option PesTaggedMetadata) (keys : List String) (sol : String → Option Bool)
    (h : PesTaggedConsistent metadata keys sol) (hk : ∀ key∈keys, key∈used)
    (hd : ∀ key∈keys, ∀ value, metadata key=some value → pesTaggedRecognized value →
      ∀ name∈pesTaggedDependencies value, name∈used)
    (hs : ∀ i, sol (wires i)=some (original (wires i))) :
    PesTaggedConsistent
      (pesTaggedFresh (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
        (pesFreshAuxLabels used candidates) metadata)
      (keys++List.ofFn (pesFreshAuxLabels used candidates))
      (pesFreshOrderedSolution used candidates flags wires original sol) := by
  rw [current_pes_tagged_consistent_append]
  exact ⟨current_pes_tagged_fresh_consistent_old used candidates flags wires original metadata keys sol h hk hd,
    current_pes_tagged_fresh_consistent_new used candidates flags wires original hw metadata sol hs⟩

theorem current_pes_tagged_dictionary_append_consistent {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i∈used)
    (state : PesOrderedTaggedDictionary) (hk : ∀ key∈state.keys, key∈used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun state.values state.keys seed=some completed)
    (hc : PesTaggedConsistent state.values state.keys completed)
    (hd : ∀ key∈state.keys, ∀ value, state.values key=some value → pesTaggedRecognized value →
      ∀ name∈pesTaggedDependencies value, name∈used)
    (hi : ∀ i, completed (wires i)=some (original (wires i))) :
    let updated := pesOrderedTaggedInsertMany state
      (pesTaggedCountEntries (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
        (pesFreshAuxLabels used candidates))
    let final := pesFreshOrderedSolution used candidates flags wires original completed
    pesTaggedRun updated.values updated.keys seed=some final ∧
      PesTaggedConsistent updated.values updated.keys final := by
  dsimp only
  constructor
  · exact current_pes_tagged_ordered_dictionary_append used candidates flags wires original hw state hk seed completed hp hi
  · rw [current_pes_tagged_allocated_insert_keys _ _ used candidates state hk,
      current_pes_tagged_allocated_insert_values]
    exact current_pes_tagged_fresh_consistent_all used candidates flags wires original hw state.values state.keys completed hc hk hd hi

theorem current_pes_tagged_consistent_output_available (metadata : String → Option PesTaggedMetadata)
    (keys : List String) (sol : String → Option Bool) (h : PesTaggedConsistent metadata keys sol)
    (key : String) (hk : key∈keys) (value : PesTaggedMetadata)
    (hm : metadata key=some value) (hr : pesTaggedRecognized value) :
    (sol key).isSome=true := by
  rw [h key hk value hm hr]
  exact (current_pes_tagged_value_recognized value (fun name => (sol name).getD false)).mpr hr

theorem current_pes_tagged_topological_caller_append {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (hw : ∀ i, wires i∈used)
    (state : PesOrderedTaggedDictionary) (seeds : List String) (seed : String → Option Bool)
    (hn : state.keys.Nodup) (hdis : ∀ name∈seeds, name∉state.keys)
    (ho : PesTaggedOrder state.values state.keys seeds) (hs : PesSolutionAvailable seeds seed)
    (hk : ∀ key∈state.keys, key∈used)
    (hd : ∀ key∈state.keys, ∀ value, state.values key=some value → pesTaggedRecognized value →
      ∀ name∈pesTaggedDependencies value, name∈used)
    (hi : ∀ i, wires i∈seeds ∨ ∃ value, state.values (wires i)=some value ∧
      pesTaggedRecognized value ∧ wires i∈state.keys) :
    ∃ completed, pesTaggedRun state.values state.keys seed=some completed ∧
      PesTaggedConsistent state.values state.keys completed ∧
      let updated := pesOrderedTaggedInsertMany state
        (pesTaggedCountEntries (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
          (pesFreshAuxLabels used candidates))
      let final := pesFreshOrderedSolution used candidates flags wires
        (fun name => (completed name).getD false) completed
      pesTaggedRun updated.values updated.keys seed=some final ∧
        PesTaggedConsistent updated.values updated.keys final := by
  obtain ⟨completed,hp,hc,hframe⟩ := current_pes_tagged_ordered_run_consistent state.values state.keys seeds seed hn hdis ho hs
  refine ⟨completed,hp,hc,?_⟩
  apply current_pes_tagged_dictionary_append_consistent used candidates flags wires _ hw state hk seed completed hp hc hd
  intro i
  have ha : (completed (wires i)).isSome=true := by
    rcases hi i with hseed | ⟨value,hm,hr,hkey⟩
    · rw [hframe (wires i) hseed];exact hs (wires i) hseed
    · exact current_pes_tagged_consistent_output_available state.values state.keys completed hc (wires i) hkey value hm hr
  cases he : completed (wires i) <;> simp_all

end CryptoQUBO
