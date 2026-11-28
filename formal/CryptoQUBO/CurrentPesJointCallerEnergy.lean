module
public import CryptoQUBO.CurrentPesSignedEmitter
public import CryptoQUBO.CurrentPesCallerReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- A positive-arity NF source call in one common physical name inventory.
structure PesJointNfCall (N : Nat) where
  k : Nat
  flags : Assignment (k+1)
  inputs : Fin (k+1) → Fin N
  auxiliary : Fin (pesProducerWidth (k+1)) → Fin N

def pesJointNfTerms {N : Nat} (call : PesJointNfCall N) : List (QTerm N) :=
  pesEmissionTerms (pesProducerActualCoefficients (call.k+1)) call.flags call.inputs call.auxiliary

def pesJointNfPenalty {N : Nat} (names : Fin N → String) (call : PesJointNfCall N)
    (x : String → Bool) : Int :=
  pesProducerActualEnergy (call.k+1)
    (population (call.k+1) (fun i => Bool.xor (x (names (call.inputs i))) (call.flags i)))
    (fun j => x (names (call.auxiliary j)))

def PesJointNfRelation {N : Nat} (names : Fin N → String) (call : PesJointNfCall N)
    (x : String → Bool) : Prop :=
  population (call.k+1) (fun i => Bool.xor (x (names (call.inputs i))) (call.flags i))%2=1

def pesJointNfRun {N : Nat} (names : Fin N → String) (initial : PesNamedSparseState String)
    (calls : List (PesJointNfCall N)) : PesNamedSparseState String :=
  calls.foldl (fun state call => pesNamedEmit names state (pesJointNfTerms call)) initial

theorem current_pes_joint_call_increment {N : Nat} (names : Fin N ↪o String)
    (initial : PesNamedSparseState String) (call : PesJointNfCall N) (x : String → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmit names initial (pesJointNfTerms call)) x=
      pesNamedFiniteEnergy names initial x+pesJointNfPenalty names call x := by
  rw [pesJointNfTerms,current_pes_named_emission_energy,
    current_pes_actual_polynomial_population (call.k+1) (by omega)]
  rfl

theorem current_pes_joint_run_energy {N : Nat} (names : Fin N ↪o String)
    (initial : PesNamedSparseState String) (calls : List (PesJointNfCall N)) (x : String → Bool) :
    pesNamedFiniteEnergy names (pesJointNfRun names initial calls) x=
      pesNamedFiniteEnergy names initial x+(calls.map (fun call => pesJointNfPenalty names call x)).sum := by
  induction calls generalizing initial with
  | nil => simp [pesJointNfRun]
  | cons call rest ih =>
    unfold pesJointNfRun
    rw [List.foldl_cons]
    change pesNamedFiniteEnergy names (pesJointNfRun names _ rest) x=_
    rw [ih,current_pes_joint_call_increment]
    simp [Int.add_assoc]

theorem current_pes_joint_penalty_nonnegative {N : Nat} (names : Fin N → String)
    (call : PesJointNfCall N) (x : String → Bool) : 0≤pesJointNfPenalty names call x := by
  exact current_pes_actual_nonnegative (call.k+1) _ (by omega) _

theorem current_pes_joint_penalty_zero_relation {N : Nat} (names : Fin N → String)
    (call : PesJointNfCall N) (x : String → Bool) (hz : pesJointNfPenalty names call x=0) :
    PesJointNfRelation names call x := by
  by_contra hn
  have he : population (call.k+1) (fun i => Bool.xor (x (names (call.inputs i))) (call.flags i))%2=0 := by
    unfold PesJointNfRelation at hn
    omega
  have hs := current_pes_actual_even_separation (call.k+1) _ (by omega) he
    (fun j => x (names (call.auxiliary j)))
  change 1≤pesJointNfPenalty names call x at hs
  omega

theorem current_pes_joint_penalty_sum_nonnegative {N : Nat} (names : Fin N → String)
    (calls : List (PesJointNfCall N)) (x : String → Bool) :
    0≤(calls.map (fun call => pesJointNfPenalty names call x)).sum := by
  induction calls with
  | nil => simp
  | cons call rest ih =>
    simp only [List.map_cons,List.sum_cons]
    have h := current_pes_joint_penalty_nonnegative names call x
    omega

theorem current_pes_joint_penalty_sum_zero {N : Nat} (names : Fin N → String)
    (calls : List (PesJointNfCall N)) (x : String → Bool) :
    (calls.map (fun call => pesJointNfPenalty names call x)).sum=0 ↔
      ∀ call∈calls, pesJointNfPenalty names call x=0 := by
  induction calls with
  | nil => simp
  | cons call rest ih =>
    have hc := current_pes_joint_penalty_nonnegative names call x
    have hr := current_pes_joint_penalty_sum_nonnegative names rest x
    simp only [List.map_cons,List.sum_cons,List.mem_cons,forall_eq_or_imp]
    constructor
    · intro hz
      have hz1 : pesJointNfPenalty names call x=0 := by omega
      have hz2 : (rest.map (fun c => pesJointNfPenalty names c x)).sum=0 := by omega
      exact ⟨hz1,ih.mp hz2⟩
    · rintro ⟨hz1,hz2⟩
      rw [hz1,ih.mpr hz2]
      rfl

theorem current_pes_joint_run_zero_all {N : Nat} (names : Fin N ↪o String)
    (initial : PesNamedSparseState String) (calls : List (PesJointNfCall N)) (x : String → Bool) :
    pesNamedFiniteEnergy names (pesJointNfRun names initial calls) x=pesNamedFiniteEnergy names initial x ↔
      ∀ call∈calls, pesJointNfPenalty names call x=0 := by
  rw [current_pes_joint_run_energy]
  have he : pesNamedFiniteEnergy names initial x+(calls.map (fun c => pesJointNfPenalty names c x)).sum=
      pesNamedFiniteEnergy names initial x ↔ (calls.map (fun c => pesJointNfPenalty names c x)).sum=0 := by omega
  rw [he,current_pes_joint_penalty_sum_zero]

def PesJointAuxSlots {N r : Nat} (calls : Fin r → PesJointNfCall N) : Type :=
  Σ i : Fin r, Fin (pesProducerWidth ((calls i).k+1))

def pesJointAuxName {N r : Nat} (names : Fin N → String) (calls : Fin r → PesJointNfCall N)
    (slot : PesJointAuxSlots calls) : String := names ((calls slot.1).auxiliary slot.2)

noncomputable def pesJointAuxValue {N r : Nat} (names : Fin N → String)
    (calls : Fin r → PesJointNfCall N) (logical : String → Bool) (slot : PesJointAuxSlots calls) : Bool :=
  decide (population ((calls slot.1).k+1)
    (fun i => Bool.xor (logical (names ((calls slot.1).inputs i))) ((calls slot.1).flags i))∈
      pesProducerReturnedSet ((calls slot.1).k+1) slot.2)

noncomputable def pesJointAuxSolution {N r : Nat} (names : Fin N → String)
    (calls : Fin r → PesJointNfCall N) (logical : String → Bool) (name : String) : Bool := by
  classical
  exact if h : ∃ slot, pesJointAuxName names calls slot=name then
    pesJointAuxValue names calls logical h.choose else logical name

theorem current_pes_joint_aux_frame {N r : Nat} (names : Fin N → String)
    (calls : Fin r → PesJointNfCall N) (logical : String → Bool) (reserved : Finset String)
    (hf : ∀ slot, pesJointAuxName names calls slot∉reserved) (name : String) (hn : name∈reserved) :
    pesJointAuxSolution names calls logical name=logical name := by
  classical
  have he : ¬∃ slot, pesJointAuxName names calls slot=name := by
    rintro ⟨slot,hs⟩
    exact hf slot (hs ▸ hn)
  simp [pesJointAuxSolution,he]

theorem current_pes_joint_aux_lookup {N r : Nat} (names : Fin N → String)
    (calls : Fin r → PesJointNfCall N) (logical : String → Bool)
    (hi : Function.Injective (pesJointAuxName names calls)) (slot : PesJointAuxSlots calls) :
    pesJointAuxSolution names calls logical (pesJointAuxName names calls slot)=
      pesJointAuxValue names calls logical slot := by
  classical
  have h : ∃ other, pesJointAuxName names calls other=pesJointAuxName names calls slot := ⟨slot,rfl⟩
  simp only [pesJointAuxSolution,dif_pos h]
  have he : h.choose=slot := hi h.choose_spec
  rw [he]

theorem current_pes_joint_aux_zero {N r : Nat} (names : Fin N → String)
    (calls : Fin r → PesJointNfCall N) (logical : String → Bool) (reserved : Finset String)
    (hf : ∀ slot, pesJointAuxName names calls slot∉reserved)
    (hi : Function.Injective (pesJointAuxName names calls))
    (hw : ∀ i j, names ((calls i).inputs j)∈reserved)
    (hr : ∀ i, PesJointNfRelation names (calls i) logical) (i : Fin r) :
    pesJointNfPenalty names (calls i) (pesJointAuxSolution names calls logical)=0 := by
  unfold pesJointNfPenalty
  simp_rw [current_pes_joint_aux_frame names calls logical reserved hf _ (hw i _)]
  have ha : (fun j => pesJointAuxSolution names calls logical (names ((calls i).auxiliary j)))=
      (fun j => decide (population ((calls i).k+1)
        (fun v => Bool.xor (logical (names ((calls i).inputs v))) ((calls i).flags v))∈
          pesProducerReturnedSet ((calls i).k+1) j)) := by
    funext j
    exact current_pes_joint_aux_lookup names calls logical hi ⟨i,j⟩
  rw [ha]
  have hp := population_bound ((calls i).k+1)
    (fun v => Bool.xor (logical (names ((calls i).inputs v))) ((calls i).flags v))
  exact current_pes_returned_reconstructs_odd_root _ _ (by omega) (by unfold PesJointNfRelation at hr;have h := hr i;omega) hp (hr i)

theorem current_pes_joint_projected_zero_set {N r : Nat} (names : Fin N ↪o String)
    (calls : Fin r → PesJointNfCall N) (initial : PesNamedSparseState String)
    (original : String → Bool) (base reserved : Finset String)
    (hb : base⊆reserved)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base)
    (hf : ∀ slot, pesJointAuxName names calls slot∉reserved)
    (hi : Function.Injective (pesJointAuxName names calls))
    (hw : ∀ i j, names ((calls i).inputs j)∈reserved) :
    (∃ x : String → Bool, (∀ name∈base, x name=original name) ∧
      pesNamedFiniteEnergy names (pesJointNfRun names initial (List.ofFn calls)) x=
        pesNamedFiniteEnergy names initial original) ↔
    (∃ logical : String → Bool, (∀ name∈base, logical name=original name) ∧
      ∀ i, PesJointNfRelation names (calls i) logical) := by
  constructor
  · rintro ⟨x,hx,he⟩
    have hframe := current_pes_named_initial_energy_frame names initial base.toList x original
      (fun a b hn => by simpa using hs a b hn) (fun name hn => hx name (by simpa using hn))
    rw [←hframe] at he
    have hz := (current_pes_joint_run_zero_all names initial (List.ofFn calls) x).mp he
    exact ⟨x,hx,fun i => current_pes_joint_penalty_zero_relation names (calls i) x
      (hz (calls i) (List.mem_ofFn.mpr ⟨i,rfl⟩))⟩
  · rintro ⟨logical,hl,hr⟩
    let x := pesJointAuxSolution names calls logical
    have hx : ∀ name∈base, x name=original name := by
      intro name hn
      rw [show x name=logical name from current_pes_joint_aux_frame names calls logical reserved hf name (hb hn)]
      exact hl name hn
    refine ⟨x,hx,?_⟩
    have hz : ∀ call∈List.ofFn calls, pesJointNfPenalty names call x=0 := by
      intro call hc
      obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hc
      exact current_pes_joint_aux_zero names calls logical reserved hf hi hw hr i
    rw [(current_pes_joint_run_zero_all names initial (List.ofFn calls) x).mpr hz]
    exact current_pes_named_initial_energy_frame names initial base.toList x original
      (fun a b hn => by simpa using hs a b hn) (fun name hn => hx name (by simpa using hn))

-- A single sequential allocator trace contains both NF auxiliaries and other
-- logical labels (e.g. split equalities). Candidate strings may coincide.
theorem current_pes_joint_sequential_allocation_contract {N r m : Nat}
    (names : Fin N → String) (calls : Fin r → PesJointNfCall N)
    (used : List String) (candidates : Fin m → String)
    (auxSlot : PesJointAuxSlots calls ↪ Fin m) (reserved : Finset String)
    (ha : ∀ slot, pesJointAuxName names calls slot=pesFreshAuxLabels used candidates (auxSlot slot))
    (hr : ∀ name∈reserved, name∈used ∨
      ∃ token, pesFreshAuxLabels used candidates token=name ∧
        ∀ slot, auxSlot slot≠token) :
    Function.Injective (pesJointAuxName names calls) ∧
      ∀ slot, pesJointAuxName names calls slot∉reserved := by
  constructor
  · intro slot other he
    rw [ha slot,ha other] at he
    exact auxSlot.injective (current_pes_fresh_aux_injective used candidates he)
  · intro slot hn
    rcases hr _ hn with old | fresh
    · rw [ha slot] at old
      exact current_pes_fresh_aux_disjoint used candidates (auxSlot slot) old
    · obtain ⟨token,he,hd⟩ := fresh
      rw [ha slot] at he
      have ht := current_pes_fresh_aux_injective used candidates he
      exact hd slot ht.symm

noncomputable def pesJointPhysicalSolution {N : Nat} (names : Fin N ↪o String)
    (original : String → Bool) (x : Assignment N) (name : String) : Bool := by
  classical
  exact if h : ∃ i, names i=name then x h.choose else original name

theorem current_pes_joint_physical_lookup {N : Nat} (names : Fin N ↪o String)
    (original : String → Bool) (x : Assignment N) (i : Fin N) :
    pesJointPhysicalSolution names original x (names i)=x i := by
  classical
  have h : ∃ j, names j=names i := ⟨i,rfl⟩
  simp only [pesJointPhysicalSolution,dif_pos h]
  rw [names.injective h.choose_spec]

theorem current_pes_joint_physical_frame {N : Nat} (names : Fin N ↪o String)
    (original : String → Bool) (x : Assignment N) (base : Finset String)
    (hx : ∀ i, names i∈base → x i=original (names i)) :
    ∀ name∈base, pesJointPhysicalSolution names original x name=original name := by
  classical
  intro name hn
  by_cases h : ∃ i, names i=name
  · obtain ⟨i,rfl⟩ := h
    rw [current_pes_joint_physical_lookup]
    exact hx i hn
  · simp [pesJointPhysicalSolution,h]

theorem current_pes_joint_physical_energy {N : Nat} (names : Fin N ↪o String)
    (initial : PesNamedSparseState String) (original : String → Bool) (x : Assignment N) :
    pesNamedFiniteEnergy names initial (pesJointPhysicalSolution names original x)=
      pesSparseStateEnergy (pesNamedStatePullback names initial) x := by
  rw [current_pes_named_energy_pullback]
  simp only [current_pes_joint_physical_lookup]

theorem current_pes_joint_finite_projected_zero_set {N r : Nat} (names : Fin N ↪o String)
    (calls : Fin r → PesJointNfCall N) (initial : PesNamedSparseState String)
    (original : String → Bool) (base reserved : Finset String)
    (hb : base⊆reserved)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base)
    (hf : ∀ slot, pesJointAuxName names calls slot∉reserved)
    (hi : Function.Injective (pesJointAuxName names calls))
    (hw : ∀ i j, names ((calls i).inputs j)∈reserved) :
    (∃ x : Assignment N, (∀ i, names i∈base → x i=original (names i)) ∧
      pesSparseStateEnergy (pesNamedStatePullback names
        (pesJointNfRun names initial (List.ofFn calls))) x=
        pesNamedFiniteEnergy names initial original) ↔
    (∃ logical : Assignment N, (∀ i, names i∈base → logical i=original (names i)) ∧
      ∀ i, population ((calls i).k+1)
        (fun j => Bool.xor (logical ((calls i).inputs j)) ((calls i).flags j))%2=1) := by
  have hnamed := current_pes_joint_projected_zero_set names calls initial original base reserved hb hs hf hi hw
  constructor
  · rintro ⟨x,hx,he⟩
    have he' : pesNamedFiniteEnergy names (pesJointNfRun names initial (List.ofFn calls))
        (pesJointPhysicalSolution names original x)=pesNamedFiniteEnergy names initial original := by
      rw [current_pes_joint_physical_energy]
      exact he
    obtain ⟨logical,hl,hr⟩ := hnamed.mp ⟨pesJointPhysicalSolution names original x,
      current_pes_joint_physical_frame names original x base hx,he'⟩
    exact ⟨fun i => logical (names i),fun i hn => hl (names i) hn,hr⟩
  · rintro ⟨logical,hl,hr⟩
    have hr' : ∀ i, PesJointNfRelation names (calls i) (pesJointPhysicalSolution names original logical) := by
      intro i
      unfold PesJointNfRelation
      simp only [current_pes_joint_physical_lookup]
      exact hr i
    obtain ⟨x,hx,he⟩ := hnamed.mpr ⟨pesJointPhysicalSolution names original logical,
      current_pes_joint_physical_frame names original logical base hl,hr'⟩
    refine ⟨fun i => x (names i),fun i hn => hx (names i) hn,?_⟩
    exact he

end CryptoQUBO
