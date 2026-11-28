module
public import CryptoQUBO.CurrentPesParityLoop
public import CryptoQUBO.CurrentPesJointCallerEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesLiteralNfRows (operations : List PesLiteralCallerOperation) : List (List (Bool × String)) :=
  operations.filterMap (fun op => match op with
    | .equality _ _ _ => none
    | .nf call => some (List.ofFn (fun i => (call.flags i,call.wires i))))

theorem current_pes_literal_nf_rows (C : List (Bool × String))
    (candidates : Fin (pesProducerWidth C.length) → String) :
    pesLiteralNfRows [.nf (pesLiteralNfCall C candidates)]=[C] := by
  simp [pesLiteralNfRows,pesLiteralNfCall]

theorem current_pes_literal_nf_rows_append (first rest : List PesLiteralCallerOperation) :
    pesLiteralNfRows (first++rest)=pesLiteralNfRows first++pesLiteralNfRows rest := by
  simp [pesLiteralNfRows,List.filterMap_append]

theorem current_pes_literal_split_nf_rows (state : PesTaggedCallerState)
    (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String) :
    pesLiteralNfRows (pesLiteralLoopPair state C limit eqCandidate nfCandidate)=
      [((true,pesFreshName state.used (eqCandidate state.counter))::C.take (limit-1))] := by
  change pesLiteralNfRows [.nf (pesLiteralNfCall
    ((true,pesFreshName state.used (eqCandidate state.counter))::C.take (limit-1))
    (nfCandidate _ (state.counter+1)))]=[_]
  exact current_pes_literal_nf_rows _ _

theorem current_pes_split_nf_determines_equality (front : List (Bool × String))
    (x : String → Bool) (eqname : String)
    (h : pesCallerSignedCount ((true,eqname)::front) x%2=1) :
    x eqname=decide (pesCallerSignedCount front x%2=1) := by
  have he : pesCallerSignedCount ((true,eqname)::front) x=
      1-natBit (x eqname)+pesCallerSignedCount front x := by
    simp [pesCallerSignedCount]
  rw [he] at h
  cases hb : x eqname <;> simp [hb,natBit] at h
  · have hn : ¬pesCallerSignedCount front x%2=1 := by omega
    simp [hn]
  · have hn : pesCallerSignedCount front x%2=1 := by omega
    simp [hn]

theorem current_pes_parity_trace_rows_sound (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (x : String → Bool) (hr : ∀ row∈pesLiteralNfRows operations, pesCallerSignedCount row x%2=1) :
    pesCallerSignedCount C x%2=1 := by
  induction trace with
  | stop state C hstop =>
    apply hr C
    rw [current_pes_literal_nf_rows]
    simp
  | split state C rest hloop tail ih =>
    rw [current_pes_literal_nf_rows_append,current_pes_literal_split_nf_rows] at hr
    have hf : pesCallerSignedCount
        ((true,pesFreshName state.used (eqCandidate state.counter))::C.take (limit-1)) x%2=1 :=
      hr _ (List.mem_append.mpr (Or.inl (by simp)))
    have ht : pesCallerSignedCount (pesLiteralLoopResidual state C limit eqCandidate) x%2=1 :=
      ih (fun row hm => hr row (List.mem_append.mpr (Or.inr hm)))
    have he := current_pes_split_nf_determines_equality _ _ _ hf
    have hp := current_pes_split_equality_residual (C.take (limit-1)) (C.drop (limit-1)) x _ he
    rw [List.take_append_drop] at hp
    exact hp ▸ ht

theorem current_pes_parity_trace_rows_complete (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (original : String → Bool) (hi : ∀ p∈C, p.2∈state.used)
    (ho : pesCallerSignedCount C original%2=1) :
    ∃ x : String → Bool, (∀ name∈state.used, x name=original name) ∧
      ∀ row∈pesLiteralNfRows operations, pesCallerSignedCount row x%2=1 := by
  induction trace generalizing original with
  | stop state C hstop =>
    refine ⟨original,fun _ _ => rfl,?_⟩
    rw [current_pes_literal_nf_rows]
    intro row hr
    have he : row=C := by simpa using hr
    exact he ▸ ho
  | split state C rest hloop tail ih =>
    let candidate := eqCandidate state.counter
    let eqname := pesFreshName state.used candidate
    let pair := pesLiteralLoopPair state C limit eqCandidate nfCandidate
    let next := pesLiteralCallerRun state pair
    let mid := pesLiteralCallerStep state (.equality C limit candidate)
    let q := pesSplitEqualitySolution C limit state.used candidate original
    have hm : ∀ name∈mid.used, name∈next.used := by
      exact current_pes_literal_step_used_mono mid (.nf (pesLiteralNfCall
        ((true,eqname)::C.take (limit-1)) (nfCandidate _ (state.counter+1))))
    have he : eqname∈next.used := hm eqname (List.mem_cons_self)
    have hused : ∀ name∈state.used, name∈next.used :=
      current_pes_literal_run_used_mono state pair
    have hir : ∀ p∈pesLiteralLoopResidual state C limit eqCandidate, p.2∈next.used := by
      intro p hp
      rcases List.mem_append.mp hp with old | fresh
      · exact hused p.2 (hi p (List.mem_of_mem_drop old))
      · have heq : p=(false,eqname) := by simpa [pesLiteralLoopResidual,eqname,candidate] using fresh
        subst p;exact he
    have semantics := current_pes_split_source_row_semantics C limit state.used candidate original hi
    change pesCallerSignedCount ((true,eqname)::C.take (limit-1)) q%2=1 ∧
      pesCallerSignedCount (pesLiteralLoopResidual state C limit eqCandidate) q%2=
        pesCallerSignedCount C original%2 at semantics
    obtain ⟨x,hx,hr⟩ := ih q hir (semantics.2.trans ho)
    refine ⟨x,?_,?_⟩
    · intro name hn
      rw [hx name (hused name hn)]
      exact current_pes_split_solution_frame C limit state.used candidate original name hn
    · rw [current_pes_literal_nf_rows_append,current_pes_literal_split_nf_rows]
      intro row hrow
      rcases List.mem_append.mp hrow with first | later
      · have hroweq : row=((true,eqname)::C.take (limit-1)) := by simpa [eqname,candidate] using first
        subst row
        have hframe : pesCallerSignedCount ((true,eqname)::C.take (limit-1)) x=
            pesCallerSignedCount ((true,eqname)::C.take (limit-1)) q := by
          apply current_pes_split_signed_frame
          intro p hp
          rcases List.mem_cons.mp hp with fresh | old
          · subst p;exact hx eqname he
          · exact hx p.2 (hused p.2 (hi p (List.mem_of_mem_take old)))
        rw [hframe];exact semantics.1
      · exact hr row later

theorem current_pes_parity_trace_projected_rows (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base, name∈state.used) (hi : ∀ p∈C, p.2∈base) :
    (∃ x : String → Bool, (∀ name∈base, x name=original name) ∧
      ∀ row∈pesLiteralNfRows operations, pesCallerSignedCount row x%2=1) ↔
    pesCallerSignedCount C original%2=1 := by
  constructor
  · rintro ⟨x,hx,hr⟩
    have hs := current_pes_parity_trace_rows_sound limit eqCandidate nfCandidate trace x hr
    rw [current_pes_split_signed_frame C x original (fun p hp => hx p.2 (hi p hp))] at hs
    exact hs
  · intro ho
    obtain ⟨x,hx,hr⟩ := current_pes_parity_trace_rows_complete limit eqCandidate nfCandidate trace original
      (fun p hp => hb p.2 (hi p hp)) ho
    exact ⟨x,fun name hn => hx name (hb name hn),hr⟩

def pesJointInputRow {N : Nat} (names : Fin N → String) (call : PesJointNfCall N) :
    List (Bool × String) := List.ofFn (fun j => (call.flags j,names (call.inputs j)))

theorem current_pes_joint_input_row_count {N : Nat} (names : Fin N → String)
    (call : PesJointNfCall N) (x : String → Bool) :
    pesCallerSignedCount (pesJointInputRow names call) x=
      population (call.k+1) (fun j => Bool.xor (x (names (call.inputs j))) (call.flags j)) := by
  rw [population_sum]
  unfold pesCallerSignedCount pesJointInputRow
  rw [List.map_ofFn]
  congr 2
  funext j
  change (if call.flags j then 1-natBit (x (names (call.inputs j)))
    else natBit (x (names (call.inputs j))))=natBit (Bool.xor (x (names (call.inputs j))) (call.flags j))
  cases call.flags j <;> cases x (names (call.inputs j)) <;> rfl

theorem current_pes_parity_trace_joint_relations {N r : Nat} (names : Fin N → String)
    (calls : Fin r → PesJointNfCall N) (operations : List PesLiteralCallerOperation)
    (rows : List.ofFn (fun i => pesJointInputRow names (calls i))=pesLiteralNfRows operations)
    (x : String → Bool) :
    (∀ i, PesJointNfRelation names (calls i) x) ↔
      ∀ row∈pesLiteralNfRows operations, pesCallerSignedCount row x%2=1 := by
  rw [←rows]
  constructor
  · intro hr row hm
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hm
    rw [current_pes_joint_input_row_count]
    exact hr i
  · intro hr i
    have h := hr _ (List.mem_ofFn.mpr ⟨i,rfl⟩)
    rw [current_pes_joint_input_row_count] at h
    exact h

-- Exact typed caller-to-physical row codec and freshness remain visible premises.
-- This connects every split row, rather than assuming whole-row equivalence.
theorem current_pes_parity_trace_projected_energy {N r : Nat}
    (names : Fin N ↪o String) (calls : Fin r → PesJointNfCall N)
    (initial : PesNamedSparseState String) (original : String → Bool)
    (base reserved : Finset String) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (rows : List.ofFn (fun i => pesJointInputRow names (calls i))=pesLiteralNfRows operations)
    (hbu : ∀ name∈base, name∈state.used) (hci : ∀ p∈C, p.2∈base)
    (hb : base⊆reserved)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base)
    (hf : ∀ slot, pesJointAuxName names calls slot∉reserved)
    (hi : Function.Injective (pesJointAuxName names calls))
    (hw : ∀ i j, names ((calls i).inputs j)∈reserved) :
    (∃ x : String → Bool, (∀ name∈base, x name=original name) ∧
      pesNamedFiniteEnergy names (pesJointNfRun names initial (List.ofFn calls)) x=
        pesNamedFiniteEnergy names initial original) ↔
      pesCallerSignedCount C original%2=1 := by
  rw [current_pes_joint_projected_zero_set names calls initial original base reserved hb hs hf hi hw]
  have hrows : (∃ x : String → Bool, (∀ name∈base, x name=original name) ∧
      ∀ i, PesJointNfRelation names (calls i) x) ↔
      (∃ x : String → Bool, (∀ name∈base, x name=original name) ∧
        ∀ row∈pesLiteralNfRows operations, pesCallerSignedCount row x%2=1) := by
    simp_rw [current_pes_parity_trace_joint_relations names calls operations rows]
  rw [hrows]
  exact current_pes_parity_trace_projected_rows limit eqCandidate nfCandidate trace original base hbu hci

theorem current_pes_parity_trace_finite_projected_energy {N r : Nat}
    (names : Fin N ↪o String) (calls : Fin r → PesJointNfCall N)
    (initial : PesNamedSparseState String) (original : String → Bool)
    (base reserved : Finset String) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (rows : List.ofFn (fun i => pesJointInputRow names (calls i))=pesLiteralNfRows operations)
    (hbu : ∀ name∈base, name∈state.used) (hci : ∀ p∈C, p.2∈base)
    (hb : base⊆reserved)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base)
    (hf : ∀ slot, pesJointAuxName names calls slot∉reserved)
    (hi : Function.Injective (pesJointAuxName names calls))
    (hw : ∀ i j, names ((calls i).inputs j)∈reserved) :
    (∃ x : Assignment N, (∀ i, names i∈base → x i=original (names i)) ∧
      pesSparseStateEnergy (pesNamedStatePullback names
        (pesJointNfRun names initial (List.ofFn calls))) x=
        pesNamedFiniteEnergy names initial original) ↔
      pesCallerSignedCount C original%2=1 := by
  rw [current_pes_joint_finite_projected_zero_set names calls initial original base reserved hb hs hf hi hw]
  constructor
  · rintro ⟨logical,hl,hr⟩
    let x := pesJointPhysicalSolution names original logical
    have hrel : ∀ i, PesJointNfRelation names (calls i) x := by
      intro i
      unfold PesJointNfRelation
      simp only [x,current_pes_joint_physical_lookup]
      exact hr i
    have hrows := (current_pes_parity_trace_joint_relations names calls operations rows x).mp hrel
    exact (current_pes_parity_trace_projected_rows limit eqCandidate nfCandidate trace original base hbu hci).mp
      ⟨x,current_pes_joint_physical_frame names original logical base hl,hrows⟩
  · intro ho
    obtain ⟨x,hx,hrows⟩ := (current_pes_parity_trace_projected_rows limit eqCandidate nfCandidate trace original base hbu hci).mpr ho
    have hr := (current_pes_parity_trace_joint_relations names calls operations rows x).mpr hrows
    exact ⟨fun i => x (names i),fun i hn => hx (names i) hn,hr⟩

end CryptoQUBO
