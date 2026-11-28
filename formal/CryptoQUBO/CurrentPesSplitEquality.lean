module
public import CryptoQUBO.CurrentPesCallerReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Membership form of Python set(range(1,limit,2)); no upper endpoint included.
def pesSplitOddCounts (limit : Nat) : Finset Nat :=
  (Finset.range limit).filter (fun p => p%2=1)


def pesSplitEqualityPayload (C : List (Bool × String)) (limit : Nat) : PesTaggedMetadata :=
  ⟨1,[],0,C.take (limit-1),pesSplitOddCounts limit⟩

theorem current_pes_split_odd_counts (limit p : Nat) :
    p∈pesSplitOddCounts limit ↔ 1≤p ∧ p<limit ∧ p%2=1 := by
  simp only [pesSplitOddCounts,Finset.mem_filter,Finset.mem_range]
  omega

theorem current_pes_split_python_odd_range (limit : Nat) :
    (Finset.range (limit/2)).image (fun i => 1+2*i)=pesSplitOddCounts limit := by
  ext p
  rw [Finset.mem_image,current_pes_split_odd_counts]
  constructor
  · rintro ⟨i,hi,rfl⟩
    have hb := Finset.mem_range.mp hi
    omega
  · rintro ⟨hp,hb,ho⟩
    refine ⟨p/2,Finset.mem_range.mpr (by omega),?_⟩
    omega

theorem current_pes_split_signed_bound (C : List (Bool × String)) (sol : String → Bool) :
    pesCallerSignedCount C sol≤C.length := by
  induction C with
  | nil => simp [pesCallerSignedCount]
  | cons p rest ih =>
    have hb : (if p.1 then 1-natBit (sol p.2) else natBit (sol p.2))≤1 := by
      cases p.1 <;> cases sol p.2 <;> decide
    change (if p.1 then 1-natBit (sol p.2) else natBit (sol p.2))+pesCallerSignedCount rest sol≤rest.length+1
    omega

theorem current_pes_split_payload_value (C : List (Bool × String)) (limit : Nat)
    (sol : String → Bool) (hl : 1≤limit) :
    pesTaggedValue (pesSplitEqualityPayload C limit) sol=
      some (decide (pesCallerSignedCount (C.take (limit-1)) sol%2=1)) := by
  have hb := current_pes_split_signed_bound (C.take (limit-1)) sol
  have hn : (C.take (limit-1)).length≤limit-1 := by simp [List.length_take]
  have hc : pesCallerSignedCount (C.take (limit-1)) sol<limit := by omega
  simp [pesTaggedValue,pesSplitEqualityPayload,pesCallerCountReconstruct,
    pesSplitOddCounts,hc]

theorem current_pes_split_signed_append (front tail : List (Bool × String))
    (sol : String → Bool) :
    pesCallerSignedCount (front++tail) sol=
      pesCallerSignedCount front sol+pesCallerSignedCount tail sol := by
  simp [pesCallerSignedCount,List.map_append,List.sum_append]

theorem current_pes_split_signed_frame (C : List (Bool × String))
    (sol other : String → Bool) (h : ∀ p∈C, sol p.2=other p.2) :
    pesCallerSignedCount C sol=pesCallerSignedCount C other := by
  unfold pesCallerSignedCount
  congr 1
  apply List.map_congr_left
  intro p hp
  rw [h p hp]

theorem current_pes_split_equality_nf_odd (front : List (Bool × String))
    (sol : String → Bool) (eqname : String)
    (he : sol eqname=decide (pesCallerSignedCount front sol%2=1)) :
    pesCallerSignedCount ((true,eqname)::front) sol%2=1 := by
  have hd : pesCallerSignedCount ((true,eqname)::front) sol=
      1-natBit (sol eqname)+pesCallerSignedCount front sol := by
    simp [pesCallerSignedCount]
  rw [hd,he]
  by_cases ho : pesCallerSignedCount front sol%2=1 <;> simp [ho,natBit] <;> omega

theorem current_pes_split_equality_residual (front tail : List (Bool × String))
    (sol : String → Bool) (eqname : String)
    (he : sol eqname=decide (pesCallerSignedCount front sol%2=1)) :
    pesCallerSignedCount (tail++[(false,eqname)]) sol%2=
      pesCallerSignedCount (front++tail) sol%2 := by
  rw [current_pes_split_signed_append,current_pes_split_signed_append]
  have hd : pesCallerSignedCount [(false,eqname)] sol=natBit (sol eqname) := by
    simp [pesCallerSignedCount]
  rw [hd,he]
  by_cases ho : pesCallerSignedCount front sol%2=1 <;> simp [ho,natBit] <;> omega

noncomputable def pesSplitEqualitySolution (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (sol : String → Bool) : String → Bool :=
  Function.update sol (pesFreshName used candidate)
    (decide (pesCallerSignedCount (C.take (limit-1)) sol%2=1))

theorem current_pes_split_solution_frame (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (sol : String → Bool)
    (name : String) (hn : name∈used) :
    pesSplitEqualitySolution C limit used candidate sol name=sol name := by
  have he : name≠pesFreshName used candidate := by
    intro he;exact current_pes_fresh_unused used candidate (he ▸ hn)
  simp [pesSplitEqualitySolution,he]

theorem current_pes_split_solution_prefix (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (sol : String → Bool)
    (hr : ∀ p∈C, p.2∈used) :
    pesCallerSignedCount (C.take (limit-1)) (pesSplitEqualitySolution C limit used candidate sol)=
      pesCallerSignedCount (C.take (limit-1)) sol := by
  apply current_pes_split_signed_frame
  intro p hp
  exact current_pes_split_solution_frame C limit used candidate sol p.2
    (hr p (List.mem_of_mem_take hp))

theorem current_pes_split_source_row_semantics (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (sol : String → Bool)
    (hr : ∀ p∈C, p.2∈used) :
    let eqname := pesFreshName used candidate
    let next := pesSplitEqualitySolution C limit used candidate sol
    pesCallerSignedCount ((true,eqname)::C.take (limit-1)) next%2=1 ∧
      pesCallerSignedCount (C.drop (limit-1)++[(false,eqname)]) next%2=
        pesCallerSignedCount C sol%2 := by
  dsimp only
  have he : pesSplitEqualitySolution C limit used candidate sol (pesFreshName used candidate)=
      decide (pesCallerSignedCount (C.take (limit-1))
        (pesSplitEqualitySolution C limit used candidate sol)%2=1) := by
    rw [current_pes_split_solution_prefix C limit used candidate sol hr]
    simp [pesSplitEqualitySolution]
  refine ⟨current_pes_split_equality_nf_odd _ _ _ he,?_⟩
  rw [current_pes_split_equality_residual _ _ _ _ he,List.take_append_drop]
  congr 1
  exact current_pes_split_signed_frame C _ sol (fun p hp =>
    current_pes_split_solution_frame C limit used candidate sol p.2 (hr p hp))

def pesSplitEqualityDictionary (state : PesOrderedTaggedDictionary)
    (C : List (Bool × String)) (limit : Nat) (used : List String)
    (candidate : String) : PesOrderedTaggedDictionary :=
  pesOrderedTaggedInsert state (pesFreshName used candidate) (pesSplitEqualityPayload C limit)

theorem current_pes_split_dictionary_ready (state : PesOrderedTaggedDictionary)
    (C : List (Bool × String)) (limit : Nat) (seeds used : List String)
    (candidate : String) (h : PesTaggedReady state seeds used)
    (hi : ∀ p∈C.take (limit-1), p.2∈pesTaggedAvailableNames state.values state.keys seeds) :
    PesTaggedReady (pesSplitEqualityDictionary state C limit used candidate) seeds
      (pesFreshName used candidate::used) := by
  let eqname := pesFreshName used candidate
  let next := pesSplitEqualityDictionary state C limit used candidate
  have hf := current_pes_fresh_unused used candidate
  have hk : eqname∉state.keys := fun hm => hf (h.keysReserved _ hm)
  have hs : ∀ name∈seeds, name≠eqname := by
    intro name hn he
    have hu : eqname∈used := he ▸ h.seedsReserved name hn
    exact hf hu
  have hnkeys : next.keys=state.keys++[eqname] :=
    current_pes_tagged_insert_fresh_keys state eqname _ hk
  have hm : ∀ key∈state.keys, next.values key=state.values key := by
    intro key hkey
    apply current_pes_tagged_insert_frame state eqname key _
    intro he
    have hu : eqname∈used := he ▸ h.keysReserved key hkey
    exact hf hu
  constructor
  · rw [hnkeys,List.nodup_append]
    refine ⟨h.distinct,by simp,?_⟩
    intro key hkey other hother he
    have ho : other=eqname := by simpa using hother
    exact hk (ho ▸ he ▸ hkey)
  · intro name hn
    rw [hnkeys]
    simp only [List.mem_append,List.mem_singleton,not_or]
    exact ⟨h.seedDisjoint name hn,hs name hn⟩
  · rw [hnkeys,current_pes_tagged_order_append]
    refine ⟨(current_pes_tagged_order_metadata_congr next.values state.values state.keys seeds hm).mpr h.ordered,?_⟩
    rw [current_pes_tagged_available_names_congr next.values state.values state.keys seeds hm]
    refine ⟨pesSplitEqualityPayload C limit,current_pes_tagged_insert_lookup state eqname _,?_,by trivial⟩
    intro name hn
    have hn' : name∈(C.take (limit-1)).map Prod.snd := by
      simpa [pesTaggedDependencies,pesSplitEqualityPayload] using hn
    obtain ⟨p,hp,rfl⟩ := List.mem_map.mp hn'
    exact hi p hp
  · intro name hn
    exact List.mem_cons.mpr (Or.inr (h.seedsReserved name hn))
  · intro name hn
    rw [hnkeys] at hn
    rcases List.mem_append.mp hn with old | fresh
    · exact List.mem_cons.mpr (Or.inr (h.keysReserved name old))
    · exact List.mem_cons.mpr (Or.inl (by simpa using fresh))

theorem current_pes_split_solution_metadata (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (sol : String → Bool)
    (hl : 1≤limit) (hr : ∀ p∈C, p.2∈used) :
    some (pesSplitEqualitySolution C limit used candidate sol (pesFreshName used candidate))=
      pesTaggedValue (pesSplitEqualityPayload C limit)
        (pesSplitEqualitySolution C limit used candidate sol) := by
  rw [current_pes_split_payload_value C limit _ hl,
    current_pes_split_solution_prefix C limit used candidate sol hr]
  simp [pesSplitEqualitySolution]

end CryptoQUBO
