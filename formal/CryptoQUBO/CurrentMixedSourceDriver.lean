module
public import CryptoQUBO.CurrentMixedPreludeEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def MixedSourceMap : Type := Sum (Bool × List String × String)
  (Σ n : Nat,Σ m : Nat,(Fin n → String) × (Fin m → Nat) × Quadratic (n+m) × (Assignment n → Prop))

def mixedSourceFunctionCandidates {m : Nat} (state : PesTaggedCallerState) (j : Fin m) : String :=
  "a"++toString (state.counter+(j.val : Int))

def mixedSourceWires : MixedSourceMap → List String
  | .inl map => (cnfPreludeSourceRow map.1 map.2.1 map.2.2).map Prod.snd
  | .inr ⟨_,_,inputs,_,_,_⟩ => List.ofFn inputs

def MixedSourceProvider : MixedSourceMap → Prop
  | .inl _ => True
  | .inr ⟨_,_,_,codes,q,relation⟩ => IlpFunctionProvider q codes relation

def MixedSourceSatisfied (x : String → Bool) : MixedSourceMap → Prop
  | .inl map => pesCallerSignedCount (cnfPreludeSourceRow map.1 map.2.1 map.2.2) x%2=1
  | .inr ⟨_,_,inputs,_,_,relation⟩ => relation (x ∘ inputs)

def mixedSourceBlockOperations (limit : Option Nat) (state : PesTaggedCallerState) :
    MixedSourceMap → Option (List MixedPreludeOperation)
  | .inl map => (cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows [map])).map (List.map Sum.inl)
  | .inr ⟨n,m,inputs,codes,q,_⟩ => some [.inr ⟨n,m,inputs,codes,mixedSourceFunctionCandidates state,q⟩]

def mixedSourceOperations (limit : Option Nat) (state : PesTaggedCallerState) :
    List MixedSourceMap → Option (List MixedPreludeOperation)
  | [] => some []
  | map::maps => (mixedSourceBlockOperations limit state map).bind (fun first =>
      (mixedSourceOperations limit (mixedPreludeCallerRun state first) maps).map (fun rest => first++rest))

theorem current_mixed_source_block_total (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (state : PesTaggedCallerState) (map : MixedSourceMap) :
    ∃ operations,mixedSourceBlockOperations limit state map=some operations := by
  rcases map with map | ⟨n,m,inputs,codes,q,relation⟩
  · obtain ⟨operations,he⟩ := current_cnf_prelude_source_family_total limit hl state (cnfPreludeSourceRows [map])
    exact ⟨operations.map Sum.inl,by simp only [mixedSourceBlockOperations,he,Option.map_some]⟩
  · exact ⟨_,rfl⟩

theorem current_mixed_source_total (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (state : PesTaggedCallerState) (maps : List MixedSourceMap) :
    ∃ operations,mixedSourceOperations limit state maps=some operations := by
  induction maps generalizing state with
  | nil => exact ⟨[],rfl⟩
  | cons map maps ih =>
    obtain ⟨first,hf⟩ := current_mixed_source_block_total limit hl state map
    obtain ⟨rest,hr⟩ := ih (mixedPreludeCallerRun state first)
    exact ⟨first++rest,by simp only [mixedSourceOperations,hf,Option.bind_some,hr,Option.map_some]⟩

theorem current_mixed_source_satisfied_frame (map : MixedSourceMap) (x original : String → Bool)
    (hx : ∀ name∈mixedSourceWires map,x name=original name) :
    MixedSourceSatisfied x map ↔ MixedSourceSatisfied original map := by
  rcases map with map | ⟨n,m,inputs,codes,q,relation⟩
  · change _%2=1 ↔ _%2=1
    rw [current_pes_split_signed_frame _ x original (fun p hp => hx p.2 (List.mem_map.mpr ⟨p,hp,rfl⟩))]
  · have he : x ∘ inputs=original ∘ inputs := funext (fun i => hx _ (List.mem_ofFn.mpr ⟨i,rfl⟩))
    change relation (x ∘ inputs) ↔ relation (original ∘ inputs)
    rw [he]

end CryptoQUBO
