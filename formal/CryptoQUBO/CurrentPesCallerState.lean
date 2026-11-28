module
public import CryptoQUBO.BatchCurrentPesFirstZero
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesCallerAuxName (offset : Int) (i : Nat) : String := "a" ++ toString (offset+(i : Int))
def pesCallerAuxNames (offset : Int) (m : Nat) : List String :=
  (List.range m).map (pesCallerAuxName offset)

structure PesCallerCountMetadata where
  literals : List (Bool × String)
  tag : Nat
  counts : Finset Nat

def pesCallerMetadataStep {α : Type} {m : Nat} (C : List (Bool × String)) (covers : Fin m → Finset Nat)
    (offset : Int) (state : String → Option (Sum α PesCallerCountMetadata)) (i : Nat) :
    String → Option (Sum α PesCallerCountMetadata) :=
  if hi : i<m then Function.update state (pesCallerAuxName offset i) (some (.inr ⟨C,1,covers ⟨i,hi⟩⟩))
  else state

def pesCallerMetadataPrefix {α : Type} {m : Nat} (C : List (Bool × String)) (covers : Fin m → Finset Nat)
    (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata)) : Nat →
    (String → Option (Sum α PesCallerCountMetadata))
  | 0 => initial
  | i+1 => pesCallerMetadataStep C covers offset (pesCallerMetadataPrefix C covers offset initial i) i

def pesCallerMetadata {α : Type} {m : Nat} (C : List (Bool × String)) (covers : Fin m → Finset Nat)
    (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata)) :
    String → Option (Sum α PesCallerCountMetadata) :=
  (List.range m).foldl (pesCallerMetadataStep C covers offset) initial

theorem current_pes_caller_names_length (offset : Int) (m : Nat) :
    (pesCallerAuxNames offset m).length=m := by simp [pesCallerAuxNames]

theorem current_pes_caller_name_lookup (offset : Int) (m i : Nat) (hi : i<m) :
    (pesCallerAuxNames offset m)[i]?=some ("a" ++ toString (offset+(i : Int))) := by
  simp [pesCallerAuxNames,pesCallerAuxName,hi]

theorem current_pes_caller_metadata_prefix_fold {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata)) (k : Nat) :
    pesCallerMetadataPrefix C covers offset initial k=
      (List.range k).foldl (pesCallerMetadataStep C covers offset) initial := by
  induction k with
  | zero => rfl
  | succ k ih => rw [pesCallerMetadataPrefix,ih,List.range_succ,List.foldl_append]; rfl

theorem current_pes_caller_metadata_literal {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata)) :
    pesCallerMetadata C covers offset initial=pesCallerMetadataPrefix C covers offset initial m := by
  rw [pesCallerMetadata,current_pes_caller_metadata_prefix_fold]

theorem current_pes_caller_metadata_write_lookup {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (offset : Int) (state : String → Option (Sum α PesCallerCountMetadata))
    (i : Nat) (hi : i<m) :
    pesCallerMetadataStep C covers offset state i (pesCallerAuxName offset i)=some (.inr ⟨C,1,covers ⟨i,hi⟩⟩) := by
  simp [pesCallerMetadataStep,hi]

theorem current_pes_caller_metadata_preserves_other {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata))
    (key : String) (hkey : key∉pesCallerAuxNames offset m) :
    pesCallerMetadata C covers offset initial key=initial key := by
  have hp : ∀ k, k≤m → pesCallerMetadataPrefix C covers offset initial k key=initial key := by
    intro k; induction k with
    | zero => intro _; rfl
    | succ k ih =>
      intro hk
      have hkm : k<m := by omega
      have he : key≠pesCallerAuxName offset k := by
        intro he; apply hkey
        simp only [pesCallerAuxNames,List.mem_map]
        exact ⟨k,List.mem_range.mpr hkm,he.symm⟩
      simp [pesCallerMetadataPrefix,pesCallerMetadataStep,hkm,he,ih (by omega)]
  rw [current_pes_caller_metadata_literal];exact hp m (by omega)

theorem current_pes_caller_zero_width_metadata {α : Type} (C : List (Bool × String))
    (covers : Fin 0 → Finset Nat) (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata)) :
    pesCallerMetadata C covers offset initial=initial ∧ pesCallerAuxNames offset 0=[] := by
  simp [pesCallerMetadata,pesCallerAuxNames]

def pesCallerOutputRow {k : Nat} (isXor : Bool) (inputs : Assignment k) (output : Bool) : Assignment (k+1) :=
  fun i=>if hi : i.val<k then inputs ⟨i.val,hi⟩ else Bool.xor output isXor

def pesCallerOutputFlags (k : Nat) (isXor : Bool) : Assignment (k+1) :=
  fun i=>if i.val<k then false else isXor

def pesCallerOutputWires {k N : Nat} (inputs : Fin k → Fin N) (output : Fin N) : Fin (k+1) → Fin N :=
  fun i=>if hi : i.val<k then inputs ⟨i.val,hi⟩ else output

def pesCallerOutputRelation {k : Nat} (isXor : Bool) (inputs : Assignment k) (output : Bool) : Prop :=
  output=if isXor then parity k inputs else !(parity k inputs)

instance {k : Nat} (isXor : Bool) (inputs : Assignment k) (output : Bool) :
    Decidable (pesCallerOutputRelation isXor inputs output) := by
  unfold pesCallerOutputRelation; infer_instance

theorem current_pes_caller_output_literal {k N : Nat} (isXor : Bool)
    (inputs : Fin k → Fin N) (output : Fin N) :
    List.ofFn (fun i=>(pesCallerOutputFlags k isXor i,pesCallerOutputWires inputs output i))=
      (List.ofFn (fun j=>(false,inputs j)))++[(isXor,output)] := by
  rw [List.ofFn_succ_last]
  simp [pesCallerOutputFlags,pesCallerOutputWires]

theorem current_pes_caller_output_signed_row {k N : Nat} (isXor : Bool)
    (inputs : Fin k → Fin N) (output : Fin N) (x : Assignment N) :
    (fun i=>Bool.xor (x (pesCallerOutputWires inputs output i)) (pesCallerOutputFlags k isXor i))=
      pesCallerOutputRow isXor (fun j=>x (inputs j)) (x output) := by
  funext i
  by_cases hi : i.val<k <;> simp [pesCallerOutputWires,pesCallerOutputFlags,pesCallerOutputRow,hi]

theorem current_pes_caller_output_population {k : Nat} (isXor : Bool)
    (inputs : Assignment k) (output : Bool) :
    population (k+1) (pesCallerOutputRow isXor inputs output)=
      population k inputs+natBit (Bool.xor output isXor) := by
  rw [population_sum,List.ofFn_succ_last,List.sum_append,population_sum]
  simp [pesCallerOutputRow]

theorem current_pes_caller_output_odd_iff {k : Nat} (isXor : Bool)
    (inputs : Assignment k) (output : Bool) :
    population (k+1) (pesCallerOutputRow isXor inputs output)%2=1 ↔
      pesCallerOutputRelation isXor inputs output := by
  rw [current_pes_caller_output_population]
  have hm:=population_mod_two k inputs
  cases isXor <;> cases output <;> cases hp : parity k inputs <;>
    simp [pesCallerOutputRelation,hp,natBit] at hm ⊢ <;> omega

theorem current_pes_caller_output_unit_cost {k : Nat} (isXor : Bool) :
    RealizesCost
      (fun (v : Assignment k × Bool) (s : Assignment (pesProducerWidth (k+1)))=>
        pesProducerActualEnergy (k+1) (population (k+1) (pesCallerOutputRow isXor v.1 v.2)) s)
      (fun v=>if pesCallerOutputRelation isXor v.1 v.2 then 0 else 1) := by
  have h:=current_pes_actual_scalar_unit_cost (k+1) (by omega)
  refine ⟨?_,?_⟩
  · intro v s
    let p : Fin ((k+1)+1):=⟨population (k+1) (pesCallerOutputRow isXor v.1 v.2),by
      have hb:=population_bound (k+1) (pesCallerOutputRow isXor v.1 v.2);omega⟩
    have hl:=h.lower_bound p s
    simpa [p,current_pes_caller_output_odd_iff] using hl
  · intro v
    let p : Fin ((k+1)+1):=⟨population (k+1) (pesCallerOutputRow isXor v.1 v.2),by
      have hb:=population_bound (k+1) (pesCallerOutputRow isXor v.1 v.2);omega⟩
    obtain ⟨s,hs⟩:=h.attained p
    exact ⟨s,by simpa [p,current_pes_caller_output_odd_iff] using hs⟩

theorem current_pes_caller_output_zero_set {k : Nat} (isXor : Bool)
    (inputs : Assignment k) (output : Bool) :
    (∃ s, pesProducerActualEnergy (k+1) (population (k+1) (pesCallerOutputRow isXor inputs output)) s=0) ↔
      pesCallerOutputRelation isXor inputs output := by
  have h:=current_pes_caller_output_unit_cost (k:=k) isXor
  constructor
  · rintro ⟨s,hs⟩
    have hl:=h.lower_bound (inputs,output) s
    by_contra hn
    simp [hn,hs] at hl
  · intro hr
    obtain ⟨s,hs⟩:=h.attained (inputs,output)
    exact ⟨s,by simpa [hr] using hs⟩

theorem current_pes_caller_sparse_output_increment {k N : Nat} (isXor : Bool)
    (inputs : Fin k → Fin N) (output : Fin N)
    (aux : Fin (pesProducerWidth (k+1)) → Fin N)
    (initial : PesSparseState N) (x : Assignment N) :
    pesSparseStateEnergy (pesSparseEmit initial (pesEmissionTerms (pesProducerActualCoefficients (k+1))
      (pesCallerOutputFlags k isXor) (pesCallerOutputWires inputs output) aux)) x=
      pesSparseStateEnergy initial x+
        ((population (k+1) (pesCallerOutputRow isXor (fun j=>x (inputs j)) (x output)) : Int)-
          pesProducerHighOdd (k+1)+2*(pesProducerRegisterValue (pesProducerWidth (k+1))
            (pesProducerCap (k+1)) (fun j=>x (aux j)) : Nat))^2 := by
  rw [current_pes_sparse_emit_energy,current_pes_actual_signed_emission_square (by omega),
      current_pes_caller_output_signed_row]

theorem current_pes_caller_zero_input_relation (isXor output : Bool) :
    pesCallerOutputRelation (k:=0) isXor (fun i=>Fin.elim0 i) output ↔ output=(!isXor) := by
  cases isXor <;> simp [pesCallerOutputRelation,parity]

def pesCallerCounterAfter (offset : Int) (m : Nat) : Int := offset+(m : Int)

theorem current_pes_caller_counter_literal (offset : Int) (m : Nat) :
    pesCallerCounterAfter offset m=offset+((pesCallerAuxNames offset m).length : Int) := by
  rw [current_pes_caller_names_length];rfl

theorem current_pes_caller_counter_monotone (offset : Int) (m : Nat) :
    offset≤pesCallerCounterAfter offset m := by
  unfold pesCallerCounterAfter;omega

theorem current_pes_caller_name_offset_shift (offset : Int) (i k : Nat) :
    pesCallerAuxName offset (i+k)=pesCallerAuxName (offset+(i : Int)) k := by
  simp [pesCallerAuxName,Int.add_assoc]

end CryptoQUBO
