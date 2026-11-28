module
public import CryptoQUBO.CurrentPesCallerReconstruction
public import CryptoQUBO.CurrentPesFreshNamesDraft
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesFreshMetadataStep {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String)
    (state : String → Option (Sum α PesCallerCountMetadata)) (i : Nat) :
    String → Option (Sum α PesCallerCountMetadata) :=
  if hi : i<m then Function.update state (names ⟨i,hi⟩) (some (.inr ⟨C,1,covers ⟨i,hi⟩⟩)) else state

def pesFreshMetadataPrefix {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String)
    (initial : String → Option (Sum α PesCallerCountMetadata)) : Nat →
    (String → Option (Sum α PesCallerCountMetadata))
  | 0 => initial
  | k+1 => pesFreshMetadataStep C covers names (pesFreshMetadataPrefix C covers names initial k) k

def pesFreshMetadata {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String)
    (initial : String → Option (Sum α PesCallerCountMetadata)) :
    String → Option (Sum α PesCallerCountMetadata) :=
  (List.range m).foldl (pesFreshMetadataStep C covers names) initial

theorem current_pes_fresh_metadata_prefix_fold {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String)
    (initial : String → Option (Sum α PesCallerCountMetadata)) (k : Nat) :
    pesFreshMetadataPrefix C covers names initial k =
      (List.range k).foldl (pesFreshMetadataStep C covers names) initial := by
  induction k with
  | zero => rfl
  | succ k ih => rw [pesFreshMetadataPrefix,ih,List.range_succ,List.foldl_append]; rfl

theorem current_pes_fresh_metadata_literal {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String)
    (initial : String → Option (Sum α PesCallerCountMetadata)) :
    pesFreshMetadata C covers names initial = pesFreshMetadataPrefix C covers names initial m := by
  rw [pesFreshMetadata,current_pes_fresh_metadata_prefix_fold]

theorem current_pes_fresh_metadata_prefix_lookup {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String) (hi : Function.Injective names)
    (initial : String → Option (Sum α PesCallerCountMetadata)) (k : Nat) (hk : k≤m)
    (j : Fin m) (hj : j.val<k) :
    pesFreshMetadataPrefix C covers names initial k (names j) = some (.inr ⟨C,1,covers j⟩) := by
  induction k with
  | zero => omega
  | succ k ih =>
    have hkm : k<m := by omega
    by_cases he : j.val=k
    · have heq : j=⟨k,hkm⟩ := Fin.ext he
      simp [pesFreshMetadataPrefix,pesFreshMetadataStep,hkm,heq]
    · have hn : names j ≠ names ⟨k,hkm⟩ := by intro h; have h' : j.val=k := congrArg Fin.val (hi h); exact he h'
      simp [pesFreshMetadataPrefix,pesFreshMetadataStep,hkm,hn,ih (by omega) (by omega)]

theorem current_pes_fresh_metadata_lookup {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String) (hi : Function.Injective names)
    (initial : String → Option (Sum α PesCallerCountMetadata)) (j : Fin m) :
    pesFreshMetadata C covers names initial (names j) = some (.inr ⟨C,1,covers j⟩) := by
  rw [current_pes_fresh_metadata_literal]
  exact current_pes_fresh_metadata_prefix_lookup C covers names hi initial m (Nat.le_refl _) j j.isLt

theorem current_pes_fresh_metadata_frame {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String)
    (initial : String → Option (Sum α PesCallerCountMetadata)) (key : String)
    (hkey : ∀ j, key ≠ names j) : pesFreshMetadata C covers names initial key = initial key := by
  have he : ∀ k, k≤m → pesFreshMetadataPrefix C covers names initial k key = initial key := by
    intro k; induction k with
    | zero => intro _; rfl
    | succ k ih =>
      intro hk
      have hkm : k<m := by omega
      simp [pesFreshMetadataPrefix,pesFreshMetadataStep,hkm,hkey,ih (by omega)]
  rw [current_pes_fresh_metadata_literal];exact he m (Nat.le_refl _)

theorem current_pes_fresh_metadata_reserved_frame {α : Type} {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (used : List String) (candidates : Fin m → String)
    (initial : String → Option (Sum α PesCallerCountMetadata)) (key : String) (hk : key ∈ used) :
    pesFreshMetadata C covers (pesFreshAuxLabels used candidates) initial key = initial key := by
  apply current_pes_fresh_metadata_frame
  intro j he
  exact current_pes_fresh_aux_disjoint used candidates j (he ▸ hk)

theorem current_pes_fresh_metadata_allocated_lookup {α : Type} {m : Nat}
    (C : List (Bool × String)) (covers : Fin m → Finset Nat)
    (used : List String) (candidates : Fin m → String)
    (initial : String → Option (Sum α PesCallerCountMetadata)) (j : Fin m) :
    pesFreshMetadata C covers (pesFreshAuxLabels used candidates) initial (pesFreshAuxLabels used candidates j) =
      some (.inr ⟨C,1,covers j⟩) := by
  exact current_pes_fresh_metadata_lookup C covers _ (current_pes_fresh_aux_injective used candidates) initial j

theorem current_pes_fresh_metadata_zero_width {α : Type} (C : List (Bool × String))
    (covers : Fin 0 → Finset Nat) (names : Fin 0 → String)
    (initial : String → Option (Sum α PesCallerCountMetadata)) :
    pesFreshMetadata C covers names initial = initial := by simp [pesFreshMetadata]

noncomputable def pesFreshReconstructionExtension {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) : String → Bool :=
  pesFreshNamedExtend used candidates original
    (fun j => pesCallerCountReconstruct ⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩ original)

theorem current_pes_fresh_reconstruction_preserves_used {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (name : String) (hn : name ∈ used) :
    pesFreshReconstructionExtension used candidates flags wires original name = original name := by
  exact current_pes_fresh_named_extend_used used candidates original _ name hn

theorem current_pes_fresh_reconstruction_aux {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (j : Fin (pesProducerWidth n)) :
    pesFreshReconstructionExtension used candidates flags wires original (pesFreshAuxLabels used candidates j) =
      pesCallerCountReconstruct ⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩ original := by
  exact current_pes_fresh_named_extend_aux used candidates original _ j

theorem current_pes_fresh_reconstruction_signed_zero {n : Nat} (hn : 1≤n) (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i ∈ used)
    (ho : population n (fun i => Bool.xor (original (wires i)) (flags i))%2=1) :
    let x := pesFreshReconstructionExtension used candidates flags wires original
    pesProducerActualEnergy n (population n (fun i => Bool.xor (x (wires i)) (flags i)))
      (fun j => x (pesFreshAuxLabels used candidates j)) = 0 := by
  dsimp only
  simp_rw [current_pes_fresh_reconstruction_preserves_used used candidates flags wires original _ (hw _),
    current_pes_fresh_reconstruction_aux]
  exact current_pes_reconstruction_zero_root hn flags wires original ho


theorem current_pes_fresh_reconstruction_metadata_consistent {α : Type} {n : Nat}
    (used : List String) (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i ∈ used)
    (initial : String → Option (Sum α PesCallerCountMetadata)) (j : Fin (pesProducerWidth n)) :
    let C := List.ofFn (fun i => (flags i,wires i))
    let metadata := pesFreshMetadata C (pesProducerReturnedSet n) (pesFreshAuxLabels used candidates) initial
    let x := pesFreshReconstructionExtension used candidates flags wires original
    ∃ value, metadata (pesFreshAuxLabels used candidates j) = some (.inr value) ∧
      pesCallerCountReconstruct value x = x (pesFreshAuxLabels used candidates j) := by
  dsimp only
  refine ⟨⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩,
    current_pes_fresh_metadata_allocated_lookup _ _ used candidates initial j,?_⟩
  rw [current_pes_fresh_reconstruction_aux]
  rw [current_pes_reconstruction_cover_population,current_pes_reconstruction_cover_population]
  simp_rw [current_pes_fresh_reconstruction_preserves_used used candidates flags wires original _ (hw _)]

theorem current_pes_fresh_signed_projected_zero_set {n : Nat} (hn : 1≤n) (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i ∈ used) :
    (∃ x : String → Bool, (∀ name ∈ used, x name = original name) ∧
      pesProducerActualEnergy n (population n (fun i => Bool.xor (x (wires i)) (flags i)))
        (fun j => x (pesFreshAuxLabels used candidates j)) = 0) ↔
      population n (fun i => Bool.xor (original (wires i)) (flags i))%2=1 := by
  constructor
  · rintro ⟨x,hx,hz⟩
    have he : (fun i => Bool.xor (x (wires i)) (flags i)) =
        (fun i => Bool.xor (original (wires i)) (flags i)) := by
      funext i; rw [hx _ (hw i)]
    rw [he] at hz
    by_contra ho
    have hp : population n (fun i => Bool.xor (original (wires i)) (flags i))%2=0 := by omega
    have hs := current_pes_actual_even_separation n _ hn hp (fun j => x (pesFreshAuxLabels used candidates j))
    omega
  · intro ho
    exact ⟨pesFreshReconstructionExtension used candidates flags wires original,
      fun name hm => current_pes_fresh_reconstruction_preserves_used used candidates flags wires original name hm,
      current_pes_fresh_reconstruction_signed_zero hn used candidates flags wires original hw ho⟩



def pesFreshEmitterMetadataResult {α : Type} (n : Nat) (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata)) :
    (String → Option (Sum α PesCallerCountMetadata)) × Int :=
  (pesFreshMetadata (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
    (pesFreshAuxLabels used candidates) initial,pesCallerCounterAfter offset (pesProducerWidth n))

theorem current_pes_fresh_emitter_counter {α : Type} (n : Nat) (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata)) :
    (pesFreshEmitterMetadataResult n used candidates flags wires offset initial).2 =
      offset + (pesProducerWidth n : Int) := by rfl

theorem current_pes_fresh_emitter_zero_width {α : Type} (n : Nat) (hn : n≤2) (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata)) :
    pesFreshEmitterMetadataResult n used candidates flags wires offset initial = (initial,offset) := by
  have hw := (current_pes_producer_width_zero n).mpr hn
  simp [pesFreshEmitterMetadataResult,pesFreshMetadata,pesCallerCounterAfter,hw]

theorem current_pes_fresh_emitter_metadata_signed_witness {α : Type} {n : Nat} (hn : 1≤n)
    (used : List String) (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i ∈ used)
    (offset : Int) (initial : String → Option (Sum α PesCallerCountMetadata))
    (ho : population n (fun i => Bool.xor (original (wires i)) (flags i))%2=1) :
    let result := pesFreshEmitterMetadataResult n used candidates flags wires offset initial
    ∃ x : String → Bool, (∀ name ∈ used, x name=original name) ∧
      pesProducerActualEnergy n (population n (fun i => Bool.xor (x (wires i)) (flags i)))
        (fun j => x (pesFreshAuxLabels used candidates j))=0 ∧
      result.2=offset+(pesProducerWidth n : Int) ∧
      ∀ j, ∃ value, result.1 (pesFreshAuxLabels used candidates j)=some (.inr value) ∧
        value.tag=1 ∧ value.literals=List.ofFn (fun i => (flags i,wires i)) ∧
        value.counts=pesProducerReturnedSet n j ∧
        pesCallerCountReconstruct value x=x (pesFreshAuxLabels used candidates j) := by
  dsimp only
  refine ⟨pesFreshReconstructionExtension used candidates flags wires original,
    fun name hm => current_pes_fresh_reconstruction_preserves_used used candidates flags wires original name hm,
    current_pes_fresh_reconstruction_signed_zero hn used candidates flags wires original hw ho,
    current_pes_fresh_emitter_counter n used candidates flags wires offset initial,?_⟩
  intro j
  refine ⟨⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩,?_,rfl,rfl,rfl,?_⟩
  · exact current_pes_fresh_metadata_allocated_lookup _ _ used candidates initial j
  · obtain ⟨value,hlookup,hrecon⟩ := current_pes_fresh_reconstruction_metadata_consistent
      used candidates flags wires original hw initial j
    have hexact := current_pes_fresh_metadata_allocated_lookup
      (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n) used candidates initial j
    have he : value=⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩ := by
      exact Sum.inr.inj (Option.some.inj (hlookup.symm.trans hexact))
    simpa only [he] using hrecon


end CryptoQUBO
