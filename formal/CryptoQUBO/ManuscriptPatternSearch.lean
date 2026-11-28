module
public import CryptoQUBO.Registers
public import CryptoQUBO.ManuscriptErrataCounting
@[expose] public section
namespace CryptoQUBO

/-- The complete auxiliary enumeration, including the one empty assignment at m=0. -/
noncomputable def manuscriptAuxDecode (m : Nat) (i : Fin (2^m)) : Assignment m :=
  Classical.choose ((binaryEncode_bijective m).2 i)

theorem manuscript_aux_encode_decode (m : Nat) (i : Fin (2^m)) :
    binaryEncode m (manuscriptAuxDecode m i)=i :=
  Classical.choose_spec ((binaryEncode_bijective m).2 i)

theorem manuscript_aux_decode_encode (m : Nat) (a : Assignment m) :
    manuscriptAuxDecode m (binaryEncode m a)=a := by
  apply (binaryEncode_bijective m).1
  exact manuscript_aux_encode_decode m (binaryEncode m a)

theorem manuscript_aux_decode_value (m : Nat) (i : Fin (2^m)) :
    binaryValue m (manuscriptAuxDecode m i)=i.val :=
  congrArg Fin.val (manuscript_aux_encode_decode m i)

theorem manuscript_aux_decode_surjective (m : Nat) :
    ∀ a : Assignment m, ∃ i, manuscriptAuxDecode m i=a := by
  intro a
  exact ⟨binaryEncode m a,manuscript_aux_decode_encode m a⟩

theorem manuscript_aux_exists_iff (m : Nat) (p : Assignment m → Prop) :
    (∃ i : Fin (2^m), p (manuscriptAuxDecode m i)) ↔ ∃ a, p a := by
  constructor
  · rintro ⟨i,hi⟩
    exact ⟨manuscriptAuxDecode m i,hi⟩
  · rintro ⟨a,ha⟩
    exact ⟨binaryEncode m a,by simpa only [manuscript_aux_decode_encode] using ha⟩

theorem manuscript_aux_forall_iff (m : Nat) (p : Assignment m → Prop) :
    (∀ i : Fin (2^m), p (manuscriptAuxDecode m i)) ↔ ∀ a, p a := by
  constructor
  · intro h a
    simpa only [manuscript_aux_decode_encode] using h (binaryEncode m a)
  · intro h i
    exact h (manuscriptAuxDecode m i)

/-- Exactly the single-minterm requirements in Eqs4/5; uniqueness is explicit. -/
def manuscriptSingleMinPattern {X A : Type}
    (energy : X → A → Int) (xmin : X) (valid : A) : Prop :=
  energy xmin valid=0 ∧
    ∀ x a, x≠xmin ∨ a≠valid → 0<energy x a

theorem manuscript_single_min_pattern_iff {X A : Type}
    (energy : X → A → Int) (xmin : X) (valid : A) :
    manuscriptSingleMinPattern energy xmin valid ↔
      Nonnegative energy ∧
      UniqueZeroWitness energy (fun x => x=xmin) (fun _ => valid) := by
  classical
  constructor
  · rintro ⟨hz,hp⟩
    constructor
    · intro x a
      by_cases hx : x=xmin
      · subst x
        by_cases ha : a=valid
        · subst a
          omega
        · have hh := hp xmin a (Or.inr ha)
          omega
      · have hh := hp x a (Or.inl hx)
        omega
    · intro x a
      constructor
      · intro h
        have hx : x=xmin := by
          apply Classical.byContradiction
          intro hn
          have hh := hp x a (Or.inl hn)
          omega
        have ha : a=valid := by
          apply Classical.byContradiction
          intro hn
          have hh := hp x a (Or.inr hn)
          omega
        exact ⟨hx,ha⟩
      · rintro ⟨hx,ha⟩
        subst x
        subst a
        exact hz
  · rintro ⟨hn,hu⟩
    refine ⟨(hu xmin valid).mpr ⟨rfl,rfl⟩,?_⟩
    intro x a hbad
    have hh := hn x a
    have hz : energy x a≠0 := by
      intro h
      have good := (hu x a).mp h
      rcases hbad with hx | ha
      · exact hx good.1
      · exact ha good.2
    omega

theorem manuscript_single_min_pattern_encodes {X A : Type}
    (energy : X → A → Int) (xmin : X) (valid : A)
    (h : manuscriptSingleMinPattern energy xmin valid) :
    Encodes energy (fun x => x=xmin) := by
  have hh := (manuscript_single_min_pattern_iff energy xmin valid).mp h
  exact uniqueZeroWitness_encodes hh.1 hh.2

noncomputable def manuscriptEnumeratedEnergy {X : Type} (m : Nat)
    (energy : X → Assignment m → Int) (x : X) (i : Fin (2^m)) : Int :=
  energy x (manuscriptAuxDecode m i)

/-- Existential zero on each minterm, and positivity on every non-minterm. -/
def manuscriptEnumeratedPattern {X : Type} (m : Nat)
    (energy : X → Assignment m → Int) (relation : X → Prop) : Prop :=
  (∀ x, relation x →
    (∀ i, 0≤manuscriptEnumeratedEnergy m energy x i) ∧
      ∃ i, manuscriptEnumeratedEnergy m energy x i=0) ∧
  (∀ x, ¬relation x → ∀ i, 0<manuscriptEnumeratedEnergy m energy x i)

theorem manuscript_enumerated_pattern_iff_encodes {X : Type} (m : Nat)
    (energy : X → Assignment m → Int) (relation : X → Prop) :
    manuscriptEnumeratedPattern m energy relation ↔ Encodes energy relation := by
  classical
  constructor
  · rintro ⟨hyes,hno⟩
    refine ⟨?_,?_⟩
    · intro x a
      by_cases hx : relation x
      · have hi := (hyes x hx).1 (binaryEncode m a)
        simpa only [manuscriptEnumeratedEnergy,manuscript_aux_decode_encode] using hi
      · have hi := hno x hx (binaryEncode m a)
        have hp : 0<energy x a := by
          simpa only [manuscriptEnumeratedEnergy,manuscript_aux_decode_encode] using hi
        omega
    · intro x
      constructor
      · rintro ⟨a,ha⟩
        apply Classical.byContradiction
        intro hx
        have hi := hno x hx (binaryEncode m a)
        have hp : 0<energy x a := by
          simpa only [manuscriptEnumeratedEnergy,manuscript_aux_decode_encode] using hi
        omega
      · intro hx
        obtain ⟨i,hi⟩ := (hyes x hx).2
        exact ⟨manuscriptAuxDecode m i,hi⟩
  · intro h
    constructor
    · intro x hx
      refine ⟨fun i => h.nonnegative x (manuscriptAuxDecode m i),?_⟩
      apply (manuscript_aux_exists_iff m (fun a => energy x a=0)).mpr
      exact (h.zero_iff x).mpr hx
    · intro x hx i
      have hn := h.nonnegative x (manuscriptAuxDecode m i)
      have hz : manuscriptEnumeratedEnergy m energy x i≠0 := by
        intro hi
        exact hx ((h.zero_iff x).mp ⟨manuscriptAuxDecode m i,hi⟩)
      change 0<energy x (manuscriptAuxDecode m i)
      change energy x (manuscriptAuxDecode m i)≠0 at hz
      omega

/-- Eq7, retaining its positive bounded integer slack and binary selector. -/
def manuscriptTildeEnergy (value : Int) (k : Bool) (t : Int) : Int :=
  value-bit k*t

theorem manuscript_tilde_zero_iff (value : Int) (k : Bool) (t : Int) :
    manuscriptTildeEnergy value k t=0 ↔ value=bit k*t := by
  unfold manuscriptTildeEnergy
  omega

theorem manuscript_tilde_valid_selector_iff (value t : Int) (k : Bool)
    (ht : 1≤t) (he : manuscriptTildeEnergy value k t=0) :
    value=0 ↔ k=false := by
  rw [(manuscript_tilde_zero_iff value k t).mp he]
  exact corrected_binary_slack_zero_iff k t (by omega)

theorem manuscript_nonmin_bounded_slack_iff (value cap : Int) :
    (∃ t, 1≤t ∧ t≤cap ∧ manuscriptTildeEnergy value true t=0) ↔
      1≤value ∧ value≤cap := by
  constructor
  · rintro ⟨t,ht,hcap,he⟩
    have hx := (manuscript_tilde_zero_iff value true t).mp he
    simp only [bit,↓reduceIte,Int.one_mul] at hx
    omega
  · intro h
    exact ⟨value,h.1,h.2,by simp [manuscriptTildeEnergy,bit]⟩

def manuscriptSelectorRow (size : Nat) (energy : Fin size → Int) (cap : Int) : Prop :=
  ∃ k : Assignment size, ∃ t : Fin size → Int,
    (∀ i, 1≤t i ∧ t i≤cap ∧ manuscriptTildeEnergy (energy i) (k i) (t i)=0) ∧
      population size k<size

theorem manuscript_selector_row_iff (size : Nat) (energy : Fin size → Int) (cap : Int)
    (hcap : 1≤cap) :
    manuscriptSelectorRow size energy cap ↔
      (∀ i, 0≤energy i ∧ energy i≤cap) ∧ ∃ i, energy i=0 := by
  classical
  constructor
  · rintro ⟨k,t,ht,hcount⟩
    have he : ∀ i, energy i=bit (k i)*t i :=
      fun i => (manuscript_tilde_zero_iff _ _ _).mp (ht i).2.2
    constructor
    · intro i
      have hh := ht i
      rw [he i]
      cases k i <;> simp [bit] <;> omega
    · have hk := (corrected_selector_count_iff size k).mp hcount
      exact (corrected_min_term_selectors size k t energy
        (fun i => by have hh := (ht i).1; omega) he).mpr hk
  · rintro ⟨hb,hzero⟩
    let k : Assignment size := fun i => decide (energy i≠0)
    let t : Fin size → Int := fun i => if energy i=0 then 1 else energy i
    have ht : ∀ i, 1≤t i ∧ t i≤cap ∧
        manuscriptTildeEnergy (energy i) (k i) (t i)=0 := by
      intro i
      have hi := hb i
      by_cases hz : energy i=0
      · simp [k,t,hz,manuscriptTildeEnergy,bit]
        exact hcap
      · have hp : 1≤energy i := by omega
        simp [k,t,hz,manuscriptTildeEnergy,bit]
        exact ⟨hp,hi.2⟩
    refine ⟨k,t,ht,?_⟩
    apply (corrected_selector_count_iff size k).mpr
    obtain ⟨i,hi⟩ := hzero
    exact ⟨i,by simp [k,hi]⟩

/-- The corrected Eq8--12 system for arbitrary known sets of minterms.
    Its minterm count condition is required independently for every primary input. -/
def manuscriptBoundedEnumeratedILP {X : Type} (m : Nat)
    (energy : X → Assignment m → Int) (relation : X → Prop) (cap : Int) : Prop :=
  (∀ x, relation x →
    manuscriptSelectorRow (2^m) (manuscriptEnumeratedEnergy m energy x) cap) ∧
  (∀ x, ¬relation x → ∀ i, ∃ t,
    1≤t ∧ t≤cap ∧ manuscriptTildeEnergy (manuscriptEnumeratedEnergy m energy x i) true t=0)

theorem manuscript_bounded_enumerated_ilp_iff {X : Type} (m : Nat)
    (energy : X → Assignment m → Int) (relation : X → Prop) (cap : Int)
    (hcap : 1≤cap) (hbound : ∀ x a, energy x a≤cap) :
    manuscriptBoundedEnumeratedILP m energy relation cap ↔ Encodes energy relation := by
  rw [← manuscript_enumerated_pattern_iff_encodes m energy relation]
  constructor
  · rintro ⟨hyes,hno⟩
    constructor
    · intro x hx
      have hh := (manuscript_selector_row_iff _ _ cap hcap).mp (hyes x hx)
      exact ⟨fun i => (hh.1 i).1,hh.2⟩
    · intro x hx i
      have hh := (manuscript_nonmin_bounded_slack_iff _ cap).mp (hno x hx i)
      omega
  · rintro ⟨hyes,hno⟩
    constructor
    · intro x hx
      apply (manuscript_selector_row_iff _ _ cap hcap).mpr
      exact ⟨fun i => ⟨(hyes x hx).1 i,hbound x (manuscriptAuxDecode m i)⟩,(hyes x hx).2⟩
    · intro x hx i
      apply (manuscript_nonmin_bounded_slack_iff _ cap).mpr
      have hp := hno x hx i
      exact ⟨by omega,hbound x (manuscriptAuxDecode m i)⟩

end CryptoQUBO
