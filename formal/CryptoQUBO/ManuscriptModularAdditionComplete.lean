module
public import CryptoQUBO.ManuscriptModularAddition
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def manuscriptNatRadixValue (q : Nat) : (n : Nat) → (Fin n → Nat) → Nat
  | 0,_ => 0
  | n+1,x => x 0+q*manuscriptNatRadixValue q n (fun i => x i.succ)

theorem manuscript_nat_radix_value_cast (q n : Nat) (a : Fin n → Nat) :
    (manuscriptNatRadixValue q n a : Int)=
      manuscriptRadixValue (q : Int) n (fun i => a i) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [manuscriptNatRadixValue,manuscriptRadixValue,
      Int.natCast_add,Int.natCast_mul,ih]

theorem manuscript_nat_radix_value_bound (q n : Nat)
    (a : Fin n → Nat) (ha : ∀ i, a i<q) :
    manuscriptNatRadixValue q n a<q^n := by
  induction n with
  | zero => simp [manuscriptNatRadixValue]
  | succ n ih =>
    have ht := ih (fun i => a i.succ) (fun i => ha i.succ)
    have hstep : manuscriptNatRadixValue q n (fun i => a i.succ)+1≤q^n := by omega
    have hm := Nat.mul_le_mul_left q hstep
    simp only [Nat.mul_add,Nat.mul_one] at hm
    have hh := ha 0
    simp only [manuscriptNatRadixValue,Nat.pow_succ]
    rw [Nat.mul_comm (q^n) q]
    omega

theorem manuscript_nat_radix_value_injective (q n : Nat) (hq : 0<q)
    (a b : Fin n → Fin q)
    (h : manuscriptNatRadixValue q n (fun i => a i)=
      manuscriptNatRadixValue q n (fun i => b i)) : a=b := by
  induction n with
  | zero => funext i; exact Fin.elim0 i
  | succ n ih =>
    have hh := congrArg (fun v : Nat => v%q) h
    simp only [manuscriptNatRadixValue,Nat.add_mul_mod_self_left] at hh
    rw [Nat.mod_eq_of_lt (a 0).isLt,Nat.mod_eq_of_lt (b 0).isLt] at hh
    have hhead : a 0=b 0 := Fin.ext hh
    have hm : q*manuscriptNatRadixValue q n (fun i => a i.succ)=
        q*manuscriptNatRadixValue q n (fun i => b i.succ) := by
      simp only [manuscriptNatRadixValue] at h
      omega
    have htail := ih (fun i => a i.succ) (fun i => b i.succ)
      (Nat.mul_left_cancel hq hm)
    funext i
    exact Fin.cases hhead (fun j => congrFun htail j) i

def manuscriptNatFinalCarry : (n : Nat) → Nat → (Fin n → Nat) → Nat
  | 0,cin,_ => cin
  | n+1,_,s => manuscriptNatFinalCarry n (s 0) (fun i => s i.succ)

theorem manuscript_nat_final_carry_cast (n cin : Nat) (s : Fin n → Nat) :
    (manuscriptNatFinalCarry n cin s : Int)=
      manuscriptFinalCarry n (cin : Int) (fun i => s i) := by
  induction n generalizing cin with
  | zero => rfl
  | succ n ih => exact ih (s 0) (fun i => s i.succ)

theorem manuscript_nat_carry_rows_telescope (q n : Nat) (a b c s : Fin n → Nat)
    (cin : Nat)
    (h : manuscriptCarryRows (q : Int) n (fun i => a i) (fun i => b i)
      (fun i => c i) (cin : Int) (fun i => s i)) :
    manuscriptNatRadixValue q n a+manuscriptNatRadixValue q n b+cin=
      manuscriptNatRadixValue q n c+q^n*manuscriptNatFinalCarry n cin s := by
  have ht := manuscript_carry_rows_telescope (q : Int) n
    (fun i => a i) (fun i => b i) (fun i => c i) (fun i => s i) (cin : Int) h
  rw [←manuscript_nat_radix_value_cast,←manuscript_nat_radix_value_cast,
    ←manuscript_nat_radix_value_cast,←Int.natCast_pow,
    ←manuscript_nat_final_carry_cast] at ht
  have he : ((manuscriptNatRadixValue q n a+
      manuscriptNatRadixValue q n b+cin : Nat) : Int)=
      ((manuscriptNatRadixValue q n c+q^n*manuscriptNatFinalCarry n cin s : Nat) : Int) := by
    simp only [Int.natCast_add,Int.natCast_mul]
    omega
  omega

theorem corrected_eq47_full_modular_zero_iff (q : Nat) (hq : 1<q) (n : Nat)
    (a b c : Fin n → Fin q) :
    (∃ s : Assignment n,
      manuscriptCarryEnergy (q : Int) n (fun i => a i) (fun i => b i)
        (fun i => c i) 0 (fun i => bit (s i))=0) ↔
    (manuscriptNatRadixValue q n (fun i => a i)+
      manuscriptNatRadixValue q n (fun i => b i))%q^n=
      manuscriptNatRadixValue q n (fun i => c i) := by
  have hc := manuscript_nat_radix_value_bound q n
    (fun i => (c i).val) (fun i => (c i).isLt)
  constructor
  · rintro ⟨s,hs⟩
    have hr := (manuscript_carry_energy_zero_iff _ _ _ _ _ _ _).mp hs
    have hn : manuscriptCarryRows (q : Int) n (fun i => a i) (fun i => b i)
        (fun i => c i) (0 : Int) (fun i => (natBit (s i) : Int)) := by
      simpa only [manuscript_nat_bit_cast] using hr
    have ht := manuscript_nat_carry_rows_telescope q n
      (fun i => (a i).val) (fun i => (b i).val) (fun i => (c i).val)
      (fun i => natBit (s i)) 0 hn
    simp only [Nat.add_zero] at ht
    rw [ht,Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt hc]
  · intro hmod
    obtain ⟨d,s,hs⟩ := corrected_eq47_all_blocks_zero_witness q hq n a b false
    have hr := (manuscript_carry_energy_zero_iff _ _ _ _ _ _ _).mp hs
    have hn : manuscriptCarryRows (q : Int) n (fun i => a i) (fun i => b i)
        (fun i => d i) (0 : Int) (fun i => (natBit (s i) : Int)) := by
      simpa [bit,manuscript_nat_bit_cast] using hr
    have ht := manuscript_nat_carry_rows_telescope q n
      (fun i => (a i).val) (fun i => (b i).val) (fun i => (d i).val)
      (fun i => natBit (s i)) 0 hn
    simp only [Nat.add_zero] at ht
    have hd := manuscript_nat_radix_value_bound q n
      (fun i => (d i).val) (fun i => (d i).isLt)
    rw [ht,Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt hd] at hmod
    have hdc := manuscript_nat_radix_value_injective q n (by omega) d c hmod
    rw [hdc] at hs
    exact ⟨s,by simpa [bit] using hs⟩

theorem corrected_eq47_full_blocks_encodes (q : Nat) (hq : 1<q) (n : Nat) :
    Encodes
      (fun (x : (Fin n → Fin q) × (Fin n → Fin q) × (Fin n → Fin q))
        (s : Assignment n) =>
        manuscriptCarryEnergy (q : Int) n (fun i => x.1 i) (fun i => x.2.1 i)
          (fun i => x.2.2 i) 0 (fun i => bit (s i)))
      (fun x => (manuscriptNatRadixValue q n (fun i => x.1 i)+
        manuscriptNatRadixValue q n (fun i => x.2.1 i))%q^n=
          manuscriptNatRadixValue q n (fun i => x.2.2 i)) := by
  refine ⟨?_,?_⟩
  · intro x s
    exact manuscript_carry_energy_nonnegative _ _ _ _ _ _ _
  · intro x
    exact corrected_eq47_full_modular_zero_iff q hq n x.1 x.2.1 x.2.2

theorem manuscript_nat_radix_value_add (q n : Nat) (a b : Fin n → Nat) :
    manuscriptNatRadixValue q n (fun i => a i+b i)=
      manuscriptNatRadixValue q n a+manuscriptNatRadixValue q n b := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [manuscriptNatRadixValue,ih,Nat.mul_add]
    omega

theorem corrected_eq48_full_modular_zero_iff (q : Nat) (hq : 1<q) (n : Nat)
    (a b c d e : Fin n → Fin q) :
    (∃ lo hi : Assignment n,
      manuscriptCarryEnergy (q : Int) n (fun i => (a i : Int)+(b i : Int))
        (fun i => (c i : Int)+(d i : Int)) (fun i => e i) 0
        (fun i => bit (lo i)+2*bit (hi i))=0) ↔
    (manuscriptNatRadixValue q n (fun i => a i)+
      manuscriptNatRadixValue q n (fun i => b i)+
      (manuscriptNatRadixValue q n (fun i => c i)+
      manuscriptNatRadixValue q n (fun i => d i)))%q^n=
      manuscriptNatRadixValue q n (fun i => e i) := by
  have he := manuscript_nat_radix_value_bound q n
    (fun i => (e i).val) (fun i => (e i).isLt)
  constructor
  · rintro ⟨lo,hi,hs⟩
    have hr := (manuscript_carry_energy_zero_iff _ _ _ _ _ _ _).mp hs
    have hn : manuscriptCarryRows (q : Int) n
        (fun i => (((a i).val+(b i).val : Nat) : Int))
        (fun i => (((c i).val+(d i).val : Nat) : Int))
        (fun i => e i) (0 : Int)
        (fun i => ((natBit (lo i)+2*natBit (hi i) : Nat) : Int)) := by
      simpa [Int.natCast_add,Int.natCast_mul,manuscript_nat_bit_cast] using hr
    have ht := manuscript_nat_carry_rows_telescope q n
      (fun i => (a i).val+(b i).val) (fun i => (c i).val+(d i).val)
      (fun i => (e i).val) (fun i => natBit (lo i)+2*natBit (hi i)) 0 hn
    rw [manuscript_nat_radix_value_add,manuscript_nat_radix_value_add] at ht
    simp only [Nat.add_zero] at ht
    rw [ht,Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt he]
  · intro hmod
    obtain ⟨f,lo,hi,hs⟩ := corrected_eq48_all_blocks_zero_witness q hq n a b c d false false
    have hr := (manuscript_carry_energy_zero_iff _ _ _ _ _ _ _).mp hs
    have hn : manuscriptCarryRows (q : Int) n
        (fun i => (((a i).val+(b i).val : Nat) : Int))
        (fun i => (((c i).val+(d i).val : Nat) : Int))
        (fun i => f i) (0 : Int)
        (fun i => ((natBit (lo i)+2*natBit (hi i) : Nat) : Int)) := by
      simpa [bit,Int.natCast_add,Int.natCast_mul,manuscript_nat_bit_cast] using hr
    have ht := manuscript_nat_carry_rows_telescope q n
      (fun i => (a i).val+(b i).val) (fun i => (c i).val+(d i).val)
      (fun i => (f i).val) (fun i => natBit (lo i)+2*natBit (hi i)) 0 hn
    rw [manuscript_nat_radix_value_add,manuscript_nat_radix_value_add] at ht
    simp only [Nat.add_zero] at ht
    have hf := manuscript_nat_radix_value_bound q n
      (fun i => (f i).val) (fun i => (f i).isLt)
    rw [ht,Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt hf] at hmod
    have hfe := manuscript_nat_radix_value_injective q n (by omega) f e hmod
    rw [hfe] at hs
    exact ⟨lo,hi,by simpa [bit] using hs⟩

theorem corrected_eq48_full_blocks_encodes (q : Nat) (hq : 1<q) (n : Nat) :
    Encodes
      (fun (x : (Fin n → Fin q) × (Fin n → Fin q) × (Fin n → Fin q) ×
        (Fin n → Fin q) × (Fin n → Fin q)) (s : Assignment n × Assignment n) =>
        manuscriptCarryEnergy (q : Int) n
          (fun i => (x.1 i : Int)+(x.2.1 i : Int))
          (fun i => (x.2.2.1 i : Int)+(x.2.2.2.1 i : Int))
          (fun i => x.2.2.2.2 i) 0 (fun i => bit (s.1 i)+2*bit (s.2 i)))
      (fun x => (manuscriptNatRadixValue q n (fun i => x.1 i)+
        manuscriptNatRadixValue q n (fun i => x.2.1 i)+
        (manuscriptNatRadixValue q n (fun i => x.2.2.1 i)+
        manuscriptNatRadixValue q n (fun i => x.2.2.2.1 i)))%q^n=
          manuscriptNatRadixValue q n (fun i => x.2.2.2.2 i)) := by
  refine ⟨?_,?_⟩
  · intro x s
    exact manuscript_carry_energy_nonnegative _ _ _ _ _ _ _
  · intro x
    constructor
    · rintro ⟨⟨lo,hi⟩,h⟩
      exact (corrected_eq48_full_modular_zero_iff q hq n x.1 x.2.1
        x.2.2.1 x.2.2.2.1 x.2.2.2.2).mp ⟨lo,hi,h⟩
    · intro h
      obtain ⟨lo,hi,hs⟩ := (corrected_eq48_full_modular_zero_iff q hq n x.1 x.2.1
        x.2.2.1 x.2.2.2.1 x.2.2.2.2).mpr h
      exact ⟨(lo,hi),hs⟩

theorem corrected_eq47_boolean_word_blocks_encodes (B n : Nat) (hB : 0<B) :
    Encodes
      (fun (x : (Fin n → Assignment B) × (Fin n → Assignment B) ×
        (Fin n → Assignment B)) (s : Assignment n) =>
        manuscriptCarryEnergy ((2^B : Nat) : Int) n
          (fun i => (binaryValue B (x.1 i) : Int))
          (fun i => (binaryValue B (x.2.1 i) : Int))
          (fun i => (binaryValue B (x.2.2 i) : Int)) 0 (fun i => bit (s i)))
      (fun x => (manuscriptNatRadixValue (2^B) n (fun i => binaryValue B (x.1 i))+
        manuscriptNatRadixValue (2^B) n (fun i => binaryValue B (x.2.1 i)))%
          (2^(B*n))=
        manuscriptNatRadixValue (2^B) n (fun i => binaryValue B (x.2.2 i))) := by
  have hp := power_two_monotone 1 B (by omega)
  have hq : 1<(2^B : Nat) := by simp only [Nat.pow_one] at hp; omega
  refine ⟨?_,?_⟩
  · intro x s
    exact manuscript_carry_energy_nonnegative _ _ _ _ _ _ _
  · intro x
    have h := corrected_eq47_full_modular_zero_iff (2^B) hq n
      (fun i => binaryEncode B (x.1 i)) (fun i => binaryEncode B (x.2.1 i))
      (fun i => binaryEncode B (x.2.2 i))
    simpa only [binaryEncode,←Nat.pow_mul] using h

theorem corrected_eq48_boolean_word_blocks_encodes (B n : Nat) (hB : 0<B) :
    Encodes
      (fun (x : (Fin n → Assignment B) × (Fin n → Assignment B) ×
        (Fin n → Assignment B) × (Fin n → Assignment B) ×
        (Fin n → Assignment B)) (s : Assignment n × Assignment n) =>
        manuscriptCarryEnergy ((2^B : Nat) : Int) n
          (fun i => (binaryValue B (x.1 i) : Int)+(binaryValue B (x.2.1 i) : Int))
          (fun i => (binaryValue B (x.2.2.1 i) : Int)+
            (binaryValue B (x.2.2.2.1 i) : Int))
          (fun i => (binaryValue B (x.2.2.2.2 i) : Int)) 0
          (fun i => bit (s.1 i)+2*bit (s.2 i)))
      (fun x => (manuscriptNatRadixValue (2^B) n (fun i => binaryValue B (x.1 i))+
        manuscriptNatRadixValue (2^B) n (fun i => binaryValue B (x.2.1 i))+
        (manuscriptNatRadixValue (2^B) n (fun i => binaryValue B (x.2.2.1 i))+
        manuscriptNatRadixValue (2^B) n (fun i => binaryValue B (x.2.2.2.1 i))))%
          (2^(B*n))=
        manuscriptNatRadixValue (2^B) n (fun i => binaryValue B (x.2.2.2.2 i))) := by
  have hp := power_two_monotone 1 B (by omega)
  have hq : 1<(2^B : Nat) := by simp only [Nat.pow_one] at hp; omega
  refine ⟨?_,?_⟩
  · intro x s
    exact manuscript_carry_energy_nonnegative _ _ _ _ _ _ _
  · intro x
    have h := (corrected_eq48_full_blocks_encodes (2^B) hq n).zero_iff
      (fun i => binaryEncode B (x.1 i),fun i => binaryEncode B (x.2.1 i),
        fun i => binaryEncode B (x.2.2.1 i),fun i => binaryEncode B (x.2.2.2.1 i),
        fun i => binaryEncode B (x.2.2.2.2 i))
    simpa only [binaryEncode,←Nat.pow_mul] using h

end CryptoQUBO
