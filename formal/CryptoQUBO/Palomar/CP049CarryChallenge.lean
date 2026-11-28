module
public import Std

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-! Two Boolean bits represent the full carry of four radix digits.
The carry energy vanishes precisely for addition modulo the radix power. -/

def bit (b : Bool) : Int := if b then 1 else 0

abbrev Assignment (n : Nat) := Fin n → Bool

def natBit (b : Bool) : Nat := if b then 1 else 0

def manuscriptRadixValue (q : Int) : (n : Nat) → (Fin n → Int) → Int
  | 0, _ => 0
  | n+1, x => x 0+q*manuscriptRadixValue q n (fun i => x i.succ)

def manuscriptCarryRows (q : Int) : (n : Nat) →
    (Fin n → Int) → (Fin n → Int) → (Fin n → Int) →
    Int → (Fin n → Int) → Prop
  | 0, _,_,_,_,_ => True
  | n+1,a,b,c,cin,s =>
    a 0+b 0-c 0+cin-q*s 0=0 ∧
    manuscriptCarryRows q n (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (s 0) (fun i => s i.succ)

def manuscriptFinalCarry : (n : Nat) → Int → (Fin n → Int) → Int
  | 0,cin,_ => cin
  | n+1,_,s => manuscriptFinalCarry n (s 0) (fun i => s i.succ)

theorem manuscript_carry_rows_telescope (q : Int) (n : Nat)
    (a b c s : Fin n → Int) (cin : Int)
    (h : manuscriptCarryRows q n a b c cin s) :
    manuscriptRadixValue q n a+manuscriptRadixValue q n b-
      manuscriptRadixValue q n c+cin=
      q^n*manuscriptFinalCarry n cin s := by
  induction n generalizing cin with
  | zero => simp [manuscriptRadixValue,manuscriptFinalCarry]
  | succ n ih =>
    obtain ⟨head,tail⟩ := h
    have ht := ih (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (fun i => s i.succ) (s 0) tail
    have hm := congrArg (fun v : Int => q*v) ht
    simp only [Int.mul_add,Int.mul_sub] at hm
    simp only [manuscriptRadixValue,manuscriptFinalCarry,Int.pow_succ]
    rw [Int.mul_comm (q^n) q,Int.mul_assoc]
    omega

theorem current_eq48_two_bit_carry_range (lo hi : Bool) :
    0≤bit lo+2*bit hi ∧ bit lo+2*bit hi≤3 := by
  cases lo <;> cases hi <;> decide

theorem current_eq48_two_bit_carry_covers (v : Int) (hlo : 0≤v) (hhi : v≤3) :
    ∃ lo hi : Bool, bit lo+2*bit hi=v := by
  have hv : v=0 ∨ v=1 ∨ v=2 ∨ v=3 := by omega
  rcases hv with h|h|h|h
  · exact ⟨false,false,by simp [bit,h]⟩
  · exact ⟨true,false,by simp [bit,h]⟩
  · exact ⟨false,true,by simp [bit,h]⟩
  · exact ⟨true,true,by simp [bit,h]⟩

theorem manuscript_nat_bit_cast (b : Bool) :
    (natBit b : Int)=bit b := by cases b <;> decide

theorem manuscript_nat_two_bit_carry_covers (v : Nat) (hv : v<4) :
    ∃ lo hi : Bool, natBit lo+2*natBit hi=v := by
  have hs : v=0 ∨ v=1 ∨ v=2 ∨ v=3 := by omega
  rcases hs with h|h|h|h
  · exact ⟨false,false,by simp [natBit,h]⟩
  · exact ⟨true,false,by simp [natBit,h]⟩
  · exact ⟨false,true,by simp [natBit,h]⟩
  · exact ⟨true,true,by simp [natBit,h]⟩

theorem corrected_eq48_local_carry_complete (q a b c d : Nat) (hq : 1<q)
    (ha : a<q) (hb : b<q) (hc : c<q) (hd : d<q) (inLo inHi : Bool) :
    ∃ e : Fin q, ∃ outLo outHi : Bool,
      a+b+c+d+natBit inLo+2*natBit inHi=
        e.val+q*(natBit outLo+2*natBit outHi) ∧
      e.val=(a+b+c+d+natBit inLo+2*natBit inHi)%q := by
  let total := a+b+c+d+natBit inLo+2*natBit inHi
  have hlo : natBit inLo≤1 := by cases inLo <;> decide
  have hhi : natBit inHi≤1 := by cases inHi <;> decide
  have ht : total<4*q := by dsimp [total]; omega
  have hdiv : total/q<4 := (Nat.div_lt_iff_lt_mul (by omega)).mpr ht
  obtain ⟨outLo,outHi,hcout⟩ := manuscript_nat_two_bit_carry_covers (total/q) hdiv
  refine ⟨⟨total%q,Nat.mod_lt _ (by omega)⟩,outLo,outHi,?_,rfl⟩
  rw [hcout]
  exact (Nat.mod_add_div total q).symm

theorem corrected_eq48_all_blocks_witness (q : Nat) (hq : 1<q) (n : Nat)
    (a b c d : Fin n → Fin q) (inLo inHi : Bool) :
    ∃ e : Fin n → Fin q, ∃ lo hi : Assignment n,
      manuscriptCarryRows (q : Int) n (fun i => (a i : Int)+(b i : Int))
        (fun i => (c i : Int)+(d i : Int)) (fun i => e i)
        (bit inLo+2*bit inHi) (fun i => bit (lo i)+2*bit (hi i)) := by
  induction n generalizing inLo inHi with
  | zero => exact ⟨Fin.elim0,Fin.elim0,Fin.elim0,True.intro⟩
  | succ n ih =>
    obtain ⟨head,outLo,outHi,hhead,_⟩ := corrected_eq48_local_carry_complete q
      (a 0).val (b 0).val (c 0).val (d 0).val hq
      (a 0).isLt (b 0).isLt (c 0).isLt (d 0).isLt inLo inHi
    obtain ⟨tail,lo,hi,htail⟩ := ih (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (fun i => d i.succ) outLo outHi
    let result : Fin (n+1) → Fin q := Fin.cases head tail
    let carriesLo : Assignment (n+1) := Fin.cases outLo lo
    let carriesHi : Assignment (n+1) := Fin.cases outHi hi
    refine ⟨result,carriesLo,carriesHi,?_,?_⟩
    · have hh := congrArg (fun v : Nat => (v : Int)) hhead
      simp only [Int.natCast_add,Int.natCast_mul,manuscript_nat_bit_cast] at hh
      change ((a 0).val : Int)+(b 0).val+(c 0).val+(d 0).val+
        bit inLo+2*bit inHi=head.val+(q : Int)*(bit outLo+2*bit outHi) at hh
      change ((a 0).val : Int)+(b 0).val+((c 0).val+(d 0).val)-head.val+
        (bit inLo+2*bit inHi)-(q : Int)*(bit outLo+2*bit outHi)=0
      omega
    · simpa only [result,carriesLo,carriesHi,Fin.cases_zero,Fin.cases_succ] using htail

def manuscriptCarryEnergy (q : Int) : (n : Nat) →
    (Fin n → Int) → (Fin n → Int) → (Fin n → Int) →
    Int → (Fin n → Int) → Int
  | 0,_,_,_,_,_ => 0
  | n+1,a,b,c,cin,s =>
    (a 0+b 0-c 0+cin-q*s 0)^2+
    manuscriptCarryEnergy q n (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (s 0) (fun i => s i.succ)

theorem manuscript_carry_energy_nonnegative (q : Int) (n : Nat)
    (a b c s : Fin n → Int) (cin : Int) :
    0≤manuscriptCarryEnergy q n a b c cin s := by
  induction n generalizing cin with
  | zero => simp [manuscriptCarryEnergy]
  | succ n ih =>
    have ht := ih (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (fun i => s i.succ) (s 0)
    have hh := Int.sq_nonneg (a 0+b 0-c 0+cin-q*s 0)
    simp only [manuscriptCarryEnergy]
    omega

theorem manuscript_carry_energy_zero_iff (q : Int) (n : Nat)
    (a b c s : Fin n → Int) (cin : Int) :
    manuscriptCarryEnergy q n a b c cin s=0 ↔
      manuscriptCarryRows q n a b c cin s := by
  induction n generalizing cin with
  | zero => simp [manuscriptCarryEnergy,manuscriptCarryRows]
  | succ n ih =>
    have hnonneg := manuscript_carry_energy_nonnegative q n
      (fun i => a i.succ) (fun i => b i.succ) (fun i => c i.succ)
      (fun i => s i.succ) (s 0)
    have hsquare := Int.sq_nonneg (a 0+b 0-c 0+cin-q*s 0)
    have hzero : (a 0+b 0-c 0+cin-q*s 0)^2=0 ↔
        a 0+b 0-c 0+cin-q*s 0=0 := by
      simp only [Int.pow_succ,Int.pow_zero,Int.one_mul,Int.mul_eq_zero]
      omega
    simp only [manuscriptCarryEnergy,manuscriptCarryRows]
    rw [←ih,hzero.symm]
    omega

theorem corrected_eq48_all_blocks_zero_witness (q : Nat) (hq : 1<q) (n : Nat)
    (a b c d : Fin n → Fin q) (inLo inHi : Bool) :
    ∃ e : Fin n → Fin q, ∃ lo hi : Assignment n,
      manuscriptCarryEnergy (q : Int) n (fun i => (a i : Int)+(b i : Int))
        (fun i => (c i : Int)+(d i : Int)) (fun i => e i)
        (bit inLo+2*bit inHi) (fun i => bit (lo i)+2*bit (hi i))=0 := by
  obtain ⟨e,lo,hi,h⟩ := corrected_eq48_all_blocks_witness q hq n a b c d inLo inHi
  exact ⟨e,lo,hi,(manuscript_carry_energy_zero_iff _ _ _ _ _ _ _).mpr h⟩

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

end CryptoQUBO
