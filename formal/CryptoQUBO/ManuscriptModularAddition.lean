module
public import CryptoQUBO.Registers
public import CryptoQUBO.Population
public import CryptoQUBO.AffineProduct
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def manuscriptRadixValue (q : Int) : (n : Nat) → (Fin n → Int) → Int
  | 0, _ => 0
  | n+1, x => x 0+q*manuscriptRadixValue q n (fun i => x i.succ)

theorem manuscript_radix_value_add (q : Int) (n : Nat) (a b : Fin n → Int) :
    manuscriptRadixValue q n (fun i => a i+b i)=
      manuscriptRadixValue q n a+manuscriptRadixValue q n b := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [manuscriptRadixValue,ih,Int.mul_add]
    omega

theorem manuscript_radix_value_sub (q : Int) (n : Nat) (a b : Fin n → Int) :
    manuscriptRadixValue q n (fun i => a i-b i)=
      manuscriptRadixValue q n a-manuscriptRadixValue q n b := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [manuscriptRadixValue,ih,Int.mul_sub]
    omega

theorem current_eq46_exact_addition (q : Int) (n : Nat) (a b c : Fin n → Int) :
    manuscriptRadixValue q n a+manuscriptRadixValue q n b=
      manuscriptRadixValue q n c ↔
    manuscriptRadixValue q n (fun i => a i+b i-c i)=0 := by
  rw [manuscript_radix_value_sub,manuscript_radix_value_add]
  omega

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

theorem corrected_eq47_modular_sound (q : Int) (n : Nat)
    (a b c : Fin n → Int) (s : Assignment n)
    (h : manuscriptCarryRows q n a b c 0 (fun i => bit (s i))) :
    (manuscriptRadixValue q n a+manuscriptRadixValue q n b-
      manuscriptRadixValue q n c) % (q^n)=0 := by
  have ht := manuscript_carry_rows_telescope q n a b c (fun i => bit (s i)) 0 h
  simp only [Int.add_zero] at ht
  rw [ht]
  simp

theorem corrected_eq47_exact_if_terminal_zero (q : Int) (n : Nat)
    (a b c : Fin n → Int) (s : Assignment n)
    (h : manuscriptCarryRows q n a b c 0 (fun i => bit (s i)))
    (hout : manuscriptFinalCarry n 0 (fun i => bit (s i))=0) :
    manuscriptRadixValue q n a+manuscriptRadixValue q n b=
      manuscriptRadixValue q n c := by
  have ht := manuscript_carry_rows_telescope q n a b c (fun i => bit (s i)) 0 h
  rw [hout] at ht
  simp only [Int.mul_zero,Int.add_zero] at ht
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

theorem corrected_eq48_modular_sound (q : Int) (n : Nat)
    (a b c d e : Fin n → Int) (lo hi : Assignment n)
    (h : manuscriptCarryRows q n (fun i => a i+b i) (fun i => c i+d i) e 0
      (fun i => bit (lo i)+2*bit (hi i))) :
    (manuscriptRadixValue q n a+manuscriptRadixValue q n b+
      manuscriptRadixValue q n c+manuscriptRadixValue q n d-
      manuscriptRadixValue q n e) % (q^n)=0 := by
  have ht := manuscript_carry_rows_telescope q n
    (fun i => a i+b i) (fun i => c i+d i) e
    (fun i => bit (lo i)+2*bit (hi i)) 0 h
  rw [manuscript_radix_value_add,manuscript_radix_value_add] at ht
  simp only [Int.add_zero] at ht
  have he : manuscriptRadixValue q n a+manuscriptRadixValue q n b+
      manuscriptRadixValue q n c+manuscriptRadixValue q n d-
      manuscriptRadixValue q n e=
      q^n*manuscriptFinalCarry n 0 (fun i => bit (lo i)+2*bit (hi i)) := by omega
  rw [he]
  simp

theorem corrected_modular_addition_common_width (B blocks : Nat)
    : 0<2^(B*blocks) ∧ (2^B)^blocks=2^(B*blocks) := by
  constructor
  · exact power_two_positive _
  · rw [Nat.pow_mul]

theorem corrected_modular_addition_bit_width (a width : Nat)
    (ha : a<2^width) : ceilLog2 (a+1)≤width := by
  apply ceilLog2_least
  omega

def manuscriptCarrySquarePair (q : Int) (s : Bool) : Int :=
  (-q*bit s)^2+(bit s)^2

theorem corrected_internal_carry_linear_coefficient (q : Int) (s : Bool) :
    manuscriptCarrySquarePair q s=(q*q+1)*bit s := by
  cases s <;> simp [manuscriptCarrySquarePair,bit,Int.pow_succ,Int.mul_neg,
    Int.neg_mul]

theorem manuscript_nat_bit_cast (b : Bool) :
    (natBit b : Int)=bit b := by cases b <;> decide

theorem corrected_eq47_local_carry_complete (q a b : Nat) (hq : 1<q)
    (ha : a<q) (hb : b<q) (cin : Bool) :
    ∃ d : Fin q, ∃ cout : Bool,
      a+b+natBit cin=d.val+q*natBit cout ∧ d.val=(a+b+natBit cin)%q := by
  let total := a+b+natBit cin
  have hin : natBit cin≤1 := by cases cin <;> decide
  have ht : total<2*q := by dsimp [total]; omega
  have hdiv : total/q<2 := (Nat.div_lt_iff_lt_mul (by omega)).mpr ht
  have hcout : ∃ cout : Bool, natBit cout=total/q := by
    have hnonneg : 0≤((total/q : Nat) : Int) := Int.natCast_nonneg _
    have hv : total/q=0 ∨ total/q=1 := by omega
    rcases hv with h|h
    · exact ⟨false,by simp [natBit,h]⟩
    · exact ⟨true,by simp [natBit,h]⟩
  obtain ⟨cout,hcout⟩ := hcout
  refine ⟨⟨total%q,Nat.mod_lt _ (by omega)⟩,cout,?_,rfl⟩
  rw [hcout]
  exact (Nat.mod_add_div total q).symm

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

theorem corrected_eq47_all_blocks_witness (q : Nat) (hq : 1<q) (n : Nat)
    (a b : Fin n → Fin q) (cin : Bool) :
    ∃ c : Fin n → Fin q, ∃ s : Assignment n,
      manuscriptCarryRows (q : Int) n (fun i => a i) (fun i => b i)
        (fun i => c i) (bit cin) (fun i => bit (s i)) := by
  induction n generalizing cin with
  | zero => exact ⟨Fin.elim0,Fin.elim0,True.intro⟩
  | succ n ih =>
    obtain ⟨head,cout,hhead,_⟩ := corrected_eq47_local_carry_complete q
      (a 0).val (b 0).val hq (a 0).isLt (b 0).isLt cin
    obtain ⟨tail,s,htail⟩ := ih (fun i => a i.succ) (fun i => b i.succ) cout
    let result : Fin (n+1) → Fin q := Fin.cases head tail
    let carries : Assignment (n+1) := Fin.cases cout s
    refine ⟨result,carries,?_,?_⟩
    · have hh := congrArg (fun v : Nat => (v : Int)) hhead
      simp only [Int.natCast_add,Int.natCast_mul,manuscript_nat_bit_cast] at hh
      change ((a 0).val : Int)+(b 0).val-head.val+bit cin-(q : Int)*bit cout=0
      omega
    · simpa only [result,carries,Fin.cases_zero,Fin.cases_succ] using htail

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

theorem corrected_eq47_all_blocks_zero_witness (q : Nat) (hq : 1<q) (n : Nat)
    (a b : Fin n → Fin q) (cin : Bool) :
    ∃ c : Fin n → Fin q, ∃ s : Assignment n,
      manuscriptCarryEnergy (q : Int) n (fun i => a i) (fun i => b i)
        (fun i => c i) (bit cin) (fun i => bit (s i))=0 := by
  obtain ⟨c,s,h⟩ := corrected_eq47_all_blocks_witness q hq n a b cin
  exact ⟨c,s,(manuscript_carry_energy_zero_iff _ _ _ _ _ _ _).mpr h⟩

theorem corrected_eq48_all_blocks_zero_witness (q : Nat) (hq : 1<q) (n : Nat)
    (a b c d : Fin n → Fin q) (inLo inHi : Bool) :
    ∃ e : Fin n → Fin q, ∃ lo hi : Assignment n,
      manuscriptCarryEnergy (q : Int) n (fun i => (a i : Int)+(b i : Int))
        (fun i => (c i : Int)+(d i : Int)) (fun i => e i)
        (bit inLo+2*bit inHi) (fun i => bit (lo i)+2*bit (hi i))=0 := by
  obtain ⟨e,lo,hi,h⟩ := corrected_eq48_all_blocks_witness q hq n a b c d inLo inHi
  exact ⟨e,lo,hi,(manuscript_carry_energy_zero_iff _ _ _ _ _ _ _).mpr h⟩

theorem corrected_addition_coefficient_product_bound (q u v : Nat)
    (hu : 2*u≤q) (hv : v≤q) : 2*u*v≤q*q+1 := by
  have h1 : (2*u)*v≤q*v := Nat.mul_le_mul_right v hu
  have h2 : q*v≤q*q := Nat.mul_le_mul_left q hv
  omega

theorem corrected_addition_coefficient_families_bound (q : Nat) (hq : 2≤q) :
    q*q≤q*q+1 ∧ 2*q≤q*q+1 ∧
      (∀ u : Nat, 2*u≤q → u*u≤q*q+1) ∧
      (∀ u v : Nat, 2*u≤q → v≤q → 2*u*v≤q*q+1) := by
  have h2 : 2*q≤q*q := Nat.mul_le_mul_right q hq
  refine ⟨by omega,by omega,?_,?_⟩
  · intro u hu
    have huq : u≤q := by omega
    have hm := Nat.mul_le_mul huq huq
    omega
  · intro u v hu hv
    exact corrected_addition_coefficient_product_bound q u v hu hv

theorem corrected_addition_digit_weights_bound (B j : Nat) (hj : j<B) :
    2*(2^j)≤2^B := by
  have hb : j+1≤B := by omega
  have hp := power_two_monotone (j+1) B hb
  simp only [Nat.pow_succ] at hp
  omega

theorem manuscript_sumFn_scale (q : Int) (n : Nat) (f : Fin n → Int) :
    sumFn n (fun i => q*f i)=q*sumFn n f := by
  induction n with
  | zero => simp [sumFn]
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons]
    change q*f 0+sumFn n (fun i => q*f i.succ)=
      q*(f 0+sumFn n (fun i => f i.succ))
    rw [ih,Int.mul_add]

theorem manuscript_radix_value_weighted_sum (q : Int) (n : Nat)
    (a : Fin n → Int) :
    manuscriptRadixValue q n a=sumFn n (fun i => q^i.val*a i) := by
  induction n with
  | zero => simp [manuscriptRadixValue,sumFn]
  | succ n ih =>
    simp only [manuscriptRadixValue,sumFn,List.ofFn_succ,List.sum_cons,
      Fin.val_zero,Int.pow_zero,Int.one_mul]
    rw [ih]
    change a 0+q*sumFn n (fun i => q^i.val*a i.succ)=
      a 0+sumFn n (fun i => q^(i.val+1)*a i.succ)
    rw [←manuscript_sumFn_scale]
    congr 1
    apply sumFn_congr
    intro i
    rw [Int.pow_succ,Int.mul_comm (q^i.val) q,Int.mul_assoc]

theorem current_eq45_fixed_word_blocks (B blocks : Nat)
    (a : Fin blocks → Int) :
    manuscriptRadixValue ((2 : Int)^B) blocks a=
      sumFn blocks (fun i => (2 : Int)^(i.val*B)*a i) := by
  rw [manuscript_radix_value_weighted_sum]
  apply sumFn_congr
  intro i
  rw [←Int.pow_mul,Nat.mul_comm B i.val]

end CryptoQUBO
