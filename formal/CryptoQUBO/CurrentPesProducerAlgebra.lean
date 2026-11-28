module
public import CryptoQUBO.CurrentPesSeedMaxima
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesProducerDiagonal (n : Nat) (i : Fin (pesProducerWidth n)) : Int :=
  4*(pesProducerWeight (pesProducerWidth n) (pesProducerCap n) i : Int)^2-
    4*pesProducerHighOdd n*(pesProducerWeight (pesProducerWidth n) (pesProducerCap n) i : Int)

def pesProducerSubvarAt (n : Nat) (i : Fin (pesProducerWidth n)) : Int :=
  (pesProducerRawSubvars n)[i.val]?.getD 0

def pesProducerBaseAt (n p : Nat) : Int :=
  let b:=pesProducerRawInputCoefficients n
  b.1*(p : Int)+b.2.1*(p : Int)*((p : Int)-1)/2+b.2.2

def pesProducerMixedAt (n p : Nat) : Int :=
  ∑ i, ∑ j, if i<j ∧ p∈pesOddSeedSet n (pesProducerWidth n) i ∧
    p∈pesOddSeedSet n (pesProducerWidth n) j then
      pesProducerSubvarAt n i*pesProducerSubvarAt n j/2 else 0

theorem current_pes_producer_upper_square (m : Nat) (f : Fin m → Int) :
    (∑ i, f i)^2=(∑ i, (f i)^2)+
      2*(∑ i, ∑ j, if i<j then f i*f j else 0) := by
  have hpoint : ∀ i j : Fin m, f i*f j=
      (if j=i then (f i)^2 else 0)+
      (if i<j then f i*f j else 0)+(if j<i then f j*f i else 0) := by
    intro i j
    rcases lt_trichotomy i j with h|h|h
    · have hn : ¬j<i := by omega
      have he : j≠i := by intro he; subst j; exact (lt_irrefl _ h)
      simp [h,hn,he]
    · subst j; simp [pow_two]
    · have hn : ¬i<j := by omega
      have he : j≠i := by intro he; subst j; exact (lt_irrefl _ h)
      simp [h,hn,he,Int.mul_comm]
  have hsplit : (∑ i, ∑ j, f i*f j)=
      (∑ i, (f i)^2)+(∑ i, ∑ j, if i<j then f i*f j else 0)+
        (∑ j, ∑ i, if j<i then f j*f i else 0) := by
    calc
      (∑ i, ∑ j, f i*f j)=∑ i, ∑ j,
          ((if j=i then (f i)^2 else 0)+(if i<j then f i*f j else 0)+(if j<i then f j*f i else 0)) := by
        apply Finset.sum_congr rfl; intro i _
        exact Finset.sum_congr rfl (fun j _=>hpoint i j)
      _ = _ := by
        simp only [Finset.sum_add_distrib,Finset.sum_ite_eq',Finset.mem_univ,↓reduceIte]
        rw [Finset.sum_comm (f:=fun i j=>if j<i then f j*f i else 0)]
  rw [pow_two,Finset.sum_mul]
  conv_lhs => simp only [Finset.mul_sum]
  rw [hsplit]; omega

theorem current_pes_producer_weighted_square (m : Nat) (w : Fin m → Int)
    (s : Assignment m) :
    (∑ i, w i*bit (s i))^2=(∑ i, (w i)^2*bit (s i))+
      2*(∑ i, ∑ j, if i<j then w i*w j*bit (s i)*bit (s j) else 0) := by
  rw [current_pes_producer_upper_square]
  have hd : ∀ i, (w i*bit (s i))^2=(w i)^2*bit (s i) := by
    intro i; cases hs : s i <;> simp [bit,hs]
  have hp : ∀ i j, w i*bit (s i)*(w j*bit (s j))=w i*w j*bit (s i)*bit (s j) := by
    intro i j; ring
  simp_rw [hd,hp]

theorem current_pes_producer_register_cast (m cap : Nat) (s : Assignment m) :
    (pesProducerRegisterValue m cap s : Int)=
      ∑ i, (pesProducerWeight m cap i : Int)*bit (s i) := by
  simp [pesProducerRegisterValue,Nat.cast_sum,Nat.cast_mul,natBit_cast]

theorem current_pes_producer_subvar_lookup (n : Nat) (hn : 1≤n)
    (i : Fin (pesProducerWidth n)) :
    pesProducerSubvarAt n i=4*(pesProducerWeight (pesProducerWidth n) (pesProducerCap n) i : Int) := by
  rw [pesProducerSubvarAt,current_pes_producer_raw_subvars n hn,current_pes_producer_weights_literal]
  simp

theorem current_pes_producer_input_pair_division (x : Int) :
    2*x*(x-1)/2=x*(x-1) := by
  have he : 2*x*(x-1)=2*(x*(x-1)) := by ring
  rw [he]; omega

theorem current_pes_producer_base_square (n p : Nat) (hn : 1≤n) :
    pesProducerBaseAt n p=((p : Int)-pesProducerHighOdd n)^2 := by
  rw [pesProducerBaseAt,current_pes_producer_input_coefficients n hn]
  dsimp
  rw [current_pes_producer_input_pair_division]; ring

theorem current_pes_producer_square_expansion (n p : Nat) (hn : 1≤n)
    (s : Assignment (pesProducerWidth n)) :
    pesProducerBaseAt n p+
      (p : Int)*(∑ i, pesProducerSubvarAt n i*bit (s i))+
      (∑ i, pesProducerDiagonal n i*bit (s i))+
      (∑ i, ∑ j, if i<j then (pesProducerSubvarAt n i*pesProducerSubvarAt n j/2)*bit (s i)*bit (s j) else 0)=
        ((p : Int)-pesProducerHighOdd n+2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n) s : Nat))^2 := by
  rw [current_pes_producer_base_square n p hn,current_pes_producer_register_cast]
  simp_rw [current_pes_producer_subvar_lookup n hn,current_pes_producer_mixed_coefficients]
  let w : Fin (pesProducerWidth n) → Int:=fun i=>(pesProducerWeight (pesProducerWidth n) (pesProducerCap n) i : Int)
  have hw:=current_pes_producer_weighted_square (pesProducerWidth n) w s
  change ((p : Int)-pesProducerHighOdd n)^2+
    (p : Int)*(∑ i, 4*w i*bit (s i))+
    (∑ i, (4*(w i)^2-4*pesProducerHighOdd n*w i)*bit (s i))+
    (∑ i, ∑ j, if i<j then 8*w i*w j*bit (s i)*bit (s j) else 0)=
      ((p : Int)-pesProducerHighOdd n+2*(∑ i, w i*bit (s i)))^2
  have hs : (∑ i, 4*w i*bit (s i))=4*(∑ i, w i*bit (s i)) := by
    rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro i _; ring
  have hd : (∑ i, (4*(w i)^2-4*pesProducerHighOdd n*w i)*bit (s i))=
      4*(∑ i, (w i)^2*bit (s i))-4*pesProducerHighOdd n*(∑ i, w i*bit (s i)) := by
    simp_rw [sub_mul,Finset.sum_sub_distrib]
    rw [Finset.mul_sum,Finset.mul_sum]
    congr 1 <;> apply Finset.sum_congr rfl <;> intro i _ <;> ring
  have hp : (∑ i, ∑ j, if i<j then 8*w i*w j*bit (s i)*bit (s j) else 0)=
      8*(∑ i, ∑ j, if i<j then w i*w j*bit (s i)*bit (s j) else 0) := by
    rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro i _
    rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro j _
    by_cases h : i<j <;> simp [h] <;> ring
  rw [hs,hd,hp]
  nlinarith [hw]

end CryptoQUBO
