module
public import CryptoQUBO.CurrentCnfSeedMaxima
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Target doubled polynomial. Equality to the source append coefficients is separate. -/
def cnfProducerTwiceEnergy (n width : Nat) (p : Int) (s : Assignment width) : Int :=
  (p-(n : Int)+(cnfProducerRegisterValue n width s : Nat))*
    (p-(n : Int)+(cnfProducerRegisterValue n width s : Nat)+1)

theorem current_cnf_producer_twice_energy_adjacent (n width : Nat)
    (p : Int) (s : Assignment width) :
    cnfProducerTwiceEnergy n width p s=
      adjacentPenalty p ((n : Int)-(cnfProducerRegisterValue n width s : Nat)-1) := by
  unfold cnfProducerTwiceEnergy adjacentPenalty
  ring

theorem current_cnf_producer_twice_energy_nonnegative (n width : Nat)
    (p : Int) (s : Assignment width) : 0≤cnfProducerTwiceEnergy n width p s := by
  rw [current_cnf_producer_twice_energy_adjacent]
  exact adjacentPenalty_nonnegative _ _

theorem current_cnf_producer_twice_energy_zero_iff (n width : Nat)
    (p : Int) (s : Assignment width) :
    cnfProducerTwiceEnergy n width p s=0 ↔
      p+(cnfProducerRegisterValue n width s : Nat)=n ∨
        p+(cnfProducerRegisterValue n width s : Nat)+1=n := by
  rw [current_cnf_producer_twice_energy_adjacent,adjacentPenalty_zero_iff]
  omega

theorem current_cnf_producer_selection_zero (n p : Nat) (hn : 2≤n)
    (hp : 1≤p) (hpn : p≤n) :
    cnfProducerTwiceEnergy n (cnfSourceAuxWidth n) p (cnfProducerSelection n p)=0 := by
  rw [current_cnf_producer_twice_energy_zero_iff,
    current_cnf_producer_selection_exact n p hn hp hpn]
  have h:=current_cnf_producer_seed_roots n p hn hp hpn
  dsimp at h
  omega

theorem current_cnf_producer_zero_population (n : Nat) (hn : 2≤n)
    (p : Int) (s : Assignment (cnfSourceAuxWidth n))
    (hz : cnfProducerTwiceEnergy n (cnfSourceAuxWidth n) p s=0) :
    1≤p ∧ p≤n := by
  have hb:=current_cnf_producer_register_bound n hn s
  have hz':=(current_cnf_producer_twice_energy_zero_iff n _ p s).mp hz
  omega

theorem current_cnf_producer_outside_positive (n : Nat) (hn : 2≤n)
    (p : Int) (s : Assignment (cnfSourceAuxWidth n))
    (hout : p<1 ∨ (n : Int)<p) :
    0<cnfProducerTwiceEnergy n (cnfSourceAuxWidth n) p s := by
  have hnonneg:=current_cnf_producer_twice_energy_nonnegative n _ p s
  have hne : cnfProducerTwiceEnergy n (cnfSourceAuxWidth n) p s≠0 := by
    intro hz
    have hi:=current_cnf_producer_zero_population n hn p s hz
    omega
  omega

theorem current_cnf_producer_twice_energy_encodes (n : Nat) (hn : 2≤n) :
    Encodes (cnfProducerTwiceEnergy n (cnfSourceAuxWidth n))
      (fun p=>1≤p ∧ p≤(n : Int)) := by
  refine ⟨fun p s=>current_cnf_producer_twice_energy_nonnegative n _ p s,?_⟩
  intro p
  constructor
  · rintro ⟨s,hz⟩
    exact current_cnf_producer_zero_population n hn p s hz
  · intro hp
    refine ⟨cnfProducerSelection n p.toNat,?_⟩
    have hn0 : 0≤p := by omega
    have he : (p.toNat : Int)=p := Int.toNat_of_nonneg hn0
    have hzero:=current_cnf_producer_selection_zero n p.toNat hn (by omega) (by omega)
    simpa only [he] using hzero

theorem current_cnf_producer_maximum_zero (n : Nat) (hn : 2≤n)
    (j : Fin (cnfSourceAuxWidth n)) :
    cnfProducerTwiceEnergy n (cnfSourceAuxWidth n)
      (cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j)
      (cnfProducerSelection n (cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j))=0 := by
  obtain ⟨hp,hpn⟩:=current_cnf_producer_maximum_population n hn j
  exact current_cnf_producer_selection_zero n _ hn hp hpn

end CryptoQUBO
