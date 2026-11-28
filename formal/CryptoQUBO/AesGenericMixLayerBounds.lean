module
public import CryptoQUBO.AesCompactStructuralRoundBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile

theorem aes_mix_layer_bounds_generic {a : Nat} (q : Quadratic (64+a)) (D P : Nat)
    (hd : ∀ i, (q.linear i).natAbs≤D)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P) :
    (∀ i, ((aesMixLayerQubo q).linear i).natAbs≤D) ∧
    (∀ i j, i.val<j.val → ((aesMixLayerQubo q).pair i j).natAbs≤P) := by
  constructor
  · exact qubo_disjoint_block_linear_bound aesMixLayerWires
      (aes_mix_layer_full_wires_joint_injective a) (fun _ => q) D (fun _ => hd)
  · exact qubo_disjoint_block_pair_bound aesMixLayerWires
      (aes_mix_layer_full_wires_joint_injective a) (fun _ => q) P (fun _ => hp)

theorem aes_mix_inverse_layer_linear_bound_generic (i : Fin 768) :
    ((aesMixLayerQubo (a:=128) aesMixInverseColumnQubo).linear i).natAbs≤11552 :=
  (aes_mix_layer_bounds_generic (a:=128) aesMixInverseColumnQubo 11552 23104
    aes_mix_inverse_column_linear_bound aes_mix_inverse_column_pair_bound).1 i

theorem aes_mix_inverse_layer_pair_bound_generic (i j : Fin 768) (hij : i.val<j.val) :
    ((aesMixLayerQubo (a:=128) aesMixInverseColumnQubo).pair i j).natAbs≤23104 :=
  (aes_mix_layer_bounds_generic (a:=128) aesMixInverseColumnQubo 11552 23104
    aes_mix_inverse_column_linear_bound aes_mix_inverse_column_pair_bound).2 i j hij

end CryptoQUBO
