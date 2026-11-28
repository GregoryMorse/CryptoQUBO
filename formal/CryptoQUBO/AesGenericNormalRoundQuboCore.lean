module
public import CryptoQUBO.AesRoundWires
public import CryptoQUBO.AesGenericSboxLayerQubo
public import CryptoQUBO.AesMixColumnsLayerQubo
public import CryptoQUBO.AesAddRoundKeyQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesForward32RoundMixLift : Quadratic 896 :=
  quboLiftQubo (a:=256) aesRoundMixWires
    (aesMixLayerQubo (a:=64) aesMixForwardColumnQubo)

def aesRoundAddLift : Quadratic 768 :=
  quboLiftQubo (a:=128) aesRoundAddWires aesAddRoundKeyQubo

def aesNormalRoundLogicalAssignment (states : Fin 5 → AesState) : Assignment 640 :=
  aesRoundStatePack (fun slot => aesRectLsbAssignment (states slot))

def aesNormalRoundConstraintStates (input key output sub mixed : AesState) :
    Fin 5 → AesState :=
  fun slot => match slot.val with
    | 0 => input | 1 => key | 2 => output | 3 => sub | _ => mixed

end CryptoQUBO
