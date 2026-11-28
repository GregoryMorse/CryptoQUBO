module
public import CryptoQUBO.XagFactoredProgram
public import CryptoQUBO.XagAffineCoefficients
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

-- Literal source cache factors; coefficient certificates cover every physical coordinate.
def optimizedRebased32LayoutFactor0 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨64,by decide⟩
    | 1 => ⟨65,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine0 : Affine 134 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨64,by decide⟩, .linear (-4) ⟨65,by decide⟩]

def optimizedRebased32LayoutFactor1 : XagMaterializedFactor 134 :=
  ⟨[⟨4,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨76,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine1 : Affine 134 :=
  [.linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨76,by decide⟩]

def optimizedRebased32LayoutFactor2 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨87,by decide⟩
    | 1 => ⟨98,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine2 : Affine 134 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨87,by decide⟩, .linear (-4) ⟨98,by decide⟩]

def optimizedRebased32LayoutFactor3 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨109,by decide⟩
    | 1 => ⟨120,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine3 : Affine 134 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨109,by decide⟩, .linear (-4) ⟨120,by decide⟩]

def optimizedRebased32LayoutFactor4 : XagMaterializedFactor 134 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨131,by decide⟩
    | 1 => ⟨132,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine4 : Affine 134 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨131,by decide⟩, .linear (-4) ⟨132,by decide⟩]

def optimizedRebased32LayoutFactor5 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨6,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨133,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine5 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (2) ⟨133,by decide⟩]

def optimizedRebased32LayoutFactor6 : XagMaterializedFactor 134 :=
  ⟨[⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨66,by decide⟩
    | 1 => ⟨67,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine6 : Affine 134 :=
  [.linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨66,by decide⟩, .linear (-4) ⟨67,by decide⟩]

def optimizedRebased32LayoutFactor7 : XagMaterializedFactor 134 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨68,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine7 : Affine 134 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨68,by decide⟩]

def optimizedRebased32LayoutFactor8 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨69,by decide⟩
    | 1 => ⟨70,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine8 : Affine 134 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨69,by decide⟩, .linear (-4) ⟨70,by decide⟩]

def optimizedRebased32LayoutFactor9 : XagMaterializedFactor 134 :=
  ⟨[⟨1,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨71,by decide⟩
    | 1 => ⟨72,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine9 : Affine 134 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨71,by decide⟩, .linear (-4) ⟨72,by decide⟩]

def optimizedRebased32LayoutFactor10 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨73,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine10 : Affine 134 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (-2) ⟨73,by decide⟩]

def optimizedRebased32LayoutFactor11 : XagMaterializedFactor 134 :=
  ⟨[⟨1,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨74,by decide⟩
    | 1 => ⟨75,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine11 : Affine 134 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨74,by decide⟩, .linear (-4) ⟨75,by decide⟩]

def optimizedRebased32LayoutFactor12 : XagMaterializedFactor 134 :=
  ⟨[⟨3,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨77,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine12 : Affine 134 :=
  [.linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨77,by decide⟩]

def optimizedRebased32LayoutFactor13 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨78,by decide⟩
    | 1 => ⟨79,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine13 : Affine 134 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨78,by decide⟩, .linear (-4) ⟨79,by decide⟩]

def optimizedRebased32LayoutFactor14 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨80,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine14 : Affine 134 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨80,by decide⟩]

def optimizedRebased32LayoutFactor15 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨81,by decide⟩
    | 1 => ⟨82,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine15 : Affine 134 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨81,by decide⟩, .linear (-4) ⟨82,by decide⟩]

def optimizedRebased32LayoutFactor16 : XagMaterializedFactor 134 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨1,by decide⟩, ⟨5,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨83,by decide⟩
    | 1 => ⟨84,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine16 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨16,by decide⟩, .linear (-1) ⟨17,by decide⟩, .linear (-1) ⟨44,by decide⟩, .linear (-1) ⟨45,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨5,by decide⟩, .linear (2) ⟨83,by decide⟩, .linear (4) ⟨84,by decide⟩]

def optimizedRebased32LayoutFactor17 : XagMaterializedFactor 134 :=
  ⟨[⟨39,by decide⟩, ⟨42,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨0,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨85,by decide⟩
    | 1 => ⟨86,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine17 : Affine 134 :=
  [.linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨85,by decide⟩, .linear (-4) ⟨86,by decide⟩]

def optimizedRebased32LayoutFactor18 : XagMaterializedFactor 134 :=
  ⟨[⟨17,by decide⟩, ⟨28,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨88,by decide⟩
    | 1 => ⟨89,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine18 : Affine 134 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (-2) ⟨88,by decide⟩, .linear (-4) ⟨89,by decide⟩]

def optimizedRebased32LayoutFactor19 : XagMaterializedFactor 134 :=
  ⟨[⟨42,by decide⟩, ⟨43,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨47,by decide⟩, ⟨6,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨90,by decide⟩
    | 1 => ⟨91,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine19 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨42,by decide⟩, .linear (-1) ⟨43,by decide⟩, .linear (-1) ⟨45,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨47,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (2) ⟨90,by decide⟩, .linear (4) ⟨91,by decide⟩]

def optimizedRebased32LayoutFactor20 : XagMaterializedFactor 134 :=
  ⟨[⟨42,by decide⟩, ⟨43,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨92,by decide⟩
    | 1 => ⟨93,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine20 : Affine 134 :=
  [.linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨92,by decide⟩, .linear (-4) ⟨93,by decide⟩]

def optimizedRebased32LayoutFactor21 : XagMaterializedFactor 134 :=
  ⟨[⟨16,by decide⟩, ⟨28,by decide⟩, ⟨39,by decide⟩, ⟨43,by decide⟩, ⟨47,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨94,by decide⟩
    | 1 => ⟨95,by decide⟩
    | 2 => ⟨96,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine21 : Affine 134 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨47,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨94,by decide⟩, .linear (-4) ⟨95,by decide⟩, .linear (-8) ⟨96,by decide⟩]

def optimizedRebased32LayoutFactor22 : XagMaterializedFactor 134 :=
  ⟨[⟨39,by decide⟩, ⟨43,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨0,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨97,by decide⟩
    | 1 => ⟨99,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine22 : Affine 134 :=
  [.linear (1) ⟨39,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (-2) ⟨97,by decide⟩, .linear (-4) ⟨99,by decide⟩]

def optimizedRebased32LayoutFactor23 : XagMaterializedFactor 134 :=
  ⟨[⟨19,by decide⟩, ⟨47,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨100,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine23 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨19,by decide⟩, .linear (-1) ⟨47,by decide⟩, .linear (2) ⟨100,by decide⟩]

def optimizedRebased32LayoutFactor24 : XagMaterializedFactor 134 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨18,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨1,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨101,by decide⟩
    | 1 => ⟨102,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine24 : Affine 134 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨101,by decide⟩, .linear (-4) ⟨102,by decide⟩]

def optimizedRebased32LayoutFactor25 : XagMaterializedFactor 134 :=
  ⟨[⟨20,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨47,by decide⟩, ⟨6,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨103,by decide⟩
    | 1 => ⟨104,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine25 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨20,by decide⟩, .linear (-1) ⟨42,by decide⟩, .linear (-1) ⟨43,by decide⟩, .linear (-1) ⟨45,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨47,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (2) ⟨103,by decide⟩, .linear (4) ⟨104,by decide⟩]

def optimizedRebased32LayoutFactor26 : XagMaterializedFactor 134 :=
  ⟨[⟨20,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨0,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨105,by decide⟩
    | 1 => ⟨106,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine26 : Affine 134 :=
  [.linear (1) ⟨20,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨105,by decide⟩, .linear (-4) ⟨106,by decide⟩]

def optimizedRebased32LayoutFactor27 : XagMaterializedFactor 134 :=
  ⟨[⟨19,by decide⟩, ⟨20,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨107,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine27 : Affine 134 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (-2) ⟨107,by decide⟩]

def optimizedRebased32LayoutFactor28 : XagMaterializedFactor 134 :=
  ⟨[⟨19,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨0,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨108,by decide⟩
    | 1 => ⟨110,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine28 : Affine 134 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨108,by decide⟩, .linear (-4) ⟨110,by decide⟩]

def optimizedRebased32LayoutFactor29 : XagMaterializedFactor 134 :=
  ⟨[⟨17,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨111,by decide⟩
    | 1 => ⟨112,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine29 : Affine 134 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (-2) ⟨111,by decide⟩, .linear (-4) ⟨112,by decide⟩]

def optimizedRebased32LayoutFactor30 : XagMaterializedFactor 134 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨113,by decide⟩
    | 1 => ⟨114,by decide⟩
    | 2 => ⟨115,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine30 : Affine 134 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨113,by decide⟩, .linear (-4) ⟨114,by decide⟩, .linear (-8) ⟨115,by decide⟩]

def optimizedRebased32LayoutFactor31 : XagMaterializedFactor 134 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨116,by decide⟩
    | 1 => ⟨117,by decide⟩
    | 2 => ⟨118,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine31 : Affine 134 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨116,by decide⟩, .linear (-4) ⟨117,by decide⟩, .linear (-8) ⟨118,by decide⟩]

def optimizedRebased32LayoutFactor32 : XagMaterializedFactor 134 :=
  ⟨[⟨17,by decide⟩, ⟨20,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨2,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨119,by decide⟩
    | 1 => ⟨121,by decide⟩
    | 2 => ⟨122,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine32 : Affine 134 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨119,by decide⟩, .linear (-4) ⟨121,by decide⟩, .linear (-8) ⟨122,by decide⟩]

def optimizedRebased32LayoutFactor33 : XagMaterializedFactor 134 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨20,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨123,by decide⟩
    | 1 => ⟨124,by decide⟩
    | 2 => ⟨125,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine33 : Affine 134 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨123,by decide⟩, .linear (-4) ⟨124,by decide⟩, .linear (-8) ⟨125,by decide⟩]

def optimizedRebased32LayoutFactor34 : XagMaterializedFactor 134 :=
  ⟨[⟨20,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨126,by decide⟩
    | 1 => ⟨127,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine34 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨20,by decide⟩, .linear (-1) ⟨39,by decide⟩, .linear (-1) ⟨42,by decide⟩, .linear (-1) ⟨44,by decide⟩, .linear (-1) ⟨45,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨5,by decide⟩, .linear (2) ⟨126,by decide⟩, .linear (4) ⟨127,by decide⟩]

def optimizedRebased32LayoutFactor35 : XagMaterializedFactor 134 :=
  ⟨[⟨0,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨128,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine35 : Affine 134 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨128,by decide⟩]

def optimizedRebased32LayoutFactor36 : XagMaterializedFactor 134 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨129,by decide⟩
    | 1 => ⟨130,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine36 : Affine 134 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨129,by decide⟩, .linear (-4) ⟨130,by decide⟩]

def optimizedRebased32LayoutFactor37 : XagMaterializedFactor 134 :=
  ⟨[⟨7,by decide⟩], false, fun i => match i.val with
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine37 : Affine 134 :=
  [.linear (1) ⟨7,by decide⟩]

def optimizedRebased32LayoutFactor38 : XagMaterializedFactor 134 :=
  ⟨[⟨6,by decide⟩], true, fun i => match i.val with
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32LayoutSourceAffine38 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨6,by decide⟩]

def optimizedRebased32LayoutFactorAt (i : Fin 39) : XagMaterializedFactor 134 :=
  match i.val with
  | 0 => optimizedRebased32LayoutFactor0
  | 1 => optimizedRebased32LayoutFactor1
  | 2 => optimizedRebased32LayoutFactor2
  | 3 => optimizedRebased32LayoutFactor3
  | 4 => optimizedRebased32LayoutFactor4
  | 5 => optimizedRebased32LayoutFactor5
  | 6 => optimizedRebased32LayoutFactor6
  | 7 => optimizedRebased32LayoutFactor7
  | 8 => optimizedRebased32LayoutFactor8
  | 9 => optimizedRebased32LayoutFactor9
  | 10 => optimizedRebased32LayoutFactor10
  | 11 => optimizedRebased32LayoutFactor11
  | 12 => optimizedRebased32LayoutFactor12
  | 13 => optimizedRebased32LayoutFactor13
  | 14 => optimizedRebased32LayoutFactor14
  | 15 => optimizedRebased32LayoutFactor15
  | 16 => optimizedRebased32LayoutFactor16
  | 17 => optimizedRebased32LayoutFactor17
  | 18 => optimizedRebased32LayoutFactor18
  | 19 => optimizedRebased32LayoutFactor19
  | 20 => optimizedRebased32LayoutFactor20
  | 21 => optimizedRebased32LayoutFactor21
  | 22 => optimizedRebased32LayoutFactor22
  | 23 => optimizedRebased32LayoutFactor23
  | 24 => optimizedRebased32LayoutFactor24
  | 25 => optimizedRebased32LayoutFactor25
  | 26 => optimizedRebased32LayoutFactor26
  | 27 => optimizedRebased32LayoutFactor27
  | 28 => optimizedRebased32LayoutFactor28
  | 29 => optimizedRebased32LayoutFactor29
  | 30 => optimizedRebased32LayoutFactor30
  | 31 => optimizedRebased32LayoutFactor31
  | 32 => optimizedRebased32LayoutFactor32
  | 33 => optimizedRebased32LayoutFactor33
  | 34 => optimizedRebased32LayoutFactor34
  | 35 => optimizedRebased32LayoutFactor35
  | 36 => optimizedRebased32LayoutFactor36
  | 37 => optimizedRebased32LayoutFactor37
  | 38 => optimizedRebased32LayoutFactor38
  | _ => optimizedRebased32LayoutFactor0

def optimizedRebased32LayoutSourceAffineAt (i : Fin 39) : Affine 134 :=
  match i.val with
  | 0 => optimizedRebased32LayoutSourceAffine0
  | 1 => optimizedRebased32LayoutSourceAffine1
  | 2 => optimizedRebased32LayoutSourceAffine2
  | 3 => optimizedRebased32LayoutSourceAffine3
  | 4 => optimizedRebased32LayoutSourceAffine4
  | 5 => optimizedRebased32LayoutSourceAffine5
  | 6 => optimizedRebased32LayoutSourceAffine6
  | 7 => optimizedRebased32LayoutSourceAffine7
  | 8 => optimizedRebased32LayoutSourceAffine8
  | 9 => optimizedRebased32LayoutSourceAffine9
  | 10 => optimizedRebased32LayoutSourceAffine10
  | 11 => optimizedRebased32LayoutSourceAffine11
  | 12 => optimizedRebased32LayoutSourceAffine12
  | 13 => optimizedRebased32LayoutSourceAffine13
  | 14 => optimizedRebased32LayoutSourceAffine14
  | 15 => optimizedRebased32LayoutSourceAffine15
  | 16 => optimizedRebased32LayoutSourceAffine16
  | 17 => optimizedRebased32LayoutSourceAffine17
  | 18 => optimizedRebased32LayoutSourceAffine18
  | 19 => optimizedRebased32LayoutSourceAffine19
  | 20 => optimizedRebased32LayoutSourceAffine20
  | 21 => optimizedRebased32LayoutSourceAffine21
  | 22 => optimizedRebased32LayoutSourceAffine22
  | 23 => optimizedRebased32LayoutSourceAffine23
  | 24 => optimizedRebased32LayoutSourceAffine24
  | 25 => optimizedRebased32LayoutSourceAffine25
  | 26 => optimizedRebased32LayoutSourceAffine26
  | 27 => optimizedRebased32LayoutSourceAffine27
  | 28 => optimizedRebased32LayoutSourceAffine28
  | 29 => optimizedRebased32LayoutSourceAffine29
  | 30 => optimizedRebased32LayoutSourceAffine30
  | 31 => optimizedRebased32LayoutSourceAffine31
  | 32 => optimizedRebased32LayoutSourceAffine32
  | 33 => optimizedRebased32LayoutSourceAffine33
  | 34 => optimizedRebased32LayoutSourceAffine34
  | 35 => optimizedRebased32LayoutSourceAffine35
  | 36 => optimizedRebased32LayoutSourceAffine36
  | 37 => optimizedRebased32LayoutSourceAffine37
  | 38 => optimizedRebased32LayoutSourceAffine38
  | _ => optimizedRebased32LayoutSourceAffine0

def optimizedRebased32LayoutFactorCoefficientCertificate (i : Fin 39) : Prop :=
  xagAffineConstant (optimizedRebased32LayoutSourceAffineAt i)=xagAffineConstant (xagFactorAffine (optimizedRebased32LayoutFactorAt i)) ∧
  (∀ j : Fin 134, xagAffineLinear (optimizedRebased32LayoutSourceAffineAt i) j=xagAffineLinear (xagFactorAffine (optimizedRebased32LayoutFactorAt i)) j)
instance (i : Fin 39) : Decidable (optimizedRebased32LayoutFactorCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

theorem optimized_rebased32_layout_factor_coefficients : ∀ i : Fin 39, optimizedRebased32LayoutFactorCoefficientCertificate i := by
  decide

theorem optimized_rebased32_layout_factor_source_affine_eval (i : Fin 39) (z : Assignment 134) :
    affineEval (optimizedRebased32LayoutSourceAffineAt i) z=affineEval (xagFactorAffine (optimizedRebased32LayoutFactorAt i)) z := by
  have h := optimized_rebased32_layout_factor_coefficients i
  exact xag_affine_coefficient_extensional _ _ h.1 h.2 z

def optimizedRebased32LayoutCache : List (XagMaterializedFactor 134) :=
  [optimizedRebased32LayoutFactor0, optimizedRebased32LayoutFactor1, optimizedRebased32LayoutFactor2, optimizedRebased32LayoutFactor3, optimizedRebased32LayoutFactor4, optimizedRebased32LayoutFactor5, optimizedRebased32LayoutFactor6, optimizedRebased32LayoutFactor7, optimizedRebased32LayoutFactor8, optimizedRebased32LayoutFactor9, optimizedRebased32LayoutFactor10, optimizedRebased32LayoutFactor11, optimizedRebased32LayoutFactor12, optimizedRebased32LayoutFactor13, optimizedRebased32LayoutFactor14, optimizedRebased32LayoutFactor15, optimizedRebased32LayoutFactor16, optimizedRebased32LayoutFactor17, optimizedRebased32LayoutFactor18, optimizedRebased32LayoutFactor19, optimizedRebased32LayoutFactor20, optimizedRebased32LayoutFactor21, optimizedRebased32LayoutFactor22, optimizedRebased32LayoutFactor23, optimizedRebased32LayoutFactor24, optimizedRebased32LayoutFactor25, optimizedRebased32LayoutFactor26, optimizedRebased32LayoutFactor27, optimizedRebased32LayoutFactor28, optimizedRebased32LayoutFactor29, optimizedRebased32LayoutFactor30, optimizedRebased32LayoutFactor31, optimizedRebased32LayoutFactor32, optimizedRebased32LayoutFactor33, optimizedRebased32LayoutFactor34, optimizedRebased32LayoutFactor35, optimizedRebased32LayoutFactor36]

def optimizedRebased32LayoutGates : List (XagFactoredGate 134) :=
  [
    ⟨optimizedRebased32LayoutFactor0, optimizedRebased32LayoutFactor1, ⟨16,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor2, optimizedRebased32LayoutFactor3, ⟨17,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor4, optimizedRebased32LayoutFactor37, ⟨28,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor5, optimizedRebased32LayoutFactor6, ⟨39,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor7, optimizedRebased32LayoutFactor38, ⟨42,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor8, optimizedRebased32LayoutFactor9, ⟨43,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor10, optimizedRebased32LayoutFactor11, ⟨44,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor12, optimizedRebased32LayoutFactor13, ⟨45,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor14, optimizedRebased32LayoutFactor15, ⟨46,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor16, optimizedRebased32LayoutFactor17, ⟨47,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor18, optimizedRebased32LayoutFactor19, ⟨18,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor20, optimizedRebased32LayoutFactor21, ⟨19,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor22, optimizedRebased32LayoutFactor23, ⟨20,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor24, optimizedRebased32LayoutFactor25, ⟨21,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor26, optimizedRebased32LayoutFactor0, ⟨22,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor27, optimizedRebased32LayoutFactor3, ⟨23,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor28, optimizedRebased32LayoutFactor37, ⟨24,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor29, optimizedRebased32LayoutFactor6, ⟨25,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor30, optimizedRebased32LayoutFactor7, ⟨26,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor24, optimizedRebased32LayoutFactor9, ⟨27,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor31, optimizedRebased32LayoutFactor11, ⟨29,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor32, optimizedRebased32LayoutFactor13, ⟨30,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor33, optimizedRebased32LayoutFactor15, ⟨31,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor26, optimizedRebased32LayoutFactor34, ⟨32,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor27, optimizedRebased32LayoutFactor2, ⟨33,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor28, optimizedRebased32LayoutFactor4, ⟨34,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor29, optimizedRebased32LayoutFactor35, ⟨35,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor30, optimizedRebased32LayoutFactor36, ⟨36,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor24, optimizedRebased32LayoutFactor8, ⟨37,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor31, optimizedRebased32LayoutFactor10, ⟨38,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor32, optimizedRebased32LayoutFactor12, ⟨40,by decide⟩⟩,
    ⟨optimizedRebased32LayoutFactor33, optimizedRebased32LayoutFactor14, ⟨41,by decide⟩⟩
  ]

theorem optimized_rebased32_layout_source_cache_coverage : XagFactoredGatesCovered optimizedRebased32LayoutCache optimizedRebased32LayoutGates := by
  simp [XagFactoredGatesCovered,optimizedRebased32LayoutCache,optimizedRebased32LayoutGates,optimizedRebased32LayoutFactor37, optimizedRebased32LayoutFactor38]

theorem optimized_rebased32_layout_source_atom_nonnegative (z : Assignment 134) (hc : XagFactorCacheValid optimizedRebased32LayoutCache z) :
    0 ≤ termsEval (xagFactoredAtomTerms optimizedRebased32LayoutGates) z := by
  exact xag_factored_atom_nonnegative optimizedRebased32LayoutCache optimizedRebased32LayoutGates z optimized_rebased32_layout_source_cache_coverage hc

theorem optimized_rebased32_layout_source_atom_zero_iff (z : Assignment 134) (hc : XagFactorCacheValid optimizedRebased32LayoutCache z) :
    termsEval (xagFactoredAtomTerms optimizedRebased32LayoutGates) z=0 ↔
      ∀ g ∈ optimizedRebased32LayoutGates, z g.output=(xagFactorParity g.left z && xagFactorParity g.right z) := by
  exact xag_factored_atom_zero_iff optimizedRebased32LayoutCache optimizedRebased32LayoutGates z optimized_rebased32_layout_source_cache_coverage hc

end CryptoQUBO
