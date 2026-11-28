module
public import CryptoQUBO.XagFactoredProgram
public import CryptoQUBO.XagAffineCoefficients
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

-- Literal source cache factors; coefficient certificates cover every physical coordinate.
def optimizedForward32LayoutFactor0 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨64,by decide⟩
    | 1 => ⟨65,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine0 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨64,by decide⟩, .linear (-4) ⟨65,by decide⟩]

def optimizedForward32LayoutFactor1 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨76,by decide⟩
    | 1 => ⟨87,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine1 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨76,by decide⟩, .linear (-4) ⟨87,by decide⟩]

def optimizedForward32LayoutFactor2 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨98,by decide⟩
    | 1 => ⟨109,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine2 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨98,by decide⟩, .linear (-4) ⟨109,by decide⟩]

def optimizedForward32LayoutFactor3 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨120,by decide⟩
    | 1 => ⟨131,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine3 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨120,by decide⟩, .linear (-4) ⟨131,by decide⟩]

def optimizedForward32LayoutFactor4 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨139,by decide⟩
    | 1 => ⟨140,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine4 : Affine 141 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨139,by decide⟩, .linear (-4) ⟨140,by decide⟩]

def optimizedForward32LayoutFactor5 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨66,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine5 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨66,by decide⟩]

def optimizedForward32LayoutFactor6 : XagMaterializedFactor 141 :=
  ⟨[⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨67,by decide⟩
    | 1 => ⟨68,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine6 : Affine 141 :=
  [.linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨67,by decide⟩, .linear (-4) ⟨68,by decide⟩]

def optimizedForward32LayoutFactor7 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨69,by decide⟩
    | 1 => ⟨70,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine7 : Affine 141 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨69,by decide⟩, .linear (-4) ⟨70,by decide⟩]

def optimizedForward32LayoutFactor8 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨71,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine8 : Affine 141 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨71,by decide⟩]

def optimizedForward32LayoutFactor9 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨72,by decide⟩
    | 1 => ⟨73,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine9 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨72,by decide⟩, .linear (-4) ⟨73,by decide⟩]

def optimizedForward32LayoutFactor10 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨74,by decide⟩
    | 1 => ⟨75,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine10 : Affine 141 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨74,by decide⟩, .linear (-4) ⟨75,by decide⟩]

def optimizedForward32LayoutFactor11 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨77,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine11 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (-2) ⟨77,by decide⟩]

def optimizedForward32LayoutFactor12 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨78,by decide⟩
    | 1 => ⟨79,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine12 : Affine 141 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨78,by decide⟩, .linear (-4) ⟨79,by decide⟩]

def optimizedForward32LayoutFactor13 : XagMaterializedFactor 141 :=
  ⟨[⟨3,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨80,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine13 : Affine 141 :=
  [.linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨80,by decide⟩]

def optimizedForward32LayoutFactor14 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨81,by decide⟩
    | 1 => ⟨82,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine14 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨81,by decide⟩, .linear (-4) ⟨82,by decide⟩]

def optimizedForward32LayoutFactor15 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨83,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine15 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨83,by decide⟩]

def optimizedForward32LayoutFactor16 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨84,by decide⟩
    | 1 => ⟨85,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine16 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨84,by decide⟩, .linear (-4) ⟨85,by decide⟩]

def optimizedForward32LayoutFactor17 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨86,by decide⟩
    | 1 => ⟨88,by decide⟩
    | 2 => ⟨89,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine17 : Affine 141 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨86,by decide⟩, .linear (-4) ⟨88,by decide⟩, .linear (-8) ⟨89,by decide⟩]

def optimizedForward32LayoutFactor18 : XagMaterializedFactor 141 :=
  ⟨[⟨39,by decide⟩, ⟨42,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨90,by decide⟩
    | 1 => ⟨91,by decide⟩
    | 2 => ⟨92,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine18 : Affine 141 :=
  [.linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨90,by decide⟩, .linear (-4) ⟨91,by decide⟩, .linear (-8) ⟨92,by decide⟩]

def optimizedForward32LayoutFactor19 : XagMaterializedFactor 141 :=
  ⟨[⟨17,by decide⟩, ⟨28,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨93,by decide⟩
    | 1 => ⟨94,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine19 : Affine 141 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (-2) ⟨93,by decide⟩, .linear (-4) ⟨94,by decide⟩]

def optimizedForward32LayoutFactor20 : XagMaterializedFactor 141 :=
  ⟨[⟨39,by decide⟩, ⟨43,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨47,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨95,by decide⟩
    | 1 => ⟨96,by decide⟩
    | 2 => ⟨97,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine20 : Affine 141 :=
  [.linear (1) ⟨39,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨47,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨95,by decide⟩, .linear (-4) ⟨96,by decide⟩, .linear (-8) ⟨97,by decide⟩]

def optimizedForward32LayoutFactor21 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨28,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨47,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨99,by decide⟩
    | 1 => ⟨100,by decide⟩
    | 2 => ⟨101,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine21 : Affine 141 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨47,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨99,by decide⟩, .linear (-4) ⟨100,by decide⟩, .linear (-8) ⟨101,by decide⟩]

def optimizedForward32LayoutFactor22 : XagMaterializedFactor 141 :=
  ⟨[⟨42,by decide⟩, ⟨43,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨102,by decide⟩
    | 1 => ⟨103,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine22 : Affine 141 :=
  [.linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨102,by decide⟩, .linear (-4) ⟨103,by decide⟩]

def optimizedForward32LayoutFactor23 : XagMaterializedFactor 141 :=
  ⟨[⟨39,by decide⟩, ⟨43,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨104,by decide⟩
    | 1 => ⟨105,by decide⟩
    | 2 => ⟨106,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine23 : Affine 141 :=
  [.linear (1) ⟨39,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨104,by decide⟩, .linear (-4) ⟨105,by decide⟩, .linear (-8) ⟨106,by decide⟩]

def optimizedForward32LayoutFactor24 : XagMaterializedFactor 141 :=
  ⟨[⟨19,by decide⟩, ⟨47,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨107,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine24 : Affine 141 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨47,by decide⟩, .linear (-2) ⟨107,by decide⟩]

def optimizedForward32LayoutFactor25 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨28,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨108,by decide⟩
    | 1 => ⟨110,by decide⟩
    | 2 => ⟨111,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine25 : Affine 141 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨108,by decide⟩, .linear (-4) ⟨110,by decide⟩, .linear (-8) ⟨111,by decide⟩]

def optimizedForward32LayoutFactor26 : XagMaterializedFactor 141 :=
  ⟨[⟨20,by decide⟩, ⟨39,by decide⟩, ⟨43,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨47,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨112,by decide⟩
    | 1 => ⟨113,by decide⟩
    | 2 => ⟨114,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine26 : Affine 141 :=
  [.linear (1) ⟨20,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨47,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨112,by decide⟩, .linear (-4) ⟨113,by decide⟩, .linear (-8) ⟨114,by decide⟩]

def optimizedForward32LayoutFactor27 : XagMaterializedFactor 141 :=
  ⟨[⟨20,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨115,by decide⟩
    | 1 => ⟨116,by decide⟩
    | 2 => ⟨117,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine27 : Affine 141 :=
  [.linear (1) ⟨20,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨115,by decide⟩, .linear (-4) ⟨116,by decide⟩, .linear (-8) ⟨117,by decide⟩]

def optimizedForward32LayoutFactor28 : XagMaterializedFactor 141 :=
  ⟨[⟨19,by decide⟩, ⟨20,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨118,by decide⟩
    | 1 => ⟨119,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine28 : Affine 141 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨118,by decide⟩, .linear (-4) ⟨119,by decide⟩]

def optimizedForward32LayoutFactor29 : XagMaterializedFactor 141 :=
  ⟨[⟨19,by decide⟩, ⟨39,by decide⟩, ⟨43,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨121,by decide⟩
    | 1 => ⟨122,by decide⟩
    | 2 => ⟨123,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine29 : Affine 141 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨121,by decide⟩, .linear (-4) ⟨122,by decide⟩, .linear (-8) ⟨123,by decide⟩]

def optimizedForward32LayoutFactor30 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨18,by decide⟩, ⟨21,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨124,by decide⟩
    | 1 => ⟨125,by decide⟩
    | 2 => ⟨126,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine30 : Affine 141 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨124,by decide⟩, .linear (-4) ⟨125,by decide⟩, .linear (-8) ⟨126,by decide⟩]

def optimizedForward32LayoutFactor31 : XagMaterializedFactor 141 :=
  ⟨[⟨17,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨127,by decide⟩
    | 1 => ⟨128,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine31 : Affine 141 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨46,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (-2) ⟨127,by decide⟩, .linear (-4) ⟨128,by decide⟩]

def optimizedForward32LayoutFactor32 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨28,by decide⟩, ⟨39,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨129,by decide⟩
    | 1 => ⟨130,by decide⟩
    | 2 => ⟨132,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine32 : Affine 141 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (-2) ⟨129,by decide⟩, .linear (-4) ⟨130,by decide⟩, .linear (-8) ⟨132,by decide⟩]

def optimizedForward32LayoutFactor33 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨18,by decide⟩, ⟨20,by decide⟩, ⟨21,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨133,by decide⟩
    | 1 => ⟨134,by decide⟩
    | 2 => ⟨135,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine33 : Affine 141 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨133,by decide⟩, .linear (-4) ⟨134,by decide⟩, .linear (-8) ⟨135,by decide⟩]

def optimizedForward32LayoutFactor34 : XagMaterializedFactor 141 :=
  ⟨[⟨17,by decide⟩, ⟨19,by decide⟩, ⟨20,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨136,by decide⟩
    | 1 => ⟨137,by decide⟩
    | 2 => ⟨138,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine34 : Affine 141 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨136,by decide⟩, .linear (-4) ⟨137,by decide⟩, .linear (-8) ⟨138,by decide⟩]

def optimizedForward32LayoutFactor35 : XagMaterializedFactor 141 :=
  ⟨[⟨7,by decide⟩], false, fun i => match i.val with
    | _ => ⟨0,by decide⟩⟩
def optimizedForward32LayoutSourceAffine35 : Affine 141 :=
  [.linear (1) ⟨7,by decide⟩]

def optimizedForward32LayoutFactorAt (i : Fin 36) : XagMaterializedFactor 141 :=
  match i.val with
  | 0 => optimizedForward32LayoutFactor0
  | 1 => optimizedForward32LayoutFactor1
  | 2 => optimizedForward32LayoutFactor2
  | 3 => optimizedForward32LayoutFactor3
  | 4 => optimizedForward32LayoutFactor4
  | 5 => optimizedForward32LayoutFactor5
  | 6 => optimizedForward32LayoutFactor6
  | 7 => optimizedForward32LayoutFactor7
  | 8 => optimizedForward32LayoutFactor8
  | 9 => optimizedForward32LayoutFactor9
  | 10 => optimizedForward32LayoutFactor10
  | 11 => optimizedForward32LayoutFactor11
  | 12 => optimizedForward32LayoutFactor12
  | 13 => optimizedForward32LayoutFactor13
  | 14 => optimizedForward32LayoutFactor14
  | 15 => optimizedForward32LayoutFactor15
  | 16 => optimizedForward32LayoutFactor16
  | 17 => optimizedForward32LayoutFactor17
  | 18 => optimizedForward32LayoutFactor18
  | 19 => optimizedForward32LayoutFactor19
  | 20 => optimizedForward32LayoutFactor20
  | 21 => optimizedForward32LayoutFactor21
  | 22 => optimizedForward32LayoutFactor22
  | 23 => optimizedForward32LayoutFactor23
  | 24 => optimizedForward32LayoutFactor24
  | 25 => optimizedForward32LayoutFactor25
  | 26 => optimizedForward32LayoutFactor26
  | 27 => optimizedForward32LayoutFactor27
  | 28 => optimizedForward32LayoutFactor28
  | 29 => optimizedForward32LayoutFactor29
  | 30 => optimizedForward32LayoutFactor30
  | 31 => optimizedForward32LayoutFactor31
  | 32 => optimizedForward32LayoutFactor32
  | 33 => optimizedForward32LayoutFactor33
  | 34 => optimizedForward32LayoutFactor34
  | 35 => optimizedForward32LayoutFactor35
  | _ => optimizedForward32LayoutFactor0

def optimizedForward32LayoutSourceAffineAt (i : Fin 36) : Affine 141 :=
  match i.val with
  | 0 => optimizedForward32LayoutSourceAffine0
  | 1 => optimizedForward32LayoutSourceAffine1
  | 2 => optimizedForward32LayoutSourceAffine2
  | 3 => optimizedForward32LayoutSourceAffine3
  | 4 => optimizedForward32LayoutSourceAffine4
  | 5 => optimizedForward32LayoutSourceAffine5
  | 6 => optimizedForward32LayoutSourceAffine6
  | 7 => optimizedForward32LayoutSourceAffine7
  | 8 => optimizedForward32LayoutSourceAffine8
  | 9 => optimizedForward32LayoutSourceAffine9
  | 10 => optimizedForward32LayoutSourceAffine10
  | 11 => optimizedForward32LayoutSourceAffine11
  | 12 => optimizedForward32LayoutSourceAffine12
  | 13 => optimizedForward32LayoutSourceAffine13
  | 14 => optimizedForward32LayoutSourceAffine14
  | 15 => optimizedForward32LayoutSourceAffine15
  | 16 => optimizedForward32LayoutSourceAffine16
  | 17 => optimizedForward32LayoutSourceAffine17
  | 18 => optimizedForward32LayoutSourceAffine18
  | 19 => optimizedForward32LayoutSourceAffine19
  | 20 => optimizedForward32LayoutSourceAffine20
  | 21 => optimizedForward32LayoutSourceAffine21
  | 22 => optimizedForward32LayoutSourceAffine22
  | 23 => optimizedForward32LayoutSourceAffine23
  | 24 => optimizedForward32LayoutSourceAffine24
  | 25 => optimizedForward32LayoutSourceAffine25
  | 26 => optimizedForward32LayoutSourceAffine26
  | 27 => optimizedForward32LayoutSourceAffine27
  | 28 => optimizedForward32LayoutSourceAffine28
  | 29 => optimizedForward32LayoutSourceAffine29
  | 30 => optimizedForward32LayoutSourceAffine30
  | 31 => optimizedForward32LayoutSourceAffine31
  | 32 => optimizedForward32LayoutSourceAffine32
  | 33 => optimizedForward32LayoutSourceAffine33
  | 34 => optimizedForward32LayoutSourceAffine34
  | 35 => optimizedForward32LayoutSourceAffine35
  | _ => optimizedForward32LayoutSourceAffine0

def optimizedForward32LayoutFactorCoefficientCertificate (i : Fin 36) : Prop :=
  xagAffineConstant (optimizedForward32LayoutSourceAffineAt i)=xagAffineConstant (xagFactorAffine (optimizedForward32LayoutFactorAt i)) ∧
  (∀ j : Fin 141, xagAffineLinear (optimizedForward32LayoutSourceAffineAt i) j=xagAffineLinear (xagFactorAffine (optimizedForward32LayoutFactorAt i)) j)
instance (i : Fin 36) : Decidable (optimizedForward32LayoutFactorCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

theorem optimized_forward32_layout_factor_coefficients : ∀ i : Fin 36, optimizedForward32LayoutFactorCoefficientCertificate i := by
  decide

theorem optimized_forward32_layout_factor_source_affine_eval (i : Fin 36) (z : Assignment 141) :
    affineEval (optimizedForward32LayoutSourceAffineAt i) z=affineEval (xagFactorAffine (optimizedForward32LayoutFactorAt i)) z := by
  have h := optimized_forward32_layout_factor_coefficients i
  exact xag_affine_coefficient_extensional _ _ h.1 h.2 z

def optimizedForward32LayoutCache : List (XagMaterializedFactor 141) :=
  [optimizedForward32LayoutFactor0, optimizedForward32LayoutFactor1, optimizedForward32LayoutFactor2, optimizedForward32LayoutFactor3, optimizedForward32LayoutFactor4, optimizedForward32LayoutFactor5, optimizedForward32LayoutFactor6, optimizedForward32LayoutFactor7, optimizedForward32LayoutFactor8, optimizedForward32LayoutFactor9, optimizedForward32LayoutFactor10, optimizedForward32LayoutFactor11, optimizedForward32LayoutFactor12, optimizedForward32LayoutFactor13, optimizedForward32LayoutFactor14, optimizedForward32LayoutFactor15, optimizedForward32LayoutFactor16, optimizedForward32LayoutFactor17, optimizedForward32LayoutFactor18, optimizedForward32LayoutFactor19, optimizedForward32LayoutFactor20, optimizedForward32LayoutFactor21, optimizedForward32LayoutFactor22, optimizedForward32LayoutFactor23, optimizedForward32LayoutFactor24, optimizedForward32LayoutFactor25, optimizedForward32LayoutFactor26, optimizedForward32LayoutFactor27, optimizedForward32LayoutFactor28, optimizedForward32LayoutFactor29, optimizedForward32LayoutFactor30, optimizedForward32LayoutFactor31, optimizedForward32LayoutFactor32, optimizedForward32LayoutFactor33, optimizedForward32LayoutFactor34]

def optimizedForward32LayoutGates : List (XagFactoredGate 141) :=
  [
    ⟨optimizedForward32LayoutFactor0, optimizedForward32LayoutFactor1, ⟨16,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor2, optimizedForward32LayoutFactor3, ⟨17,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor4, optimizedForward32LayoutFactor35, ⟨28,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor5, optimizedForward32LayoutFactor6, ⟨39,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor7, optimizedForward32LayoutFactor8, ⟨42,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor9, optimizedForward32LayoutFactor10, ⟨43,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor11, optimizedForward32LayoutFactor12, ⟨44,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor13, optimizedForward32LayoutFactor14, ⟨45,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor15, optimizedForward32LayoutFactor16, ⟨46,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor17, optimizedForward32LayoutFactor18, ⟨47,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor19, optimizedForward32LayoutFactor20, ⟨18,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor21, optimizedForward32LayoutFactor22, ⟨19,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor23, optimizedForward32LayoutFactor24, ⟨20,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor25, optimizedForward32LayoutFactor26, ⟨21,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor27, optimizedForward32LayoutFactor1, ⟨22,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor28, optimizedForward32LayoutFactor3, ⟨23,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor29, optimizedForward32LayoutFactor35, ⟨24,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor30, optimizedForward32LayoutFactor6, ⟨25,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor31, optimizedForward32LayoutFactor8, ⟨26,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor25, optimizedForward32LayoutFactor10, ⟨27,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor32, optimizedForward32LayoutFactor12, ⟨29,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor33, optimizedForward32LayoutFactor14, ⟨30,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor34, optimizedForward32LayoutFactor16, ⟨31,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor27, optimizedForward32LayoutFactor0, ⟨32,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor28, optimizedForward32LayoutFactor2, ⟨33,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor29, optimizedForward32LayoutFactor4, ⟨34,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor30, optimizedForward32LayoutFactor5, ⟨35,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor31, optimizedForward32LayoutFactor7, ⟨36,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor25, optimizedForward32LayoutFactor9, ⟨37,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor32, optimizedForward32LayoutFactor11, ⟨38,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor33, optimizedForward32LayoutFactor13, ⟨40,by decide⟩⟩,
    ⟨optimizedForward32LayoutFactor34, optimizedForward32LayoutFactor15, ⟨41,by decide⟩⟩
  ]

theorem optimized_forward32_layout_source_cache_coverage : XagFactoredGatesCovered optimizedForward32LayoutCache optimizedForward32LayoutGates := by
  simp [XagFactoredGatesCovered,optimizedForward32LayoutCache,optimizedForward32LayoutGates,optimizedForward32LayoutFactor35]

theorem optimized_forward32_layout_source_atom_nonnegative (z : Assignment 141) (hc : XagFactorCacheValid optimizedForward32LayoutCache z) :
    0 ≤ termsEval (xagFactoredAtomTerms optimizedForward32LayoutGates) z := by
  exact xag_factored_atom_nonnegative optimizedForward32LayoutCache optimizedForward32LayoutGates z optimized_forward32_layout_source_cache_coverage hc

theorem optimized_forward32_layout_source_atom_zero_iff (z : Assignment 141) (hc : XagFactorCacheValid optimizedForward32LayoutCache z) :
    termsEval (xagFactoredAtomTerms optimizedForward32LayoutGates) z=0 ↔
      ∀ g ∈ optimizedForward32LayoutGates, z g.output=(xagFactorParity g.left z && xagFactorParity g.right z) := by
  exact xag_factored_atom_zero_iff optimizedForward32LayoutCache optimizedForward32LayoutGates z optimized_forward32_layout_source_cache_coverage hc

end CryptoQUBO
