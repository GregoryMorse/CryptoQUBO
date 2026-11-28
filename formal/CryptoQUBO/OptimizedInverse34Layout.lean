module
public import CryptoQUBO.XagFactoredProgram
public import CryptoQUBO.XagAffineCoefficients
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

-- Literal source cache factors; coefficient certificates cover every physical coordinate.
def optimizedInverse34LayoutFactor0 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨66,by decide⟩
    | 1 => ⟨67,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine0 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨66,by decide⟩, .linear (4) ⟨67,by decide⟩]

def optimizedInverse34LayoutFactor1 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨78,by decide⟩
    | 1 => ⟨89,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine1 : Affine 141 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨78,by decide⟩, .linear (-4) ⟨89,by decide⟩]

def optimizedInverse34LayoutFactor2 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨100,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine2 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (-2) ⟨100,by decide⟩]

def optimizedInverse34LayoutFactor3 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨111,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine3 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (2) ⟨111,by decide⟩]

def optimizedInverse34LayoutFactor4 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨3,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨122,by decide⟩
    | 1 => ⟨133,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine4 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨122,by decide⟩, .linear (4) ⟨133,by decide⟩]

def optimizedInverse34LayoutFactor5 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨2,by decide⟩, ⟨5,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨139,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine5 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨2,by decide⟩, .linear (-1) ⟨5,by decide⟩, .linear (2) ⟨139,by decide⟩]

def optimizedInverse34LayoutFactor6 : XagMaterializedFactor 141 :=
  ⟨[⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨140,by decide⟩
    | 1 => ⟨68,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine6 : Affine 141 :=
  [.linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-4) ⟨68,by decide⟩, .linear (-2) ⟨140,by decide⟩]

def optimizedInverse34LayoutFactor7 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨69,by decide⟩
    | 1 => ⟨70,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine7 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨2,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (2) ⟨69,by decide⟩, .linear (4) ⟨70,by decide⟩]

def optimizedInverse34LayoutFactor8 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨3,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨71,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine8 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (2) ⟨71,by decide⟩]

def optimizedInverse34LayoutFactor9 : XagMaterializedFactor 141 :=
  ⟨[⟨3,by decide⟩, ⟨4,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨72,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine9 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨72,by decide⟩]

def optimizedInverse34LayoutFactor10 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨73,by decide⟩
    | 1 => ⟨74,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine10 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨73,by decide⟩, .linear (4) ⟨74,by decide⟩]

def optimizedInverse34LayoutFactor11 : XagMaterializedFactor 141 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨75,by decide⟩
    | 1 => ⟨76,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine11 : Affine 141 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨75,by decide⟩, .linear (-4) ⟨76,by decide⟩]

def optimizedInverse34LayoutFactor12 : XagMaterializedFactor 141 :=
  ⟨[⟨3,by decide⟩, ⟨4,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨77,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine12 : Affine 141 :=
  [.linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (-2) ⟨77,by decide⟩]

def optimizedInverse34LayoutFactor13 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨79,by decide⟩
    | 1 => ⟨80,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine13 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨5,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨79,by decide⟩, .linear (4) ⟨80,by decide⟩]

def optimizedInverse34LayoutFactor14 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨81,by decide⟩
    | 1 => ⟨82,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine14 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (2) ⟨81,by decide⟩, .linear (4) ⟨82,by decide⟩]

def optimizedInverse34LayoutFactor15 : XagMaterializedFactor 141 :=
  ⟨[⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨83,by decide⟩
    | 1 => ⟨84,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine15 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (-1) ⟨5,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (2) ⟨83,by decide⟩, .linear (4) ⟨84,by decide⟩]

def optimizedInverse34LayoutFactor16 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨85,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine16 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (2) ⟨85,by decide⟩]

def optimizedInverse34LayoutFactor17 : XagMaterializedFactor 141 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨4,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨86,by decide⟩
    | 1 => ⟨87,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine17 : Affine 141 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨86,by decide⟩, .linear (-4) ⟨87,by decide⟩]

def optimizedInverse34LayoutFactor18 : XagMaterializedFactor 141 :=
  ⟨[⟨39,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨47,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨88,by decide⟩
    | 1 => ⟨90,by decide⟩
    | 2 => ⟨91,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine18 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨39,by decide⟩, .linear (-1) ⟨44,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨47,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨2,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨88,by decide⟩, .linear (4) ⟨90,by decide⟩, .linear (8) ⟨91,by decide⟩]

def optimizedInverse34LayoutFactor19 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨46,by decide⟩, ⟨47,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨92,by decide⟩
    | 1 => ⟨93,by decide⟩
    | 2 => ⟨94,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine19 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨16,by decide⟩, .linear (-1) ⟨17,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨47,by decide⟩, .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (-1) ⟨5,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨92,by decide⟩, .linear (4) ⟨93,by decide⟩, .linear (8) ⟨94,by decide⟩]

def optimizedInverse34LayoutFactor20 : XagMaterializedFactor 141 :=
  ⟨[⟨39,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨48,by decide⟩, ⟨49,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨95,by decide⟩
    | 1 => ⟨96,by decide⟩
    | 2 => ⟨97,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine20 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨39,by decide⟩, .linear (-1) ⟨45,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨48,by decide⟩, .linear (-1) ⟨49,by decide⟩, .linear (-1) ⟨2,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (2) ⟨95,by decide⟩, .linear (4) ⟨96,by decide⟩, .linear (8) ⟨97,by decide⟩]

def optimizedInverse34LayoutFactor21 : XagMaterializedFactor 141 :=
  ⟨[⟨17,by decide⟩, ⟨28,by decide⟩, ⟨47,by decide⟩, ⟨48,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨98,by decide⟩
    | 1 => ⟨99,by decide⟩
    | 2 => ⟨101,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine21 : Affine 141 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨47,by decide⟩, .linear (1) ⟨48,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨98,by decide⟩, .linear (-4) ⟨99,by decide⟩, .linear (-8) ⟨101,by decide⟩]

def optimizedInverse34LayoutFactor22 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨28,by decide⟩, ⟨46,by decide⟩, ⟨48,by decide⟩, ⟨49,by decide⟩, ⟨4,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨102,by decide⟩
    | 1 => ⟨103,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine22 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨16,by decide⟩, .linear (-1) ⟨28,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨48,by decide⟩, .linear (-1) ⟨49,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨102,by decide⟩, .linear (4) ⟨103,by decide⟩]

def optimizedInverse34LayoutFactor23 : XagMaterializedFactor 141 :=
  ⟨[⟨44,by decide⟩, ⟨45,by decide⟩, ⟨47,by decide⟩, ⟨48,by decide⟩, ⟨1,by decide⟩, ⟨4,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨104,by decide⟩
    | 1 => ⟨105,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine23 : Affine 141 :=
  [.linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨47,by decide⟩, .linear (1) ⟨48,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨104,by decide⟩, .linear (-4) ⟨105,by decide⟩]

def optimizedInverse34LayoutFactor24 : XagMaterializedFactor 141 :=
  ⟨[⟨39,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨48,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨106,by decide⟩
    | 1 => ⟨107,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine24 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨39,by decide⟩, .linear (-1) ⟨45,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨48,by decide⟩, .linear (-1) ⟨2,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (2) ⟨106,by decide⟩, .linear (4) ⟨107,by decide⟩]

def optimizedInverse34LayoutFactor25 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨28,by decide⟩, ⟨46,by decide⟩, ⟨48,by decide⟩, ⟨4,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨108,by decide⟩
    | 1 => ⟨109,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine25 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨16,by decide⟩, .linear (-1) ⟨28,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨48,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨108,by decide⟩, .linear (4) ⟨109,by decide⟩]

def optimizedInverse34LayoutFactor26 : XagMaterializedFactor 141 :=
  ⟨[⟨19,by decide⟩, ⟨23,by decide⟩, ⟨39,by decide⟩, ⟨44,by decide⟩, ⟨46,by decide⟩, ⟨47,by decide⟩, ⟨49,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨110,by decide⟩
    | 1 => ⟨112,by decide⟩
    | 2 => ⟨113,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine26 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨19,by decide⟩, .linear (-1) ⟨23,by decide⟩, .linear (-1) ⟨39,by decide⟩, .linear (-1) ⟨44,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨47,by decide⟩, .linear (-1) ⟨49,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨2,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨110,by decide⟩, .linear (4) ⟨112,by decide⟩, .linear (8) ⟨113,by decide⟩]

def optimizedInverse34LayoutFactor27 : XagMaterializedFactor 141 :=
  ⟨[⟨23,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨47,by decide⟩, ⟨48,by decide⟩, ⟨49,by decide⟩, ⟨1,by decide⟩, ⟨4,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨114,by decide⟩
    | 1 => ⟨115,by decide⟩
    | 2 => ⟨116,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine27 : Affine 141 :=
  [.linear (1) ⟨23,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨47,by decide⟩, .linear (1) ⟨48,by decide⟩, .linear (1) ⟨49,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨114,by decide⟩, .linear (-4) ⟨115,by decide⟩, .linear (-8) ⟨116,by decide⟩]

def optimizedInverse34LayoutFactor28 : XagMaterializedFactor 141 :=
  ⟨[⟨19,by decide⟩, ⟨39,by decide⟩, ⟨45,by decide⟩, ⟨46,by decide⟩, ⟨48,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨117,by decide⟩
    | 1 => ⟨118,by decide⟩
    | 2 => ⟨119,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine28 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨19,by decide⟩, .linear (-1) ⟨39,by decide⟩, .linear (-1) ⟨45,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨48,by decide⟩, .linear (-1) ⟨2,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (2) ⟨117,by decide⟩, .linear (4) ⟨118,by decide⟩, .linear (8) ⟨119,by decide⟩]

def optimizedInverse34LayoutFactor29 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨18,by decide⟩, ⟨21,by decide⟩, ⟨46,by decide⟩, ⟨47,by decide⟩, ⟨49,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨120,by decide⟩
    | 1 => ⟨121,by decide⟩
    | 2 => ⟨123,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine29 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨16,by decide⟩, .linear (-1) ⟨17,by decide⟩, .linear (-1) ⟨18,by decide⟩, .linear (-1) ⟨21,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨47,by decide⟩, .linear (-1) ⟨49,by decide⟩, .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (-1) ⟨5,by decide⟩, .linear (-1) ⟨6,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨120,by decide⟩, .linear (4) ⟨121,by decide⟩, .linear (8) ⟨123,by decide⟩]

def optimizedInverse34LayoutFactor30 : XagMaterializedFactor 141 :=
  ⟨[⟨17,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨47,by decide⟩, ⟨48,by decide⟩, ⟨49,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨124,by decide⟩
    | 1 => ⟨125,by decide⟩
    | 2 => ⟨126,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine30 : Affine 141 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨47,by decide⟩, .linear (1) ⟨48,by decide⟩, .linear (1) ⟨49,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨124,by decide⟩, .linear (-4) ⟨125,by decide⟩, .linear (-8) ⟨126,by decide⟩]

def optimizedInverse34LayoutFactor31 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨28,by decide⟩, ⟨46,by decide⟩, ⟨48,by decide⟩, ⟨4,by decide⟩, ⟨7,by decide⟩], true, fun i => match i.val with
    | 0 => ⟨127,by decide⟩
    | 1 => ⟨128,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine31 : Affine 141 :=
  [.constant (1), .linear (-1) ⟨16,by decide⟩, .linear (-1) ⟨18,by decide⟩, .linear (-1) ⟨28,by decide⟩, .linear (-1) ⟨46,by decide⟩, .linear (-1) ⟨48,by decide⟩, .linear (-1) ⟨4,by decide⟩, .linear (-1) ⟨7,by decide⟩, .linear (2) ⟨127,by decide⟩, .linear (4) ⟨128,by decide⟩]

def optimizedInverse34LayoutFactor32 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨28,by decide⟩, ⟨39,by decide⟩, ⟨45,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨129,by decide⟩
    | 1 => ⟨130,by decide⟩
    | 2 => ⟨131,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine32 : Affine 141 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨129,by decide⟩, .linear (-4) ⟨130,by decide⟩, .linear (-8) ⟨131,by decide⟩]

def optimizedInverse34LayoutFactor33 : XagMaterializedFactor 141 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨21,by decide⟩, ⟨23,by decide⟩, ⟨39,by decide⟩, ⟨44,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨132,by decide⟩
    | 1 => ⟨134,by decide⟩
    | 2 => ⟨135,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine33 : Affine 141 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨23,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨132,by decide⟩, .linear (-4) ⟨134,by decide⟩, .linear (-8) ⟨135,by decide⟩]

def optimizedInverse34LayoutFactor34 : XagMaterializedFactor 141 :=
  ⟨[⟨17,by decide⟩, ⟨21,by decide⟩, ⟨23,by decide⟩, ⟨28,by decide⟩, ⟨44,by decide⟩, ⟨45,by decide⟩, ⟨0,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨136,by decide⟩
    | 1 => ⟨137,by decide⟩
    | 2 => ⟨138,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine34 : Affine 141 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨23,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨45,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨136,by decide⟩, .linear (-4) ⟨137,by decide⟩, .linear (-8) ⟨138,by decide⟩]

def optimizedInverse34LayoutFactor35 : XagMaterializedFactor 141 :=
  ⟨[⟨20,by decide⟩], false, fun i => match i.val with
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine35 : Affine 141 :=
  [.linear (1) ⟨20,by decide⟩]

def optimizedInverse34LayoutFactor36 : XagMaterializedFactor 141 :=
  ⟨[⟨22,by decide⟩], false, fun i => match i.val with
    | _ => ⟨0,by decide⟩⟩
def optimizedInverse34LayoutSourceAffine36 : Affine 141 :=
  [.linear (1) ⟨22,by decide⟩]

def optimizedInverse34LayoutFactorAt (i : Fin 37) : XagMaterializedFactor 141 :=
  match i.val with
  | 0 => optimizedInverse34LayoutFactor0
  | 1 => optimizedInverse34LayoutFactor1
  | 2 => optimizedInverse34LayoutFactor2
  | 3 => optimizedInverse34LayoutFactor3
  | 4 => optimizedInverse34LayoutFactor4
  | 5 => optimizedInverse34LayoutFactor5
  | 6 => optimizedInverse34LayoutFactor6
  | 7 => optimizedInverse34LayoutFactor7
  | 8 => optimizedInverse34LayoutFactor8
  | 9 => optimizedInverse34LayoutFactor9
  | 10 => optimizedInverse34LayoutFactor10
  | 11 => optimizedInverse34LayoutFactor11
  | 12 => optimizedInverse34LayoutFactor12
  | 13 => optimizedInverse34LayoutFactor13
  | 14 => optimizedInverse34LayoutFactor14
  | 15 => optimizedInverse34LayoutFactor15
  | 16 => optimizedInverse34LayoutFactor16
  | 17 => optimizedInverse34LayoutFactor17
  | 18 => optimizedInverse34LayoutFactor18
  | 19 => optimizedInverse34LayoutFactor19
  | 20 => optimizedInverse34LayoutFactor20
  | 21 => optimizedInverse34LayoutFactor21
  | 22 => optimizedInverse34LayoutFactor22
  | 23 => optimizedInverse34LayoutFactor23
  | 24 => optimizedInverse34LayoutFactor24
  | 25 => optimizedInverse34LayoutFactor25
  | 26 => optimizedInverse34LayoutFactor26
  | 27 => optimizedInverse34LayoutFactor27
  | 28 => optimizedInverse34LayoutFactor28
  | 29 => optimizedInverse34LayoutFactor29
  | 30 => optimizedInverse34LayoutFactor30
  | 31 => optimizedInverse34LayoutFactor31
  | 32 => optimizedInverse34LayoutFactor32
  | 33 => optimizedInverse34LayoutFactor33
  | 34 => optimizedInverse34LayoutFactor34
  | 35 => optimizedInverse34LayoutFactor35
  | 36 => optimizedInverse34LayoutFactor36
  | _ => optimizedInverse34LayoutFactor0

def optimizedInverse34LayoutSourceAffineAt (i : Fin 37) : Affine 141 :=
  match i.val with
  | 0 => optimizedInverse34LayoutSourceAffine0
  | 1 => optimizedInverse34LayoutSourceAffine1
  | 2 => optimizedInverse34LayoutSourceAffine2
  | 3 => optimizedInverse34LayoutSourceAffine3
  | 4 => optimizedInverse34LayoutSourceAffine4
  | 5 => optimizedInverse34LayoutSourceAffine5
  | 6 => optimizedInverse34LayoutSourceAffine6
  | 7 => optimizedInverse34LayoutSourceAffine7
  | 8 => optimizedInverse34LayoutSourceAffine8
  | 9 => optimizedInverse34LayoutSourceAffine9
  | 10 => optimizedInverse34LayoutSourceAffine10
  | 11 => optimizedInverse34LayoutSourceAffine11
  | 12 => optimizedInverse34LayoutSourceAffine12
  | 13 => optimizedInverse34LayoutSourceAffine13
  | 14 => optimizedInverse34LayoutSourceAffine14
  | 15 => optimizedInverse34LayoutSourceAffine15
  | 16 => optimizedInverse34LayoutSourceAffine16
  | 17 => optimizedInverse34LayoutSourceAffine17
  | 18 => optimizedInverse34LayoutSourceAffine18
  | 19 => optimizedInverse34LayoutSourceAffine19
  | 20 => optimizedInverse34LayoutSourceAffine20
  | 21 => optimizedInverse34LayoutSourceAffine21
  | 22 => optimizedInverse34LayoutSourceAffine22
  | 23 => optimizedInverse34LayoutSourceAffine23
  | 24 => optimizedInverse34LayoutSourceAffine24
  | 25 => optimizedInverse34LayoutSourceAffine25
  | 26 => optimizedInverse34LayoutSourceAffine26
  | 27 => optimizedInverse34LayoutSourceAffine27
  | 28 => optimizedInverse34LayoutSourceAffine28
  | 29 => optimizedInverse34LayoutSourceAffine29
  | 30 => optimizedInverse34LayoutSourceAffine30
  | 31 => optimizedInverse34LayoutSourceAffine31
  | 32 => optimizedInverse34LayoutSourceAffine32
  | 33 => optimizedInverse34LayoutSourceAffine33
  | 34 => optimizedInverse34LayoutSourceAffine34
  | 35 => optimizedInverse34LayoutSourceAffine35
  | 36 => optimizedInverse34LayoutSourceAffine36
  | _ => optimizedInverse34LayoutSourceAffine0

def optimizedInverse34LayoutFactorCoefficientCertificate (i : Fin 37) : Prop :=
  xagAffineConstant (optimizedInverse34LayoutSourceAffineAt i)=xagAffineConstant (xagFactorAffine (optimizedInverse34LayoutFactorAt i)) ∧
  (∀ j : Fin 141, xagAffineLinear (optimizedInverse34LayoutSourceAffineAt i) j=xagAffineLinear (xagFactorAffine (optimizedInverse34LayoutFactorAt i)) j)
instance (i : Fin 37) : Decidable (optimizedInverse34LayoutFactorCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

theorem optimized_inverse34_layout_factor_coefficients : ∀ i : Fin 37, optimizedInverse34LayoutFactorCoefficientCertificate i := by
  decide

theorem optimized_inverse34_layout_factor_source_affine_eval (i : Fin 37) (z : Assignment 141) :
    affineEval (optimizedInverse34LayoutSourceAffineAt i) z=affineEval (xagFactorAffine (optimizedInverse34LayoutFactorAt i)) z := by
  have h := optimized_inverse34_layout_factor_coefficients i
  exact xag_affine_coefficient_extensional _ _ h.1 h.2 z

def optimizedInverse34LayoutCache : List (XagMaterializedFactor 141) :=
  [optimizedInverse34LayoutFactor0, optimizedInverse34LayoutFactor1, optimizedInverse34LayoutFactor2, optimizedInverse34LayoutFactor3, optimizedInverse34LayoutFactor4, optimizedInverse34LayoutFactor5, optimizedInverse34LayoutFactor6, optimizedInverse34LayoutFactor7, optimizedInverse34LayoutFactor8, optimizedInverse34LayoutFactor9, optimizedInverse34LayoutFactor10, optimizedInverse34LayoutFactor11, optimizedInverse34LayoutFactor12, optimizedInverse34LayoutFactor13, optimizedInverse34LayoutFactor14, optimizedInverse34LayoutFactor15, optimizedInverse34LayoutFactor16, optimizedInverse34LayoutFactor17, optimizedInverse34LayoutFactor18, optimizedInverse34LayoutFactor19, optimizedInverse34LayoutFactor20, optimizedInverse34LayoutFactor21, optimizedInverse34LayoutFactor22, optimizedInverse34LayoutFactor23, optimizedInverse34LayoutFactor24, optimizedInverse34LayoutFactor25, optimizedInverse34LayoutFactor26, optimizedInverse34LayoutFactor27, optimizedInverse34LayoutFactor28, optimizedInverse34LayoutFactor29, optimizedInverse34LayoutFactor30, optimizedInverse34LayoutFactor31, optimizedInverse34LayoutFactor32, optimizedInverse34LayoutFactor33, optimizedInverse34LayoutFactor34]

def optimizedInverse34LayoutGates : List (XagFactoredGate 141) :=
  [
    ⟨optimizedInverse34LayoutFactor0, optimizedInverse34LayoutFactor1, ⟨16,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor2, optimizedInverse34LayoutFactor3, ⟨17,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor4, optimizedInverse34LayoutFactor5, ⟨28,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor6, optimizedInverse34LayoutFactor7, ⟨39,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor8, optimizedInverse34LayoutFactor9, ⟨44,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor10, optimizedInverse34LayoutFactor11, ⟨45,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor12, optimizedInverse34LayoutFactor13, ⟨46,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor14, optimizedInverse34LayoutFactor15, ⟨47,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor16, optimizedInverse34LayoutFactor17, ⟨48,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor18, optimizedInverse34LayoutFactor19, ⟨49,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor20, optimizedInverse34LayoutFactor21, ⟨18,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor22, optimizedInverse34LayoutFactor23, ⟨19,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor19, optimizedInverse34LayoutFactor24, ⟨20,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor21, optimizedInverse34LayoutFactor35, ⟨21,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor25, optimizedInverse34LayoutFactor18, ⟨22,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor23, optimizedInverse34LayoutFactor36, ⟨23,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor26, optimizedInverse34LayoutFactor1, ⟨24,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor27, optimizedInverse34LayoutFactor3, ⟨25,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor28, optimizedInverse34LayoutFactor5, ⟨26,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor29, optimizedInverse34LayoutFactor7, ⟨27,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor30, optimizedInverse34LayoutFactor9, ⟨29,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor31, optimizedInverse34LayoutFactor11, ⟨30,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor32, optimizedInverse34LayoutFactor13, ⟨31,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor33, optimizedInverse34LayoutFactor15, ⟨32,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor34, optimizedInverse34LayoutFactor17, ⟨33,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor26, optimizedInverse34LayoutFactor0, ⟨34,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor27, optimizedInverse34LayoutFactor2, ⟨35,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor28, optimizedInverse34LayoutFactor4, ⟨36,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor29, optimizedInverse34LayoutFactor6, ⟨37,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor30, optimizedInverse34LayoutFactor8, ⟨38,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor31, optimizedInverse34LayoutFactor10, ⟨40,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor32, optimizedInverse34LayoutFactor12, ⟨41,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor33, optimizedInverse34LayoutFactor14, ⟨42,by decide⟩⟩,
    ⟨optimizedInverse34LayoutFactor34, optimizedInverse34LayoutFactor16, ⟨43,by decide⟩⟩
  ]

theorem optimized_inverse34_layout_source_cache_coverage : XagFactoredGatesCovered optimizedInverse34LayoutCache optimizedInverse34LayoutGates := by
  simp [XagFactoredGatesCovered,optimizedInverse34LayoutCache,optimizedInverse34LayoutGates,optimizedInverse34LayoutFactor35, optimizedInverse34LayoutFactor36]

theorem optimized_inverse34_layout_source_atom_nonnegative (z : Assignment 141) (hc : XagFactorCacheValid optimizedInverse34LayoutCache z) :
    0 ≤ termsEval (xagFactoredAtomTerms optimizedInverse34LayoutGates) z := by
  exact xag_factored_atom_nonnegative optimizedInverse34LayoutCache optimizedInverse34LayoutGates z optimized_inverse34_layout_source_cache_coverage hc

theorem optimized_inverse34_layout_source_atom_zero_iff (z : Assignment 141) (hc : XagFactorCacheValid optimizedInverse34LayoutCache z) :
    termsEval (xagFactoredAtomTerms optimizedInverse34LayoutGates) z=0 ↔
      ∀ g ∈ optimizedInverse34LayoutGates, z g.output=(xagFactorParity g.left z && xagFactorParity g.right z) := by
  exact xag_factored_atom_zero_iff optimizedInverse34LayoutCache optimizedInverse34LayoutGates z optimized_inverse34_layout_source_cache_coverage hc

end CryptoQUBO
