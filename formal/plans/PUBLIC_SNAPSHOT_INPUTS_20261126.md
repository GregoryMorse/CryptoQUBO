# Public snapshot and GitHub inputs

The current local projection contains 83 Comparator configurations. It
combines the 55-configuration base, the 20 checked additions and the eight
P01 and P03 additions below. The checked delivery-only Lake registration
resolved 86 baseline targets, 21 added Comparator targets and two P13
support modules. The eight P01 and P03 packets use the existing
`CryptoQUBO` library.
Preserve the original dependency manifest and default proof target.
[Current projection](../reports/a01-2412-principal-delivery-projection-v1.json) ·
[Scope and checks](../reports/A01_PRINCIPAL_DELIVERY_PROJECTION_v1.md) ·
[Current recovery commit check](../reports/A01_CURRENT_DELIVERY_COMMIT_BINDING_v1.md) ·
[Selected snapshot paths](PUBLIC_SNAPSHOT_SELECTED_PATHS_20261126_v1.txt) ·
[Source closure and assembly inputs](../reports/A01_SELECTED_SNAPSHOT_CLOSURE_v1.md) ·
[Lake target registration](../ci/manuscript-comparator-targets-v1.patch).

Read the selected paths from the recovery commit recorded in the assembly
report. Apply the delivery Lake, README and metadata patches in the planned
public tree. The public README names the current older placements and links
to the selected evidence and CI instructions. The metadata patch uses `paper`
for both bibliographic sources, records agent contribution under `automation`
and cites the exact proof declarations available in the selected tree. Fill
`project.authors` and `project.responsible_maintainers` with the confirmed
human names before using the metadata on the public commit.
[Delivery README patch](../ci/public-snapshot-readme-v4.patch) ·
[Delivery metadata patch](../ci/formalization-palomar-v2.patch) ·
[Metadata and reference checks](../reports/A01_PUBLIC_SNAPSHOT_METADATA_v2.md).

Install the [shared conventions submission configuration](../ci/comparator-paper-conventions-palomar-v2.json)
at `formal/comparator-paper-conventions-v1.json` in the public tree. The
submission copy removes the local `external_kernels` field. It preserves
the exact Challenge and Solution, nine theorem names, 28 definition names
and permitted axioms. Palomar supplies its own protected kernel settings.
All 55 configurations passed the local shape check with this replacement,
including the 26 older configurations as committed.
[Configuration and public pin check](../reports/A01_PUBLIC_COMPARATOR_INPUTS_v2.md).

Local transitive import validation passed for all 55 Challenge files,
including the 26 older-paper files. Every reached external package source
matched its pinned Git blob. Protected canonical-source enforcement remains
part of the submission checks on the public commit.
[Exact local import check](../reports/A01_CHALLENGE_PINNED_SOURCE_CLOSURE_v1.md).

Install the
[delivery workflow](../ci/manuscript-proofs-delivery-v2.yml) at
`.github/workflows/manuscript-proofs.yml`. This version checks the exact
registered TOML and passes the exact base proof configuration to the
unchanged selected-evidence checker. Local positive and negative controls
passed. The protected source build and GitHub evidence artifact still need
the eventual public SHA.
[Local checks](../reports/A01_OLDER_CIRCUIT_ASSERTION_DATA_v1.md).

Use `formal` as the Lake project path. For each Palomar entry select
`formal/<configuration filename>` as the repository-relative Comparator
path and use the default metadata in that project. The committed inputs are
the pinned `lean-toolchain`, `lakefile.toml`, `lake-manifest.json`, proof owners, accepted
evidence, both accounting ledgers, and selected manuscript delivery files.
Include the selected arXiv bibliography with the revised TeX and PDF.
Preserve the repository-root MIT licence. The two local licence files have
identical bytes. Use the existing selected-statement manifest for the CI check.
[Selected manifest](PAPER_REQUIRED_STATEMENT_MANIFEST_20261117_v172.json) ·
[Publication targets](../errata/publication-targets.json).

The staged workflow retains the pinned actions and reuses the existing
validator. The validator checks the
immutable Git tree at `GITHUB_SHA`, including all 247 selected statements,
33 stock checker terminal pairs, 91 selected owners and the four manuscript
delivery files. The saved local and commit-bound results are reusable. The
GitHub gate requires a successful run at the eventual public SHA, with the
selected evidence report retained as an artifact.
[Staged workflow](../ci/manuscript-proofs-delivery-v2.yml) ·
[Local CI receipt](../reports/A01-staged-selected-paper-ci-local-v1.json).

## Older-paper Comparator inputs

Use the existing files and Comparator configurations below on the eventual
public SHA. The local staging check matched their Challenge, Solution and
configuration bytes to the saved receipts. The current older package covers 62 exact selected statements locally.
It has 57 direct capped placements, including the selected binary gate arity,
and five checked compositions. Protected acceptance must cover the full signed
covering contract, auxiliary and total circuit counts, and both circuit
assertion statements. Their exact names and source bindings are recorded in the
validation package.
[Current older validation package](../reports/A01_OLDER_VALIDATION_PACKAGE_v1.md).
[Local packet record](../reports/a01-2385-older-delivery-inputs-v1.json) ·
[Six direct draft checks](../reports/a01-2384-older-circuit-count-and-assertion-drafts-v1.json).

Use the refreshed closure account and its machine-readable companion at
their existing paths in the projected tree. They record the exact five
composed conclusions, the four historical pending IDs and the remaining
same-SHA protected checks. [Older closure account](../reports/OLDER_PAPER_CLOSURE.md) ·
[Machine-readable account](../reports/OLDER_PAPER_CLOSURE.json).

The signed covering composition adds a 624-line Challenge. Use its configuration
alongside the existing unit-cost and chosen-zero configurations. It checks the
exact signed conclusion as a definition and proves the signed width bound and
transport. The Solution supplies both unsigned premises and proves the full
signed contract with its original type. The direct full-statement Challenge
still exceeds the cap. [Signed composition configuration](../comparator-older-covering-signed-components-v1.json) ·
[Exact local evidence](../reports/A01_OLDER_COVERING_SIGNED_COMPONENTS_v1.md).

The three binary circuit counts have a checked composition using separate
OR/AND, XOR and circuit-count Challenges. The count Solution proves equality
with the canonical compiled constraint list after supplying the accepted
gate certificates, then proves all three original count types.
[OR/AND configuration](../comparator-older-circuit-or-and-components-v1.json) ·
[XOR configuration](../comparator-older-circuit-xor-components-v1.json) ·
[Count configuration](../comparator-older-circuit-count-components-v1.json) ·
[Exact local evidence](../reports/A01_OLDER_CIRCUIT_COUNT_COMPOSITION_v1.md).

The two circuit assertion statements use the OR output certificate above and
two further Challenges for finite constraint composition and the exact AND/OR
trace compiler. The assertion Solution supplies every certified premise and
proves both original types. Its audit matches the complete constraint list and
both the trace and projected QUBOs to the manuscript construction.
[Support configuration](../comparator-older-assertion-support-components-v1.json) ·
[Assertion configuration](../comparator-older-circuit-assertion-components-v1.json) ·
[Exact local evidence](../reports/A01_OLDER_CIRCUIT_ASSERTION_COMPOSITION_v1.md).

The smaller data packets directly match the full compiler outputs. The
471-line count Challenge proves three counts on the exact ordered data.
The 814-line assertion Challenge checks the exact reconstruction and
encoding compositions using two proved semantic premises. Both Solutions
recover their original theorem types. The remaining five composed
placements are the signed covering contract, the auxiliary and total
circuit counts, and both assertion claims. The binary gate arity has its
own direct capped placement.
[Count configuration](../comparator-older-circuit-counts-data-v1.json) ·
[Assertion configuration](../comparator-older-circuit-assertion-data-v1.json).

| Scope | Existing Comparator configurations | Older selections |
|---|---|---:|
| Finite widths, coefficient allocation and cubic and clause optima | [Counting](../comparator-older-counting-v1.json), [construction widths](../comparator-older-count-construction-v1.json), [substitution counts](../comparator-p16-substitution-counts-v1.json), [recursive allocation](../comparator-p21-count-v1.json), [real clause optimum](../comparator-p21-real-ksat-optimum-real-ksat-optimum-v5.json), [real cubic](../comparator-p22-v1.json) | 23 |
| Circuit and grouped MaxSAT constructions | [Tseitin](../comparator-older-tseitin-v1.json), [gates](../comparator-older-nonparity-gates-v1.json), [grouping](../comparator-older-grouping-v1.json), [grouped bound](../comparator-older-grouped-variable-bound-v1.json), [real MaxSAT](../comparator-older-grouped-real-v1.json) | 17 |
| Covering records and RAM costs | [Atoms](../comparator-older-covering-atoms-v1.json), [RAM values](../comparator-older-covering-ram-values-v1.json), [coverage](../comparator-older-covering-coverage-v1.json), [selector and atom](../comparator-older-covering-selector-atom-v1.json), [chosen zero](../comparator-older-covering-chosen-zero-v1.json), [unit cost](../comparator-older-covering-unit-cost-v1.json) | 10 |
| Search, objective and sparsity | [Joint search](../comparator-older-joint-search-v1.json), [synthesis objective](../comparator-older-synthesis-objective-v1.json), [weighted sparsity](../comparator-older-weighted-sparsity-v1.json) | 6 |

## P08 all-bit MD5 equality

Add `formal/CryptoQUBO/Palomar/P08Md5AllBitsChallenge.lean` and
`formal/comparator-p08-md5-all-bits-v2.json` using the exact bytes in
checkpoint A01 2420. The canonical Solution and all 14 project sources it
reaches are already in the base selection. The existing Lake project
resolves both modules. The Challenge imports only pinned Lean core and
states equality for every finite list of bits. Local Comparator passed on
the saved six-kernel Solution export. Retain protected results on the same
public SHA after the older-paper entries.
[MD5 configuration](../comparator-p08-md5-all-bits-v2.json) ·
[Scope and checks](../reports/A01_P08_MD5_CAPPED_v1.md).

## P08 all-bit SHA-1 and SHA-256 equalities

Add `formal/CryptoQUBO/Palomar/P08ShaAllBitsChallenge.lean` and
`formal/comparator-p08-sha-all-bits-v2.json` using the exact bytes in
checkpoint A01 2421. The canonical Solution and all 12 project sources it
reaches are already in the base selection. The existing Lake project resolves
both modules. The single Challenge covers both Option-valued equalities on
every finite list of message bits, including the length boundary at `2^64`.
Local Comparator passed on the saved six-kernel Solution export. Use this
entry and the MD5 entry on the same public SHA after the older-paper entries.
[SHA configuration](../comparator-p08-sha-all-bits-v2.json) ·
[Scope and checks](../reports/A01_P08_SHA_CAPPED_v1.md).

## P09 exact target-state surjectivity

Add `formal/CryptoQUBO/Palomar/P09TargetStatesChallenge.lean`,
`formal/CryptoQUBO/Palomar/P09TargetStatesSolution.lean` and
`formal/comparator-p09-target-states-v2.json` using the exact A01 2422 bytes.
The Challenge imports pinned Lean core and states the exact surjectivity
of the three 128-, 160- and 256-bit target decoders. The Solution imports
the unchanged canonical owners. Their 80 project sources are in the base
selection and both entry modules resolve under the existing Lake project.
Local Comparator passed against the existing targeted Solution export.
The eleven other P09 statements retain separate local comparison and
kernel evidence. [P09 configuration](../comparator-p09-target-states-v2.json) ·
[Scope and checks](../reports/A01_P09_TARGET_STATES_CAPPED_v1.md).

## P09 MD5 preimage composition

Add `formal/CryptoQUBO/Palomar/P09Md5PaddingChallenge.lean` and
`formal/comparator-p09-md5-padding-wires-v1.json`. Its 250 lines compare
the exact padding-wire evaluation and little-endian decoding of the
32-bit word ports of each 512-bit block. Local Comparator passed all
six kernels. The canonical Solution is `CryptoQUBO.Md5PaddedQubo`.

Apply the [checked MD5 block-proof patch](../ci/p09-md5-block-relation-delivery-v1.patch)
in the staged public tree. The patch preserves the type of the block
relation and all original generator values. The resulting
`CryptoQUBO.Md5PreimageQubo` rebuild exports the three unchanged preimage
statements and passes verified con-leche and con-ron. The selected-evidence
validator passed with the patch staged.
[Exact source and padding checks](../reports/A01_P09_MD5_SOURCE_AND_PADDING_v1.md).

Add `formal/CryptoQUBO/Palomar/P09Md5PreimageCompositionChallenge.lean`,
`formal/CryptoQUBO/Palomar/P09Md5PreimageCompositionSolution.lean` and
`formal/comparator-p09-md5-preimage-composition-v1.json`. The 915-line
Challenge passed exact comparison and all six local Comparator kernels.
The Solution instantiates the canonical block compiler and polynomial
restriction proof and recovers the exact symbolic and fixed-target
polynomials and all three unchanged original theorem types. Use this
entry alongside the MD5 padding, target-state and restriction entries.
Protected acceptance remains pending on the public SHA.
[Configuration](../comparator-p09-md5-preimage-composition-v1.json) ·
[Exact composition checks](../reports/A01_P09_MD5_PREIMAGE_COMPOSITION_v1.md).

## P09 SHA-1 and SHA-256 source preparation

Apply the [checked SHA block-proof patch](../ci/p09-sha-block-relations-delivery-v1.patch)
alongside the MD5 patch in the staged public tree. The two changed
proofs preserve their relation types and every original generator value.
The resulting `CryptoQUBO.ShaPreimageQubo` export preserves all eight
principal types and proof terms and both exact target-state proofs.
The three rebuilt owners passed standard Lean checking. Both verified
C checkers passed the combined export. The existing selected-evidence
validator passed locally with both patches and the staged Lake targets.
Protected acceptance of the capped preimage entries remains open.
[Exact source and kernel checks](../reports/A01_P09_SHA_SOURCE_BUILD_v1.md).

## P09 SHA-1 preimage composition

Add `formal/CryptoQUBO/Palomar/P09Sha1PreimageCompositionChallenge.lean`,
`formal/CryptoQUBO/Palomar/P09Sha1PreimageCompositionSolution.lean` and
`formal/comparator-p09-sha1-preimage-composition-v1.json` to the public
tree with the staged SHA patch. The 794-line Challenge passed exact
comparison and all six local Comparator kernels. The Solution binds
both exact polynomials to the checked SHA-1 compiler, preserving all
four original types and the `2^64` message-domain boundary.
[Configuration](../comparator-p09-sha1-preimage-composition-v1.json) ·
[Exact local checks](../reports/A01_P09_SHA1_PREIMAGE_COMPOSITION_v1.md).

## P09 SHA-256 preimage composition

Add `formal/CryptoQUBO/Palomar/P09Sha256PreimageCompositionChallenge.lean`,
`formal/CryptoQUBO/Palomar/P09Sha256PreimageCompositionSolution.lean` and
`formal/comparator-p09-sha256-preimage-composition-v1.json` to the same
tree with the staged SHA patch. The 814-line Challenge passed exact
comparison and all six local Comparator kernels. Solution recovers
the original four statement types and both exact polynomials, including
the complete 256-bit target and the exact `2^64` cutoff.
[Configuration](../comparator-p09-sha256-preimage-composition-v1.json) ·
[Exact local checks](../reports/A01_P09_SHA256_PREIMAGE_COMPOSITION_v1.md).

The target-state, MD5, SHA-1 and SHA-256 entries cover all 14 selected
P09 types. Use these four local placements on the same authorized
public SHA.
[Exact 14-statement partition](../reports/a01-2434-p09-sha256-composition-v1.json).

## P01 weighted emitter and P03 grouping

Add each configuration and its named Challenge and Solution modules.
The eight Challenges satisfy the line and byte caps, and all eight pairs
passed local exact comparison and stock Comparator kernels. The Solution
modules recover the original types with the accepted mathematical
premises discharged. These additions leave the selected GitHub proof
inputs at 247 statements and 91 owners.

| Exact statement coverage | Comparator configuration |
| --- | --- |
| P01 normalized weighted source cost | [Normalized cost](../comparator-p01-normalized-cost-v1.json) |
| P01 coefficients and offset of the ordered return | [Ordered store](../comparator-p01-ordered-store-v1.json) |
| P01 pointwise realizability and global minimum | [Source minima](../comparator-p01-source-minima-v1.json) |
| P01 ordered-return attainment and lower bound | [Ordered energy](../comparator-p01-ordered-energy-v1.json) |
| P03 capped parity compiler totality | [Parity totality](../comparator-p03-parity-totality-v3.json) |
| P03 grouped traversal encoding | [Grouping traversal](../comparator-p03-grouping-traversal-v1.json) |
| P03 grouping normal-form encoding | [Grouping normal form](../comparator-p03-grouping-normal-form-v1.json) |
| P03 capped normal-form encoding | [Capped normal form](../comparator-p03-capped-normal-form-v1.json) |

The existing parity-width entry completes the five selected P03
statements. The four P01 entries cover all six selected P01 statements.

## P03 parity widths and C-P049 four-input carry

Add `formal/CryptoQUBO/Palomar/P03ParityWidthsChallenge.lean`,
`formal/comparator-p03-parity-widths-v1.json`,
`formal/CryptoQUBO/Palomar/CP049CarryChallenge.lean` and
`formal/comparator-cp049-carry-v1.json` using the exact A01 2423 bytes.
The P03 entry compares the exact width bound under its original cap
hypothesis and the exact split recurrence. The C-P049 entry compares
the two-bit carry range and coverage and the full corrected Equation 48
zero-energy equivalence. Both Challenges import pinned Lean core. The
canonical Solution modules and their project dependencies are in the base
selection. Both local comparisons passed against their saved six-kernel
exports. [P03 configuration](../comparator-p03-parity-widths-v1.json) ·
[C-P049 configuration](../comparator-cp049-carry-v1.json) ·
[Scope and checks](../reports/A01_P03_CP049_CAPPED_v1.md).

## C-P049 four-input QUBO

Add `formal/CryptoQUBO/Palomar/CP049FourInputQuboChallenge.lean` and
`formal/comparator-cp049-four-input-qubo-v1.json` to the staged inputs.
The exact Solution and its project dependencies are in the base selection.
The Challenge proves the zero-energy characterization, each merged
high-carry coefficient and the terminal high-carry lower witness. It
compares the full generator and six defining values. Five supporting finite
index proofs use exact statement comparison. The saved six-kernel Solution
and local Comparator passed. [Configuration](../comparator-cp049-four-input-qubo-v1.json) ·
[Scope and checks](../reports/A01_CP049_FOUR_INPUT_QUBO_CAPPED_v1.md).

## C-P049 layout widths and sharp maxima

Add these four standalone entries and keep their canonical Solution at
`formal/CryptoQUBO/HashCompactBlockMaximum.lean`.

| Challenge path | Comparator path |
|---|---|
| `formal/CryptoQUBO/Palomar/CP049LayoutWidthsChallenge.lean` | `formal/comparator-cp049-layout-widths-v1.json` |
| `formal/CryptoQUBO/Palomar/CP049LayoutGramChallenge.lean` | `formal/comparator-cp049-layout-gram-v1.json` |
| `formal/CryptoQUBO/Palomar/CP049UniformLayoutChallenge.lean` | `formal/comparator-cp049-layout-uniform-diagonal-v1.json` |
| `formal/CryptoQUBO/Palomar/CP049MixedLayoutChallenge.lean` | `formal/comparator-cp049-layout-mixed-diagonal-v1.json` |

The two exact width statements compare directly. For the three exact
sharp-maximum statements, the saved six-kernel Solution composes the
same Gram bound with the uniform or mixed-radix diagonal bound and its
attaining coefficient. The original composed statements and their
specializations stay in the selected evidence. All four entries passed
local Comparator. The protected checks for this grouping remain open.
[Exact composition and checks](../reports/A01_CP049_LAYOUT_COMPONENTS_v1.md).

## C-P049 MD5 operation components

Keep the exact canonical Solution at `formal/CryptoQUBO/Md5OperationQubo.lean`.
Add these locally checked entries.

| Challenge path | Comparator path |
|---|---|
| `formal/CryptoQUBO/Palomar/CP049Md5OperationWitnessChallenge.lean` | `formal/comparator-cp049-md5-witness-source-v1.json` |
| `formal/CryptoQUBO/Palomar/CP049Md5WordAdditionChallenge.lean` | `formal/comparator-cp049-md5-word-constraints-v2.json` |
| `formal/CryptoQUBO/Palomar/CP049FixedPrimaryChallenge.lean` | `formal/comparator-cp049-md5-fixed-constant-v1.json` |
| `formal/CryptoQUBO/Palomar/CP049Md5FunctionChallenge.lean` | `formal/comparator-cp049-md5-function-v1.json` |

The entries compare the exact internal-word witness and source update,
both addition layouts and their generator, and the fixed-primary QUBO
restriction used for the addition constant.
[Exact scope and results](../reports/A01_CP049_MD5_OPERATION_COMPONENTS_v1.md).

The function entry compares the four exact five-wire polynomials and the
32-auxiliary word compiler to the saved Solution.
[Function checks](../reports/A01_CP049_MD5_FUNCTION_PLACEMENT_v1.md).

Use `formal/CryptoQUBO/Palomar/CP049Md5RotationChallenge.lean`,
`formal/CryptoQUBO/Palomar/CP049Md5RotationSolution.lean` and
`formal/comparator-cp049-md5-rotation-v2.json` on the same SHA. The exact unary
polynomial, all 32 rotated wires, zero auxiliary count and word relation
passed all six kernels locally.
[Rotation configuration](../comparator-cp049-md5-rotation-v2.json) ·
[Exact local evidence](../reports/A01_CP049_MD5_ROTATION_PLACEMENT_v1.md).

Add `formal/CryptoQUBO/Palomar/CP049Md5AssemblyChallenge.lean`,
`formal/CryptoQUBO/Palomar/CP049Md5AssemblySolution.lean` and
`formal/comparator-cp049-md5-assembly-v1.json`. The exact four-constraint
construction uses both addition layouts, fixes the full 32-bit constant,
and hides 96 internal bits. Solution proves equality to the canonical
constraint list and polynomial and recovers both unchanged original
statement types. All six local Comparator kernels passed. Use this entry
alongside the component entries for protected acceptance on the same SHA.
[Assembly configuration](../comparator-cp049-md5-assembly-v1.json) ·
[Exact local evidence](../reports/A01_CP049_MD5_ASSEMBLY_PLACEMENT_v1.md).

## P07 inverse34 global nonnegativity

Use three Comparator entries on the same eventual public SHA. The forward
byte entry fixes Forward4 for AES-128 and AES-192 and Forward0 for AES-256.
The inverse byte entry fixes the 125-auxiliary inverse program. The
layout entry keeps the full key schedule and inverse round construction.
Its Solution discharges the three byte inequalities and matches the complete
QUBO and auxiliary domain of the unconditional original theorem.
[Forward byte entry](../comparator-p07-forward-byte-components-v1.json) ·
[Inverse byte entry](../comparator-p07-inverse-byte-components-v1.json) ·
[Layout entry](../comparator-p07-inverse34-layout-components-v1.json) ·
[Exact local results](../reports/A01_P07_INVERSE34_NONNEGATIVE_COMPOSITION_v1.md).

The full unconditional integer trace, integer readouts, real trace and
real readout Solutions passed local stock Lean and NanoDa on their pinned
exports. The protected entries still need their results on the eligible SHA.
[Integer trace kernels](../reports/A01_P07_UNCONDITIONAL_INTEGER_TRACE_KERNEL_v1.md) ·
[Readout and real trace kernels](../reports/A01_P07_UNCONDITIONAL_READOUTS_KERNELS_v1.md).

## Snapshot eligibility

The earlier recovery commit `d92d8ca772a7d95cc08da543465dc5fb1b34cda4`
contained two confirmed source-size blockers. Its
`formal/plans/A01RootUncoveredOwnerAxiomsAudit.lean` and
`formal/plans/A01RootUncoveredOwnerTypesAudit.lean` each have 17,462 lines.
The current checked delivery path list excludes both files. The selected
Lean source closure and Challenge cap preflight have passed locally. The
eventual public commit still needs the protected source and Challenge checks.

Each registry input selects a concrete Comparator configuration on the same
pinned public SHA. The final metadata needs a confirmed responsible maintainer
and descriptions of the exact compared claims. The integrated gate requires
Palomar's protected Challenge build, Comparator, Lean and NanoDa on that SHA,
with the actual con-ron result retained. Local packet receipts and the
commit-bound CI evidence check have separate scopes.
[Current Palomar submission standard](https://palomar-registry.org/how-to-submit).
