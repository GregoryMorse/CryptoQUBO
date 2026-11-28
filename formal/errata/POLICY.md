# Manuscript corrections and published-paper errata policy

The arXiv paper is an updatable preprint: its active manuscript is a separate corrected TeX file with the smallest justified edits. The ACM paper is already published: preserve its manuscript and create a standalone errata LaTeX document. Verify the ACM mathematical claims with the documented corrections; do not create further replacement manuscripts for that paper. Preserve both original source snapshots and their hashes. All inserted printed material is blue using the \\errata macro. Deleted or replaced text remains visible in blue strikethrough using \\erratadeleted; \\erratareplace shows the struck original beside the blue replacement. Do not alter unrelated exposition, formulas, formatting, or bibliography.

For each discovered error, record its exact source location, minimal repair, and Lean theorem proving the repaired claim. Resolve local typos and minor formula errors promptly. Historical evidence about the original printing remains traceable, but does not dispute a dependency chain whose corrected premises have been proved.

Credit a corrected obligation only when the exact edited formula has a checked source-to-Lean bridge and its required kernel audit has succeeded. A local repair does not automatically verify unrelated claims, empirical data, general optimality, or implementation refinements. Pending work stays explicitly pending.

Each corrected preprint has a machine-readable edit manifest and an MD proof crosswalk. Validate that removing only review-color markup produces exactly the registered edits. Never overwrite the published-source snapshots. Keep every change within formal/.

This policy implements the author's instruction in this session: prove the correct paper, make minimal blue corrections reviewable for the coauthor, and continue the full-manuscript goal after each correction pass.

The author's publication instruction on 6 October 2026 selects errata/older/booleanquboencoding_errata.tex as the ACM deliverable. Earlier full-text older review files remain immutable historical proof evidence at their recorded hashes. Only the arXiv manuscript receives future cumulative manuscript updates. The authoritative artifact selection is publication-targets.json; its selection does not retroactively alter accepted source certificates or award any new proof credit.
