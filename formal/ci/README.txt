Staged GitHub workflow for manuscript delivery

Install manuscript-proofs-delivery-v2.yml at
.github/workflows/manuscript-proofs.yml in the delivery repository. Apply
manuscript-comparator-targets-v1.patch to the delivery lakefile.toml. The workflow
checks those exact Lake bytes and reads the selected paper evidence from
GITHUB_SHA. It matches 247 statements to 33 successful stock checker terminal
pairs, checks 91 selected owner sources, and verifies the pinned proof
configuration, both ledgers and the four selected manuscript delivery files.

From formal/ on the prepared delivery commit, run the CI evidence command.

    python3 -B ci/validate_selected_delivery_v2.py \
      --manifest plans/PAPER_REQUIRED_STATEMENT_MANIFEST_20261117_v172.json \
      --expected-commit FULL_DELIVERY_SHA

For a local checkout with the original proof Lake configuration, use the base
validator.

    python3 -B ci/validate_selected.py --local \
      --manifest plans/PAPER_REQUIRED_STATEMENT_MANIFEST_20261117_v172.json

The GitHub job uses the existing self-hosted cryptoqubo-proofjobs runner label
and retains the selected-evidence JSON as an artifact keyed by the exact SHA.
The same-SHA job and each protected Palomar entry still need their own results.
manuscript-proofs.yml, validate.py and hydrate_dependencies.py preserve earlier
workflow variants.
