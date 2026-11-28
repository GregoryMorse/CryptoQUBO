"""Check selected proof receipts on the pinned Comparator delivery tree."""

import argparse
from hashlib import sha256
import json
import re

from validate_selected import git, require, selected_evidence


DELIVERY_LAKEFILE_SHA256 = "2e0534596be42842ca622292e8fbf4f2ff5b2b42d45bfb9f64c04d610d9d954e"
REGISTRATION = b'\n[[lean_lib]]\nname = "ManuscriptComparatorPackets"\n'


def selected_delivery_evidence(read, manifest):
    config = read("lakefile.toml")
    require(sha256(config).hexdigest() == DELIVERY_LAKEFILE_SHA256,
            "Delivery Lake configuration differs from the checked target registration")
    base, marker, _ = config.rpartition(REGISTRATION)
    require(bool(marker), "Delivery Lake configuration lacks the target registration")

    def proof_input(path):
        # The existing checker independently checks the hash of these base bytes.
        return base if path == "lakefile.toml" else read(path)

    return selected_evidence(proof_input, manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--expected-commit", required=True)
    args = parser.parse_args()
    commit = args.expected_commit
    require(re.fullmatch(r"[0-9a-f]{40}", commit) and git("rev-parse", "HEAD").decode().strip() == commit,
            "Exact checkout commit required")
    prefix = git("rev-parse", "--show-prefix").decode().strip()
    shadow = git("ls-tree", commit, "--", f":(top,literal){prefix}lakefile.lean")
    require(not shadow, "A Lean Lake configuration would shadow the checked TOML")

    def read(path):
        return git("cat-file", "blob", f"{commit}:{prefix}{path}")

    result = selected_delivery_evidence(read, args.manifest)
    print(json.dumps({
        "schema": "selected-paper-delivery-evidence-validation/v2",
        "commit": commit,
        "manifest": args.manifest,
        "delivery_lakefile_sha256": DELIVERY_LAKEFILE_SHA256,
        **result,
        "existing_evidence_matches": True,
        "proof_checks_executed": False,
        "Palomar_complete": False,
    }, indent=2))


if __name__ == "__main__":
    main()
