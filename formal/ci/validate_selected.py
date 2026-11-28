"""Check published bytes against the existing exact selected-paper receipts."""

import argparse
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from packed_accounting_scope_v1 import PackedAccountingScope


def require(condition, message):
    if not condition:
        raise ValueError(message)


def git(*args):
    return subprocess.check_output(
        ["git", *args], cwd=ROOT, env={**os.environ, "GIT_OPTIONAL_LOCKS": "0"}
    )


def relative_path(path):
    relative = PurePosixPath(path)
    require(not relative.is_absolute() and ".." not in relative.parts, f"Invalid path: {path}")
    return path


def selected_evidence(read, manifest_path):
    def checked(path, expected):
        raw = read(relative_path(path))
        require(sha256(raw).hexdigest() == expected, f"Digest mismatch: {path}")
        return raw

    def record(link):
        return json.loads(checked(link["path"], link["sha256"]))

    manifest = json.loads(read(relative_path(manifest_path)))
    coverage = manifest["selected_fresh_coverage"]
    result = record(coverage["receipt"])
    union = record(result["selected_root_union"])
    names = Counter(union["exact_selected_root_names"])
    require(names and all(n == 1 for n in names.values()), "Repeated or empty root selection")
    require(names == Counter(coverage["exact_covered_names"])
            == Counter(result["cumulative_exact_selected_fresh_names"]), "Selected coverage drift")
    count = sum(names.values())
    require(count == coverage["covered_count"] == union["required_selected_slot_count"]
            and coverage["remaining_required_selected_slot_count"] == 0
            and not union["uninstantiated_required_layout_slots"]
            and result["all_active_required_selected_statements_fresh_passed"],
            "Incomplete selected coverage")

    opening = record(result["opening"])
    configuration = opening["current_config_sha256"]
    for path, digest in configuration.items():
        checked(path, digest)
    terminals = result["selected_coverage_raw_terminal_bindings"]
    observed = Counter()
    for entry in terminals:
        actual = record(entry["terminal"])
        log = checked(entry["log"]["path"], entry["log"]["sha256"])
        require(actual["actual_exit"] == entry["actual_exit"] == 0 and not actual["live_job"]
                and "leanchecker" in actual["command"] and "--fresh" in actual["command"]
                and actual["config_sha256"] == configuration
                and actual["log_sha256"] == sha256(log).hexdigest()
                and actual["kernel_events_before"] == actual["kernel_events_after"],
                f"Unmatched stock terminal: {entry['terminal']['path']}")
        require(entry["exact_selected_names"], f"Empty stock scope: {entry['terminal']['path']}")
        observed.update(entry["exact_selected_names"])
    require(names == observed, "Each selected statement needs exactly one successful stock terminal")

    owners = result["active_selected_source_digests"]
    require(set(owners) == set(union["selected_owning_modules"]), "Selected source owner drift")
    for owner, link in owners.items():
        require(link["path"] == owner.replace(".", "/") + ".lean", f"Wrong source for {owner}")
        checked(link["path"], link["sha256"])
    for path, digest in result["ledger_hashes"].items():
        checked(path, digest)

    targets = record(result["publication_targets"])
    for paper, fields in (
        ("older", ("errata_tex", "errata_pdf")),
        ("current", ("current_review_tex", "current_review_pdf")),
    ):
        for field in fields:
            link = result["selected_publication_file_digests"][field]
            require(link == {"path": targets[paper][field], "sha256": targets[paper][field + "_sha256"]},
                    f"Publication selection drift: {field}")
            checked(link["path"], link["sha256"])
    return {"selected_statements": count, "selected_owners": len(owners), "stock_terminal_pairs": len(terminals)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--expected-commit")
    mode.add_argument("--local", action="store_true")
    args = parser.parse_args()
    commit = args.expected_commit
    if commit:
        require(re.fullmatch(r"[0-9a-f]{40}", commit) and git("rev-parse", "HEAD").decode().strip() == commit,
                "Exact checkout commit required")
        prefix = git("rev-parse", "--show-prefix").decode().strip()

        def read_committed(path):
            return git("cat-file", "blob", f"{commit}:{prefix}{path}")

        result = selected_evidence(read_committed, args.manifest)
    else:
        scope = PackedAccountingScope()
        result = selected_evidence(scope.bytes, args.manifest)
        scope.seal()
    print(json.dumps({
        "schema": "selected-paper-evidence-validation/v1",
        "commit": commit,
        "manifest": args.manifest,
        **result,
        "existing_evidence_matches": True,
        "proof_checks_executed": False,
        "Palomar_complete": False,
    }, indent=2))


if __name__ == "__main__":
    main()
