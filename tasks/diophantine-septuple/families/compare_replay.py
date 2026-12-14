"""Compare outputs of three SageMath replays against the pinned revision 14.

This checks the supplied JSON, not that any particular algorithm produced it.
Usage: python3 families/compare_replay.py pre/ six/ dy/ dyadic.zip
"""
from hashlib import sha256
import json
from pathlib import Path
import sys
from zipfile import ZipFile

DIGEST = "8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041"
MASKS = [561, 689, 769, 849, 4096, 7552]


def read(directory, stem):
    return json.loads((directory / f"konavle_{stem}.json").read_bytes())


def check(pre, six, dy, packet):
    assert sha256(packet.read_bytes()).hexdigest() == DIGEST, "wrong dyadic packet"
    cert = read(pre, "S_class_quotient_certificate")
    assert cert["status"] == "QUOTIENT_CERTIFIED" and cert["quotient_certified"]
    collection = read(pre, "twist_combined_sieve")
    assert collection["status"] == "UNCONDITIONAL_COVERING_COLLECTION"
    assert collection["count"] == len(set(collection["surviving_masks"])) == 24
    assert set(MASKS) <= set(collection["surviving_masks"])
    local = read(pre, "isogeny_bounds_replay")
    assert local["status"] == "PASS" and local["number_of_twists"] == 24
    assert local["independent_PARI_local_reductions"] == 68
    print("Class quotient certified, 24 covering labels and 68 PARI reductions.")
    pairing = read(six, "inherited_pairing_audit")
    assert pairing["status"] == "PASS_INHERITED_PAIRING_COMPOSITION"
    assert pairing["final_masks"] == MASKS
    assert pairing["final_rank_bounds"] == [6, 4, 4, 4, 6, 6]
    with ZipFile(packet) as z:
        def fixed(name):
            obj = json.loads(z.read(f"konavle_{name}.json"))
            assert read(dy, name) == obj, name
            return obj

        field = read(six, "full2_field")
        for key, value in fixed("full2_field").items():
            if key not in {"cpu_seconds", "packet_scope"}:
                assert field[key] == value, key
        sol = read(six, "full2_solve")
        ref = fixed("all6_full2_solve")
        for key in ["status", "records", "trivial_correction_relation"]:
            assert sol[key] == ref[key], key
        assert [(r["mask"], len(r["basis"])) for r in sol["records"]] == [
            (m, 7) for m in MASKS]
        ctx = read(six, "full2_local")["contexts"]
        ref = fixed("all6_full2_local")["contexts"]
        assert set(ref) == {"2:0", "2:1", "2:2"}
        for label in ref:
            assert ctx[label] == ref[label], label
    print("All six descent records, the common field data and three dyadic contexts agree.")
    disk = read(dy, "selmer_q_disk_certificate")
    assert disk["status"] == "PASS_SOURCE_DISK_Q_CERTIFICATE"
    refinement = read(dy, "selmer_q_refinement")
    assert refinement["status"] == "PASS_FINITE_GLOBAL_KUMMER_UPPER_SET"
    assert refinement["global_allowed_count"] == 104
    print("Dyadic replay agrees on the disk certificate and 104 allowed global words.")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 5:
        raise SystemExit(__doc__)
    check(*map(Path, sys.argv[1:]))
