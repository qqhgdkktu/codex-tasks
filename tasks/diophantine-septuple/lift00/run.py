"""Recompute the assertions directly from the saved coordinates."""

if not __debug__:
    raise SystemExit("Enable assertions.")
import combine
import exact
import local
import variant
import witness


def main():
    exact.verify()
    witness.main()
    variant.main()
    local.main()
    combine.check(combine.read(combine.out / "local-factors.json"))


if __name__ == "__main__":
    main()
