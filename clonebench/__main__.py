"""The one entry point: `python -m clonebench <module> [args]`, and `--selftest` for all of them."""
from __future__ import annotations

import importlib
import sys

MODULES = ("pcr", "primers", "cloning", "assembly", "snapgene", "recommend", "seq")
USAGE = (f"usage: python -m clonebench <{'|'.join(MODULES)}> [args]\n"
         f"       python -m clonebench --selftest        run every module's selftest\n"
         f"       python -m clonebench <module> --help\n")


def _selftest_all() -> int:
    failed = []
    for name in MODULES:
        mod = importlib.import_module(f"clonebench.{name}")
        run = getattr(mod, "main", None)
        rc = run(["--selftest"]) if run else mod._selftest()
        if rc:
            failed.append(name)
    print(f"\n{len(MODULES) - len(failed)}/{len(MODULES)} modules passed"
          + (f"; failed: {', '.join(failed)}" if failed else ""))
    return 1 if failed else 0


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] in ("-h", "--help"):
        print(USAGE)
        return 0 if argv else 2
    if argv[0] == "--selftest":
        return _selftest_all()
    if argv[0] not in MODULES:
        print(f"clonebench: no module named {argv[0]!r}\n\n{USAGE}", file=sys.stderr)
        return 2
    mod = importlib.import_module(f"clonebench.{argv[0]}")
    run = getattr(mod, "main", None)
    return run(argv[1:]) if run else mod._selftest()


if __name__ == "__main__":
    sys.exit(main())
