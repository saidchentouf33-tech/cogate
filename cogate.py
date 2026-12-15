#!/usr/bin/env python3
"""
CoGate — compatibility gating for genome-guided design of bacterial consortia.

Selecting consortium members by screening isolates one at a time measures
traits. It cannot measure the property that decides whether a consortium is
possible at all: whether the members tolerate one another. CoGate asks that
question first, from annotated genomes, in two layers.

  Group 1, the compatibility gate   mandatory, fixed, domain-independent.
                                    For every ORDERED pair A -> B, is each
                                    antagonistic trait A carries met by cognate immunity
                                    in B? Combinations containing an
                                    unprotected pair are REMOVED, not scored
                                    down.

  Group 2, the objective panel      yours. Rank the survivors on the genes
                                    your own field cares about.

Commands
--------
  cogate assess      score genomes against both panels
  cogate design      gate every combination, then rank the survivors
  cogate crosscheck  verify immunity at sequence level (optional)
  cogate benchmark   fetch ten public genomes and run the lot end to end
  cogate version     print the version and the panels in use

Run `cogate <command> --help` for a command's own options; each command passes
its arguments straight through to the underlying script, so nothing is hidden.

Quick start
-----------
    python cogate.py assess -a data/*.tsv -o results
    python cogate.py design -i results -o results/cereal --context cereal

Documentation: docs/   ·   Licence: MIT   ·   https://github.com/saidchentouf33-tech/cogate
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

__version__ = "0.1.0"

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE / "scripts"
PANELS = HERE / "panels"

COMMANDS = {
    "assess": (SCRIPTS / "gene_assessment.py",
               "score genomes against the compatibility and objective panels"),
    "design": (SCRIPTS / "consortium_design.py",
               "gate every combination on antagonism, then rank the survivors"),
    "crosscheck": (SCRIPTS / "immunity_crosscheck.py",
                   "verify immunity from protein sequences (needs diamond or blastp)"),
}


def usage(exit_code: int = 0) -> None:
    print(__doc__.strip(), file=sys.stderr if exit_code else sys.stdout)
    raise SystemExit(exit_code)


def version() -> None:
    print(f"CoGate {__version__}")
    for name, path in (("core panel", PANELS / "panel_core_compatibility.tsv"),
                       ("objective panel (example)",
                        PANELS / "panel_objective_phosphate_pgpr.tsv")):
        if path.is_file():
            rows = sum(1 for line in path.open(encoding="utf-8")
                       if line.strip() and not line.startswith("#")) - 1
            print(f"  {name}: {path.name} ({rows} rows)")
        else:
            print(f"  {name}: MISSING ({path})")
    for tool in ("diamond", "blastp"):
        import shutil
        if shutil.which(tool):
            print(f"  sequence cross-check: available via {tool}")
            break
    else:
        print("  sequence cross-check: unavailable (install diamond or blastp)")


def main() -> None:
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help", "help"):
        usage(0)
    cmd, rest = sys.argv[1], sys.argv[2:]

    if cmd in ("version", "--version", "-V"):
        version()
        return

    if cmd == "benchmark":
        script = HERE / "examples" / "run_benchmark.sh"
        if not script.is_file():
            raise SystemExit(f"error: {script} not found")
        raise SystemExit(subprocess.run(["bash", str(script), *rest]).returncode)

    if cmd not in COMMANDS:
        print(f"error: unknown command {cmd!r}\n", file=sys.stderr)
        print("available commands:", file=sys.stderr)
        for name, (_, blurb) in COMMANDS.items():
            print(f"  {name:12s} {blurb}", file=sys.stderr)
        print(f"  {'benchmark':12s} fetch ten public genomes and run end to end",
              file=sys.stderr)
        print(f"  {'version':12s} print the version and the panels in use",
              file=sys.stderr)
        raise SystemExit(2)

    script, _ = COMMANDS[cmd]
    if not script.is_file():
        raise SystemExit(f"error: {script} not found")

    # supply the bundled panels unless the user named their own
    args = list(rest)
    if cmd == "assess":
        if "--core" not in args:
            args += ["--core", str(PANELS / "panel_core_compatibility.tsv")]
        if "--objective" not in args:
            args += ["--objective", str(PANELS / "panel_objective_phosphate_pgpr.tsv")]
    elif cmd == "crosscheck" and "--core" not in args:
        args += ["--core", str(PANELS / "panel_core_compatibility.tsv")]

    raise SystemExit(subprocess.run([sys.executable, str(script), *args]).returncode)


if __name__ == "__main__":
    main()
