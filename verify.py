"""Reproduce all finite checks in this directory using only the standard library."""
from pathlib import Path
import difflib
import subprocess
import sys

CHECKS = (
    ("check_local", "local_checks"),
    ("check_extensions", "extension_checks"),
    ("check_patterns", "pattern_checks"),
    ("expansion", "expansion"),
    ("degree", "degree"),
    ("certify", "verification"),
)


def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or later with assertions enabled.")
    base = Path(__file__).resolve().parent
    for name, saved in CHECKS:
        print(f"Running {name}.py", flush=True)
        p = subprocess.run([sys.executable, "-I", "-B", name+".py"],
                           cwd=base, check=True, stdout=subprocess.PIPE)
        got = p.stdout.decode("utf-8").replace("\r\n","\n")
        expected = (base / (saved+".txt")).read_text(encoding="utf-8")
        if got != expected:
            diff = difflib.unified_diff(expected.splitlines(True), got.splitlines(True),
                                        saved+".txt", name+".py output")
            raise SystemExit("Output mismatch.\n"+"".join(diff))
        print("  PASS", saved+".txt")
    print("All six transcripts reproduced.")


if __name__ == "__main__":
    main()
