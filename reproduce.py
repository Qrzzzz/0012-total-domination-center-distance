"""Replay the public Hexagon v1 checks without modifying the checkout."""

from hashlib import sha256
from pathlib import Path
from shutil import copytree
from subprocess import run
from sys import executable
from tempfile import TemporaryDirectory


def main():
    root = Path(__file__).resolve().parent
    manifest = (root / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines()
    for line in manifest:
        expected, relative_path = line.split("  ", 1)
        observed = sha256((root / relative_path).read_bytes()).hexdigest()
        if observed != expected:
            raise SystemExit(f"Checksum mismatch: {relative_path}")
    print(f"Verified {len(manifest)} public source files.", flush=True)

    commands = (
        ("verification/verify_pinned_witnesses.py", "certificates/witnesses"),
        ("verification/extremal_verify.py", "--source-round4", "source_round4"),
        ("verification/minimum_replicate.py",),
        ("source_round4/verification/verify_round4.py",),
    )
    with TemporaryDirectory(prefix="0012-replay-") as temp:
        work = Path(temp) / "anc"
        copytree(root / "anc", work)
        for args in commands:
            print("python -B " + " ".join(args), flush=True)
            run([executable, "-B", *args], cwd=work, check=True)
    print("All four checks passed. The original inputs were preserved.")


if __name__ == "__main__":
    main()
