"""Check the distributed contents against the release manifest."""
from hashlib import sha256
from pathlib import Path, PurePosixPath


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    records = (root / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    checked = set()
    for record in records:
        expected, name = record.split("  ", 1)
        relative_path = PurePosixPath(name)
        if (relative_path.is_absolute() or ".." in relative_path.parts
                or "\\" in name or ":" in name or name in checked):
            raise ValueError(f"Invalid manifest member: {name}")
        data = (root / relative_path).read_bytes()
        if sha256(data).hexdigest() != expected:
            raise ValueError(f"SHA-256 mismatch: {name}")
        checked.add(name)
    print(f"{len(checked)} SHA-256 entries verified.")


if __name__ == "__main__":
    main()
