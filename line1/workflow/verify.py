from hashlib import file_digest
from pathlib import Path
import sys

OUT = Path(__file__).resolve().parents[1]
PILOT = OUT.parents[1]
MANIFESTS = [
    ("v8/frozen_v8.sha256", "v8/frozen_v8"),
    ("v8/final_evaluation/outputs.sha256", "v8/final_evaluation"),
    ("v7/frozen_v7.sha256", "."),
    ("v7/frozen_v7.external.sha256", "."),
    ("v7/frozen_v7/frozen_v7.sha256", "v7/frozen_v7"),
    ("v6/frozen_v6.sha256", "."),
    ("v6/frozen_v6.resources.sha256", "."),
    ("v6/blind_benchmark/benchmark_outputs.sha256", "v6/blind_benchmark"),
    ("v7/final_evaluation/REPORT.sha256", "v7/final_evaluation"),
    *[(f"v7/final_evaluation/{block}/outputs.sha256", f"v7/final_evaluation/{block}")
      for block in ("chrX_blind", "post_v6_reuse")],
]

def safe_path(path):
    # Inspect each symlink destination before walking into it.
    import os
    pending = list(path.absolute().parts[1:])
    resolved = Path("/")
    links = 0
    while pending:
        part = pending.pop(0)
        if "sealed" in part.casefold():
            raise PermissionError("Excluded path")
        if part == "..":
            resolved = resolved.parent
        elif part != ".":
            candidate = resolved / part
            if candidate.is_symlink():
                links += 1
                if links > 40:
                    raise ValueError("too many symlinks")
                target = Path(os.readlink(candidate))
                if target.is_absolute():
                    resolved = Path("/")
                pending[:0] = target.parts[1:] if target.is_absolute() else target.parts
            else:
                resolved = candidate
    return resolved

def digest(path):
    with safe_path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()

def main():
    errors = 0
    for manifest, base in MANIFESTS:
        source = safe_path(PILOT / manifest)
        counts = dict(ok=0, failed=0, excluded=0)
        for line in source.read_text().splitlines():
            if not line:
                continue
            expected, name = line.split(maxsplit=1)
            name = name.removeprefix("*")
            try:
                if digest(PILOT / base / name) != expected:
                    raise ValueError("digest mismatch")
            except PermissionError:
                counts["excluded"] += 1
            except (OSError, ValueError) as exc:
                counts["failed"] += 1
                print(f"FAIL {manifest} :: {name} ({exc})", flush=True)
            else:
                counts["ok"] += 1
        print(manifest, digest(source), counts, flush=True)
        errors += counts["failed"]
    return int(bool(errors))

if __name__ == "__main__":
    sys.exit(main())
