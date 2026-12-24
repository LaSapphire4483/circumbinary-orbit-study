"""Reconstruct the cross-review inputs from the checked-out archive, offline."""
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CODEX = HERE.parent / 'codex'


def prepare():
    plan = []
    for entry in (HERE / 'INPUTS.sha256').read_text().splitlines():
        digest, name = entry.split('  ', 1)
        dest = HERE / name
        rel = Path(name).relative_to('inputs')
        if rel.is_absolute() or '..' in rel.parts or rel.parts[0] not in {'round-03','round-04','round-05','codex'}:
            raise ValueError(name)
        if rel.parts[0] == 'codex':
            sources = [CODEX / folder / rel.relative_to('codex') for folder in ('', 'data', 'input')]
        else:
            sources = [ROOT / rel]
        src = next((p for p in sources if p.is_file() and sha256(p.read_bytes()).hexdigest() == digest), None)
        if src is None:
            raise ValueError(f'Input missing or changed in checkout: {rel}')
        if dest.exists() and sha256(dest.read_bytes()).hexdigest() != digest:
            raise ValueError(f'Local input differs, preserving it: {dest}')
        plan.append((src, dest))
    for src, dest in plan:
        if not dest.exists():
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(src.read_bytes())
    print(f'{len(plan)} matching input files ready')


if __name__ == '__main__':
    prepare()
