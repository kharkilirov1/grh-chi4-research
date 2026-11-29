#!/usr/bin/env python3
"""Restore exact saved replay inputs, not old source files. No network needed."""
from pathlib import Path, PurePosixPath
import hashlib, tarfile, shutil, tempfile
ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / 'archive'

def verify():
    for line in (ARCHIVE / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        p = ARCHIVE / name
        with p.open('rb') as f:
            actual = hashlib.file_digest(f, 'sha256').hexdigest()
        if actual != digest:
            raise RuntimeError(f'Checksum mismatch: {name}')

def restore():
    seen = {}
    for name in ('weil_chi4_project_v63_residual.tar.gz', 'weil_chi4_v64_replay_inputs.tar.gz', 'weil_chi4_v65_replay_inputs.tar.gz'):
        with tarfile.open(ARCHIVE / name, 'r:gz') as tar:
            for member in tar:
                if not member.isfile() or not member.name.endswith(('.input', '.input.gz')):
                    continue
                p = PurePosixPath(member.name)
                parts = p.parts[1:] if p.parts[0] == 'weil_chi4_project' else p.parts
                if p.is_absolute() or '..' in parts or len(parts) != 2 or parts[0] not in ('audit_v62','audit_v64','audit_v65'):
                    raise ValueError(member.name)
                out = ROOT.joinpath(*parts)
                out.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(member) as src, tempfile.NamedTemporaryFile(dir=out.parent, delete=False) as dst:
                    shutil.copyfileobj(src,dst); tmp = Path(dst.name)
                with tmp.open('rb') as f: digest = hashlib.file_digest(f,'sha256').hexdigest()
                if out.exists():
                    with out.open('rb') as f: old = hashlib.file_digest(f,'sha256').hexdigest()
                    if old == digest:
                        tmp.unlink(); seen[str(out.relative_to(ROOT))]=digest; continue
                    if seen.get(str(out.relative_to(ROOT))) != old:
                        tmp.unlink(); raise RuntimeError(f'Will not overwrite a locally modified input: {out}')
                tmp.replace(out)
                seen[str(out.relative_to(ROOT))]=digest
                print(f'{name}: {out.relative_to(ROOT)}')
    print(f'Restored/verified {len(seen)} distinct replay paths.')

if __name__ == '__main__':
    verify(); restore()
