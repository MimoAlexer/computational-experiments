#!/usr/bin/env python3
"""Offline reference integrity checks, including exact rerun comparison."""
from pathlib import Path
from hashlib import sha256
import sys

ROOT=Path(__file__).resolve().parent.parent

def digest(p):
    h=sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()


def require(value, message):
    if not value:
        raise SystemExit(message)


def verify():
    for filename in ('PROTOCOL.sha256','reference/PRIMARY.sha256','SHA256SUMS'):
        manifest=ROOT/filename
        require(manifest.is_file(),f'Missing {filename}')
        lines=manifest.read_text(encoding='utf-8').splitlines()
        require(len(lines)>0,f'Empty {filename}')
        for line in lines:
            expected,name=line.split('  ',1)
            target=(ROOT/name).resolve()
            require(ROOT in target.parents and target.is_file(),f'Missing file {name}')
            require(digest(target)==expected,f'Checksum mismatch for {name}')
        print(f'{filename} verified {len(lines)} files')


def compare(output, mode, strict):
    ref=ROOT/'reference'
    paths=sorted(p.relative_to(ref) for p in ref.rglob('*')
                 if p.suffix in ('.csv','.json') and (mode=='all' or p.parent==ref/'raw'))
    actual=sorted(p.relative_to(output) for p in output.rglob('*') if p.suffix in ('.csv','.json'))
    require(paths==actual,'Missing or unexpected CSV/JSON outputs')
    failed=[]
    lines=[]
    for path in paths:
        new=digest(output/path)
        lines.append(f'{new}  {path}')
        if new!=digest(ref/path):
            failed.append(str(path))
    (output/'RERUN.sha256').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(f'{len(paths)-len(failed)}/{len(paths)} regenerated CSV and JSON files byte-identical')
    if failed:
        print('Differences in', ', '.join(failed),file=sys.stderr)
        print('Inspect differences before using this run. Floating-point math and formatting can vary across toolchains.',file=sys.stderr)
        if strict:
            raise SystemExit(1)


if __name__=='__main__':
    if sys.argv[1:]==['verify']:
        verify()
    elif len(sys.argv)==5 and sys.argv[1]=='compare':
        compare(Path(sys.argv[2]),sys.argv[3],int(sys.argv[4]))
    else:
        raise SystemExit('Use ./run.sh or ./run.sh --verify-only')
