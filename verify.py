"""Check trusted manifest and every member, including unexpected files."""
from pathlib import Path
import hashlib, sys, json
def verify(root, expected):
    manifest = root / 'manifest.json'
    if root.is_symlink() or manifest.is_symlink():
        raise ValueError('linked package')
    raw = manifest.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError('manifest digest')
    entries = json.loads(raw)
    for path in root.rglob('*'):
        if path.is_symlink():
            raise ValueError('linked member')
        if path == manifest or path.is_dir():
            continue
        name = path.relative_to(root).as_posix()
        if not path.is_file() or entries.pop(name, None) != hashlib.sha256(path.read_bytes()).hexdigest():
            raise ValueError('mismatch: ' + name)
    if entries:
        raise ValueError('missing member')
if __name__ == '__main__':
    verify(Path(__file__).resolve().parent, sys.argv[1])
    print('Verified package')
