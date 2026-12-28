"""Requires a trusted package digest and a new external destination."""
import sys, argparse, subprocess
from pathlib import Path
root = Path(__file__).resolve().parent
sys.path.insert(0, str(root))
from verify import verify
parser = argparse.ArgumentParser()
parser.add_argument('digest')
parser.add_argument('route', choices=['aggregate','illustrated','metadata','tables','fixed'])
parser.add_argument('destination', type=Path)
parser.add_argument('--source',type=Path)
parser.add_argument('--contract',type=Path)
parser.add_argument('--sha256')
def main():
    a = parser.parse_args()
    verify(root, a.digest)
    d = a.destination.resolve()
    if not __debug__ or d.exists() or root in d.parents or a.destination.is_symlink():
        parser.error('use a new external output path, with assertions enabled')
    if any(p and (p.is_symlink() or root in p.resolve().parents) for p in (a.source,a.contract)):
        parser.error('expected regular external inputs')
    src = root / 'src'
    if a.route in ('aggregate','illustrated'):
        if not a.source or a.contract or a.sha256:
            parser.error('supply --source with the five authorised derived files, or run metadata without data')
        if a.source.resolve() in d.parents:
            parser.error('keep outputs outside the input directory')
        sys.path.insert(0,str(src))
        import aggregate
        try:
            aggregate.load_external(a.source)
        except (OSError,ValueError) as exc:
            parser.error(str(exc))
        aggregate.main(d,a.route=='illustrated')
    elif a.route == 'fixed':
        if not (a.source and a.contract and a.sha256):
            parser.error('missing fixed inputs')
        subprocess.run([sys.executable,'-I','-B','-X','utf8',str(src/'run_fixed.py'),str(a.source),str(a.contract),a.sha256,str(d)],check=True)
    else:
        if a.contract or (a.route=='tables' and not (a.source and a.sha256)) or (a.route=='metadata' and (a.source or a.sha256)):
            parser.error('wrong arguments for route')
        sys.path.insert(0,str(src))
        from descriptive import build
        build(a.source,a.sha256,d)
    verify(root,a.digest)
    print('Completed',a.route)
if __name__ == '__main__':
    main()
