#!/usr/bin/env python3
"""Convert an existing store in place to compressed files (storefile.py).

    python -I figures_data_processing/compress_store.py <store> [--dry-run] [--drop-off-grid]

<store>: an experiment's folder under Data/figures (or its exploration/). Every
saved record, clades_<scenario>.json, runs/ and tx/ file that is still plain is
written compressed to a temp file beside it, read back, compared with the
original by sha256 of the content, and only then put in its place (file times
kept). A file already compressed is skipped, so a stopped pass is simply run
again; a temp file a stopped pass left is deleted first. No content changes, so
no key and no content digest does.

--drop-off-grid first lists the clade builds outside the precompute grid
(sweep.grid(): since v2.7.24 without m_T = 0), then deletes their folders.
Their saved records go with `layout.py prune --apply` afterwards.
--dry-run lists and sizes, changes nothing.

A fig1/ folder is never entered, and no patient file is touched.
"""
import argparse, hashlib, os, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import layout
import storefile as sf

TMP = ".compress_store.tmp"


def files(root):
    """Every file of the store's sections, never under a LOCAL folder (fig1/)."""
    for s in layout.SECTIONS:
        for d, dirs, fs in os.walk(os.path.join(root, s)):
            dirs[:] = sorted(n for n in dirs if n not in layout.LOCAL)
            for f in sorted(fs):
                if f not in layout.PATIENT:
                    yield os.path.join(d, f)


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(sf.CHUNK), b""):
            h.update(b)
    return h.hexdigest()


def compress(path):
    """One plain file compressed in place; returns (bytes before, bytes after)."""
    tmp = path + TMP
    with open(path, "rb") as src:
        sf.put(src, tmp, like=path)
    if sf.digest(tmp)[1] != _sha(path):
        os.remove(tmp)
        raise RuntimeError(f"{path}: the compressed copy does not read back as the original; left as it was")
    before, after = os.path.getsize(path), os.path.getsize(tmp)
    shutil.copystat(path, tmp)
    os.replace(tmp, path)
    return before, after


def off_grid(root):
    """[(folder, bytes)] of the clade builds outside the precompute grid."""
    cache = os.path.join(root, layout.EXPLORATION, "cache")
    grid = layout.grid_builds()
    return [(os.path.join(cache, n), layout._du(os.path.join(cache, n)))
            for n in (sorted(os.listdir(cache)) if os.path.isdir(cache) else [])
            if os.path.isdir(os.path.join(cache, n)) and layout.off_grid(n, grid)]


def run(store, dry=False, drop=False, out=print):
    root = layout.root_of(os.path.abspath(os.path.expanduser(store)))
    if not os.path.isdir(os.path.join(root, layout.EXPLORATION)):
        raise SystemExit(f"[compress] {root}: no {layout.EXPLORATION}/, not a store")
    size0 = sum(layout._du(os.path.join(root, s)) for s in layout.SECTIONS if os.path.exists(os.path.join(root, s)))
    freed = 0
    if drop:
        gone = off_grid(root)
        for p, n in gone:
            out(f"[compress] off the grid: {os.path.relpath(p, root)}  {n / 1e6:.1f} MB")
        freed = sum(n for _, n in gone)
        out(f"[compress] {len(gone)} clade builds outside the grid, {freed / 1e9:.2f} GB"
            + ("" if dry or not gone else ": deleting"))
        if not dry:
            for p, _ in gone:
                shutil.rmtree(p)
    todo, n_gz = [], 0
    for p in files(root):
        if p.endswith(TMP):
            out(f"[compress] leftover of a stopped pass: {os.path.relpath(p, root)}"
                + ("" if dry else ", deleted"))
            if not dry:
                os.remove(p)
        elif sf.compressed(p) and not p.endswith(".tmp"):
            if sf.is_gz(p):
                n_gz += 1
            else:
                todo.append(p)
    plain = sum(os.path.getsize(p) for p in todo)
    out(f"[compress] {root}: {size0 / 1e9:.3f} GB; {len(todo)} plain files ({plain / 1e9:.3f} GB) to compress, "
        f"{n_gz} already compressed")
    if dry:
        out("[compress] dry run: nothing changed")
        return dict(before=size0, after=size0, files=len(todo), dropped=freed)
    b = a = 0
    for i, p in enumerate(todo, 1):
        x, y = compress(p)
        b, a = b + x, a + y
        if i % 500 == 0 or x > 50e6:
            out(f"[compress] {i}/{len(todo)}  {b / 1e9:.3f} GB -> {a / 1e9:.3f} GB")
    size1 = sum(layout._du(os.path.join(root, s)) for s in layout.SECTIONS if os.path.exists(os.path.join(root, s)))
    out(f"[compress] {len(todo)} files: {b / 1e9:.3f} GB -> {a / 1e9:.3f} GB"
        + (f" ({b / a:.1f}x)" if a else ""))
    out(f"[compress] store {size0 / 1e9:.3f} GB -> {size1 / 1e9:.3f} GB")
    return dict(before=size0, after=size1, files=len(todo), dropped=freed)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("store")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--drop-off-grid", action="store_true")
    a = ap.parse_args()
    if os.path.realpath(os.getcwd()) != os.path.realpath(ROOT):
        print(f"[compress] run from the repository root ({ROOT}), not {os.getcwd()}: "
              f"cd {ROOT} && python -I figures_data_processing/compress_store.py ...", file=sys.stderr)
        return 2
    run(a.store, a.dry_run, a.drop_off_grid)
    return 0


if __name__ == "__main__":
    sys.exit(main())
