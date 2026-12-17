"""Where the studio keeps one experiment's data, and how it travels.

    Data/figures/<exp_name>_<stamp>/
        exploration/            the store: panels.py and explore.py read it
            cache/<build>/      the clade grid, one build per parameter set
            cache/_explore/     saved records of EXPLORE_KINDS (explore.py, outbreaks.py, clades.py)
            cache/_panels/      saved records of across_rows, across_ci, across_size, daily
            experiment.json     the experiment's name and stamp
            tx/                 the transmission table (export_transmissions.py)
            runs/               the per-seed export behind the Muller plots
        fig1_model/             Figure 1's model frames (fig1_model.py), made where the output is
        fig1/                   Figure 1 (fig1.py), built locally, never packed
        fig3/ fig4/ fig5/       cache/: that figure's saved records (MEMO_HOME)

A saved record is <kind>_<key>.rec (records.py); its key holds no path and no
file time, so a packed and unpacked store answers from the same records.
Saved records, clades_<scenario>.json, runs/ and tx/ files are gzip-compressed
under their own names (storefile.py). pack archives them as they are; unpack
compresses a plain member while extracting it, so a pack of plain files never
needs its uncompressed size on disk.

Packed into Data_Export/<exp_name>_#<stamp>/figures/ (the run export's figures
folder, scripts/run_export.py; Data_Export/figures/<exp_name>_<stamp>/ until
v2.6.33, still --out), one archive per section,
none over 1 GB; a section that does not fit is split into parts that each
unpack on their own. That folder holds one set: a pack deletes every other
file in it. unpack checks the manifest and replaces each section whole, so an
old file never survives next to a new one.

    python -I figures_data_processing/layout.py migrate [--apply] [--prune]
    python -I figures_data_processing/layout.py prune --stamp 2 [--exp-name NAME] [--apply]
    python -I figures_data_processing/layout.py pack --stamp 2 [--exp-name NAME] [--dest DIR]
    python -I figures_data_processing/layout.py unpack <manifest.txt> [--grid-only]
"""
import argparse, datetime, gzip, hashlib, os, shutil, subprocess, sys, tarfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import storefile as sf
BASE = os.path.join(ROOT, "Data", "figures")
EXPORT = os.path.join(ROOT, "Data_Export", "figures")    # the old place, --out


def export_figures_dir(stamp, exp_name, root=ROOT):
    """The figures folder of the run export Data_Export/<exp_name>_#<stamp>/."""
    return os.path.join(root, "Data_Export", f"{exp_name}_#{stamp}", "figures")
EXPLORATION = "exploration"
# what pack archives. Not fig1/: it holds values derived from patient data that
# may not leave this machine, and the studio builds it locally (fig1.py).
# fig1_model/ holds only fig1_model.FILES, computed without the patient files
MODEL = "fig1_model"
SECTIONS = (EXPLORATION, "fig2", "fig3", "fig4", "fig5", MODEL)
# never packed or unpacked, wherever found
PATIENT = ("patient_global_clock.csv", "patient_intrahost_clock.csv")
# sections a machine builds for itself; anything else under an experiment is stray
LOCAL = ("fig1",)
# panel-cache tag -> the figure it serves; tags not listed serve the exploration tabs
MEMO_HOME = {"p1": "fig4", "p1c": "fig4", "p1h": "fig4",
             "p2": "fig3", "p3": "fig5", "p3b": "fig5"}
# record kinds kept under exploration/cache/_explore
EXPLORE_KINDS = ("anchors", "explore_panel", "outbreak_grid", "outbreaks", "run_clades", "clade_counts")
REC = ".rec"
LIMIT = 1_000_000_000


def exp_tag(stamp, exp_name):
    return f"{exp_name}_{stamp}"


def root_dir(base, stamp, exp_name):
    return os.path.join(os.path.expanduser(base), exp_tag(stamp, exp_name))


def store_dir(base, stamp, exp_name):
    return os.path.join(root_dir(base, stamp, exp_name), EXPLORATION)


def root_of(store):
    s = os.path.normpath(store)
    return os.path.dirname(s) if os.path.basename(s) == EXPLORATION else s


def memo_dir(store, tag):
    home = MEMO_HOME.get(tag)
    s = os.path.normpath(store)
    if home and os.path.basename(s) == EXPLORATION:
        return os.path.join(os.path.dirname(s), home, "cache")
    return os.path.join(s, "cache", "_explore" if tag in EXPLORE_KINDS else "_panels")


def memo_dirs(store):
    return sorted({memo_dir(store, t) for t in list(MEMO_HOME) + [None, EXPLORE_KINDS[0]]})


def _tag(fname):
    """The record kind of a saved record's file name (or of a memo from before records.py)."""
    return fname.rsplit("_", 1)[0] if fname.endswith((REC, ".json")) else None


def _code_hash():
    sys.path.insert(0, HERE)
    import compute
    return compute.code_hash()


def _du(path):
    if os.path.isfile(path):
        return os.path.getsize(path)
    return sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(path) for f in fs)


def _move(src, dst, apply, log):
    """Rename src to dst; into an existing dst, file by file, never overwriting."""
    if not os.path.exists(src):
        return
    if os.path.isdir(src) and not any(fs for _, _, fs in os.walk(src)):
        log.append(f"remove {src}  (empty)")
        if apply:
            shutil.rmtree(src)
        return
    if not os.path.exists(dst):
        log.append(f"move   {src} -> {dst}")
        if apply:
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            os.rename(src, dst)
        return
    if os.path.isdir(src) and os.path.isdir(dst):
        for n in sorted(os.listdir(src)):
            _move(os.path.join(src, n), os.path.join(dst, n), apply, log)
        if apply and not os.listdir(src):
            os.rmdir(src)
        return
    log.append(f"KEEP   {src}  ({dst} exists)")


# ---------------------------------------------------------------- migrate

def legacy_stores(base):
    """(old store, exp_name, stamp) for every pre-v2.5.21 store under base."""
    out = []
    if os.path.isdir(os.path.join(base, "cache")):
        sys.path.insert(0, HERE)
        import compute
        out.append((base, compute.EXP_NAME, "1"))
    for n in sorted(os.listdir(base)) if os.path.isdir(base) else []:
        if n.startswith("exp_") and os.path.isdir(os.path.join(base, n)):
            name, stamp = n[4:].rsplit("_", 1)
            out.append((os.path.join(base, n), name, stamp))
    return out


def route_memos(store, apply, log):
    """Panel caches out of exploration/cache/_panels into the figure they serve."""
    src = os.path.join(store, "cache", "_panels")
    if not os.path.isdir(src):
        return
    for f in sorted(os.listdir(src)):
        d = memo_dir(store, _tag(f))
        if d != src:
            if apply:
                os.makedirs(d, exist_ok=True)
                os.rename(os.path.join(src, f), os.path.join(d, f))
            log.append(f"route  {f} -> {os.path.relpath(d, root_of(store))}")


def _stale(path, current, builds):
    """Why nothing can read the saved record at `path`, or None. Line 1 only."""
    import json
    try:
        with sf.reader(path) as fh:
            head = json.loads(fh.readline())
        kind, version, inputs = head["kind"], head["version"], head.get("inputs") or {}
    except Exception:                                            # noqa: BLE001
        return "not a saved record"
    if current.get(kind) != version:
        return "another version of its record kind"
    if any(n.split(":")[0] == "clade_build" and c not in builds for n, c in inputs.items()):
        return "read a clade build that is gone"
    return None


def prune(store, apply, log):
    """Builds at another version, memos from before records.py, and saved
    records nothing can read: at another version of their kind, or keyed on a
    clade build whose content is no longer on disk.

    A record is keyed on its kind's version and its inputs' content, so a stale
    one is never served; this is about disk, not correctness.
    """
    h = _code_hash()
    cache = os.path.join(store, "cache")
    names = sorted(os.listdir(cache)) if os.path.isdir(cache) else []
    cur = [os.path.join(cache, n, "index.json") for n in names if n.endswith("__" + h)]
    cur = [f for f in cur if os.path.isfile(f)]
    freed = 0
    if os.path.basename(os.path.normpath(store)) == EXPLORATION:
        root = root_of(store)
        for n in sorted(os.listdir(root)):
            if n not in SECTIONS + LOCAL:
                p = os.path.join(root, n)
                freed += _du(p)
                log.append(f"delete {p}  (not a section of this layout)")
                if apply:
                    shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
    if names and not cur:
        log.append(f"keep   {cache}  (no build at {h}: a new clade_build version? nothing deleted)")
        return freed
    for n in names:
        p = os.path.join(cache, n)
        why = ("build at another code hash" if os.path.isdir(p) and not n.startswith("_")
               and not n.endswith("__" + h) else "nothing reads it" if os.path.isfile(p) else None)
        if why:
            freed += _du(p)
            log.append(f"delete {p}  ({why})")
            if apply:
                shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
    import json
    import kinds
    import records
    current, builds = {k: kinds.version(k) for k in kinds.KINDS}, set()
    for f in cur:
        with open(f) as fh:
            idx = json.load(fh)
        builds.add(records.index_digest(idx, os.path.dirname(f), [f"clades_{s}.json" for s in idx.get("scenarios", [])]))
    for d in memo_dirs(store):
        why = {}
        for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
            p = os.path.join(d, f)
            w = ("a memo from before records.py" if f.endswith(".json") else
                 _stale(p, current, builds) if f.endswith(REC) else None)
            if w:
                why.setdefault(w, []).append(p)
        for w, ps in why.items():
            freed += sum(os.path.getsize(p) for p in ps)
            log.append(f"delete {len(ps)} files in {d}  ({w})")
            if apply:
                for p in ps:
                    os.remove(p)
    return freed


def _roots(base):
    return sorted(os.path.join(base, n) for n in os.listdir(base)
                  if os.path.isdir(os.path.join(base, n, EXPLORATION))) if os.path.isdir(base) else []


def migrate(base, apply, do_prune):
    log, freed = [], 0
    legacy = legacy_stores(base)
    if do_prune:
        for old, _, _ in legacy:
            freed += prune(old, apply, log)
        for root in _roots(base):
            freed += prune(os.path.join(root, EXPLORATION), apply, log)
    for old, name, stamp in legacy:
        root = root_dir(base, stamp, name)
        store = os.path.join(root, EXPLORATION)
        for sub in ("cache", "tx", "runs"):
            _move(os.path.join(old, sub), os.path.join(store, sub), apply, log)
        _move(os.path.join(old, "fig1"), os.path.join(root, "fig1"), apply, log)
        if apply and old != base and os.path.isdir(old) and not os.listdir(old):
            os.rmdir(old)
    for root in _roots(base):
        route_memos(os.path.join(root, EXPLORATION), apply, log)
    return log, freed


# ---------------------------------------------------------------- pack

def section_files(root, section, h):
    """(path on disk, name in the archive) for one section, current builds only."""
    top = os.path.join(root, section)
    base = os.path.dirname(root)
    out = []
    if section == MODEL:
        sys.path.insert(0, HERE)
        from fig1_model import FILES as model_files
    for d, dirs, fs in os.walk(top):
        for n in [n for n in dirs if n in LOCAL]:
            print(f"[pack] WARNING: skipped {os.path.join(d, n)}: {n}/ is never packed", file=sys.stderr)
            dirs.remove(n)
        if section == EXPLORATION and os.path.dirname(d) == top and os.path.basename(d) == "cache":
            dirs[:] = sorted(n for n in dirs if n.startswith("_") or n.endswith("__" + h))
            fs = []
        else:
            dirs.sort()
        for f in sorted(fs):
            if f in LOCAL:
                print(f"[pack] WARNING: skipped {os.path.join(d, f)}: never packed", file=sys.stderr)
            elif f in PATIENT or section == MODEL and (d != top or f not in model_files):
                raise SystemExit(f"[pack] REFUSING: {os.path.join(d, f)}: "
                                 + ("a patient file" if f in PATIENT else f"{MODEL}/ holds only "
                                    + ", ".join(model_files)))
            elif not f.endswith(".tmp"):
                p = os.path.join(d, f)
                out.append((p, os.path.relpath(p, base)))
    return out


class _Part:
    def __init__(self, path):
        self.path, self.raw = path, open(path, "wb")
        self.gz = gzip.GzipFile(fileobj=self.raw, mode="wb", compresslevel=6, mtime=0)
        self.tar, self.n = tarfile.open(fileobj=self.gz, mode="w"), 0

    def close(self):
        self.tar.close(); self.gz.close(); self.raw.close()


def pack(base, stamp, exp_name, out, limit=LIMIT, dest=None):
    h, root = _code_hash(), root_dir(base, stamp, exp_name)
    tag, day = exp_tag(stamp, exp_name), datetime.date.today().strftime("%Y%m%d")
    dest = dest or os.path.join(out, tag)
    os.makedirs(dest, exist_ok=True)
    made = []
    every = {s: section_files(root, s, h) for s in SECTIONS}   # every refusal before any archive
    for section in SECTIONS:
        files = every[section]
        if not files:
            continue
        stem, parts, cur = f"{tag}_{section}_{h}_{day}", [], None
        for p, arc in files:
            size = os.path.getsize(p)
            if cur and cur.n and cur.raw.tell() + size + (1 << 20) > limit:
                cur.close(); cur = None
            if cur is None:
                cur = _Part(os.path.join(dest, f"{stem}_part{len(parts) + 1:02d}.tar.gz"))
                parts.append(cur)
            cur.tar.add(p, arcname=arc, recursive=False)
            cur.n += 1
        cur.close()
        if len(parts) == 1:
            os.replace(parts[0].path, os.path.join(dest, f"{stem}.tar.gz"))
            parts[0].path = os.path.join(dest, f"{stem}.tar.gz")
        for q in parts:
            made.append((section, q.path, q.n))
        print(f"[pack] {section}: {len(files)} files in {len(parts)} archive(s)", flush=True)
    return h, dest, made


def _sha256(p):
    s = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            s.update(b)
    return s.hexdigest()


def _marker():
    sys.path[:0] = [p for p in (HERE, ROOT) if p not in sys.path]
    import kinds
    import versions
    return versions.marker({k: kinds.code(k) for k in kinds.KINDS})


def manifest(h, dest, made, stamp, exp_name, extra, marker=None):
    """Write the set's manifest; `marker` (versions.marker(), this checkout's by
    default) goes on its `versions` line as one-line JSON."""
    import json
    marker = _marker() if marker is None else marker
    tag, day = exp_tag(stamp, exp_name), datetime.date.today().strftime("%Y%m%d")
    rows = []
    for section, p, n in made:
        rows.append(f"  {os.path.basename(p)}  {os.path.getsize(p)/1e6:8.1f} MB  {n:6d} files  sha256 {_sha256(p)}")
    try:
        commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception:
        commit = "unknown"
    missing = [s for s in SECTIONS if s not in {m[0] for m in made}]
    txt = "\n".join([
        f"studio data, {exp_name} #{stamp}",
        f"packed       {datetime.datetime.now().isoformat(timespec='seconds')}",
        f"build hash   {h}",
        f"commit       {commit}",
        f"versions     {json.dumps(marker, sort_keys=True, separators=(',', ':'))}",
        *[f"{k:<12} {v}" for k, v in extra],
        f"sections     {', '.join(sorted({m[0] for m in made}, key=SECTIONS.index))}",
        f"absent       {', '.join(missing) or 'none'}",
        "",
        *rows,
        "",
        "on the studio box, from the repo root, with the studio stopped (checks every",
        "archive, then replaces each section whole):",
        f"    python -I figures_data_processing/layout.py unpack <path to>/{tag}_{h}_{day}.manifest.txt",
        "",
    ])
    f = os.path.join(dest, f"{tag}_{h}_{day}.manifest.txt")
    open(f, "w").write(txt)
    return f, txt


def drop_other_sets(dest, keep):
    """Everything in an experiment's export folder that is not the set just made."""
    gone = []
    for n in sorted(os.listdir(dest)):
        p = os.path.join(dest, n)
        if os.path.isfile(p) and p not in keep:
            os.remove(p)
            gone.append(n)
    return gone


# ---------------------------------------------------------------- unpack

def read_manifest(path):
    name = stamp = h = None
    rows = []
    for line in open(path):
        if line.startswith("studio data, "):
            name, _, stamp = line[len("studio data, "):].strip().rpartition(" #")
        elif line.startswith("build hash"):
            h = line.split()[-1]
        elif " sha256 " in line:
            f = line.split()
            rows.append((f[0], int(f[3]), f[-1]))
    return name, stamp, h, rows


def read_marker(path):
    """The version marker a manifest records, or None (packed before v2.7.20)."""
    import json
    for line in open(path):
        if line.startswith("versions "):
            return json.loads(line.split(None, 1)[1])
    return None


def marker_differences(packed, here):
    """['kind: packed X, here Y'] for every record kind whose version differs."""
    a, b = (packed or {}).get("kinds", {}), here.get("kinds", {})
    return [f"{k}: packed {a.get(k, '-')}, here {b.get(k, '-')}" for k in sorted(set(a) | set(b))
            if a.get(k) != b.get(k)]


def grid_builds():
    """The clade builds of the precompute grid, as folder names less the __<token>."""
    import compute
    import sweep
    return {compute.params_key(p).rsplit("__", 1)[0] for p in sweep.grid()}


def off_grid(name, grid):
    """Whether cache/<name> is a clade build outside `grid` (grid_builds())."""
    return not name.startswith("_") and "__" in name and name.rsplit("__", 1)[0] not in grid


def unpack(mpath, base, force=False, grid_only=False):
    """Check every archive a manifest lists, then replace each section whole.

    Nothing changes unless every archive is present, matches its checksum and
    holds only <tag>/<section>/ files. A section the manifest does not carry is
    removed, as is anything that is not a section; LOCAL ones (fig1/) stay.
    Members are extracted one at a time, a plain one compressed on the way
    (storefile.put). grid_only: clade builds outside the precompute grid are
    not extracted.
    """
    name, stamp, h, rows = read_manifest(mpath)
    if not (name and stamp and h and rows):
        raise SystemExit(f"[unpack] {mpath}: not a pack manifest")
    diff = marker_differences(read_marker(mpath), _marker())
    if diff:
        print("[unpack] WARNING: record kinds at another version here than in the pack; their "
              "records are recomputed on request, not served from the pack:\n  " + "\n  ".join(diff),
              file=sys.stderr)
    here = _code_hash()
    if h != here and not force:
        raise SystemExit(f"[unpack] REFUSING: packed at build hash {h}, this checkout computes "
                         f"{here}, so the studio would ignore every build. Check out the "
                         f"manifest's commit, or pass --force.")
    src = os.path.dirname(os.path.abspath(mpath))
    bad = []
    for f, _, sha in rows:
        p = os.path.join(src, f)
        if not os.path.isfile(p):
            bad.append(f"{f}: missing")
        elif _sha256(p) != sha:
            bad.append(f"{f}: checksum differs (copy incomplete?)")
    if bad:
        raise SystemExit("[unpack] REFUSING, nothing changed:\n  " + "\n  ".join(bad))
    tag = exp_tag(stamp, name)
    root, stage = os.path.join(base, tag), os.path.join(base, f".unpack_{tag}")
    shutil.rmtree(stage, ignore_errors=True)
    os.makedirs(stage)
    log, packed = [], set()
    grid, skipped = grid_builds() if grid_only else None, set()
    try:
        for f, n, _ in rows:
            with tarfile.open(os.path.join(src, f), "r:gz") as t:
                seen = 0
                for m in t:
                    seen += 1
                    parts = m.name.split("/")
                    if len(parts) < 3 or parts[0] != tag or parts[1] not in SECTIONS \
                            or ".." in parts or set(parts) & set(LOCAL + PATIENT) or not m.isreg() \
                            or m.name.startswith("/"):
                        raise SystemExit(f"[unpack] REFUSING, nothing changed: {f} holds "
                                         f"{m.name!r}, outside {tag}/<section>/")
                    packed.add(parts[1])
                    if grid_only and parts[1:3] == [EXPLORATION, "cache"] and len(parts) > 4 \
                            and off_grid(parts[3], grid):
                        skipped.add(parts[3])
                        continue
                    dest = os.path.join(stage, *parts)
                    os.makedirs(os.path.dirname(dest), exist_ok=True)
                    sf.put(t.extractfile(m), dest)
                    os.utime(dest, (m.mtime, m.mtime))
                if seen != n:
                    raise SystemExit(f"[unpack] REFUSING, nothing changed: {f} holds "
                                     f"{seen} files, the manifest says {n}")
        if skipped:
            log.append(f"skipped {len(skipped)} clade builds outside the grid: "
                       f"{', '.join(sorted(skipped)[:3])}{', ...' if len(skipped) > 3 else ''}")
        os.makedirs(root, exist_ok=True)
        for s in SECTIONS:
            p = os.path.join(root, s)
            if os.path.exists(p):
                shutil.rmtree(p)
                log.append(f"{'replace' if s in packed else 'delete '} {s}/")
            elif s in packed:
                log.append(f"add     {s}/")
            if s in packed and os.path.isdir(os.path.join(stage, tag, s)):
                os.rename(os.path.join(stage, tag, s), p)
        for n in sorted(os.listdir(root)):
            if n not in SECTIONS + LOCAL:
                p = os.path.join(root, n)
                shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
                log.append(f"delete  {n}  (not a section of this layout)")
    finally:
        shutil.rmtree(stage, ignore_errors=True)
    return root, h, log


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("migrate", help="move pre-v2.5.21 stores into this layout")
    m.add_argument("--base", default=BASE)
    m.add_argument("--apply", action="store_true", help="without it, only print the plan")
    m.add_argument("--prune", action="store_true", help="also delete stale builds and caches")
    r = sub.add_parser("prune", help="delete one experiment's stale builds, caches and stray sections")
    r.add_argument("--base", default=BASE)
    r.add_argument("--stamp", required=True)
    r.add_argument("--exp-name", default=None)
    r.add_argument("--apply", action="store_true", help="without it, only print the plan")
    u = sub.add_parser("unpack", help="check a pack manifest's archives and install them")
    u.add_argument("manifest")
    u.add_argument("--base", default=BASE)
    u.add_argument("--force", action="store_true", help="install although the build hash differs")
    u.add_argument("--grid-only", action="store_true",
                   help="leave out clade builds outside the precompute grid (sweep.grid())")
    p = sub.add_parser("pack", help="archive one experiment into Data_Export/<name>_#<stamp>/figures")
    p.add_argument("--base", default=BASE)
    p.add_argument("--dest", default=None, help="the folder [Data_Export/<name>_#<stamp>/figures]")
    p.add_argument("--out", default=None, help="old layout: <OUT>/<name>_<stamp>/ instead")
    p.add_argument("--stamp", required=True)
    p.add_argument("--exp-name", default=None)
    p.add_argument("--limit-mb", type=int, default=LIMIT // 1_000_000)
    p.add_argument("--note", action="append", default=[], help="KEY=VALUE line for the manifest")
    a = ap.parse_args()
    if a.cmd == "migrate":
        log, freed = migrate(a.base, a.apply, a.prune)
        moves = [l for l in log if not l.startswith("route")]
        routed = len(log) - len(moves)
        print("\n".join(moves) or "nothing to move")
        if routed:
            print(f"route  {routed} figure panel caches out of exploration/cache/_panels")
        if a.prune:
            print(f"frees  {freed/1e9:.2f} GB")
        if not a.apply:
            print("dry run: nothing changed. --apply to do it.")
        return 0
    if a.cmd == "unpack":
        root, h, log = unpack(a.manifest, a.base, a.force, a.grid_only)
        print("\n".join(f"[unpack] {l}" for l in log))
        print(f"[unpack] {root} at build hash {h}. Restart the studio to drop its memory cache.")
        return 0
    if a.exp_name is None:
        sys.path.insert(0, HERE)
        import compute
        a.exp_name = compute.EXP_NAME
    if a.cmd == "prune":
        log = []
        freed = prune(store_dir(a.base, a.stamp, a.exp_name), a.apply, log)
        print("\n".join(log) or "nothing to prune")
        print(f"frees  {freed/1e9:.2f} GB" + ("" if a.apply else "\ndry run: nothing changed. --apply to do it."))
        return 0
    dest = a.dest or (None if a.out else export_figures_dir(a.stamp, a.exp_name))
    h, dest, made = pack(a.base, a.stamp, a.exp_name, a.out, a.limit_mb * 1_000_000, dest)
    if not made:
        print(f"[pack] nothing under {root_dir(a.base, a.stamp, a.exp_name)}", file=sys.stderr)
        return 1
    f, txt = manifest(h, dest, made, a.stamp, a.exp_name, [n.split("=", 1) for n in a.note])
    for n in drop_other_sets(dest, {p for _, p, _ in made} | {f}):
        print(f"[pack] deleted {n}: not part of this set")
    print(txt)
    print(f"[pack] manifest {f}")
    return 0


if __name__ == "__main__":
    sys.path[:0] = [HERE, ROOT]      # this checkout's simplicity/, not the installed one
    sys.exit(main())
