"""The AST digest that replaces the whole-file hash, written once and imported
by both compute.py and panels.py.

A build and a panel memo are named after the code that produced them, so that a
change to the maths cannot be served out of a stale answer -- that is on the
record: an uncommitted one-line change to the clade walk altered what a clade
is while compute.py was untouched, and 24 builds carried the new maths under a
key claiming the old.

Hashing the raw bytes also names everything that is NOT the maths. A comment, a
docstring, a blank line or a reformat moved the key and orphaned the lot: 168
clade builds, an HPC array resubmit, and 2 GB of panel memos. The stale
`mt percent` docstring in compute.py sat unfixed for exactly that reason.

So hash what the code DOES: parse it, drop docstrings, dump the tree without
line numbers. Comments never reach the AST, docstrings are removed here, and
`include_attributes=False` drops lineno/col_offset -- which matters most,
because inserting one comment shifts every line number below it.

What this does NOT make free: renaming a local variable, since names are in the
AST. That is the right trade -- a rename is a code edit, and the cheap thing to
get wrong is prose.
"""
import ast
import hashlib
import inspect
import os
import textwrap


def _strip_docstrings(tree):
    """Every docstring out of the tree. Collected first, then mutated: ast.walk
    yields lazily, so editing a body mid-walk changes what it visits."""
    holders = [n for n in ast.walk(tree)
               if isinstance(n, (ast.Module, ast.ClassDef, ast.FunctionDef,
                                 ast.AsyncFunctionDef))]
    for node in holders:
        body = node.body
        if (body and isinstance(body[0], ast.Expr)
                and isinstance(body[0].value, ast.Constant)
                and isinstance(body[0].value.value, str)):
            node.body = body[1:] or [ast.Pass()]
    return tree


# Computed digest -> the value already published, for the build hash
# (compute.code_hash) and the transmission table's code hash
# (export_transmissions.code_hash, panels.tx_code_hash). Add an entry only for
# a change shown byte-identical on a fixture, the proof recorded in CHANGELOG.
# No hash reads this file, so an entry moves nothing else.
ALIASES = {"build": {}, "tx": {"4ebaa9a16b19": "7c53170704c8"}}   # v2.6.51 atomic writes


def published(kind, h):
    """`h` as published: its alias in ALIASES[kind], else itself."""
    return ALIASES[kind].get(h, h)


_digests = {}


def ast_digest(path):
    """One file's behaviour as a string, free of comments, docstrings, blank
    lines and formatting. Cached on (mtime, size): parsing costs ~25 ms and
    panel 4 asks once per build row, 8 s a request uncached."""
    st = os.stat(path)
    key = (os.path.realpath(path), st.st_mtime_ns, st.st_size)
    if key not in _digests:
        _digests[key] = _ast_digest(path)
    return _digests[key]


def _ast_digest(path):
    with open(path, "rb") as fh:
        src = fh.read()
    tree = _strip_docstrings(ast.parse(src))
    return ast.dump(tree, annotate_fields=True, include_attributes=False)


def files_hash(paths, extra=""):
    """A short digest over several files' behaviour, in the order given.
    `extra` is for a caller that wants to version the scheme itself."""
    h = hashlib.sha256()
    for p in paths:
        h.update(ast_digest(p).encode())
        h.update(b"\0")
    if extra:
        h.update(extra.encode())
    return h.hexdigest()[:12]


def source_digest(obj):
    """One function's or class's behaviour, free of comments and docstrings."""
    tree = _strip_docstrings(ast.parse(textwrap.dedent(inspect.getsource(obj))))
    return ast.dump(tree, annotate_fields=True, include_attributes=False)


def names_hash(namespace, names, extra=""):
    """A digest over the behaviour of the NAMED functions only, so a memo is
    invalidated by the code that actually computes it and not by its
    neighbours. `names` is sorted here, so the declaration order of a
    dependency list cannot move a key."""
    h = hashlib.sha256()
    for n in sorted(names):
        h.update(n.encode())
        h.update(source_digest(namespace[n]).encode())
        h.update(b"\0")
    if extra:
        h.update(extra.encode())
    return h.hexdigest()[:12]


# ------------------------------------------------------------------ closure digest
# What a function does together with every repository function, class and
# module-level constant it can reach. Scope analysis is symtable's; names are
# followed through each function's __globals__ and through attribute access on
# repository modules. The standard library and third-party packages are leaves.
import builtins
import functools
import importlib
import symtable
import sys
import types

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
_SCOPES = {ast.FunctionDef: None, ast.AsyncFunctionDef: None, ast.ClassDef: None,
           ast.Lambda: "lambda", ast.ListComp: "listcomp", ast.SetComp: "setcomp",
           ast.DictComp: "dictcomp", ast.GeneratorExp: "genexpr"}
_DYNAMIC = {"globals", "locals", "vars", "getattr", "eval", "exec", "__import__"}
_files = {}


class ClosureError(LookupError):
    pass


def _in_repo(path):
    if not path or path.startswith("<"):         # <string>, <frozen ...>: no file, not cwd-relative
        return False
    p = os.path.realpath(path)
    return p.startswith(REPO_ROOT + os.sep) and "site-packages" not in p.split(os.sep)


def _rel(path):
    return os.path.relpath(os.path.realpath(path), REPO_ROOT)


class _File:
    """One source file parsed once: docstring-free tree, symtable, scope pairing,
    top-level definitions and module-level bindings."""

    def __init__(self, path):
        with open(path, "rb") as fh:
            src = fh.read().decode()
        self.path, self.rel = path, _rel(path)
        self.tree = _strip_docstrings(ast.parse(src))
        self.table = symtable.symtable(src, path, "exec")
        self.scope = {}
        self._used = set()
        self._pair(self.tree, self.table)
        self.defs, self.lambdas, self.binds = {}, {}, {}
        self._index(self.tree.body)
        self.mentions = {}
        for st in self.tree.body:
            if not isinstance(st, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                for n in {n.id for n in ast.walk(st) if isinstance(n, ast.Name)}:
                    self.mentions[n] = self.mentions.get(n, 0) + 1
        for n in ast.walk(self.tree):
            if isinstance(n, ast.Lambda):
                self.lambdas.setdefault(n.lineno, []).append(n)
        self.dumps = {}

    def _child(self, node, table):
        name = _SCOPES[type(node)] or node.name
        for c in table.get_children():
            if id(c) not in self._used and c.get_name() == name and c.get_lineno() == node.lineno:
                self._used.add(id(c))
                return c
        raise ClosureError(f"{self.rel}:{node.lineno}: no symtable scope for {name}")

    def _pair(self, node, table):
        for n, t in _walk_scopes(node, table, lambda n, t: self._child(n, t)):
            self.scope[id(n)] = t

    def _index(self, body):
        for s in body:
            if isinstance(s, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                self.defs.setdefault(s.name, []).append(s)
            elif isinstance(s, (ast.Assign, ast.AnnAssign, ast.AugAssign)):
                for t in (s.targets if isinstance(s, ast.Assign) else [s.target]):
                    for n in ast.walk(t):
                        if isinstance(n, ast.Name):
                            self.binds.setdefault(n.id, []).append(s)
            elif isinstance(s, (ast.If, ast.Try, ast.With, ast.For, ast.While)):
                for f in ("body", "orelse", "finalbody"):
                    self._index(getattr(s, f, []))
                for h in getattr(s, "handlers", []):
                    self._index(h.body)

    def dump(self, node):
        if id(node) not in self.dumps:
            self.dumps[id(node)] = ast.dump(node, annotate_fields=True, include_attributes=False)
        return self.dumps[id(node)]


def _file(path):
    st = os.stat(path)
    key = (os.path.realpath(path), st.st_mtime_ns, st.st_size)
    if key not in _files:
        _files[key] = _File(path)
    return _files[key]


def _walk_scopes(node, table, child):
    """(scope node, its table) for every scope under `node`, `child(n, table)`
    giving a scope's table. Parts evaluated in the enclosing scope (decorators,
    defaults, bases, a comprehension's first iterable) stay in `table`."""
    out = []

    def visit(n, t):
        if type(n) in _SCOPES:
            outer, inner = _split_scope(n)
            for x in outer:
                visit(x, t)
            c = child(n, t)
            out.append((n, c))
            for x in inner:
                visit(x, c)
            return
        for x in ast.iter_child_nodes(n):
            visit(x, t)
    visit(node, table)
    return out


def _split_scope(n):
    if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
        a = n.args
        outer = list(getattr(n, "decorator_list", [])) + a.defaults + [d for d in a.kw_defaults if d]
        return outer, (n.body if isinstance(n.body, list) else [n.body])
    if isinstance(n, ast.ClassDef):
        return n.decorator_list + n.bases + [k.value for k in n.keywords], n.body
    g = n.generators
    inner = [g[0].target] + g[0].ifs + g[1:]
    inner += [n.key, n.value] if isinstance(n, ast.DictComp) else [n.elt]
    return [g[0].iter], inner


def _refs(f, node):
    """(name, attribute chain, kind) for every global read under `node`, kind
    'global' or 'import' (a module imported inside a function)."""
    out, local_mods = [], {}

    def chain(n):
        attrs = []
        while isinstance(n, ast.Attribute):
            attrs.append(n.attr)
            n = n.value
        return n, attrs[::-1]

    def visit(n, t):
        if type(n) in _SCOPES:
            outer, inner = _split_scope(n)
            for x in outer:
                visit(x, t)
            c = f.scope[id(n)]
            for x in inner:
                visit(x, c)
            return
        if isinstance(n, (ast.Import, ast.ImportFrom)) and t.get_type() != "module":
            for a in n.names:
                if isinstance(n, ast.Import):
                    local_mods[(id(t), a.asname or a.name.split(".")[0])] = a.name if a.asname else a.name.split(".")[0]
                else:
                    out.append((None, [_abs_module(f, n), a.name], "from"))
            return
        if isinstance(n, (ast.Attribute, ast.Name)):
            base, attrs = chain(n)
            if isinstance(base, ast.Name):
                if isinstance(base.ctx, ast.Load) or attrs:
                    s = t.lookup(base.id)
                    if s.is_global():
                        out.append((base.id, attrs, "global"))
                    elif (id(t), base.id) in local_mods:
                        out.append((None, [local_mods[(id(t), base.id)]] + attrs, "module"))
                return
            visit(base, t)
            return
        for x in ast.iter_child_nodes(n):
            visit(x, t)
    visit(node, f.table)
    return out


def _abs_module(f, n):
    if not n.level:
        return n.module
    mod = next((m.__name__ for m in list(sys.modules.values())
                if getattr(m, "__file__", None) and os.path.realpath(m.__file__) == os.path.realpath(f.path)), "")
    pkg = mod.rsplit(".", n.level)[0] if "." in mod else ""
    return ".".join(p for p in (pkg, n.module) if p)


def _empty(stmt):
    """`X = {}`, `[]`, `set()`: a cache filled at run time, keyed by its code."""
    v = stmt.value if isinstance(stmt, ast.Assign) else None
    return (isinstance(v, ast.Dict) and not v.keys or isinstance(v, (ast.List, ast.Set)) and not v.elts
            or isinstance(v, ast.Call) and getattr(v.func, "id", "") in ("dict", "list", "set")
            and not v.args and not v.keywords)


def _module(name):
    if name not in sys.modules:
        importlib.import_module(name)
    return sys.modules[name]


def _top(code):
    return code.co_qualname.split(".")[0]


def _code_key(code):
    """The closure key of the top-level definition `code` belongs to, or None
    outside the repository or for module bodies."""
    if not _in_repo(code.co_filename):
        return None
    top = _top(code)
    if top == "<lambda>":
        f = _file(code.co_filename)
        n = _lambda_node(f, code)
        d = _holding_def(f, n)
        if d:                       # a default or decorator: hashed with its def
            return f"{f.rel}:{d}"
        return f"{f.rel}:<lambda>#{hashlib.sha256(f.dump(n).encode()).hexdigest()[:8]}"
    if top.startswith("<"):
        return None
    return f"{_rel(code.co_filename)}:{top}"


def _holding_def(f, lam):
    """The top-level def or class whose decorators, defaults or bases hold the
    module-scope lambda `lam`, or None."""
    for name, ns in f.defs.items():
        for d in ns:
            if any(x is lam for o in _split_scope(d)[0] for x in ast.walk(o)):
                return name
    return None


def _lambda_node(f, code):
    ns = f.lambdas.get(code.co_firstlineno, [])
    if not ns:
        raise ClosureError(f"{f.rel}:{code.co_firstlineno}: lambda not found")
    return ns[0]


def _def_node(f, name, firstlineno=None):
    ns = f.defs.get(name, [])
    if firstlineno is not None:
        hit = [n for n in ns if (n.decorator_list[0].lineno if n.decorator_list else n.lineno) == firstlineno]
        ns = hit or ns
    if not ns:
        raise ClosureError(f"{f.rel}: no top-level definition {name}")
    return ns[-1]


def _class_home(cls):
    """(file, module namespace) of a class: read off its own methods, which name
    the file they were compiled from; the module registry only as a fallback."""
    for a in vars(cls).values():
        a = getattr(a, "__func__", getattr(a, "fget", a))
        if isinstance(a, types.FunctionType) and a.__qualname__.startswith(cls.__qualname__ + "."):
            return a.__code__.co_filename, a.__globals__
    m = sys.modules.get(cls.__module__)
    return getattr(m, "__file__", None), getattr(m, "__dict__", {})


def _unwrap(v):
    while not isinstance(v, type) and hasattr(v, "__wrapped__"):
        v = v.__wrapped__
    return v


def _value(v, follow, depth=0):
    """A constant as a deterministic string; repository functions and classes
    inside a container are handed to `follow` and written as their key."""
    if depth > 20:
        raise ClosureError("constant nested too deep")
    v = _unwrap(v)
    if isinstance(v, (types.FunctionType, type, types.ModuleType)):
        k = follow(v)
        return k if k else f"<{getattr(v, '__module__', '')}.{getattr(v, '__qualname__', getattr(v, '__name__', ''))}>"
    if isinstance(v, dict):
        return "{" + ", ".join(f"{_value(a, follow, depth + 1)}: {_value(b, follow, depth + 1)}" for a, b in v.items()) + "}"
    if isinstance(v, (list, tuple)):
        return type(v).__name__ + "[" + ", ".join(_value(x, follow, depth + 1) for x in v) + "]"
    if isinstance(v, (set, frozenset)):
        return type(v).__name__ + "{" + ", ".join(sorted(_value(x, follow, depth + 1) for x in v)) + "}"
    if type(v).__module__ == "numpy" and hasattr(v, "tobytes"):
        return f"ndarray({v.dtype},{v.shape},{hashlib.sha256(v.tobytes()).hexdigest()})"
    r = repr(v).replace(REPO_ROOT, "<repo>")
    if " at 0x" in r:
        raise ClosureError(f"no deterministic value: {r[:80]}")
    return r


def _closure(entry, outside=()):
    """{key: behaviour string} over everything `entry` reaches, and the dynamic
    uses (globals(), getattr, a bare repository module) the static walk cannot see."""
    outside = set(outside)
    out, dynamic, todo = {}, set(), []

    def follow(v):
        v = _unwrap(v)
        if isinstance(v, types.FunctionType):
            code = v.__code__
            if not _in_repo(code.co_filename):
                return None
            key = _code_key(code)
            if key is None:
                raise ClosureError(f"{code.co_filename}: {code.co_qualname} is not reachable as a definition")
            if key not in out:
                f = _file(code.co_filename)
                name = key.split(":", 1)[1]
                node = (_lambda_node(f, code) if name.startswith("<lambda>") else
                        _def_node(f, name, code.co_firstlineno if name == code.co_qualname else None))
                out[key] = f.dump(node)
                todo.append((f, node, v.__globals__, key))
            return key
        if isinstance(v, type):
            path, g = _class_home(v)
            if not _in_repo(path):
                return None
            key = f"{_rel(path)}:{v.__qualname__.split('.')[0]}"
            if key not in out:
                f = _file(path)
                node = _def_node(f, v.__qualname__.split(".")[0])
                out[key] = f.dump(node)
                todo.append((f, node, g, key))
            return key
        if isinstance(v, types.ModuleType):
            return None
        return None

    def constant(f, name, v):
        key = f"{f.rel}:{name}"
        if key not in out:
            b = f.binds.get(name, [])
            out[key] = ("state " + f.dump(b[0]) if len(b) == 1 and _empty(b[0])
                        and f.mentions.get(name) == 1 else
                        "= " + _value(v, follow))

    def resolve(f, g, who, name, attrs, kind):
        if kind == "global":
            if name in outside:
                return
            if name in g:
                v = g[name]
            elif hasattr(builtins, name):
                if name in _DYNAMIC:
                    dynamic.add(f"{who}: {name}()")
                return
            else:
                raise ClosureError(f"{who}: name {name!r} is neither defined nor a builtin "
                                   f"(add it to `outside` if deliberate)")
        else:
            try:
                v = _module(attrs[0])
            except ImportError:
                raise ClosureError(f"{who}: cannot import {attrs[0]!r}") from None
            name, attrs = attrs[0], attrs[1:]
        holder, hname = f, name
        for a in attrs:
            if not (isinstance(v, types.ModuleType) and _in_repo(getattr(v, "__file__", None))):
                break
            if f"{_rel(v.__file__)}:{a}" in outside or f"{v.__name__}.{a}" in outside:
                return
            if not hasattr(v, a):
                try:
                    _module(f"{v.__name__}.{a}")
                except ImportError:
                    raise ClosureError(f"{who}: {v.__name__}.{a} does not exist") from None
            holder, hname, v = _file(v.__file__), a, getattr(v, a)
        if isinstance(v, types.ModuleType):
            if _in_repo(getattr(v, "__file__", None)):
                dynamic.add(f"{who}: module {v.__name__} used bare")
            return
        u = _unwrap(v)
        if isinstance(u, functools.partial):
            follow(u.func)
            constant(holder, hname, (u.args, u.keywords))
        elif isinstance(u, (types.FunctionType, type)):
            follow(u)
        elif not (callable(v) and not _in_repo(getattr(sys.modules.get(type(v).__module__), "__file__", None))):
            constant(holder, hname, v)

    if isinstance(entry, types.FunctionType) and not _in_repo(entry.__code__.co_filename):
        raise ClosureError(f"{entry!r} is not in the repository")
    if follow(entry) is None:
        raise ClosureError(f"{entry!r} is not a repository function or class")
    while todo:
        f, node, g, key = todo.pop()
        for name, attrs, kind in _refs(f, node):
            resolve(f, g, key, name, attrs, "module" if kind == "from" else kind)
    return out, sorted(dynamic)


def closure_digest(entry, outside=()):
    """A short digest over what `entry` does and everything in this repository it
    reaches: functions, classes and the values of module-level constants they read."""
    h = hashlib.sha256()
    for k, s in sorted(_closure(entry, outside)[0].items()):
        h.update(k.encode())
        h.update(b"\0")
        h.update(s.encode())
        h.update(b"\0")
    return h.hexdigest()[:12]


def closure_names(entry, outside=()):
    """The keys in `entry`'s closure, sorted: `<path from repo root>:<name>`."""
    return sorted(_closure(entry, outside)[0])


def called_functions(fn, *args, **kw):
    """The closure keys of the repository functions actually called by
    fn(*args, **kw): a tripwire that must stay inside the static closure."""
    seen = set()

    def prof(frame, event, arg):
        if event == "call":
            seen.add(frame.f_code)
    old = sys.getprofile()
    sys.setprofile(prof)
    try:
        fn(*args, **kw)
    finally:
        sys.setprofile(old)
    return {k for k in map(_code_key, seen) if k}
