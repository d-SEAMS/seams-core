# Copyright (c) d-SEAMS developers
"""Parsers for the language bindings and the seams command.

The clones live under docs/.cache/bindings and are refreshed from
github.com/d-SEAMS when this module loads a language.
"""

import ast
import ctypes
import errno
import os
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "docs" / ".cache" / "bindings"

REPOS = {
    "PydSEAMSlib": "https://github.com/d-SEAMS/PydSEAMSlib.git",
    "Dseams.jl": "https://github.com/d-SEAMS/Dseams.jl.git",
    "dseams-r": "https://github.com/d-SEAMS/dseams-r.git",
    "dseams-rs": "https://github.com/d-SEAMS/dseams-rs.git",
    "dseams-fortran": "https://github.com/d-SEAMS/dseams-fortran.git",
    "yodaStruct": "https://github.com/d-SEAMS/yodaStruct.git",
}
# Source revisions used by the reference and vendored in the source archive.
PINS = {
    "PydSEAMSlib": "8a9237e90eaae38dccc4319c389fb8804934cbff",
    "Dseams.jl": "29f168ad664096bb78eb12d014f16525e7a78985",
    "dseams-r": "51ee95363be438c8fd2eaf879919492b1c187ee8",
    "dseams-rs": "57a7e1eced64501b29495047c2176cd2d08d992c",
    "dseams-fortran": "d52874be2147bbfd7956123dc4b2bf7f2833d918",
    "yodaStruct": "322ab91135e76af2817acbcd0e7f40a709c92f88",
}
VENDORED_REV = ".seams-vendored-rev"


def _fetch_pin(repo, name):
    """Check out ``PINS[name]``.

    ``origin HEAD`` follows the default branch, which is a wider tree than
    the pin once that branch moves. The fetch is the same one ``meson dist``
    uses in ``scripts/dist_vendor.py``.
    """
    pin = PINS[name]
    subprocess.check_call(
        ["git", "-C", str(repo), "fetch", "--quiet", "--depth", "1", "origin", pin]
    )
    subprocess.check_call(
        ["git", "-C", str(repo), "checkout", "--quiet", "--force", "--detach", "FETCH_HEAD"]
    )
    got = subprocess.check_output(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        text=True,
    ).strip()
    if got != pin:
        raise RuntimeError("{} checked out {} but the pin is {}".format(name, got, pin))


def checkout(name):
    dest = CACHE / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    # The offline tarball has no network. meson dist vendors these clones
    # into docs/.cache/bindings and strips .git, so a fetch cannot refresh them.
    if os.environ.get("SEAMS_NO_NETWORK") == "1":
        if dest.is_dir() and any(dest.iterdir()):
            return dest
        raise RuntimeError(
            "{} is not in docs/.cache/bindings and SEAMS_NO_NETWORK=1 forbids cloning".format(name)
        )
    if not (dest / ".git").is_dir():
        # A dist tree keeps the sources and drops .git. Fetch the pin beside
        # it and swap only after that fetch succeeds, so a network failure
        # leaves the snapshot in place for a later offline run.
        staging = dest.with_name(".{}.partial".format(dest.name))
        if staging.exists():
            shutil.rmtree(staging)
        try:
            staging.mkdir(parents=True)
            subprocess.check_call(["git", "init", "--quiet", str(staging)])
            subprocess.check_call(
                ["git", "-C", str(staging), "remote", "add", "origin", REPOS[name]]
            )
            _fetch_pin(staging, name)
        except BaseException:
            shutil.rmtree(staging, ignore_errors=True)
            raise
        # A crash between two renames used to leave dest missing. The
        # install puts the new tree in place without that window, and the
        # next call restores .previous if a fallback swap was killed.
        install_snapshot(dest, staging)
    else:
        _fetch_pin(dest, name)
    return dest


def _exchange_dirs(left, right):
    """Atomically swap two directories with renameat2(RENAME_EXCHANGE).

    Returns False when this kernel has no such call. Any other error is raised.
    """
    try:
        libc = ctypes.CDLL(None, use_errno=True)
    except OSError:
        return False
    if not hasattr(libc, "renameat2"):
        return False
    call = libc.renameat2
    call.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint]
    call.restype = ctypes.c_int
    # linux/fs.h: RENAME_EXCHANGE. AT_FDCWD is -100.
    rc = call(-100, os.fsencode(left), -100, os.fsencode(right), 2)
    if rc == 0:
        return True
    err = ctypes.get_errno()
    if err in (errno.ENOSYS, errno.EINVAL, errno.ENOTSUP, errno.EOPNOTSUPP, errno.EPERM):
        return False
    raise OSError(err, os.strerror(err), str(left), None, str(right))


def install_snapshot(dest, staging, rename=None):
    """Replace ``dest`` with ``staging``.

    ``renameat2(RENAME_EXCHANGE)`` swaps the two names in one syscall, so
    ``dest`` is never absent. Without that call, a crash between the two
    renames leaves the old tree at ``.name.previous``. The next call moves
    it back before installing anything else. ``rename`` replaces both steps
    of that fallback; the recovery move stays ``os.rename``.
    """
    rename = os.rename if rename is None else rename
    dest = Path(dest)
    staging = Path(staging)
    previous = dest.with_name(".{}.previous".format(dest.name))
    if not dest.exists() and previous.is_dir():
        os.rename(previous, dest)
    if not dest.exists():
        rename(staging, dest)
        return
    if previous.exists():
        shutil.rmtree(previous)
    if rename is os.rename and _exchange_dirs(dest, staging):
        if staging.exists():
            shutil.rmtree(staging)
        return
    rename(dest, previous)
    try:
        rename(staging, dest)
    except Exception:
        if not dest.exists() and previous.is_dir():
            os.rename(previous, dest)
        raise
    if previous.exists():
        shutil.rmtree(previous)


def vendored_rev_errors(root=None, pins=None):
    """A dist tree records the pinned commit of every binding.

    Online checkouts have no vendored-rev file. The offline tarball does,
    and ``SEAMS_NO_NETWORK=1`` requires each file to match ``PINS``.

    >>> import tempfile
    >>> from pathlib import Path
    >>> root = Path(tempfile.mkdtemp())
    >>> pin = "a" * 40
    >>> (root / "demo").mkdir()
    >>> vendored_rev_errors(root, {"demo": pin})
    ['demo is missing .seams-vendored-rev']
    >>> _ = (root / "demo" / ".seams-vendored-rev").write_text(pin + "\\n", encoding="utf-8")
    >>> vendored_rev_errors(root, {"demo": pin})
    []
    >>> _ = (root / "demo" / ".seams-vendored-rev").write_text("b" * 40, encoding="utf-8")
    >>> vendored_rev_errors(root, {"demo": pin})[0]
    'demo vendored bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb but the pin is aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa'
    """
    if root is None and pins is None and os.environ.get("SEAMS_NO_NETWORK") != "1":
        return []
    root = CACHE if root is None else Path(root)
    pins = PINS if pins is None else pins
    errors = []
    for name in sorted(pins):
        rev = root / name / VENDORED_REV
        if not rev.is_file():
            errors.append("{} is missing {}".format(name, VENDORED_REV))
            continue
        got = rev.read_text(encoding="utf-8").strip()
        if got != pins[name]:
            errors.append("{} vendored {} but the pin is {}".format(name, got, pins[name]))
    return errors


def _calls(text):
    """``seams_*`` calls. A type in ``seams_status (*fn)`` is not a call."""
    return sorted(set(re.findall(r"\b(seams_[A-Za-z0-9_]+)\s*\((?!\s*\*)", text)))


def _brace_end(text, start):
    depth = 0
    for index in range(start, len(text)):
        char = text[index]
        if char == "{":
            depth += 1
        elif char == "}":
            depth -= 1
            if depth == 0:
                return index
    return None


def _local_function_bodies(root):
    """Bodies of functions the binding itself defines.

    A ``seams_*`` name in one of those bodies is not a ``seams.h`` symbol.
    The C column follows the body to the stable call instead.
    """
    bodies = {}
    src = root / "src"
    if not src.is_dir():
        return bodies
    pattern = re.compile(r"(?m)^[A-Za-z_][\w\s\*\(\),]*?\b(\w+)\s*\([^;{}]*\)\s*\{")
    for path in sorted(src.iterdir()):
        if path.suffix not in {".c", ".cpp"}:
            continue
        text = path.read_text(encoding="utf-8")
        for match in pattern.finditer(text):
            name = match.group(1)
            if name in {"if", "for", "while", "switch"}:
                continue
            end = _brace_end(text, match.end() - 1)
            if end is None:
                continue
            bodies.setdefault(name, text[match.end() - 1 : end + 1])
    return bodies


def _local_callees(text, names):
    """Names in ``names`` that ``text`` calls."""
    found = set()
    for name in names:
        if re.search(r"\b" + re.escape(name) + r"\s*\(", text):
            found.add(name)
    return found


def _resolved_c_calls(calls, bodies):
    """Drop binding-local helpers and keep the ``seams.h`` calls they reach.

    A helper may call another function the package defines. ``nframes``
    resolves to ``seams_last_error`` and ``seams_path_nframes``. Follow that
    call too, and keep the ``seams.h`` call at the end of the chain.
    """
    resolved = set()
    pending = set(calls)
    seen = set()
    while pending:
        name = pending.pop()
        if name in seen:
            continue
        seen.add(name)
        if name in bodies:
            body = bodies[name]
            pending.update(_calls(body))
            pending.update(_local_callees(body, bodies))
            continue
        resolved.add(name)
    return resolved


def _numpy_doc(doc):
    if not doc:
        return "", [], "", ""
    lines = doc.strip().splitlines()
    summary = []
    params = []
    returns = []
    example = []
    section = "summary"
    current = None
    for line in lines:
        stripped = line.strip()
        if stripped in {"Parameters", "Returns", "Examples", "Example"} and set(line[len(line) - len(stripped) - 1 :].strip()) <= set("-"):
            section = stripped.lower()
            current = None
            continue
        if section == "summary" and stripped and not stripped.startswith("---"):
            summary.append(stripped)
        elif section == "parameters":
            if stripped and not line.startswith(" ") and ":" in stripped and not stripped.startswith("---"):
                name, _, detail = stripped.partition(":")
                current = [name.strip(), detail.strip()]
                params.append(current)
            elif current is not None and stripped:
                current[1] = (current[1] + " " + stripped).strip()
        elif section.startswith("return"):
            if stripped and not stripped.startswith("---"):
                returns.append(stripped)
        elif section.startswith("example"):
            example.append(line[4:] if line.startswith("    ") else line)
    return " ".join(summary), params, " ".join(returns), "\n".join(example).strip()


def _signature(node):
    args = []
    positional = node.args.args
    defaults = [None] * (len(positional) - len(node.args.defaults)) + list(node.args.defaults)
    for arg, default in zip(positional, defaults):
        if arg.arg in {"self", "cls"}:
            continue
        if default is None:
            args.append(arg.arg)
        else:
            try:
                rendered = ast.unparse(default)
            except Exception:
                rendered = "..."
            args.append("{}={}".format(arg.arg, rendered))
    if node.args.vararg:
        args.append("*" + node.args.vararg.arg)
    elif node.args.kwonlyargs:
        args.append("*")
    for arg, default in zip(node.args.kwonlyargs, node.args.kw_defaults):
        args.append(arg.arg if default is None else f"{arg.arg}={ast.unparse(default)}")
    if node.args.kwarg:
        args.append("**" + node.args.kwarg.arg)
    return args


def _py_item(qual, node, source, core):
    doc = ast.get_docstring(node) or ""
    summary, params, returns, example = _numpy_doc(doc)
    calls = set(core.get(node.name, ()))
    segment = ast.get_source_segment(source, node) or ""
    calls.update(_calls(segment))
    for callee in re.findall(r"\.(\w+)\s*\(", segment):
        calls.update(core.get(callee, ()))
    is_callable = isinstance(node, ast.FunctionDef) and not any(
        isinstance(decorator, ast.Name) and decorator.id == "property"
        for decorator in node.decorator_list
    )
    signature = "{}({})".format(qual, ", ".join(_signature(node))) if is_callable else qual
    return {
        "name": qual,
        "signature": signature,
        "summary": summary,
        "params": params,
        "returns": returns,
        "example": example,
        "c_api": sorted(calls),
    }


def _core_map(text):
    parts = re.split(r'\.def\(\s*"(\w+)"', text)
    found = {}
    for index in range(1, len(parts), 2):
        found.setdefault(parts[index], set()).update(_calls(parts[index + 1][:2000]))
    for match in re.finditer(r'm\.def\(\s*"(\w+)"\s*,', text):
        found.setdefault(match.group(1), set()).update(_calls(text[match.end() : match.end() + 500]))
    for match in re.finditer(r'nb::class_<([A-Za-z_]\w*)>\(m,\s*"([A-Za-z_]\w*)"', text):
        native_name, python_name = match.groups()
        declaration = re.search(r"(?m)^struct " + re.escape(native_name) + r"\s*\{", text)
        if declaration:
            end = _brace_end(text, declaration.end() - 1)
            if end is not None:
                found.setdefault(python_name, set()).update(_calls(text[declaration.end():end]))
    return found


def python_symbols():
    root = checkout("PydSEAMSlib")
    package = root / "src" / "pydseams"
    core = _core_map((package / "_native" / "_core.cpp").read_text(encoding="utf-8"))
    public_init = ast.parse((package / "__init__.py").read_text(encoding="utf-8"))
    native_exports = {
        alias.name: alias.asname or alias.name
        for node in public_init.body
        if isinstance(node, ast.ImportFrom) and node.module == "_native"
        for alias in node.names
    }
    native_path = package / "_native" / "__init__.py"
    symbols = []
    seen = set()
    for path in sorted(package.rglob("*.py")):
        if path not in {package / "__init__.py", native_path} and any(
            part.startswith("_") for part in path.relative_to(package).parts
        ):
            continue
        rel = path.relative_to(root / "src")
        module = ".".join(rel.with_suffix("").parts)
        if module in {"pydseams.__init__", "pydseams.frame"}:
            module = "pydseams"
        source = path.read_text(encoding="utf-8")
        tree = ast.parse(source)
        for node in tree.body:
            if path == native_path:
                if getattr(node, "name", None) not in native_exports:
                    continue
                module = "pydseams"
            if isinstance(node, ast.FunctionDef) and not node.name.startswith("_"):
                qual = module + "." + node.name
                if qual in seen:
                    continue
                seen.add(qual)
                symbols.append(_py_item(qual, node, source, core))
            elif isinstance(node, ast.ClassDef) and not node.name.startswith("_"):
                qual = module + "." + node.name
                if qual not in seen:
                    seen.add(qual)
                    symbols.append(_py_item(qual, node, source, core))
                for child in node.body:
                    if isinstance(child, ast.FunctionDef) and not child.name.startswith("_"):
                        method = qual + "." + child.name
                        if method in seen:
                            continue
                        seen.add(method)
                        symbols.append(_py_item(method, child, source, core))
    symbols.sort(key=lambda item: item["name"])
    return symbols


def _julia_items(text, prefix):
    symbols = []
    pattern = re.compile(r'"""(.*?)"""\s*(?:(?:function|(?:mutable\s+)?struct)\s+)?([A-Za-z][\w!]*)', re.S)
    for match in pattern.finditer(text):
        name = match.group(2)
        if name.startswith("_") or name in {"module", "const", "Base"}:
            continue
        doc = " ".join(match.group(1).split())
        start = match.end()
        stop = text.find("\nend", start)
        body = text[start : stop if stop > 0 else start + 800]
        signature = doc.split(". ", 1)[0]
        if not signature.startswith(name) and "(" not in signature:
            signature = name
        symbols.append(
            {
                "name": prefix + name,
                "signature": signature[:240],
                "summary": doc[:500],
                "params": [],
                "returns": "",
                "example": "",
                "c_api": _calls(body) + sorted(set(re.findall(r":(seams_[A-Za-z0-9_]+)", body))),
            }
        )
    # unique, keep first
    found = {}
    for item in symbols:
        item["c_api"] = sorted(set(item["c_api"]))
        found.setdefault(item["name"], item)
    return sorted(found.values(), key=lambda item: item["name"])


def julia_symbols():
    root = checkout("Dseams.jl")
    items = []
    for folder, module in ((root / "src", "Dseams"), (root / "lib" / "Seams" / "src", "Seams")):
        entry = folder / (module + ".jl")
        if not entry.is_file():
            continue
        text = entry.read_text(encoding="utf-8")
        sources = [text]
        for name in re.findall(r'include\("([^"]+)"\)', text):
            sources.append((folder / name).read_text(encoding="utf-8"))
        found = {}
        for source in sources:
            for item in _julia_items(source, module + "."):
                found.setdefault(item["name"], item)
        items.extend(found.values())
    items.sort(key=lambda item: item["name"])
    return items


def _r_cpp_map(root):
    text = (root / "src" / "dseams.cpp").read_text(encoding="utf-8")
    found = {}
    for match in re.finditer(
        r"\[\[cpp11::register\]\]\s*[\w:<>,\s\*&]+\s+(\w+)\s*\((.*?)\)\s*\{",
        text,
        re.S,
    ):
        name = match.group(1)
        start = match.end() - 1
        depth = 0
        end = start
        for index in range(start, len(text)):
            if text[index] == "{":
                depth += 1
            elif text[index] == "}":
                depth -= 1
                if depth == 0:
                    end = index
                    break
        found[name] = _calls(text[start : end + 1])
    return found


def r_symbols():
    root = checkout("dseams-r")
    cpp_map = _r_cpp_map(root)
    local_bodies = _local_function_bodies(root)
    symbols = []
    seen = set()
    for path in sorted((root / "R").glob("*.R")):
        text = path.read_text(encoding="utf-8")
        found = re.findall(
            r"((?:#'[^\n]*\n)+)([A-Za-z.][\w.]*)\s*<-\s*function\s*\(([^)]*)\)(.*?)(?=\n#'|\n[A-Za-z.][\w.]*\s*<-|\Z)",
            text,
            re.S,
        )
        for doc, name, args, body in found:
            if "@export" not in doc or name in seen:
                continue
            seen.add(name)
            title = ""
            params = []
            returns = ""
            example = []
            section = ""
            for line in doc.splitlines():
                if line.startswith("#'"):
                    prose = line[2:].strip()
                    if prose.startswith("@param"):
                        rest = prose[len("@param") :].strip()
                        pname, _, detail = rest.partition(" ")
                        params.append((pname, detail))
                    elif prose.startswith("@return"):
                        returns = prose[len("@return") :].strip()
                    elif prose.startswith("@examples"):
                        section = "ex"
                    elif prose.startswith("@"):
                        section = ""
                    elif section == "ex":
                        example.append(prose)
                    elif not title and prose:
                        title = prose
            calls = set(_calls(body))
            for callee in re.findall(r"\b([A-Za-z][\w]*?)_\s*\(", body):
                calls.update(cpp_map.get(callee + "_", ()))
                calls.update(cpp_map.get(callee, ()))
            calls = _resolved_c_calls(calls, local_bodies)
            symbols.append(
                {
                    "name": name,
                    "signature": "{}({})".format(name, " ".join(args.split())),
                    "summary": title,
                    "params": params,
                    "returns": returns,
                    "example": "\n".join(example).strip(),
                    "c_api": sorted(calls),
                }
            )
    symbols.sort(key=lambda item: item["name"])
    return symbols


def rust_symbols():
    root = checkout("dseams-rs")
    text = (root / "dseams" / "src" / "lib.rs").read_text(encoding="utf-8")
    symbols = []
    seen = set()
    declarations = [(match, "")
                    for match in re.finditer(r"(?m)^((?:///.*\n)*)pub (struct|enum|fn) (\w+)", text)]
    for impl in re.finditer(r"(?m)^impl(?:<[^>]+>)?\s+(\w+)(?:<[^>]+>)?\s*\{", text):
        end = _brace_end(text, impl.end() - 1)
        if end is None:
            continue
        pattern = re.compile(r"(?m)^((?:    ///.*\n)*)    pub (fn) (\w+)")
        declarations.extend((match, impl.group(1) + "::")
                            for match in pattern.finditer(text, impl.end(), end))
    for match, prefix in declarations:
        name = prefix + match.group(3)
        if name.startswith("_") or name in seen:
            continue
        seen.add(name)
        docs = " ".join(line.strip()[3:].strip() for line in match.group(1).splitlines() if line.strip().startswith("///"))
        kind = match.group(2)
        if kind == "fn":
            end = text.find("{", match.end())
            signature = "pub fn " + match.group(3) + " " + " ".join(text[match.end() : end].split())
            body_end = end
            depth = 0
            for index in range(end, len(text)):
                if text[index] == "{":
                    depth += 1
                elif text[index] == "}":
                    depth -= 1
                    if depth == 0:
                        body_end = index
                        break
            body = text[end : body_end + 1]
        else:
            signature = "pub {} {}".format(kind, name)
            body = text[match.end() : match.end() + 400]
        calls = sorted(set(re.findall(r"\b((?:ffi|seams_sys)::[A-Za-z0-9_]+|seams_[A-Za-z0-9_]+)\b", body)))
        calls = [name for name in calls if name.startswith("seams_") or name.startswith("ffi::seams") or "seams_" in name]
        plain = []
        for call in calls:
            token = call.split("::")[-1]
            if token.startswith("seams_") or token.startswith("SEAMS_"):
                plain.append(token)
        symbols.append(
            {
                "name": "seams::" + name,
                "signature": signature[:300],
                "summary": docs[:500],
                "params": [],
                "returns": "",
                "example": "",
                "c_api": sorted(set(plain)),
            }
        )
    symbols.sort(key=lambda item: item["name"])
    return symbols


def fortran_symbols():
    root = checkout("dseams-fortran")
    text = (root / "src" / "seams.f90").read_text(encoding="utf-8")
    methods = (root / "src" / "seams_methods.f90").read_text(encoding="utf-8")
    c_text = (root / "src" / "seams_c.f90").read_text(encoding="utf-8")
    bound = set(re.findall(r'bind\(\s*C\s*,\s*name\s*=\s*"([^"]+)"\s*\)', c_text))
    symbols = []
    seen = set()
    for match in re.finditer(r"(?m)^[ \t]*((?:!>[^\n]*\n)+)[ \t]*(?:type,\s*public\s*::\s*(\w+)|(\w+)\s*\()", text):
        docs = " ".join(
            re.sub(r"^\s*!>?\s?", "", line).strip() for line in match.group(1).splitlines()
        )
        name = match.group(2) or match.group(3)
        if not name or name in seen or name in {"if", "do"}:
            continue
        seen.add(name)
        calls = [token for token in bound if token.endswith(name) or name in token]
        if not calls:
            start = match.end()
            calls = _calls(text[start : start + 500])
        symbols.append(
            {
                "name": "seams::" + name,
                "signature": name,
                "summary": docs[:400],
                "params": [],
                "returns": "",
                "example": "",
                "c_api": sorted(set(calls)),
            }
        )
    for match in re.finditer(r"(?m)^[ \t]*procedure,\s*public\s*::\s*(\w+)\s*=>\s*(\w+)", text):
        public, impl = match.group(1), match.group(2)
        qual = "seams::" + public
        if qual in seen:
            continue
        seen.add(qual)
        impl_at = methods.find("module procedure " + impl)
        if impl_at < 0:
            impl_at = methods.find("function " + impl)
        if impl_at < 0:
            impl_at = methods.find("subroutine " + impl)
        chunk = ""
        if impl_at >= 0:
            stop = methods.find("\n  end procedure", impl_at)
            if stop < 0:
                stop = methods.find("\n  end function", impl_at)
            if stop < 0:
                stop = methods.find("\n  end subroutine", impl_at)
            chunk = methods[impl_at : stop if stop > 0 else impl_at + 800]
        calls = set(_calls(chunk))
        for callee in re.findall(r"\bcall\s+(\w+)", chunk):
            at = methods.find("subroutine " + callee)
            if at >= 0:
                stop = methods.find("\n  end subroutine", at)
                calls.update(_calls(methods[at : stop if stop > 0 else at + 800]))
        symbols.append(
            {
                "name": qual,
                "signature": public + " => " + impl,
                "summary": "",
                "params": [],
                "returns": "",
                "example": "",
                "c_api": sorted(calls),
            }
        )
    symbols.sort(key=lambda item: item["name"])
    return symbols


def lua_symbols():
    root = checkout("yodaStruct")
    text = (root / "src" / "lua_api.cpp").read_text(encoding="utf-8")
    header = (root / "src" / "include" / "internal" / "lua_api.hpp").read_text(encoding="utf-8")
    symbols = []
    seen = set()
    for match in re.finditer(r'set_function\(\s*"([^"]+)"', text):
        name = match.group(1)
        if name in seen:
            continue
        seen.add(name)
        window = text[max(0, match.start() - 200) : match.end() + 400]
        calls = _calls(window)
        target = re.search(r'set_function\(\s*"[^"]+"\s*,\s*([A-Za-z0-9_:]+)', match.group(0) + text[match.end() : match.end() + 80])
        if target:
            fn = target.group(1).split("::")[-1]
            at = text.find(fn + "(")
            if at >= 0:
                calls = sorted(set(calls) | set(_calls(text[at : at + 900])))
        brief = ""
        comment = re.search(r"/\*\*(.*?)\*/\s*$", header[max(0, header.find(name) - 400) : header.find(name) + 1], re.S)
        if comment:
            brief = " ".join(re.sub(r"^\s*\*\s?", "", comment.group(1), flags=re.M).split())
        symbols.append(
            {
                "name": "dseams." + name,
                "signature": name,
                "summary": brief[:400],
                "params": [],
                "returns": "",
                "example": "",
                "c_api": calls,
            }
        )
    symbols.sort(key=lambda item: item["name"])
    return symbols


def cli_symbols():
    text = (ROOT / "src" / "seams_cli.cpp").read_text(encoding="utf-8")
    symbols = []
    seen = set()
    for match in re.finditer(r'Option\("(-{1,2}[\w-]+)"', text):
        flag = match.group(1)
        if flag in seen:
            continue
        seen.add(flag)
        help_match = re.search(r'\.help\("([^"]*)"', text[match.end() : match.end() + 400])
        symbols.append(
            {
                "name": "seams " + flag,
                "signature": flag,
                "summary": help_match.group(1) if help_match else "",
                "params": [],
                "returns": "",
                "example": "",
                "c_api": [],
            }
        )
    commands = sorted(set(re.findall(r'cmd == "([a-z0-9][a-z0-9_+-]*)"', text)))
    for command in commands:
        if command in seen:
            continue
        seen.add(command)
        parts = []
        for block in re.finditer(r'cmd == "' + re.escape(command) + r'"', text):
            parts.append(text[block.start() : block.start() + 700])
        symbols.append(
            {
                "name": "seams " + command,
                "signature": "seams " + command + " FILE",
                "summary": "Subcommand {}.".format(command),
                "params": [],
                "returns": "",
                "example": "",
                "c_api": _calls("\n".join(parts)),
            }
        )
    symbols.sort(key=lambda item: item["name"])
    return symbols


def languages():
    return {
        "python-api": {
            "title": "Python",
            "intro": (
                "Install ``pydseamslib`` and import ``pydseams``. "
                "Signatures, parameters, returns, and examples are read from the "
                "docstrings in `d-SEAMS/PydSEAMSlib <https://github.com/d-SEAMS/PydSEAMSlib>`_. "
                "The C column is taken from the native bindings "
                "and from ``seams_*`` calls in the function."
            ),
            "lang": "python",
            "load": python_symbols,
        },
        "julia-api": {
            "title": "Julia",
            "intro": (
                "Documenter-style docstrings from `Dseams.jl <https://github.com/d-SEAMS/Dseams.jl>`_ "
                "and the ``Seams`` package in that repository. "
                "``Dseams`` is the language front. ``Seams`` calls ``libseams`` with ``ccall``."
            ),
            "lang": "julia",
            "load": julia_symbols,
        },
        "r-api": {
            "title": "R",
            "intro": (
                "Rd-style entries for the exported functions in "
                "`dseams-r <https://github.com/d-SEAMS/dseams-r>`_. "
                "The title, ``@param``, ``@return``, and ``@examples`` lines are the "
                "roxygen block above each function. "
                "The C column is the ``seams.h`` call. A helper defined in the "
                "package is followed to that call. ``nframes`` lists "
                "``seams_last_error`` and ``seams_path_nframes``."
            ),
            "lang": "r",
            "load": r_symbols,
        },
        "rust-api": {
            "title": "Rust",
            "intro": (
                "Item docs from the ``dseams`` crate, taken from "
                "`dseams/src/lib.rs <https://rust.dseams.info/api/src/seams/lib.rs.html>`_. "
                "``dseams`` is the safe API. ``dseams-sys`` is the raw FFI, re-exported as ``seams::ffi``."
            ),
            "lang": "rust",
            "load": rust_symbols,
        },
        "fortran-api": {
            "title": "Fortran",
            "intro": (
                "FORD-style comments (``!>``) and the public type-bound procedures in "
                "`dseams-fortran <https://github.com/d-SEAMS/dseams-fortran>`_. "
                "``seams_c`` is the ``bind(C)`` layer. ``seams`` is the module a program uses."
            ),
            "lang": "fortran",
            "load": fortran_symbols,
        },
        "lua-api": {
            "title": "Lua",
            "intro": (
                "Names registered on ``require(\"dseams\")`` in "
                "`yodaStruct <https://github.com/d-SEAMS/yodaStruct>`_. "
                "Each entry is a ``set_function`` name. The C column lists ``seams_*`` "
                "calls in that function when the binding reaches ``seams.h`` directly."
            ),
            "lang": "lua",
            "load": lua_symbols,
        },
        "cli-api": {
            "title": "Command line",
            "intro": (
                "Every ``seams`` subcommand and flag declared in ``src/seams_cli.cpp``. "
                ":doc:`/reference/cli` describes the text each subcommand prints. "
                "The C column lists ``seams_*`` calls in the branch that handles that subcommand."
            ),
            "lang": "bash",
            "load": cli_symbols,
        },
    }
