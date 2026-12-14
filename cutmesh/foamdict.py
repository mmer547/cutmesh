"""Read OpenFOAM dictionaries (v2.3.0): system/snappyHexMeshDict, system/blockMeshDict and
the like, for cutmesh convert and the snappyHexMesh mode.

    d = read("system/snappyHexMeshDict")
    d["castellatedMeshControls"]["maxGlobalCells"]       # 2000000
    d.lookup("inlet")                                     # also through regular-expression keys

A dictionary is a FoamDict (a dict in the order of the file).  An entry's value is a
number (int or float), a word or string (str), a list (a ( ) or [ ] list; a FoamDict where
the list holds { }), or, for an entry of several items (type patch; faces (...);), the list
of them.  The common ways of writing are read:

    // and /* */ comments, "strings", nested dictionaries and lists, N( ) counted lists
    "(inlet|outlet).*"      a key in quotes is a regular expression (lookup matches it)
    $name $../name $:a.b $/a/b ${name} $a.b     variables (copies of entries in scope)
    $name;                  a dictionary's entries merged into this one
    #include "file"         #includeIfPresent, #sinclude: files read in place ($FOAM_CASE is
                            the case; no other variable of the environment is expanded); only
                            files in the case (the folder above system/) are read
    #includeEtc "file"      not read (the OpenFOAM installation is not needed): kept in
                            FoamDict.etc of the top dictionary, for the caller to report
    #remove name            #inputMode, #includeFunc and #includeModel are ignored

#calc, #codeStream, #eval, #if and other directives raise FoamDictError with the file and
the line.
"""
import copy
import os
import re

from .config import ConfigError


class FoamDictError(ConfigError):
    """an OpenFOAM dictionary that cannot be read (exit code 1, as a meshDict error)"""


class FoamDict(dict):
    """the entries of a dictionary in file order; keys in quotes are regular expressions"""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.patterns = set()                 # the keys written in quotes
        self.parent = None
        self.etc = []                         # #includeEtc files (top dictionary)
        self.where = {}                       # key -> "file:line"

    def lookup(self, name, default=None):
        """the entry name, or that of the last regular-expression key matching it"""
        if name in self and name not in self.patterns:
            return self[name]
        for k in reversed(list(self)):
            if k in self.patterns and re.fullmatch(k, name):
                return self[k]
        return default

    def __deepcopy__(self, memo):
        d = FoamDict()
        for k, v in self.items():
            v = copy.deepcopy(v, memo)
            _adopt(v, d)                                  # the copied dictionaries in it: in d's scope
            dict.__setitem__(d, k, v)
        d.patterns = set(self.patterns)
        d.where = dict(self.where)
        return d


def _adopt(v, parent):
    """make parent the enclosing dictionary of v (a dictionary, or those in a list)"""
    if isinstance(v, FoamDict):
        v.parent = parent
    elif isinstance(v, list):
        for x in v:
            _adopt(x, parent)


_TOKEN = re.compile(r'''
    (?P<ws>\s+)
  | (?P<lc>//[^\n]*)
  | (?P<bc>/\*.*?(?:\*/|\Z))
  | (?P<str>"(?:[^"\\]|\\.)*")
  | (?P<dir>\#[A-Za-z_]+)
  | (?P<var>\$\{[^}]*\}|\$[^\s;{}()\[\]"]+)
  | (?P<punct>[{}()\[\];])
  | (?P<word>[^\s;{}()\[\]"]+)
''', re.X | re.S)


_WORD_REST = re.compile(r'[^\s;{}()\[\]"]*')


class _Tok:
    __slots__ = ("kind", "text", "line", "glued")

    def __init__(self, kind, text, line, glued=False):
        self.kind, self.text, self.line = kind, text, line
        self.glued = glued                            # nothing between it and the token before


def _tokens(text, path):
    out, pos, line, end = [], 0, 1, -1
    while pos < len(text):
        m = _TOKEN.match(text, pos)
        if not m:
            raise FoamDictError(f"{path}:{line}: cannot read {text[pos:pos + 20]!r}")
        kind = m.lastgroup
        s = m.group()
        if kind == "word" and _number(s) is None:
            # div(phi,U), div((nuEff*dev2(T(grad(U))))): one word, as OpenFOAM reads it
            w = m.end()
            while text.startswith("(", w):
                e = _paren_word(text, w)
                if e is None:
                    break
                w = _WORD_REST.match(text, e).end()
            s = text[m.start():w]
        if kind == "bc" and (len(s) < 4 or not s.endswith("*/")):
            raise FoamDictError(f"{path}:{line}: a /* comment is not closed")
        if kind not in ("ws", "lc", "bc"):
            out.append(_Tok(kind, s, line, m.start() == end))
            end = m.start() + len(s)
        line += s.count("\n")
        pos = m.start() + len(s)
    return out


def _paren_word(text, i):
    """the end of the parentheses at text[i] that belong to the word before them (balanced, with
    no space, ; { } " [ ] in them), as OpenFOAM reads a word; None if they are not (hex(0 1 ...)"""
    depth = 0
    for j in range(i, len(text)):
        c = text[j]
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
            if depth == 0:
                return j + 1
        elif c.isspace() or c in ';{}"[]':
            return None
    return None


def _number(s):
    try:
        return int(s)
    except ValueError:
        pass
    try:
        return float(s)
    except ValueError:
        return None


class _Parser:
    def __init__(self, path, case=None):
        self.path = path
        # $FOAM_CASE: the folder above system/ or constant/ of the first file, also in the files it includes
        self.case = (os.path.abspath(case) if case is not None
                     else os.path.dirname(os.path.dirname(os.path.abspath(path))))

    def err(self, tok, msg):
        line = tok.line if tok is not None else "end"
        return FoamDictError(f"{self.path}:{line}: {msg}")

    # ---------------------------------------------------------------- dictionaries
    def parse_file(self, text, d):
        toks = _tokens(text, self.path)
        i = self.dict_body(toks, 0, d, closing=False)
        if i != len(toks):
            raise self.err(toks[i], f"unexpected {toks[i].text!r}")
        return d

    def dict_body(self, toks, i, d, closing):
        while i < len(toks):
            t = toks[i]
            if t.kind == "punct" and t.text == "}":
                if closing:
                    return i + 1
                raise self.err(t, "a } without its {")
            if t.kind == "punct" and t.text == ";":
                i += 1
                continue
            if t.kind == "dir":
                i = self.directive(toks, i, d)
                continue
            if t.kind == "var" and i + 1 < len(toks) and (toks[i + 1].text == ";" or (
                    isinstance(_resolve(self.varname(t), d), dict) and toks[i + 1].text != "{")):
                # $name; or $name alone: the entries of the dictionary name here
                v = self.variable(t, d)
                if not isinstance(v, dict):
                    raise self.err(t, f"{t.text} is not a dictionary (to merge its entries here)")
                for k, x in v.items():
                    self.put(d, k, copy.deepcopy(x), k in getattr(v, "patterns", ()), t)
                i += 1 + (toks[i + 1].text == ";")
                continue
            if t.kind not in ("word", "str", "var"):
                raise self.err(t, f"a key was expected, got {t.text!r}")
            key = t.text
            pattern = t.kind == "str"
            if pattern:
                key = key[1:-1]
            elif t.kind == "var":
                v = self.variable(t, d)
                key = str(v)
            i += 1
            if i < len(toks) and toks[i].text == "{":
                if key in d and isinstance(d[key], FoamDict):
                    # a dictionary again: its entries merged in, read with those it has in scope;
                    # then registered as this entry (its place, quotes and line), as a new one would be
                    sub = d[key]
                    i = self.dict_body(toks, i + 1, sub, closing=toks[i])
                    self.put(d, key, sub, pattern, t)
                    continue
                sub = FoamDict()
                sub.parent = d
                i = self.dict_body(toks, i + 1, sub, closing=toks[i])
                self.put(d, key, sub, pattern, t)
                continue
            items, i = self.items(toks, i, d, end=";")
            if i >= len(toks):
                raise self.err(t, f"entry {key!r} has no ; at its end")
            i += 1                                    # the ;
            self.put(d, key, items[0] if len(items) == 1 else items, pattern, t)
        if closing:
            raise self.err(closing, "this { is not closed")
        return i

    def put(self, d, key, value, pattern, tok):
        _adopt(value, d)
        if key in d:
            del d[key]                                # (a later entry overrides: moved to the end)
        d[key] = value
        if pattern:
            d.patterns.add(key)
        else:
            d.patterns.discard(key)
        d.where[key] = f"{self.path}:{tok.line}"

    # ---------------------------------------------------------------- values
    def items(self, toks, i, scope, end, opener=None):
        """the items up to the end token (not read): numbers, words, strings, lists, dicts"""
        out = []
        while i < len(toks):
            t = toks[i]
            if t.kind == "punct" and t.text == end:
                return out, i
            if opener is not None and t.kind == "punct" and t.text in ";}":
                raise self.err(opener, f"this {opener.text} is not closed before line {t.line}")
            if t.kind == "punct" and t.text in "([":
                close = ")" if t.text == "(" else "]"
                # N(...): the count of a list, glued to it, or the first item before it (key N (...);).
                # Not an item before a list among others (arc 0 3 (0 1 0): the vertex 3)
                counted = t.text == "(" and i > 0 and toks[i - 1].kind == "word" and out \
                    and type(out[-1]) is int and (t.glued or len(out) == 1)
                sub, j = self.items(toks, i + 1, scope, end=close, opener=t)
                if counted and out[-1] == len(sub):
                    out.pop()
                out.append(sub)
                i = j + 1
                continue
            if t.kind == "punct" and t.text == "{":
                sub = FoamDict()
                sub.parent = scope
                i = self.dict_body(toks, i + 1, sub, closing=toks[i])
                out.append(sub)
                continue
            if t.kind == "punct":
                raise self.err(t, f"unexpected {t.text!r}")
            if t.kind == "dir":
                raise self.err(t, f"{t.text} is not supported (write the values it makes)")
            if t.kind == "var":
                out.append(copy.deepcopy(self.variable(t, scope)))
            elif t.kind == "str":
                out.append(t.text[1:-1])
            else:
                n = _number(t.text)
                out.append(t.text if n is None else n)
            i += 1
        raise self.err(toks[-1] if toks else None, f"{end!r} was expected before the end of the file")

    @staticmethod
    def varname(t):
        name = t.text[1:]
        return name[1:-1] if name.startswith("{") and name.endswith("}") else name

    def variable(self, t, scope):
        name = self.varname(t)
        v = _resolve(name, scope)
        if v is None:
            raise self.err(t, f"variable ${name} is not defined before this line")
        return v

    # ---------------------------------------------------------------- directives
    def directive(self, toks, i, d):
        t = toks[i]
        name = t.text
        if name in ("#include", "#includeIfPresent", "#sinclude", "#includeEtc"):
            if i + 1 >= len(toks) or toks[i + 1].kind not in ("str", "word"):
                raise self.err(t, f"{name} needs a file name")
            f = toks[i + 1].text.strip('"')
            top = _top(d)
            if name == "#includeEtc":
                top.etc.append(f)
                return i + 2
            if "$" in _expand_env(f, ""):
                if name == "#include":
                    raise self.err(t, f"#include {f!r}: only $FOAM_CASE is expanded in a file name")
                return i + 2
            f = _expand_env(f, self.case)
            p = f if os.path.isabs(f) else os.path.join(os.path.dirname(self.path), f)
            if not _within(p, self.case):
                raise self.err(t, f"{name} {f!r}: the file is outside the case {self.case}: not read (copy it "
                                  "into the case)")
            if not os.path.isfile(p):
                if name == "#include":
                    raise self.err(t, f"#include {f!r}: no file {p}")
                return i + 2
            with open(p, encoding="utf-8", errors="replace") as fh:
                text = fh.read()
            sub = _Parser(p, self.case)
            toks2 = _tokens(text, p)
            j = sub.dict_body(toks2, 0, d, closing=False)
            if j != len(toks2):
                raise sub.err(toks2[j], f"unexpected {toks2[j].text!r}")
            return i + 2
        if name in ("#includeFunc", "#includeModel"):
            j = i + 2                                 # the name, and its arguments: name(a, b)
            if j < len(toks) and toks[j].text == "(":         # (a key never starts with one)
                depth = 0
                while j < len(toks):
                    depth += {"(": 1, ")": -1}.get(toks[j].text, 0)
                    j += 1
                    if depth == 0:
                        break
                if depth:
                    raise self.err(t, f"the ( after {name} is not closed")
            return j
        if name in ("#inputMode", "#remove"):
            j = i + 1
            if j < len(toks) and toks[j].text == "(":
                items, j = self.items(toks, j + 1, d, end=")", opener=toks[j])
                j += 1
            else:
                items = [toks[j].text.strip('"')] if j < len(toks) else []
                j += 1
            if name == "#remove":
                for k in items:
                    for key in [x for x in d if x == k or re.fullmatch(str(k), x)]:
                        del d[key]
            return j
        raise self.err(t, f"{name} is not supported (write the values it makes)")


def _top(d):
    while d.parent is not None:
        d = d.parent
    return d


def _within(p, root):
    """True if the file p (symbolic links followed) is in the folder root: a case's includes stay in it,
    so that converting a case cannot copy values of other files into the meshDict or a message"""
    real, root = os.path.realpath(p), os.path.realpath(root)
    try:
        return os.path.commonpath([real, root]) == root
    except ValueError:                                # (another drive)
        return False


def _expand_env(f, case):
    """$FOAM_CASE (the case folder); no other variable is expanded (the environment is not read:
    a case could put a secret into a file name, and so into an error message)"""
    return f.replace("${FOAM_CASE}", case).replace("$FOAM_CASE", case)


def _resolve(name, scope):
    """the entry a variable names, from scope (and the dictionaries around it)"""
    if name.startswith(":"):                          # $:a.b from the top
        return _walk(_top(scope), name[1:].split("."))
    if name.startswith("/"):                          # $/a/b from the top
        return _walk(_top(scope), [p for p in name.split("/") if p])
    if "/" in name:                                   # $../a/b
        d, parts = scope, [p for p in name.split("/") if p and p != "."]
        while parts and parts[0] == "..":
            d = d.parent if d.parent is not None else d
            parts = parts[1:]
        return _walk(d, parts)
    n = len(name) - len(name.lstrip("."))             # $..a: a of the parent, $...a ...
    d = scope
    for _ in range(max(n - 1, 0)):
        d = d.parent if d.parent is not None else d
    name = name[n:]
    while d is not None:                              # up through the enclosing dictionaries
        v = d.lookup(name)
        if v is None and "." in name:                 # $a.b: b of the dictionary a
            head, rest = name.split(".", 1)
            v = _walk(d.lookup(head), rest.split(".")) if d.lookup(head) is not None else None
        if v is not None:
            return v
        d = d.parent
    return None


def _walk(d, parts):
    for p in parts:
        if not isinstance(d, FoamDict):
            return None
        d = d.lookup(p)
    return d


def parse(text, path="<string>", case=None):
    """the dictionary of text (path: for #include and the error messages; case: the case folder, which
    the includes stay in and $FOAM_CASE names, by default the folder above the one of path)"""
    return _Parser(path, case).parse_file(text, FoamDict())


def read(path, case=None):
    """the dictionary of an OpenFOAM dictionary file (FoamDictError if it cannot be read)"""
    if not os.path.isfile(path):
        raise FoamDictError(f"{path}: no such file")
    with open(path, encoding="utf-8", errors="replace") as f:
        return parse(f.read(), path, case)
