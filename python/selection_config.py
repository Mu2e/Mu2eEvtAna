"""Parser and validator for JSON selection sets (schema ``mu2eevtana.selections/1``).

The python counterpart of ``src/SelectionConfig.cc``: it reads the same files and rejects the
same malformed ones (unknown keys, variables or cuts, duplicate ids or names, bad regions,
...). It has no ROOT or pyevtana dependency, so configs can be checked anywhere.

The result is a :class:`SelectionConfig` holding :class:`SetDef` objects (sets and, flattened
after their parent, regions). A cut is an :class:`Expr` tree; evaluating one needs the
values of its variables, which :meth:`Expr.evaluate` asks a caller-supplied function for --
``selections.py`` supplies it from pyevtana tracks.

:data:`VARIABLES` is the one place the variable names are listed. Each row says whether the
python side can evaluate the variable; ``python selection_config.py --variables`` prints the
table, and the README table is generated from it.

Differences from the C++ loader: error messages carry no ``(line N)`` suffix for semantic
errors (syntax errors do report the line), and a variable that is valid but has no python
accessor is reported by :func:`selections.build_selection_sets`, not by the parser.
"""

from __future__ import annotations

import json
import math
import sys
from dataclasses import dataclass, field
from typing import Callable, Optional

SCHEMA = "mu2eevtana.selections/1"
#: ids must lie in [0, MAX_ID), as ``Mu2eEvtAna::kMaxHists``
MAX_ID = 10000
HIST_TYPES = ("evt", "trk", "crv", "sys", "trs")


class SelectionConfigError(ValueError):
    """The selection config is malformed. The message names where and why."""


class UnsupportedVariableError(SelectionConfigError):
    """A valid variable that the python side cannot evaluate."""


# --------------------------------------------------------------------------------------
# the variable table
# --------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Variable:
    name: str
    units: str
    description: str
    multi: bool = False       # several values per candidate (needs "quant")
    python: bool = True       # has an accessor in selections.py


def _v(name, units, desc, multi=False, python=True):
    return Variable(name, units, desc, multi, python)


#: every variable the C++ registry (``src/SelectionVariables.cc``) defines, in the same order
VARIABLES = [
    # candidate track
    _v("trk.p", "MeV/c", "momentum at the tracker front"),
    _v("trk.pt", "MeV/c", "transverse momentum at the tracker front"),
    _v("trk.pz", "MeV/c", "longitudinal momentum at the tracker front"),
    _v("trk.t0", "ns", "track time at the tracker front"),
    _v("trk.t0err", "ns", "track time uncertainty at the tracker middle"),
    _v("trk.charge", "", "fit charge (+1 or -1)"),
    _v("trk.fit_pdg", "", "fit particle hypothesis PDG ID"),
    _v("trk.d0", "mm", "transverse impact parameter at the tracker front (maxr - 2*radius, unsigned)"),
    _v("trk.rmax", "mm", "maximum helix radius at the tracker front"),
    _v("trk.tdip", "", "tan(dip angle) at the tracker front"),
    _v("trk.cos_theta", "", "cos(polar angle) at the tracker front"),
    _v("trk.nactive", "", "number of active hits in the fit"),
    _v("trk.fitcon", "", "fit consistency (chi^2 probability)"),
    _v("trk.trkqual", "", "official track quality (EventNtuple)"),
    _v("trk.alt_trkqual", "", "locally evaluated track quality MVA", python=False),
    _v("trk.pid", "", "official track + calorimeter PID score"),
    _v("trk.alt_pid", "", "locally evaluated track + calorimeter PID MVA", python=False),
    _v("trk.trkpid", "", "official tracker-only PID score", python=False),
    _v("trk.alt_trkpid", "", "locally evaluated tracker-only PID MVA", python=False),
    _v("trk.cosmic_id", "", "locally evaluated cosmic-ID MVA", python=False),
    _v("trk.cluster_e", "MeV", "energy of the associated calorimeter cluster (0 if none)"),
    _v("trk.ep", "", "calorimeter cluster energy / track momentum"),
    _v("trk.tz_slope", "", "slope of the track time vs z", python=False),
    _v("trk.st_boundary", "", "1 if the track crosses the stopping target boundary, else 0"),
    _v("trk.n_st_inter", "", "number of stopping-target foil intersections"),
    _v("trk.opa_inter", "", "1 if the track intersects the OPA, else 0"),
    _v("trk.tsda_inter", "", "1 if the track intersects the TSDA, else 0"),
    _v("trk.upstream_veto", "", "1 if an upstream track makes this a reflection candidate "
                                "(dt in [40,110] ns), else 0"),
    _v("trk.multi_trk", "", "1 if another downstream electron-like track is within 150 ns, else 0"),
    _v("trk.crv_best_dt", "ns", "track t0 minus the time of the best-matched CRV cluster "
                                "(1e6 if none)", python=False),
    _v("crv.dt", "ns", "track t0 minus the time of each CRV coincidence cluster in the event "
                       "(one value per cluster)", multi=True),
    # event
    _v("evt.apr", "", "1 if the APR trigger fired, else 0"),
    _v("evt.cpr", "", "1 if the CPR trigger fired, else 0"),
    _v("evt.trigger", "", "1 if the APR or CPR trigger fired, else 0"),
    _v("evt.is_offspill", "", "1 for an off-spill sample (no upper t0 edge applies), else 0 "
                              "(a driver option in python)"),
    _v("evt.is_dio_like", "", "1 for DIO, flat e- and mock-data ensemble samples, else 0 "
                              "(a driver option in python)"),
    _v("evt.ntracks", "", "number of tracks in the event"),
    _v("evt.ngood_tracks", "", "number of well-fit tracks", python=False),
    _v("evt.nde_tracks", "", "number of downstream electron tracks", python=False),
    _v("evt.ncalo_clusters", "", "number of calorimeter clusters"),
    _v("evt.ncrv_clusters", "", "number of CRV coincidence clusters"),
    _v("evt.inst_lumi", "", "instantaneous luminosity (POT per pulse)", python=False),
    # simulation truth
    _v("mc.pdg", "", "PDG ID of the main MC particle of the track", python=False),
    _v("mc.p", "MeV/c", "true momentum at the tracker front", python=False),
    _v("mc.t0", "ns", "true time at the tracker front", python=False),
    _v("mc.delta_p", "MeV/c", "reconstructed minus true momentum at the front", python=False),
]

_BY_NAME = {v.name: v for v in VARIABLES}


def find_variable(name: str) -> Optional[Variable]:
    return _BY_NAME.get(name)


def variable_table(markdown: bool = False) -> str:
    """The variables as text (``markdown=True`` for the README table)."""
    if markdown:
        rows = ["| variable | units | python | meaning |", "|---|---|---|---|"]
        for v in VARIABLES:
            desc = v.description + (" (several values: needs `quant`)" if v.multi else "")
            rows.append(f"| `{v.name}` | {v.units} | {'yes' if v.python else 'no'} | {desc} |")
        return "\n".join(rows) + "\n"
    width = max(len(v.name) for v in VARIABLES)
    lines = []
    for v in VARIABLES:
        line = f"{v.name:<{width}}  {'[multi] ' if v.multi else '        '}"
        line += "py  " if v.python else "C++ "
        line += v.description + (f" [{v.units}]" if v.units else "")
        lines.append(line)
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------------------
# data model
# --------------------------------------------------------------------------------------

ANY, ALL, NONE_OF = "any", "all", "none"


@dataclass
class Expr:
    """A cut: a leaf test on one variable, or an all / any / not combination."""

    kind: str = "leaf"                      # leaf | all | any | not
    children: list = field(default_factory=list)
    text: str = ""                          # canonical JSON, as the C++ ``Expr::text``
    var: Optional[Variable] = None
    abs: bool = False
    quant: Optional[str] = None
    min: Optional[float] = None
    max: Optional[float] = None
    gt: Optional[float] = None
    le: Optional[float] = None
    eq: Optional[float] = None
    ne: Optional[float] = None
    in_: Optional[list] = None
    outside: Optional[tuple] = None

    def test(self, x: float) -> bool:
        """One value against the leaf's bounds (``min`` inclusive, ``max`` exclusive)."""
        if not math.isfinite(x):
            return False
        if self.abs:
            x = abs(x)
        if self.min is not None and not x >= self.min:
            return False
        if self.max is not None and not x < self.max:
            return False
        if self.gt is not None and not x > self.gt:
            return False
        if self.le is not None and not x <= self.le:
            return False
        if self.eq is not None and not x == self.eq:
            return False
        if self.ne is not None and not x != self.ne:
            return False
        if self.in_ is not None and x not in self.in_:
            return False
        if self.outside is not None and self.outside[0] <= x < self.outside[1]:
            return False
        return True

    def evaluate(self, value: Callable) -> bool:
        """``value(var)`` returns a float, or a list of floats for a multi-valued variable."""
        if self.kind == "all":
            return all(c.evaluate(value) for c in self.children)
        if self.kind == "any":
            return any(c.evaluate(value) for c in self.children)
        if self.kind == "not":
            return not self.children[0].evaluate(value)
        x = value(self.var)
        if not self.var.multi:
            return self.test(x)
        results = [self.test(v) for v in x]
        if self.quant == ANY:
            return any(results)
        if self.quant == ALL:
            return all(results)
        return not any(results)

    def variables(self) -> set:
        if self.kind == "leaf":
            return {self.var.name}
        return set().union(*(c.variables() for c in self.children))


@dataclass
class CutDef:
    name: str
    expr: Expr


@dataclass
class SetDef:
    """A selection set or a control region (``parent`` is the set id it derives from)."""

    id: int
    name: str
    description: str = ""
    cuts: list = field(default_factory=list)
    hists: list = field(default_factory=lambda: ["evt", "trk"])
    parent: Optional[int] = None
    derivation: str = ""

    def variables(self) -> set:
        return set().union(set(), *(c.expr.variables() for c in self.cuts))


@dataclass
class SelectionConfig:
    sets: list
    text: str = ""
    source: str = ""
    description: str = ""

    def __iter__(self):
        return iter(self.sets)

    def by_id(self) -> dict:
        return {s.id: s for s in self.sets}

    def index_json(self) -> str:
        """The ``Ana/sets`` record: ids, names, parents, derivations, histogram types, cuts."""
        sets = [{"id": s.id, "name": s.name, "parent": s.parent, "derivation": s.derivation,
                 "description": s.description, "hists": s.hists,
                 "cuts": [{"name": c.name, "cut": json.loads(c.expr.text)} for c in s.cuts]}
                for s in self.sets]
        return _dump({"schema": SCHEMA, "source": self.source, "sets": sets})


# --------------------------------------------------------------------------------------
# reading JSON with comments and duplicate-key detection (as the C++ MiniJson)
# --------------------------------------------------------------------------------------


def _strip_comments(text: str) -> str:
    """Blank out ``//`` and ``/* */`` comments outside strings, keeping line numbers."""
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c == '"':
            j = i + 1
            while j < n and text[j] != '"':
                j += 2 if text[j] == "\\" else 1
            out.append(text[i:j + 1])
            i = j + 1
        elif text.startswith("//", i):
            while i < n and text[i] != "\n":
                i += 1
        elif text.startswith("/*", i):
            end = text.find("*/", i + 2)
            if end < 0:
                raise SelectionConfigError("unterminated comment")
            out.append("".join("\n" for ch in text[i:end + 2] if ch == "\n"))
            i = end + 2
        else:
            out.append(c)
            i += 1
    return "".join(out)


def _pairs_hook(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise SelectionConfigError(f'duplicate key "{key}"')
        obj[key] = value
    return obj


def _reject_constant(name):
    raise SelectionConfigError(f"invalid number {name}")


def _type_name(v) -> str:
    if v is None:
        return "null"
    if isinstance(v, bool):
        return "boolean"
    if isinstance(v, (int, float)):
        return "number"
    if isinstance(v, str):
        return "string"
    if isinstance(v, list):
        return "array"
    return "object"


def _is_number(v) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _dump(v) -> str:
    return json.dumps(v, separators=(",", ":"))


# --------------------------------------------------------------------------------------
# validation helpers (messages follow SelectionConfig.cc)
# --------------------------------------------------------------------------------------


def _fail(where: str, msg: str):
    raise SelectionConfigError(f"{where}: {msg}")


def _check_keys(obj: dict, where: str, allowed: list):
    for key in obj:
        if key not in allowed:
            _fail(where, f'unknown key "{key}" (allowed: {", ".join(allowed)})')


def _get_number(v, where: str, key: str) -> float:
    if _is_number(v):
        return float(v)
    if isinstance(v, bool):
        return 1.0 if v else 0.0
    _fail(where, f'"{key}" must be a number, found {_type_name(v)}')


def _get_string(obj: dict, where: str, key: str, required: bool) -> str:
    if key not in obj:
        if required:
            _fail(where, f'missing required key "{key}"')
        return ""
    if not isinstance(obj[key], str):
        _fail(where, f'"{key}" must be a string')
    return obj[key]


def _get_hists(v, where: str) -> list:
    if not isinstance(v, list) or not v:
        _fail(where, '"hists" must be a non-empty array of strings')
    out = []
    for item in v:
        if not isinstance(item, str):
            _fail(where, '"hists" entries must be strings')
        if item not in HIST_TYPES:
            _fail(where, f'unknown histogram type "{item}" (allowed: {", ".join(HIST_TYPES)})')
        if item not in out:
            out.append(item)
    return out


class _ExprBuilder:
    """Parses cuts, resolving names against the top-level ``cuts`` object."""

    def __init__(self, cuts):
        self.defs = {}
        self.parsed = {}
        self.visiting = set()
        if cuts is None:
            return
        if not isinstance(cuts, dict):
            _fail('"cuts"', "must be an object mapping cut names to cuts")
        self.defs = dict(cuts)

    def parse_all_named(self):
        for name in self.defs:
            self.named(name, '"cuts"')

    def named(self, name: str, where: str) -> Expr:
        if name in self.parsed:
            return self.parsed[name]
        if name not in self.defs:
            _fail(where, f'unknown cut "{name}" (not defined in "cuts")')
        if name in self.visiting:
            _fail(f'cut "{name}"', "cut definitions refer to each other in a cycle")
        self.visiting.add(name)
        e = self.parse(self.defs[name], f'cut "{name}"')
        self.visiting.discard(name)
        self.parsed[name] = e
        return e

    def item(self, v, where: str) -> Expr:
        """A cut given as a name or an inline object."""
        if isinstance(v, str):
            return self.named(v, where)
        if isinstance(v, dict):
            return self.parse(v, where)
        _fail(where, f"expected a cut name or a cut object, found {_type_name(v)}")

    def parse(self, v, where: str, depth: int = 0) -> Expr:
        if depth > 20:
            _fail(where, "cuts nested too deeply")
        if not isinstance(v, dict):
            _fail(where, f"a cut must be an object, found {_type_name(v)}")
        e = Expr(text=_dump(v))
        if "all" in v or "any" in v or "not" in v:
            n = sum(k in v for k in ("all", "any", "not"))
            if n != 1 or "var" in v:
                _fail(where, 'a combinator cut must have exactly one of "all", "any", "not" and no "var"')
            _check_keys(v, where, ["all", "any", "not", "description"])
            if "not" in v:
                e.kind = "not"
                e.children.append(self.item(v["not"], where + " > not"))
            else:
                key = "all" if "all" in v else "any"
                a = v[key]
                if not isinstance(a, list) or not a:
                    _fail(where, f'"{key}" must be a non-empty array of cuts')
                e.kind = key
                e.children = [self.item(c, f"{where} > {key}") for c in a]
            return e

        _check_keys(v, where, ["var", "min", "max", "gt", "le", "eq", "ne", "in", "outside",
                               "abs", "quant", "description"])
        vname = _get_string(v, where, "var", True)
        e.var = find_variable(vname)
        if e.var is None:
            _fail(where, f'unknown variable "{vname}" (list them with '
                         f'`python selection_config.py --variables`)')
        if "abs" in v:
            if not isinstance(v["abs"], bool):
                _fail(where, '"abs" must be true or false')
            e.abs = v["abs"]
        if "quant" in v:
            q = v["quant"]
            if not isinstance(q, str):
                _fail(where, '"quant" must be a string')
            if q not in (ANY, ALL, NONE_OF):
                _fail(where, '"quant" must be "any", "all" or "none"')
            e.quant = q
        if e.var.multi and e.quant is None:
            _fail(where, f'variable "{vname}" has several values per candidate: '
                         f'give "quant": "any", "all" or "none"')
        if not e.var.multi and e.quant is not None:
            _fail(where, f'"quant" only applies to multi-valued variables, and "{vname}" '
                         f'is a single value')
        nops = 0
        for key, attr in (("min", "min"), ("max", "max"), ("gt", "gt"), ("le", "le"),
                          ("eq", "eq"), ("ne", "ne")):
            if key in v:
                setattr(e, attr, _get_number(v[key], where, key))
                nops += 1
        if "in" in v:
            x = v["in"]
            if not isinstance(x, list) or not x:
                _fail(where, '"in" must be a non-empty array of numbers')
            e.in_ = [_get_number(i, where, "in") for i in x]
            nops += 1
        if "outside" in v:
            x = v["outside"]
            if not isinstance(x, list) or len(x) != 2:
                _fail(where, '"outside" must be an array [low, high]')
            lo, hi = _get_number(x[0], where, "outside"), _get_number(x[1], where, "outside")
            if not lo < hi:
                _fail(where, '"outside" needs low < high')
            e.outside = (lo, hi)
            nops += 1
        if nops == 0:
            _fail(where, f'a cut on "{vname}" needs at least one of min, max, gt, le, eq, ne, '
                         f'in, outside')
        if e.min is not None and e.max is not None and not e.min < e.max:
            _fail(where, "min must be below max (the range is [min, max))")
        return e


# --------------------------------------------------------------------------------------
# loading
# --------------------------------------------------------------------------------------


def load(path: str, max_id: int = MAX_ID) -> SelectionConfig:
    """Read and validate a selection config file."""
    try:
        with open(path) as handle:
            text = handle.read()
    except OSError:
        raise SelectionConfigError(f"Unable to open selection config file {path}") from None
    return loads(text, source=path, max_id=max_id)


def loads(text: str, source: str = "<string>", max_id: int = MAX_ID) -> SelectionConfig:
    """Validate config text; raises :class:`SelectionConfigError` with a message naming the cause."""
    try:
        return _parse(text, source, max_id)
    except SelectionConfigError as err:
        message = str(err)
        if message.startswith("Selection config "):
            raise
        raise SelectionConfigError(f"Selection config {source}: {message}") from None


def _parse(text: str, source: str, max_id: int) -> SelectionConfig:
    try:
        root = json.loads(_strip_comments(text), object_pairs_hook=_pairs_hook,
                          parse_constant=_reject_constant)
    except json.JSONDecodeError as err:
        raise SelectionConfigError(f"JSON syntax error at line {err.lineno}: {err.msg}") from None
    if not isinstance(root, dict):
        _fail("top level", "the file must contain a JSON object")
    _check_keys(root, "top level", ["schema", "description", "cuts", "sets"])
    schema = root.get("schema")
    if not isinstance(schema, str):
        _fail("top level", f'missing "schema": "{SCHEMA}"')
    if schema != SCHEMA:
        _fail("top level", f'unsupported schema "{schema}" (this version reads "{SCHEMA}")')

    builder = _ExprBuilder(root.get("cuts"))
    builder.parse_all_named()

    sets = root.get("sets")
    if not isinstance(sets, list) or not sets:
        _fail("top level", '"sets" must be a non-empty array')

    used_ids = {}
    used_names = set()

    def register(obj, where):
        idv = obj.get("id")
        if not _is_number(idv) or math.floor(idv) != idv:
            _fail(where, '"id" must be an integer')
        sid = int(idv)
        if sid < 0 or sid >= max_id:
            _fail(where, f"id {sid} is outside the allowed range [0, {max_id})")
        name = _get_string(obj, where, "name", True)
        if not name:
            _fail(where, '"name" must not be empty')
        if sid in used_ids:
            _fail(where, f'duplicate id {sid} (already used by "{used_ids[sid]}")')
        if name in used_names:
            _fail(where, f'duplicate name "{name}"')
        used_ids[sid] = name
        used_names.add(name)
        return sid, name

    result = []
    for iset, sv in enumerate(sets):
        where = f"sets[{iset}]"
        if not isinstance(sv, dict):
            _fail(where, "a set must be an object")
        _check_keys(sv, where, ["id", "name", "description", "cuts", "hists", "regions"])
        sid, name = register(sv, where)
        s = SetDef(id=sid, name=name)
        swhere = f'set "{name}"'
        s.description = _get_string(sv, swhere, "description", False)
        cuts = sv.get("cuts")
        if not isinstance(cuts, list):
            _fail(swhere, '"cuts" must be an array of cut names or cut objects')
        n_inline = 0
        for item in cuts:
            if isinstance(item, str):
                cname = item
            else:
                cname = f"inline{n_inline}"
                n_inline += 1
            expr = builder.item(item, swhere + " > cuts")
            if any(c.name == cname for c in s.cuts):
                _fail(swhere, f'cut "{cname}" is listed twice')
            s.cuts.append(CutDef(cname, expr))
        s.hists = _get_hists(sv["hists"], swhere) if "hists" in sv else ["evt", "trk"]
        result.append(s)

        if "regions" in sv:
            regions = sv["regions"]
            if not isinstance(regions, list):
                _fail(swhere, '"regions" must be an array')
            for ireg, rv in enumerate(regions):
                result.append(_region(rv, s, f"{swhere} > regions[{ireg}]", builder, register))
    return SelectionConfig(sets=result, text=text, source=source,
                           description=root["description"] if isinstance(root.get("description"), str) else "")


def _region(rv, parent: SetDef, where0: str, builder: _ExprBuilder, register) -> SetDef:
    if not isinstance(rv, dict):
        _fail(where0, "a region must be an object")
    _check_keys(rv, where0, ["id", "name", "description", "invert", "replace", "drop", "add", "hists"])
    rid, rname = register(rv, where0)
    where = f'region "{rname}" of set "{parent.name}"'
    reg = SetDef(id=rid, name=rname, parent=parent.id)
    reg.description = _get_string(rv, where, "description", False)
    reg.cuts = [CutDef(c.name, c.expr) for c in parent.cuts]

    def find_cut(name, op):
        for c in reg.cuts:
            if c.name == name:
                return c
        _fail(where, f'"{op}" names "{name}", which is not in the cut list of set "{parent.name}"')

    def names(key):
        if key not in rv:
            return []
        a = rv[key]
        if not isinstance(a, list):
            _fail(where, f'"{key}" must be an array of cut names')
        for item in a:
            if not isinstance(item, str):
                _fail(where, f'"{key}" entries must be cut names')
        return list(a)

    how = []
    if "replace" in rv:
        rep = rv["replace"]
        if not isinstance(rep, dict):
            _fail(where, '"replace" must be an object {cut name: new cut}')
        for key, value in rep.items():
            c = find_cut(key, "replace")
            c.expr = builder.item(value, where + " > replace")
            how.append(f"replace {key}")
    for n in names("invert"):
        c = find_cut(n, "invert")
        c.expr = Expr(kind="not", text='{"not":' + c.expr.text + "}", children=[c.expr])
        how.append(f"invert {n}")
    for n in names("drop"):
        find_cut(n, "drop")
        reg.cuts = [c for c in reg.cuts if c.name != n]
        how.append(f"drop {n}")
    if "add" in rv:
        add = rv["add"]
        if not isinstance(add, list):
            _fail(where, '"add" must be an array of cut names or cut objects')
        n_add = 0
        for item in add:
            if isinstance(item, str):
                cname = item
            else:
                cname = f"added{n_add}"
                n_add += 1
            expr = builder.item(item, where + " > add")
            if any(o.name == cname for o in reg.cuts):
                _fail(where, f'cut "{cname}" is already in the region\'s cut list')
            reg.cuts.append(CutDef(cname, expr))
            how.append(f"add {cname}")
    reg.derivation = "; ".join(how)
    reg.hists = _get_hists(rv["hists"], where) if "hists" in rv else list(parent.hists)
    return reg


def main(argv=None) -> int:
    import argparse

    parser = argparse.ArgumentParser(description="Validate a selection config, or list the variables.")
    parser.add_argument("config", nargs="?", help="selection config file to validate")
    parser.add_argument("--variables", action="store_true", help="print the variable table")
    parser.add_argument("--markdown", action="store_true", help="with --variables, as a markdown table")
    args = parser.parse_args(argv)
    if args.variables:
        sys.stdout.write(variable_table(args.markdown))
        return 0
    if not args.config:
        parser.error("give a config file or --variables")
    try:
        config = load(args.config)
    except SelectionConfigError as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    for s in config:
        kind = f"region of {s.parent}" if s.parent is not None else "set"
        print(f"{s.id:>6}  {s.name}  ({kind}, {len(s.cuts)} cuts, hists: {', '.join(s.hists)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
