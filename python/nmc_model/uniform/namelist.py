"""Reader for the shared input file (a Fortran namelist subset).

The Fortran program reads the same file with native NAMELIST input, and the C++
program uses an equivalent parser. Supported syntax:

    ! comment
    &group
      name = 1.0d-3, other = 22   ! comments after values
      mode = 'faithful'
    /

Values are integers, reals (e/E/d/D exponents), quoted strings, or .true./.false.
Names are case-insensitive. Arrays and repeat counts are not supported. Anything else in the file is an error.
"""
from __future__ import annotations

import math
import re
from dataclasses import fields
from numbers import Integral, Real

from .params import Params, f32

GROUPS = {
    "cell": ["L_cath_um", "L_sep", "nj", "sep_node", "eps", "eps_AM", "eps_sep", "tau_sep", "bruggeman", "nj_crystal"],
    "electrolyte": ["D", "t_plus", "c_bulk", "z_plus", "z_minus", "kappa_bg"],
    "active": ["sigma", "M", "rho", "Q_th", "R_p", "k_rxn", "alpha_a", "alpha_c", "k_Li", "c_Li_ref", "crystal_shape",
               "D_c"],
    "constants": ["R", "T", "F"],
    "operation": ["C_rate", "phi1_init", "phi2_init", "cs_init", "t_max", "n_steps", "V_min", "V_max"],
    "numerics": ["fd_step", "newton_tol", "newton_max_iter", "mode", "dt_mode", "rtol", "atol", "dt_min", "dt_max"],
    "protocol": ["steps", "cycles"],
    "output": ["file", "write_interval", "restart_read", "restart_write", "columns", "profile_file", "profile_vars",
               "profile_every", "profile_times"],
}

# Values the original program stored from single-precision literals (deviation D-4).
# In faithful mode, values read from the input file for these names are rounded to float32.
FAITHFUL_F32 = {"R", "c_bulk", "Q_th", "M", "rho", "phi1_init", "eps_sep", "eps_AM", "tau_sep", "C_rate"}

_GROUP = re.compile(r"""\s*&(\w*)((?:'[^']*'|"[^"]*"|[^&/'"])*)(/?)""")   # a '/' inside quotes is text
_ENTRY = re.compile(r"""[\s,]*(\w+)\s*=\s*('[^']*'|"[^"]*"|[^\s,='"]+)(?=[\s,]|$)""")


def _strip_comments(text: str) -> str:
    out, quote, comment = [], None, False
    for ch in text:
        if comment:
            comment = ch != "\n"
        elif quote:
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
        elif ch == "!":
            comment = True
        if not comment:
            out.append(ch)
    return "".join(out)


def _value(raw: str):
    if raw[0] in "'\"":
        return raw[1:-1]
    low = raw.lower()
    if low in (".true.", "t", ".t."):
        return True
    if low in (".false.", "f", ".f."):
        return False
    if "_" in raw:                       # Python's 1_000 is no Fortran number
        raise ValueError
    try:
        return int(raw)
    except ValueError:
        return float(low.replace("d", "e"))


def parse(text: str) -> dict:
    """Parse namelist text into {group: {name: value}} with lower-case keys. Anything but closed groups of
    `name = value` entries is an error."""
    body = _strip_comments(text)
    out: dict = {}
    pos = 0
    while m := _GROUP.match(body, pos):
        pos = m.end()
        group, content = m.group(1).lower(), m.group(2)
        if group in out:
            raise ValueError(f"namelist group &{group} appears twice")
        if not m.group(3):
            raise ValueError(f"namelist group &{group} has no closing /")
        entries, last, at = {}, f"&{group}", 0
        while e := _ENTRY.match(content, at):
            at = e.end()
            last = e.group(1).lower()
            if last in entries:
                raise ValueError(f"'{last}' appears twice in &{group}")
            try:
                entries[last] = _value(e.group(2))
            except ValueError:
                raise ValueError(f"'{last}' in &{group}: cannot read {e.group(2)}") from None
        if rest := content[at:].strip(" ,\t\r\n"):
            raise ValueError(f"&{group}: expected name = value after {last}, got {rest.splitlines()[0]!r}")
        out[group] = entries
    if rest := body[pos:].strip():
        raise ValueError(f"text outside a namelist group: {rest.splitlines()[0]!r}")
    return out


def typed(val, kind, name: str):
    """val as a setting of type kind. Another type is an error: int() would cut 50.7, and bool('false') is True."""
    kind = getattr(kind, "__name__", kind)
    number = isinstance(val, Real) and not isinstance(val, bool)
    ok, what, convert = {
        "int": (number and isinstance(val, Integral), "an integer", int),
        "str": (isinstance(val, str), "a quoted string", str),
        "bool": (isinstance(val, bool), ".true. or .false.", bool),
    }.get(kind, (number and math.isfinite(val), "a finite number", float))
    if not ok:
        raise ValueError(f"'{name}' must be {what}, got {val!r}")
    return convert(val)


def load(path) -> tuple[Params, dict]:
    """Read an input file; return (Params, extra) where extra holds non-model settings (output file)."""
    with open(path) as fh:
        return from_dict(parse(fh.read()))


def from_dict(data: dict) -> tuple[Params, dict]:
    """Parsed namelist groups -> (Params, extra)."""
    known = {g: {n.lower(): n for n in names} for g, names in GROUPS.items()}
    values, extra = {}, {}
    for group, entries in data.items():
        if group not in known:
            raise ValueError(f"unknown namelist group &{group}")
        for key, val in entries.items():
            if key not in known[group]:
                raise ValueError(f"unknown name {key!r} in &{group}")
            name = known[group][key]
            if name == "file":
                extra[name] = typed(val, str, name)
            else:
                values[name] = val
    mode = values.pop("mode", "faithful")
    types = {f.name: f.type for f in fields(Params)}
    values = {name: typed(val, types[name], name) for name, val in values.items()}
    if mode == "faithful":
        if "k_rxn" not in values or "sigma" not in values:
            raise ValueError("faithful runs need k_rxn and sigma (the original's fitted values are not distributed)")
        for name in FAITHFUL_F32 & values.keys():
            values[name] = f32(values[name])
        base = Params.faithful(k_rxn=values["k_rxn"], sigma=values["sigma"])
        p = base.with_(**values)
    else:
        p = Params(mode=mode, **values)
    return p, extra
