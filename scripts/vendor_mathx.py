"""Vendor kimiya's correctly rounded primitives into src/mathx.cyr (ADR 0004, port plan P3).

src/mathx.cyr has two parts. The vendored part is this script's output. ushma's own part, the correctly rounded tanh,
runs from the line `# ══ ushma's own (not vendored)` to the end of the file, and the script keeps it as it is. The
vendored part is the call closure of ushma's roots in kimiya's src/mathx.cyr, read from kimiya's git tag (KIMIYA),
never a working tree. The roots are the 11 functions the library calls (_km_min, _km_max, _km_powi, _km_is_finite,
_km_is_nan, _km_nan, and the correctly rounded exp, expm1, ln, pow and atan2), the fast and accurate entry points
(_km_cr_<f>_fast, _km_cr_<f>_acc) that scripts/oracle/cr_verify.py forces, and every kimiya function ushma's own part
calls. Each item comes in kimiya's source order with its own doc comment. Only its identifiers are renamed
(`_km_` → `_us_`, `_KM_` → `_US_`, the same length, so no line grows); nothing else changes. kimiya's
docs/architecture/001-vendored-mathx.md makes those names, signatures, `out` layouts, error bounds and the tables'
form a contract, which kimiya versions and announces.

The tables and constants are src/mathx_data.cyr, generated from MPFR by scripts/oracle/mathx_tables.py. This script
checks them against kimiya's tag:
- every data item the vendored code or ushma's own part reads is in src/mathx_data.cyr;
- each is kimiya's, renamed. A table's `const` line must match byte for byte apart from its name (kimiya 2.0.2's
  literals: the compiler stores identical literals once, so a program that also holds kimiya's or another vendor's
  copy stores the bytes once). A scalar's `var` line must match too, comment included;
- src/mathx_data.cyr holds nothing else but ushma's own TANH_ONE;
- no `&` comes before a table's name in src/mathx.cyr. cyrius 6.7.18 refuses the address of a const anyway;
- no two names collide after renaming, and no `_km_` / `_KM_` identifier is left outside a comment.

    python3 -I -B scripts/vendor_mathx.py            # rewrite src/mathx.cyr's vendored part from kimiya's tag
    python3 -I -B scripts/vendor_mathx.py --check    # exit 1 if src/mathx.cyr or the tables differ from the tag's

It needs kimiya's git checkout beside this one (../kimiya). Without it, `--check` reports "unverified" and exits 0.
scripts/oracle/cr_verify.py, which needs only MPFR, is the proof that matters. Stdlib only.
"""
import os
import re
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPOS = os.path.dirname(ROOT)
CHECK = "--check" in sys.argv[1:]
KIMIYA = ("kimiya", "2.0.2")
SRC = os.path.join(ROOT, "src", "mathx.cyr")
DATA = os.path.join(ROOT, "src", "mathx_data.cyr")
OWN_MARK = "# ══ ushma's own (not vendored)"
USHMA_OWN_DATA = {"_US_CR_TANH_ONE"}

ROOTS = ["_km_min", "_km_max", "_km_powi", "_km_is_finite", "_km_is_nan", "_km_nan"] + \
    [f"_km_cr_{f}{s}" for f in ("exp", "expm1", "ln", "pow", "atan2") for s in ("", "_fast", "_acc")]


def items(text, kind):
    """{name: (start, end)} of the top-level `fn`, `var` or `const` items of text, each starting at its doc comment."""
    out = {}
    lines = text.split("\n")
    offs = [0]
    for ln in lines:
        offs.append(offs[-1] + len(ln) + 1)
    pat = re.compile({"fn": r"^fn (\w+)\(", "var": r"^var (\w+)", "const": r"^const (\w+)"}[kind])
    for i, ln in enumerate(lines):
        m = pat.match(ln)
        if not m:
            continue
        j = i
        while j > 0 and lines[j - 1].startswith("#"):
            j -= 1
        k = i
        if kind == "fn":
            while lines[k] != "}":
                k += 1
        elif "{" in ln and "}" not in ln:
            while not lines[k].startswith("}"):
                k += 1
        out[m.group(1)] = (offs[j], offs[k + 1])
    return out


def bare(text, span):
    """An item from its `fn` / `var` / `const` line on, without its doc comment."""
    body = text[span[0]:span[1]]
    m = re.search(r"^(fn|var|const) ", body, re.M)
    return body[m.start():]


def code(text):
    """text without its comments: the names it really uses (a comment may name a function that is not vendored)."""
    return re.sub(r"#.*", "", text)


def to_us(text):
    return re.sub(r"\b_KM_", "_US_", re.sub(r"\b_km_", "_us_", text))


def git(*args):
    return subprocess.run(["git", "-C", os.path.join(REPOS, KIMIYA[0]), *args], capture_output=True, text=True,
                          check=True).stdout


def header(commit, n_fns):
    return f"""\
# mathx.cyr — ushma's private floating-point helpers and correctly rounded primitives (ADR 0004, port plan P3).
#
# VENDORED from kimiya {KIMIYA[1]}'s src/mathx.cyr (tag {KIMIYA[1]}, commit {commit}) by scripts/vendor_mathx.py: the
# closure of the 11 roots ushma calls, plus the fast and accurate entry points (_us_cr_<f>_fast, _us_cr_<f>_acc) that
# scripts/oracle/cr_verify.py forces, and what ushma's own tanh (at the end) calls: {n_fns} functions and _US_INF. Each item
# comes in kimiya's source order with its own comments, and only its identifiers renamed (_km_ -> _us_, _KM_ -> _US_).
# Any `_km_*` still named in a comment is a kimiya function that is not vendored. The ADR, milestone and release
# references inside the comments (ADR 0006, M3c-2a, 2.0.1, 2.0.2, …) are kimiya's; ushma's ADR 0004 adopts kimiya's
# ADR 0006. Do not edit the vendored part: regenerate it (python3 -I -B scripts/vendor_mathx.py; --check verifies it
# against the tag). The tables are src/mathx_data.cyr, regenerated by scripts/oracle/mathx_tables.py: `const` string
# literals, read without `&`, byte-identical to kimiya's but for their names, so a program that also holds kimiya's or
# another vendor's copy stores the bytes once (kimiya's docs/architecture/001-vendored-mathx.md).
#
# The roots:
# - Rust semantics where no Cyrius builtin has them (port-parity.md §1): _us_min, _us_max (Rust ignores a NaN operand
#   on either side; on (+0, -0) the second operand, as maxsd / minsd), _us_powi (compiler-builtins' square-and-multiply
#   order), _us_is_finite, _us_is_nan, _us_nan;
# - correctly rounded and target-independent (+ - * /, f64_sqrt and integer bit operations only, so the same bits on
#   every target): _us_cr_exp, _us_cr_expm1, _us_cr_ln, _us_cr_pow, _us_cr_atan2 (atan(x) is _us_cr_atan2(x, 1.0)).
# Each correctly rounded primitive is two-phase (Ziv: a fast path with a proven error bound and a rounding test, then a
# triple-double accurate path). The harness compares them at 0 ulp against the corrected oracle (tests/golden/
# math.cr.tsv); scripts/oracle/cr_verify.py checks them against MPFR on every target. A NaN argument gives a quiet
# NaN: x + x, or x + y for pow and atan2, which quiets a signaling NaN and keeps its sign and payload, as glibc does
# (IEEE 754-2019 §6.2; kimiya 2.0.2). pow(sNaN, ±0) and pow(+1, sNaN) are a quiet NaN too. The correctly rounded tanh,
# _us_cr_tanh, is ushma's own (not vendored), at the end of this file.
# The coefficients and constants are bit patterns in typed f64 locals (never a hex `const`).
"""


def generate():
    """(the new src/mathx.cyr, the number of vendored functions); raises AssertionError on any failed check."""
    k_src = git("show", f"{KIMIYA[1]}:src/mathx.cyr")
    k_data = git("show", f"{KIMIYA[1]}:src/mathx_data.cyr")
    commit = git("rev-parse", "--short", f"{KIMIYA[1]}^{{commit}}").strip()
    with open(SRC, encoding="utf-8") as f:
        cur = f.read()
    assert cur.count(OWN_MARK) == 1, f"src/mathx.cyr has no single `{OWN_MARK}` line"
    own = cur[cur.index(OWN_MARK):]
    with open(DATA, encoding="utf-8") as f:
        u_data = f.read()

    k_fns, k_consts = items(k_src, "fn"), items(k_src, "const")
    k_tables = items(k_data, "const")
    k_vars = {**items(k_data, "var"), **k_tables}
    u_tables = items(u_data, "const")
    u_vars = {**items(u_data, "var"), **u_tables}
    own_fns = set(re.findall(r"^fn (_us_\w+)\(", own, re.M))

    # The roots, and the kimiya functions ushma's own part calls through their `_us_` names.
    roots = list(ROOTS)
    for ref in sorted(set(re.findall(r"\b(_us_\w+)\b", code(own)))):
        if ref not in own_fns:
            km = "_km_" + ref[len("_us_"):]
            assert km in k_fns or km in k_consts, f"ushma's own part calls {ref}; kimiya {KIMIYA[1]} has no {km}"
            roots.append(km)
    for r in roots:
        assert r in k_fns or r in k_consts, f"kimiya {KIMIYA[1]} has no {r}"

    # The closure, over the code without its comments.
    seen, consts, data, stack = set(), set(), set(), [r for r in roots if r in k_fns]
    consts |= {r for r in roots if r in k_consts}
    while stack:
        name = stack.pop()
        if name in seen:
            continue
        seen.add(name)
        for ref in re.findall(r"\b(_[kK][mM]_\w+)\b", code(bare(k_src, k_fns[name]))):
            if ref in k_fns:
                stack.append(ref)
            elif ref in k_consts:
                consts.add(ref)
            elif ref in k_vars:
                data.add(ref)
            else:
                raise AssertionError(f"kimiya's {name} reads {ref}, which is neither a function nor a data item")
    for ref in set(re.findall(r"\b(_US_\w+)\b", code(own))):
        km = "_KM_" + ref[len("_US_"):]
        if km in k_vars:
            data.add(km)
        elif km in k_consts:
            consts.add(km)
        else:
            assert ref in USHMA_OWN_DATA, f"ushma's own part reads {ref}, which neither kimiya nor ushma defines"

    # The data items: each one kimiya's, renamed; nothing else in src/mathx_data.cyr but ushma's own.
    for km in sorted(data):
        us = "_US_" + km[len("_KM_"):]
        assert us in u_vars, f"src/mathx_data.cyr has no {us} (kimiya's {km}): regenerate it with mathx_tables.py"
        kind = "const" if km in k_tables else "var"
        assert (us in u_tables) == (kind == "const"), f"src/mathx_data.cyr's {us} is not a {kind}, as kimiya's {km}"
        assert bare(u_data, u_vars[us]) == to_us(bare(k_data, k_vars[km])), \
            f"src/mathx_data.cyr's {us} differs from kimiya {KIMIYA[1]}'s {km} (byte for byte but the name)"
    extra = sorted(set(u_vars) - {"_US_" + km[len("_KM_"):] for km in data} - USHMA_OWN_DATA)
    assert not extra, f"src/mathx_data.cyr holds {extra}, which nothing reads"

    order = sorted([(k_fns[n][0], n) for n in seen] + [(k_consts[n][0], n) for n in consts])
    vend = "\n".join(to_us(k_src[(k_fns.get(n) or k_consts[n])[0]:(k_fns.get(n) or k_consts[n])[1]])
                     for _, n in order)
    text = header(commit, len(seen)) + "\n" + vend + "\n" + own

    # No collision, no kimiya identifier left in the code, no `&` on a table, no line past lint's 120 columns.
    names = [to_us(n) for _, n in order] + sorted(own_fns)
    dup = sorted({n for n in names if names.count(n) > 1})
    assert not dup, f"names collide after renaming: {dup}"
    left = sorted(set(re.findall(r"\b_[kK][mM]_\w+", code(text))))
    assert not left, f"kimiya identifiers left in the code: {left}"
    amp = sorted(set(re.findall(r"&(_US_\w+)", code(text))) & set(u_tables))
    assert not amp, f"src/mathx.cyr takes the address of a const table: {amp}"
    long = [i + 1 for i, ln in enumerate(text.split("\n")) if len(ln) > 120]
    assert not long, f"src/mathx.cyr lines past 120 columns: {long[:5]}"
    return text, len(seen)


def main():
    if not os.path.isdir(os.path.join(REPOS, KIMIYA[0], ".git")):
        if CHECK:
            print(f"vendor_mathx: unverified (kimiya is not checked out beside ushma)")
            return 0
        print("vendor_mathx: kimiya is not checked out beside ushma", file=sys.stderr)
        return 1
    try:
        text, n = generate()
    except (OSError, subprocess.CalledProcessError, AssertionError) as e:
        print(f"vendor_mathx: {e}", file=sys.stderr)
        return 1
    summary = f"{n} functions and _US_INF from kimiya {KIMIYA[1]}, tables checked against the tag"
    if CHECK:
        with open(SRC, encoding="utf-8") as f:
            if f.read() != text:
                print("vendor_mathx: src/mathx.cyr stale (regenerate: python3 -I -B scripts/vendor_mathx.py)")
                return 1
        print(f"vendor_mathx: src/mathx.cyr current ({summary})")
        return 0
    with open(SRC, "w", encoding="utf-8") as f:
        f.write(text)
    print(f"vendor_mathx: wrote src/mathx.cyr ({summary})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
