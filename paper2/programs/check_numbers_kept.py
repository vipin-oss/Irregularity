"""Check that every decimal number of an old manuscript text still occurs in the new manuscript
(main text, tables, captions, appendices) or in the listed docs.  Nothing is computed from data.

A number with n decimals counts as found if it occurs exactly, or if a number of the new sources rounds
to it at n decimals (so 0.909 in the old text is found from 0.9089 in a table).  Numbers written as
a x 10^{b}, \\num{ae-b} or ae-b are compared as values with the same rule on the mantissa.
Usage: python3 check_numbers_kept.py OLD_MS_DIR NEW_MS_DIR [extra files ...]
Prints the numbers that are not found (old section, number, context)."""
import os, re, sys
from decimal import Decimal, ROUND_HALF_UP, ROUND_HALF_EVEN

NUM = re.compile(r"(?<![A-Za-z\\\d.])([-+]?\d+\.\d+)(?:\s*\\times\s*10\^\{?(-?\d+)\}?|e(-?\d+))?")
NUMSI = re.compile(r"\\num\{([-+]?\d+\.\d+)e(-?\d+)\}")


def expand(d, fn):
    t = open(os.path.join(d, fn)).read()
    t = re.sub(r"(?<!\\)%.*", "", t)
    return re.sub(r"\\input\{([^}]+)\}",
                  lambda m: expand(d, m.group(1) if m.group(1).endswith(".tex") else m.group(1) + ".tex"), t)


def numbers(t):
    out = []
    for m in NUMSI.finditer(t):
        out.append((m.group(1), int(m.group(2)), m.start()))
    t2 = NUMSI.sub(" ", t)
    for m in NUM.finditer(t2):
        e = m.group(2) or m.group(3)
        out.append((m.group(1), int(e) if e else 0, m.start()))
    return out


def norm(mant, exp):
    """value as (abs mantissa string, exponent) normalised to plain decimal string"""
    v = Decimal(mant.lstrip("+")) * (Decimal(10) ** exp)
    return v


def main():
    old_dir, new_dir = sys.argv[1], sys.argv[2]
    extra = sys.argv[3:]
    old = expand(old_dir, "main.tex")
    new = expand(new_dir, "main.tex")
    for f in extra:
        new += "\n" + open(f).read()
    newvals = [abs(norm(m, e)) for m, e, _ in numbers(new)]
    newset = set(newvals)
    # section markers for context
    secs = [(m.start(), m.group(1)) for m in re.finditer(r"\\section\*?\{([^}]*)\}", old)]
    missing = []
    seen = set()
    for m, e, pos in numbers(old):
        v = abs(norm(m, e))
        key = (m, e)
        if key in seen:
            continue
        seen.add(key)
        if v in newset:
            continue
        nd = len(m.split(".")[1]) - e      # decimals of the plain value
        q = Decimal(1).scaleb(-nd)
        ok = any(abs(w - v) <= q and (w.quantize(q, ROUND_HALF_UP) == v or w.quantize(q, ROUND_HALF_EVEN) == v)
                 for w in newvals)
        if not ok:
            sec = [s for p, s in secs if p <= pos]
            ctx = old[max(0, pos - 50):pos + 30].replace("\n", " ")
            missing.append((sec[-1] if sec else "Abstract", m + (f"e{e}" if e else ""), ctx))
    for s, n, c in missing:
        print(f"MISSING  [{s[:30]}]  {n}   ...{c}...")
    print(f"old distinct numbers: {len(seen)}; not found: {len(missing)}")


if __name__ == "__main__":
    main()
