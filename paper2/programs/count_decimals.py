"""Count numeric decimals (numbers written with a decimal point, e.g. 0.9089, 1.4e-7 counts once) and words
per section of the paper-2 manuscript.  Reads main.tex and the files it \\input's, in order; LaTeX comments
are removed; \\input'ed table files are expanded in place, so a table counts in the section where it is input.
A second column counts the running text only (tables, equations and figure commands removed).
Usage: python3 count_decimals.py [manuscript_dir]   (default: ../manuscript).  Nothing is computed from data."""
import os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
MS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "manuscript")
NUM = re.compile(r"(?<![A-Za-z\\])[-+]?\d+\.\d+(?:\s*(?:\\times\s*10\^\{?-?\d+\}?|e-?\d+))?")


def expand(fn, tables=True):
    t = open(os.path.join(MS, fn)).read()
    t = re.sub(r"(?<!\\)%.*", "", t)
    def sub(m):
        f = m.group(1) if m.group(1).endswith(".tex") else m.group(1) + ".tex"
        if not tables and f.startswith("table_"):
            return " "
        return expand(f, tables)
    return re.sub(r"\\input\{([^}]+)\}", sub, t)


def prose(t):
    for env in ["table", "equation", "equation\\*", "align", "align\\*", "gather", "tabular", "itemize"]:
        if env == "itemize":
            continue
        t = re.sub(r"\\begin\{" + env + r"\}.*?\\end\{" + env + r"\}", " ", t, flags=re.S)
    t = re.sub(r"\\\[.*?\\\]", " ", t, flags=re.S)
    t = re.sub(r"\\fig\{[^}]*\}\{(?:[^{}]|\{[^{}]*\})*\}", " ", t)
    t = re.sub(r"\\caption\{(?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*\}", " ", t)
    return t


def words(t):
    t = re.sub(r"\$[^$]*\$", " X ", t)
    t = re.sub(r"\\[A-Za-z]+\*?(\[[^]]*\])?", " ", t)
    return len(re.findall(r"[A-Za-z][A-Za-z'-]*", t))


def sections(tables=True):
    t = expand("main.tex", tables)
    body = t.split(r"\end{frontmatter}", 1)[1]
    t_abs = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", t, re.S).group(1)
    out = [("Abstract", t_abs)]
    app = False
    parts = re.split(r"(\\appendix|\\section\*?\{[^}]*\})", body)
    name, buf = None, ""
    for p in parts:
        if p == r"\appendix":
            app = True
            continue
        m = re.match(r"\\section(\*?)\{([^}]*)\}", p)
        if m:
            if name:
                out.append((name, buf))
            name, buf = ("App. " if app and not m.group(1) else "") + m.group(2), ""
        else:
            buf += p
    if name:
        out.append((name, buf.split(r"\bibliographystyle")[0]))
    return out


if __name__ == "__main__":
    print("decimals(file): in the section's own .tex source, \\input'ed table_*.tex files not counted (author's count)")
    print("decimals(all): with the \\input'ed tables;  decimals(text): running text only (no tables, displays, captions)")
    print(f"{'Section':52s} {'dec(file)':>9s} {'dec(all)':>8s} {'dec(text)':>9s} {'words(text)':>11s}")
    tot = [0, 0, 0, 0]
    for (n, t), (_, f) in zip(sections(True), sections(False)):
        a, b, w, c = len(NUM.findall(t)), len(NUM.findall(prose(t))), words(prose(t)), len(NUM.findall(f))
        tot = [tot[0] + c, tot[1] + a, tot[2] + b, tot[3] + w]
        print(f"{n[:52]:52s} {c:9d} {a:8d} {b:9d} {w:11d}")
    print(f"{'Total':52s} {tot[0]:9d} {tot[1]:8d} {tot[2]:9d} {tot[3]:11d}")
