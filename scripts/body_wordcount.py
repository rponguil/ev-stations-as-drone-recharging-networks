#!/usr/bin/env python3
"""Count the body words of a LaTeX manuscript, reproducibly.

Journals state length limits in "words of body text", but no two counters agree,
because they differ on whether table cells, figure captions, equations and
bibliography entries count. Quoting a single number without saying how it was
obtained is therefore not a verifiable claim. This script reports one number
under one stated convention:

    body   = from the first \\section{Introduction} (or \\begin{document})
             up to the first of Acknowledg*, Data Availability, Declaration of
             Generative AI, \\bibliography or \\begin{thebibliography}
    strip  = comments, float environments (table/figure/tabular/equation/align/
             center and their starred forms), inline and display math, and all
             macro names together with a single bracket/brace argument
    word   = a maximal run of letters, apostrophes and hyphens

Captions, table cells and equations are therefore EXCLUDED, which is the
stricter reading of "body text". A second count via `detex -l` is reported when
detex is installed; it keeps table cell text and so runs higher. Report both, or
report one and say which.

Usage:
    python3 body_wordcount.py FILE.tex [FILE.tex ...]
"""
import os
import re
import subprocess
import sys
import tempfile

START = [r"\section{Introduction}", r"\section*{Introduction}", r"\begin{document}"]
END = [r"\section*{Acknowledg", r"\section*{Data Availability}",
       r"\section*{Declaration of Generative AI", r"\bibliography{",
       r"\begin{thebibliography}", r"\section*{References}"]

FLOATS = ("table", "figure", "tabular", "equation", "align", "center",
          "itemize", "enumerate", "verbatim", "lstlisting")


def body_of(text):
    start = -1
    for m in START:
        i = text.find(m)
        if i != -1:
            start = i
            break
    if start == -1:
        start = 0
    ends = [text.find(m, start) for m in END]
    ends = [e for e in ends if e > start]
    return text[start:min(ends)] if ends else text[start:]


def strip(body, keep_floats=False):
    body = re.sub(r"(?m)(?<!\\)%.*$", "", body)
    if not keep_floats:
        for env in FLOATS:
            body = re.sub(r"\\begin\{%s\*?\}.*?\\end\{%s\*?\}" % (env, env), " ",
                          body, flags=re.S)
    body = re.sub(r"\\\[.*?\\\]", " ", body, flags=re.S)
    body = re.sub(r"\$\$.*?\$\$", " ", body, flags=re.S)
    body = re.sub(r"\$[^$]*\$", " ", body)
    body = re.sub(r"\\[a-zA-Z@]+\*?(\[[^\]]*\])?(\{[^{}]*\})?", " ", body)
    body = re.sub(r"[{}~\\]", " ", body)
    return body


def words(s):
    return len(re.findall(r"[A-Za-z][A-Za-z'\-]*", s))


def detex_count(body):
    if not any(os.access(os.path.join(p, "detex"), os.X_OK)
               for p in os.environ.get("PATH", "").split(os.pathsep)):
        return None
    with tempfile.NamedTemporaryFile("w", suffix=".tex", delete=False,
                                     encoding="utf8") as fh:
        fh.write("\\documentclass{article}\\begin{document}\n" + body +
                 "\n\\end{document}\n")
        path = fh.name
    try:
        out = subprocess.run(["detex", "-l", path], capture_output=True,
                             text=True, timeout=120).stdout
        return words(out)
    except Exception:
        return None
    finally:
        os.unlink(path)


def appendix_of(text):
    """Everything from \\appendix up to the bibliography, or '' if there is none."""
    i = text.find("\\appendix")
    if i == -1:
        return ""
    ends = [text.find(m, i) for m in (r"\bibliography{", r"\begin{thebibliography}")]
    ends = [e for e in ends if e > i]
    return text[i:min(ends)] if ends else text[i:]


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    for path in argv[1:]:
        text = open(path, encoding="utf8", errors="replace").read()
        body = body_of(text)
        strict = words(strip(body))
        loose = words(strip(body, keep_floats=True))
        dtx = detex_count(body)
        print(f"{path}")
        print(f"  body words, floats and math excluded : {strict}")
        print(f"  body words, floats included          : {loose}")
        print(f"  detex -l (keeps table cell text)     : {dtx if dtx is not None else 'detex not installed'}")
        app = appendix_of(text)
        if app.strip():
            a_strict = words(strip(app))
            a_loose = words(strip(app, keep_floats=True))
            print(f"  appendices, floats and math excluded : {a_strict}")
            print(f"  appendices, floats included          : {a_loose}")
            print(f"  body + appendices (floats excluded)  : {strict + a_strict}")
            print(f"  body + appendices (floats included)  : {loose + a_loose}")


if __name__ == "__main__":
    main(sys.argv)
