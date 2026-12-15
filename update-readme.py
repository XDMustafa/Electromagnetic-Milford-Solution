#!/usr/bin/env python3
"""Update the progress section of README.md from Notebook/problems/chNN/pNN.tex."""

import re
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parent
PROBLEMS = ROOT / "Notebook" / "problems"
README = ROOT / "README.md"
SVG = ROOT / "assets" / "progress.svg"

# (chapter, title, number of problems in the book). Use 0 to hide a chapter for now.
CHAPTERS = [
    (1, "Vector Analysis", 0),
    (2, "Electrostatics", 28),
    (3, "Solution of Electrostatic Problems", 0),
    (4, "The Electrostatic Field in Dielectric Media", 0),
    (5, "Microscopic Theory of Dielectrics", 0),
    (6, "Electrostatic Energy", 0),
    (7, "Electric Current", 0),
    (8, "The Magnetic Field of Steady Currents", 0),
    (9, "Magnetic Properties of Matter", 0),
]

PROBLEM_RE = re.compile(r"\\begin\{problem\}\{(\d+)\.(\d+)\}")
SOLUTION_RE = re.compile(r"\\begin\{solution\}(.*?)\\end\{solution\}", re. S)
NUMERICS_RE = re.compile(r"\\begin\{numerics\}")
START, END = "<!-- PROGRESS:START -->", "<!-- PROGRESS:END -->"


def strip_comments(text: str) -> str:
    """Remove LaTeX comments but keep \\%."""
    return re.sub(r"(?<!\\)%.*", "", text)


def scan() -> tuple[set, set]:
    solved, numeric = set(), set()
    for f in PROBLEMS.glob("ch*/p*.tex"):
        text = strip_comments(f.read_text(encoding="utf-8"))
        m = PROBLEM_RE.search(text)
        if not m:
            continue
        key = (int(m[1]), int(m[2]))
        sol = SOLUTION_RE.search(text)
        if sol and sol.group(1).strip():
            solved.add(key)
        if NUMERICS_RE.search(text):
            numeric.add(key)
    return solved, numeric


def bar(done: int, total: int, width: int = 40) -> tuple[str, str]:
    """Rich-style bar: filled part and empty part, with a half cell for precision."""
    if not total:
        return "", "━" * width
    full, half = divmod(round(2 * width * done / total), 2)
    return "━" * full + ("╸" if half else ""), "━" * (width - full - half)


def render_svg(rows: list) -> None:
    char, line = 7.8, 24
    label_w = max(len(r[0]) for r in rows) + 2
    width = int(char * (label_w + 6 + 40 + 18)) + 32
    height = line * len(rows) + 20
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        "<style>"
        "text{font:13px ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;fill:#57606a;white-space:pre}"
        ".b{font-weight:600;fill:#24292f}"
        ".done{fill:#f92672}.full{fill:#729c1f}.back{fill:#d0d7de}"
        "@media (prefers-color-scheme:dark){text{fill:#8b949e}.b{fill:#e6edf3}.back{fill:#3a3f45}}"
        "</style>",
    ]
    for i, (label, done, total, sims, bold) in enumerate(rows):
        y = 24 + i * line
        pct = f"{done / total:4.0%}" if total else "   -"
        filled, empty = bar(done, total)
        color = "full" if total and done == total else "done"
        cls = ' class="b"' if bold else ""
        extra = f"  · {sims} sim" if sims else ""
        out.append(
            f'<text x="16" y="{y}" xml:space="preserve"{cls}>{escape(label.ljust(label_w))}{pct}  '
            f'<tspan class="{color}">{filled}</tspan><tspan class="back">{empty}</tspan>'
            f"  {done:>2}/{total:<2}{extra}</text>"
        )
    out.append("</svg>")
    SVG.parent.mkdir(exist_ok=True)
    SVG.write_text("\n".join(out), encoding="utf-8")


def build_section() -> str:
    solved, numeric = scan()
    rows, t_done, t_all, t_sim = [], 0, 0, 0
    for ch, title, n in CHAPTERS:
        if n <= 0:
            continue
        done = sum(1 for c, p in solved if c == ch and p <= n)
        sims = sum(1 for c, p in numeric if c == ch and p <= n)
        rows.append((f"{ch:>2}  {title}", done, n, sims, False))
        t_done, t_all, t_sim = t_done + done, t_all + n, t_sim + sims
    rows.append(("    Overall", t_done, t_all, t_sim, True))
    render_svg(rows)
    return (
        f"{START}\n"
        f'<p><img src="assets/progress.svg" alt="Progress: {t_done} of {t_all} problems solved"></p>\n\n'
        f"**{t_done} / {t_all} problems solved · {t_sim} with numerical checks**\n"
        f"{END}"
    )


def main() -> None:
    text = README.read_text(encoding="utf-8")
    if START not in text or END not in text:
        raise SystemExit("README.md needs the PROGRESS:START and PROGRESS:END markers.")
    pattern = re.compile(re.escape(START) + r".*?" + re.escape(END), re.S)
    README.write_text(pattern.sub(lambda _: build_section(), text, count=1), encoding="utf-8")
    print(f"README.md and {SVG.relative_to(ROOT)} updated")


if __name__ == "__main__":
    main()
