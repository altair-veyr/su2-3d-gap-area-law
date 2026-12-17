#!/usr/bin/env python3
"""Privacy pass for assemble.sh (run on the freshly copied tree). Usage: privacy.py DEST
Replaces local paths, the workstation name and prompt/session references in text files, turns links to folders that are not
included into plain text, and applies the few path fix-ups needed so that scripts run from any checkout location.
Files whose SHA-256 is printed in the paper (Appendix C) are never modified."""
import os, re, sys
dest = os.path.abspath(sys.argv[1])
PROTECTED = {l.split()[1] for l in """
x band-grid/cells-final.log
x band-grid/assemble-grid.log
x band-grid-2/cells-final.log
x band-grid-2/points-final.log
x band-grid-2/ff-opus-replay.log
x review-band-grid-2-full/rebuild_all.out
x complete-theory/out/lemma_v.txt
x complete-theory/lemma_v.py
x review-lemmaV-gpt/recompute.py
x review-lemmaV-gpt/recompute.out
x review-lemmaV/rlv_check.py
x review-lemmaV/out/rlv_check.txt
x review-sa-bh/bh_constants.py
x review-sa-bh/bh_constants.out""".strip().splitlines()}
H, B, P, S = "hom" + "e", "Bosgam" + "e", "prompt" + "s", "sessio" + "n"
subs = [
    (re.compile(r"/tmp/claude-[0-9]+/[^\s`'\"]*"), "a scratch directory"),
    (re.compile(r"/" + H + r"/[a-z]+/(?:vega/)?(?:gap_haldene|mass_gap_YM)/?"), "<project root>/"),
    (re.compile(r"~/gap_haldene/?"), "<project root>/"),
    (re.compile(r"`" + P + r"/[^`]*`"), "(task brief omitted)"),
    (re.compile(P + r"/[A-Za-z0-9_.-]+\.md"), "(task brief omitted)"),
    (re.compile(r"\bSul " + B), "Sulla workstation"), (re.compile(r"\bsul " + B), "sulla workstation"),
    (re.compile(r"\bdel " + B), "della workstation"), (re.compile(r"\bal " + B), "alla workstation"),
    (re.compile(r"\bnel " + B), "nella workstation"), (re.compile(r"\bdal " + B), "dalla workstation"),
    (re.compile(r"\bIl " + B), "La workstation"), (re.compile(r"\bil " + B), "la workstation"),
    (re.compile(B), "workstation"),
    (re.compile(B.lower()), "workstation"), (re.compile(r"\b(?:" + "aibo" + "s|" + "ly" + "ra)\\b"), "workstation"),   # lower-case host names (v1.2)
    (re.compile(r"in questa " + S), "in questo lavoro"), (re.compile(r"in this " + S), "in this work"),
]
TEXT = {".md", ".py", ".sh", ".tex", ".bib", ".txt", ".log", ".out", ".time", ".toml", ".lean", ".cff", ".json", ".cpp", ""}
changed = []
for root, dirs, files in os.walk(dest):
    dirs[:] = [d for d in dirs if d not in (".git", ".venv")]
    for f in files:
        p = os.path.join(root, f); rel = os.path.relpath(p, dest)
        if rel in PROTECTED or rel in ("privacy.py", "assemble.sh") or os.path.splitext(f)[1] not in TEXT or os.path.islink(p): continue
        try: t = open(p, encoding="utf-8").read()
        except UnicodeDecodeError: continue
        n = t
        for rx, rep in subs: n = rx.sub(rep, n)
        # links to folders/files that are not included -> plain text   [text](relative/target) -> text
        if f.endswith(".md"):
            def fix(m):
                tgt = m.group(2).split("#")[0]
                if not tgt or re.match(r"[a-z]+:", tgt) or os.path.exists(os.path.normpath(os.path.join(root, tgt))): return m.group(0)
                return m.group(1)
            n = re.sub(r"(?<!!)\[([^\]]*)\]\(([^)\s]+)\)", fix, n)
        if n != t:
            open(p, "w", encoding="utf-8").write(n); changed.append(rel)
# Fix-ups: scripts that hard-coded absolute paths or the pre-correction folder names.
def edit(rel, pairs):
    p = os.path.join(dest, rel)
    if not os.path.exists(p): return
    t = open(p, encoding="utf-8").read()
    for a, b in pairs:
        if a not in t: print("fixup: pattern not found in", rel, ":", a[:50])
        t = t.replace(a, b)
    open(p, "w", encoding="utf-8").write(t)
HERE = 'os.path.dirname(os.path.abspath(__file__))'
edit("area-law-band-opus/bh_chain.py", [("import re, sys\n", "import os, re, sys\n"),
     ('ROOT = "<project root>/"', 'ROOT = os.path.join(' + HERE + ', "..") + "/"'),
     ('ROOT + "full-band/out/cells_n2.log"', 'ROOT + "full-band-corrected/out/cells_n2.log"'),
     ('ROOT + "full-band/out/cells_ff.log"', 'ROOT + "full-band-corrected/out/cells_ff.log"')])
edit("area-law-band-opus/threshold.py", [("import sys; sys.path.insert(0, '.')", "import os, sys; sys.path.insert(0, '.')"),
     ('"<project root>/area-law-band-opus/bh_chain.py"', 'os.path.join(' + HERE + ', "bh_chain.py")')])
edit("full-band-corrected/bh_chain.py", [('ROOT = "<project root>/"', 'ROOT = os.path.join(' + HERE + ', "..") + "/"'),
     ("import re, sys\n", "import re, sys\n")])
edit("area-law-band/check.py", [('"full-band/out/', '"full-band-corrected/out/'), ('"paper-2026/paper.tex"', '"paper/paper.tex"')])
# Version 1.2: the paper source of version 3 is in paper/ (not paper-2026-v3/); the archived second copy of the n0 = 2 cell log
# (private folder review-paper-v3/, not included) is replaced by the referee's re-run kept in review-sigma-small-beta/cells_n2.txt.
edit("review-note-flux/check.py", [('"paper-2026-v3/paper.tex"', '"paper/paper.tex"')])
edit("review-sigma-small-beta/check.py", [("'review-paper-v3/cells_n2.log'", "'review-sigma-small-beta/cells_n2.txt'")])
for rel in ("review-fluxfree/z2_lemmas.py", "review-fluxfree/ff_tight.py"):
    p = os.path.join(dest, rel)
    if os.path.exists(p):
        t = open(p).read()
        t = re.sub(r'sys\.path\.insert\(0, "(?:<project root>/)[^"]*"\)', 'sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/..")', t, count=1)
        if "import os" not in t: t = "import os\n" + t if not t.startswith('"""') else t.replace("import sys", "import os, sys", 1)
        open(p, "w").write(t)
print("privacy.py: %d files changed" % len(changed))
