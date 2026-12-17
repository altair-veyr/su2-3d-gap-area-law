"""Rebuild in a temporary directory within this review and inspect the supplied PDF."""
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
source = here.parent / 'paper-new-2026'


def run(args, cwd=here, env=None):
    completed = subprocess.run(args, cwd=cwd, env=env, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if completed.returncode:
        raise RuntimeError(completed.stdout)
    return completed.stdout


env = dict(os.environ, TEXINPUTS=str(source) + ':', BIBINPUTS=str(source) + ':')
with TemporaryDirectory(dir=here) as build:
    latex = ['pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'paper.tex']
    run(latex, build, env)
    run(['bibtex', 'paper'], build, env)
    run(latex, build, env)
    log = run(latex, build, env)
    for line in log.splitlines():
        if re.search(r'Warning|Overfull|Underfull|Output written', line):
            print(line)
    fresh = run(['pdftotext', '-layout', str(Path(build) / 'paper.pdf'), '-'])
    supplied = run(['pdftotext', '-layout', str(source / 'paper.pdf'), '-'])
    print(f'Supplied PDF pages: {supplied.count(chr(12))}')
    print(f'Identical extracted text and pagination: {fresh == supplied}')
    print(f'Unresolved reference markers: {supplied.count("??")}')
    for line in supplied.splitlines():
        if 'operated by Ospina' in line:
            print(line.strip())
