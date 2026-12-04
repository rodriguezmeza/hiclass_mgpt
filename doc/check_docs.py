#!/usr/bin/env python3
"""Check generated documentation, local links, example syntax and PDF content."""
from pathlib import Path
import ast
import json
import re
import subprocess
from urllib.parse import unquote, urlparse

ROOT = Path(__file__).resolve().parents[1]
version = json.loads((ROOT/'UPSTREAM_VERSION.json').read_text())['hi_class_version']
paths = [ROOT/'README.md',ROOT/'doc/manual/USER_GUIDE.md',ROOT/'mgpt/clpt/README.md']
errors=[]
for path in paths:
    text=path.read_text()
    for target in re.findall(r'\]\(([^)]+)\)',text):
        url=urlparse(target)
        if url.scheme or not url.path:continue
        candidate=(path.parent/unquote(url.path)).resolve()
        if not candidate.exists():errors.append(f'{path.relative_to(ROOT)}: missing {target}')
    for number,code in enumerate(re.findall(r'```python\n(.*?)```',text,re.S),1):
        try:ast.parse(code)
        except SyntaxError as e:errors.append(f'{path.name}: Python example {number}: {e}')
readme=(ROOT/'README.md').read_text()
expected=subprocess.check_output(['pandoc','--from=gfm','--to=rst','--wrap=auto','--columns=88'],input=readme,text=True)
if (ROOT/'README.rst').read_text()!=expected:errors.append('README.rst is stale; rebuild docs.')
html=(ROOT/'doc/manual/html/index.html').read_text()
for target in re.findall(r'href="([^"]+)"',html):
    url=urlparse(target)
    if url.scheme or not url.path:continue
    if not (ROOT/'doc/manual/html'/unquote(url.path)).resolve().exists():
        errors.append('HTML: missing '+target)
from pypdf import PdfReader
reader=PdfReader(ROOT/'doc/manual/CLASS_MANUAL.pdf')
text='\n'.join(p.extract_text() or '' for p in reader.pages)
for phrase in (version,'pk_mgpt','rescalePS','SymmetronFull','struct_cleanup',
               'fourier','harmonic','16383','53 passing tests'):
    if phrase not in text:errors.append('PDF missing '+phrase)
if len(reader.pages)<5:errors.append('PDF appears incomplete.')
if not reader.outline:errors.append('PDF outline is missing.')
if errors:raise SystemExit('\n'.join(errors))
print(f'Documentation checks passed: links, Python syntax, README mirror, {len(reader.pages)}-page PDF and outline.')
