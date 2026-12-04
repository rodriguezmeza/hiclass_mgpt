#!/usr/bin/env python3
"""Build the README mirror and Markdown/HTML/PDF manuals from shared sources."""
from __future__ import annotations

import html
import json
from pathlib import Path
import re
import shutil
import subprocess
import textwrap
from urllib.parse import quote, urlparse

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'doc/manual'
VERSION = json.loads((ROOT / 'UPSTREAM_VERSION.json').read_text())['hi_class_version']
DATE = '2026-12-04'
REPO = 'https://github.com/rodriguezmeza/hiclass_mgpt'


def pandoc(text, *args):
    return subprocess.check_output(['pandoc', '--from=gfm', *args], input=text, text=True)


def source_guide():
    quickstart = (ROOT / 'README.md').read_text()
    quickstart = quickstart.replace('# hiclass_mgpt\n', '# hiclass_mgpt user and developer manual\n', 1)
    quickstart = quickstart.replace('## Documentation\n', '## Reading this manual\n', 1)
    extra = (ROOT / 'doc/input/manual_extensions.md').read_text()
    guide = quickstart + '\n' + extra
    # Sources use repository-relative links; the Markdown manual is two levels down.
    def relative(match):
        target = match[1]
        if urlparse(target).scheme or target.startswith('#'):
            return match[0]
        return '](' + '../../' + target + ')'
    return re.sub(r'\]\(([^)]+)\)', relative, guide)


def pdf(guide):
    from reportlab.lib import colors
    from reportlab.lib.enums import TA_LEFT
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.platypus import (BaseDocTemplate, Frame, PageTemplate,
        Paragraph, Spacer, PageBreak, Preformatted, Table, TableStyle, KeepTogether)
    from reportlab.platypus.tableofcontents import TableOfContents

    regular, bold, mono = 'Helvetica', 'Helvetica-Bold', 'Courier'
    choices = [
        (Path('/System/Library/Fonts/Supplemental'),
         ('Arial.ttf', 'Arial Bold.ttf', 'Courier New.ttf')),
        (Path('/usr/share/fonts/truetype/dejavu'),
         ('DejaVuSans.ttf', 'DejaVuSans-Bold.ttf', 'DejaVuSansMono.ttf')),
    ]
    for directory, files in choices:
        if all((directory / f).is_file() for f in files):
            for name, filename in zip(('GuideBody', 'GuideBold', 'GuideCode'), files):
                pdfmetrics.registerFont(TTFont(name, str(directory / filename)))
            regular, bold, mono = 'GuideBody', 'GuideBold', 'GuideCode'
            pdfmetrics.registerFontFamily(regular, normal=regular, bold=bold,
                                         italic=regular, boldItalic=bold)
            break
    width, height = A4
    margin = 19 * mm
    available = width - 2 * margin
    ink, blue = colors.HexColor('#223449'), colors.HexColor('#164d6a')
    styles = {
        'body': ParagraphStyle('Body', fontName=regular, fontSize=9,
            leading=13.2, textColor=ink, spaceAfter=7, splitLongWords=True),
        'h2': ParagraphStyle('Chapter', fontName=bold, fontSize=17,
            leading=21, textColor=blue, spaceBefore=18, spaceAfter=10, keepWithNext=True),
        'h3': ParagraphStyle('Subsection', fontName=bold, fontSize=11.8,
            leading=16, textColor=blue, spaceBefore=12, spaceAfter=7, keepWithNext=True),
        'code': ParagraphStyle('Code', fontName=mono, fontSize=7.1,
            leading=10.2, textColor=ink, backColor=colors.HexColor('#f0f4f7'),
            borderPadding=8, spaceBefore=5, spaceAfter=12),
        'cell': ParagraphStyle('Cell', fontName=regular, fontSize=8,
            leading=11.2, textColor=ink, spaceAfter=0),
        'toc': ParagraphStyle('Contents', fontName=regular, fontSize=8.2,
            leading=11, spaceBefore=2, textColor=ink),
    }

    def inline(items):
        result = []
        for item in items:
            kind, value = item['t'], item.get('c')
            if kind == 'Str': result.append(html.escape(value))
            elif kind in ('Space', 'SoftBreak'): result.append(' ')
            elif kind == 'LineBreak': result.append('<br/>')
            elif kind == 'Code':
                result.append('<font name="%s">%s</font>' % (mono, html.escape(value[1])))
            elif kind in ('Strong', 'Emph', 'Underline', 'Strikeout'):
                content = inline(value)
                result.append('<b>' + content + '</b>' if kind == 'Strong' else content)
            elif kind == 'Link':
                target = value[2][0]
                if not urlparse(target).scheme and not target.startswith('#'):
                    target = REPO + '/blob/main/' + target.removeprefix('../../')
                result.append('<link href="%s" color="#126184">%s</link>' %
                              (html.escape(target, quote=True), inline(value[1])))
            elif kind == 'Span': result.append(inline(value[1]))
            elif kind == 'Quoted': result.append('"' + inline(value[1]) + '"')
            elif kind == 'Math': result.append(html.escape(value[1]))
            elif kind == 'Image': result.append(inline(value[1]))
            elif kind in ('Superscript','Subscript'):
                tag = 'super' if kind == 'Superscript' else 'sub'
                result.append('<%s>%s</%s>' % (tag, inline(value), tag))
            elif kind != 'Note':
                raise ValueError('Unhandled inline: ' + kind)
        return ''.join(result)

    ast = json.loads(pandoc(guide, '--to=json'))['blocks']

    def table_rows(value):
        rows = list(value[3][1])
        for body in value[4]: rows.extend(body[2] + body[3])
        rows.extend(value[5][1])
        return [[Paragraph('<br/>'.join(block_text(b) for b in cell[4]), styles['cell'])
                 for cell in row[1]] for row in rows]

    def block_text(block):
        if block['t'] in ('Para', 'Plain'): return inline(block['c'])
        if block['t'] == 'CodeBlock': return html.escape(block['c'][1])
        if block['t'] in ('BulletList', 'OrderedList'):
            entries = block['c'] if block['t']=='BulletList' else block['c'][1]
            return '<br/>'.join(' - ' + ' '.join(block_text(b) for b in group)
                               for group in entries)
        raise ValueError('Unhandled table block: ' + block['t'])

    def blocks_to_flowables(blocks):
        output = []
        for block in blocks:
            kind, value = block['t'], block.get('c')
            if kind == 'Header':
                level, attrs, content = value
                if level == 1: continue
                p = Paragraph(inline(content), styles['h2' if level == 2 else 'h3'])
                p.guide_heading = (level - 2, re.sub('<[^>]+>', '', inline(content)), attrs[0])
                output.append(p)
            elif kind in ('Para','Plain'):
                output.append(Paragraph(inline(value),styles['body']))
            elif kind == 'CodeBlock':
                lines = []
                for line in value[1].splitlines():
                    lines.extend(textwrap.wrap(line, width=99, replace_whitespace=False,
                        drop_whitespace=False, subsequent_indent='    ') or [''])
                output.append(Preformatted('\n'.join(lines), styles['code']))
            elif kind in ('BulletList','OrderedList'):
                entries = value if kind=='BulletList' else value[1]
                for index, entry in enumerate(entries, 1):
                    prefix = '\u2022' if kind=='BulletList' else str(index)+'.'
                    first = True
                    for sub in entry:
                        if sub['t'] in ('Para','Plain'):
                            output.append(Paragraph(inline(sub['c']), styles['body'],
                                          bulletText=prefix if first else None))
                        else: output.extend(blocks_to_flowables([sub]))
                        first=False
            elif kind == 'Table':
                data = table_rows(value)
                count = len(data[0])
                proportions = [0.34,0.66] if count==2 else [0.32,0.29,0.39] if count==3 else [1/count]*count
                table = Table(data, colWidths=[available*p for p in proportions],
                              repeatRows=1, hAlign='LEFT')
                table.setStyle(TableStyle([
                    ('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e6eef4')),
                    ('VALIGN',(0,0),(-1,-1),'TOP'),
                    ('GRID',(0,0),(-1,-1),.35,colors.HexColor('#cbd5e1')),
                    ('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),
                    ('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),6),
                ]))
                output.extend((table,Spacer(1,10)))
            elif kind == 'BlockQuote': output.extend(blocks_to_flowables(value))
            elif kind == 'HorizontalRule': output.append(Spacer(1,12))
            elif kind == 'Div': output.extend(blocks_to_flowables(value[1]))
            elif kind not in ('RawBlock','Null'):
                raise ValueError('Unhandled block: '+kind)
        return output

    class ManualDoc(BaseDocTemplate):
        def afterFlowable(self, flowable):
            if hasattr(flowable, 'guide_heading'):
                level, text, anchor = flowable.guide_heading
                self.canv.bookmarkPage(anchor)
                self.canv.addOutlineEntry(text,anchor,level=level,closed=False)
                self.notify('TOCEntry',(level,text,self.page,anchor))

    def page_frame(canvas, doc):
        canvas.saveState()
        canvas.setStrokeColor(colors.HexColor('#d6e0e8'))
        canvas.line(margin,height-15*mm,width-margin,height-15*mm)
        canvas.setFont(regular,7.3)
        canvas.setFillColor(blue)
        canvas.drawString(margin,height-12*mm,'hiclass_mgpt | hi_class '+VERSION)
        canvas.setFillColor(colors.HexColor('#64748b'))
        canvas.drawString(margin,11*mm,'User and developer manual | '+DATE)
        canvas.drawRightString(width-margin,11*mm,str(doc.page))
        canvas.restoreState()

    document = ManualDoc(str(OUT/'CLASS_MANUAL.pdf'), pagesize=A4,
        leftMargin=margin,rightMargin=margin,topMargin=23*mm,bottomMargin=20*mm,
        title='hiclass_mgpt user and developer manual', author='hiclass_mgpt contributors')
    document.addPageTemplates(PageTemplate(id='manual',frames=[Frame(margin,20*mm,
        available,height-43*mm,leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)],
        onPage=page_frame))
    title_style=ParagraphStyle('Title',fontName=bold,fontSize=31,leading=39,textColor=blue)
    subtitle_style=ParagraphStyle('Subtitle',fontName=regular,fontSize=15,leading=23,textColor=ink)
    toc=TableOfContents()
    toc.levelStyles=[styles['toc'],ParagraphStyle('ContentsSub',parent=styles['toc'],
                                               leftIndent=12,fontSize=7.8,leading=10.5)]
    story=[Spacer(1,28*mm),Paragraph('hiclass_mgpt',title_style),Spacer(1,8*mm),
        Paragraph('User and developer manual',subtitle_style),Spacer(1,5*mm),
        Paragraph('hi_class '+VERSION+' / CLASS 3.4.0',subtitle_style),
        Spacer(1,12*mm),Paragraph('MGPT and fkPT modified-gravity spectra<br/>'
            'Symmetron and SymmetronFull<br/>CLPT and Gaussian streaming',styles['body']),
        Spacer(1,10*mm),Paragraph('Migration documentation | '+DATE,styles['body']),
        Spacer(1,8*mm),Paragraph('Sources, examples, native/Python interfaces, units, '
            'normalization, redshift handling and reproducible validation.',styles['body']),
        PageBreak(),Paragraph('Contents',styles['h2']),toc,PageBreak()]
    story.extend(blocks_to_flowables(ast))
    document.multiBuild(story)


def main():
    if not shutil.which('pandoc'):
        raise SystemExit('Install Pandoc before building the documentation.')
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'html').mkdir(exist_ok=True)
    readme=(ROOT/'README.md').read_text()
    (ROOT/'README.rst').write_text(pandoc(readme,'--to=rst','--wrap=auto','--columns=88'))
    guide=source_guide()
    (OUT/'USER_GUIDE.md').write_text(guide)
    css=(ROOT/'doc/manual.css').read_text()
    rendered=pandoc(guide,'--to=html5','--standalone','--toc','--toc-depth=3',
                    '--metadata=title:hiclass_mgpt user and developer manual')
    # The HTML index is one additional level below the Markdown guide.
    rendered=rendered.replace('href="../../','href="../../../')
    rendered=rendered.replace('</head>','<style>\n'+css+'\n</style>\n</head>')
    (OUT/'html/index.html').write_text(rendered)
    pdf(guide)
    print('Built README.rst and Markdown, HTML, PDF manuals for hi_class '+VERSION)


if __name__=='__main__':
    main()
