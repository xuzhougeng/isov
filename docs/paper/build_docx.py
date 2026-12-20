"""把 manuscript.md 转成 manuscript.docx。{{...}} 是待补内容，用黄色标出。

用法：python docs/paper/build_docx.py    需要 python-docx
"""
import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_COLOR_INDEX, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

here = Path(__file__).parent
doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21), Cm(29.7)
sec.left_margin = sec.right_margin = Cm(2.5); sec.top_margin = sec.bottom_margin = Cm(2.3)


def style(name, size, before, after, bold=False, keep=False, spacing=1.0):
    s = doc.styles[name]
    s.font.name, s.font.size, s.font.bold, s.font.italic = "Times New Roman", Pt(size), bold, False
    s.font.color.rgb = RGBColor(0, 0, 0)
    fonts = s.element.get_or_add_rPr().get_or_add_rFonts()
    for k in list(fonts.attrib):
        if "Theme" in k: del fonts.attrib[k]
    for k in ("w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"): fonts.set(qn(k), "Times New Roman")
    f = s.paragraph_format
    f.space_before, f.space_after, f.keep_with_next = Pt(before), Pt(after), keep
    f.line_spacing_rule, f.line_spacing = WD_LINE_SPACING.MULTIPLE, spacing


style("Normal", 11, 0, 8, spacing=1.5)
style("Title", 17, 0, 12, bold=True, spacing=1.1)
style("Heading 1", 14, 18, 6, bold=True, keep=True)
style("Heading 2", 12, 12, 4, bold=True, keep=True)
style("Caption", 9.5, 4, 14, spacing=1.15)
doc.styles.add_style("Bibliography", 1).base_style = doc.styles["Normal"]
style("Bibliography", 9.5, 0, 2, spacing=1.1)
border = doc.styles["Title"].element.pPr.find(qn("w:pBdr"))
if border is not None: doc.styles["Title"].element.pPr.remove(border)

TOKEN = re.compile(r"(\{\{.+?\}\}|\*\*.+?\*\*|\*.+?\*|`.+?`|https://\S+)")


def link(par, url):
    h = OxmlElement("w:hyperlink")
    h.set(qn("r:id"), doc.part.relate_to(url, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink", is_external=True))
    run = par.add_run(url); run.font.color.rgb = RGBColor(0x1F, 0x5F, 0xBF)
    if par.style.name == "Bibliography": run.font.size = Pt(9.5)
    h.append(run._r); par._p.append(h)


def write(par, text):
    for t in TOKEN.split(text):
        if not t: continue
        if t.startswith("{{"): par.add_run("[" + t[2:-2] + "]").font.highlight_color = WD_COLOR_INDEX.YELLOW
        elif t.startswith("**"): par.add_run(t[2:-2]).bold = True
        elif t.startswith("*"): par.add_run(t[1:-1]).italic = True
        elif t.startswith("`"): par.add_run(t[1:-1]).font.name = "Courier New"
        elif t.startswith("https://"): link(par, t)
        else: par.add_run(t)
    return par


def edge(cell, **sides):
    b = OxmlElement("w:tcBorders")
    for k in ("top", "bottom"):
        if k in sides:
            e = OxmlElement(f"w:{k}"); e.set(qn("w:val"), "single"); e.set(qn("w:sz"), str(sides[k])); e.set(qn("w:color"), "000000"); b.append(e)
    cell._tc.get_or_add_tcPr().append(b)


def table(lines):
    rows = [[c.strip() for c in l.strip("|").split("|")] for l in lines if not set(l) <= set("|-: ")]
    widths = [Cm(w) for w in (4.6, 2.2, 2.3, 1.7, 5.2)]
    t = doc.add_table(len(rows), len(rows[0])); t.autofit = False
    for column, w in zip(t.columns, widths): column.width = w
    for i, row in enumerate(rows):
        for j, text in enumerate(row):
            c = t.cell(i, j); c.width = widths[j]
            p = write(c.paragraphs[0], text); p.paragraph_format.space_after = Pt(3); p.paragraph_format.space_before = Pt(3); p.paragraph_format.line_spacing = 1.0
            p.paragraph_format.keep_with_next = i < len(rows) - 1
            for r in p.runs: r.font.size = Pt(9.5); r.bold = i == 0
            if 0 < j < 4: p.alignment = 2
            if i == 0: edge(c, top=8, bottom=4)
            if i == len(rows) - 1: edge(c, bottom=8)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)


blocks = [b for b in (here / "manuscript.md").read_text(encoding="utf-8").split("\n\n") if b.strip()]
for b in blocks:
    b = b.strip()
    if b.startswith("# "): write(doc.add_paragraph(style="Title"), b[2:]); doc.core_properties.title = b[2:]
    elif b.startswith("## "): write(doc.add_paragraph(style="Heading 1"), b[3:])
    elif b.startswith("### "): write(doc.add_paragraph(style="Heading 2"), b[4:])
    elif b.startswith("!["):
        p = doc.add_paragraph(); p.paragraph_format.keep_with_next = True; p.paragraph_format.space_after = Pt(2); p.paragraph_format.line_spacing = 1.0
        pic = p.add_run().add_picture(str(here / re.search(r"\((.+?)\)", b)[1]), width=Cm(16))
        pic._inline.docPr.set("descr", re.search(r"\[(.+?)\]", b)[1])
    elif b.startswith("|"): table(b.split("\n"))
    elif re.match(r"\*\*(Figure|Table) \d", b):
        p = write(doc.add_paragraph(style="Caption"), b); p.paragraph_format.keep_with_next = b.startswith("**Table")
    elif re.match(r"1\. ", b):
        for l in b.split("\n"):
            p = write(doc.add_paragraph(style="Bibliography"), l.replace(". ", ".\t", 1)); p.paragraph_format.left_indent = Cm(0.9); p.paragraph_format.first_line_indent = Cm(-0.9)
            p.paragraph_format.tab_stops.add_tab_stop(Cm(0.9))
    else: write(doc.add_paragraph(), b)

# 页码
p = sec.footer.paragraphs[0]; p.alignment = 1
for kind, text in (("begin", None), (None, "PAGE"), ("end", None)):
    r = p.add_run()._r
    e = OxmlElement("w:fldChar" if kind else "w:instrText")
    if kind: e.set(qn("w:fldCharType"), kind)
    else: e.text = text
    r.append(e)
# 行号，方便审稿。
n = OxmlElement("w:lnNumType"); n.set(qn("w:countBy"), "5"); n.set(qn("w:restart"), "continuous")
sec._sectPr.find(qn("w:cols")).addprevious(n)
doc.settings.element.find(qn("w:zoom")).set(qn("w:percent"), "100")
doc.save(here / "manuscript.docx")
