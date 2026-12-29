#!/usr/bin/env python3
"""Export local Markdown sources to Word using native tables and equations.

Skip documents whose manuscript source is absent. The output archive uses
fixed timestamps so the same input files yield deterministic documents.
"""
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile
from xml.sax.saxutils import escape

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
AUTO_ROOT = os.path.dirname(SCRIPT_DIR)
R9_DIR = os.environ.get(
    "MTOR_R10_DIR",
    os.environ.get(
        "MTOR_R9_DIR",
        os.environ.get("MTOR_R8_DIR", os.environ.get("MTOR_R7_DIR", AUTO_ROOT)),
    ),
)
SUB_DIR = os.path.join(R9_DIR, "submission_Human_Genomics")

FIXED_ZIP_DT = (2026, 12, 22, 0, 0, 0)
W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
M_NS = "http://schemas.openxmlformats.org/officeDocument/2006/math"
R_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
XML_NS = "http://www.w3.org/XML/1998/namespace"


def clean_latex_to_unicode(eq: str) -> str:
    s = eq.strip()
    if s.startswith("$$") and s.endswith("$$"):
        s = s[2:-2].strip()
    repl = [
        (r"\qquad", "    "), (r"\quad", "  "), (r"\equiv", "≡"), (r"\Delta", "Δ"),
        (r"\alpha", "α"), (r"\beta", "β"), (r"\gamma", "γ"), (r"\rho", "ρ"),
        (r"\sigma", "σ"), (r"\lambda", "λ"), (r"\chi", "χ"), (r"\sim", "~"),
        (r"\mid", " | "), (r"\ge", "≥"), (r"\le", "≤"), (r"\neq", "≠"),
        (r"\times", "×"), (r"\div", "÷"), (r"\approx", "≈"), (r"\pm", "±"),
        (r"\cdot", "·"), (r"\log", "log"), (r"\exp", "exp"), (r"\in", "∈"),
        (r"\sum", "∑"), (r"\left", ""), (r"\right", ""), (r"\{", "["), (r"\}", "]"),
        (r"\ ", " "), (r"\_", "_"), (r"\$", ""),
    ]
    for old, new in repl:
        s = s.replace(old, new)
    for _ in range(5):
        s = re.sub(r"\\hat\{([^{}]*)\}", r"\1̂", s)
        s = re.sub(r"\\bar\{([^{}]*)\}", r"\1̄", s)
        s = re.sub(r"\\texttt\{([^{}]*)\}", r"\1", s)
        s = re.sub(r"\\text\{([^{}]*)\}", r"\1", s)
        s = re.sub(r"\\mathrm\{([^{}]*)\}", r"\1", s)
    s = s.replace("{", "").replace("}", "").replace("\\", "")
    s = re.sub(r"\s+", " ", s).strip()
    return s


def _mr_xml(txt: str, normal_text: bool = False) -> str:
    if not txt:
        return ""
    nor = "<m:nor/>" if normal_text else ""
    return (
        f"<m:r><m:rPr>{nor}</m:rPr>"
        '<w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/><w:sz w:val="20"/><w:szCs w:val="20"/></w:rPr>'
        f'<m:t xml:space="preserve">{escape(txt)}</m:t></m:r>'
    )


def _strip_braces(tok: str) -> str:
    return tok[1:-1] if tok.startswith("{") and tok.endswith("}") else tok


def latex_to_omml_paragraph(eq_raw: str) -> str:
    s = eq_raw.strip()
    if s.startswith("$$") and s.endswith("$$"):
        s = s[2:-2].strip()
    repl = [
        (r"\qquad", "   "), (r"\quad", "  "), (r"\equiv", "≡"), (r"\Delta", "Δ"),
        (r"\alpha", "α"), (r"\beta", "β"), (r"\gamma", "γ"), (r"\rho", "ρ"),
        (r"\sigma", "σ"), (r"\lambda", "λ"), (r"\chi", "χ"), (r"\sim", "~"),
        (r"\mid", " | "), (r"\ge", "≥"), (r"\le", "≤"), (r"\neq", "≠"),
        (r"\times", "×"), (r"\div", "÷"), (r"\approx", "≈"), (r"\pm", "±"),
        (r"\cdot", "·"), (r"\log", "log"), (r"\exp", "exp"), (r"\in", "∈"),
        (r"\sum", "∑"), (r"\left", ""), (r"\right", ""), (r"\{", "["), (r"\}", "]"),
        (r"\ ", " "), (r"\$", ""),
    ]
    for old, new in repl:
        s = s.replace(old, new)
    for _ in range(5):
        s = re.sub(r"\\hat\{([^{}]*)\}", r"\1̂", s)
        s = re.sub(r"\\bar\{([^{}]*)\}", r"\1̄", s)
        s = re.sub(r"\\texttt\{([^{}]*)\}", r"\1", s)
        s = re.sub(r"\\text\{([^{}]*)\}", r"\1", s)
        s = re.sub(r"\\mathrm\{([^{}]*)\}", r"\1", s)
    US = "\uE000"
    s = s.replace(r"\_", US)

    sub_pat = r"(?:\{[^{}]+\}|[A-Za-z0-9Δαβγρσλχ,]+)"
    sup_pat = r"(?:\{[^{}]+\}|[A-Za-z0-9+\-*/()Δαβγρσλχ]+)"
    base_pat = r"([A-Za-z0-9Δαβγρσλχ̂̄\)\]])"
    token_re = re.compile(
        rf"{base_pat}(?:_({sub_pat})\^({sup_pat})|\^({sup_pat})_({sub_pat})|_({sub_pat})|\^({sup_pat}))"
    )

    pos = 0
    omml_parts = []
    for m in token_re.finditer(s):
        if m.start() > pos:
            chunk = s[pos:m.start()].replace(US, "_").replace("{", "").replace("}", "").replace("\\", "")
            omml_parts.append(_mr_xml(chunk))
        base_txt = m.group(1).replace(US, "_")
        if m.group(2) is not None and m.group(3) is not None:
            sub_txt = _strip_braces(m.group(2)).replace(US, "_").replace("\\", "")
            sup_txt = _strip_braces(m.group(3)).replace(US, "_").replace("\\", "")
            omml_parts.append(
                "<m:sSubSup>"
                f"<m:e>{_mr_xml(base_txt)}</m:e>"
                f"<m:sub>{_mr_xml(sub_txt, normal_text=True)}</m:sub>"
                f"<m:sup>{_mr_xml(sup_txt, normal_text=True)}</m:sup>"
                "</m:sSubSup>"
            )
        elif m.group(4) is not None and m.group(5) is not None:
            sup_txt = _strip_braces(m.group(4)).replace(US, "_").replace("\\", "")
            sub_txt = _strip_braces(m.group(5)).replace(US, "_").replace("\\", "")
            omml_parts.append(
                "<m:sSubSup>"
                f"<m:e>{_mr_xml(base_txt)}</m:e>"
                f"<m:sub>{_mr_xml(sub_txt, normal_text=True)}</m:sub>"
                f"<m:sup>{_mr_xml(sup_txt, normal_text=True)}</m:sup>"
                "</m:sSubSup>"
            )
        elif m.group(6) is not None:
            sub_txt = _strip_braces(m.group(6)).replace(US, "_").replace("\\", "")
            omml_parts.append(
                "<m:sSub>"
                f"<m:e>{_mr_xml(base_txt)}</m:e>"
                f"<m:sub>{_mr_xml(sub_txt, normal_text=True)}</m:sub>"
                "</m:sSub>"
            )
        elif m.group(7) is not None:
            sup_txt = _strip_braces(m.group(7)).replace(US, "_").replace("\\", "")
            omml_parts.append(
                "<m:sSup>"
                f"<m:e>{_mr_xml(base_txt)}</m:e>"
                f"<m:sup>{_mr_xml(sup_txt, normal_text=True)}</m:sup>"
                "</m:sSup>"
            )
        pos = m.end()
    if pos < len(s):
        chunk = s[pos:].replace(US, "_").replace("{", "").replace("}", "").replace("\\", "")
        omml_parts.append(_mr_xml(chunk))

    return (
        "<w:p>"
        '<w:pPr><w:spacing w:before="120" w:after="120" w:line="280" w:lineRule="auto"/><w:jc w:val="center"/></w:pPr>'
        "<m:oMathPara>"
        f"<m:oMath>{''.join(omml_parts)}</m:oMath>"
        "</m:oMathPara>"
        "</w:p>"
    )


def emit_run(content: str, is_zh: bool, bold: bool, italic: bool, mono: bool,
             base_size_half_pt: int, mono_size_half_pt: int, vert_align: str = None) -> str:
    clean = content.replace("`", "").replace(r"\$", "")
    if not clean:
        return ""
    font_ascii = "Times New Roman"
    font_ea = "Songti SC" if is_zh else "Times New Roman"
    rpr = []
    if mono:
        rpr.append('<w:rFonts w:ascii="Menlo" w:hAnsi="Menlo" w:eastAsia="Songti SC" w:cs="Menlo"/>')
        rpr.append(f'<w:sz w:val="{mono_size_half_pt}"/><w:szCs w:val="{mono_size_half_pt}"/>')
    else:
        rpr.append(f'<w:rFonts w:ascii="{font_ascii}" w:hAnsi="{font_ascii}" w:eastAsia="{font_ea}" w:cs="{font_ascii}"/>')
        rpr.append(f'<w:sz w:val="{base_size_half_pt}"/><w:szCs w:val="{base_size_half_pt}"/>')
    if bold:
        rpr.append("<w:b/><w:bCs/>")
    if italic:
        rpr.append("<w:i/><w:iCs/>")
    if vert_align in ("superscript", "subscript"):
        rpr.append(f'<w:vertAlign w:val="{vert_align}"/>')
    return f'<w:r><w:rPr>{"".join(rpr)}</w:rPr><w:t xml:space="preserve">{escape(clean)}</w:t></w:r>'


INLINE_RE_FULL = re.compile(
    r"(?P<code>`[^`]+`)|<sup>(?P<sup>.*?)</sup>|<sub>(?P<sub>.*?)</sub>|\*\*(?P<bold>.+?)\*\*|\*(?P<ital>[^*]+?)\*"
)
INLINE_RE_MONO = re.compile(
    r"<sup>(?P<sup>.*?)</sup>|<sub>(?P<sub>.*?)</sub>|\*\*(?P<bold>.+?)\*\*|\*(?P<ital>[^*]+?)\*"
)


def parse_inline_recursive(text: str, is_zh: bool, bold: bool, italic: bool,
                           base_size: int, mono_size: int, vert_align: str = None,
                           mono: bool = False) -> list:
    if not text:
        return []
    pat = INLINE_RE_MONO if mono else INLINE_RE_FULL
    runs = []
    pos = 0
    for m in pat.finditer(text):
        if m.start() > pos:
            r0 = emit_run(text[pos:m.start()], is_zh, bold, italic, mono, base_size, mono_size, vert_align)
            if r0:
                runs.append(r0)
        if not mono and m.group("code") is not None:
            inner = m.group("code")[1:-1]
            runs.extend(parse_inline_recursive(inner, is_zh, bold, italic, base_size, mono_size, vert_align, True))
        elif m.group("sup") is not None:
            runs.extend(parse_inline_recursive(m.group("sup"), is_zh, bold, italic, base_size, mono_size, "superscript", mono))
        elif m.group("sub") is not None:
            runs.extend(parse_inline_recursive(m.group("sub"), is_zh, bold, italic, base_size, mono_size, "subscript", mono))
        elif m.group("bold") is not None:
            runs.extend(parse_inline_recursive(m.group("bold"), is_zh, True, italic, base_size, mono_size, vert_align, mono))
        elif m.group("ital") is not None:
            runs.extend(parse_inline_recursive(m.group("ital"), is_zh, bold, True, base_size, mono_size, vert_align, mono))
        pos = m.end()
    if pos < len(text):
        r_tail = emit_run(text[pos:], is_zh, bold, italic, mono, base_size, mono_size, vert_align)
        if r_tail:
            runs.append(r_tail)
    return runs


def inline_runs_xml(text: str, is_zh: bool = False, force_bold: bool = False,
                    force_italic: bool = False, base_size_half_pt: int = 22) -> str:
    mono_size = max(15, base_size_half_pt - 2)
    def _conv_inline_math(m):
        inner = m.group(1)
        inner = re.sub(r"\^\{([^{}]+)\}", r"<sup>\1</sup>", inner)
        inner = re.sub(r"_\{([^{}]+)\}", r"<sub>\1</sub>", inner)
        inner = re.sub(r"(?<!\\)\^([A-Za-z0-9+\-−]+)", r"<sup>\1</sup>", inner)
        inner = re.sub(r"(?<=[A-Za-z0-9Δρβ])_([A-Za-z0-9]+)", r"<sub>\1</sub>", inner)
        return clean_latex_to_unicode(inner)
    text = re.sub(r"(?<!\\)\$([^\$]+?)(?<!\\)\$", _conv_inline_math, text)
    text = re.sub(r"(?<=[A-Za-z0-9\)])\^(\{[^{}]+\}|[0-9+\-−n]+)", lambda m: f"<sup>{_strip_braces(m.group(1))}</sup>", text)
    runs = parse_inline_recursive(text, is_zh, force_bold, force_italic, base_size_half_pt, mono_size)
    if not runs:
        return '<w:r><w:t xml:space="preserve"></w:t></w:r>'
    return "".join(runs)


def paragraph_xml(text: str, is_zh: bool = False, style_id: str = None,
                  align: str = None, space_before: int = 0, space_after: int = 120,
                  left_indent: int = 0, force_bold: bool = False, force_italic: bool = False,
                  size_half_pt: int = 22, border_bottom: bool = False, line_spacing: int = 480) -> str:
    ppr = []
    if style_id:
        ppr.append(f'<w:pStyle w:val="{style_id}"/>')
    if border_bottom:
        ppr.append('<w:pBdr><w:bottom w:val="single" w:sz="6" w:space="4" w:color="CCCCCC"/></w:pBdr>')
    ppr.append(f'<w:spacing w:before="{space_before}" w:after="{space_after}" w:line="{line_spacing}" w:lineRule="auto"/>')
    if left_indent > 0:
        ppr.append(f'<w:ind w:left="{left_indent}"/>')
    if align:
        ppr.append(f'<w:jc w:val="{align}"/>')
    runs = inline_runs_xml(text, is_zh=is_zh, force_bold=force_bold,
                           force_italic=force_italic, base_size_half_pt=size_half_pt)
    return f'<w:p><w:pPr>{"".join(ppr)}</w:pPr>{runs}</w:p>'


def split_md_table_row(line: str) -> list:
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|") and not s.endswith(r"\|"):
        s = s[:-1]
    cells, buf, in_code, i = [], [], False, 0
    while i < len(s):
        ch = s[i]
        if ch == "\\" and i + 1 < len(s) and s[i + 1] in ("|", "`"):
            buf.append(s[i + 1])
            i += 2
            continue
        if ch == "`":
            in_code = not in_code
            buf.append(ch)
            i += 1
            continue
        if ch == "|" and not in_code:
            cells.append("".join(buf).strip())
            buf = []
            i += 1
            continue
        buf.append(ch)
        i += 1
    cells.append("".join(buf).strip())
    return cells


def table_xml(header_cells: list, data_rows: list, is_zh: bool = False) -> str:
    ncols = len(header_cells)
    for r_idx, r in enumerate(data_rows):
        assert len(r) == ncols, f"Markdown table row {r_idx + 1} has {len(r)} cols != header {ncols} cols: {r}"

    total_twips = 9360
    col_w = max(800, total_twips // max(1, ncols))
    widths = [col_w] * ncols
    widths[-1] += total_twips - sum(widths)

    tbl_grid = "".join(f'<w:gridCol w:w="{w}"/>' for w in widths)
    tbl_pr = (
        "<w:tblPr>"
        f'<w:tblW w:w="{total_twips}" w:type="dxa"/>'
        '<w:tblLayout w:type="fixed"/>'
        "<w:tblBorders>"
        '<w:top w:val="single" w:sz="6" w:space="0" w:color="666666"/>'
        '<w:left w:val="single" w:sz="4" w:space="0" w:color="999999"/>'
        '<w:bottom w:val="single" w:sz="6" w:space="0" w:color="666666"/>'
        '<w:right w:val="single" w:sz="4" w:space="0" w:color="999999"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="CCCCCC"/>'
        '<w:insideV w:val="single" w:sz="4" w:space="0" w:color="CCCCCC"/>'
        "</w:tblBorders>"
        "<w:tblCellMar>"
        '<w:top w:w="65" w:type="dxa"/><w:left w:w="85" w:type="dxa"/>'
        '<w:bottom w:w="65" w:type="dxa"/><w:right w:w="85" w:type="dxa"/>'
        "</w:tblCellMar>"
        "</w:tblPr>"
    )

    def make_row(cells: list, is_hdr: bool) -> str:
        tr_pr = "<w:trPr><w:tblHeader/><w:cantSplit/></w:trPr>" if is_hdr else "<w:trPr><w:cantSplit/></w:trPr>"
        tcs = []
        for idx, ctext in enumerate(cells):
            shd = '<w:shd w:val="clear" w:color="auto" w:fill="EFEFEF"/>' if is_hdr else ""
            tc_pr = f'<w:tcPr><w:tcW w:w="{widths[idx]}" w:type="dxa"/>{shd}</w:tcPr>'
            p = paragraph_xml(ctext, is_zh=is_zh, space_before=0, space_after=36,
                              force_bold=is_hdr, size_half_pt=17, line_spacing=240)
            tcs.append(f"<w:tc>{tc_pr}{p}</w:tc>")
        return f"<w:tr>{tr_pr}{''.join(tcs)}</w:tr>"

    rows_xml = [make_row(header_cells, True)] + [make_row(r, False) for r in data_rows]
    return f"<w:tbl>{tbl_pr}<w:tblGrid>{tbl_grid}</w:tblGrid>{''.join(rows_xml)}</w:tbl>"


def markdown_to_document_xml(md_text: str, is_zh: bool = False) -> str:
    lines = md_text.splitlines()
    blocks = []
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if not s or s == "---":
            i += 1
            continue
        if s.startswith("# "):
            blocks.append(paragraph_xml(s[2:].strip(), is_zh=is_zh, style_id="Heading1",
                                        space_before=120, space_after=160, force_bold=True, size_half_pt=30))
            i += 1
        elif s.startswith("## "):
            blocks.append(paragraph_xml(s[3:].strip(), is_zh=is_zh, style_id="Heading2",
                                        space_before=240, space_after=100, force_bold=True, size_half_pt=26, border_bottom=True))
            i += 1
        elif s.startswith("### "):
            blocks.append(paragraph_xml(s[4:].strip(), is_zh=is_zh, style_id="Heading3",
                                        space_before=180, space_after=80, force_bold=True, size_half_pt=23))
            i += 1
        elif s.startswith("#### "):
            blocks.append(paragraph_xml(s[5:].strip(), is_zh=is_zh, style_id="Heading3",
                                        space_before=140, space_after=60, force_bold=True, size_half_pt=22))
            i += 1
        elif s.startswith("$$"):
            eq_lines = [s]
            if not s.endswith("$$") or s == "$$":
                i += 1
                while i < len(lines):
                    eq_lines.append(lines[i].strip())
                    if lines[i].strip().endswith("$$"):
                        break
                    i += 1
            blocks.append(latex_to_omml_paragraph(" ".join(eq_lines)))
            i += 1
        elif s.startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s\-:|]+\|$", lines[i + 1].strip()):
            hdr = split_md_table_row(s)
            i += 2
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append(split_md_table_row(lines[i]))
                i += 1
            blocks.append(table_xml(hdr, rows, is_zh=is_zh))
            blocks.append(paragraph_xml("", is_zh=is_zh, space_before=0, space_after=80))
        elif s.startswith("> "):
            blocks.append(paragraph_xml(s[2:].strip(), is_zh=is_zh, left_indent=480, space_before=60, space_after=100, size_half_pt=21))
            i += 1
        elif re.match(r"^\d+\.\s+", s):
            while i < len(lines) and re.match(r"^\d+\.\s+", lines[i].strip()):
                blocks.append(paragraph_xml(lines[i].strip(), is_zh=is_zh, left_indent=360, space_before=20, space_after=80, size_half_pt=22))
                i += 1
        elif s.startswith("* ") or s.startswith("- "):
            while i < len(lines) and (lines[i].strip().startswith("* ") or lines[i].strip().startswith("- ")):
                item = "•  " + lines[i].strip()[2:].strip()
                blocks.append(paragraph_xml(item, is_zh=is_zh, left_indent=360, space_before=20, space_after=80, size_half_pt=22))
                i += 1
        else:
            para = [s]
            i += 1
            while i < len(lines):
                nxt = lines[i].strip()
                if (not nxt or nxt == "---" or nxt.startswith("#") or nxt.startswith("|") or
                        nxt.startswith("$$") or nxt.startswith("> ") or
                        nxt.startswith("* ") or nxt.startswith("- ") or re.match(r"^\d+\.\s+", nxt)):
                    break
                para.append(nxt)
                i += 1
            blocks.append(paragraph_xml(" ".join(para), is_zh=is_zh, space_before=0, space_after=120, size_half_pt=22))

    sect_pr = (
        "<w:sectPr>"
        '<w:footerReference w:type="default" r:id="rId2"/>'
        '<w:pgSz w:w="12240" w:h="15840"/>'
        '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" w:header="720" w:footer="720" w:gutter="0"/>'
        '<w:lnNumType w:countBy="1" w:restart="continuous"/>'
        "</w:sectPr>"
    )
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        f'<w:document xmlns:w="{W_NS}" xmlns:m="{M_NS}" xmlns:r="{R_NS}" xmlns:xml="{XML_NS}">'
        f"<w:body>{''.join(blocks)}{sect_pr}</w:body>"
        "</w:document>"
    )


CONTENT_TYPES_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
  <Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
  <Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/>
</Types>"""

ROOT_RELS_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>"""

DOC_RELS_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" Target="footer1.xml"/>
</Relationships>"""

FOOTER_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:ftr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">
  <w:p>
    <w:pPr><w:jc w:val="center"/></w:pPr>
    <w:r><w:rPr><w:sz w:val="18"/></w:rPr><w:t xml:space="preserve">Page </w:t></w:r>
    <w:r><w:fldChar w:fldCharType="begin"/></w:r>
    <w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>
    <w:r><w:fldChar w:fldCharType="separate"/></w:r>
    <w:r><w:rPr><w:sz w:val="18"/></w:rPr><w:t>1</w:t></w:r>
    <w:r><w:fldChar w:fldCharType="end"/></w:r>
  </w:p>
</w:ftr>"""

STYLES_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">
  <w:style w:type="paragraph" w:default="1" w:styleId="Normal">
    <w:name w:val="Normal"/>
    <w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:eastAsia="Songti SC"/><w:sz w:val="22"/></w:rPr>
  </w:style>
  <w:style w:type="paragraph" w:styleId="Heading1"><w:name w:val="heading 1"/><w:basedOn w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/></w:pPr><w:rPr><w:b/><w:sz w:val="30"/></w:rPr></w:style>
  <w:style w:type="paragraph" w:styleId="Heading2"><w:name w:val="heading 2"/><w:basedOn w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/></w:pPr><w:rPr><w:b/><w:sz w:val="26"/></w:rPr></w:style>
  <w:style w:type="paragraph" w:styleId="Heading3"><w:name w:val="heading 3"/><w:basedOn w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/></w:pPr><w:rPr><w:b/><w:sz w:val="23"/></w:rPr></w:style>
</w:styles>"""


def _write_fixed_zip_member(zf: zipfile.ZipFile, arcname: str, text_content: str) -> None:
    zi = zipfile.ZipInfo(arcname, date_time=FIXED_ZIP_DT)
    zi.compress_type = zipfile.ZIP_DEFLATED
    zi.external_attr = 0o644 << 16
    zf.writestr(zi, text_content.encode("utf-8"))


def count_docx_abstract_words(root: ET.Element) -> int:
    in_abs = False
    words = []
    for p in root.findall(f".//{{{W_NS}}}body/{{{W_NS}}}p"):
        txt = "".join(t.text or "" for t in p.findall(f".//{{{W_NS}}}t")).strip()
        if not txt:
            continue
        pstyle = p.find(f"./{{{W_NS}}}pPr/{{{W_NS}}}pStyle")
        sid = pstyle.attrib.get(f"{{{W_NS}}}val", "") if pstyle is not None else ""
        if sid == "Heading2" and txt.lower() == "abstract":
            in_abs = True
            continue
        if in_abs and sid in ("Heading1", "Heading2"):
            break
        if in_abs:
            cleaned = re.sub(r"^(Background|Results|Conclusions)\s*:?\s*", "", txt, flags=re.I).strip()
            if cleaned:
                words.extend(cleaned.split())
    return len(words)


def write_native_docx(md_path: str, docx_path: str, is_zh: bool = False, expect_omml: bool = False) -> None:
    with open(md_path, "r", encoding="utf-8") as f:
        md_text = f.read()
    doc_xml = markdown_to_document_xml(md_text, is_zh=is_zh)
    with zipfile.ZipFile(docx_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        _write_fixed_zip_member(zf, "[Content_Types].xml", CONTENT_TYPES_XML)
        _write_fixed_zip_member(zf, "_rels/.rels", ROOT_RELS_XML)
        _write_fixed_zip_member(zf, "word/_rels/document.xml.rels", DOC_RELS_XML)
        _write_fixed_zip_member(zf, "word/styles.xml", STYLES_XML)
        _write_fixed_zip_member(zf, "word/footer1.xml", FOOTER_XML)
        _write_fixed_zip_member(zf, "word/document.xml", doc_xml)

    root = ET.fromstring(doc_xml.encode("utf-8"))
    all_w_text = "".join(t.text or "" for t in root.findall(f".//{{{W_NS}}}t"))
    all_m_text = "".join(t.text or "" for t in root.findall(f".//{{{M_NS}}}t"))
    for label, txt in [("w:t", all_w_text), ("m:t", all_m_text)]:
        assert "$$" not in txt, f"Raw $$ found in <{label}> of {docx_path}"
        assert r"\texttt" not in txt, f"Raw \\texttt found in <{label}> of {docx_path}"
        assert "`" not in txt, f"Backtick leaked into <{label}> of {docx_path}"
        assert "\\" not in txt, f"Literal backslash '\\' leaked into <{label}> of {docx_path}: {txt[:200]}"
        assert "^" not in txt, f"Unparsed caret '^' leaked into <{label}> of {docx_path}: {txt[:200]}"
        assert "_{" not in txt, f"Unparsed subscript '_{{...' leaked into <{label}> of {docx_path}"
        assert "$" not in txt, f"Unescaped '$' leaked into <{label}> of {docx_path}"
    assert "<sup>" not in all_w_text and "<sub>" not in all_w_text, f"Raw HTML sup/sub leaked into {docx_path}"

    abs_note = ""
    if not is_zh and expect_omml:
        n_abs_words = count_docx_abstract_words(root)
        assert 150 <= n_abs_words <= 350, f"English DOCX Abstract word count {n_abs_words} exceeds 350-word limit!"
        abs_note = f" | abstract_words={n_abs_words}"

    tbls = root.findall(f".//{{{W_NS}}}tbl")
    tbl_shapes = []
    for tb in tbls:
        trs = tb.findall(f"./{{{W_NS}}}tr")
        col_counts = {len(tr.findall(f"./{{{W_NS}}}tc")) for tr in trs}
        assert len(col_counts) == 1, f"Inconsistent table column counts {col_counts} in {docx_path}"
        tbl_shapes.append((len(trs), next(iter(col_counts))))

    n_omml = len(root.findall(f".//{{{M_NS}}}oMath"))
    n_ssub = len(root.findall(f".//{{{M_NS}}}sSub"))
    n_ssup = len(root.findall(f".//{{{M_NS}}}sSup"))
    n_ssubsup = len(root.findall(f".//{{{M_NS}}}sSubSup"))
    if expect_omml:
        assert n_omml >= 3, f"Expected >=3 OMML <m:oMath> equations in {docx_path}, found {n_omml}"

    if os.path.exists("/usr/bin/textutil"):
        res = subprocess.run(["/usr/bin/textutil", "-convert", "txt", "-stdout", docx_path],
                             capture_output=True, text=True, check=True)
        assert len(res.stdout.strip()) > 200, f"textutil extraction failed for {docx_path}"

    print(
        f"Verified native OOXML DOCX: {os.path.basename(docx_path)} | "
        f"bytes={os.path.getsize(docx_path)}{abs_note} | tables={tbl_shapes} | "
        f"omml={n_omml} (sSub={n_ssub}, sSup={n_ssup}, sSubSup={n_ssubsup}) | backticks=0 | raw_carets=0"
    )


def main() -> int:
    targets = [
        ("Manuscript_Human_Genomics.md", "Manuscript_Human_Genomics.docx", False, True),
        ("Manuscript_Human_Genomics_ZH.md", "Manuscript_Human_Genomics_ZH.docx", True, True),
        ("Cover_Letter_Human_Genomics.md", "Cover_Letter_Human_Genomics.docx", False, False),
    ]
    built = 0
    for md_n, docx_n, is_zh, exp_math in targets:
        mp = os.path.join(SUB_DIR, md_n)
        dp = os.path.join(SUB_DIR, docx_n)
        if not os.path.exists(mp):
            print(f"[SKIP CODE-ONLY MODE] {md_n} not present in {SUB_DIR}; DOCX export requires Markdown prose source.")
            continue
        write_native_docx(mp, dp, is_zh=is_zh, expect_omml=exp_math)
        built += 1
    print(f"DOCX export step completed ({built} of {len(targets)} documents built).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
