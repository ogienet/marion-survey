# page layout of the paper: letter size, readable text, tables that keep one line per row
import sys,re; from docx import Document; from docx.shared import Pt,Inches,RGBColor,Emu; from docx.enum.text import WD_ALIGN_PARAGRAPH; from docx.enum.table import WD_TABLE_ALIGNMENT; from docx.oxml.ns import qn; from docx.oxml import OxmlElement
src,dst,FOOT,TITLE=sys.argv[1:5]; d=Document(src); W=7.0
for s in d.sections: s.page_width=Inches(8.5); s.page_height=Inches(11); s.left_margin=s.right_margin=Inches(.75); s.top_margin=Inches(.8); s.bottom_margin=Inches(.8)
def font(st,name,size,bold=None,color=None):
    f=st.font; f.name=name; f.size=Pt(size); rp=st.element.get_or_add_rPr(); rf=rp.find(qn('w:rFonts'))
    if rf is None: rf=OxmlElement('w:rFonts'); rp.append(rf)
    for a in ('w:ascii','w:hAnsi','w:cs','w:eastAsia'): rf.set(qn(a),name)
    for a in ('w:asciiTheme','w:hAnsiTheme','w:cstheme','w:eastAsiaTheme'):
        if rf.get(qn(a)) is not None: del rf.attrib[qn(a)]
    if bold is not None: f.bold=bold
    if color is not None: f.color.rgb=RGBColor(*color)
ST={s.name:s for s in d.styles}; names=set(ST)
for n in ('Normal','Body Text','First Paragraph','Compact'):
    if n in names: font(ST[n],'Times New Roman',11); pf=ST[n].paragraph_format; pf.space_before=Pt(0); pf.space_after=Pt(6 if n!='Compact' else 3); pf.line_spacing=1.08
for n,z in (('Heading 1',19),('Heading 2',13.5),('Title',19)):
    if n in names: font(ST[n],'Arial',z,True,(0x1F,0x1F,0x1F)); pf=ST[n].paragraph_format; pf.space_before=Pt(0 if n!='Heading 2' else 14); pf.space_after=Pt(6); pf.keep_with_next=True
if 'Hyperlink' in names: ST['Hyperlink'].font.color.rgb=RGBColor(0x1F,0x4E,0x79)
def border(tc,**k):
    p=tc.get_or_add_tcPr(); b=p.find(qn('w:tcBorders'))
    if b is None: b=OxmlElement('w:tcBorders'); p.append(b)
    for e,(sz,c) in k.items(): x=OxmlElement('w:'+e); x.set(qn('w:val'),'single'); x.set(qn('w:sz'),str(sz)); x.set(qn('w:space'),'0'); x.set(qn('w:color'),c); b.append(x)
for t in d.tables:
    nc=len(t.columns); nr=len(t.rows); rows=[[c.text for c in r.cells] for r in t.rows]; size=7 if nc>=12 else 8 if nc>=8 else 9; cw=.0079*size  # inches per character at this size
    L=[max(len(r[j]) for r in rows[1:]) for j in range(nc)]; H=[max(len(w) for w in rows[0][j].split() or ['']) for j in range(nc)]; pad=.13 if nc<12 else .085; want=[max(l,h+.6)*(cw if nc<12 else .0074*size)+pad for l,h in zip(L,H)]
    if sum(want)>W:   # long text columns share what the short ones leave
        short=[w if w<1.35 else 0 for w in want]; rest=W-sum(short); lg=sum(w for w in want if w>=1.35); want=[s if s else rest*w/lg for s,w in zip(short,want)] if lg and rest>1 else [w*W/sum(want) for w in want]
    t.autofit=False; t.alignment=WD_TABLE_ALIGNMENT.CENTER; pr=t._tbl.tblPr
    for tag in ('w:tblW','w:tblLayout','w:tblCellMar'):
        for x in pr.findall(qn(tag)): pr.remove(x)
    x=OxmlElement('w:tblW'); x.set(qn('w:w'),str(int(sum(want)*1440))); x.set(qn('w:type'),'dxa'); pr.append(x); x=OxmlElement('w:tblLayout'); x.set(qn('w:type'),'fixed'); pr.append(x)
    m=OxmlElement('w:tblCellMar')
    for e,v in (('top',18),('left',55 if nc<12 else 35),('bottom',18),('right',40 if nc<12 else 20)): y=OxmlElement('w:'+e); y.set(qn('w:w'),str(v)); y.set(qn('w:type'),'dxa'); m.append(y)
    pr.append(m); grid=t._tbl.tblGrid
    for g,w in zip(grid.findall(qn('w:gridCol')),want): g.set(qn('w:w'),str(int(w*1440)))
    for i,r in enumerate(t.rows):
        trp=r._tr.get_or_add_trPr(); q=OxmlElement('w:cantSplit'); trp.append(q)
        if i==0 and trp.find(qn('w:tblHeader')) is None: trp.append(OxmlElement('w:tblHeader'))
        for j,c in enumerate(r.cells):
            c.width=Inches(want[j]); tcp=c._tc.get_or_add_tcPr()
            for p in c.paragraphs:
                p.paragraph_format.space_after=Pt(0); p.paragraph_format.space_before=Pt(0); p.paragraph_format.line_spacing=1.0
                if nr<=18 and i<nr-1: p.paragraph_format.keep_with_next=True   # short tables stay on one page
                for u in p.runs: u.font.size=Pt(size); u.font.name='Arial'; u._r.get_or_add_rPr().get_or_add_rFonts().set(qn('w:hAnsi'),'Arial'); u.bold=True if i==0 else u.bold
                for h in p._p.findall(qn('w:hyperlink')):
                    for u in h.findall(qn('w:r')):
                        rp=u.get_or_add_rPr(); z=OxmlElement('w:sz'); z.set(qn('w:val'),str(int(size*2))); rp.append(z); rp.get_or_add_rFonts().set(qn('w:ascii'),'Arial'); rp.get_or_add_rFonts().set(qn('w:hAnsi'),'Arial')
            if i==0: border(c._tc,top=(8,'444444'),bottom=(6,'444444'))
            elif i==nr-1: border(c._tc,bottom=(8,'444444'))
            else: border(c._tc,bottom=(2,'D9D9D9'))
B=d.element.body; kids=list(B)
for k,p in enumerate(d.paragraphs):
    tx=p.text; pic=p._p.findall('.//'+qn('w:drawing'))
    if re.match(r'Table \d+\.',tx): p.paragraph_format.keep_with_next=True; p.paragraph_format.space_before=Pt(8); p.paragraph_format.space_after=Pt(4)
    if pic:
        p.alignment=WD_ALIGN_PARAGRAPH.CENTER; p.paragraph_format.keep_with_next=True; p.paragraph_format.space_before=Pt(6)
        for ext in p._p.iter('{http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing}extent'):
            pass
    if p.runs and tx.strip() and all(u.bold or not u.text.strip() for u in p.runs) and len(tx)<60: p.paragraph_format.keep_with_next=True
    if re.match(r'(Table|Figure) \d+\.',tx):
        for u in p.runs: u.font.size=Pt(10)
nxt=lambda e:e.getnext()
for t in d.tables:   # a little air after each table
    e=nxt(t._tbl)
    if e is not None and e.tag==qn('w:p'):
        from docx.text.paragraph import Paragraph
        Paragraph(e,d).paragraph_format.space_before=Pt(10)
f=d.sections[0].footer; p=f.paragraphs[0] if f.paragraphs else f.add_paragraph(); p.alignment=WD_ALIGN_PARAGRAPH.CENTER
def fld(code):
    for kind in ('begin','instr','end'):
        r=p.add_run(); r.font.size=Pt(9)
        if kind=='instr': i=OxmlElement('w:instrText'); i.set(qn('xml:space'),'preserve'); i.text=code; r._r.append(i)
        else: a=OxmlElement('w:fldChar'); a.set(qn('w:fldCharType'),kind); r._r.append(a)
r=p.add_run(FOOT+' · candidates, not confirmed planets · '); r.font.size=Pt(9); fld('PAGE')
d.core_properties.title=TITLE; d.core_properties.author='Jason Peyton'; d.save(dst)
