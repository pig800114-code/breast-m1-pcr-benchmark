from diff import *
from docx import Document
from docx.shared import Pt,Inches,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
M=Path('manuscript')
def start(title,kind):
 global doc
 doc=Document();s=doc.sections[0];s.left_margin=s.right_margin=Inches(.8);s.top_margin=s.bottom_margin=Inches(.82)
 for key,size,color in [('Normal',10.5,'203140'),('Title',22,'153751'),('Heading 1',15,'153751'),('Heading 2',12,'006E6B')]:
  a=doc.styles[key];a.font.name='Calibri';a.font.size=Pt(size);a.font.color.rgb=RGBColor.from_string(color);a.paragraph_format.space_after=Pt(6)
  if key=='Normal':a.paragraph_format.line_spacing=1.13
 s.header.paragraphs[0].add_run('BREAST CANCER     /     '+kind.upper()).font.size=Pt(8)
 f=s.footer.paragraphs[0];f.alignment=2;f.add_run('M1 and neoadjuvant response      •      ').font.size=Pt(8)
 x=OxmlElement('w:fldSimple');x.set(qn('w:instr'),'PAGE');f._p.append(x)
 doc.add_heading(title,0)
def h(x,l=1):doc.add_heading(x,l)
def para(x):return doc.add_paragraph(x)
def page():doc.add_page_break()
def end(f):doc.save(M/(f+'.docx'))
def table(head,rows,width=None,size=8.4):
 t=doc.add_table(rows=0,cols=len(head));t.autofit=False
 width=width or [1]*len(head)
 for col,w in zip(t.columns,width):col.width=Inches(6.85*w/sum(width))
 for i,vals in enumerate([head]+list(rows)):
  r=t.add_row();pr=r._tr.get_or_add_trPr();pr.append(OxmlElement('w:cantSplit'))
  if not i:pr.append(OxmlElement('w:tblHeader'))
  for c,v,w in zip(r.cells,vals,width):
   c.width=Inches(6.85*w/sum(width));p=c.paragraphs[0];p.paragraph_format.space_before=Pt(2);p.paragraph_format.space_after=Pt(2);p.paragraph_format.line_spacing=1.03
   a=p.add_run(str(v));a.bold=not i;a.font.size=Pt(size)
   if not i:a.font.color.rgb=RGBColor.from_string('FFFFFF')
   fill=OxmlElement('w:shd');fill.set(qn('w:fill'),'16455A' if not i else ('EAF2F4' if i%2 else 'F7FAFA'));c._tc.get_or_add_tcPr().append(fill)
 para('').paragraph_format.space_after=Pt(0)
def frame(d,cols,head=None,width=None,size=8):
 def fmt(x):return '—' if pd.isna(x) else f'{x:.3f}' if isinstance(x,float) else x
 table(head or cols,[[fmt(v) for v in row] for row in d[cols].itertuples(index=False,name=None)],width,size)
def fig(n,cap):
 page();h('Figure '+str(n)+'. '+cap.split('|')[0]);doc.add_picture('figures/Figure_'+str(n)+'.png',width=Inches(6.8));para(cap.split('|')[1])
def ci(r,k='OR'):
 if k in ('OR','HR'):return f'{r[k]:.2f} ({r.lo:.2f} to {r.hi:.2f})'
 return f'{r[k]:.3f} ({r[k+"_lo"]:.3f} to {r[k+"_hi"]:.3f})'
def ratio(row):return f'{int(row.events)}/{int(row.n)}'
