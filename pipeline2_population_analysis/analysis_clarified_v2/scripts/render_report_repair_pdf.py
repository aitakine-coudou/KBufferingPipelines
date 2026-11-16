#!/usr/bin/env python3
"""Render editable report JSON, retaining native vector scientific figures."""
from pathlib import Path
import argparse,html,io,json,re
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,KeepTogether
from reportlab.pdfgen import canvas
from pypdf import PdfReader,PdfWriter,Transformation

def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);a=p.parse_args();report=a.run/'report';qa=report/'qa';qa.mkdir(exist_ok=True)
    root=Path(__file__).resolve().parents[3]
    fontdir=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/.venv-r2/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf'
    for name,file in [('DV','DejaVuSans.ttf'),('DV-Bold','DejaVuSans-Bold.ttf')]:pdfmetrics.registerFont(TTFont(name,str(fontdir/file)))
    styles=getSampleStyleSheet();styles.add(ParagraphStyle(name='Scientific',fontName='DV',fontSize=9.4,leading=13.5,spaceAfter=8))
    styles.add(ParagraphStyle(name='SmallScientific',fontName='DV',fontSize=7.4,leading=10,spaceAfter=4))
    for key in ['Title','Heading1','Heading2']:styles[key].fontName='DV-Bold';styles[key].textColor=colors.HexColor('#163b51')
    styles['Title'].fontSize=24;styles['Title'].leading=29
    styles['Heading1'].fontSize=13;styles['Heading1'].leading=18;styles['Heading1'].spaceBefore=14;styles['Heading1'].spaceAfter=8
    def clean(s):
        s=str(s).replace('×',' x ').replace('−','-').replace('–','-').replace('—','-').replace('≥','>=').replace('≤','<=')
        return html.escape(s)
    def paras(sections):
        story=[]
        for sec in sections:
            paragraphs=sec.get('Paragraphs',[]);heading=Paragraph(clean(sec['Title']),styles['Heading1'])
            if paragraphs:story.append(KeepTogether([heading,Paragraph(clean(paragraphs[0]),styles['Scientific'])]));story += [Paragraph(clean(t),styles['Scientific']) for t in paragraphs[1:]]
            else:story.append(heading)
            if 'Table' in sec:
                n=len(sec['Headers']);weights=[1]*n
                if n==3:weights=[1.3,3.2,2.1]
                if sec['Title'].startswith('The exact eight'):weights=[1.7,.65,1.6,2.8]
                width=A4[0]-96;widths=[width*w/sum(weights) for w in weights]
                rows=[[Paragraph(clean(t),styles['SmallScientific']) for t in sec['Headers']]]
                rows += [[Paragraph(clean(t),styles['SmallScientific']) for t in row] for row in sec['Table']]
                t=Table(rows,colWidths=widths,repeatRows=1,hAlign='LEFT');t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e6eff5')),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5),('LINEBELOW',(0,0),(-1,0),.6,colors.HexColor('#8ba9bc')),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f5f8fa')])]))
                story += [t,Spacer(1,8)]
        return story
    def write_text(path,story):SimpleDocTemplate(str(path),pagesize=A4,leftMargin=48,rightMargin=48,topMargin=40,bottomMargin=38).build(story)
    results=[]
    for name in ['K_MAIN','VOLTAGE_SENSITIVITY_SUPPLEMENT']:
        data=json.loads((report/(name+'_CONTENT.json')).read_text());figures=data['Figures']
        cover=[Paragraph(clean(data['Title']),styles['Title']),Spacer(1,12),Paragraph(clean(data['Subtitle']),styles['Heading2']),Spacer(1,8),Paragraph(clean(data['Date']+' | '+data['RunID']),styles['SmallScientific'])]+paras(data['Sections'][:1])
        coverpdf=qa/(name+'_cover.pdf');write_text(coverpdf,cover)
        bodypdf=qa/(name+'_body.pdf');write_text(bodypdf,paras(data['Sections'][1:]))
        writer=PdfWriter();writer.append(PdfReader(coverpdf));index=[]
        if figures:
            f=figures[0];index.append(f|dict(FirstPage=len(writer.pages)+1));writer.append(PdfReader(f['PDF']))
        writer.append(PdfReader(bodypdf))
        for f in figures[1:]:index.append(f|dict(FirstPage=len(writer.pages)+1));writer.append(PdfReader(f['PDF']))
        total=len(writer.pages)
        for i,page in enumerate(writer.pages,1):
            width=float(page.mediabox.width);height=float(page.mediabox.height)
            # Add a footer outside existing scientific figure content.
            page.add_transformation(Transformation().translate(ty=22));page.mediabox.upper_right=(width,height+22)
            page.cropbox.lower_left=(0,0);page.cropbox.upper_right=(width,height+22)
            stream=io.BytesIO();c=canvas.Canvas(stream,pagesize=(width,height+22));c.setFillColor(colors.HexColor('#526774'));c.setFont('DV',7.4)
            c.drawString(20,8,'Pipeline2 | '+('HistoricalAppliedK: hKU; physical mM not certified' if name=='K_MAIN' else 'Separate voltage / sensitivity supplement'))
            c.drawRightString(width-20,8,f'{i} / {total}');c.save();stream.seek(0);page.merge_page(PdfReader(stream).pages[0])
        target=report/('PIPELINE2_HISTORICAL_K_REPORT.pdf' if name=='K_MAIN' else 'PIPELINE2_VOLTAGE_SENSITIVITY_SUPPLEMENT.pdf')
        writer.add_metadata({'/Title':data['Title'],'/Subject':'Frozen R9/R9a with actual processed waveform report repair; no physical mM certification','/Author':'Pipeline2 analysis'})
        with target.open('wb') as f:writer.write(f)
        (report/(name+'_PDF_PAGE_INDEX.json')).write_text(json.dumps(index,indent=2))
        results.append(dict(Name=name,PDF=str(target.resolve()),Pages=total,Figures=len(figures),NativeVectorFigures=True,TextPages=len(PdfReader(coverpdf).pages)+len(PdfReader(bodypdf).pages)))
    (report/'PDF_RENDER_STATUS.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
if __name__=='__main__':main()
