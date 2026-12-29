"""Run with pypdf 6.21.4. Inspect figure forms embedded in the compiled manuscript."""
from pathlib import Path
from pypdf import PdfReader
from pypdf.generic import ContentStream
import re,math
base=Path(__file__).resolve().parents[1]
reader=PdfReader(base/'manuscript.pdf')
records=[]
for page_no,page in enumerate(reader.pages,1):
    resources=page['/Resources']
    if '/XObject' not in resources:continue
    stack=[]
    factor=1.
    for args,op in page.get_contents().operations:
        if op==b'q': stack.append(factor)
        if op==b'Q': factor=stack.pop()
        if op==b'cm':
            a,b,c,d,x,y=map(float,args)
            assert abs(a*a+b*b-c*c-d*d)<1.e-5
            factor*=math.hypot(a,b)
        if op!=b'Do':continue
        form=resources['/XObject'][args[0]]
        name=str(form.get('/PTEX.FileName','')).replace('\\','/').split('/')[-1]
        if not re.fullmatch(r'Fig[1-7]\.pdf',name):continue
        # Verify that the embedded graphics stream is the standalone figure.
        src=PdfReader(base/'figures'/name)
        assert src.pages[0].get_contents().get_data()==form.get_data(),name
        fonts=form['/Resources']['/Font'].get_object()
        family=[]
        for fo in fonts.values():
            f=fo.get_object()
            family.append(str(f['/BaseFont']).split('+')[-1])
            assert f['/Subtype']=='/Type0'
            desc=f['/DescendantFonts'][0].get_object()['/FontDescriptor']
            assert len(desc['/FontFile2'].get_data())>0
        sizes=set();lw=[]
        for arg,opc in ContentStream(form,reader).operations:
            if opc==b'Tf': sizes.add(round(float(arg[1])*factor,2))
            if opc==b'w' and float(arg[0])>0: lw.append(factor*float(arg[0]))
        assert sizes=={6.3,9.0} and min(lw)>=.50,(name,sizes,lw[:3])
        assert set(family)=={'TimesNewRomanPSMT','TimesNewRomanPS-ItalicMT'}
        records.append((name,page_no,factor,min(lw),sorted(family)))
assert [i[0] for i in records]==['Fig%d.pdf'%k for k in range(1,8)],records
print('Figure  Page   Scale   Base_pt  Script_pt  Min_line_pt   Embedded TrueType subsets')
for name,page,factor,w,fonts in records:
    print('%-8s %3d  %.5f    9.00     6.30       %.3f        %s'%(name[:-4],page,factor,w,', '.join(fonts)))
print('All 7 graphics streams match their standalone files. Sizes are PDF points at placed width.')
print('Script size applies to mathematical subscripts and superscripts, including logarithmic ticks.')
