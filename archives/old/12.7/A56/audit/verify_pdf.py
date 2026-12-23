from pathlib import Path
import fitz,hashlib,json
from PIL import Image
root=Path.cwd()
old=root/'Glauber_R12_A55_Integrated_1128p_20261219.pdf'
proof=root/'Glauber_R12_A56_Cross_Source_Proof_6p_20261219.pdf'
out=root/'Glauber_R12_A56_Integrated_1134p_20261219.pdf'
a,b,d=map(fitz.open,(old,proof,out))
assert len(a)==1128 and len(b)==6 and len(d)==1134
assert out.read_bytes().startswith(old.read_bytes())
def sig(x):return [*x[:3],{k:str(v) for k,v in x[3].items() if k!='xref'}]
assert [sig(x) for x in a.get_toc(False)]==[sig(x) for x in d.get_toc(False)[:len(a.get_toc())]]
def link_sig(p):
 return [{k:str(v) for k,v in x.items() if k not in ('xref','id')} for x in p.get_links()]
nold=nnew=0
# All content streams, text, reduced-scale rendering and link destinations.
for i in range(len(d)):
 p=(a[i] if i<len(a) else b[i-len(a)])
 q=d[i]
 assert p.get_text()==q.get_text(),('text',i+1)
 assert p.rect==q.rect,('bounds',i+1)
 assert p.get_contents() and q.get_contents(),('content',i+1)
 old_content=b''.join(p.parent.xref_stream(x) for x in p.get_contents())
 new_content=b''.join(q.parent.xref_stream(x) for x in q.get_contents())
 assert old_content==new_content,('content stream',i+1)
 if i<len(a):assert link_sig(p)==link_sig(q),('links',i+1)
 # All pages rendered; higher resolution for the appended supplement.
 scale=0.5 if i<len(a) else 1.25
 px=p.get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=False)
 py=q.get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=False)
 assert px.samples==py.samples,('render',i+1)
 nold+=len(p.get_links()) if i<len(a) else 0
 nnew+=len(q.get_links())
 if i%200==0: print('checked',i+1,flush=True)
print('checked',len(d),flush=True)
assert all(0<=k['page']<len(d) for q in d for k in q.get_links() if k['kind']==fitz.LINK_GOTO)
thumb=Image.new('RGB',(906,860),'white')
for i in range(6):
 p=d[1128+i]; pix=p.get_pixmap(matrix=fitz.Matrix(1.25,1.25),alpha=False)
 im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples);im.thumbnail((298,420));thumb.paste(im,((i%3)*302,(i//3)*430))
thumb.save(root/'A56/audit/new_pages_contact.png')
sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()
report=dict(total_pages=len(d),old_pages_unchanged=len(a),new_pages_identical_to_proof=len(b),all_text_matches=True,all_content_streams_match=True,all_rendered_pages_match=True,old_detailed_bookmarks_unchanged=len(a.get_toc()),total_bookmarks=len(d.get_toc()),old_links_unchanged=nold,total_links=nnew,added_links=nnew-nold,all_internal_destinations_valid=True,old_pdf_exact_prefix=True,sha256=sha(out),bytes=out.stat().st_size)
(root/'A56/audit/pdf_verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
