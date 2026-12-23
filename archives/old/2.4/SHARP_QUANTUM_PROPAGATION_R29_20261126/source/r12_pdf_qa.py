from pathlib import Path
import fitz, json, hashlib
root=Path(__file__).resolve().parent.parent
p1=(root/'results/main.pdf') if (root/'results/main.pdf').exists() else (root/'paper.pdf')
p2=(root/'results/SHARP_QUANTUM_PROPAGATION_R12_20261120.pdf') if (root/'results/SHARP_QUANTUM_PROPAGATION_R12_20261120.pdf').exists() else (root/'paper.pdf')
a=fitz.open(p1); b=fitz.open(p2)
assert len(a)==len(b), (len(a),len(b))
qa={'pages':len(a),'pages_a4':0,'out_of_page_spans':0,'empty_text_pages':[],
    'unresolved_reference_tokens':[],'monolithic_vs_modular_page_text_equal':0,
    'monolithic_vs_modular_page_text_differ':[],'page_text_counts':[]}
for i in range(len(a)):
    p,q=a[i],b[i]
    for pp in (p,q):
        assert abs(pp.rect.width-595.276)<.08 and abs(pp.rect.height-841.89)<.1,(i,pp.rect)
        for d in pp.get_text('dict')['blocks']:
            if d.get('type')!=0:continue
            for line in d.get('lines',[]):
                for span in line.get('spans',[]):
                    x0,y0,x1,y1=span['bbox']
                    if x0< -1 or y0 < -1 or x1>pp.rect.width+1 or y1>pp.rect.height+1:
                        qa['out_of_page_spans']+=1
    qa['pages_a4']+=1
    t=p.get_text();u=q.get_text()
    qa['page_text_counts'].append(len(t))
    if not t.strip():qa['empty_text_pages'].append(i+1)
    if '??' in t or 'Citation' in t and 'undefined' in t:qa['unresolved_reference_tokens'].append(i+1)
    if t==u:qa['monolithic_vs_modular_page_text_equal']+=1
    else:qa['monolithic_vs_modular_page_text_differ'].append(i+1)
    if i in [0,1,80,81,82,83,84,85,86,87,88,89,90,91,92,93,94,95]:
        pix=p.get_pixmap(matrix=fitz.Matrix(1.1,1.1),alpha=False)
        pix.save(root/f'results/r12_page_{i+1:02d}.png')
qa['page_heading_r12']=[i+1 for i,p in enumerate(a) if 'R12: Sharp early-reset' in p.get_text()]
(root/'results/r12_pdf_qa.json').write_text(json.dumps(qa,indent=2))
print(json.dumps({k:v for k,v in qa.items() if k!='page_text_counts'},indent=2))
