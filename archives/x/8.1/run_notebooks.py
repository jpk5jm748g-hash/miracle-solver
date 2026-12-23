import nbformat as nbf, sys, pathlib, time
from nbclient import NotebookClient
p=pathlib.Path(__file__).resolve().parent
for fn in sys.argv[1:]:
    f=p/fn; out=p/(f.stem+'.ipynb')
    nb=nbf.v4.new_notebook(cells=[nbf.v4.new_markdown_cell('# QPIC R03 — '+f.stem+'\nExecuted in the local Python 3 Jupyter kernel; open in JupyterLab. Scope and proof qualifications are in manuscript.tex and STATUS.md.'),nbf.v4.new_code_cell(f.read_text())],metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}})
    NotebookClient(nb,timeout=180,kernel_name='python3',resources={'metadata':{'path':str(p)}}).execute()
    nbf.write(nb,out)
    for output in nb.cells[1].outputs:
        if output.output_type=='stream': print(output.text)
    print('EXECUTED',out.name,flush=True)
