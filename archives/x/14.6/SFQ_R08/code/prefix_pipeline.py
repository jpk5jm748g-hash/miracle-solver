"""Construct and audit a clocked prefix/ripple 32-bit addition architecture.
Abstract unit-latency logic/splitter/delay library, NOT physical Josephson cells.
Generated RTL registers every abstract cell and pipelines valid. No HDL simulator used.
"""
from pathlib import Path
from collections import defaultdict,Counter
import json,random
ROOT=Path(__file__).resolve().parents[1]
def construct(w,kind):
 cells={}; ids=0
 def add(op,*ins):
  nonlocal ids
  ids+=1;name=f'g{ids}';cells[name]=[op,list(ins)];return name
 p=[add('XOR',f'a{i}',f'b{i}') for i in range(w)]
 g=[add('AND',f'a{i}',f'b{i}') for i in range(w-1)]
 if kind=='prefix':
  pp=p[:-1];gg=g[:];d=1
  while d<w-1:
   np=pp[:];ng=gg[:]
   for j in range(d,w-1):
    ng[j]=add('OR',gg[j],add('AND',pp[j],gg[j-d]));np[j]=add('AND',pp[j],pp[j-d])
   pp,gg=np,ng;d*=2
  carries=gg
 else:
  carries=g[:1]
  for j in range(1,w-1):carries.append(add('OR',g[j],add('AND',p[j],carries[-1])))
 outs=[p[0]]+[add('XOR',p[i],carries[i-1]) for i in range(1,w)]
 # Remove unused propagate and other dead logic (backward reachability).
 live=set()
 def visit(n):
  if n in cells and n not in live:
   live.add(n)
   for x in cells[n][1]:visit(x)
 for x in outs:visit(x)
 cells={k:v for k,v in cells.items() if k in live}
 sinks=defaultdict(list)
 for dst,(_,ins) in list(cells.items()):
  for i,src in enumerate(ins):sinks[src].append((dst,i))
 for i,x in enumerate(outs):sinks[x].append(('@',i))
 def bind(src,ts):
  if len(ts)==1:
   dst,i=ts[0]
   if dst=='@':outs[i]=src
   else:cells[dst][1][i]=src
  else:
   s=add('SPLIT',src);m=len(ts)//2;bind(s,ts[:m]);bind(s,ts[m:])
 for src,ts in list(sinks.items()):bind(src,ts)
 # Levelize and add clocked delays. A split output can feed two chains.
 level={f'{c}{i}':0 for i in range(w) for c in 'ab'}; order=[]
 def lev(src):
  if src in level:return level[src]
  op,ins=cells[src];ls=[lev(x) for x in ins];target=max(ls)
  for j,x in enumerate(ins[:]):
   while level[x]<target:
    z=add('DELAY',x);level[z]=level[x]+1;order.append(z);x=z
   ins[j]=x
  level[src]=target+1;order.append(src);return target+1
 for x in outs:lev(x)
 depth=max(level[x] for x in outs)
 for i,x in enumerate(outs):
  while level[x]<depth:
   z=add('DELAY',x);level[z]=level[x]+1;order.append(z);x=z
  outs[i]=x
 fan=Counter(x for k in order for x in cells[k][1]);fan.update(outs)
 assert len(order)==len(cells)==len(set(order)); assert all(fan[x]<=(2 if x in cells and cells[x][0]=='SPLIT' else 1) for x in fan)
 assert all(all(level[x]==level[k]-1 for x in cells[k][1]) for k in order);assert all(level[x]==depth for x in outs)
 return {'width':w,'kind':kind,'depth':depth,'counts':dict(Counter(cells[k][0] for k in order)),'cells':[[k,*cells[k],level[k]] for k in order],'outputs':outs}
def check(net,pairs):
 w=net['width'];mask=(1<<w)-1
 # Bit-sliced Boolean truth simulation: Python integers are packed independent test cases.
 for offset in range(0,len(pairs),512):
  sample=pairs[offset:offset+512];z={}
  for i in range(w):
   for name,j in [('a',0),('b',1)]:z[f'{name}{i}']=sum(((ab[j]>>i)&1)<<k for k,ab in enumerate(sample))
  for name,op,ins,_ in net['cells']:
   a=z[ins[0]];b=z[ins[1]] if len(ins)>1 else 0
   z[name]=a^b if op=='XOR' else a&b if op=='AND' else a|b if op=='OR' else a
  for i,x in enumerate(net['outputs']):assert z[x]==sum((((a+b)&mask)>>i&1)<<k for k,(a,b) in enumerate(sample))
def rtl(net):
 w=net['width'];d=net['depth']; lines=['// Abstract registered-cell netlist. No physical SFQ timing claim.','module sfq_prefix32(input wire clk, reset, valid_in, input wire [31:0] a,b, output wire valid_out, output wire [31:0] sum);',f'reg [{d-1}:0] valid_pipe;']
 lines.extend(f'wire {c}{i}={c}[{i}];' for c in 'ab' for i in range(w))
 lines.extend(f'reg {k};' for k,*_ in net['cells'])
 lines.extend(['always @(posedge clk) begin','if(reset) begin','valid_pipe<=0;'])
 lines.extend(f'{k}<=0;' for k,*_ in net['cells']);lines.extend(['end else begin',f'valid_pipe<={{valid_pipe[{d-2}:0],valid_in}};'])
 for k,op,ins,_ in net['cells']:
  expr=ins[0] if len(ins)==1 else f'{ins[0]} '+{'XOR':'^','AND':'&','OR':'|'}[op]+f' {ins[1]}'
  lines.append(f'{k}<={expr};')
 lines.extend(['end end',f'assign valid_out=valid_pipe[{d-1}];']);lines.extend(f'assign sum[{i}]={x};' for i,x in enumerate(net['outputs']));lines.append('endmodule')
 (ROOT/'code/sfq_prefix32.v').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
 pairs=[(a,b) for a in range(256) for b in range(256)]; rng=random.Random(20261126);p32=[(rng.getrandbits(32),rng.getrandbits(32)) for _ in range(10000)]+[(0,0),(2**32-1,1),(2**32-1,2**32-1)]
 stats={}
 for kind in ('ripple','prefix'):
  n8=construct(8,kind);check(n8,pairs);net=construct(32,kind);check(net,p32)
  stats[kind]={k:net[k] for k in ('width','kind','depth','counts')};stats[kind]['total_abstract_cells']=len(net['cells']);stats[kind]['tested_8bit_pairs']=len(pairs);stats[kind]['tested_32bit_pairs']=len(p32)
  (ROOT/f'data/{kind}_netlist.json').write_text(json.dumps(net,separators=(',',':'))+'\n')
  if kind=='prefix':rtl(net)
 (ROOT/'data/pipeline_certificate.json').write_text(json.dumps(stats,indent=2)+'\n');print(json.dumps(stats,indent=2))
