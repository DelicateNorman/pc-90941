"""Read draft text and literal replacements only; no recorded commands run."""
import ast
import json
from pathlib import Path

root=Path(__file__).resolve().parent
events=[json.loads(line) for line in (root/'session.jsonl').read_text().splitlines()]
def text(n):
    e=events[n-1]
    if e['seq']!=n: raise ValueError(n)
    return e['text'].replace('\\\\','\\')

def draft(n,tag='EOF'):
    return text(n).split("<<'"+tag+"'\n")[1].split('\n'+tag+'\n')[0]+'\n'

def edits(n):
    return text(n).split("python3 - <<'PY'\n")[1].split('\np.write_text')[0].splitlines()

def apply(line,s):
    node=ast.parse(line).body[0].value
    pairs=[]
    while isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and node.func.attr=='replace':
        old,new=node.args
        old=ast.literal_eval(old)
        if old=='# Reference' and isinstance(new,ast.BinOp):
            new=draft(25)+ast.literal_eval(new.right)
        else:
            new=ast.literal_eval(new)
        pairs.append((old,new))
        node=node.func.value
    if not pairs: raise ValueError(line)
    for old,new in reversed(pairs):
        s=s.replace(old,new)
    return s

s=draft(12).split(r'Choose $\phi_n')[0]
for line in edits(14):
    if line.startswith('s=s.replace'):s=apply(line,s)
s+=draft(14)
s=apply(edits(25)[-1],s)
a,b=s.split('# Matching lower bound')
s=a+'# Matching lower bound'+b.replace('Z_',r'\zeta_')
for line in edits(33):
    if line.startswith('s=s.replace'):s=apply(line,s)
    if line.startswith('s+='):s+=ast.literal_eval(line[3:])
s=apply(next(x for x in edits(35) if '.replace' in x),s)
for file,v in [('proof.md',s),('gaussian.py',draft(20,'PY')),('bounds.py',draft(27,'PY'))]:
    a=(root.parent/'submission'/file).read_bytes()
    if a!=v.encode(): raise ValueError(file,len(a),len(v.encode()))
    print('matched',file,len(a),'bytes')
if not text(32).startswith((root.parent/'check_output.txt').read_text()):
    raise ValueError('output mismatch')
print('matched combined check output')
