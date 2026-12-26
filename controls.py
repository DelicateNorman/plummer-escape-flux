"""Malformed claims and consistency checks for the certificate."""
from lower import verify,need
import json
from pathlib import Path
from copy import deepcopy
from fractions import Fraction as Q

example=json.loads(Path('witness.json').read_text())
bound,h,value,H=verify(example,False)
need(bound<Q(21,5))
for (a,b),(low,high) in zip(H,[(-2334,-2314),(799,820),(-41,-21)]):
    need(Q(low,1000)<a<b<Q(high,1000))
need(Q(-6290,100000)<h<Q(-6289,100000))
need(Q(10015234,10**7)<value<Q(10015235,10**7))
bad=[]
for key,a in [('k',0),('k',True),('j',0),('M',40),('M',90),('z',[0,1]),
              ('z',[1,4]),('z',[1,1]),('z',[0,0]),('z',[1,True]),
              ('target',[1,1]),('target',[101,100]),('roots',[])]:
    bad.append(dict(example,**{key:a}))
for i in range(3):
    p=deepcopy(example)
    p['roots'][i][0]+=2
    p['roots'][i][1]+=2
    bad.append(p)
bad.append(dict(example,roots=example['roots'][::-1]))
bad.append(dict(example,roots=[example['roots'][0]]*3))
bad.append(dict(example,tweak=3))
for r in bad:
    try:verify(r,False)
    except ValueError:continue
    raise ArithmeticError('corrupt witness accepted')
print(len(bad),'invalid or insufficient records rejected')
