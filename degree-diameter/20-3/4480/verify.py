"""Offline verification of the 4480-vertex degree-20 diameter-three graph."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
def test(value,msg):
    if not value:
        raise ValueError(msg)

def read_s6(data,n):
    # Restricted to these orders, so 18-bit n and no special padding.
    test(data.startswith(b':~') and data.endswith(b'\n'),'s6 header')
    test(all(63<=c<=126 for c in data[2:-1]),'s6 alphabet')
    bits=''.join(f'{c-63:06b}' for c in data[2:-1])
    test(int(bits[:18],2)==n,'s6 order')
    width=n.bit_length()+1  # both inputs are non-powers of two
    edges=set()
    pos=18
    v=0
    while pos+width<=len(bits):
        v+=int(bits[pos])
        u=int(bits[pos+1:pos+width],2)
        pos+=width
        if u>v:
            v=u
        else:
            test(0<=u<v<n and (u,v) not in edges,'non-simple s6')
            edges.add((u,v))
    test(len(bits)-pos<=5 and all(b=='1' for b in bits[pos:]),'s6 padding')
    return edges

def from_chart(n):
    q=4
    # Independently evaluate the labelled equations; no routing, rank or search assumptions.
    chart=json.loads((HERE/'chart.json').read_text())
    expected={'p':2,'modulus':[1,1,1]}
    test(chart['version']==1 and chart['field']==expected, 'field')
    test(len(chart['blocks'])==70 and len(chart['arcs'])==180,'controller size')
    points=list(product(range(q), repeat=3))
    mul=((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))
    def dot(row,x,s=0):
        test(len(row)==len(x) and all(0<=r<q for r in row),'matrix')
        for a,b in zip(row,x):
            s^=mul[a][b]
        return s
    fibres={}
    for u,block in enumerate(chart['blocks']):
        test(block['dim']==3 and len(block['ports'])==5,'block')
        for i,Q in enumerate(block['ports']):
            d=defaultdict(list)
            for a,p in enumerate(points):
                d[tuple(dot(r,p) for r in Q)].append(len(points)*u+a)
            test(len(Q)==2 and len(d)==q*q and all(len(g)==q for g in d.values()),'fibre')
            fibres[u,i]=d
    result=set()
    for arc in chart['arcs']:
        u,i,v,j=arc['ends']
        A,h,b=arc['A'],arc['frobenius'],arc['b']
        test(len(A)==len(b)==2 and all(0<=r<q for r in b),'chart')
        test(h in (0,1),'field exponent')
        def T(p):
            z=tuple(mul[t][t] for t in p) if h else p
            return tuple(dot(row,z,s) for row,s in zip(A,b))
        src,dst=fibres[u,i],fibres[v,j]
        test(set(map(T,src))==set(dst),'bijection')
        if (u,i)==(v,j):
            test(all(T(T(a))==a for a in src),'half-edge')
        for a,group in src.items():
            for x,y in product(group,dst[T(a)]):
                if x!=y:
                    result.add((min(x,y),max(x,y)))
    return result

def graph_hash(n,E):
    lines=[f'{n} {len(E)}\n']+[f'{u} {v}\n' for u,v in sorted(E)]
    return sha256(''.join(lines).encode('ascii')).hexdigest()

def check_graph(n,E,k):
    adj=[set() for _ in range(n)]
    for u,v in E:
        test(0<=u<v<n,'non-simple edge')
        adj[u].add(v)
        adj[v].add(u)
    deg=Counter(map(len,adj))
    test(max(deg)<=k,'degree')
    one=[(1<<v)+sum(1<<u for u in a) for v,a in enumerate(adj)]
    def expand(ball):
        out=ball[:]
        for i,neighbors in enumerate(adj):
            for j in neighbors:
                out[i]|=ball[j]
        return out
    two=expand(one)
    test(all(b.bit_count()<n for b in two),'eccentricity below 3')
    test(all(b==(1<<n)-1 for b in expand(two)),'eccentricity above 3')
    b2=sum(b.bit_count() for b in two)
    dist=(n,2*len(E),b2-n-2*len(E),n*n-b2)
    print('degrees',dict(sorted(deg.items())),'edges',len(E),'ordered distances',dist)
    return adj,dist


def main():
    from argparse import ArgumentParser
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='Write a new canonical integer edge list')
    args=parser.parse_args()
    n=4480
    raw=(HERE/'graph.s6').read_bytes()
    test(sha256(raw).hexdigest()=='7d19065f5bf080059771418ba966666f69d7844cb77301893e705a1a7febb5ac','sparse6 digest')
    E=read_s6(raw,n)
    test(graph_hash(n,E)=='65a72d162f06e4901f9c9648ead0e8b3325190aefccb224499d3b3c074b40f68','edge digest')
    test(E==from_chart(n),'chart does not reconstruct the same edges')
    adj,dist=check_graph(n,E,20)
    test(Counter(map(len,adj))=={19:160,20:4320},'degree distribution')
    test(dist==(4480,89440,1483200,18493280),'distance distribution')
    if args.export is not None:
        with args.export.open('x',encoding='ascii',newline='\n') as f:
            print(n,len(E),file=f)
            for edge in sorted(E):
                print(*edge,file=f)
    print('PASS: both representations agree; 4480 vertices, maximum degree 20, diameter 3')

if __name__=='__main__':
    main()
