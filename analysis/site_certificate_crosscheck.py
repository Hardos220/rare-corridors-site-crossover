"""Independent arithmetic check of a transverse-quotient plane certificate.

Run from the repository root without -O. This checks the rational witnesses
using the raw finite bounds. It assumes the directed transfer sweeps; see
site_replay_audit.py for coverage by the separate integer implementations.
This file also runs as crosscheck.py in the extracted verification archive.
"""
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path
import hashlib
import json
import sys

if not __debug__:
    raise RuntimeError('assertions required')
S=2**128
def read(path, digest):
    b=Path(path).read_bytes()
    assert hashlib.sha256(b).hexdigest()==digest
    return json.loads(b)
def neighbours(family,v):
    o,x,y=v
    if family=='H':
        d=2*o-1
        return {(1-o,x,y),(1-o,x+d,y),(1-o,x,y+d)}
    return {(0,x+i,y+j) for i,j in ((0,1),(0,-1),(1,-1),(1,-2),(-1,1),(-1,2))}
def support(family, record, row, *, full=False):
    mask=record['mask']
    radius,lo,hi=(mask[k] for k in ('radius','bottom','top'))
    root=tuple(row['root_vertex'])
    bad=set(map(tuple,row['forbidden']))
    orbit,dy=row['entrance']
    assert root==(orbit,0,0)
    assert any(v[2]==dy and (neighbours(family,v)|{v})-{root}==bad
               for v in neighbours(family,root))
    def inside(v):
        o,x,y=v
        if family=='H':
            return abs(2*x+y+o-root[0])<=radius and lo<=y<=hi
        a,b=-x,x+y
        return abs(a-b)<=radius and lo<=a<=hi and lo<=b<=hi
    q=[root]; seen=set(q); exits=defaultdict(list)
    for o,x,y in q:
        for z in neighbours(family,(o,x,y)):
            if z in bad:continue
            if not inside(z):exits[z].append((o,x,y))
            elif z not in seen:seen.add(z); q.append(z)
    assert len(q)==row['vertices'] and root not in bad and inside(root)
    assert sum(len(neighbours(family,v)&seen) for v in seen)==2*row['edges']
    assert sum(len(g)==2 for g in exits.values())==row['paired_exits']
    for group in exits.values():
        group.sort(key=lambda v: (v[1],-v[2],v[0]))
        assert len(group)==1 or (family=='T' and len(group)==2 and group[1] in neighbours(family,group[0]))
    return (seen,exits) if full else exits
def conditional_mean(p,values):
    # Average explicitly over the nonempty up-sets of {01,10,11}.
    masses=[p*(1-p),p*(1-p),p**2]
    return min(sum(values[i]*masses[i] for i in indices)/sum(masses[i] for i in indices)
               for indices in ((2,), (0,2), (1,2), (0,1,2)))
@lru_cache(maxsize=None)
def bit_laws(n,p):
    if not n:return [((0,F(1)),)]
    assert 1<=n<=2
    result=[]
    for required in range(1,1<<n):
        terms=[(x,p**x.bit_count()*(1-p)**(n-x.bit_count())) for x in range(1<<n) if x&required]
        norm=sum(t for _,t in terms)
        result.append(tuple((x,t/norm) for x,t in terms))
    return result
@lru_cache(maxsize=None)
def component_expectation(ni,no,terms,p,one=False,inner_one=False):
    # Every pair of forced bit laws is enumerated. Reverse the order
    # of conditioning and computing the success probabilities.
    out=[]
    for ilaw,olaw in product(bit_laws(ni,p),bit_laws(no,p)):
        if one and len(olaw)!=2:continue
        if inner_one and len(ilaw)!=2:continue
        total=F(0)
        for (i,a),(j,b) in product(ilaw,olaw):
            pattern=i+(j<<ni)
            total+=a*b*sum(F(coeff,6)*p**n for coeff,mask,n in terms if mask&pattern==mask)
        out.append(total)
    return min(out)
def component_test(row,inside,exits,arcs,p,singles=None,gates=None,credits=None):
    root=tuple(row['root_vertex']);result={}
    for z,edges in arcs.items():
        first=exits[z][0]
        inn=sorted(neighbours('H',first)&inside) if first!=root else []
        ext=sorted(neighbours('H',z)-{first})
        land=[(0,v) for v in inn]+[(1,v) for v in ext]
        def sites(a,b,first=first,z=z):
            return {(0,v) for v in a if v!=first}|{(1,v) for v in b if v!=z}
        assert 1<=len(edges)<=2
        terms=[]
        def charge(c,s,terms=terms,land=land):
            terms.append((c,sum(1<<i for i,t in enumerate(land) if t in s),len(s-set(land))))
        for i,(a,b) in enumerate(edges):
            w=b[-1]
            assert (a[::-1],b[::-1]) in arcs[w]
            base=sites(a,b)
            charge(3,base)
            if credits and (z,w) in credits:
                k=credits[z,w]
                assert len(edges)==len(inn)==len(ext)==2 and len(a) in (3,4) and k>0
                # Check the probability of an open path on this side and
                # a broken path opposite, for every exterior first-bit law.
                opposite=edges[1-i][1]
                def probability(route,mask,ext=ext,z=z):
                    bits=set(route)-{z}
                    for j,v in enumerate(ext):
                        if v in bits and not mask>>j&1:return 0
                    return p**len(bits-set(ext))
                for law in bit_laws(2,p):
                    assert 2*k<=sum(m*(probability(b,t)-probability(b+opposite,t)) for t,m in law)
                charge(-6*k,{site for site in base if site[0]==0})
            if len(edges)==2:
                other=sites(*edges[1-i])
                if i==0:charge(-2,base|other)
            for c,d in arcs[w]:
                if d[-1]==z:continue
                assert not (set(b)-{d[-1]})&(neighbours('H',c[-1])|{c[-1]})
                ball={root}
                for _ in range(len(b)+len(d)-3):
                    ball|=set().union(*(neighbours('H',t) for t in ball))
                assert z not in ball
                extpath=base|sites(c,d)
                charge(1,extpath)
                if len(edges)==2:charge(-1,extpath|other)
        result[z]=component_expectation(len(inn),len(ext),tuple(terms),p)
        if singles is not None:
            assert len(ext)==2
            singles[z]=component_expectation(len(inn),len(ext),tuple(terms),p,True)
        if gates is not None and len(inn)==2:
            rings=[(neighbours('H',v)&inside)-{first} for v in inn]
            assert all(len(r)<=2 for r in rings) and not rings[0]&rings[1]
            if root not in (set(inn)|rings[0]|rings[1]):
                gates[z]=(max(map(len,rings)),
                          component_expectation(2,2,tuple(terms),p,False,True),
                          component_expectation(2,2,tuple(terms),p,True,True))
    return result,{}


@lru_cache(maxsize=128)
def patch_probability(adj,p):
    """Build all simple witnesses, then sum the upward closure of their bit masks."""
    assert 2<=len(adj)<=14
    pending=[(0,0)]
    opens=set()
    while pending:
        v,mask=pending.pop()
        if v==1:
            opens.add(mask)
            continue
        for u in adj[v]:
            if u and not mask & (1<<u):
                pending.append((u,mask | (1<<u)))
    for i in range(1,len(adj)):
        opens.update({mask | (1<<i) for mask in opens})
    return sum(p**k*(1-p)**(len(adj)-1-k) for k in map(int.bit_count,opens))


def alternate_patch(inside,start,end,blocked,p):
    # Enumerate the sites of walks of at most five steps by propagating
    # fronts from both ends, without using any recorded patch indices.
    def balls(x):
        layers=[{x}]
        for _ in range(5):
            nxt=set().union(*(neighbours('T',u) for u in layers[-1]))
            layers.append(layers[-1] | (nxt & inside)-{blocked})
        return layers
    left,right=balls(start),balls(end)
    sites=set().union(*(left[i]&right[5-i] for i in range(6)))
    assert {start,end}<=sites and blocked not in sites
    order=[start,end]+sorted(sites-{start,end},reverse=True)
    adj=tuple(tuple(i for i,u in enumerate(order) if u in neighbours('T',v)) for v in order)
    return patch_probability(adj,p)
def check_routes(plan,arcs,first,second,p):
    enabled=set(map(tuple,plan['eligible']))
    assert len(enabled)==len(plan['eligible']) and enabled<=set(arcs)
    detours={tuple(z):set(map(tuple,route)) for z,route in plan['detours']}
    overflow={tuple(z):k for z,k in plan.get('overflow',())}
    assert len(overflow)==len(plan.get('overflow',())) and overflow.keys()<=enabled
    assert all(type(k) is int and k>0 for k in overflow.values())
    ball={(0,0,0)}
    distances={(0,0,0):0}
    for start in enabled:
        while start not in distances:
            ball=set().union(*(neighbours('T',v) for v in ball))-distances.keys()
            assert ball
            distances.update(dict.fromkeys(ball,max(distances.values())+1))
        prefix={start};z=start;costs={False:0,True:0}
        length=0
        exceeded=None
        while z in enabled:
            (a,b),=arcs[z]
            w=b[1]
            assert not (prefix-{w})&(neighbours('T',a[1])|{a[1]})
            prefix.add(w)
            direct=1+max(costs.values())
            costs=({False:direct,True:2+costs[False]} if z in detours else {False:direct})
            length+=1
            if exceeded is None and max(costs.values())>distances[start]:
                exceeded=length
            prefix.update(detours.get(z,set()))
            z=w
        assert exceeded==overflow.get(start)
    return tuple({z:c*(1+p) for z,c in table.items() if z in enabled} for table in (first,second))
def check_arcs(f,row,inside,exits,plan,p,local,chains,singles=None,gates=None,credits=None):
    # Check arbitrary witnesses by graph incidence, not by regenerating
    # any shortest paths, colouring or greedy ordering.
    root=tuple(row['root_vertex'])
    count=defaultdict(int);used=defaultdict(set);outgoing=set()
    arcs=defaultdict(list)
    anchors=set(map(tuple,plan['anchors'] or []))
    assert anchors<=set(exits) and (f=='H')==(plan['anchors'] is not None)
    for a,b in plan['paths']:
        u,v=list(map(tuple,a)),list(map(tuple,b))
        z,w=v[0],v[-1]
        assert z!=w and u[0]==exits[z][0] and u[-1]==exits[w][0]
        assert set(u)<=inside and not set(v)&inside
        assert not (set(v[:-1]) & ({u[-1]}|neighbours(f,u[-1])))
        for path in (u,v):
            assert len(path)>1 and len(set(path))==len(path)
            assert all(t in neighbours(f,s) for s,t in zip(path[:-1],path[1:],strict=True))
        near={root}
        for _ in range(len(v)-2):
            near |= set().union(*(neighbours(f,t) for t in near))
        assert z not in near
        if f=='H':
            assert (w in anchors)!=(z in anchors)
            required=set(u[1:]+v[1:])
            assert len(required)==4 and not used[z]&required
            used[z]|=required
        else:
            assert len(u)==len(v)==2 and w[2]>z[2]
            assert w not in outgoing and not count[z]
            outgoing.add(w)
        count[z]+=1
        arcs[z].append((u,v))
    if f=='T':
        first={z:p*p/(1+p) for z in count}
        second={}
        if local:
            for site,path in plan['detours']:
                z=tuple(site);path=list(map(tuple,path))
                (a,b),=arcs[z];u,x=a;w=b[-1]
                assert exits[w]==[x,u] and z not in neighbours(f,root)
                assert len(path)==len(set(path))==4 and path[0]==w
                assert set(path[1:])==neighbours(f,z)-neighbours(f,u)-{u}
                assert all(t in neighbours(f,s) for s,t in zip(path[:-1],path[1:],strict=True))
                first[z]=(p**3+p*(p-p**3))/(1+p)
            for site,path in plan['alternate']:
                z=tuple(site);path=list(map(tuple,path))
                (a,b),=arcs[z];u,x=a
                assert exits[z]==[u,path[0]] and path[-1]==x
                assert set(path)<=inside-{u} and len(path)==len(set(path))
                assert all(t in neighbours(f,s) for s,t in zip(path[:-1],path[1:],strict=True))
                second[z]=p**len(path)/(1+p)
                if gates is not None:
                    second[z]=p*alternate_patch(inside,path[0],x,u,p)/(1+p)
        if chains:return check_routes(plan,arcs,first,second,p)
        return first,second
    if credits:
        assert set(credits)<={(z,b[-1]) for z,edges in arcs.items() for a,b in edges}
    if chains:return component_test(row,inside,exits,arcs,p,singles,gates,credits)
    first={z:sum((-1)**(j+1)*comb(k,j)*p**(4*j) for j in range(1,k+1))/2
           for z,k in count.items()}
    if local:
        for z,pairs in arcs.items():
            u=exits[z][0]
            if u==root or {a[1] for a,b in pairs}!=neighbours(f,u)&inside:continue
            if len(pairs)==1:
                first[z]=p**3/2
                continue
            assert len(pairs)==2 and {b[1] for a,b in pairs}==neighbours(f,z)-{u}
            l,r=[p**(len(b)-2) for a,b in pairs]
            both=conditional_mean(p,[l,r,1-(1-l)*(1-r)])
            i,j=[p**(len(a)-2) for a,b in pairs]
            first[z]=conditional_mean(p,[i*l*p,j*r*p,
                      i*(1-j)*l*p+(1-i)*j*r*p+i*j*both])/2
    return first,{}
def tail(n,k,p):
    a,b=p.numerator,p.denominator-p.numerator
    return F(sum(comb(n,j)*a**j*b**(n-j) for j in range(k+1,n+1)),p.denominator**n)
def transported(n,h,p,s,bound,cap,initial,observed):
    assert 0<=h<=n and 0<=bound<=initial
    r=(s/p)**h*((1-s)/(1-p))**(n-h)
    val=cap*(r*(bound/initial-tail(n,h,p))+tail(n,h,s))
    assert 0<=val<=F(observed,S)<val+F(1,S)
    return F(observed,S)
def tube_count(f,inside,root,parent,closed,width):
    def axes(v):
        o,x,y=v
        return [(y,-x),(x,-y),(x+y,x)] if f=='H' else [(-x,x+y),(x+y,-x),(-2*x-y,-x)]
    d=max(range(3),key=lambda i:abs(axes(parent)[i][0]))
    a,b=axes(parent)[d]
    def admissible(v):
        i,j=axes(v)[d]
        offset=round(F(i*b,a)) if a else 0
        return (v in inside and v!=closed and min(0,a)-width//2<=i<=max(0,a)+width//2
                and 0<=j-offset+width//2<width)
    if root==closed:return 0
    queue=[root];seen={root}
    for u in queue:
        for v in neighbours(f,u)-seen:
            if admissible(v):seen.add(v);queue.append(v)
    return len(seen) if parent in seen else 0
def dyadic_floor(z,e):
    # Use the integer part exactly and take 160-bit lower square roots
    # for the fractional part of this witness. No search is repeated.
    assert 0<=e<64 and 2**22%e.denominator==0
    x=z**int(e);e-=int(e)
    while e:
        z=F(isqrt((z.numerator<<320)//z.denominator),2**160)
        e*=2
        if e>=1:x*=z;e-=1
    return x
def grid(raw,base,upper,D):
    assert 0<raw<S
    m=round((float(upper)/float(base))**(1/D)*10**6)
    assert 10**6<=m<2*10**6 and base*F(m,10**6)**D==upper
    return F(m,10**6)

def five_sites(plan,inside,root,credits):
    """Validate both paths, the contact indices and the six possible ports."""
    out={}
    arcs=defaultdict(dict)
    for a,b in plan['paths']:
        arcs[tuple(b[0])][tuple(b[-1])]=(list(map(tuple,a)),list(map(tuple,b)))
    for site,pair1,pair2,d,side in plan['five']:
        z,l,r=map(tuple,(site,pair1,pair2))
        assert z not in out and l!=r and {l,r}==set(arcs[z])
        assert type(d) is int and d in (1,2) and type(side) is int and side in (0,1)
        arms=[]
        for y,length in ((l,d),(r,4-d)):
            assert (z,y) not in credits
            a,b=arcs[z][y]
            (u,v),=[t for dst,t in arcs[y].items() if dst!=z]
            assert len(a)==length+1 and len(b)==5-length and len(u)==len(b) and len(v)==len(a)
            arms.append((a+u[1:],b+v[1:]))
        path,exterior=[a[::-1]+b[1:] for a,b in zip(*arms,strict=True)]
        assert len(set(path))==len(set(exterior))==9 and root not in path
        sites=exterior[3],exterior[5]
        assert set(sites)==neighbours('H',z)-{path[4]} and side==int(sites[0]>sites[1])
        for i,v in enumerate(path):
            group=neighbours('H',v)&inside
            assert all(abs(i-j)==1 for j,t in enumerate(path) if t in group)
            assert len(group-set(path))<=int(i not in (4-d,4,8-d))
        blocked=(exterior[2],path[7] if d==1 else exterior[6])
        further=[]
        for y,t in zip(sites,blocked,strict=True):
            assert t in neighbours('H',y)-{z}
            g,=neighbours('H',y)-{t,z}
            assert g not in sites
            further.append((g,y))
        out[z]=(d,l,r,sites,tuple(further))
    return out

@lru_cache(maxsize=2)
def five_histograms(d):
    """Enumerate the 512 configurations separately for each complement partition."""
    def partitions(items):
        if not items:
            yield ()
            return
        v=items[0]
        for blocks in partitions(items[1:]):
            yield (v,*blocks)
            for j,t in enumerate(blocks):
                yield (*blocks[:j],t|v,*blocks[j+1:])
    sites=(0,4-d,4,8-d,8)
    ports=[1<<i for i in range(9) if i not in sites[1:4]]
    seen=set()
    for blocks in partitions([512,*ports]):
        source,=[b^512 for b in blocks if b&512]
        if not source:continue
        cliques=[b for b in blocks if b<512 and b.bit_count()>1]
        hist=[0]*320
        for mask in range(512):
            v=mask&source
            if not v:continue
            while True:
                old=v
                v|=((v<<1)|(v>>1))&mask
                for b in cliques:
                    if v&b:v|=b&mask
                if old==v:break
            state=sum((v>>j&1)<<i for i,j in enumerate(sites))
            hist[state*10+mask.bit_count()]+=1
        seen.add(tuple((i,c) for i,c in enumerate(hist) if c))
    return tuple(seen)

@lru_cache(maxsize=64)
def five_costs(d,s):
    # Average the actual component charge over all eight exterior bits.
    # For each interior reach pattern store six times the numerator.
    a,b=s.numerator,s.denominator-s.numerator
    mass=[a**k*b**(9-k) for k in range(10)]
    value=[[0]*32 for _ in range(3)]
    den=[0]*3
    for bits in range(256):
        n=bits.bit_count()
        weight=a**n*b**(8-n)
        first=(bits>>3&1)+2*(bits>>4&1)
        left=bits&15
        right=bits>>4
        for j in range(3):
            if not (j+1)&first:continue
            den[j]+=6*weight
            for state in range(32):
                if not state&4:continue
                size=1
                if state&2 and left>>d==(1<<(4-d))-1:
                    size+=1+int(left==15 and bool(state&1))
                if state&8 and right&((1<<d)-1)==(1<<d)-1:
                    size+=1+int(right==15 and bool(state&16))
                value[j][state]+=weight*(6//min(3,size))
    left,right=s**3*F(d,10),s**3/5
    cost=[F() for _ in range(4)]
    for hist in five_histograms(d):
        p=[0]*32
        for i,count in hist:p[i//10]+=count*mass[i%10]
        l,z,r=[sum(p[i] for i in range(32) if i&bit) for bit in (2,4,8)]
        assert z>0
        bonus=(left*l+right*r)/z
        cost[0]=max(cost[0],bonus)
        for j,row in enumerate(value):
            cost[j+1]=max(cost[j+1],bonus+F(sum(v*t for v,t in zip(p,row,strict=True)),den[j]*z))
    return left,right,tuple(cost)

@lru_cache(maxsize=512)
def five_price(cost,s,l,r):
    # Optimize the primal by fixing the double-availability mass. The
    # remaining two masses fill their individual ceilings in price order.
    t=2-s
    limit=min(1,t*l,t*r)
    cuts=(0,limit,(1-l)*t/(t-1),(1-r)*t/(t-1),(l+r-1)*t/s)
    result=F()
    for both in cuts:
        if not 0<=both<=limit:continue
        remaining=1-both
        total=both*cost[3]
        for v,bound in sorted([(cost[1],l),(cost[2],r)],reverse=True):
            used=min(remaining,bound-both/t) if v>cost[0] else 0
            remaining-=used
            total+=used*v
        result=max(result,total+remaining*cost[0])
    return result

def branch_price(cost,d,s,l,r,a,b):
    """Compare four primal objectives with the new constraints priced or unused."""
    unit=s*s*(1-s)**2/2
    right=unit if d==2 else s**3*(1-s)*(3-s**3)/6
    return min(five_price((cost[0],cost[1]-x,cost[2]-y,cost[3]-(x+y)/(2-s)),s,l,r)+a*x+b*y
               for x in (0,unit) for y in (0,right))

def branch_limit(z,v,w,s,tilt,types,weights):
    """With w closed, only two last-neighbour sites remain for this selector."""
    ring=neighbours('T',z)-neighbours('T',v)-{v}
    assert len(ring)==3 and w in ring
    pair=ring-{w}
    root_price=weights[types.index((0,v[2]-z[2]))]
    def cost(y,prev,length):
        return s**length*tilt**(y[2]-z[2])*weights[types.index((0,prev[2]-y[2]))]
    total=sum(cost(y,z,1) for y in pair)
    saving=F()
    for y in pair:
        t,=pair-{y}
        assert t in neighbours('T',y)
        outer=neighbours('T',y)-neighbours('T',z)-{z}
        c,=outer & neighbours('T',t)
        far,=[a for a in outer if a!=c and a not in neighbours('T',c)]
        assert len(outer)==3
        saving=max(saving,s*s*(cost(y,z,1)-cost(far,y,2)))
    return (1-s)/s*max(0,1-(total-saving)/root_price)

@lru_cache(maxsize=64)
def check_fan(s):
    # Direct probability comparison on five vertices, including u (bit 4).
    a,b=s.numerator,s.denominator-s.numerator
    masses=[a**k*b**(5-k) for k in range(6)]
    for extra in range(8):
        adj=[18,21,26,20,15]
        for bit,(i,j) in enumerate(((0,2),(1,3),(0,3))):
            if extra>>bit&1:
                adj[i]|=1<<j
                adj[j]|=1<<i
        for sources in range(1,16):
            u=both=opened=single=0
            for mask in range(32):
                live=mask&sources
                todo=live
                while todo:
                    bit=todo&-todo
                    new=adj[bit.bit_length()-1]&mask&~live
                    todo=(todo^bit)|new
                    live|=new
                m=masses[mask.bit_count()]
                u+=m*bool(live&16)
                ends=(live&9).bit_count()
                opened+=m*ends
                if not mask&16:
                    single+=m*ends
                    both+=m*(ends==2)
            assert both>=single-(1-s)*(opened-s*u)

def parent_prices(f,inside,s,records,dual,extras,fans=None,slopes=None,*,charges=None):
    # Start in probability units and divide by the old charge only at the end.
    first={(z,u):i for i,(z,u,*_) in enumerate(records)}
    assert len(first)==len(records)
    prices=[r[-1] for r in records]
    for z,u,cost in extras:
        prices[first[z,u]]+=cost
    seen=set()
    extra={a:val for kind,a,b,k,val in dual if kind=='branch'}
    used=set()
    for kind,a,b,k,val in dual:
        assert all(type(v) is int for v in (a,b,k,val)) and val>0 and k>=0
        assert 0<=a<len(records) and 0<=b<len(records) and a!=b
        assert (kind,a,b,k) not in seen
        seen.add((kind,a,b,k))
        ua,ca=records[a][1:3];ub,cb=records[b][1:3]
        if kind in ('fan','branch'):
            z=records[a][0]
            assert f=='T' and fans and z in fans and ca is not None and ub==ua and cb is None
            assert (kind,z) not in used
            used.add((kind,z))
            w,price,weight,limit=fans[z]
            assert k<len(records) and records[k][0]==w and records[k][2] is None
            gain=price*s*val/weight
            center=first[z,ca]
            adj=first[w,ca]
            if kind=='branch':
                assert limit is not None and val<=weight*limit
                inc=gain*s**3/(1+s*s)
                for index in (a,adj,k):prices[index]-=inc
                prices[center]+=inc
                continue
            assert val<=weight+extra.get(a,0)
            check_fan(s)
            diff=gain*(1-s**3/(1+s**2))
            prices[a]-=diff
            prices[adj]-=diff
            prices[center]+=diff-gain*s*(1-s)
            prices[b]+=gain*(1-s)
            prices[k]+=gain*(1-s)-diff
            continue
        assert ca is None
        if kind=='reach':
            assert cb is None and k<=len(inside)
            reach={ua}
            for _ in range(k):reach|=set().union(*(neighbours(f,v)for v in reach))&inside
            assert ub in reach
            prices[a]-=val*s**k
            prices[b]+=val
        elif kind in ('open','closed'):
            assert f=='T' and cb in neighbours(f,ub) and k==0 and ua==(cb if kind=='open' else ub)
            prices[a]+=val*(1-s)
            prices[b]-=val*(s if kind=='open' else 1)
        else:
            assert f=='T' and cb is None and ub in neighbours(f,ua) and k<len(records)
            assert records[k][1:3]==(ub,ua) and kind in ('lower','upper')
            sign=1 if kind=='upper' else -1
            prices[a]+=sign*val*s
            prices[b]-=sign*val
            prices[k]+=sign*val*(1+s if sign==1 else 1)
    raw=[max(F(0),c)/r[3] for c,r in zip(prices,records,strict=True)]
    if charges is not None:
        charges.extend(r[3]*v for r,v in zip(records,raw,strict=True))
    peak=max(raw) if slopes is None else max(v*k for v,k in zip(raw,slopes,strict=True))
    return sum(r[4]*r[3]*v for r,v in zip(records,raw,strict=True)),peak

def check_chord(pair,lo,rem,base,p,s,closed,e):
    # Verify an affine upper bound on the two endpoints independently
    # using the reciprocal and 160-bit roots. Convexity fills the interval.
    a,b=pair
    assert all(type(k) is int and k>=0 for k in pair) and rem>=0 and base>0
    a,b=F(a,2**96),F(b,2**96)
    old,new=(1-p,1-s) if closed else (F(1),F(1))
    u=min(p,lo+rem/(old*base))
    assert 0<=lo<=u and 0<s<p<1 and 1<=e<=2
    for z in (lo,u):
        if z:assert (a+b*(z-lo))*dyadic_floor(1/z,e)>=1
    return new*a,new*b/old

def row_proof(f,r,info,rows,shift=None,*,down=False,charge_plan=None):
    q,p=F(r['q']),F(r['p']);D=r['rate_scale']
    types=[tuple(x['entrance']) for x in r['rows']]
    w=list(map(F,r['factors']))
    assert 0<p<1 and q>1 and len(w)==len(rows)==4 and min(w)>0
    assert types==([(0,-1),(0,0),(1,0),(1,1)] if f=='H' else [(0,-2),(0,-1),(0,1),(0,2)])
    assert r['exit_rule']==('bk-induced-path-v1' if f=='H' else 'last-contact-cluster-v1')
    assert r['mask']['type']=='aligned'
    if info['kind']=='exit':
        assert r['verified'] and max(rows)<1
        maximum=max(a['weight_upper_num'] for a in r['rows'])
        t=grid(maximum,q**D,F(info['exp_rate']),D)
        h=(r['mask']['top']+1)*(1 if f=='H' else 2)
        assert max(rows)*t**h<1<=max(rows)*(t+F(1,10**6))**h
        return q
    proof=info['proof']
    if info['kind']=='two_step':
        assert f=='T' and proof['two_step_verified'] is True
        assert proof['one_step_verified'] is r['verified'] and list(map(tuple,proof['types']))==types
        assert rows==list(map(F,proof['one_step_upper']))
        assert len(proof['lower_matrix'])==len(proof['two_step_upper'])==len(rows)
        for i,source in enumerate(proof['lower_matrix']):
            lower=list(map(F,source)); rem=rows[i]-sum(lower)
            assert min(lower)>=0 and rem>=0
            inside,exits=support(f,r,r['rows'][i],full=True)
            root=tuple(r['rows'][i]['root_vertex'])
            sums=[F() for _ in types]
            for z,group in exits.items():
                for pos,u in enumerate(group):
                    allowed=inside-{group[0]} if pos else inside
                    seen={root} & allowed
                    layer=seen.copy()
                    distance=0
                    while layer and u not in seen:
                        layer=(set().union(*(neighbours(f,v) for v in layer)) & allowed)-seen
                        seen.update(layer)
                        distance+=1
                    if u in seen:
                        j=types.index((z[0],u[2]-z[2]))
                        sums[j]+=p**(distance+1)*(1-p if pos else 1)*q**z[2]*w[j]/w[i]
            assert sums==lower
            assert sum(a*b for a,b in zip(lower,rows,strict=True))+rem*max(rows)==F(proof['two_step_upper'][i])<1
        return q
    assert info['kind']=='reweighted'
    assert proof['one_step_verified']==r['verified']
    capped=proof.get('remainder_rule')=='max-over-selectors-v1'
    branches=proof.get('overlap_rule')=='contact-branch-caps-v1'
    profiles=branches or proof.get('overlap_rule')=='contact-profiles-v1'
    joint=proof.get('overlap_rule')=='contact-joint-reach-v1' or profiles
    local_paths=proof.get('overlap_rule')=='contact-local-paths-v1' or joint
    use_parents=proof.get('overlap_rule')=='contact-parent-relations-v1' or local_paths
    steps=proof.get('overlap_rule')=='contact-continuations-v1' or use_parents
    chains=proof.get('overlap_rule')=='contact-chains-v1' or steps
    local=proof.get('overlap_rule')=='local-steps-v1' or chains
    assert 'overlap_rule' not in proof or (local and capped)
    assert 'remainder_rule' not in proof or capped
    assert shift is None or capped
    witness=proof if shift is None else shift['selector_witness']
    assert use_parents==('parent_dual' in witness)
    if use_parents:assert len(witness['parent_dual'])==len(rows)
    loss=F(1) if shift is None or down else (1-F(shift['exit_occupation']))/(1-p)
    assert 0<loss<=1
    split=shift is not None and 'tube_transfer' in shift
    assert not use_parents or shift is None or split or down
    s=p if shift is None else F(shift['exit_occupation'])
    if down:
        assert branches and not split and 0<s<p and shift['grid']==2**96
        exponent=F(shift['exponent'])
        assert 1<=exponent<=2 and dyadic_floor(p,exponent)>=s
        assert len(shift['chords'])==len(shift['bridges'])==len(rows)
    elif shift is not None:
        assert 'chords' not in shift and p<s<1
    if split:
        s=F(shift['exit_occupation'])
        loss=F(1)
    if charge_plan is None:
        tube=read(proof['tubes'],proof['tubes_sha256'])
    else:
        # Generate the prices only. No probabilities or upper rows are
        # inferred in this mode; the priced sweep must check them separately.
        assert branches and shift is None and use_parents and not down
        tube=charge_plan[0]
        assert all(item['num']==0 for item in tube['selectors']) and not any(rows)
    assert tube['complete'] and tube['family']==f and F(tube['p'])==p and tube['scale']==S
    assert tube['method']=='site-selector-tubes-v1' and tube['exit_rule']==r['exit_rule']
    assert tube['frontier_pruning']=='none' and type(tube['width']) is int and tube['width']>0
    x=witness['multiplier'];t=F(witness['ratio'])
    assert len(x)==len(types)==len(witness['row_upper'])==len(rows)
    assert all(type(v) is int and v>0 for v in x) and q*t==F(witness['tilt'])>1
    assert tube['mask']==[r['mask'][k] for k in ('radius','bottom','top')]
    assert all(tuple(item['entrance']) in types for item in tube['selectors'])
    if 'bridges' in proof:assert len(proof['bridges'])==len(proof['saved_lower'])==len(types)
    for i,k in enumerate(types):
        old=F(0);new=F(0);worst=0;saved=F(0)
        records=[];extras=[]
        inside,parents_by_site=support(f,r,r['rows'][i],full=True)
        if split:
            parts=shift['tube_transfer'][i];pos=0
        singles={} if steps else None
        gates={} if local_paths else None
        plan=shift['bridges'][i] if down else proof['bridges'][i] if 'bridges' in proof else {}
        law=s if down else p
        assert ('joint' in plan)==(joint and f=='H') and ('overflow' in plan)==(joint and f=='T')
        assert ('five' in plan)==(profiles and f=='H') and ('fans' in plan)==(profiles and f=='T')
        credits={(tuple(z),tuple(y)):F(c) for z,y,c in plan.get('joint',())}
        assert len(credits)==len(plan.get('joint',()))
        overflow={tuple(z):k for z,k in plan.get('overflow',())}
        discount,secondary=(check_arcs(f,r['rows'][i],inside,parents_by_site,plan,law,local,chains,singles,gates,credits)
                            if 'bridges' in proof else ({},{}))
        detours={tuple(z):list(map(tuple,path)) for z,path in plan.get('detours',())} if steps else {}
        alternates={tuple(z):list(map(tuple,path)) for z,path in plan.get('alternate',())}
        root=tuple(r['rows'][i]['root_vertex'])
        five=five_sites(plan,inside,root,credits) if 'five' in plan else {}
        fans={}
        fan_sites=set(map(tuple,plan.get('fans',())))
        assert len(fan_sites)==len(plan.get('fans',()))
        links=defaultdict(list)
        for a,b in plan.get('paths',()):
            z,y=tuple(b[0]),tuple(b[-1])
            if (z,y) in credits:links[z].append((y,len(a)-1,credits[z,y]))
        expected={(z,u) for z,group in parents_by_site.items() for u in group}
        for item in tube['selectors']:
            if tuple(item['entrance'])!=k:continue
            z,u=tuple(item['site']),tuple(item['parent'])
            expected.remove((z,u))
            j=types.index((z[0],u[2]-z[2]))
            assert tuple(item['target'])==types[j]
            first=parents_by_site[z][0]
            assert item['closed']==(None if u==first else list(first))
            assert 0<=item['num']<=S
            prob=F(item['num'],S)*(1-p if item['closed'] is not None else 1)*loss
            rebate=(discount if u==first else secondary).get(z,0)
            old+=prob*q**z[2]*w[j]/w[i]
            saved+=prob*q**z[2]*w[j]/w[i]*rebate
            if split:
                c=None if u==first else first
                start=tuple(r['rows'][i]['root_vertex'])
                count=tube_count(f,inside,start,u,c,tube['width'])
                assert count or not item['num']
                endpoints=1 if u==start else 2
                prob=transported(max(0,count-endpoints),parts['cutoffs'][pos],p,s,F(item['num'],S),
                                 s**endpoints,p**endpoints,parts['upper_num'][pos])
                if c is not None:prob*=1-s
                pos+=1
            charge=1-rebate
            price=(q*t)**z[2]*w[j]*x[j]/w[i]
            if steps and u==first and z in discount:
                def successor(y,z=z,j=j,w=w):
                    k=types.index((y[0],z[2]-y[2]))
                    return s*(q*t)**y[2]*w[k]*x[k]/((q*t)**z[2]*w[j]*x[j])
                if z in five:
                    d,l,h,sites,further=five[z]
                    left,right,cost=five_costs(d,s)
                    if branches:
                        second=[]
                        for g,y in further:
                            idx=types.index((g[0],y[2]-g[2]))
                            second.append(s*s*(q*t)**(g[2]-z[2])*w[idx]*x[idx]/(w[j]*x[j]))
                        charge=branch_price(cost,d,s,*map(successor,sites),*second)
                    else:
                        charge=five_price(cost,s,*map(successor,sites))
                    extras.extend([(l,parents_by_site[l][0],-price*left),(h,parents_by_site[h][0],-price*right)])
                elif f=='H':
                    sites=neighbours(f,z)-{u}
                    reserved=sum(c for _,_,c in links[z])
                    for y,d,c in links[z]:
                        # Harris and the all-open path give the same sharp
                        # ratio as the independent finite wiring calculation.
                        gain=price*c*s**d/(1+s**(d-1))
                        extras.extend([(z,u,-gain),(y,parents_by_site[y][0],-gain)])
                    step=singles[z]
                    parameter=law
                    if local_paths and z in gates:
                        degree,first_gain,both_gain=gates[z]
                        g=sum(s*(1-s)**i0 for i0 in range(degree))
                        single_mass=(1-g)/(1+g*(1-s))
                        rebate+=single_mass*(first_gain-rebate)
                        step+=single_mass*(both_gain-step)
                        parameter=s
                        charge=1-rebate
                    gap=step-rebate
                    assert len(sites)==2 and gap>=0 and charge>=reserved
                    if gap*(2-parameter)<=parameter*(1-step-reserved):
                        both_cap=(sum(map(successor,sites))-1)*(2-parameter)/parameter
                        charge=min(charge,1-step+gap*both_cap)
                elif z in detours:
                    w0,y1,y2,y3=detours[z]
                    assert w0 in neighbours(f,u)&neighbours(f,z)
                    blocked=1-s
                    miss=blocked+s*blocked*(successor(y2)+successor(y3))+s*s*blocked*successor(y3)
                    if use_parents:
                        assert parents_by_site[w0][1]==u
                        extra=min(s-s**3,miss-blocked)
                        if local_paths:
                            for y,other in ((y2,y3),(y3,y2)):
                                ring=neighbours(f,y)-neighbours(f,z)-{z}
                                common,=ring & neighbours(f,other)
                                far,=[v for v in ring if v!=common and common not in neighbours(f,v)]
                                assert len(ring)==3
                                idx=types.index((far[0],y[2]-far[2]))
                                far_price=s**2*(q*t)**(far[2]-z[2])*w[idx]*x[idx]/(w[j]*x[j])
                                extra=min(extra,miss-blocked-s**3*blocked*(successor(y)-far_price))
                        extras.append((w0,u,extra*(q*t)**z[2]*w[j]*x[j]/w[i]))
                        charge=blocked
                    else:charge=min(charge,s*blocked+(1-s)*miss)
                assert charge>0 and (z in five or charge<=1-rebate)
            if joint and f=='T':
                if u!=first and z in alternates and z in detours:
                    path=alternates[z]
                    d=len(path)-1
                    w0=detours[z][0]
                    assert z in discount and z in secondary and 1<=d<=3
                    assert path[0]==u and parents_by_site[w0]==[path[-1],first]
                    if z in fan_sites:
                        assert first!=root and d==3 and neighbours('T',first)&inside==set(path)
                        limit=branch_limit(z,u,w0,s,q*t,types,[a*b for a,b in zip(w,x,strict=True)]) if branches else None
                        fans[z]=(w0,price,x[j],limit)
                    gain=price*s**(d+1)/(1+s**(d-1))
                    charge=1
                    extras.extend([(z,u,-gain),(w0,path[-1],-gain),(z,first,gain),(w0,first,-gain)])
                if z in overflow:charge+=s**overflow[z]
            if use_parents:
                records.append((z,u,None if u==first else first,q**z[2]*w[j]/w[i],prob,
                                charge*price))
            new+=prob*charge*(q*t)**z[2]*w[j]*x[j]/(w[i]*x[i])
            worst=max(worst,(charge if capped else 1)*t**z[2]*x[j]/x[i])
        assert not expected and rows[i]>=old and fans.keys()==fan_sites
        assert five.keys()<=discount.keys()
        slopes=None
        if down:
            slopes=[]
            for j,(entry,line) in enumerate(zip(records,shift['chords'][i],strict=True)):
                z,u,c,base,prob,cost=entry
                lo=prob/(1-p) if c is not None else prob
                fixed,slope=check_chord(line,lo,rows[i]-old,base,p,s,c is not None,exponent)
                records[j]=(z,u,c,base,fixed,cost)
                slopes.append(slope)
        if use_parents:
            charges=[] if charge_plan is not None else None
            total,peak=parent_prices(f,inside,s,records,witness['parent_dual'][i],extras,fans,slopes,
                                     charges=charges)
            if charge_plan is not None:charge_plan[1].append([v/x[i] for v in charges])
            new,worst=total/x[i],peak/x[i]
        if shift is None:
            assert rows[i]-old==F(proof['remainder'][i])
            if 'bridges' in proof:assert saved==F(proof['saved_lower'][i])
        rem=rows[i]-old
        if split:
            assert pos==len(parts['cutoffs'])==len(parts['upper_num'])
            W=sum(q**site[2]*max(w[types.index((site[0],u[2]-site[2]))] for u in parents)/w[i]
                  for site,parents in parents_by_site.items())
            rem=transported(len(inside)-1,shift['cutoffs'][i],p,s,rem,s*W,p*W,parts['remainder_upper_num'])
        assert new+rem*worst==F(witness['row_upper'][i])<1
    return q*t

def balanced_survival(f,w,co,upper):
    D=3 if f=='T' else 1
    u,v=F(w['occupation']),F(w['primitive'])
    assert 0<u<1 and 0<v<1
    if 'secant' in w:
        sec=w['secant'];l,h=sec['lower_source'],sec['upper_source']
        p,a,d,m=co[l];r,_,e,n=co[h]
        assert m==n==sec['period_sites'] and d==e==D and upper[l][1]==upper[h][1]
        assert F(sec['primitive'])==v
        for x,y,z in ((u,p,r),(1-u,1-p,1-r)):
            assert v<=a*(x/y)**m*dyadic_floor(a/upper[h][0]*(z/y)**m,F(sec['exponent']))
    else:
        p,a,d,m=co[w['source']]
        assert D==d
        if 'cut_sixteenths' in w:
            b=w['cut_sixteenths'];L=16*m
            assert u<p and L*p<b<=L
            if b<L:assert (p*L/b)**b*((1-p)*L/(L-b))**(L-b)<a**16
            assert v**16<=(a**16*(u/p)**b*((1-u)/(1-p))**(L-b))
        elif 'power' in w:
            t=F(w['power'])
            assert 0<t<=1 and dyadic_floor(1/p,t)>=1/u and dyadic_floor(a,t)>=v
        else:assert p==u and v==a
    return u,v**D

def base_survival(rec,co,upper,secants):
    """Check the original quotient metadata separately from any transported bound."""
    v,a,g,_=co[rec['cover']]
    target=1-F(rec['exit_occupation'])
    assert F(rec['cover_occupation'])==v and F(rec['target_occupation'])==target
    assert F(rec['rho_lower_per_B'])==a**g
    if 'cover_secant' not in rec:
        assert v<=target
        return a**g
    sec=rec['cover_secant']
    assert secants and sec['lower_source']==rec['cover']
    z=dict(occupation=str(target),primitive=sec['primitive'],secant=sec)
    return balanced_survival(rec['cover_family'],z,co,upper)[1]

def main(filename):
    raw=Path(filename).read_bytes(); doc=json.loads(raw)
    assert doc['method']=='site-plane-crossover-cover-v1' and doc['verified'] is True
    sources=doc['sources']; ex={};co={};upper={}
    for path,info in sources.items():
        data=read(path,info['sha256']);f=data['family'];D=3 if f=='T' else 1
        assert f in ('H','T') and f==info['family']
        if info['kind']=='cover':
            assert data['method']=='site-transverse-cover-v1' and data['mode']=='site'
            assert data['frontier_pruning']=='none' and F(data['macroscopic_B_per_period'])==F(1,D)
            assert F(info['occupation'])==F(data['p']) and 0<F(data['p'])<1
            assert data['topology']=='quotient-by-WA' and data['operator']=='transpose-wired-survival'
            assert data['period_sites']==data['width']*(2 if f=='H' else 1)>0
            a=F(float.fromhex(data['rho_lower_hex']))
            assert 1/a**D==F(info['exp_rate']) and 0<a<1
            co[path]=F(data['p']),a,D,data['period_sites']
            upper[path]=F(float.fromhex(data['rho_upper_hex'])),data['geometry_sha256']
            assert a<=upper[path][0]<1
        else:
            r,=data['results'].values()
            assert data['method']=='site-finite-box-v2' and r['complete'] and r['scale']==S
            assert F(info['occupation'])==F(r['p'])
            assert r['frontier_pruning']=='none' and r['rate_scale']==D
            if info['kind']=='reweighted' and 'bridges' in info['proof']:
                overlap=info['proof'].get('overlap_rule')
                branches=overlap=='contact-branch-caps-v1'
                profiles=branches or overlap=='contact-profiles-v1'
                joint=profiles or overlap=='contact-joint-reach-v1'
                assert branches==doc.get('branch_caps',False)
                assert profiles==doc.get('contact_profiles',False)
                assert joint==doc.get('joint_contacts',False)
                assert (joint or overlap=='contact-local-paths-v1')==doc.get('local_paths',False)
            rows=[F(x['weight_upper_num'],S) for x in r['rows']]
            assert len(rows)==4 and (max(rows)<1)==r['verified']
            tilt=row_proof(f,r,info,rows)
            if info['kind']!='exit':assert tilt**D==F(info['exp_rate'])
            ex[path]=F(r['p']),tilt,D,f,r
        del data
    for key in ('g_minus','g_plus'):
        rec=doc[key];p,q,d,f,r=ex[rec['exit']];v,a,g,m=co[rec['cover']]
        assert (f=='H')==(key=='g_minus') and d*g==3
        assert rec['sign']==('positive' if f=='H' else 'negative')
        assert rec['exit_family']==f and rec['cover_family']==sources[rec['cover']]['family']
        assert F(rec['exit_occupation'])==p
        assert F(rec['exp_lower_rate'])==q**d
        factor=base_survival(rec,co,upper,doc.get('cover_secants',False))
        val=q**d*factor
        assert val==F(rec['exact_product'])>1
        if 'extension' in rec:
            x=rec['extension'];s=F(x['exit_occupation']);u=1-s
            q=F(r['q'])
            info=sources[rec['exit']]
            capped=info.get('proof',{}).get('remainder_rule')=='max-over-selectors-v1'
            assert ('selector_witness' in x)==capped
            saving=info.get('proof',{}).get('saved_lower',['0']*4)
            assert s>p and F(x['cover_occupation'])==u
            assert x['period_sites']==m and x['scale']==S
            z=F(x['tilt']);types=[tuple(row['entrance']) for row in r['rows']]
            w=dict(zip(types,map(F,r['factors']),strict=True))
            split='tube_transfer' in x
            assert split==doc.get('tube_shift',False)
            for i,row in enumerate([] if split else r['rows']):
                n=row['vertices'];k=x['cutoffs'][i];R=F(row['weight_upper_num'],S)
                W=sum(q**site[2]*max(w[site[0],u[2]-site[2]] for u in parents)/w[types[i]]
                      for site,parents in support(f,r,row).items())
                likelihood=(s/p)**k*((1-s)/(1-p))**(n-k)
                U=likelihood*min(R,W)+W*(tail(n,k,s)-likelihood*tail(n,k,p))
                if capped:
                    assert 0<U<=F(x['raw_row_upper_num'][i],S)<U+F(1,S)
                else:
                    U-=F(saving[i])
                    assert 0<U<=F(x['row_upper_num'][i],S)<U+F(1,S)
                    assert z>=q and U*(z/q)**((r['mask']['top']+1)*(1 if f=='H' else 2))<1
            if capped:
                upper_rows=([F(t['weight_upper_num'],S) for t in r['rows']] if split
                            else [F(n,S) for n in x['raw_row_upper_num']])
                assert z==row_proof(f,r,info,upper_rows,x)
            lower=F(x['rho_lower_per_B'])
            assert 0<lower<1
            if 'cover_secant' in x:
                assert doc['cover_secants']
                sec=x['cover_secant']
                moved=dict(occupation=str(u),primitive=sec['primitive'],secant=sec)
                assert lower==balanced_survival(rec['cover_family'],moved,co,upper)[1]
            elif u<v:
                b=x['cover_cut_sixteenths'];L=16*m
                assert L*v<b<=L
                if b<L:assert (v*L/b)**b*((1-v)*L/(L-b))**(L-b)<a**16
                assert lower**16<=(a**16*(u/v)**b*((1-u)/(1-v))**(L-b))**g
            else:assert lower==a**g
            val=z**d*lower
            assert val==F(x['exact_product'])>1
            p=s
        assert F(doc['p_star']['lower' if f=='H' else 'upper'])==(p if f=='H' else 1-p)
        print(key,'product',val,'margin',float(val-1))
    assert 0<F(doc['p_star']['lower'])<F(doc['p_star']['upper'])<1
    c=doc['a_star']
    assert 0<F(c['lower'])<F(c['upper'])
    with localcontext() as ctx:
        ctx.prec=75
        for part in ('lower','upper'):
            pair=c[part+'_sources'];X=[]
            for f in ('H','T'):
                info=sources[pair[f]]
                assert (info['kind']=='cover')==(part=='lower')
                assert info['family']==f and info['occupation']==pair['occupation_'+f]
                assert info['exp_rate']==pair['exp_rate_'+f]
                X.append(F(info['exp_rate']))
            total=F(pair['occupation_H'])+F(pair['occupation_T'])
            assert (total<=1 if part=='lower' else total>=1)
            y=(max if part=='lower' else min)(X)
            if part=='lower' and 'balance_lower' in c:
                assert doc['balance_rates']
                (p,h),(r,t)=[balanced_survival(f,c['balance_lower'][f],co,upper) for f in ('H','T')]
                assert p+r==1 and 1/min(h,t)<y
                y=1/min(h,t)
            if part=='upper' and 'balance_upper' in c:
                assert doc['balance_rates']
                b=c['balance_upper'];f=b['power_family'];g={'H':'T','T':'H'}[f]
                rate=F(b['exp_rate']);e=F(b['exponent']);s=F(b['exit_occupation'])
                assert rate>y and e>=1 and 0<s<1
                assert dyadic_floor(F(pair['occupation_'+f]),e)>=1-s
                assert dyadic_floor(F(pair['exp_rate_'+f]),e)>=rate
                p,_,D,other,r=ex[pair[g]]
                assert g==other and p<s and 'tube_transfer' in b
                rows=[F(row['weight_upper_num'],S) for row in r['rows']]
                q=row_proof(g,r,sources[pair[g]],rows,b)
                assert q**D>rate
                y=rate
            if part=='upper' and 'power_upper' in c:
                assert doc['selector_power'] and doc['branch_caps'] and doc['balance_rates']
                move=c['power_upper']
                f=move['family'];g={'H':'T','T':'H'}[f]
                a,b=move['down'],move['up']
                rate=F(move['exp_rate'])
                assert F(a['exit_occupation'])+F(b['exit_occupation'])==1 and rate>y
                for family,step,falling in ((f,a,True),(g,b,False)):
                    path=pair[family]
                    initial,_,D,other,r=ex[path]
                    assert family==other and sources[path]['kind']=='reweighted'
                    if not falling:
                        delta=(F(step['exit_occupation'])-initial)*doc['shift_grid']
                        assert 'tube_transfer' in step and delta>0 and delta.denominator==1
                    rows=[F(row['weight_upper_num'],S) for row in r['rows']]
                    q=row_proof(family,r,sources[path],rows,step,down=falling)
                    assert (q**D==rate if falling else q**D>rate)
                y=rate
            assert c[part+'_exact']==f'1/log({y})'
            value=1/(Decimal(y.numerator)/Decimal(y.denominator)).ln()
            error=value-Decimal(c[part]) if part=='lower' else Decimal(c[part])-value
            assert 0<error<=Decimal('1e-12')
            print('a',part,value)
    print('checked',doc['p_star'],filename,hashlib.sha256(raw).hexdigest())
if __name__=='__main__':main(sys.argv[1])
