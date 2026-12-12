"""Check the response bounds independently of the floating-point search."""
import gzip
import json
import math
import os
import sys
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from edges import choices, blend, envelope, partition
from exact import HASH, CD, DEN, OBS, GRID, Data, K, mag, scale, add, forward, scalar, squaremax

if not __debug__:raise RuntimeError('Run with assertions enabled.')
SCORE=10**10
assert OBS%(CD*DEN)==0 and OBS%GRID==0

def floor(a):return math.floor(SCORE*a)
def ceiling(a):return math.ceil(SCORE*a)

def sn_dot(data,ws,den):
    cw=data.dot(ws)
    a=sum((lo if w>=0 else hi)*w for w,(lo,hi) in zip(ws,data.obs))
    b=sum(w*v for w,v in zip(ws,cw))
    return 2*F(a,den*OBS)-F(b,CD*den**2),cw

def dual(data,r,E,free,baseline=None,den=DEN):
    assert set(r)=={'ws','wb','al'}
    ws=r['ws'];wb=r['wb'];al=r['al']
    assert type(wb)==type(al)==list and len(wb)==len(al)==6
    assert all(type(w)==int for w in wb)
    assert sum(wb)==0 if free else sum(wb)>=0
    assert E is not None or wb==[0]*6
    val,cw=sn_dot(data,ws,den)
    agg=[0]*(data.N+1)
    for i,w in zip(data.ids,ws):agg[i]+=w
    assert agg[-1]==sum(wb)
    terms=[];loss=F(0);tiny=F(1,1000 if den==DEN else 20)
    for j,(u,amounts,y,v) in enumerate(zip(wb,al,data.y,data.v)):
        if not u:
            assert amounts==[]
            continue
        d=int(u<0)
        edge=blend(envelope(E[j][d],d))
        assert edge and type(amounts)==list and len(amounts)==len(edge)
        assert all(type(a)==int and a*u>0 for a in amounts)
        assert sum(amounts)==u
        val+=scalar(y,v,F(u,den))
        residuals=[];rows=[]
        for (i,weight),a in zip(edge.items(),amounts):
            agg[i]+=a
            q=mag(F(a,u)/weight)
            val+=scale(q,F(2*a,den))[0]
            row=data.col[i];rows.append(row)
            o=scale(data.obs[row],F(1,OBS))
            v0=F(cw[row],CD*den)
            residuals.append(add((o[0]-v0,o[1]-v0),scale(q,-1)))
        if u>0 and len(rows)>1:
            assert len(rows)==2
            diff=add(residuals[0],scale(residuals[1],-1))
            coef=F(u,den)/(4*K[0])
            loss+=coef*(1+1/tiny)*squaremax(diff)
            terms.append((rows[0],rows[1],coef*(1+tiny)))
    cum=0
    for w in agg[:-1]:
        cum+=w
        assert cum>=0
    assert cum==0
    C=data.C
    def covdiff(a,b,c,d):
        return F(int(C[a,c])-int(C[a,d])-int(C[b,c])+int(C[b,d]),CD)
    ratio=max((sum(abs(covdiff(a,b,c,d))*q for c,d,q in terms) for a,b,_ in terms),default=F(0))
    if ratio>1 and baseline:
        # Interpolate two admissible duals to reduce the curvature cost.
        alt=dict(ws=[4*w+v for w,v in zip(ws,baseline)],wb=[4*u for u in wb],
                 al=[[4*a for a in amounts] for amounts in al])
        return dual(data,alt,E,free,None,5*DEN)
    assert ratio<=1
    return floor(val-loss),ceiling(ratio),ceiling(loss)

def sn_upper(data,r,free):
    t=r['t'];M=r['M'];rd=r['rd'];ws=r['ws']
    assert type(t)==list and len(t)==data.N and t==sorted(t)
    assert all(type(x)==int for x in t+[M,rd])
    assert rd>0 and (free or rd>=145*GRID)
    cw=data.dot(ws)
    x=t+[M]
    tilde=error=0
    for i,(lo,hi),w,c in zip(data.ids,data.obs,ws,cw):
        a=x[i]*(OBS//GRID)
        v=c*(OBS//(CD*DEN))
        tilde+=(2*((hi if w>=0 else lo)-a)-v)*w
        error+=max((lo-a-v)**2,(hi-a-v)**2)
    return F(tilde,DEN*OBS)+F(error,OBS*OBS)/data.eta

def upper(data,r,E,free):
    assert set(r)=={'t','M','rd','ws','edges'}
    val=sn_upper(data,r,free)
    t=r['t'];M=r['M'];rd=r['rd']
    endpoints=r['edges']
    assert type(endpoints)==list and len(endpoints)==6
    cache={}
    def dist(k):
        if k not in cache:cache[k]=forward(t[k],M,rd)
        return cache[k]
    errors=[];selected=[]
    for j,(pair,pick,y,v) in enumerate(zip(E,endpoints,data.y,data.v)):
        assert type(pick)==list and len(pick)==2
        limits=[];atoms=[]
        for d,k in enumerate(pick):
            assert type(k)==int and 0<=k<len(pair[d])
            e=pair[d][k]
            if not e:
                assert j==5 and not d and dist(data.N-1)[1]<10**6
                limits.append([F(10**6)]*2)
                atoms.append(None)
                continue
            a=blend(e)
            limits.append([sum(w*dist(i)[side] for i,w in a.items()) for side in range(2)])
            atoms.append([str(e[3]),str(e[4]),str(e[2])])
        hi,lo=limits
        # The limits need not be extremal. The selected value is between them.
        err=tuple(min(hi[s],max(lo[s],y))-y for s in range(2))
        assert err[0]<=err[1]
        val+=squaremax(err)/v;errors.append(err)
        selected.append({'bounds':atoms,'residual':[floor(err[0]),ceiling(err[1])]})
    for k,(_,b,kind) in enumerate(data.bao):
        if k in data.dm:continue
        predicted=F(b)
        for i,e,v in zip(data.dm,errors,data.v):
            predicted+=scale(e,data.cov[k][i]/v)[0]
        assert predicted>0
    return ceiling(val),selected

def check_tree(data,tree,E,free,baseline):
    if 'cut' not in tree:
        yield dual(data,tree,E,free,baseline)
        return
    assert set(tree)=={'cut','kids'} and type(tree['kids'])==list and len(tree['kids'])==2
    for sub,child in zip(tree['kids'],partition(E,tree['cut'])):
        yield from check_tree(data,sub,child,free,baseline)

def verify(data,record):
    assert record['kind']=='response.mean.v1'
    mode=record['mode'];h=record['h'];bias=record['bias']
    E=choices(data.z,data.centers,h,bias,mode)
    sn,_,_=dual(data,record['sn'],None,False)
    exterior=sn+floor(min(y*y/(4*v) for y,v in zip(data.y,data.v)))
    res=dict(mode=mode,h=h,bias=bias,sn_floor=sn,support_counts=[[len(a),len(b)] for a,b in E])
    for key,free in [('free',True),('long',False)]:
        r=record[key]
        hi,selected=upper(data,r['upper'],E,free)
        assert hi<=exterior
        leaves=list(check_tree(data,r['tree'],E,free,record['sn']['ws']))
        lo=min(a for a,b,c in leaves)
        assert lo<=hi
        res[key]=dict(lower=lo,upper=hi,rd=r['upper']['rd'],M=r['upper']['M'],leaves=len(leaves),
                      ratio_upper=max(b for a,b,c in leaves),loss_upper=max(c for a,b,c in leaves),
                      selected=selected)
        print(mode,h,bias,key,len(leaves),lo/SCORE,hi/SCORE,'ratio',res[key]['ratio_upper']/SCORE,flush=True)
    a=res['long'];b=res['free']
    res['delta']=[max(0,a['lower']-b['upper']),a['upper']-b['lower']]
    print('delta',*(v/SCORE for v in res['delta']),flush=True)
    return res

def read(path):
    def unique(pairs):
        out=dict(pairs)
        assert len(out)==len(pairs)
        return out
    with gzip.open(path,'rt') as f:return json.load(f,object_pairs_hook=unique)

if __name__=='__main__':
    assert len(sys.argv)>1
    data=Data(os.environ['ROOT'])
    print('SN covariance eigenvalue lower bound',float(data.eta),flush=True)
    for path in sys.argv[1:]:
        res=verify(data,read(path))
        summary=dict(inputs=HASH,score_denominator=SCORE,rd_M_denominator=GRID,profile=res)
        target=Path(path).with_suffix('').with_suffix('.checked.json')
        if target.exists():
            assert json.loads(target.read_text())==summary
        else:
            target.write_text(json.dumps(summary,indent=2)+'\n')
