"""Translate necessary mass tests to exact timing-grid sensitivity."""
from timing import *
def run():
    source=json.loads((ART/'speed.json').read_text())
    raw=json.loads((ART/'ModelAveraged.json').read_text())
    den,nodes=raw['M1'];X=[F(t,den) for t in nodes]
    edges=[X[0]]+[(x+y)/2 for x,y in zip(X,X[1:])]+[X[-1]]
    a=raw['pdf_M1'][1];b=raw['sum_pdf2D_M2M1_over_M2'][1]
    T,U=tails(a),tails(b)
    def moments(z):
        return dict(mean=str(sum(x*w for x,w in zip(X,z))/sum(z)),median=str(next(x for x,v in zip(X,accumulate(z)) if 2*v>=sum(z))))
    def node(t):
        j=bisect_left(X,t); i=bisect_left(edges,t)-1
        return [bounds(y) for y in (T[j],U[j],U[j]-T[j],U[i+1]-T[i],U[i]-T[i+1])]
    shifts={str(m):[node(F(m+r,100)) for r in range(5)] for m in source['masses']}
    grid={}
    for row in source['rows']:
        p=row['parameters']
        m=100*(F(p['m'])+F('.0000005'))
        assert m.denominator==1
        key=str(F(p['a']))
        val=1000*F(p['q']);assert val.denominator==1
        grid.setdefault(key,dict(right=p['b'],excluded_per_mille={} ))['excluded_per_mille'][str(m)]=int(val)
    for key,row in grid.items():
        assert list(map(int,row['excluded_per_mille']))==source['masses']
        def mass(q):
            cand=[int(m) for m,z in row['excluded_per_mille'].items() if z>=q*1000]
            if q==F(1,3) and F(key)>=F('1.588'):cand.append(208)
            return min(cand,default=None)
        row['min_certified_mass_hundredths']={str(q):mass(q) for q in [F(1,3),F('.35'),F('.38')]}
    save('inference',dict(attribution=ATTR,scale=10**12,moments_A=moments(a),moments_B=moments(b),
         columns=['A','B','B-A','Bmin-Amax','Bmax-Amin'],offsets_hundredths=list(range(5)),
         static_mass_hundredths=shifts,grid=grid))
    for k,v in grid.items(): print(k,v['min_certified_mass_hundredths'])
    for m in [195,200,204,205,206,207,208]:
        print(m,[round(x[0]/1e10,5) for x in shifts[str(m)][0]])
if __name__=='__main__':run()
