exec(open('explore.py').read().split("if __name__")[0])
def facets(points):
 p=sorted(set(points))
 def cross(a,b,c):
  return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
 def chain(x):
  c=[]
  for v in x:
   while len(c)>=2 and cross(c[-2],c[-1],v)<=0:c.pop()
   c.append(v)
  return c[:-1]
 H=chain(p)+chain(p[::-1])
 return [(d-b,a-c,(d-b)*a+(a-c)*b) for (a,b),(c,d) in zip(H,H[1:]+H[:1])]
def exterior(ke):
 z=facets([p for p,t in ke.items()if t>0])
 return [p for p in ke if not all(a*p[0]+b*p[1]<=c for a,b,c in z)]
if __name__=='__main__':
 E=exterior(K)
 print('outside',len(E),[(p,'%.5g'%float(K[p])) for p in E],flush=True)
 print('cost',float(-sum(K[p]for p in E)/sum(K.values())))
 print('min max',float(min(-K[p]for p in E)),float(max(-K[p]for p in E)))
