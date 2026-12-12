exec(open('explore.py').read().split("if __name__")[0])
import subprocess
def submit(cases,full=1):
 lines=[]
 for k,(nm,r,m,ke)in enumerate(cases):
  p=[256*i+j for (i,j),t in ke.items()if t>0];n=[256*i+j for (i,j),t in ke.items()if t<0]
  lines.append(' '.join(map(str,[r,m,full,k,len(p),len(n),*p,*n])))
 q=subprocess.Popen(['./survey'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
 out=q.communicate('\n'.join(lines)+'\n')[0]
 assert q.returncode==0
 for line in out.splitlines():
  k,*vals=map(int,line.split())
  print(cases[k][0],*vals,flush=True)
if __name__=='__main__':
 cut={k:v for k,v in K.items() if k!=(17,-33)}
 cases=[('single',r,m,cut)for r in [0,1296] for m in [0,1]]
 for e in range(15,5,-1):
  for mode in ['all','neg']:
   kept={k:v for k,v in K.items()if abs(v)>=F(1,10**e)or(mode=='neg' and v>0)}
   cases.extend((mode+str(e),0,m,kept)for m in [0,1])
 submit(cases)
