import os,time
exec(open('band_check.py').read())
read(Path(os.environ['ROOT']))
cases={
'160':['1.6','2.0799995','1/3',128,True,'.125',144,4,4,['.25','.7']],
'200':['2','1.9999995','1/3',16,False,'.12',64,2,4,[]],
}
def run(key,params):
    case=Case(*params)
    t=time.time()
    l=cover_low(case.t,case.points,case.mass,case.start,N=160)
    print(key,'low',len(l),time.time()-t,flush=True)
    c=case.cover(verbose=True)
    print(key,'core',len(c),max(r[3] for r in c),time.time()-t,flush=True)
    data={'params':params,'N':160,'low':l,'core':c}
    Path(key+'.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':
 for k in sys.argv[1:]:
    try:run(k,cases[k])
    except ValueError as e: print(e,flush=True)
