exec(compile(open("outer_probe.py").read(),"outer_probe.py","exec"), {"__name__":"__main__"})

exec(open('pgen.py').read().split("if __name__=='__main__'")[0])
suite=[('wide','1.65','11.5','.1',['1.5','2.8','4.2']),
       ('near','1.61','10.1','.095',['1','1.8','2.5','3.6'])]
ok=[]
for tag,t,ph,z,g in suite:
    try:
        run(tag,t,ph,start=z,radial=96,sub=3,count=5,gaps=g)
        ok.append(tag)
    except ValueError as e:print(e,flush=True)
if ok:
    cases=[json.loads(Path('press_'+tag+'.json').read_text()) for tag in ok]
    record=dict(scale=str(S),files=b.FILES,common_sha256=b.digest(Path('check.py')),
                checker_sha256=b.digest(Path('pressure_check.py')),cases=cases)
    Path('pressure.json').write_text(json.dumps(record,indent=1)+'\n')
