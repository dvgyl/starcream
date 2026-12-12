"""Generate the two-solar-mass variations and collect range proofs."""
exec(open('tail_gen.py').read().split("if __name__=='__main__'")[0])
def package(name,defs):
    groups=[]
    for head,ids,mass in defs:
        rows=[json.loads(Path('range_'+tag+'.json').read_text()) for tag in ids]
        groups.append(dict(start=head,end='2',mass=mass,cap='1/3',ranges=rows))
    doc=dict(checker_sha256=b.digest(Path("tail_check.py")),common_sha256=b.digest(Path("check.py")),
             scale=str(S),files=b.FILES,families=groups)
    Path(name).write_text(json.dumps(doc,indent=1)+'\n')
if __name__=='__main__':
    package("tail.json",[('1.595','ABCD','2.0799995')])
    for tag,t,stop in [('E','1.85','1.9'),('F','1.9','2')]:
        try:build(tag,t,stop,m='1.9999995',start='.115',sub=3,count=5)
        except ValueError as e:print(e,flush=True)
    if all(Path('range_'+tag+'.json').exists() for tag in 'EF'):
        package("tail2.json",[('1.85','EF','1.9999995')])
