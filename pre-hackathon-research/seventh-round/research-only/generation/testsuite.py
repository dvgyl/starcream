"""Construct comparison records for fixed sound-speed limits."""
exec(open('generate.py').read().split("if __name__")[0])
for t,m,s in [
    ('1.65','2.0799995','.337'),('1.7','2.0799995','.343'),
    ('1.8','2.0799995','.356'),('1.9','2.0799995','.368'),
    ('2','2.0799995','.38'),('1.85','1.9999995','1/3'),
    ('1.9','1.9999995','.34'),('2','1.9999995','.35'),
    ('2','1.9599995','1/3')]:
    tag = 'test_'+t+'_'+m[:4]+'_'+s.replace('/','_')
    start = '.12' if t=='2' else '.123'
    config = [t,m,s,32,False,start,80,3,4,[]]
    try:run(tag,config)
    except ValueError as exc:print(exc,flush=True)
