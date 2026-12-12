"""Run physical admission, independent algebra verification, and mutation tests."""
import json
from pathlib import Path
import subprocess
import sys
from admit import HERE, DATA, BRANCHES, run

if __name__=='__main__':
    run()
    cli=str(Path(sys.executable).parent/'starcream')
    js=str(HERE.parents[1]/'starcream/js/verify.mjs')
    out={}
    for name in BRANCHES:
        files=[str(HERE/f'{name}_{part}.json') for part in ('model','certificate')]
        def command(args):
            return subprocess.run(args,check=True,capture_output=True,text=True).stdout
        py=json.loads(command([cli,'verify',*files,'--json']))
        node=json.loads(command(['node',js,*files,'--negative-tests']))
        tamper=command([cli,'tamper-test',*files])
        if (not py['ok'] or not node['ok'] or py['claim']!=node['claim'] or
                node['negative_tests_rejected']!=node['negative_tests_total']):
            raise ValueError('The arithmetic verifiers disagree.')
        py.pop('elapsed_ms',None)
        node.pop('elapsed_ms',None)
        out[name]={'python':py,'javascript':node,'tamper':tamper.strip().splitlines()[-1],
                   'raw_data_admitter':'passed'}
        print(name,out[name]['tamper'])
    (HERE/'verification.json').write_text(json.dumps(out,indent=2)+'\n')
