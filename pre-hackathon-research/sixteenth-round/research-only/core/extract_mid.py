"""Rebuild the seven midpoint enclosures from the archived scene."""
from pathlib import Path
import tempfile,runpy,os,json,sys
from hashlib import sha256
FIVE=Path(os.environ['ROOT'])/'pre-hackathon-research/fifth-round'
def extract():
    record=FIVE/'records/midpoint-near.json'
    area=FIVE/'records/area-near.json'
    source=FIVE/'research-only/midpoint_area.py'
    with tempfile.TemporaryDirectory() as d:
        target=Path(d)/'midpoint.json'
        before=sys.argv.copy()
        try:
            sys.argv=[str(source),os.environ['ROOT'],str(area),str(target)]
            env=runpy.run_path(str(source))
        finally:sys.argv=before
        assert target.read_bytes()==record.read_bytes()
    expected=json.loads(record.read_text())
    output=[]
    for k,rows in enumerate(env['out']):
        model=[env['model_row'](r) for r in rows.tolist()]
        allrows=env['rows'](model)
        assert sha256(json.dumps(allrows,separators=(',',':')).encode()).hexdigest()==expected['levels'][k]['source_integer_rows_sha256']
        output.append(model)
    return output
if __name__=='__main__':
    import gzip
    with gzip.GzipFile('mid.json.gz','wb',mtime=0) as f:
        f.write(json.dumps(extract(),separators=(',',':')).encode())
