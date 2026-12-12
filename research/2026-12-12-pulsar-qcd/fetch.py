"""Download the timing grids and check each original byte stream."""
import hashlib, pathlib, subprocess
FILES = dict(zip(['ModelAveraged','DMX3.0','DMX6.5','DMXhybrid'], [
'6dc5570b0da094fb2e193335882f9812b598e67a6479ce5d3a68352f9624608e',
'baaa8b6e37dd43023b155961fdedff32483a9971eaae886e58d407a7f6411fb9',
'54aaaee04b5215f7171bf7b6d357b0549961dc9d09c6cf9bf700c25e278639e3',
'f152d5c58d63aa3fa02def906c25829ca15a65a71127da142367347c9a5dee00']))
def path(model):
    return pathlib.Path('downloads',f'gridPDFs.J0740+6620.{model}.npz')
def check(model):
    p=path(model)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=FILES[model]:
        raise ValueError(p)
    return p
if __name__=='__main__':
    pathlib.Path('downloads').mkdir(exist_ok=True)
    for model,sha in FILES.items():
        p=path(model)
        if not p.exists():
            tmp=p.with_suffix('.part')
            url='https://zenodo.org/records/4773599/files/'+p.name
            subprocess.run(['curl','--fail','--location','--retry','3','--max-time','150','--silent','--show-error','-o',str(tmp),url], check=True)
            if hashlib.sha256(tmp.read_bytes()).hexdigest()!=sha:
                raise ValueError(tmp)
            tmp.replace(p)
        print(check(model),sha,flush=True)

    readme=pathlib.Path('downloads/README')
    if not readme.exists():
        subprocess.run(['curl','--fail','--location','--silent','--show-error','--retry','3','-o',str(readme),'https://zenodo.org/records/4773599/files/README'],check=True)
    if hashlib.sha256(readme.read_bytes()).hexdigest()!='43a0913a01d669d703c3016c1f236c4d4b6bc2693e296e0f8122eeeb8e94b51a':
        raise ValueError(readme)
