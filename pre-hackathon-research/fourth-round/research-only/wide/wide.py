"""Recheck a fixed F277W scene. This is pre-event research."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from astropy.io import fits

HERE = Path(__file__).resolve().parent
D = 10**10
B = 10**9
U = 1 << 40
RADIX = 1 << 52
P = 6680
STUDY = Path('pre-hackathon-research')
RAW = Path('datasets/cowls/M25/COSJ100018+022138/F277W')
RECORDS = {
    STUDY/'2026-12-11/lensing-research.json': 'e90fbb7d50dc5769e8074258db54202ce30d89949b1c4e63ea242961e7d31f3d',
    STUDY/'second-round/records/lensing-extended-aperture.json': '6233610ab0dd2dcec926f951b5f806c9e32eae29307877ff8078ed79ce550463',
    STUDY/'second-round/records/lensing-joint-refit.json': 'cb0b01be87bd4f258c9fc86c80423b7b2734c5c6d0d777099a409926fd5ba2cf',
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def ceiling(f, n=12):
    return -(-f.numerator*10**n // f.denominator)


def file_hash(p):
    return sha256(p.read_bytes()).hexdigest()


def inputs(root,trial):
    hashes = {}
    def load(p, expected):
        buf = (root/p).read_bytes()
        hashes[str(p)] = sha256(buf).hexdigest()
        require(hashes[str(p)] == expected, str(p))
        return buf
    first, extended, joint = [json.loads(load(p,h)) for p,h in RECORDS.items()]
    require(extended['reference_sha256'] == list(RECORDS.values())[0], 'first record hash')
    require(joint['reference_sha256'] == list(RECORDS.values())[1], 'second record hash')
    def raw(name, side=209):
        data = load(RAW/name, extended['raw_sha256']['F277W/'+name])
        a = fits.getdata(BytesIO(data))
        require(a.shape == (side,side) and a.dtype.kind == 'f' and a.dtype.itemsize == 8, name)
        return a
    dat = raw('data.fits')
    noise = raw('noise_map.fits')
    mask = raw('mask_extra_galaxies.fits')
    psf = raw('psf_71x71.fits',71)
    require(all(t in (0.,1.) for t in mask.flat), 'mask')
    valid = []
    for y in range(-50,51):
        for x in range(-50,51):
            i,j = 104+y,104+x
            t,n = dat[i,j],noise[i,j]
            if (y*y+x*x<=2500 and mask[i,j]==0 and math.isfinite(t)
                    and math.isfinite(n) and t!=-99 and n>0):
                valid.append([y,x])
    require(len(valid)==P, 'aperture')
    geo = first['geometry']
    base = geo['offset_yx']
    require(len(base)==140, 'base count')
    m = extended['measurements']
    ring = [o for o in valid if 9<=o[0]**2+o[1]**2<=196 and o not in base]
    outer = [o for o in valid if o[0]**2+o[1]**2>196]
    inner = [o for o in valid if o[0]**2+o[1]**2<9]
    offsets = base+ring+outer+inner
    require([len(a) for a in (ring,outer,inner)]==[448,6067,25], 'regions')
    require(all(type(t) is int for o in offsets for t in o), 'offset types')
    require(offsets == m['offsets'] and sorted(offsets)==valid, 'offsets')
    pairs = geo['pairs']
    require(len(pairs)==8 and pairs==extended['pairs'], 'contrasts')
    require(all(type(i) is int and 0<=i<140 for pair in pairs for i in pair), 'pair index')
    require(all(len(p)==2 and p[0]!=p[1] for p in pairs), 'pair arity')
    def contrasts(v):
        return v+[v[a]-v[b] for a,b in pairs]
    def obs(y,x):
        return F(float(dat[104+y,104+x]))
    values = contrasts([obs(*o) for o in offsets])
    require([math.floor(x*B) for x in values]==m['data_lo'], 'lower observations')
    require([math.ceil(x*B) for x in values]==m['data_hi'], 'upper observations')
    limits = []
    for i,(y,x) in enumerate(offsets):
        gradient = max(abs(values[i]-obs(y+a,x+b)) for a,b in [(1,0),(0,1),(-1,0),(0,-1)])
        limits.append(math.floor(B*(F(2,25)+gradient/10)))
    require(limits==m['systematic_floor'], 'systematic floors')
    radii = m['radii']
    require(len(radii)==P+8 and all(type(v) is int and v>0 for v in radii), 'statistical radii')
    require(radii[:588]+radii[P:]==first['dense']['radii'], 'common radii')
    hashes['trial'] = file_hash(trial)
    candidate = json.loads(trial.read_bytes())
    scene = candidate['scene']
    require(scene['denominator']==D, 'scene units')
    x = [0]*914
    for i,v in scene['x_nonzero']:
        require(type(i) is int and 0<=i<914 and type(v) is int and v!=0 and x[i]==0, 'coefficients')
        x[i] = v
    require(min(x[:-1])>=0 and sum(x[:-1])<=32*D and x[-1]*1000==-15*D, 'physical limits')
    h = scene['systematic_h']
    require(len(h)==P and all(type(v) is int for v in h), 'shifts')
    sys_ratio = [F(abs(h[i])*B,D*limits[i]) for i in range(P)]
    require(max(sys_ratio)<=1, 'shift cap')
    # Each kernel entry is an integer times one common power of two.
    ps = [F(float(t)) for t in psf.flat]
    denom = max(z.denominator for z in ps)
    ints = [int(z*denom) for z in ps]
    require([F(v,denom) for v in ints]==ps, 'kernel integer conversion')
    total = sum(ints)
    require(total>0 and sum(v<0 for v in ints)==349, 'signed kernel')
    def limbs(v):
        a,b = divmod(abs(v), RADIX)
        return (-a,-b) if v<0 else (a,b)
    taps = [limbs(v) for v in ints]
    require(all(a*RADIX+b==v and a*b>=0 and max(abs(a),abs(b))<RADIX
                for (a,b),v in zip(taps,ints,strict=True)), 'limb conversion')
    model = x[:-1]+[v for o in offsets for v in o]+[t for p in taps for t in p]
    payload = ' '.join(map(str,model))+'\n'
    report = {
        'scope': 'Pre-event F277W. Fixed scene. The statistical radii are inputs. Each result concerns one closed rectangle and one midpoint rule.',
        'hashes':hashes, 'engine_input_sha256':sha256(payload.encode()).hexdigest(),
        'proof_files_sha256':{p.name:file_hash(p) for p in (HERE/'wide.cc', HERE/'wide.py')},
        'order':'Original 140 pixels, 448 additional annulus pixels, 6067 outer pixels, 25 inner pixels, 8 shared differences. Indices start at zero.',
        'checked_counts':{'observations':len(values),'systematic_floors':len(limits),'source':sum(v>0 for v in x[:900]),'foreground':sum(v>0 for v in x[900:913])},
        'scene_denominator':D,'amplitude_numerator':sum(x[:-1]),'sky_numerator':x[-1],
        'systematic_peak_row':sys_ratio.index(max(sys_ratio)), 'systematic_upper_trillionths':ceiling(max(sys_ratio)),
        'kernel_signed_sum':str(sum(ps)), 'kernel_norm':str(F(sum(map(abs,ints)),total)),
        'fixed_centre_millionths':[1200000,-178000],
        'sample_tolerance':'2^-33 per affine coefficient. 2^-33 per foreground sample in [0,1].',
        'levels':[]
    }
    return payload,report,(total,offsets,pairs,values,radii,x[-1],contrasts(h))


def assess(rows,n,width,parameters):
    total,offsets,pairs,values,radii,sky,shifts = parameters
    digest = sha256()
    denom = 2*U*total
    def get_bounds():
        line=next(rows)
        digest.update(line.encode())
        a,b,c,d = map(int,line.split())
        centre,radius = a*RADIX+b,c*RADIX+d
        require(radius>=0,'negative radius')
        return centre-radius,centre+radius
    corners=[]
    counts=[]
    for corner in range(4):
        marker,side,radius,code,hits=next(rows).split()
        require((marker,int(side),int(radius),int(code))==('N',n,width,corner),'level header')
        counts.append(int(hits))
        row = [get_bounds() for _ in range(P)]
        row.extend((row[a][0]-row[b][1],row[a][1]-row[b][0]) for a,b in pairs)
        corners.append(row)
    bounds=[(min(lo for lo,_ in values),max(hi for _,hi in values)) for values in zip(*corners,strict=True)]
    violations=[]
    ratios,slacks = [],[]
    for i,(lo,hi) in enumerate(bounds):
        delta=F(shifts[i]+(sky if i<P else 0),D)-values[i]
        error=max(abs(F(lo,denom)+delta),abs(F(hi,denom)+delta))
        ratios.append(error*B/radii[i])
        if error*B>radii[i]:
            for code,rows_at_corner in enumerate(corners):
                a,b=rows_at_corner[i]
                lower=max(0,F(a,denom)+delta,-F(b,denom)-delta)*B/radii[i]
                if lower>1:
                    violations.append([i,code,math.floor(lower*10**12)])
        slacks.append(F(radii[i],B)-error)
    k = ratios.index(max(ratios))
    return {'rays':n*n,'half_widths_millionths':list(divmod(width,1024)),'corner_counts':counts,'proved_corner_violations':violations,
            'row':k,'offset_or_pair':offsets[k] if k<P else pairs[k-P],
            'statistical_upper_trillionths':ceiling(max(ratios)),
            'minimum_native_slack_trillionths':math.floor(min(slacks)*10**12),
            'open_rows':sum(t>1 for t in ratios), 'limb_rows_sha256':digest.hexdigest()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('trial',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--box',action='append',nargs=2,type=int)
    parser.add_argument('--compiler',default='c++')
    parser.add_argument('--sanitize',action='store_true')
    parser.add_argument('--last',type=int,choices=[2,4,8,16,32,64,128],default=128)
    args=parser.parse_args()
    require(not args.output.exists(),'choose a new output file')
    boxes=args.box or [[50,100],[250,500]]
    require(all(0<=w<=512 for box in boxes for w in box),'half widths')
    require(all(x[0]<=y[0] and x[1]<=y[1] for x,y in zip(boxes,boxes[1:])),'nested boxes')
    args.widths=[b*1024+g for b,g in boxes]
    payload,report,params=inputs(args.root,args.trial)
    with tempfile.TemporaryDirectory() as temp:
        binary=Path(temp)/'optic'
        options=['-std=c++17','-O3','-fno-fast-math','-ffp-contract=off','-Wall','-Wextra','-Wconversion','-Werror']
        if args.sanitize:
            options.extend(['-fsanitize=undefined','-fno-sanitize-recover=all'])
        subprocess.run([args.compiler,*options,str(HERE/'wide.cc'),'-o',str(binary)], check=True)
        cmd=[str(binary),'2',str(args.last),*map(str,args.widths)]
        with subprocess.Popen(cmd,text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
            proc.stdin.write(payload)
            proc.stdin.close()
            for n in (2,4,8,16,32,64,128):
                if n>args.last:
                    break
                for width in args.widths:
                    result=assess(proc.stdout,n,width,params)
                    report['levels'].append(result)
                    print(n,divmod(width,1024),result['statistical_upper_trillionths'],result['row'],result['open_rows'],result['proved_corner_violations'][:2],flush=True)
            require(proc.stdout.read()=='' and proc.wait()==0, 'engine')
    report['summary']=[]
    for box in boxes:
        entries=[row for row in report['levels'] if row['half_widths_millionths']==box]
        worst=max(entries,key=lambda row:row['statistical_upper_trillionths'])
        report['summary'].append(dict(widths=box,worst_rays=worst['rays'],worst_row=worst['row'],
            worst_ratio_trillionths=worst['statistical_upper_trillionths'],
            minimum_slack_trillionths=min(row['minimum_native_slack_trillionths'] for row in entries),
            total_open_rows=sum(row['open_rows'] for row in entries)))
    args.output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
