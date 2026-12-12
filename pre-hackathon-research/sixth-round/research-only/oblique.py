"""Check the two oblique kernel faces and a uniform finite inverse bound."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
import runpy

HERE=Path(__file__).resolve().parent
edge=runpy.run_path(str(HERE/'signed_rows.py'))
require=edge['require']


def n(t):
    return 2*t[0]+3*t[1]


def m(t):
    return 5*t[0]+7*t[1]


def sub(a,b):
    return (a[0]-b[0],a[1]-b[1])


def verify(sign,kernel,signed_sum,plus_sum):
    height=lambda t:sign*n(t)
    grade=lambda t:sign*m(t)
    face=[z for z in kernel if height(z)==-134]
    require(min(map(height,kernel))==-134 and len(face)==2,'exposed taps')
    minus,plus=sorted(face,key=grade)
    require(kernel[minus]<0<kernel[plus],'face signs')
    require(sub(plus,minus)==(3*sign,-2*sign),'primitive face step')
    require(grade(minus)==-320 and grade(plus)==-319,'degrees')
    require(min(grade(z) for z in kernel if kernel[z]>0)>=-319,'positive order')
    require(min(grade(z) for z in kernel if kernel[z]<0)>=-320,'negative order')
    a=-kernel[minus]/signed_sum
    b0=kernel[plus]/plus_sum
    b1=kernel[plus]/signed_sum
    require(F(1,10**12)<min(a,b0,b1) and max(a/b0,b1/a)<8,'pivot factors')
    outputs=[(i,j) for i in range(-50,51) for j in range(-50,51)
             if sign*(2*i+3*j)>=(0 if sign>0 else 1)]
    low=min(map(grade,outputs))
    pre=set()
    previous=set()
    bound=1
    width=0
    degrees=[]
    sizes=[]
    for h in sorted(set(map(height,outputs))):
        rows=sorted((o for o in outputs if height(o)==h),key=grade)
        size=len(rows)
        sizes.append(size)
        width=max(width,size)
        inputs=[sub(rows[0],plus)]+[sub(o,minus) for o in rows]
        require(len(set(inputs))==size+1,'layer collision')
        for j,o in enumerate(rows):
            require(sub(o,plus)==inputs[j] and sub(o,minus)==inputs[j+1],'tap order')
        require(all(height(u)==h+134 for u in inputs),'input layer')
        require(all(-85<=x<=85 for u in inputs for x in u),'input extent')
        require(not pre.intersection(inputs),'overlap between layers')
        pre.update(inputs)
        degrees.extend(grade(u)-319-low for u in inputs)
        require(all(h>k for k in previous),'layer order')
        previous.add(h)
        bound=size*10**12*8**(size-1)*(1+2*bound)
    require(0<=min(degrees)<=max(degrees)<=617,'exponents')
    require(bound<10**9000,'constant')
    return set(outputs),pre,{'sign':sign,'negative_tap':minus,'positive_tap':plus,
        'negative_magnitude_per_signed_fraction':str(a),'positive_min':str(b0),'positive_max':str(b1),
        'output_count':len(outputs),'input_count':len(pre),'layer_count':len(sizes),
        'largest_layer':width,'smallest_output_grade':low,'largest_output_grade':max(map(grade,outputs)),
        'input_degree_range':[min(degrees),max(degrees)],'constant_bit_length':bound.bit_length()}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    K=edge['kernel'](args.root)
    kernel={(i-35,j-35):v for i,row in enumerate(K) for j,v in enumerate(row) if v}
    signed_sum=sum(kernel.values())
    plus_sum=sum(v for v in kernel.values() if v>0)
    require(0<signed_sum<plus_sum and 2*plus_sum-signed_sum<2*signed_sum,'kernel norms')
    ops=[verify(s,kernel,signed_sum,plus_sum) for s in (1,-1)]
    require(len(ops[0][0]|ops[1][0])==101**2 and not (ops[0][0]&ops[1][0]),'detector coverage')
    require(not ops[0][1].intersection(ops[1][1]),'input independence')
    require(all(abs(n(t))>=134 for _,inputs,_ in ops for t in inputs),'distance')
    require(F('3.606')**2>13 and F('1.415')**2>2,'norm bounds')
    require(F('.0610002439118')**2+F('.06406672739724')**2<F('.089')**2,'offset length')
    radius=F('.06')*(134/F('3.606')-F('1.415')/2)-F('.089')
    require(radius>F('2.098'),'image radius')
    edge['geometry']()
    require(F('.79')*radius-F('.44')*F('1.05')-F('.086')>F('1.109'),'source radius')
    require(F('.1798')**2+F('.02095511620674982')**2<F('.182')**2,'near shear')
    require(F('.818')*radius-F('.40556')*F('1.05')-F('.086')>F('1.20'),'near source radius')
    record={'scope':'Pre-event. Every positive signed fraction, up to one. Arbitrary finite detector square. No brightness limit.',
        'hashes':{edge['PATH']:edge['HASH'],**{p.name:sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),HERE/'signed_rows.py']}},
        'normal_yx':[2,3],'grade_yx':[5,7],'faces':[q[2] for q in ops],
        'whole_pixel_min_image_radius':str(radius),'empty_source_radius':'1.109','empty_near_source_radius':'1.20',
        'input_peak_upper':'10^9000 times the maximum absolute output times the signed fraction to power -617'}
    args.output.write_text(json.dumps(record,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
