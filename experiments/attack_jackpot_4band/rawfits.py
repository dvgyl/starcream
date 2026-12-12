"""Read uncompressed FITS image arrays with the Python standard library."""
import array
import hashlib
import math
import sys

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path):
    raw=path.read_bytes()
    at=0; hdus=[]
    while at<len(raw):
        hdr={}
        while True:
            card=raw[at:at+80].decode("ascii");at+=80
            key=card[:8].strip()
            if key=="END": break
            if card[8:10]!="= ": continue
            field=card[10:].strip()
            if field.startswith("'"):
                val=field[1:field.find("'",1)].strip()
            else:
                val=field.split("/")[0].strip()
            hdr[key]=val
        at=((at+2879)//2880)*2880
        shape=tuple(int(hdr["NAXIS"+str(i)]) for i in range(int(hdr["NAXIS"]),0,-1))
        count=math.prod(shape) if shape else 0
        if int(hdr.get("PCOUNT","0"))!=0 or int(hdr.get("GCOUNT","1"))!=1: raise ValueError("Unexpected FITS groups")
        bit=int(hdr["BITPIX"]); size=count*abs(bit)//8
        arr=array.array({8:"B",16:"h",32:"i",-32:"f",-64:"d"}[bit])
        if count:
            arr.frombytes(raw[at:at+size])
            if sys.byteorder=="little" and abs(bit)>8: arr.byteswap()
            if float(hdr.get("BSCALE","1"))!=1 or float(hdr.get("BZERO","0"))!=0: raise ValueError("Unsupported FITS scaling")
        hdus.append((hdr,shape,arr));at+=((size+2879)//2880)*2880
    if at!=len(raw): raise ValueError("Incomplete FITS file")
    return hdus
