"""Inject a satellite at the reported light peak and measure it at the mass marker."""
from common import *
from photometry import *
from optics import Optics

def main():
    im,meta=read_images();op=Optics(meta);masks=aperture_bank()
    obs=Measurement(im,op,masks,[Host(k,v,"harmonic") for k,v in enumerate(im)])
    before=colours(obs.net,0)[1]
    p=read_json(OUT/"photometry.json");cut=np.array(p["validation"]["cut_uJy"])
    models=read_json(OUT/"jwst_12088_preregistration.json")["models"];out=[]
    for i in (0,2,5):
        sed=[models[i]["ratio_to_F814W"][b] for b in BANDS]
        for f,data,_,raw in obs.inject_table(9,sed,[.65],anchor=MID):
            after=colours(data,0)[1]
            out.append(dict(template=i,old_F814W_uJy=f,
                 marker_F814W_native_uJy=float(np.sum(raw[2]*circle(TARGET,sub=6))*f),
                 marker_true_matched_uJy=[np.sum(op.weights(masks[0].reshape(X.shape),k)*v)*f for k,v in enumerate(raw)],
                 signed_marker_uJy=after,increment_marker_uJy=after-before,joint_pass=bool(np.all(after>cut))))
    dump("offset_validation.json",dict(source_xy=HE,normalization_xy=MID,measurement_xy=TARGET,results=out))
    print([(z["marker_F814W_native_uJy"],z["joint_pass"]) for z in out])
if __name__=="__main__":main()

