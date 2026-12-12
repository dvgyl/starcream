"""Check the coordinate conventions, point correspondence and mass-sheet transform."""
import ast
import hashlib
import math
from itertools import permutations
from types import SimpleNamespace
from urllib.request import urlopen

import numpy as np
from scipy.optimize import minimize, linear_sum_assignment
from mass import *
from mpmath import iv


def upstream():
    base="https://raw.githubusercontent.com/Jammy2211/"
    files=[
        ("PyAutoGalaxy","autogalaxy/convert.py","36857fdf8d399db43c33a50330b6e86cb49ae08f83687d79b3831dca08af8666",["axis_ratio_and_angle_from","shear_magnitude_and_angle_from"]),
        ("PyAutoGalaxy","autogalaxy/profiles/mass/total/isothermal.py","b1f76f890984ee3aeb788020dc5b454dd22d1c27bcd434b10faceaa411860c08",["psi_from","Isothermal.deflections_yx_2d_from"]),
        ("PyAutoGalaxy","autogalaxy/profiles/mass/total/power_law_core.py","2e426b377e0da7354c38bfe874173f250e07657b71aa93c7b224ab951c05e1cc",["PowerLawCore.einstein_radius_rescaled"]),
        ("PyAutoGalaxy","autogalaxy/profiles/mass/sheets/external_shear.py","5f08d10b35919e04f953c84ab4caeea25092586bcec04c3e0255b1e2a936623c",["ExternalShear.deflections_yx_2d_from"]),
        ("PyAutoArray","autoarray/geometry/geometry_util.py","7d65b5417c504eb930febff4590746abab7fe2656750810e1481080e4da87004",["transform_grid_2d_to_reference_frame","transform_grid_2d_from_reference_frame"])]
    env=dict(np=np)
    for repo,path,digest_,names in files:
        raw=urlopen(base+repo+"/2025.5.10.1/"+path,timeout=30).read()
        assert hashlib.sha256(raw).hexdigest()==digest_
        module=ast.parse(raw)
        for name in names:
            node=module
            for part in name.split("."):
                node=next(z for z in node.body if getattr(z,"name",None)==part)
            node.decorator_list=[]; node.returns=None
            for arg in node.args.args:arg.annotation=None
            if node.args.kwarg:node.args.kwarg.annotation=None
            node.name=name.replace(".","_")
            exec(compile(ast.Module(body=[node],type_ignores=[]),path,"exec"),env)
    q,pa=env["axis_ratio_and_angle_from"]((E0,E1))
    mag,angle=env["shear_magnitude_and_angle_from"](G0,G2)
    to_ref=env["transform_grid_2d_to_reference_frame"]; back=env["transform_grid_2d_from_reference_frame"]
    z=np.array([[.11,.37],[-.32,.04],[.47,-.02],[.13,-.34],[-.21,-.18]])
    m=SimpleNamespace(axis_ratio=q,einstein_radius=B0,slope=2)
    m.einstein_radius_rescaled=env["PowerLawCore_einstein_radius_rescaled"](m)
    m.rotated_grid_from_reference_frame_from=lambda grid,**kwargs:back(grid,(0,0),pa)
    shear=SimpleNamespace(magnitude=mag,rotated_grid_from_reference_frame_from=lambda grid:back(grid,(0,0),angle))
    dz=z-[CY,CX]
    alpha=env["Isothermal_deflections_yx_2d_from"](m,to_ref(z,(CY,CX),pa))
    gamma=env["ExternalShear_deflections_yx_2d_from"](shear,to_ref(dz,(0,0),angle))
    result=np.array([map_xy(*p,B0,G0) for p in z])
    direct=np.column_stack([G2*dz[:,1]-G0*dz[:,0],G0*dz[:,1]+G2*dz[:,0]])
    return dict(tag="2025.5.10.1",points=z.tolist(),shear_max_abs=float(abs(direct-gamma).max()),
                max_soft_minus_unsoft_arcsec=float(abs(z-alpha-gamma-result).max()),
                shear_origin_translation_yx=[G2*CX-G0*CY,G0*CX+G2*CY])


def pos_check():
    pos=positions(FOLDER)
    back=np.array([map_xy(*p,B0,G0) for p in pos])
    beta=[CY,CX]; roots=[]
    for ang in np.arange(0,2*np.pi,.19):
        r=root(lambda z:map_xy(*z,B0,G0)-beta,[CY+.41*np.sin(ang),CX+.41*np.cos(ang)])
        if r.success and all(np.linalg.norm(z-r.x)>.05 for z in roots):roots.append(r.x)
    assert len(roots)==4
    roots=np.array(roots)
    # Preserve separate images. Test both directions and each cyclic assignment.
    order=lambda pts,ctr:np.argsort(np.arctan2(*(pts-ctr).T))
    idx=order(pos,pos.mean(0)); rid=order(roots,roots.mean(0))
    def eq(z):return (map_xy(*z[:-2].reshape(4,2).T,B0,G0).T-z[-2:]).ravel()
    def sep(z):
        r=z[:-2].reshape(4,2); return np.array([sum((r[i]-r[j])**2)-.09**2 for i in range(4) for j in range(i)])
    opt=[]
    for ids in [rid,rid[::-1]]:
        for shift in range(4):
            guess=np.empty_like(pos);guess[idx]=roots[np.roll(ids,shift)]
            r=minimize(lambda z:sum((z[:-2]-pos.ravel())**2),np.r_[guess.ravel(),beta],method="SLSQP",
                       constraints=[dict(type="eq",fun=eq),dict(type="ineq",fun=sep)],options=dict(ftol=1e-13,maxiter=200))
            if r.success and max(abs(eq(r.x)))<1e-9:opt.append(r)
    best=min(opt,key=lambda z:z.fun); predicted=best.x[:-2].reshape(4,2)
    # Test the necessary common-source x coordinate across complete +/-0.03 arcsec squares.
    iv.dps=35
    v=lambda x:iv.mpf(str(x))
    e=iv.sqrt(v(E0)**2+v(E1)**2); q=(1-e)/(1+e)
    angle=iv.atan2(v(E0),v(E1))/2; co,si=iv.cos(angle),iv.sin(angle)
    f=iv.sqrt(1-q*q); k=2*v(B0)*q/((1+q)*f); ranges=[]
    for yy,xx in pos:
        pieces=[]
        for i in range(12):
            for j in range(12):
                y=v(yy)+iv.mpf([i-6,i-5])/200; x=v(xx)+iv.mpf([j-6,j-5])/200
                dy,dx=y-v(CY),x-v(CX)
                u,w=co*dx+si*dy,co*dy-si*dx
                psi=iv.sqrt(q**2*u**2+w**2+v('1e-8'))
                ay=f*w/psi
                alx=k*(co*iv.atan2(f*u/psi,1)-si*iv.log((1+ay)/(1-ay))/2)
                pieces.append(x-alx-v(G0)*dx-v(G2)*dy)
        ranges.append([min(float(z.a) for z in pieces),max(float(z.b) for z in pieces)])
    return dict(catalogue_yx=pos.tolist(),backprojected_yx=back.tolist(),source_yx=best.x[-2:].tolist(),
                four_distinct_predictions=predicted.tolist(),image_offsets=np.linalg.norm(predicted-pos,axis=1).tolist(),
                source_x_ranges_in_003_squares=ranges)


def mass_sheet():
    s=Setup(); K=s.pair(B0,G0)[:len(s.P),:576]; errors=[]
    for scale in (.73,1.37):
        total=0
        for ray,(dy,dx) in zip(s.axes,[(-.25,-.25),(-.25,.25),(.25,-.25),(.25,.25)]):
            bounds=[]
            for (c,a,t),theta in zip(ray,[(s.y+dy)*SCALE-OY,(s.x+dx)*SCALE-OX]):
                alpha=theta-(c-B0*a-G0*t)
                transformed=theta-(scale*alpha+(1-scale)*theta)
                idx=(transformed+scale*.6)/(scale*STEP)
                bounds.append((idx,idx))
            total+=sparse_hats(bounds,True)
        Kp=(total.T@s.P.T).T/4
        errors.append(dict(lambda_msd=scale,Frobenius_norm=float(np.linalg.norm(Kp-K))))
    assert all(row["Frobenius_norm"]<1e-12 for row in errors)
    source=np.linspace(-.6,.6,24);y,x=np.meshgrid(source,source,indexing="ij")
    # Zero every hat whose support intersects the central disk of radius .08 arcsec.
    empty=(np.maximum(abs(y)-STEP,0)**2+np.maximum(abs(x)-STEP,0)**2<=.08**2).ravel()
    K=s.pair(B0,G0)
    live=np.r_[~empty,np.ones(14,dtype=bool)]
    K=K[:,live]; maxima=np.max(abs(K),axis=0); K=K[:,maxima>0]/maxima[maxima>0]
    obj=np.r_[np.zeros(K.shape[1]),1]
    result={}
    for solver in ("highs-ds","highs-ipm"):
        res=linprog(obj,A_ub=np.c_[np.r_[K,-K],-np.tile(s.radii,2)],b_ub=np.r_[s.obs,-s.obs],
                    bounds=[(0,None)]*(len(obj)-2)+[(None,None),(0,None)],method=solver)
        result[solver]=dict(status=res.message,radius_multiplier=res.fun)
    return dict(transforms=errors,empty_core_radius_arcsec=.08,nominal_empty_core_search=result)


def forward_crosscheck():
    import json
    s=Setup()
    m=json.loads((ROOT/"emerald.model.json").read_text())
    error=float(np.max(abs(s.pair(B0,G0)-np.array(m["A"],float)/UNIT)))
    r=json.loads((ROOT/"red_7_5.certificate.json").read_text())["physical"]
    w=np.array(r["projection"],float)/1e10
    upper=np.array(json.loads((ROOT/"red_7_5.model.json").read_text())["A"][0][:589],float)/UNIT
    b0,b1,g0,g1=np.array(r["box_micro"],float)/1e6
    worst=max(float(np.max(w@s.pair(b,g)[:,:589]-upper)) for b in (b0,b1,(b0+b1)/2) for g in (g0,g1,(g0+g1)/2))
    assert error<1e-8 and worst<1e-12
    return dict(max_abs_forward_matrix_difference=error,nine_point_enclosure_crosscheck_max_violation=worst)


if __name__=="__main__":
    save("diagnostics.json",dict(upstream=upstream(),astrometry=pos_check(),mass_sheet=mass_sheet(),**forward_crosscheck()))
