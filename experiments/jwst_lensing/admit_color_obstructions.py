"""Admit exact sign brackets for the convolution polynomial of each native signed PSF."""
import json
import math
import time
from fractions import Fraction
from admit_and_verify_lensing import HERE, TARGET, fits, sha, read_json, require, integer, kernel, strings


def selected():
    rows=[]
    for folder in sorted(TARGET.parent.iterdir()):
        result=read_json(folder/"result.json")
        if all((result.get(b+"_max_lensed_source_signal_to_noise_ratio") or 0)>=10 for b in ("F150W","F277W")):
            rows.append(folder.name)
    return rows


def admit(lens,band,direction):
    require(lens in selected() and band in ("F150W","F277W"),"Unexpected survey selection")
    file=TARGET.parent/lens/band/"psf_71x71.fits"
    require(sha(file)==PSF_HASHES[lens][band],"PSF identity mismatch")
    folder=TARGET.parent/lens
    for name,expected in INPUT_HASHES[lens][band].items():
        require(sha(folder/name)==expected,"Survey input identity mismatch: "+name)
    def header(name):
        raw=(folder/band/name).read_bytes()[:2880]
        cards=[raw[i:i+80].decode("ascii") for i in range(0,2880,80)]
        return {c[:8].strip():c[10:].split("/")[0].strip() for c in cards if c[8:10]=="= "}
    h=header("data.fits")
    side=419 if band=="F150W" else 209
    require(int(h["NAXIS1"])==int(h["NAXIS2"])==side,"Unexpected detector geometry")
    scale=Fraction(header("psf.fits")["PIXSCALE"])
    n_fine=scale/Fraction(15,1000)
    require(n_fine==(2 if band=="F150W" else 4),"Detector grid does not translate by whole common cells")
    p=fits(file); n=len(p); mid=n//2
    require(n%2==1 and n==len(p[0]),"Expected an odd square native PSF")
    u,v=map(integer,direction)
    require((u or v) and math.gcd(u,v)==1 and max(abs(u),abs(v))<=150,"Invalid exposing direction")
    nz=[(u*(i-mid)+v*(j-mid),i,j,Fraction(a)) for i,row in enumerate(p) for j,a in enumerate(row) if a]
    degree=max(z[0] for z in nz)
    leaders=[z for z in nz if z[0]==degree]
    require(len(leaders)==1 and leaders[0][3]<0,"No unique negative leading coefficient")
    _,i,j,c=leaders[0]
    den=max(z[3].denominator for z in nz)
    ints=[int(z[3]*den) for z in nz]; lead=int(c*den)
    tail=sum(map(abs,ints))-abs(lead)
    # For T>=1, every nonleading monomial divided by T^degree is at most 1/T.
    T=max(2,2*tail//(-lead)+2)
    d=[sum(ints)*T,-(T*lead+tail)]
    # The two positive components certify opposite endpoint signs. The
    # intermediate value theorem supplies a positive real root of the Laurent polynomial.
    return dict(kind="lifted-linear-v1",error_set="box",primal_exact=True,data_unit_denominator=str(den*T),
                A=[["1","0"],["0","1"]],B=[["-1","0"],["0","-1"]],g=["-1","-1"],d=strings(d),
                v=["0","0"],radii=["0","0"],epsilon="0",nonnegative=[True,True],
                physical=dict(type="psf_positive_root_bracket",lens=lens,band=band,direction=direction,vertex_yx=strings([i,j]),
                              degree=str(degree),right_endpoint=str(T),raw_psf_sha256=sha(file),
                              detector_side=str(side),common_cells_per_native_axis=str(n_fine)))


def main():
    rel=read_json(HERE/"color_release.json")
    start=time.perf_counter(); elapsed=[]
    seen=set()
    for item in rel["claims"]:
        t=time.perf_counter()
        m=read_json(HERE/item["model"]); c=read_json(HERE/item["certificate"])
        p=m["physical"]; tag=(p["lens"],p["band"])
        require(tag not in seen and c["kind"]=="feasible" and c["model_sha256"]==sha(HERE/item["model"]),"Bad release pair")
        seen.add(tag)
        require(admit(*tag,p["direction"])==m,"Sign bracket differs from native PSF")
        warm=time.perf_counter(); kernel(m,c)
        elapsed.append(dict(claim=item["certificate"],kernel_ms=1000*(time.perf_counter()-warm),admission_s=time.perf_counter()-t))
    require(seen=={(lens,band) for lens in selected() for band in ("F150W","F277W")},"Incomplete survey")
    print(json.dumps(dict(verified=elapsed,end_to_end_s=time.perf_counter()-start),indent=2))


# Trusted raw identities for all PSFs in the selected sample.

PSF_HASHES={
    "COSJ095920+015851": {
        "F150W": "fa4a5a3294309732a1c28ba6c7ee4e5c6b2acbc48eda0629a5b0f3a1e602976d",
        "F277W": "811748d3f5db420e80b5659d688f1f352b1e44fcf168f39df165c0439adb2ba3"
    },
    "COSJ095921+020638": {
        "F150W": "48258ed48262cd0b1db9c9e94264d22c2057b62d188ee6cf8b86ef98ab0a8a5c",
        "F277W": "2c9df512efe832f04bb406759407c9809fe3e1a7db8aa064cf1ea2c3966c7e6d"
    },
    "COSJ095953+023319": {
        "F150W": "0db09f7ac8f416999926485cd3b1050a8079c67036119507a9f5c8c125ed31cf",
        "F277W": "d1e848d11f08bea447125130cc852564a2ba6db8e2f726568aac8e88dbc5f49c"
    },
    "COSJ100018+022138": {
        "F150W": "498a4f67b4a287ecfc8b2c08443898b95f4ef0a4d154cd1c95ab54f46dc9f272",
        "F277W": "8e91eafecf4a8b2967ef7c9588b7e721f7f75bde653b94bb679432cecc9e8c59"
    },
    "COSJ100025+015245": {
        "F150W": "34eed514cf922a19beb918e68744948c197c5b0cec2f8ed648481a5320bb2391",
        "F277W": "1bc3b2b4e64d4506a3c9a2a5ffa689a33bff582bff2d8e5b76be84dbd83289c1"
    },
    "COSJ100028+021928": {
        "F150W": "20c7108a7529ec21ddd53960fddd27bb7757cfe4b5f203dfe67d9566b63276f1",
        "F277W": "f0b62e854e6b60fdcf99c995fe2fdd5e469a4f04148988eb66f73986f1ba4bf8"
    },
    "COSJ100119+014849": {
        "F150W": "fd8b95323fc5b1da7e0e1f5e76fe9bb05032eea8c4c8503e58775393a523f0df",
        "F277W": "75858649f4002b3f28c6d2e5600d39a1749383aace95c2b58549e69be20b41c5"
    }
}

INPUT_HASHES={
  "COSJ095920+015851": {
    "F150W": {
      "info.json": "52956acec63cc800d49f3ff241df0ab05f60a09d3778073b000a6a17a6496b6f",
      "positions.json": "b9f146baaefdff8dd23e5ab73959bdc76174fc7391fccaa59cd7cb9b112090bf",
      "result.json": "15cc2034d575eb9892fd7a46dd040215b9da8870ef28c242d1282c3fe3be752b",
      "F150W/data.fits": "e900aa74444d9dd3c29b8c29a9090f46184a48a84fb8aebd87bda63f2811086d",
      "F150W/noise_map.fits": "37f070ae62555835217a5501a330ce05a3ebdba46e081242539be1d75ce758c2",
      "F150W/mask_extra_galaxies.fits": "a3a414343b9e6d61ae9690e96bb85ae7f27e7d4c6fd9c1cd3546b233f36e8f34",
      "F150W/psf.fits": "b6bcd87e38bd998647e4e039890dd741c94bda4c2f9816834370bc50f39d211e",
      "F150W/result/sie_model.results": "3d3782ebe328646ac85b0999f7e04a1f8d0735f52ed47beed21c56251bb26b7b"
    },
    "F277W": {
      "info.json": "52956acec63cc800d49f3ff241df0ab05f60a09d3778073b000a6a17a6496b6f",
      "positions.json": "b9f146baaefdff8dd23e5ab73959bdc76174fc7391fccaa59cd7cb9b112090bf",
      "result.json": "15cc2034d575eb9892fd7a46dd040215b9da8870ef28c242d1282c3fe3be752b",
      "F277W/data.fits": "c9cd626bdc524ca0c8eba996c86daf8a8edbc8685b8ac8cda0635ffea012c606",
      "F277W/noise_map.fits": "ec5e031760eedbd3f127449ccb79dcbf2c828c4a0480f44274a8178c7191f911",
      "F277W/mask_extra_galaxies.fits": "76cb415fc597e6749f9404712691ad870c7252c5b74bf1485d91a1e0b744a928",
      "F277W/psf.fits": "ba41325a859d07a74b6215f17a2c633051542bcdbe238ca9e2cf054cc9ca16d4",
      "F277W/result/sie_model.results": "e2d1931299a6ae356129dcd9a851bd237879a1ddab24fb8378907db3b6388617"
    }
  },
  "COSJ095921+020638": {
    "F150W": {
      "info.json": "152fc7c53b2dee98f2783b18c7f4204d821008201ab3f8ae808824e144c4df50",
      "positions.json": "b4c43607cf1632fd7294eea02c565337a449d6c7e05b4bbe197891a29036a815",
      "result.json": "2a00526738d5ad8a3992cf1e29356ebe83a85a498ff6db710639d7f1d75e15e1",
      "F150W/data.fits": "c2141bd47809237c21058feeda1f032ff72537736753804cf223e043e25c2f30",
      "F150W/noise_map.fits": "5d0cc8d42244801136ca15fae5f523b6b22a4764394ca69ddf00c3e6c9c3fd2f",
      "F150W/mask_extra_galaxies.fits": "cb54bb1d54be98a3c9bbed17c0e1ed030b22942d419cf9f9fe275537f6ae8b25",
      "F150W/psf.fits": "50d103aadae395daba7a7866e08364355c774829c418340b8a4079b8250e26b7",
      "F150W/result/sie_model.results": "7b2cfe38b2c501e2941cd2d0cb71293465e292b951aec00502ba1fd3d32550f0"
    },
    "F277W": {
      "info.json": "152fc7c53b2dee98f2783b18c7f4204d821008201ab3f8ae808824e144c4df50",
      "positions.json": "b4c43607cf1632fd7294eea02c565337a449d6c7e05b4bbe197891a29036a815",
      "result.json": "2a00526738d5ad8a3992cf1e29356ebe83a85a498ff6db710639d7f1d75e15e1",
      "F277W/data.fits": "c8e2677a86179aac0d5f99486eeb51b9da513e9737301680bc84c4b00883f5dd",
      "F277W/noise_map.fits": "86689eacbbfbfb447af7111fbca0ae9bd77ee757f26113dc1ea61d873ac82e97",
      "F277W/mask_extra_galaxies.fits": "1833d18e7014189744b54ae97990c7922035821bc38162e7a06d882e5662caf9",
      "F277W/psf.fits": "51822d26d762647fa9de04220c42567af59a4dfdd01b166b3fe9fb5dded2e4cc",
      "F277W/result/sie_model.results": "d348feecfd42ef675f40a6e9a8fa745fc6e9d4f344672f11f1003058abc98c6d"
    }
  },
  "COSJ095953+023319": {
    "F150W": {
      "info.json": "34502d8d7d93a27098643976661bcff557525a92a07df93960875eb0a65990bc",
      "positions.json": "2bf84bac9c49498cff6b84182705ab2911adade85801699562a4aa032b6bd427",
      "result.json": "4af4af1a3237a50cc53193d9f4475df94e5e6ba7c5a8e14d1982956b148a193f",
      "F150W/data.fits": "d81674c05286278fd806ebe0c9a18885466388612f9294eef92f970e891adcae",
      "F150W/noise_map.fits": "772bd156631a767349f02ad6e918a914e1bfc871f172062a78531578636791b7",
      "F150W/mask_extra_galaxies.fits": "b489d1f71137c2974d9c89c70a238c4562ef83ef7171352425a08550a8b44de1",
      "F150W/psf.fits": "2acc3144f709f01b11783efbca72d01e565faf21b44c67971626cabcb531e669",
      "F150W/result/sie_model.results": "d8586458e91ba0d9efac65a2682f94049ea3e5ddb34503272f2d2bded0b2b118"
    },
    "F277W": {
      "info.json": "34502d8d7d93a27098643976661bcff557525a92a07df93960875eb0a65990bc",
      "positions.json": "2bf84bac9c49498cff6b84182705ab2911adade85801699562a4aa032b6bd427",
      "result.json": "4af4af1a3237a50cc53193d9f4475df94e5e6ba7c5a8e14d1982956b148a193f",
      "F277W/data.fits": "6d9245389bccfcbe30ff35eedb2de2066a1a575dd1099b97e85441ff8ff9f536",
      "F277W/noise_map.fits": "ffd09226d5e86d389a6bbe80ead85a94c83ba6aa21e31e8fa9d93ca6bd101ee9",
      "F277W/mask_extra_galaxies.fits": "c3e770add4f3a10384905cf663482f87ac07b96f9b8b7642f2978fee265a41a4",
      "F277W/psf.fits": "9307c941a0b396963b9089371823d73f8dcdbdca62865e8268cfb06fc233591e",
      "F277W/result/sie_model.results": "af316ff96c71574624e107e5d8f3c76604b3d96dfb4627769aa5509157d72662"
    }
  },
  "COSJ100018+022138": {
    "F150W": {
      "info.json": "7ce741e39ed4a2ca50307ad2d20acc212b98582e27526f404d523c5ddb152934",
      "positions.json": "bf7b3c6b3faf0896dc1eb7da57df3e6c22e21359c77ed99e32e315ee7b8c4bb2",
      "result.json": "c04f6d0aa46999f9a0e6cde719525a04b00497aca6574d24a09cb5599bf4dae1",
      "F150W/data.fits": "08504aea29ace0877ef737a3893f9df6bc592beea2c879a4238062bae60d37e7",
      "F150W/noise_map.fits": "5b2110df14fdacd8f2c5a0a0098cd60e70801410e02b172b980936710b5b686c",
      "F150W/mask_extra_galaxies.fits": "0e579fe1afa6e4ff50efcbeb5dc9a43287653f237bb6703493301b027a5adafd",
      "F150W/psf.fits": "a732e9c761f195f52783c37ac631955995b52ea1c8deb1fb843c09ba518b1c24",
      "F150W/result/sie_model.results": "3fc342bb03e96dc1db78869b3005824ea06ca7b225d1fb949ec7fdbdb5d7c53a"
    },
    "F277W": {
      "info.json": "7ce741e39ed4a2ca50307ad2d20acc212b98582e27526f404d523c5ddb152934",
      "positions.json": "bf7b3c6b3faf0896dc1eb7da57df3e6c22e21359c77ed99e32e315ee7b8c4bb2",
      "result.json": "c04f6d0aa46999f9a0e6cde719525a04b00497aca6574d24a09cb5599bf4dae1",
      "F277W/data.fits": "9633efb1b40df349972b8a6b1036a2b9630a732d726aff272eb809685505ea6c",
      "F277W/noise_map.fits": "183a6efe134b63b0999957f2d57cfb617faef1fc7f3bf37b61aed3f4231d333b",
      "F277W/mask_extra_galaxies.fits": "7e20b820561b5af57818dcd2c67f2f2c12ae91c2e74df6b24c2d8510152e467e",
      "F277W/psf.fits": "bae18482fbf3eae99cdc5eac84da41a4d556cf644c42b5b170d07b9843c0a721",
      "F277W/result/sie_model.results": "b98fad83274230c7a260df71a948a22a0955835614d1b1f9bcaeb63167684ff9"
    }
  },
  "COSJ100025+015245": {
    "F150W": {
      "info.json": "d493fbcc0461c4703c01a5c03cf00aa15df15b210801fb1aaab1ecbd253326e1",
      "positions.json": "2fe530dbdf58de76a523c8c6cce4005aab33cab4ae88cfc88f86d08c0e424192",
      "result.json": "997036ecb30dba7f9b1ff15a2cb8f12f62d06a165fcaeb3b812f7f9591446d4a",
      "F150W/data.fits": "39d7e62c544b8cf22f3ef93c8b633332c731e29c5d635b24b17b91b991e77507",
      "F150W/noise_map.fits": "b6c87ea39664e7d04fe85dcbe99ad061015b0539b8eb76e518ac7f63f40be117",
      "F150W/mask_extra_galaxies.fits": "e155eb12ebb3c6b4af0271f1ebaf4e3e6c7d9fc88bc794fe987b39aa630df714",
      "F150W/psf.fits": "b177d05e8fc2f77131d9dec3c0317ac71235ac54380c40c538307137f506e7d3",
      "F150W/result/sie_model.results": "b7f03b358af6bafda8f44bc5fd3e4f51659c6d9cdb8d49f4a56a2289b447face"
    },
    "F277W": {
      "info.json": "d493fbcc0461c4703c01a5c03cf00aa15df15b210801fb1aaab1ecbd253326e1",
      "positions.json": "2fe530dbdf58de76a523c8c6cce4005aab33cab4ae88cfc88f86d08c0e424192",
      "result.json": "997036ecb30dba7f9b1ff15a2cb8f12f62d06a165fcaeb3b812f7f9591446d4a",
      "F277W/data.fits": "a617f296e6d034d6e00c3e9d408a672be862616c699dfd3e149eada3a0093608",
      "F277W/noise_map.fits": "a79fb30c974c24d357b3a82eed0a1a24278ca4342f86c294a88424b5553ec1f6",
      "F277W/mask_extra_galaxies.fits": "4273a35a1f697a4996f4a816a5e3f3ee8c0b3eb2d3e297d724450ec2ec6bc21d",
      "F277W/psf.fits": "bfb2630066c67c18cbfc1161cd47d2ee839354b49d54db96c67ef3299130de91",
      "F277W/result/sie_model.results": "c22ca4436bb7f1afec551cd8acc8e54bc5af0c58738fb37e368707c4852dddaf"
    }
  },
  "COSJ100028+021928": {
    "F150W": {
      "info.json": "77f4b927cd9a7007bfc335c20ef5148e2cc1c6b11da4a4419e4d4090d9f6e91b",
      "positions.json": "aad388423f40211242af505f0079f7ef61d36070aa3da4564755f93ce4f7608a",
      "result.json": "9eb049da28e0eb4c205508cd3bc94eccb182813afebecb817c669c5fb8cc17f6",
      "F150W/data.fits": "9f52ec92d061d3ee3653f07ea4bbdcdba3e7b642c51e1fda6381b283d7d73cc4",
      "F150W/noise_map.fits": "94941ce8c9b94cf88e540cb62e0aa15916b9fa74c9a4444b21cafe1bf2125389",
      "F150W/mask_extra_galaxies.fits": "32a3c36054a585144f6f5877511c51ab8cadf38a23067c7fcdc5d9cdb3c63d97",
      "F150W/psf.fits": "2ae6787aaf4ceaceded28d71610d3b8332b614465ff0f930078d76b26d0f38df",
      "F150W/result/sie_model.results": "6b07346f6abacdfe8e547064435ce945692acdfaf1cded7c926c8d9a3ed8424f"
    },
    "F277W": {
      "info.json": "77f4b927cd9a7007bfc335c20ef5148e2cc1c6b11da4a4419e4d4090d9f6e91b",
      "positions.json": "aad388423f40211242af505f0079f7ef61d36070aa3da4564755f93ce4f7608a",
      "result.json": "9eb049da28e0eb4c205508cd3bc94eccb182813afebecb817c669c5fb8cc17f6",
      "F277W/data.fits": "45c82309a3199b92d70d2758043c411d2a16afff4b0759b10a6ae368ff8bc85b",
      "F277W/noise_map.fits": "3c807aa38ef5cb292c4fe0bf4f56144a44a06540e21f2e4963d093fa6888ecd8",
      "F277W/mask_extra_galaxies.fits": "f729893c9ecc09ac9a26420abf6614eeea307cef1ce6f1741a6b474d5627fcbb",
      "F277W/psf.fits": "336cb3c6846cfd9363d7ca7a0cea17a0f252f70aff03e7bcab1022d3c24d511c",
      "F277W/result/sie_model.results": "5c89f051b972a2a02dd0a9e56b67dff1f346eb55c121730a1404192fb3a61a35"
    }
  },
  "COSJ100119+014849": {
    "F150W": {
      "info.json": "4ea6eab9697a9051f17d8923b392bc8c10a4312ce94ac71335679e1c3e69b728",
      "positions.json": "666cd7879a83fc6a363d0cd3766e872dc9e1683e76f1f91080bf615fc6fa247c",
      "result.json": "996da9ae3c27c4e922cb474bd0c251993af89af7ef17c23575c4174213aeb92f",
      "F150W/data.fits": "c9fdba9f2f48da44f04f149e9cea42a1f412a40ef87c30a9e0acb52e110ba641",
      "F150W/noise_map.fits": "d1d2963398bc469cf6577ae08413a5e7421c8e9e12620a405a36a3fe0e80e75d",
      "F150W/mask_extra_galaxies.fits": "ef2c1ab0c5bb8115c6add959d19e4bcd52f90e6af571c36ebde5670ce7be0b9f",
      "F150W/psf.fits": "d2090c667f7948dc3e2273e14a43b2631f3264c0859cc40bda53b8e7ca856ab5",
      "F150W/result/sie_model.results": "511ac79c99c83ae699ef2c57e1a7cc03432b5a43fe1bfe24a6bb4de725ecb2fc"
    },
    "F277W": {
      "info.json": "4ea6eab9697a9051f17d8923b392bc8c10a4312ce94ac71335679e1c3e69b728",
      "positions.json": "666cd7879a83fc6a363d0cd3766e872dc9e1683e76f1f91080bf615fc6fa247c",
      "result.json": "996da9ae3c27c4e922cb474bd0c251993af89af7ef17c23575c4174213aeb92f",
      "F277W/data.fits": "35f43ec1c45f2d91a33cbd9d40986f8588d1ca9759876ec50732319cc729fd4f",
      "F277W/noise_map.fits": "fca110c78154633c273c0c3461657fcb4d5ca985f5015250ae9773cf8ec68d93",
      "F277W/mask_extra_galaxies.fits": "1b839eb62c8944f05dd5b4c2a47b5cfb73fcdedf7a949ebc98c19bb48990d277",
      "F277W/psf.fits": "38520502cd4959cebc11bff683001bd85d4a5e1e4db5d7557926d29804e83e97",
      "F277W/result/sie_model.results": "ab88c93649fe5a2096c516fa6c45829ea6d12d0186789e0546abd85ffd4d6928"
    }
  }
}

if __name__=="__main__": main()
