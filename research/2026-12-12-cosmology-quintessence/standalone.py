from pathlib import Path
import json,hashlib
def build():
 p={x.stem:hashlib.sha256(x.read_bytes()).hexdigest() for x in sorted(Path('certificates').glob('*.json'))}
 pins='export const pins=Object.freeze('+json.dumps(p,indent=1)+');\n'
 Path('pins.mjs').write_text(pins)
 code=Path('verify.mjs').read_text().replace("import {pins} from './pins.mjs';",pins).split("if(typeof process!==")[0].replace("export ","")
 html="""<!doctype html><html lang="en"><meta charset="utf-8"><title>Check nuisance bounds</title>
 <style>body{max-width:48rem;margin:7vh auto;padding:1em;font:18px/1.55 system-ui;color:#102745}pre{font:15px/1.5 monospace;white-space:pre-wrap}h1{line-height:1.1}input{font-size:16px}</style>
 <h1>Check the nuisance bounds</h1><p>Select one or more original JSON files in the certificates folder. All calculations run on this computer.</p>
 <p>The checker verifies the certificate hashes. It then checks the nuisance cells with integer arithmetic. The Python verifier must first establish the distance inequalities and the physical upper bounds.</p>
 <input type="file" multiple accept=".json" id="picker"><pre id="output"></pre><script>
 """+code+"""
 document.getElementById('picker').onchange=async function(){
  const out=document.getElementById('output');out.textContent='';
  for(const f of this.files){
   try{const r=await verify(await f.arrayBuffer());out.textContent+=JSON.stringify(r,null,2)+'\\n'}
   catch(error){out.textContent+='Failed. '+error.message+'\\n'}
  }
 }
 </script></html>"""
 Path('checker.html').write_text(html)
if __name__=='__main__':build()
