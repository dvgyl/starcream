"""Make the interactive summary from the checked data."""
import json
from fractions import Fraction
from pathlib import Path
data=json.loads(Path('artifacts/inference.json').read_text())
curves={k:[r['excluded_per_mille'][k]/1000 for r in data['grid'].values()] for k in ('195','200','204','205','206','207','208')}
tails=[[round(u[0]/1e10,4) for u in z[:2]] for z in data['static_mass_hundredths']['208']]
page="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<style>
:root{color-scheme:light dark}body{margin:0;font:14px var(--font-sans,system-ui);color:var(--foreground,CanvasText)}h3{margin:6px 0;font-size:16px}
p{margin:5px 0;line-height:1.4}small{font-size:12px;color:var(--muted-foreground,GrayText)}
svg{display:block;width:100%;height:260px;overflow:visible}text{fill:currentColor;font-size:12px}
#legend{display:flex;gap:14px;flex-wrap:wrap;font-size:13px}
b{font-variant-numeric:tabular-nums}input{width:140px;vertical-align:middle;accent-color:var(--chart-1,teal)}label{display:flex;align-items:center;gap:10px;flex-wrap:wrap;margin:8px 0}
#tails{border-top:1px solid var(--border,GrayText);margin-top:10px;padding-top:8px}a{color:inherit}
</style>
<h3>Lower bounds on the peak squared sound speed</h3>
<small>Fixed soft crust · Static mass in solar units · Speed in units of c</small>
<svg id="plot" role="img" aria-label="Stepwise lower limits on the squared sound speed by matching density"></svg>
<div id="legend"></div>
<p><small>Each step covers a range of matching densities. The final point applies only at twice saturation density. The dotted line marks ⅓.</small></p>
<div id="tails"><h3>Timing weight above the mass threshold</h3>
<label>Assumed rotation allowance <input id="boost" aria-label="Rotation allowance in hundredths of a solar mass" type="range" min="0" max="4" step="1" value="0"><b id="amount"></b></label>
<div id="statement"></div>
<small>The allowance is a sensitivity test. These weights describe pulsar mass. They give no probability for an equation of state.</small>
<p><small>Derived from <a href="https://doi.org/10.5281/zenodo.4773599">Fonseca et al. (2021)</a> · <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a></small></p></div>
<script>
const d=DATA, tails=TAILS, svg=document.querySelector('#plot'), sel=document.querySelector('#boost');
function draw(){
const W=svg.clientWidth,L=44,T=13,R=W-13,H=212,X=i=>L+(R-L)*i/12,Y=v=>T+H*(.39-v)/.13;
const colors=['var(--chart-1,teal)','var(--chart-2,peru)','var(--chart-3,slateblue)','var(--chart-4,crimson)'];
let s='';
for(let t of [.27,.30,1/3,.36,.39])s+='<path d="M'+L+' '+Y(t)+'H'+R+'" stroke="currentColor" opacity="'+(t==1/3?.62:.13)+'" stroke-dasharray="'+(t==1/3?'4 4':'none')+'"/><text x="1" y="'+(Y(t)+4)+'">'+(t==1/3?'⅓':t.toFixed(2))+'</text>';
for(let i=0;i<=12;i+=2)s+='<text text-anchor="middle" x="'+X(i)+'" y="241">'+(1.4+i*.05).toFixed(1)+'</text>';
s+='<text text-anchor="middle" x="'+((R+L)/2)+'" y="259">Matching density / saturation density</text>';
const keys=[195,200,205,208];let leg='';
keys.forEach((k,n)=>{
let vals=d[k],path='M'+X(0)+' '+Y(vals[0]);
for(let i=1;i<=12;i++)path+='H'+X(i)+'V'+Y(vals[i]);
s+='<path d="'+path+'" stroke="'+colors[n]+'" fill="none" stroke-width="2.5"/><circle cx="'+X(12)+'" cy="'+Y(vals[12])+'" r="3" fill="'+colors[n]+'"/>';
leg+='<span><b style="color:'+colors[n]+'">━</b> '+(k/100).toFixed(2)+' M☉</span>';
});
svg.innerHTML=s;document.querySelector('#legend').innerHTML=leg;
const i=Number(sel.value),a=tails[i][0],b=tails[i][1];document.querySelector('#amount').textContent='+'+(i/100).toFixed(2)+' M☉';
document.querySelector('#statement').innerHTML='<p>For a static target of 2.08 M☉, the measured threshold is <b>'+((208+i)/100).toFixed(2)+' M☉</b>.</p><p>The released mass distribution gives <b>'+a.toFixed(2)+'%</b>. The two-mass table gives <b>'+b.toFixed(2)+'%</b>. The difference is <b>'+(b-a).toFixed(2)+' percentage points</b>.</p>';
}
sel.oninput=draw;window.addEventListener('resize',draw);draw();
</script></html>"""
Path('figures.html').write_text(page.replace('DATA',json.dumps(curves)).replace('TAILS',json.dumps(tails)))
