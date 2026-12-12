// This module proves the nuisance minimization step. Python admits the input support inequalities.
import {pins} from './pins.mjs';
const N=10n**36n;
function check(ok,msg){if(!ok)throw new Error(msg)}
function floor(n,d){check(d>0n,'Denominator');return n<0n?-((-n+d-1n)/d):n/d}
function root(n){
 check(n>=0n,'Square root');
 if(n<2n)return n;
 let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b}
}
function dec(x){
 const [,s,f,g='',e='0']=String(x).match(/^(-?)(\d+)(?:\.(\d+))?(?:e([+-]?\d+))?$/);
 const z=36+Number(e)-g.length;check(z>=0,'Precision');
 return BigInt(s+f+g)*10n**BigInt(z);
}
const min=(a,b)=>a<b?a:b, max=(a,b)=>a>b?a:b;
const p=x=>[x,x], add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a];
const sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){
 let x=a*c,y=a*d,z=b*c,t=b*d;
 return [floor(min(min(x,y),min(z,t)),N),-floor(-max(max(x,y),max(z,t)),N)]
}
function inv([a,b]){check(a>0n,'Interval division');return [floor(N*N,b),-floor(-N*N,a)]}
const div=(u,v)=>mul(u,inv(v));
const sn=([a,b])=>[root(a*N),root(b*N)+1n];
const rat=x=>p(dec(x));
const two=rat(2), half=rat('0.5');
const A=rat('2.13441666e-8'),B=rat('-1.15345007e-7'),D=rat('1.69776300e-6');
const det=sub(mul(A,D),mul(B,B));
const q=div(D,det),j=div(neg(B),det),k=div(A,det);
const rb=rat('1.24442058e-10'),rc=rat('-1.31731741e-9');
const u=add(mul(rb,q),mul(rc,j)),v=add(mul(rb,j),mul(rc,k));
const cond=sub(rat('6.6209942e-12'),add(mul(rb,u),mul(rc,v)));
const theta=rat('0.0104103'),c0=rat('0.1192'),b0=rat('0.02223'),m0=rat('0.06');
function nuisance(grid,witness){
 const unit=x=>{check(Number.isSafeInteger(x),'Rational numerator');return p(BigInt(x)*10n**24n)};
 const C=unit(witness.dual.linear), lam=unit(witness.dual.tags[1]),cost=unit(witness.constant);
 const [h0,h1,hm]=witness.tail_upper.map(unit);
 check(lam[1]<0n,'Dual sign');
 const t=mul(two,lam),light=rat('2997.92458'),nu=rat(grid.nu);
 const slopes=['0.970','0.990'].map(x=>div(mul(t,rat(x)),mul(theta,theta)));
 const adj=slopes.map(x=>div(mul(cond,mul(x,x)),rat(4)));
 const target=BigInt(witness.lower)*10n**30n;
 let leaves=0,deepest=0;
 function corner(arr){
  const [b,c,m,rd,rs]=arr.map(p);
  const dx=sub(b,b0),dy=sub(c,c0);
  const om=add(add(b,c),mul(nu,m)),scale=div(light,mul(rd,sn(om)));
  const h=add(h0,add(div(h1,om),mul(hm,sub(m,m0))));
  const lin=add(C,mul(lam,h));
  const geom=sub(mul(mul(two,scale),lin),div(mul(t,rs),mul(rd,theta)));
  const reg=add(mul(dx,u),mul(dy,v));
  const chi=add(mul(dx,add(mul(q,dx),mul(j,dy))),mul(dy,add(mul(j,dx),mul(k,dy))));
  const z=add(add(cost,chi),geom);
  return [arr,z[0]+min(...slopes.map((s,i)=>sub(mul(s,reg),adj[i])[0]))];
 }
 const H=[2n*q[1]+3000000n*N,2n*k[1]+1200000n*N,60n*N];
 function visit(box,depth){
  const err=H.map((x,i)=>{
   let h=box[1<<i][0][i]-box[0][0][i];
   return -floor(-x*h*h,8n*N*N)
  });
  if(box.map(v=>v[1]).reduce(min)-err[0]-err[1]-err[2]>=target){
   leaves++;deepest=Math.max(deepest,depth);return
  }
  check(depth<32,'The requested lower bound failed');
  const step=1<<err.indexOf(err.reduce(max));
  const l=box.slice(),r=box.slice();
  for(let i=0;i<8;i++)if(!(i&step)){
   const mid=box[i][0].map((a,j)=>{let x=a+box[i+step][0][j];check(x%2n===0n,'Grid division');return x/2n});
   l[i+step]=r[i]=corner(mid)
  }
  visit(l,depth+1);visit(r,depth+1)
 }
 const bank=grid.rulers.map((plane,i)=>plane.map((row,j)=>row.map(([rd,rs],k)=>corner([grid.b[j],grid.c[k],grid.mass[i],rd,rs].map(dec)))));
 for(let i=0;i<4;i++)for(let j=0;j<16;j++)for(let k=0;k<16;k++){
  visit(Array.from({length:8},(_,a)=>bank[i+(a>>2)][j+(a&1)][k+((a>>1)&1)]),0)
 }
 return {leaves,deepest,lower_millionths:witness.lower}
}
export async function verify(bytes){
 const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)),x=>x.toString(16).padStart(2,'0')).join('');
 const cert=JSON.parse(new TextDecoder().decode(bytes));
 check(pins[cert.catalog]===hash,'Certificate hash mismatch');
 const results={};
 for(const kind of ['switch','LCDM'])results[kind]=nuisance(cert.grid,cert.cases[kind].bound);
 return {catalog:cert.catalog,scope:'NUISANCE_ONLY',results}
}
if(typeof process!=='undefined'&&process.versions?.node){
 const fs=await import('node:fs/promises');
 for(const name of Object.keys(pins)){
  const bytes=await fs.readFile(new URL('./certificates/'+name+'.json',import.meta.url));
  console.log(JSON.stringify(await verify(bytes)));
  bytes[10]^=1;
  let failed=false;try{await verify(bytes)}catch{failed=true}
  check(failed,'Changed bytes passed')
 }
}
