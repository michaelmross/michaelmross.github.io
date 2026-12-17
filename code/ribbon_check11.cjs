#!/usr/bin/env node
// Read-only audit of the completed ribbon-band-v1 journal for 100000000817.
// node ribbon_check11.cjs data/check11.jsonl [--blocks | --steps]
// Validates and aggregates the saved integer counters. Does not redo the sieve.
'use strict';
const fs=require('node:fs');
function check(ok,msg) { if(!ok) throw Error(msg); }
function prime(n) {
  if(n<2) return false;
  for(let j=2;j*j<=n;j++) if(n%j===0) return false;
  return true;
}
const P=100000000817,Q=P+2,H=4*P+3;
const lambda=0.8096258168276182;
const sum=a=>a.reduce((s,t)=>s+t,0);
const pos=x=>Math.max(0,x);
function read(file) {
  const lines=fs.readFileSync(file,'utf8').replace(/^\uFEFF/,'').trim().split(/\r?\n/);
  const header=JSON.parse(lines.shift());
  check(JSON.stringify(header)===JSON.stringify(['ribbon-band-v1',[P,Q,false,19000,20000,268435456]]),'Unexpected run header');
  check(prime(P)&&prime(Q),'Expected twin primes');
  const keys=[19000];
  for(let r=19001;r<=20000;r++)if(prime(r))keys.push(r);
  const lo=BigInt(P)**2n,hi=BigInt(Q)**2n,base=lo-lo%30n,span=30n*BigInt(header[1][5]);
  const N=Number((hi-base)/span+1n);
  const data=lines.filter(l=>l.trim()&&!l.endsWith('!partial')).map(l=>JSON.parse(l));
  check(data.length===N,'Need the finished journal with '+N+' complete blocks');
  let prev;
  const blocks=[];
  for(let j=0;j<N;j++){
    const rec=data[j], {done,s,g}=rec;
    check(done===j+1,'Missing or duplicate record at '+(j+1));
    for(const a of [s,g])check(Array.isArray(a)&&a.length===keys.length&&a.every(v=>Number.isSafeInteger(v)&&v>=0),'Invalid counters at '+done);
    let S=s[0],G=g[0];
    const start=j===0?lo:base+BigInt(j)*span,end=j===N-1?hi:base+BigInt(j+1)*span-1n;
    const cumulative={},block={};
    for(let i=0;i<keys.length;i++) {
      const z=keys[i],ds=s[i]-(prev?prev.s[i]:0),dg=g[i]-(prev?prev.g[i]:0);
      check(ds>=0&&dg>=0&&(!i||dg>=ds),'Invalid loss in block '+done);
      if(i) {S-=s[i]; G-=g[i];}
      cumulative[z]={S,G,B:S-G};
      const last=j?blocks[j-1].cumulative[z]:{S:0,G:0,B:0};
      block[z]={S:S-last.S,G:G-last.G,B:S-G-last.B};
      check(block[z].S>=0&&block[z].G>=0&&block[z].S<=Number(end-start+1n),'Bad subtotal');
    }
    blocks.push({done,start,end,cumulative,block,first:keys.find(r=>block[r].B>=4),prefix:keys.find(r=>cumulative[r].B>=4)});
    prev=rec;
  }
  return {keys,blocks};
}
// Best lower bound using exactly k nonempty contiguous runs of whole blocks.
function optimal(blocks,r) {
  const b=[0,...blocks.map(x=>x.cumulative[r].B)],n=blocks.length;
  let prior=Array(n+1).fill(-Infinity);
  prior[0]=0;
  const out=[];
  for(let k=1;k<=n;k++){
    const curr=Array(n+1).fill(-Infinity);
    for(let j=k;j<=n;j++)for(let i=k-1;i<j;i++){
      curr[j]=Math.max(curr[j],prior[i]+pos(b[j]-b[i]));
    }
    out.push(curr[n]);
    prior=curr;
  }
  return out;
}
function main(args) {
  if(args.includes('--help')){console.log('node ribbon_check11.cjs data/check11.jsonl [--blocks | --steps]');return;}
  const file=args.find(v=>!v.startsWith('--'))||require('node:path').join(__dirname,'..','data','check11.jsonl');
  const {keys,blocks}=read(file),last=blocks[blocks.length-1].cumulative;
  const first=keys.find(r=>last[r].B>=4),split=r=>sum(blocks.map(x=>pos(x.block[r].B)));
  const steps=keys.slice(1).map((r,i)=>{
    const a=last[keys[i]],b=last[r],jump=b.B-a.B,est=lambda*H/(r*Math.log(r));
    return [r,a.S-b.S,a.G-b.G,jump,est,100*(jump-est)/est];
  });
  check(first===19531&&blocks.every(x=>x.prefix===first),'Unexpected crossing');
  check(keys.find(r=>split(r)>=4)===19507,'Unexpected subdivision result');
  check(last[19507].B===-1383760&&last[19531].B===293674&&last[19997].B===77883039,'Unexpected balances');
  if(args.includes('--blocks')){
    console.log('block,first_label,last_label,block_first,prefix_first,B19501,B19507,B19531,B19541,cumulative_B19531');
    for(const x of blocks)console.log([x.done,x.start,x.end,x.first,x.prefix,...[19501,19507,19531,19541].map(r=>x.block[r].B),x.cumulative[19531].B].join(','));
    return;
  }
  if(args.includes('--steps')){
    console.log('cutoff,labels_removed,cells_removed,jump,mean_formula,signed_percent_vs_formula');
    for(const v of steps)console.log(v.join(','));
    return;
  }
  console.log('First cutoff '+first+' at all '+blocks.length+' prefixes. Exponent '+Math.log(first)/Math.log(P));
  console.log('cutoff,closed_labels,closed_cells,balance,positive_part_sum,successful_blocks,steps_from_actual');
  for(const z of [19309,19501,19507,19531,19541,19543,19997]){
    const {S,G,B}=last[z];
    console.log([z,S,G,B,split(z),blocks.filter(x=>x.block[z].B>=4).length,keys.indexOf(z)-keys.indexOf(first)].join(','));
  }
  for(const z of [19507,19531,19541]){
    const opt=optimal(blocks,z);
    console.log('Cutoff '+z+' | first successes in '+blocks.filter(t=>t.first===z).length+' blocks | optimal bounds at 1..5 pieces '+opt.slice(0,5).join(', ')+
      ' | fewest pieces for full positive sum '+(opt.indexOf(split(z))+1));
  }
  for(const x of blocks.filter(x=>x.block[19507].B>0))console.log('At 19507 block '+x.done+' gives '+x.block[19507].B);
  const prefix=blocks.slice(0,-1).map(x=>x.cumulative[19507].B);
  console.log('Best proper prefix and suffix at 19507',Math.max(...prefix),last[19507].B-Math.min(...prefix));
  const errors=steps.map(x=>Math.abs(x[5])).sort((a,b)=>a-b),m=errors.length/2;
  console.log('Median / max absolute percent vs jump formula',(errors[m-1]+errors[m])/2,errors[errors.length-1]);
  const a=BigInt(P);
  check(89125n**20n<=a**9n && a**9n<89126n**20n,'Power cutoff failed');
  // e > sum(1/k!, k=0..6) = 1957/720, so log P < 507/20.
  check(1957n**507n>a**20n*720n**507n,'Log bound failed');
  check(507n**2n*BigInt(last[19531].S-2)<146n*400n*a,'Boundary estimate failed');
  const maxS=last[19997].S-2, minB=last[19997].B;
  check(507n**2n*BigInt(maxS)<146n*400n*a&&minB>=146,'Coarse bound failed');
  console.log('Open interval at 89125 | balance >= '+minB+' | S log^2(P)/P <= '+maxS*Math.log(P)**2/P+' (approximate), strictly below 146 by integer check.');
}
try{main(process.argv.slice(2));}catch(e){console.error(e.message);process.exitCode=1;}  
