#!/usr/bin/env node
// Compute only the requested band of cutoffs.
// Node.js, no packages. Verify a range of cutoffs in the multiplication ribbon.
// node ribbon_band.cjs 10000000277 10000000279 --from 7600 --through 8100 --state check10.jsonl
// node ribbon_band.cjs 100000000817 100000000819 --from 19000 --through 20000 --state check11.jsonl
// node ribbon_band.cjs --self-test
// Never share a state file between processes. Rerun with the same arguments
// to resume. A finished state can also be read to reprint the result.
// All counts in the requested band are exact. This code skips earlier
// cutoffs and does not attempt an exact prime count.
'use strict';

const wheel=[1,7,11,13,17,19,23,29];
const lane=new Uint8Array(30),pop=new Uint8Array(256);
const firstLane=new Uint8Array(256),next=new Uint8Array(30),gap=new Uint8Array(30);
for(let i=0;i<8;i++) {
  lane[wheel[i]]=1<<i;
  gap[wheel[i]]=(wheel[i+1]||31)-wheel[i];
}
for(let i=0;i<30;i++) next[i]=wheel.find(v=>v>=i);
for(let i=1;i<256;i++) {
  pop[i]=1+pop[i&(i-1)];
  firstLane[i]=wheel[31-Math.clz32(i&-i)];
}

// For a fixed BigInt A, compute A mod m in exact integer limbs.
// Each fold is smaller than 2^53 even when A is a 23-digit square.
function remainders(A,maxMod) {
  const max=9007199254740991n;
  if(A<=max) {const x=Number(A);return m=>x%m;}
  const R=max/BigInt(maxMod);
  if(R<2n) throw Error('Modulus too large');
  const r=Number(R), b=Number(A%R);
  A/=R;
  if(A<=max) {const a=Number(A);return m=>((a%m)*r+b)%m;}
  const c=Number(A%R);
  A/=R;
  if(A<=max) {const a=Number(A);return m=>((((a%m)*r+c)%m)*r+b)%m;}
  const more=[];
  while(A>max){more.push(Number(A%R));A/=R;}
  const a=Number(A);
  return m=>{
    let x=a%m;
    for(let i=more.length-1;i>=0;--i) x=(x*r+more[i])%m;
    return (((x*r+c)%m)*r+b)%m;
  };
}

function plan(P,Q,from,through,open=false) {
  if(![P,Q,from,through].every(Number.isSafeInteger)||P<3||Q<=P||
     from<5||from>through||through>Q)
    throw Error('Use integer roots 3 <= P < Q and 5 <= from <= through <= Q');
  const L=BigInt(P)**2n+BigInt(open), U=BigInt(Q)**2n-BigInt(open);
  const width=U-L+1n, max=9007199254740991n;
  if(BigInt(through)>=L)throw Error('Each cutoff must be below the interval');
  if(width*BigInt(BigInt(Q).toString(2).length+1)+BigInt(Q)>max||BigInt(Q)*64n>max)
    throw Error('Interval too wide for exact counters');
  const low=Number(L%30n),H=Number(width),base=L-BigInt(low);
  const basePrimes=[],latePrimes=[],mark=new Uint8Array(through+1);
  for(let p=2;p<=through;p++)if(!mark[p]){
    for(let i=p*p;i<=through;i+=p)mark[i]=1;
    if(p>=7) (p<=from?basePrimes:latePrimes).push(p);
  }
  return {P,Q,L,U,H,open,base,low,from,through,basePrimes,latePrimes,
          keys:[from,...latePrimes],end:Q-Number(open),groups:Math.ceil((low+H)/30)};
}

// One byte covers 30 consecutive integers. Store just the eight residues
// coprime to 30. For each sieving prime use eight progressions of stride p
// in byte coordinates, one for each unit class of its cofactor.
function strikes(primes,base) {
  const starts=new Float64Array(8*primes.length);
  const bits=new Uint8Array(starts.length);
  let t=0;
  for(const p of primes){
    const m=30*p, r=Number(base%BigInt(m));
    for(let i=0;i<8;i++){
      let j=p*wheel[i]-r;
      if(j<0)j+=m;
      starts[t]=Math.floor(j/30);bits[t++]=lane[j%30];
    }
  }
  return {primes,starts,bits};
}

function sieve(buf,n,st) {
  const {primes,starts,bits}=st;
  buf.fill(255,0,n);
  let t=0;
  for(let i=0;i<primes.length;i++){
    const p=primes[i];
    for(let k=0;k<8;k++,t++){
      const mask=255^bits[t];
      let j=starts[t];
      for(;j<n;j+=p)buf[j]&=mask;
      starts[t]=j-n;
    }
  }
}

function *rowChunks(cfg,chunk) {
  const st=strikes(cfg.basePrimes,0n);
  const total=Math.floor(cfg.end/30)+1;
  const buf=new Uint8Array(Math.min(total,chunk));
  for(let g=0;g<total;g+=chunk) {
    const n=Math.min(chunk,total-g);
    sieve(buf,n,st);
    if(!g) buf[0]&=254; // row 1
    if(g+n===total)for(const w of wheel)if(w>cfg.end%30)buf[n-1]&=255^lane[w];
    yield {g,n,buf};
  }
}

// Generate independent product blocks. Early primes remove both rows and
// columns. The second mask records labels lost at some later prime in the
// band. Only those comparatively rare cells need their precise cutoff.
function compute(cfg,options={}) {
  const {P,Q,low,H,base,groups,open,basePrimes,latePrimes,keys}=cfg;
  const size=Math.min(options.size||268435456,groups);
  const chunk=options.chunk||524288;
  const numBlocks=Math.ceil(groups/size);
  const state=options.restore||{done:0,s:Array(keys.length).fill(0),g:Array(keys.length).fill(0)};
  const {s,g}=state;
  if(state.done<numBlocks){
    const alive=new Uint8Array(size),lost=new Uint8Array(size);
    const keep=options.cache===undefined?cfg.end<=12000000000:options.cache;
    let cached=null;
    if(keep&&numBlocks-state.done>1) {
      cached=[];
      for(const {g,n,buf} of rowChunks(cfg,chunk))cached.push({g,n,buf:buf.slice(0,n)});
    }
    for(let batch=state.done;batch<numBlocks;batch++) {
      const offset=batch*size;
      const origin=base+30n*BigInt(offset),len=Math.min(size,groups-offset);
      const hi=Math.min(len*30,low+H-offset*30);
      const rem=remainders(origin,30*Q);
      const early=strikes(basePrimes,origin), late=strikes(latePrimes,origin);
      const minus=latePrimes.map(p=>(p-rem(p))%p);
      let labels=0,hits=0;
      for(let x=0;x<len;x+=chunk){
        const n=Math.min(chunk,len-x);
        const live=alive.subarray(x,x+n),gone=lost.subarray(x,x+n);
        sieve(live,n,early);
        gone.fill(0);
        if(batch===0 && x===0)for(const w of wheel)if(w<low)live[0]&=255^lane[w];
        if(x+n===len)for(const w of wheel)if((len-1)*30+w>=hi)live[n-1]&=255^lane[w];
        for(let j=0;j<n;j++)labels+=pop[live[j]];
        let t=0;
        for(let i=0;i<latePrimes.length;i++){
          let count=0;
          const p=latePrimes[i];
          for(let k=0;k<8;k++,t++){
            const bit=late.bits[t];
            let j=late.starts[t];
            for(;j<n;j+=p)if((live[j]&bit)&&!(gone[j]&bit)){
              gone[j]|=bit;count++;
            }
            late.starts[t]=j-n;
          }
          s[i+1]+=count;
        }
      }
      s[0]+=labels;
      for(const rc of (cached||rowChunks(cfg,chunk))) {
        const {g:group,n,buf}=rc;
        for(let i=0;i<n;i++) {
          for(let m=buf[i];m;m&=m-1) {
            const a=30*(group+i)+firstLane[m];
            const r=rem(30*a);
            let b=Math.ceil(r/a),j=b*a-r;
            if(a>P) {
              const d=(a-P)*(a+P)-Number(open)+low-30*offset;
              if(d>j){j=d;b=a%30;}
            }
            if(j>=hi)continue;
            if(b===30)b=0;
            let w=next[b];
            j+=(w-b)*a;
            while(j<hi) {
              const index=Math.floor(j/30),bit=lane[j-30*index];
              if(alive[index]&bit) {
                hits++;
                if(lost[index]&bit) {
                  let u=0;
                  while(u<latePrimes.length&&j%latePrimes[u]!==minus[u])++u;
                  if(u===latePrimes.length)throw Error('Cutoff lookup failed');
                  ++g[u+1];
                }
              }
              const delta=gap[w];
              w+=delta;if(w>=30)w-=30;
              j+=delta*a;
            }
          }
        }
      }
      g[0]+=hits;
      state.done=batch+1;
      if(options.checkpoint)options.checkpoint(state,numBlocks);
    }
  }
  let S=s[0],G=g[0];
  const rows=[[keys[0],S,G,S-G]];
  for(let i=1;i<keys.length;i++){
    if(g[i]<s[i])throw Error('A removed label lost no cell');
    S-=s[i];G-=g[i];
    if(G<0||S<0)throw Error('Invalid subtotal');
    rows.push([keys[i],S,G,S-G]);
  }
  return rows;
}

function selfTest(){
  const ref=[
    [29,31,true,5,7,[[5,31,17],[7,26,10]]],
    [1019,1021,false,5,31,[[5,1089,1573],[11,849,880],[13,785,725],[31,626,393]]],
    [99989,99991,false,71,83,[[73,50409,51365],[79,49778,49737],[83,49178,48315]]],
    [100151,100153,false,71,83,[[79,49886,49914],[83,49284,48478]]],
    [1000037,1000039,false,173,223,[[197,417813,420696],[199,415706,415586]]]
  ];
  for(const [P,Q,open,from,through,expected] of ref){
    const cfg=plan(P,Q,from,through,open);
    let saved=null;
    const opt={size:P<2000?11:32768,chunk:P<2000?3:8192,cache:false,
       checkpoint:s=>{if(s.done===1)saved=JSON.parse(JSON.stringify(s));}};
    const rows=compute(cfg,opt);
    for(const [p,a,b] of expected){
      const r=rows.find(t=>t[0]===p);
      if(!r||r[1]!==a||r[2]!==b)throw Error('Failed at '+P+' through '+p);
    }
    const again=compute(cfg,{...opt,cache:true,restore:saved});
    if(JSON.stringify(rows)!==JSON.stringify(again))throw Error('Resume check failed');
  }
  for(const P of [100000037,1000000007,10000000277,100000000817]){
    const L=BigInt(P)**2n;
    for(const off of [0,1,750000000,4*P]) {
      const base=L+BigInt(off),mod=remainders(base,30*(P+2));
      for(const a of [7,7919,19541,1000003,Math.floor(P/2),P-1,P,P+1,P+2]){
        for(const m of [a,30*a])
          if(mod(m)!==Number(base%BigInt(m)))throw Error('Remainder check failed');
      }
    }
  }
  console.log('Reference, resume and large-square checks passed.');
}

// Append one cumulative record per completed block. Never replace a file.
// Reject unrelated data or inconsistent totals. A partial trailing record
// left by an interruption is ignored and separated from the next record.
function journal(path,key,nKeys,blocks){
  const fs=require('node:fs');
  const header=JSON.stringify(['ribbon-band-v1',key]);
  let restore=null;
  if(!fs.existsSync(path)) {
    fs.writeFileSync(path,header+'\n',{flag:'wx'});
  } else {
    const data=fs.readFileSync(path,'utf8');
    const lines=data.split('\n');
    if(lines.shift()!==header)throw Error('State belongs to another run. Use the original roots, cutoffs and --mib or a new file.');
    const rest=lines.pop();
    let n=0;
    for(const line of lines) {
      if(!line||line.endsWith('!partial'))continue;
      const rec=JSON.parse(line);
      if(!rec||rec.done!==n+1||rec.done>blocks||
         ![rec.s,rec.g].every(a=>Array.isArray(a)&&a.length===nKeys&&a.every(x=>Number.isSafeInteger(x)&&x>=0)))
        throw Error('State incomplete or inconsistent. Preserve this file and use a new name.');
      restore=rec;n++;
    }
    if(rest) fs.appendFileSync(path,'!partial\n');
  }
  return {restore,save:s=>fs.appendFileSync(path,JSON.stringify(s)+'\n')};
}

function main(args){
  const usage='node ribbon_band.cjs P Q --from z0 --through z1 [--open] [--state new.jsonl] [--mib 512] [--cache-rows | --stream-rows] [--all]';
  if(args[0]==='--self-test')return selfTest();
  if(args[0]==='--help'||!args.length){
    console.log(usage);
    console.log('Exact cutoff search in a selected band. No dependencies.');
    console.log('The endpoints are included unless --open is set.');
    console.log('--state saves after each product block. Use a separate file per run.');
    console.log('--mib sets product mask memory in MiB, from 8 to 2048.');
    console.log('Rows up to 12 billion are cached across blocks by default.');
    console.log('--cache-rows forces caching, about Q/30 extra bytes. --stream-rows saves memory.');
    console.log('--all prints the full band. The default shows the crossing and endpoints.');
    return;
  }
  let from,through,open=false,path,cache,all=false,mib=512;
  const P=Number(args[0]),Q=Number(args[1]);
  for(let i=2;i<args.length;i++){
    if(args[i]==='--from'&&args[i+1])from=Number(args[++i]);
    else if(args[i]==='--through'&&args[i+1])through=Number(args[++i]);
    else if(args[i]==='--state'&&args[i+1])path=args[++i];
    else if(args[i]==='--mib'&&args[i+1])mib=Number(args[++i]);
    else if(args[i]==='--open')open=true;
    else if(args[i]==='--cache-rows')cache=true;
    else if(args[i]==='--stream-rows')cache=false;
    else if(args[i]==='--all')all=true;
    else throw Error(usage);
  }
  if(!Number.isInteger(mib)||mib<8||mib>2048) throw Error('Choose --mib between 8 and 2048.');
  const cfg=plan(P,Q,from,through,open);
  const size=mib*524288, blocks=Math.ceil(cfg.groups/size);
  const state=path?journal(path,[P,Q,open,from,through,size],cfg.keys.length,blocks):null;
  const restore=state?state.restore:null;
  const done=restore?restore.done:0;
  const fmt=n=>n.toLocaleString('en-US');
  console.log('Interval ['+fmt(cfg.L)+', '+fmt(cfg.U)+']');
  console.log('Cutoffs '+from+' through '+through+'   Blocks completed: '+done+'/'+blocks);
  if(done<blocks){
    const cached=(cache===undefined?cfg.end<=12000000000:cache)&&blocks-done>1;
    console.log('Product masks up to '+mib+' MiB. '+(cached?'Caching rows, about '+Math.ceil((cfg.end+1)/30/1048576)+' MiB extra.':'Streaming rows.'));
  }
  const t0=Date.now();
  const rows=compute(cfg,{size,cache,restore,checkpoint:(s,k)=>{
    if(state)state.save(s);
    const elapsed=(Date.now()-t0)/1000;
    console.error('Completed block '+s.done+'/'+k+'   Session '+Math.round(elapsed)+' s'+(state?'   saved':''));
  }});
  const i=rows.findIndex(r=>r[3]>=4);
  if(i<0)console.log('No success through '+through+'. Try a higher band.');
  else if(i===0)console.log('Already successful at '+from+'. An earlier cutoff may also work.');
  else console.log('First cutoff guaranteeing four: '+rows[i][0]);
  console.log('     Through             Labels              Cells         Difference       Guaranteed');
  for(let j=0;j<rows.length;j++){
    if(!all&&j>0&&j+1<rows.length&&(i<0||Math.abs(i-j)>2))continue;
    const [p,s,g,d]=rows[j];
    console.log(fmt(p).padStart(12)+[s,g,d].map(x=>fmt(x).padStart(19)).join('')+fmt(Math.max(0,d)).padStart(17));
  }
}
try { main(process.argv.slice(2)); }
catch(e){ console.error(e.message);process.exitCode=1; }		
