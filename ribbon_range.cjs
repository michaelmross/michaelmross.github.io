#!/usr/bin/env node
// ribbon_range.cjs   |   Exact prime counts and geometric cutoffs
// Run this program for successive pairs of prime squares. Use --profile for the full set of cutoff statistics.
// Run with Node.js. No npm packages. See --help and --self-test.
// All input and output intervals are OPEN at both prime squares.
'use strict';

function check(ok, msg) { if (!ok) throw Error(msg); }
const MAX_X = 1e15;
const W = [1,7,11,13,17,19,23,29], wheel = new Uint8Array(30);
const next = new Uint8Array(30), step = new Uint8Array(30*30);
const bit = new Uint8Array(30), rank = new Uint8Array(30);
for (let i=0;i<8;i++) { bit[W[i]]=1<<i; rank[W[i]]=i; }
for (let r=0;r<30;r++) {
  let j=0;
  while (!bit[(r+j)%30]) j++;
  next[r]=j;
  let k=1;
  while (!bit[(r+k)%30]) k++;
  wheel[r]=k;
}
for (const p of W) for (const r of W) {
  let j=1;
  while (!bit[(r+j*p)%30]) ++j;
  step[p*30+r]=j;
}
function icbrt(n) {
  let c=Math.floor(Math.cbrt(n));
  while ((c+1)*(c+1)*(c+1)<=n) c++;
  while (c*c*c>n) c--;
  return c;
}
function isqrt(n) {
  let x=Math.floor(Math.sqrt(n));
  while ((x+1)*(x+1)<=n) ++x;
  while (x*x>n) --x;
  return x;
}
function primeTable(n, shared=false) {
  const mark=new Uint8Array((n>>1)+1);
  for (let i=3;i*i<=n;i+=2) if (!mark[i>>1])
    for (let j=i*i;j<=n;j+=i+i) mark[j>>1]=1;
  let npr=1;
  for (let i=3;i<=n;i+=2) if (!mark[i>>1]) ++npr;
  const a=shared ? new Uint32Array(new SharedArrayBuffer(4*npr)) : new Uint32Array(npr);
  a[0]=2;
  for (let i=3,t=1;i<=n;i+=2) if (!mark[i>>1]) a[t++]=i;
  return a;
}
function lower(a,n) {
  let i=0,j=a.length;
  while (i<j) { const k=(i+j)>>>1; if (a[k]<n) i=k+1; else j=k; }
  return i;
}
// Bit i in byte j represents the label base+30*j+W[i]. All bases are multiples of 30.
// The precomputed period is valid at labels above 19 and cutoff >=19.
function seedTable() {
  const n=7*11*13*17*19, seed=new Uint8Array(n);
  seed.fill(255);
  for (const p of [7,11,13,17,19]) for (const w of W) {
    const mask=255^bit[p*w%30];
    for (let j=Math.floor(p*w/30);j<n;j+=p) seed[j]&=mask;
  }
  return seed;
}
const seed=seedTable();
function fillPeriod(buf,len,group) {
  let i=group%seed.length,m=Math.min(len,seed.length-i);
  buf.set(seed.subarray(i,i+m));
  while (m<len) {
    const l=Math.min(seed.length,len-m);
    buf.set(seed.subarray(0,l),m);
    m+=l;
  }
}
function trimEdges(buf,n,lo,hi) {
  // lo is the first included offset in byte zero. hi is the last in byte n-1.
  for (let i=0;i<8;i++) {
    if (W[i]<lo) buf[0]&=255^(1<<i);
    if (W[i]>hi) buf[n-1]&=255^(1<<i);
  }
}
function total(buf,words,n) {
  const m=n>>>2;
  let s=0;
  for (let i=0;i<m;i++) {
    let v=words[i];
    v-=((v>>>1)&0x55555555);
    v=(v&0x33333333)+((v>>>2)&0x33333333);
    s+=(((v+(v>>>4))&0x0f0f0f0f)*0x01010101)>>>24;
  }
  for (let i=m*4;i<n;i++) for(let v=buf[i];v;v&=v-1) ++s;
  return s;
}
// Each of the eight multiplier residues gives one progression of byte indices.
// For the presieve we want ALL multiples. For rows above z we start at p^2.
function strikeSmall(buf,n,group,pr,from,to,triangular) {
  for (let i=from;i<to;i++) {
    const p=pr[i], stop=triangular ? Math.max(group,Math.floor(p*p/30)) : group;
    const rem=stop%p;
    for (let w=0;w<8;w++) {
      const x=p*W[w], mask=255^bit[x%30];
      let j=Math.floor(x/30)-rem;
      if(j<0) j+=p;
      j+=stop-group;
      for (;j<n;j+=p) buf[j]&=mask;
    }
  }
}
// For long strides carry the offset of the next admissible product from
// one tile to the next. Each row enters when its diagonal reaches the tile.
function strikeLong(buf,n,base,pr,from,to,old,offsets) {
  const len=n*30;
  for (let i=from;i<to;i++) {
    const p=pr[i], k=(p%30)*30;
    let j;
    if (i<old) j=offsets[i];
    else {
      let b=Math.max(p,Math.ceil(base/p));
      b+=next[b%30];
      j=p*b-base;
    }
    for (;j<len;) {
      const r=j%30;
      buf[(j/30)|0]&=255^bit[r];
      j+=p*step[k+r];
    }
    offsets[i]=j-len;
  }
}
// At the cube-root cutoff every occupied cell ab has prime a,b and a<=b.
// The second pass strikes exactly these cells, with no duplicate surviving product.
function fastCount(pr,i,space) {
  const p=pr[i],q=pr[i+1],L=p*p+1,U=q*q-1,z=icbrt(U);
  if (z<19) return direct(p,q,pr,space);
  const {buf,words,offsets}=space;
  const start=Math.floor(L/30),end=Math.floor(U/30)+1;
  const cut=lower(pr,z+1), split=Math.max(cut,lower(pr,Math.min(120000,buf.length>>>3)));
  let S=0,C=0,old=0;
  for(let g=start;g<end;g+=buf.length) {
    const n=Math.min(end-g,buf.length),base=g*30;
    const top=Math.min(U,base+n*30-1);
    const finish=lower(pr,isqrt(top)+1);
    fillPeriod(buf,n,g);
    strikeSmall(buf,n,g,pr,8,cut,false);
    trimEdges(buf,n,g===start?L%30:0,g+n===end?U%30:29);
    const s=total(buf,words,n);
    strikeSmall(buf,n,g,pr,cut,Math.min(split,finish),true);
    strikeLong(buf,n,base,pr,split,finish,old,offsets);
    old=finish;
    const left=total(buf,words,n);
    S+=s;
    C+=left;
  }
  return {count:C,z,S,G:S-C};
}
function scratch(pr,tile=1<<20) {
  const buf=new Uint8Array(tile);
  return {buf,words:new Uint32Array(buf.buffer,0,tile>>>2),offsets:new Uint32Array(pr.length)};
}


// The reciprocal prediction is computed for ALL roots in one segmented
// sweep of row indices a. Its crossing moves only to the right as p grows.
// Rounding here has no role in certification. We also record the actual signed
// balance at the predicted cutoff, including failures.
function predictions(pr,shared=false) {
  const out=shared?new Uint32Array(new SharedArrayBuffer(4*pr.length)):new Uint32Array(pr.length);
  const mass=new Float64Array(pr.length),spf=new Uint16Array(1<<18);
  let t=0,head=0,sum=0,error=0;
  function add(x) {
    const y=x-error,v=sum+y;
    error=(v-sum)-y; sum=v;
  }
  for(let lo=2;lo<=pr[pr.length-1];lo+=spf.length) {
    const hi=Math.min(lo+spf.length-1,pr[pr.length-1]);
    spf.fill(0);
    for(let i=0;pr[i]*pr[i]<=hi;i++) {
      const p=pr[i];
      for(let j=Math.max(p*p,Math.ceil(lo/p)*p)-lo;j<=hi-lo;j+=p)
        if(!spf[j]) spf[j]=i+1;
    }
    for(let a=lo;a<=hi;a++) {
      const code=spf[a-lo],i=code?code-1:t;
      if(i>=head) { const v=1/a; mass[i]+=v; add(v); }
      if(!code) {
        while(sum>=1 && head<=t) add(-mass[head++]);
        out[t++]=head?pr[head-1]:0;
      }
    }
  }
  check(t===pr.length,'Row prediction indexing error.');
  return out;
}

// Histogram of label and cell losses at each least prime. Code u=i+1 is
// prime pr[i]. Code cut+1 collects all least primes above the cube cutoff.
function history(pr,z,baseCut) {
  const cut=lower(pr,z+1);
  check(cut<65534,'Too many prime codes');
  return {cut,baseCut,z,S:0,G:0,Ld:new Float64Array(cut+2),Gd:new Float64Array(cut+2)};
}
function finishHistory(pr,h,pred) {
  let {S,G,baseCut,cut,z,Ld,Gd}=h;
  let atPred=null,four=null,at4=null,exact=0,prev=null,atPrev=null,s4=null,g4=null;
  function record(p) {
    if(pred!==undefined && p<=pred) atPred=S-G;
    if (four===null) {
      if (S-G>=4) { four=p; at4=S-G; s4=S; g4=G; }
      else { prev=p; atPrev=S-G; }
    }
  }
  record(baseCut?pr[baseCut-1]:0);
  for (let u=baseCut+1;u<=cut;u++) {
    check(Gd[u]>=Ld[u],'Negative multiplicity loss');
    if (Gd[u]>Ld[u]) exact=pr[u-1];
    S-=Ld[u]; G-=Gd[u]; record(pr[u-1]);
  }
  check(G===Ld[cut+1] && G===Gd[cut+1] && S>=G,'Cube-root check failed');
  // If the starting balance is already exact we must recover earlier rows too.
  if (baseCut && (exact===0 || h.S-h.G>=4 || (pred!==undefined && atPred===null))) return null;
  return {count:S-G,z,S,G,prev,atPrev,four,s4,g4,at4,exact,pred,atPred};
}
// Reference path with all integral rows, for small cells and for recovery if
// the accelerated profile starts beyond either threshold. No primality test.
function direct(p,q,pr,space,pred) {
  const L=p*p+1,U=q*q-1,h=history(pr,icbrt(U),0);
  const lookup=new Uint16Array(q+1);
  for (let i=0;i<h.cut;i++) lookup[pr[i]]=i+1;
  const size=Math.min(U-L+1,1<<22), tag=new Uint16Array(size);
  h.S=U-L+1;
  for (let b=L;b<=U;b+=size) {
    const n=Math.min(size,U-b+1);
    tag.fill(0,0,n);
    for(let a=2;a*a<b+n;a++) {
      const code=lookup[a] || h.cut+1;
      for(let j=Math.max(a*a,Math.ceil(b/a)*a)-b;j<n;j+=a) {
        if (!tag[j]) { tag[j]=code; ++h.Ld[code]; }
        ++h.Gd[tag[j]];
        ++h.G;
      }
    }
  }
  return finishHistory(pr,h,pred);
}
// For a >= 7 coprime to 30, visit just the wheel columns b>=a.
// A product is counted in every eligible row. Its first row is its least prime.
function visit(a,code,base,n,buf,tags,h) {
  let b=Math.max(a,Math.ceil(base/a));
  b+=next[b%30];
  const len=n*30,k=30*(a%30),Ld=h.Ld,Gd=h.Gd;
  for(let j=a*b-base;j<len;) {
    const r=j%30,t=(j/30)|0;
    if (buf[t]&bit[r]) {
      const index=t*8+rank[r];
      let u=tags[index];
      if (!u) { u=code; tags[index]=u; ++Ld[u]; }
      ++Gd[u];
    }
    j+=a*step[k+r];
  }
}
function profile(pr,i,space) {
  const p=pr[i],q=pr[i+1],L=p*p+1,U=q*q-1;
  const pred=space.pred ? space.pred[i] : undefined;
  if (q<4000) return direct(p,q,pr,space,pred);
  // A seed below the expected crossing. The cube-root row restriction means
  // every eligible row a<=q-1 is prime or a product of exactly two primes.
  const z=icbrt(U),seedZ=Math.max(19,icbrt(q-1),Math.floor(0.75*p**0.39));
  if(seedZ>=z) return direct(p,q,pr,space,pred);
  const first=lower(pr,seedZ+1),h=history(pr,z,first);
  const {buf,words}=space;
  const tile=Math.min(buf.length,1<<19);
  if (!space.tags) space.tags=new Uint16Array(tile*8);
  const tags=space.tags;
  const start=Math.floor(L/30),end=Math.floor(U/30)+1;
  for (let g=start;g<end;g+=tile) {
    const n=Math.min(tile,end-g),base=g*30;
    fillPeriod(buf,n,g);
    strikeSmall(buf,n,g,pr,8,first,false);
    trimEdges(buf,n,g===start?L%30:0,g+n===end?U%30:29);
    h.S+=total(buf,words,n);
    tags.fill(0,0,n*8);
    const top=isqrt(Math.min(U,base+n*30-1));
    for (let j=first;j<pr.length && pr[j]<=top;j++)
      visit(pr[j],Math.min(j+1,h.cut+1),base,n,buf,tags,h);
    // A composite row can only add extra hits to an existing prime row.
    const prior=h.Ld[h.cut+1];
    for (let j=first;pr[j]*pr[j]<=top;j++)
      for (let k=j;pr[j]*pr[k]<=top;k++)
        visit(pr[j]*pr[k],h.cut+1,base,n,buf,tags,h);
    check(prior===h.Ld[h.cut+1],'Composite row introduced a label');
  }
  for (const n of h.Gd) h.G+=n;
  return finishHistory(pr,h,pred) || direct(p,q,pr,space,pred);
}


const basic='p1,p2,Gap,Initial,Removed,Survivors,Ratio';
const cubeColumns='CubeZ,Labels,Cells';
const details='PreviousZ,PreviousBalance,FirstFour,LabelsAtFour,CellsAtFour,BalanceAtFour,FirstExact,PredictedZ,BalanceAtPrediction';
function header(o) {
  return basic+(o.cube?','+cubeColumns:'')+(o.every?','+details:'');
}
function nativeCount(exe,p,q) {
  const args=[String(p*p+1),String(q*q-1),'--threads=1','--count','--quiet'];
  const output=require('node:child_process').execFileSync(exe,args,
    {encoding:'utf8',windowsHide:true,stdio:['ignore','pipe','pipe']}).trim();
  const match=/^(?:Primes:\s*)?(\d+)$/i.exec(output);
  check(match,'Unrecognized primesieve count output: '+output.slice(0,120));
  return Number(match[1]);
}
function nativeCheck(exe) {
  if (exe) {
    check(nativeCount(exe,29,31)===16 && nativeCount(exe,1019,1021)===290,
      'External counting engine failed the two reference tests.');
  }
}
function row(pr,i,ordinal,o,space) {
  const p=pr[i],q=pr[i+1],H=q*q-p*p-1;
  const sample=o.every>0 && ordinal%o.every===0;
  let r;
  if (o.exe) r={count:nativeCount(o.exe,p,q)};
  else r=fastCount(pr,i,space);
  const c=r.count;
  check(Number.isSafeInteger(c)&&c>=0&&c<=H,'Count out of range at '+p);
  const a=[p,q,q-p,H,H-c,c,(c/H).toFixed(12)];
  if (o.cube) a.push(r.z,r.S,r.G);
  if (o.every) {
    if (sample) {
      const d=profile(pr,i,space);
      check(d.count===c && (o.exe || (d.S===r.S && d.G===r.G)),
        'Profile/count mismatch at '+p);
      a.push(d.prev,d.atPrev,d.four,d.s4,d.g4,d.at4,d.exact,d.pred,d.atPred);
    } else a.push('','','','','','','','','');
  }
  return a.join(',');
}
function parse(argv) {
  const o={start:3,workers:1,pilot:0,every:0,twins:false,cube:false,exe:'',out:'',
           plan:false,skip:[],limit:0,stop:0,checkOnly:false};
  const seen=new Set();
  for(let i=0;i<argv.length;i++) {
    const key=argv[i];
    check(key==='--skip-csv' || !seen.has(key),'Duplicate option '+key);
    seen.add(key);
    function take() {
      const s=argv[++i];
      check(s && !s.startsWith('--'),'Value needed for '+key);
      return s;
    }
    function num(max) {
      const s=take();
      check(/^\d+(?:e\+?\d+)?$/i.test(s),'Expected an integer for '+key);
      const n=Number(s);
      check(Number.isSafeInteger(n) && n>0 && n<=max,'Out of range for '+key);
      return n;
    }
    switch (key) {
    case '--start': o.start=num(isqrt(MAX_X)); break;
    case '--limit': o.limit=num(MAX_X); break;
    case '--end':
    case '--stop-root': o.stop=num(isqrt(MAX_X)); break;
    case '--skip-csv': o.skip.push(take()); break;
    case '--workers': o.workers=num(64); break;
    case '--pilot': o.pilot=num(10000000); break;
    case '--out': o.out=take(); break;
    case '--twins': o.twins=true; break;
    case '--cube': o.cube=true; break;
    case '--profile': o.every=1; break;
    case '--profile-every': o.every=num(10000000); break;
    case '--primesieve': o.exe=take(); break;
    case '--plan': o.plan=true; break;
    case '--check': o.checkOnly=true; break;
    default: throw Error('Unknown option '+key+'. See --help.');
    }
  }
  check(['--end','--limit','--stop-root'].filter(k=>seen.has(k)).length===1,
    'Choose one of --end Q, --stop-root Q or --limit X.');
  check(!seen.has('--profile')||!seen.has('--profile-every'),'Choose one profile option.');
  check(o.start>=3,'Brocard starts at p=3.');
  check(o.plan || o.out,'Choose a new or matching --out file.');
  check(!o.cube || !o.exe,'--cube requires the built-in engine.');
  // Preserve all valid v1 square-limit runs. When the square interpretation
  // cannot even reach the starting root, allow --limit to name an end root.
  if (o.limit) {
    const root=isqrt(o.limit);
    if(root<=o.start && o.limit>o.start && o.limit<=isqrt(MAX_X)) {
      o.stop=o.limit;
      o.limitAsRoot=true;
    } else o.stop=root;
  }
  check(o.stop>=5 && o.start<o.stop,'Empty range.');
  return o;
}
// Read previously completed intervals without changing the source files.
// Columns may be in any order. Quoted fields and UTF-8 BOM are supported.
function csvFields(line) {
  if(!line.includes('"')) return line.split(',');
  const fields=[];
  let value='',quoted=false;
  for(let i=0;i<line.length;i++) {
    const c=line[i];
    if(c==='"') {
      if(quoted && line[i+1]==='"') { value+='"'; ++i; }
      else quoted=!quoted;
    } else if (!quoted && c===',') { fields.push(value); value=''; }
    else value+=c;
  }
  check(!quoted,'Unclosed CSV field.');
  fields.push(value);
  return fields;
}
function priorReader(pr,o,counts,name) {
  let cols=null,lineNo=0;
  function read(line) {
    lineNo++;
    if(!line.trim()) return;
    const a=csvFields(line.replace(/^\uFEFF/,''));
    const where=name+' line '+lineNo;
    if(!cols) {
      const v=a.map(x=>x.trim().toLowerCase());
      cols=['p1','p2','survivors','initial','removed','gap'].map(c=>v.indexOf(c));
      check(cols.slice(0,3).every(k=>k>=0),where+' needs p1, p2 and Survivors columns.');
      return;
    }
    function value(k) {
      const t=(a[cols[k]]??'').trim();
      check(/^(?:\d+|\d{1,3}(?:,\d{3})+)$/.test(t),where+' has an invalid integer.');
      const n=Number(t.replace(/,/g,''));
      check(Number.isSafeInteger(n),where+' has an oversized integer.');
      return n;
    }
    const p=value(0),q=value(1);
    check(p<q,where+' has unordered roots.');
    if(p<o.start || q>o.stop || (o.twins && q-p!==2)) return;
    const i=lower(pr,p);
    check(pr[i]===p && pr[i+1]===q,where+' is not a consecutive prime pair.');
    const c=value(2),H=width(pr,i);
    check(c<=H && (cols[3]<0 || value(3)===H) &&
      (cols[4]<0 || value(4)===H-c) && (cols[5]<0 || value(5)===q-p),
      where+' has inconsistent counts.');
    check(!counts[i] || counts[i]===c+1,where+' disagrees with an earlier count at p='+p);
    counts[i]=c+1;
  }
  return {read,finish:()=>check(cols!==null,'No CSV header in '+name)};
}
async function readPrior(fs,pr,o) {
  if (!o.skip.length) return null;
  const path=require('node:path'),rl=require('node:readline');
  const counts=new Float64Array(pr.length);
  for(const file of o.skip) {
    if(o.out) check(path.resolve(file).toLowerCase()!==path.resolve(o.out).toLowerCase(),
      'Use a separate --out file for the missing cells.');
    const reader=priorReader(pr,o,counts,file);
    const stream=fs.createReadStream(file,{encoding:'utf8'});
    const lines=rl.createInterface({input:stream,crlfDelay:Infinity});
    try { for await(const line of lines) reader.read(line); reader.finish(); }
    finally { lines.close(); stream.destroy(); }
  }
  return counts;
}
function makePlan(pr,o,counts=null) {
  const first=lower(pr,o.start);
  const jobs=new Uint32Array(Math.max(0,pr.length-first-1));
  let n=0,work=0,skipped=0;
  for (let i=first;i<pr.length-1;i++) if (!o.twins || pr[i+1]-pr[i]===2) {
    if(counts && counts[i]) { ++skipped; continue; }
    jobs[n++]=i;
    work+=pr[i+1]*pr[i+1]-pr[i]*pr[i]-1;
  }
  check(n+skipped,'No complete cells in this range.');
  return {jobs:jobs.subarray(0,n),work,skipped};
}
function width(pr,i) { return pr[i+1]*pr[i+1]-pr[i]*pr[i]-1; }
const fmt=n=>n.toLocaleString('en-US');
function runTask(pr,o,space,task) {
  const lines=[];
  for (let j=0;j<task.ids.length;j++) lines.push(row(pr,task.ids[j],task.start+j,o,space));
  return {start:task.start,lines};
}
function taskFor(pr,jobs,start,end) {
  let t=start,m=0;
  do { m+=width(pr,jobs[t++]); } while (t<end && t-start<64 && m<300000000);
  return {start,ids:jobs.slice(start,t)};
}
// Check the sequence as well as the arithmetic, so an accidental change of
// range, profile schedule or output format cannot silently concatenate scans.
function inspect(line,pr,jobs,j,o) {
  const i=jobs[j];
  check(i!==undefined,'CSV has more rows than the selected range.');
  const v=line.split(','),c=Number(v[5]),H=width(pr,i);
  const bad='Mismatched CSV at data row '+(j+1)+' (expected p='+pr[i]+').';
  check(v.length===7+(o.cube?3:0)+(o.every?9:0) &&
    v[0]===String(pr[i]) && v[1]===String(pr[i+1]) &&
    v[2]===String(pr[i+1]-pr[i]) && v[3]===String(H) &&
    Number.isSafeInteger(c) && c>=0 && c<=H && v[5]===String(c) &&
    v[4]===String(H-c) && v[6]===(c/H).toFixed(12),bad);
  if(o.cube) check(v[7]===String(icbrt(pr[i+1]*pr[i+1]-1)) &&
    /^\d+$/.test(v[8]) && /^\d+$/.test(v[9]) && +v[8]<=H && +v[8]-v[9]===c,bad);
  if(o.every) {
    const b=v.slice(-9);
    if(j%o.every) check(b.every(x=>x===''),bad);
    else {
      const [prev,before,four,s,g,margin,exact]=b.map(Number);
      check(/^\d+$/.test(b[7]) && /^-?\d+$/.test(b[8]) && +b[7]<=pr[i] &&
        +b[8]<=c && (c<4 || ((+b[7]>=four)===(+b[8]>=4))),bad);
      check(Number.isSafeInteger(exact) && b[6]!=='' && exact>=0 &&
        exact<=icbrt(pr[i+1]*pr[i+1]-1),bad);
      if(c>=4) check(b.slice(2,6).every(x=>/^\d+$/.test(x)) &&
        four<=exact && margin>=4 && s-g===margin && margin<=c && s<=H &&
        (four===0 || (prev<four && before<4 && b[1]!=='')),bad);
      else check(b.slice(2,6).every(x=>x===''),bad);
    }
  }
  return c;
}
function scanCSV(fs,fd,pr,jobs,o) {
  const len=fs.fstatSync(fd).size;
  let pos=0,carry='',j=-1,sum=0,work=0,min=Infinity,minAt=null;
  const chunk=Buffer.alloc(1<<20);
  while(pos<len) {
    const n=fs.readSync(fd,chunk,0,Math.min(len-pos,chunk.length),pos);
    check(n>0,'Could not read CSV.');
    pos+=n;
    const rows=(carry+chunk.toString('latin1',0,n)).split('\n');
    carry=rows.pop();
    check(carry.length<512,'Unrecognized file or long CSV row.');
    for(const s of rows) {
      const line=s.endsWith('\r')?s.slice(0,-1):s;
      if(j===-1) check(line===header(o),'Header mismatch. Use a new output filename or the original options.');
      else {
        const c=inspect(line,pr,jobs,j,o);
        sum+=c;
        work+=width(pr,jobs[j]);
        if(c<min) { min=c; minAt=pr[jobs[j]]; }
      }
      ++j;
    }
  }
  check(j>=0,'Missing CSV header. Use a new filename.');
  if(carry) {
    check(!o.checkOnly,'Uncommitted last row. Resume to recompute it.');
    const prefix=jobs[j]===undefined?'':String(pr[jobs[j]])+',';
    check(prefix && (prefix.startsWith(carry)||carry.startsWith(prefix)) &&
          /^[0-9,.\r-]+$/.test(carry),'Unrecognized trailing data. File left intact.');
    fs.ftruncateSync(fd,len-carry.length);
    console.log('Discarded an interrupted last record. Recomputing that cell.');
  }
  return {n:j,sum,work,min,minAt};
}
function appendSync(fs,fd,s) {
  const buf=Buffer.from(s,'ascii'),base=fs.fstatSync(fd).size;
  for (let k=0;k<buf.length;) {
    const m=fs.writeSync(fd,buf,k,buf.length-k,base+k);
    check(m>0,'Write failed.');
    k+=m;
  }
  fs.fsyncSync(fd);
}
function lockCSV(fs,file) {
  const name=file+'.lock';
  const token='ribbon-range-v1 '+process.pid+'\n';
  for(let i=0;i<2;i++) {
    try {
      fs.writeFileSync(name,token,{flag:'wx'});
      return ()=>{ if (fs.readFileSync(name,'utf8')===token) fs.unlinkSync(name); };
    } catch(e) {
      if(e.code!=='EEXIST'||i) throw e;
      const m=/^ribbon-range-v1 (\d+)\n$/.exec(fs.readFileSync(name,'utf8'));
      check(m,'Unknown lock file. Check '+name);
      let alive=true;
      try { process.kill(Number(m[1]),0); } catch(err) {
        if(err.code==='ESRCH') alive=false; else throw err;
      }
      check(!alive,'Output in use by process '+m[1]+'.');
      fs.unlinkSync(name);
    }
  }
}


function runPool(threads,pr,o,jobs,start,end,commit,pred) {
  // Keep at most one uncommitted batch per worker. Only the parent writes.
  return new Promise((resolve,reject)=>{
    let give=start,needed=start,done=false;
    const workers=[],ready=new Map();
    function finish(err) {
      if(done) return;
      done=true;
      for(const w of workers) w.terminate();
      if(err) reject(err); else resolve();
    }
    function launch(w) {
      if(give>=end) return;
      const task=taskFor(pr,jobs,give,end);
      give+=task.ids.length;
      w.postMessage(task);
    }
    try {
      for(let j=0;j<Math.min(o.workers,end-start);j++) {
        const w=new threads.Worker(__filename,{workerData:{pr,o,pred}});
        workers.push(w);
        w.on('error',finish);
        w.on('exit',code=>{ if(!done) finish(Error('Worker exited early: '+code)); });
        w.on('message',result=>{
          if(done) return;
          try {
            ready.set(result.start,{result,w});
            while(ready.has(needed)) {
              const item=ready.get(needed);
              ready.delete(needed);
              commit(item.result);
              needed+=item.result.lines.length;
              launch(item.w);
            }
            if(needed===end) finish();
          } catch(e) { finish(e); }
        });
        launch(w);
      }
    } catch(e) { finish(e); }
  });
}
function duration(seconds) {
  if(seconds>=86400) return (seconds/86400).toFixed(2)+' d';
  if(seconds>=3600) return (seconds/3600).toFixed(2)+' h';
  if(seconds>=60) return (seconds/60).toFixed(1)+' min';
  return Math.ceil(seconds)+' s';
}
async function sweep(o,threads) {
  const fs=require('node:fs');
  const pr=primeTable(o.stop,o.workers>1 && !o.plan && !o.checkOnly);
  if(o.limitAsRoot) console.log('Using --limit as the upper root. Equivalent to --end '+o.stop+'.');
  const {jobs,work,skipped}=makePlan(pr,o,await readPrior(fs,pr,o));
  if(o.skip.length) {
    console.log('Previously covered pairs: '+fmt(skipped)+'. Pending: '+fmt(jobs.length)+'.');
    if(!jobs.length) { console.log('No missing cells.'); return; }
    if(o.plan && !o.twins) {
      let runs=0;
      for(let j=0;j<jobs.length;) {
        const a=j++;
        while(j<jobs.length && jobs[j]===jobs[j-1]+1) ++j;
        ++runs;
        if(runs<=50) console.log('Gap '+runs+'  --start '+pr[jobs[a]]+' --end '+pr[jobs[j-1]+1]+'  ('+(j-a)+' pairs)');
      }
      if(runs>50) console.log('Showing the first 50 of '+runs+' missing ranges.');
    }
  }
  const from=pr[jobs[0]],last=pr[jobs[jobs.length-1]+1];
  console.log((o.twins?'Twin':'Consecutive')+' prime roots, p from '+fmt(from)+
    ', last q = '+fmt(last)+', q^2 = '+fmt(last*last));
  console.log(fmt(jobs.length)+' cells, '+fmt(work)+' interior integers. Engine: '+
    (o.exe?'primesieve':'cube-root ribbon')+(o.every?', profile every '+o.every:'')+'.');
  if(!o.twins && !o.skip.length) console.log('To continue without a gap, use --start '+last+'.');
  if(o.plan) return;
  const release=lockCSV(fs,o.out);
  let fd;
  try {
    const exists=fs.existsSync(o.out);
    if(o.checkOnly) check(exists,'No such file: '+o.out);
    fd=fs.openSync(o.out,o.checkOnly?'r':exists?'r+':'wx+');
    if(!exists) appendSync(fs,fd,header(o)+'\n');
    const state=scanCSV(fs,fd,pr,jobs,o);
    const start=state.n,initial=state.work;
    const end=o.pilot?Math.min(jobs.length,start+o.pilot):jobs.length;
    const summary=()=>{
      console.log(fmt(state.n)+'/'+fmt(jobs.length)+' rows, total primes '+fmt(state.sum)+
       (state.n?', minimum '+fmt(state.min)+' at p='+fmt(state.minAt)+', last q='+fmt(pr[jobs[state.n-1]+1]):'')+'.');
      if(state.min<4) console.error('WARNING: fewer than four primes. Check the flagged result independently.');
      if(state.n<jobs.length) console.log('Next p = '+fmt(pr[jobs[state.n]])+'.');
    };
    if(o.checkOnly) {
      summary();
      console.log('Checked CSV continuity and arithmetic only. No prime counts recomputed.');
      if(state.n<jobs.length) process.exitCode=2;
      return;
    }
    if(start===end) { summary(); return; }
    nativeCheck(o.exe);
    const pred=o.every?predictions(pr,o.workers>1):null;
    console.log('Starting row '+fmt(start+1)+' at p='+fmt(pr[jobs[start]])+
      ' with '+o.workers+' worker(s). Output: '+o.out);
    const then=Date.now();
    let lastPrint=then;
    function progress() {
      const elapsed=Math.max(.001,(Date.now()-then)*.001);
      const rate=(state.work-initial)/elapsed;
      console.log(fmt(state.n)+'/'+fmt(jobs.length)+'  q='+fmt(pr[jobs[state.n-1]+1])+
        '  '+(rate/1e6).toFixed(2)+' M integers/s  session '+duration(elapsed)+
        '  projected remaining at this rate '+duration((work-state.work)/rate));
      lastPrint=Date.now();
    }
    function commit(result) {
      check(result.start===state.n,'Out-of-order batch');
      let alerts=[];
      for(const s of result.lines) {
        const j=state.n,i=jobs[j],c=inspect(s,pr,jobs,j,o);
        if(c<4) alerts.push('p='+pr[i]+', q='+pr[i+1]+', count='+c);
        if(c<state.min) { state.min=c; state.minAt=pr[i]; }
        state.sum+=c;
        state.work+=width(pr,i);
        ++state.n;
      }
      appendSync(fs,fd,result.lines.join('\n')+'\n');
      if(alerts.length) throw Error('Fewer than four, saved for review: '+alerts.join(' / '));
      if (Date.now()-lastPrint>=15000 || state.n===end) progress();
    }
    if(o.workers>1) await runPool(threads,pr,o,jobs,start,end,commit,pred);
    else {
      const space=scratch(pr);
      space.pred=pred;
      while(state.n<end) commit(runTask(pr,o,space,taskFor(pr,jobs,state.n,end)));
    }
    summary();
    if(state.n<jobs.length) console.log('Pilot finished. Remove --pilot to continue in the same CSV.');
    else console.log('Range complete.');
  } finally {
    try { if(fd!==undefined) fs.closeSync(fd); } finally { release(); }
  }
}
function selfTest() {
  const pr=primeTable(4000039), space=scratch(pr), tiny=scratch(pr,257);
  space.pred=predictions(pr);
  const eq=(a,b,msg)=>check(a===b,msg+': '+a+' != '+b);
  for (const [p,n,f,x] of [[3,5,2,2],[5,6,2,3],[29,16,3,7],
    [1019,290,13,83],[4001,964,19,227],[99989,17157,79,2063],
    [100151,17535,83,2063],[1000037,144970,199,9721],[4000037,526621,367,25037]]) {
    const i=lower(pr,p),a=fastCount(pr,i,space),b=profile(pr,i,space);
    eq(a.count,n,'Count at '+p); eq(b.count,n,'Profile at '+p);
    eq(a.S,b.S,'Labels'); eq(a.G,b.G,'Cells');
    eq(b.four,f,'First four'); eq(b.exact,x,'First exact');
    if(p===4000037) {
      eq(b.pred,359,'Prediction'); eq(b.atPred,-92,'Balance at prediction');
      eq(a.S,890298,'Cube labels'); eq(a.G,363677,'Cube cells');
      eq(b.atPrev,-92,'Previous'); eq(b.at4,5914,'Balance');
    }
  }
  // Ordinary, non-wheel Eratosthenes prefix at every small prime square.
  const stop=1009, m=new Uint8Array(stop*stop+1);
  for(let j=2;j<=stop;j++) if(!m[j])
    for(let k=j*j;k<m.length;k+=j) m[k]=1;
  let cases=0;
  for(let i=1;pr[i+1]<=stop;i++) {
    let n=0;
    for(let j=pr[i]*pr[i]+1;j<pr[i+1]*pr[i+1];j++) n+=1-m[j];
    eq(fastCount(pr,i,tiny).count,n,'Small tiles '+pr[i]);
    eq(profile(pr,i,tiny).count,n,'Direct '+pr[i]);
    ++cases;
  }
  for (const p of [4001,4013,10007,19489]) {
    const i=lower(pr,p);
    const a=direct(pr[i],pr[i+1],pr,space), b=profile(pr,i,tiny);
    eq(JSON.stringify(b),JSON.stringify(a),'All-row vs reduced profile '+p);
  }
  const rootOpts=parse(['--start','29','--end','50','--plan']);
  const smallPr=primeTable(rootOpts.stop);
  const rootPlan=makePlan(smallPr,rootOpts);
  eq(rootPlan.jobs.length,5,'End between primes');
  eq(smallPr[rootPlan.jobs[4]+1],47,'Last complete pair');
  eq(parse(['--start','4981423','--limit','5000000','--plan']).stop,5000000,'Root limit');
  eq(parse(['--start','4981423','--limit','25000000000000','--plan']).stop,5000000,'Square limit');
  const counts=new Float64Array(smallPr.length);
  const reader=priorReader(smallPr,rootOpts,counts,'example.csv');
  reader.read('p1,p2,Gap,Initial,Removed,Survivors,Ratio');
  reader.read('29,31,2,119,103,16,0.134');
  reader.finish();
  const gaps=makePlan(smallPr,rootOpts,counts);
  eq(gaps.skipped,1,'Prior counts');
  eq(smallPr[gaps.jobs[0]],31,'Resume boundary');
  const opts=parse(['--start','3','--limit','1e4','--cube','--profile-every','3','--out','test']);
  const plan=makePlan(pr.subarray(0,lower(pr,101)),opts);
  eq(plan.jobs.length,23,'Complete cells');
  for(let j=0;j<plan.jobs.length;j++) {
    const s=row(pr,plan.jobs[j],j,opts,space);
    inspect(s,pr,plan.jobs,j,opts);
  }
  console.log('PASS: '+cases+' small cells, 9 reference pairs, four full-histogram comparisons, CSV checks.');
}
const HELP=[
  'node ribbon_range.cjs --start 4981423 --end 5000000 --workers 4 --out gap.csv',
  'node ribbon_range.cjs --start 4000037 --end 6000000 --skip-csv part1.csv --skip-csv part2.csv --plan',
  'node ribbon_range.cjs --self-test',
  'Use integer arguments. No commas. Limits such as 1e14 are accepted.',
  '  --start P         first lower prime >= P (default 3)',
  '  --end Q           include only cells with upper prime q <= Q (alias --stop-root)',
  '  --limit X         square ceiling q^2 <= X, up to 1e15. If sqrt(X) <= start',
  '                    and start < X <= 31622776, X is treated as the end root.',
  '  --skip-csv FILE   skip completed pairs from an earlier CSV (repeatable).',
  '                    Combine with --plan to list missing ranges without writing.',
  '                    Use a separate output. Keep skip inputs fixed on resume.',
  '  --out FILE        new CSV or a matching CSV to continue',
  '  --workers W       worker count (default 1)',
  '  --pilot N         process at most N NEW rows, report speed, then stop',
  '  --twins           only consecutive pairs with gap 2',
  '  --cube            append CubeZ,Labels,Cells to the seven sweep columns',
  '  --profile         compute first-four and first-exact cutoffs plus prediction per row',
  '  --profile-every N profile rows 1, 1+N, ... across restarts',
  '  --primesieve EXE  optional external count engine, incompatible with --cube',
  '  --plan            report coverage without opening the output',
  '  --check           validate saved rows, exit 2 if incomplete, no recount',
  'Keep start, filters and columns fixed when resuming. A larger limit is OK.',
  'Only one process may write each CSV. Stop with Ctrl+C, then rerun.'
].join('\n');
async function main() {
  const threads=require('node:worker_threads');
  if (!threads.isMainThread) {
    const {pr,o,pred}=threads.workerData,space=scratch(pr);
    space.pred=pred;
    threads.parentPort.on('message',task=>threads.parentPort.postMessage(runTask(pr,o,space,task)));
    return;
  }
  const argv=process.argv.slice(2);
  if(!argv.length || argv.includes('--help')) { console.log(HELP); return; }
  if(argv.length===1 && argv[0]==='--self-test') { selfTest(); return; }
  await sweep(parse(argv),threads);
}
main().catch(e=>{ console.error('ERROR: '+e.message); process.exitCode=1; });               	  	    
