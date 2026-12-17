#!/usr/bin/env node
// Recheck the two original windows and the subsequent consecutive-twin sample.
// Use node ribbon_scatter.cjs --help for commands. No npm packages.
// Forecast checks use the CSV files under ../data unless paths are supplied.
// Range calculations follow ribbon_range.cjs.
'use strict';

const BETA=0.3902675838294617;
const TARGET=0.9980232265218779;
function constants(order) {
  // Gauss-Legendre quadrature of the J recursion, then bisection.
  const nodes=[],weights=[];
  for(let i=1;i<=order;i++) {
    let t=Math.cos(Math.PI*(i-0.25)/(order+.5)), dp;
    for(let j=0;j<10;j++) {
      let p1=1,p2=0;
      for(let k=1;k<=order;k++) {
        const p3=p2;
        p2=p1;
        p1=((2*k-1)*t*p2-(k-1)*p3)/k;
      }
      dp=order*(t*p1-p2)/(t*t-1);
      t-=p1/dp;
    }
    nodes.push(t);
    weights.push(2/((1-t*t)*dp*dp));
  }
  function J(k,u) {
    if(k===0) return 1;
    if(u<=k) return 0;
    if(k===1) return Math.log(u);
    const a=(u+k)/2,b=(u-k)/2;
    let s=0;
    for(let i=0;i<order;i++) {
      const y=a+b*nodes[i];
      s+=weights[i]*J(k-1,y-1)/y;
    }
    return b*s;
  }
  function F(t){return J(1,1/t)+J(2,1/t)}
  function D(t){let v=2/t-1;return 1-2*J(2,v)-6*J(3,v)-14*J(4,v)}
  function cross(f) {
    let a=.388,b=.392;
    for(let i=0;i<50;i++) {
      const m=(a+b)/2;
      if(f(m)<0) a=m;
      else b=m;
    }
    return (a+b)/2;
  }
  const A=cross(x=>1-F(x)),B=cross(D);
  const u=2/B,lambda=(2*J(1,u-2)+6*J(2,u-2)+14*J(3,u-2))/(u-1);
  return {order,alpha:A,beta:B,target:F(B),lambda};
}

function mertens(p) {
  const B1=0.2614972128476428,limit=B1+Math.log(BETA*Math.log(p));
  const top=Math.floor(Math.max(50,3*p**BETA)),mark=new Uint8Array(top+1);
  let sum=0;
  for(let j=2;j<=top;j++) if(!mark[j]){
    sum+=1/j;
    if(sum>=limit) return j;
    for(let k=j*j;k<=top;k+=j) mark[k]=1;
  }
  throw Error('Increase the Mertens sieve range.');
}

function estimate(P,target=1) {
  if(!Number.isSafeInteger(P)||P<2) throw Error('Supply a positive integer lower root of at least 2.');
  let root=Math.floor(Math.sqrt(P));
  while(BigInt(root)**2n>BigInt(P)) --root;
  while(BigInt(root+1)**2n<=BigInt(P)) ++root;
  const size=Math.floor(P/(root+1));
  // All arguments are small or of the form floor(P/i). This set is closed
  // under x -> floor(x/p).
  // low[x] when x <= root, high[i] at x=floor(P/i) when x > root.
  const low=new Float64Array(root+1), high=new Float64Array(size+1);
  const composite=new Uint8Array(root+1);
  let sum=0,correction=0;
  for(let i=1;i<=root;i++) {
    const y=1/i-correction;
    const t=sum+y;
    correction=(t-sum)-y;
    low[i]=sum=t;
  }
  for(let i=1;i<=size;i++) {
    const x=Math.floor(P/i);
    if(x<64) {
      let s=0;for(let j=1;j<=x;j++)s+=1/j;
      high[i]=s;
    } else {
      const v=1/x,u=v*v;
      high[i]=Math.log(x)+0.5772156649015329+v/2-u*(1/12-u*(1/120-u/252));
    }
  }
  // Initialize the tables with harmonic sums. On processing p, remove
  // only composites of least prime p. Their cofactors >= p have survived
  // to this point. The tables retain 1 and all primes, so we subtract
  // those separately when evaluating the predicted crossing at P.
  // Descending x ensures every scaled subquery uses the preceding state.
  // All reciprocal sums are floating-point estimates.
  let past=0,lastP=0;
  let last=high[1]-1;
  if(last<target) return {P,p:0,after:last};
  for(let p=2;p<=root;p++) {
    if(composite[p]) continue;
    for(let j=p*p;j<=root;j+=p) composite[j]=1;
    const cutoff=low[p-1], scale=1/p, stop=Math.min(size,Math.floor(P/(p*p)));
    const mid=Math.min(stop,Math.floor(size/p));
    for(let i=1;i<=mid;i++) high[i]-=(high[i*p]-cutoff)*scale;
    for(let i=mid+1;i<=stop;i++) high[i]-=(low[Math.floor(P/(i*p))]-cutoff)*scale;
    for(let i=root;i>=p*p;i--) low[i]-=(low[Math.floor(i/p)]-cutoff)*scale;
    past+=scale;
    const after=high[1]-1-past;
    if(after<target) return {P,p,lastP,before:last,after};
    last=after; lastP=p;
  }
  // Small root case: only primes remain above sqrt(P).
  for(let p=root+1;p<=P;p++) {
    let prime=true;
    for(let d=2;d*d<=p;d++) if(p%d===0) {prime=false;break;}
    if(prime) {
      const after=last-1/p;
      if(after<target) return {P,p,lastP,before:last,after};
      last=after;lastP=p;
    }
  }
  throw Error('Crossing unavailable.');
}


function check(ok, msg) { if (!ok) throw Error(msg); }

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
function scratch(pr,tile=1<<20) {
  const buf=new Uint8Array(tile);
  return {buf,words:new Uint32Array(buf.buffer,0,tile>>>2)};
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
  const info={};let atPred=null,four=null,at4=null,exact=0,prev=null,atPrev=null,s4=null,g4=null;
  function record(p) {if(p>=499&&p<=541)info[p]=S-G;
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
  return {info,count:S-G,z,S,G,prev,atPrev,four,s4,g4,at4,exact,pred,atPred};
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




function resultData(csv) {
  const [header,...lines]=csv.trim().split(/\r?\n/);
  const names=header.split(',');
  const data=lines.map(s=>{
    const a=s.match(/^"([^"]+)",(.*)$/);
    if(!a)throw Error('Expected a quoted window in the first field');
    return Object.fromEntries([a[1],...a[2].split(',').map(Number)].map((x,i)=>[names[i],x]));
  });
  return data;
}
function analyze(csv) {
  const data=resultData(csv);
  const pr=primeTable(1015002);
  const ranges=[[100000,110000,79,83],[1000000,1015000,197,199]];
  const count=xs=>xs.filter(Boolean).length;
  const results=[];
  const phases=[], combined=[];
  for(const [lo,hi,left,right] of ranges){
    const a=data.filter(v=>v.P>=lo&&v.P<hi),roots=[];
    for(let j=lower(pr,lo);pr[j]<hi;j++) if(pr[j+1]===pr[j]+2) roots.push(pr[j]);
    check(roots.join(',')===a.map(v=>v.P).join(','),'Window differs from full twin list');
    const pivot=lo===100000?79:199;
    for(const v of a){
      const i=lower(pr,v.z4);
      check(v.z4===pr[i]&&v.prev_z===pr[i-1]&&v.B_prev<4&&v.B_z4>=4,'Bad cutoff');
      check(v['B_'+v.z4]===v.B_z4&&v['B_'+v.prev_z]===v.B_prev,'Bad balance');
      const q=estimate(v.P,TARGET);
      check(q.p===v.f_revised&&estimate(v.P).p===v.f_original&&mertens(v.P)===v.f_mertens,'Forecast mismatch');
      const t=(q.before-TARGET)/(q.before-q.after);
      const d=Math.min(t,1-t);
      const R=q.p===pivot?q.after:q.before;
      check(q.p===pivot||q.lastP===pivot,'Pivot is not a known boundary');
      phases.push({p:v.P,t,d,miss:q.p!==v.z4,early:q.p<v.z4,z:v.z4,forecast:q.p});
      combined.push({p:v.P,R,high:v.z4>pivot});
    }
    const low=Math.min(...a.map(v=>v.z4)),high=Math.max(...a.map(v=>v.z4));
    check(pr[lower(pr,low)+1]===high,'Outcomes span more than one step');
    const fit=bestSplit(a.map(v=>v.z4===high));
    const misses=['f_original','f_revised','f_mertens'].map(k=>count(a.map(v=>v[k]!==v.z4)));
    results.push({lo,n:a.length,low,high,fit,misses,
      early:count(a.map(v=>v.f_revised<v.z4)),
      late:count(a.map(v=>v.f_revised>v.z4)),
      summary:scatter(a,left,right),pivot:scatter(a,low,high),
      fit99814:count(a.map(v=>estimate(v.P,0.99814).p!==v.z4))});
  }
  check(data.length===combined.length,'Unexpected extra input');
  combined.sort((a,b)=>a.R-b.R);
  const common=bestSplit(combined.map(v=>v.high));
  const bins=[.025,.10,.25,.5].map((hi,i)=>{
    const a=phases.filter(v=>v.d>[-1,.025,.10,.25][i]&&v.d<=hi);
    return [hi,a.length,count(a.map(v=>v.miss)),count(a.map(v=>v.early))];
  });
  return {results,common,bins,maxMissD:Math.max(...phases.filter(v=>v.miss).map(v=>v.d)),phases};
}
function bestSplit(flags) {
  // Label the first i observations low and the remainder high.
  let wrong=flags.filter(x=>!x).length,min=wrong,idx=[0];
  for(let i=0;i<flags.length;i++){
    wrong+=flags[i]?1:-1;
    if(wrong<min){min=wrong;idx=[i+1];}
    else if(wrong===min)idx.push(i+1);
  }
  return {min,idx};
}
function scatter(d,a,b) {
  const sum=x=>x.reduce((s,v)=>s+v,0),mean=x=>sum(x)/x.length;
  const x=d.map(v=>v.P),mx=mean(x);
  const y=d.map(v=>v['B_'+a]),my=mean(y),step=mean(d.map(v=>v['B_'+b]-v['B_'+a]));
  const slope=sum(x.map((t,i)=>(t-mx)*(y[i]-my)))/sum(x.map(t=>(t-mx)**2));
  const raw=Math.sqrt(sum(y.map(t=>(t-my)**2))/(x.length-1));
  const resid=Math.sqrt(sum(y.map((t,i)=>(t-my-slope*(x[i]-mx))**2))/(x.length-2));
  return {a,b,raw,resid,step,ratio:resid/step};
}

// Independent path for the 215 original cells. Enumerate all 41-rough rows,
// then accumulate signed weights indexed by the first, hence least, divisor.
function verifyLabels(records) {
  const limit=1015002,mark=new Uint8Array(limit+1), small=[],roughRows=[];
  for(let a=2;a<=limit;a++) {
    if(mark[a]===0) {
      if(a<=41) small.push(a);
      for(let j=a*a;j<=limit;j+=a) if(!mark[j])mark[j]=a<=41?1:2;
    }
    if(a>41&&mark[a]!==1) roughRows.push(a);
  }
  const tag=new Uint16Array(2*limit+2),hits=new Int16Array(2*limit+2);
  let count=0,bals=0;
  for (const row of records) {
    const P=row.P,base=P*P+2,num=2*P+1;
    if(mark[P]||mark[P+2])throw Error('Pair');
    tag.fill(0,0,num); hits.fill(0,0,num);
    for(const r of small) if(r>2) {
      let start=(r-base%r)%r;
      if(start%2) start+=r;
      for(let j=start/2;j<num;j+=r)tag[j]=1;
    }
    for(let l=0;l<roughRows.length;l++) {
      const a=roughRows[l]; if(a>P)break;
      let start=(a-base%a)%a;
      if(start%2)start+=a;
      for(let j=start/2;j<num;j+=a) {
        if(tag[j]===1) continue;
        if(!tag[j])tag[j]=Math.min(398,a);
        ++hits[j];
      }
    }
    const weights=new Int32Array(399);
    let primes=0;
    for(let j=0;j<num;j++){
      if(!tag[j])++primes;
      else if(tag[j]>1) weights[tag[j]]+=1-hits[j];
    }
    if(primes!==row.primes) throw Error('prime count '+P);
    let B=primes;
    for(let z=398;z>=41;--z){
      if(!mark[z] && z<398){
        if(B!==row['B_'+z])throw Error('B '+P+' '+z+' '+B+' vs '+row['B_'+z]);
        ++bals;
      }
      B+=weights[z];
    }
    ++count;
  }
  return [count,bals];
}

// Rigorous enclosures for the three relevant reciprocal sums per window.
// Every summand is rounded down on the 2^-50 grid by BigInt division.
function certifyThreshold(data){
  const scale=1n<<50n,ranges=[[100000,110000,73,79,83],[1000000,1015000,197,199,211]];
  const ranks=[],misses=[];
  for(const [lo,hi,prev,pivot,upper] of ranges){
    const a=data.filter(v=>v.P>=lo&&v.P<hi);
    const bounds={};
    for(const z of [prev,pivot,upper]){
      const mark=new Uint8Array(hi+1);
      for(let r=2;r<=z;r++) if(!mark[r]) {
        for(let j=r;j<=hi;j+=r) mark[j]=1;
      }
      let s=0n,n=0n,i=2;
      bounds[z]=a.map(row=>{
        for(;i<=row.P;i++) if(!mark[i]){s+=scale/BigInt(i);++n;}
        return [s,s+n];
      });
    }
    let bad=0;
    for(let i=0;i<a.length;i++){
      function below(z){
        const [l,u]=bounds[z][i];
        if(u*50000n<49907n*scale) return true;
        check(l*50000n>=49907n*scale,'Unresolved threshold');
        return false;
      }
      check(!below(prev) && below(upper),'Forecast outside support');
      const z=below(pivot)?pivot:upper;
      if(a[i].z4!==z) ++bad;
      const [l,u]=bounds[pivot][i];
      ranks.push({l,u,high:a[i].z4>pivot});
    }
    misses.push(bad);
  }
  ranks.sort((a,b)=>a.l<b.l?-1:a.l>b.l?1:0);
  // A common threshold cannot split a cluster of overlapping enclosures
  // unless its exact within-cluster order is known.
  let overlap=0;
  for(let i=1;i<ranks.length;i++) if(ranks[i-1].u>=ranks[i].l)++overlap;
  check(overlap===0,'Ordering ambiguous: refine reciprocal enclosures');
  const best=bestSplit(ranks.map(v=>v.high));
  check(best.min===misses[0]+misses[1],'Attainment mismatch');
  return {best,attained:misses};
}

function checkHigh(csv,recount) {
  const [h,...lines]=csv.trim().split(/\r?\n/);
  const high=lines.map(line=>Object.fromEntries(line.split(',').map((v,i)=>[h.split(',')[i],Number(v)])));
  check(high.length===64,'Expected 64 high cells');
  const pr=primeTable(10100000),sp=scratch(pr);
  let j=lower(pr,10000140);
  for(const row of high){
    while(j<pr.length-1 && pr[j+1]!==pr[j]+2)++j;
    check(j<pr.length-1 && pr[j]===row.P,'Selection changed');
    const b=estimate(row.P,TARGET);
    check(row.f_revised===b.p && row.f_original===estimate(row.P).p &&
      row.f_mertens===mertens(row.P) && Math.abs(row.phase-(b.before-TARGET)/(b.before-b.after))<1e-7,
      'Forecast mismatch at '+row.P);
    check(row.prev_z===509 && row.z4===521 && row.B_509<4 && row.B_521>=4 &&
      row.B_prev===row.B_509 && row.B_z4===row.B_521,'Crossing mismatch at '+row.P);
    if(recount) {
      const a=profile(pr,j,sp);
      check(row.primes===a.count && row.z4===a.four && row.prev_z===a.prev,'Profile mismatch at '+row.P);
      for(const p of [499,503,509,521,523,541])check(a.info[p]===row['B_'+p],'Balance mismatch '+row.P+' '+p);
    }
    ++j;
  }
  return {range:[high[0].P,high[high.length-1].P],matches:high.filter(v=>v.f_revised===v.z4).length,
    phase:[Math.min(...high.map(v=>v.phase)),Math.max(...high.map(v=>v.phase))],...scatter(high,509,521)};
}

function run(args){
  if(args.includes('--help')){
    console.log('node ribbon_scatter.cjs [--recount] [twin_window_crossovers.csv] [ribbon_64_twins_10m.csv]');
    console.log('node ribbon_scatter.cjs --near-tie');
    console.log('node ribbon_scatter.cjs --constants');
    return;
  }
  if(args.includes('--constants')) {
    for(const n of [12,18,24]) console.log(constants(n));
    return;
  }
  if(args.includes('--near-tie')){
    for(const p of [10000000277,100000000817]){
      const b=estimate(p,TARGET);
      console.log({p,old:estimate(p).p,mertens:mertens(p),revised:b.p,preceding:b.lastP,
        R_previous:b.before,R_forecast:b.after,target:TARGET,t:(b.before-TARGET)/(b.before-b.after)});
    }
    return;
  }
  const paths=args.filter(x=>x!=='--recount'),recount=args.includes('--recount');
  const read=f=>require('node:fs').readFileSync(f,'utf8').replace(/^\uFEFF/,'');
  const input=name=>require('node:path').join(__dirname,'..','data',name);
  const csv=read(paths[0]||input('twin_window_crossovers.csv')),hi=read(paths[1]||input('ribbon_64_twins_10m.csv'));
  const result=analyze(csv);
  delete result.phases;
  result.certifiedCommon=certifyThreshold(resultData(csv));
  console.log('Reported bins contain [upper endpoint, number of cells, total misses, early misses].');
  console.log(JSON.stringify(result,null,2));
  if(recount)console.log('Recount [cells, balances]',verifyLabels(resultData(csv)));
  console.log('High sample',checkHigh(hi,recount));
}
run(process.argv.slice(2));		 
