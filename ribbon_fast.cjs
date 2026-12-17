#!/usr/bin/env node
// Compute a lower bound at each prime cutoff and the exact count at the cube root.
// The fast ribbon algorithm. Single-interval program. Node.js, no packages.
// node ribbon_fast.cjs 100000037 100000039
// node ribbon_fast.cjs 100000037 100000039 --csv results.csv
// node ribbon_fast.cjs 5783549 5783551 --open --through 421
// node ribbon_fast.cjs 100000037 100000039 --predict
// node ribbon_fast.cjs --self-test
//
// A label and every cell with that product disappear at its least prime.
// Count through 2 and 3 by row lengths. For later cutoffs, visit only cells
// whose row AND column are coprime to 30. Every such cell is counted once.
// Neither factors of interval labels nor their primality need to be computed.
'use strict';

const wheel = [1,7,11,13,17,19,23,29];
const rank = new Uint8Array(31);
const next = new Uint8Array(31);
const gap = new Uint8Array(31);
for(let i=0;i<30;i++) {
  rank[i+1]=rank[i]+Number(wheel.includes(i));
  let b=i;
  while(!wheel.includes(b%30)) b++;
  next[i]=b;
}
next[30]=31;
for(let i=0;i<8;i++) gap[wheel[i]]=(wheel[i+1]||31)-wheel[i];
const count6 = x => 2*Math.floor(x/6)+Number(x%6>=2);
const count30 = x => 8*Math.floor(x/30)+rank[x%30];

function cubeRootFloor(x) {
  let k=BigInt(Math.floor(Math.cbrt(Number(x))));
  while((k+1n)**3n<=x) ++k;
  while(k**3n>x) --k;
  return Number(k);
}

// Return an exact fast remainder function for a fixed nonnegative BigInt A.
// Split once outside the row loop. For all m <= maxMod, the reduced
// high limb times the radix plus the low limb is below 2^53.
function remainderOf(A,maxMod) {
  const safe=BigInt(Number.MAX_SAFE_INTEGER);
  if(A<=safe) {
    const v=Number(A);
    return m=>v%m;
  }
  const r=safe/BigInt(maxMod);
  if(r>1n && A/r<=safe) {
    const hi=Number(A/r),lo=Number(A%r),radix=Number(r);
    return m=>((hi%m)*radix+lo)%m;
  }
  return m=>Number(A%BigInt(m));
}

function ribbon(P,Q,open=false,through=undefined,progress=null,groups=1<<21,predictOnly=false) {
  if(!Number.isSafeInteger(P)||!Number.isSafeInteger(Q)||P<2||P>=Q)
    throw Error('Supply integer roots 2 <= P < Q.');
  const L=BigInt(P)**2n+BigInt(open), U=BigInt(Q)**2n-BigInt(open);
  const width=U-L+1n, end=Q-Number(open);
  // A row has at most width/a + 1 cells. Sum 1/a in dyadic blocks.
  const limit=BigInt(Number.MAX_SAFE_INTEGER);
  if(width*BigInt(BigInt(Q).toString(2).length+1)+BigInt(Q)>limit ||
     BigInt(Q)*64n>limit)
    throw Error('This interval is too wide for exact Number counters.');
  const H=Number(width), k=cubeRootFloor(U), z=through===undefined?k:through;
  if(!Number.isSafeInteger(z)||z<1||z>k||BigInt(z)>=L)
    throw Error('Use a cutoff from 1 to '+k+', strictly below the lower endpoint.');
  const primes=[], composite=new Uint8Array(z+1);
  for(let p=2;p<=z;p++) if(!composite[p]) {
    primes.push(p);
    for(let t=p*p;t<=z;t+=p) composite[t]=1;
  }
  if(predictOnly) return predict(P,primes);
  const rows=[];
  const record=(p,s,g)=>{
    const prev=rows[rows.length-1],nl=prev?prev[1]-s:0,ng=prev?prev[2]-g:0;
    if(nl<0||ng<nl||g<0||!Number.isSafeInteger(g)) throw Error('Inconsistent counts at '+p);
    rows.push([p,s,g,s-g,Math.max(0,s-g),nl,ng,ng-nl]);
  };
  // Count all cells and the two first filtered grids using quotient offsets.
  const modL=remainderOf(L,6*Q);
  let raw=0,odd=0,six=0;
  const trim=Number(open);
  for(let a=2;a<=end;a++) {
    let b,off;
    if(a>P) {
      b=a%6;
      off=(a-P)*(a+P)-trim;
    } else {
      const r=modL(6*a);
      b=Math.ceil(r/a);
      off=a*b-r;
    }
    if(off>=H) continue;
    const n=1+Math.floor((H-1-off)/a);
    raw+=n;
    if(a%2===1) {
      odd+=Math.floor((n+b%2)/2);
      if(a%3) six+=count6(b+n)-count6(b);
    }
  }
  const low=Number(L%30n);
  record(0,H,raw);
  if(z>=2) record(2,Math.floor((H+low%2)/2),odd);
  if(z>=3) record(3,count6(low+H)-count6(low),six);
  if(z>=5) {
    const nCodes=primes.length+1;
    const labels=new Float64Array(nCodes), cells=new Float64Array(nCodes);
    const block=30*groups;
    const length=count30(Math.min(block,low+H));
    // Code 0 denotes an untouched label. Otherwise the code is a prime
    // index plus one, so primes larger than 65535 are safe in small tables.
    const first=nCodes<=65536?new Uint16Array(length):new Uint32Array(length);
    const nBlocks=Math.ceil((low+H)/block);
    for(let x=0;x<low+H;x+=block) {
      const base=L-BigInt(low)+BigInt(x);  // multiple of 30
      const lo=x===0?low:0, hi=Math.min(block,low+H-x);
      const n=count30(hi);
      const rem=remainderOf(base,30*Q);
      first.fill(0,0,n);
      for(let i=3;i<primes.length;i++) {
        const p=primes[i],m=30*p,r=rem(m),stride=8*p;
        let removed=0;
        for(let u=0;u<8;u++) {
          let j=wheel[u]*p-r;
          if(j<lo) j+=m;
          if(j<lo) j+=m;
          if(j>=hi) continue;
          for(let t=count30(j);t<n;t+=stride) {
            if(!first[t]) { first[t]=i+1; ++removed; }
          }
        }
        labels[i+1]+=removed;
      }
      // base is a multiple of 30, so the position j of a product has
      // the same residue as the product. Only 8 positions per 30 are stored.
      for(let a=7;a<=end;a+=gap[a%30]) {
        const r=rem(30*a);
        let b=Math.ceil((r+lo)/a);
        let j=b*a-r;
        if(a>P) {
          const diagonal=(a-P)*(a+P)-trim+low-x;
          if(diagonal>=hi) break;
          if(diagonal>j) { j=diagonal; b=a%30; }
        }
        if(j>=hi) continue;
        const v=b%30;
        let w=next[v];
        j+=(w-v)*a;
        if(w>=30) w-=30;
        for(;j<hi;) {
          ++cells[first[count30(j)]];
          const d=gap[w];
          w+=d; if(w>=30) w-=30;
          j+=d*a;
        }
      }
      if(progress) progress(1+x/block,nBlocks);
    }
    let s=count30(H+low)-count30(low), g=0;
    for(const c of cells) g+=c;
    record(5,s,g);
    for(let i=3;i<primes.length;i++) {
      s-=labels[i+1]; g-=cells[i+1];
      record(primes[i],s,g);
    }
    if(g!==cells[0]) throw Error('Cell totals disagree.');
  }
  const exact=z===k?rows[rows.length-1][3]:null;
  return {L,U,k,z,rows,exact};
}

// Optional row-only heuristic, independent of the grid counts. Sum 1/a on
// 2..P, grouped by the cutoff that first removes the row. The remaining
// reciprocals are added in reverse order to avoid subtracting large sums.
// Predictions use floating point. They are never used in the exact count.
function predict(P,primes) {
  const drop=new Float64Array(primes.length+1);
  const span=Math.min(P,1<<20);
  const seen=new Uint8Array(span);
  for(let base=2;base<=P;base+=span) {
    const n=Math.min(P-base+1,span);
    seen.fill(0,0,n);
    for(let i=0;i<primes.length;i++) {
      const p=primes[i];
      if(p>base+n-1) break;
      let mass=0;
      for(let j=(p-base%p)%p;j<n;j+=p) if(!seen[j]) {
        seen[j]=1;
        mass+=1/(base+j);
      }
      drop[i]+=mass;
    }
    let rest=0;
    for(let j=0;j<n;j++) if(!seen[j]) rest+=1/(base+j);
    drop[primes.length]+=rest;
  }
  for(let i=primes.length-1;i>=0;i--) drop[i]+=drop[i+1];
  const index=drop.findIndex(t=>t<1);
  const cutoff=index<0?null:index===0?0:primes[index-1];
  return {cutoff,previous:index>0?(primes[index-2]||0):null,
          before:index>0?drop[index-1]:null,after:index<0?null:drop[index]};
}

function csv(rows) {
  const head='through,labels,cells,difference,guaranteed,labels_removed,cells_removed,gain';
  return [head,...rows.map(([p,...rest])=>[p||'none',...rest].join(','))].join('\n')+'\n';
}

function selfTest() {
  for(const [P,Q,open,p,s,g,pi] of [
    [5,7,true,2,11,6,6],[29,31,true,3,39,31,16],
    [1019,1021,false,13,785,725,290],[99989,99991,false,79,49778,49737,17157],
    [100151,100153,false,83,49284,48478,17535]
  ]) {
    const v=ribbon(P,Q,open,undefined,null,P<2000?3:16384);
    const row=v.rows.find(r=>r[3]>=4);
    if(!row||row[0]!==p||row[1]!==s||row[2]!==g||v.exact!==pi)
      throw Error('Reference check failed at '+P);
  }
  const coarse=ribbon(100151,100153,false,undefined,null,undefined,true);
  if(coarse.cutoff!==79) throw Error('Predictor check failed.');
  for(const q of [94906265,94906266,100000039,1000000009,10000000033]) {
    const A=BigInt(q)**2n-1n;
    const mod=remainderOf(A,30*q);
    for(const a of [1,2,3,5,7,511,8407,65537,12897123,q-2,q-1,q]) {
      for(const m of [a,6*a,30*a]) {
        if(mod(m)!==Number(A%BigInt(m))) throw Error('Remainder check failed at '+q);
      }
    }
  }
  console.log('Reference intervals, predictor and large-square remainders passed.');
}

function main(args) {
  const usage='Usage: node ribbon_fast.cjs P Q [--open] [--through z] [--csv newfile.csv] [--predict] [--quiet]';
  if(args[0]==='--self-test') { selfTest(); return; }
  if(args[0]==='--help') {
    console.log(usage);
    console.log('--predict only evaluates the reciprocal-row heuristic for the lower root.');
    console.log('--through z stops the cutoff list at z. Omit for the exact prime count.');
    console.log('--open excludes both squares. --quiet hides progress.');
    console.log('--csv writes a new file and will not overwrite an existing file.');
    return;
  }
  if(args.length<2) throw Error(usage);
  let open=false, through, path, predictOnly=false, quiet=false;
  for(let i=2;i<args.length;i++) {
    if(args[i]==='--open') open=true;
    else if(args[i]==='--quiet') quiet=true;
    else if(args[i]==='--predict') predictOnly=true;
    else if(args[i]==='--through'&&i+1<args.length) through=Number(args[++i]);
    else if(args[i]==='--csv'&&i+1<args.length) path=args[++i];
    else throw Error(usage);
  }
  if(predictOnly&&path) throw Error('--predict skips the full grid. Omit --predict to write a CSV.');
  const P=Number(args[0]),Q=Number(args[1]);
  const fmt=x=>x.toLocaleString('en-US');
  if(predictOnly) {
    const v=ribbon(P,Q,open,through,null,undefined,true);
    console.log('Row-only prediction (heuristic): '+(v.cutoff===null?'no crossing through cutoff':v.cutoff||'none needed'));
    if(v.before!==null) console.log('R('+(v.previous||'none')+') = '+v.before.toFixed(10));
    if(v.after!==null) console.log('R('+(v.cutoff||'none')+') = '+v.after.toFixed(10));
    return;
  }
  if(!quiet&&Q>=10000000) console.error('Counting rows using exact square endpoints...');
  const progress=quiet?null:(i,n)=>{
    if(n>1&&(i===1||i===n||i%Math.ceil(n/25)===0))
      console.error('Grid blocks completed: '+i+'/'+n);
  };
  const v=ribbon(P,Q,open,through,progress);
  const rows=v.rows, first=rows.findIndex(r=>r[3]>=4);
  console.log('Interval ['+fmt(v.L)+', '+fmt(v.U)+']');
  console.log('First cutoff guaranteeing four: '+(first<0?'none through '+v.z:rows[first][0]||'none needed'));
  const show=new Set([0,rows.length-1]);
  if(first>=0) for(let i=first-2;i<=first+2;i++) show.add(i);
  if(v.exact!==null) {
    const eq=rows.findIndex(r=>r[3]===v.exact);
    show.add(eq-1);show.add(eq);
    console.log('Exact prime count: '+fmt(v.exact)+'; first exact cutoff: '+(rows[eq][0]||'none'));
  }
  console.log('     Through           Labels            Cells       Difference       Guaranteed');
  for(let i=0;i<rows.length;i++) if(show.has(i)) {
    const r=rows[i];
    console.log((r[0]?fmt(r[0]):'none').padStart(12)+r.slice(1,5).map(x=>fmt(x).padStart(17)).join(''));
  }
  if(path) {
    require('node:fs').writeFileSync(path,csv(rows),{encoding:'utf8',flag:'wx'});
    console.log('Saved '+path);
  }
}
try { main(process.argv.slice(2)); }
catch(err) { console.error(err.message); process.exitCode=1; }		 	
