function* subspaces(n) {
  for (let pivots = 0; pivots < 1<<n; pivots++) {
    const rows = [];
    const free = [];
    for (let i = 0; i<n; i++) {
      if (!(pivots & (1<<i))) continue;
      const r = rows.length;
      rows.push(1<<i);
      for (let j=i+1; j<n; j++) if (!(pivots&(1<<j))) free.push([r,1<<j]);
    }
    for(let choices=0;choices<1<<free.length;choices++) {
      const basis = rows.slice();
      free.forEach(([r,bit],i)=>{if(choices&(1<<i)) basis[r]^=bit});
      yield basis;
    }
  }
}

function* lagrangians(s) {
  const dot = (a,b)=>parity(a&b);
  for (const a of subspaces(s)) {
    const b = [];
    const span = new Set([0]);
    for(let x=1;x<1<<s;x++) {
      if (span.has(x) || a.some(y=>dot(x,y))) continue;
      b.push(x);
      for(const v of [...span]) span.add(v^x);
    }
    const lifts=b.map((_,i)=>{
      for(let v=0;v<1<<s;v++) if(b.every((w,j)=>dot(v,w)===Number(i===j))) return v;
      throw Error("Missing dual vector");
    });
    const positions=[];
    for(let i=0;i<b.length;i++) for(let j=i;j<b.length;j++) positions.push([i,j]);
    for(let mask=0;mask<1<<positions.length;mask++) {
      const cols=b.map(v=>v<<s);
      positions.forEach(([i,j],k)=>{
        if(mask&(1<<k)){
          cols[i]^=lifts[j];
          if(i!==j) cols[j]^=lifts[i];
        }
      });
      yield [...a,...cols];
    }
  }
}

function parity(a) {
  let result=0;
  for(;a;a&=a-1) result^=1;
  return result;
}
function evaluate(rows,u,v) {
  let result=0;
  for(let i=0;i<rows.length;i++) if(u&(1<<i)) result^=parity(rows[i]&v);
  return result;
}
function split(rows,K) {
  let rem=K.slice();
  const left=[],right=[];
  while(true) {
    const i=rem.findIndex(x=>rem.some(y=>evaluate(rows,x,y)));
    if(i<0) return {left,right,radical:rem};
    const a=rem.splice(i,1)[0];
    const j=rem.findIndex(y=>evaluate(rows,a,y));
    const b=rem.splice(j,1)[0];
    left.push(a);
    right.push(b);
    rem=rem.map(x=>x^(evaluate(rows,x,b)?a:0)^(evaluate(rows,x,a)?b:0));
  }
}
function lift(bits,basis) {
  return basis.reduce((a,v,i)=>bits&(1<<i)?a^v:a,0);
}
function decide(forms,K,k) {
  for(const rows of forms) {
    const q=split(rows,K), s=q.left.length;
    if(s===0) continue;
    if(s>k) return false;
    const frame=[...q.left,...q.right];
    for(const L of lagrangians(s)) {
      if(decide(forms,[...q.radical,...L.map(v=>lift(v,frame))],k-s)) return true;
    }
    return false;
  }
  return true;
}

function check() {
  const result={lagrangians:[],systems:0,oracles:0,budgetComparisons:0,rankAtLeastFour:0};
  for(let s=0;s<=4;s++) {
    const seen=new Set();
    let expected=1;
    for(let i=1;i<=s;i++) expected*=2**i+1;
    const mask=(1<<s)-1;
    for(const L of lagrangians(s)) {
      if(L.length!==s || L.some(x=>L.some(y=>parity((x&mask)&(y>>s))!==parity((y&mask)&(x>>s))))) {
        throw Error("Invalid Lagrangian");
      }
      const span=[0];
      for(const v of L) span.push(...span.map(x=>x^v));
      const key=span.sort((a,b)=>a-b).join(",");
      if(new Set(span).size!==2**s || seen.has(key)) throw Error("Lagrangian duplicate");
      seen.add(key);
    }
    if(seen.size!==expected) throw Error("Lagrangian count");
    result.lagrangians.push(seen.size);
  }
  let seed=191102;
  const next=mod=>{
    seed=(Math.imul(seed,1664525)+1013904223)>>>0;
    return (seed>>>8)%mod;
  };
  for(let trial=0;trial<180;trial++) {
    const n=trial===0?4:2+next(5);
    const frame=Array.from({length:n},(_,i)=>1<<i);
    let forms=Array.from({length:1+next(5)},()=>{
      const row=Array(n).fill(0);
      for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) if(next(2)) {
        row[i]|=1<<j; row[j]|=1<<i;
      }
      return row;
    });
    if(trial===0) {
      forms=[[2,1,8,4]];
      for(let i=0;i<n;i++) for(let j=i+1;j<n;j++){
        const row=Array(n).fill(0); row[i]=1<<j; row[j]=1<<i; forms.push(row);
      }
    }
    if(forms.some(f=>split(f,frame).left.length>=2)) result.rankAtLeastFour++;
    let best=0;
    for(const K of subspaces(n)) {
      if(forms.every(f=>K.every(x=>K.every(y=>!evaluate(f,x,y))))) best=Math.max(best,K.length);
      result.oracles++;
    }
    if(trial===0 && n-best!==3) throw Error("Complete-pair control");
    for(let k=0;k<=n;k++) {
      if(decide(forms,frame,k)!==(n-best<=k)) throw Error("Budget mismatch");
      result.budgetComparisons++;
    }
    result.systems++;
  }
  return result;
}

if (require.main === module) console.log(JSON.stringify(check()));
module.exports = {lagrangians, parity, split};
