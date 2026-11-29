// Node.js: deterministic, dependency-free toy check; 32-bit masks only for these small fixtures.
let seed=381021, rng=seed;
const rand=k=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return Math.floor(rng*k/2**32);};
const span=vs=>vs.reduce((s,v)=>new Set([...s,...[...s].map(w=>w^v)]),new Set([0]));
const rank=vs=>Math.log2(span(vs).size);
const good=(c,x)=>c.some(l=>Boolean(x&(1<<(Math.abs(l)-1)))===(l>0));
const images=(cols,x)=>cols.reduce((q,v,i)=>q^(((x>>>i)&1)?v:0),0);
function audit(cols,cs,b) {
  const n=cols.length, all=span(cols);
  const nxt=cs.map(c=>c.map(l=>Math.abs(l)-1));
  const first=nxt.map(s=>Math.min(...s)), last=nxt.map(s=>Math.max(...s));
  let dp=new Map([[0,1]]);
  for(let i=0;i<=n;i++){
    const suffix=span(cols.slice(i)), prefix=span(cols.slice(0,i));
    const boundary=Array.from({length:i},(_,j)=>j).filter(j=>nxt.some((v,c)=>last[c]>=i&&v.includes(j)));
    if(all.has(b)){
      const keys=new Set();
      for(let p=0;p<1<<i;p++){
        const q=images(cols.slice(0,i),p);
        if(suffix.has(b^q))keys.add(q+":"+boundary.map(j=>(p>>>j)&1).join(""));
      }
      const T=rank(cols.slice(0,i).filter((_,j)=>!boundary.includes(j)));
      const exponent=boundary.length+T+Math.log2(suffix.size)-Math.log2(all.size);
      if(keys.size!==2**exponent) throw Error("state count");
    }
    if(i===n) break;
    const updated=new Map(), rightSpan=span(cols.slice(i+1));
    const cross=first.flatMap((f,j)=>f<i&&last[j]>=i?[j]:[]);
    const crossAfter=first.flatMap((f,j)=>f<=i&&last[j]>i?[j]:[]);
    const cbit=cs.map((_,j)=>cross.indexOf(j)), nextbit=cs.map((_,j)=>crossAfter.indexOf(j));
    for(const [key,count] of dp) for(const x of [0,1]){
      let q=(key&255)^(x?cols[i]:0), flags=0, pass=true;
      if(!rightSpan.has(q^b))continue;
      for(let c=0;c<cs.length;c++){
        if(last[c]<i || first[c]>i) continue;
        const yes=(cbit[c]>=0&&Boolean(key&(256<<cbit[c])))||cs[c].some(l=>Math.abs(l)===i+1&&Boolean(x)===(l>0));
        if(last[c]===i&&!yes){pass=false;break;}
        if(yes&&nextbit[c]>=0)flags|=256<<nextbit[c];
      }
      if(pass){const k=q|flags;updated.set(k,(updated.get(k)||0)+count);}
    }
    dp=updated;
    const colOverlap=rank(cols.slice(0,i+1))+rank(cols.slice(i+1))-rank(cols);
    if(dp.size>2**(crossAfter.length+colOverlap))throw Error("flag width");
  }
  let brute=0;
  for(let x=0;x<1<<n;x++) if(images(cols,x)===b&&cs.every(c=>good(c,x)))brute++;
  if((dp.get(b)||0)!==brute) throw Error("exact count mismatch");
  return 1<<n;
}
const start=Date.now();let checked=0;
for(let t=0;t<400;t++){
 const n=1+rand(8), r=1+rand(5), cols=Array.from({length:n},()=>rand(1<<r)), b=rand(1<<r);
 const cs=Array.from({length:rand(9)},()=>Array.from({length:1+rand(4)},()=> (1+rand(n))*(rand(2)?1:-1)));
 checked+=audit(cols,cs,b);
}
console.log(JSON.stringify({seed,instances:400,fullAssignments:checked,mismatches:0,wallMs:Date.now()-start}));
