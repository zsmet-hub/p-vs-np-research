function audit(){
const q=3, mod=x=>(x%q+q)%q;
let seed=731952, instances=0, assignments=0, transitions=0, maxWidth=0;
const rng=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
const start=Date.now();
for(let run=0;run<250;run++){
 const r=1+rng(4), n=r+rng(5);
 const vec=k=>Array.from({length:r},(_,j)=>Math.floor(k/q**j)%q);
 const seq=m=>Array.from({length:q**m},(_,i)=>i);
 const dot=(a,b)=>mod(a.reduce((s,v,i)=>s+v*b[i],0));
 const encode=v=>v.reduce((s,x,i)=>s+x*q**i,0);
 const add=(a,b,k=1)=>encode(vec(a).map((x,i)=>mod(x+k*vec(b)[i])));
 const cols=Array.from({length:n},(_,i)=>i<r?q**i:rng(q**r)), shift=cols.map(()=>rng(q));
 function span(xs){let out=new Map([[0,[]]]), basis=[];
  for(const x of xs)if(!out.has(x)){out=new Map([...out].flatMap(([t,c])=>[0,1,2].map(k=>[add(t,x,k),[...c,k]])));basis.push(x);}
  return {out,basis};
 }
 const val=(digits,coeff)=>mod(coeff.reduce((s,c,i)=>s+c*digits[i],0));
 const factors=Array.from({length:rng(6)},()=>({idx:cols.map((_,i)=>i).filter(()=>rng(2)), k:rng(7)}));
 const weight=(f,value)=>BigInt((f.k+f.idx.reduce((s,i,j)=>s+(j+1)*value(i),0))%5);
 let nodes=[...cols.map((_,i)=>({idx:[i]})), ...factors];
 for(let i=nodes.length-1;i>0;i--){let j=rng(i+1);[nodes[i],nodes[j]]=[nodes[j],nodes[i]];}
 const sp=ns=>span(ns.flatMap(f=>f.idx.map(i=>cols[i])));
 const bd=(u,v)=>span([...u.out.keys()].filter(x=>v.out.has(x)));
 const decode=(code,m)=>Array.from({length:m},(_,i)=>Math.floor(code/q**i)%q);
 let dp=new Map([[0,1n]]);
 for(let j=0;j<nodes.length;j++){
  const node=nodes[j], S=sp([node]), U=sp(nodes.slice(0,j)), V=sp(nodes.slice(j)), D=bd(U,V);
  const U2=sp(nodes.slice(0,j+1)), V2=sp(nodes.slice(j+1)), D2=bd(U2,V2), check=bd(U,S);
  maxWidth=Math.max(maxWidth,D.basis.length,D2.basis.length);
  const split=D2.basis.map(t=>{for(const s of S.out.keys()){const u=add(t,s,2);if(U.out.has(u))return [D.out.get(u),S.out.get(s)];}throw Error("split");});
  const nd=new Map();
  for(const [key,total] of dp)for(const m of seq(S.basis.length)){
   transitions++;const l=decode(key,D.basis.length), g=decode(m,S.basis.length);
   if(check.basis.some(x=>val(l,D.out.get(x))!==val(g,S.out.get(x))))continue;
   const k=split.reduce((s,[u,v],i)=>s+q**i*mod(val(l,u)+val(g,v)),0);
   const w=node.k===undefined?1n:weight(node,i=>mod(shift[i]+val(g,S.out.get(cols[i]))));
   nd.set(k,(nd.get(k)??0n)+total*w);
  }
  dp=nd;
 }
 let brute=0n;
 for(const y of seq(r)){const v=vec(y);brute+=factors.reduce((a,f)=>a*weight(f,i=>mod(shift[i]+dot(v,vec(cols[i])))),1n);assignments++;}
 if((dp.get(0)??0n)!==brute)throw Error("mismatch "+run);
 instances++;
}
return {instances,assignments,transitions,maxWidth,elapsedMs:Date.now()-start};
}
console.log(audit());
