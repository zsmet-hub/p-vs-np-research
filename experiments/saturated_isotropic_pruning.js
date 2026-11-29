"use strict";
const {lagrangians, parity, split} = require("./lagrangian_slicing_check.js");
const check = (ok) => { if (!ok) throw Error("fixture mismatch"); };
const countL = s => Array.from({length:s}, (_,i)=>2**(i+1)+1).reduce((a,b)=>a*b,1);
function rank(rows) {
  const p = new Map();
  for (let v of rows) {
    while(v) {
      const i = 31-Math.clz32(v);
      if (!p.has(i)) { p.set(i,v); break; }
      v ^= p.get(i);
    }
  }
  return p.size;
}
function mathCount(k, constraints) {
  const mask=(1<<k)-1;
  const flip=v=>((v&mask)<<k) | (v>>k);
  if (constraints.some(v=>constraints.some(u=>parity(u & flip(v))))) return 0;
  return countL(k-rank(constraints));
}
function oracle(k, constraints, inventory) {
  return inventory.filter(L=>L.every(v=>constraints.every(u=>!parity(u&v)))).length;
}
let trials=0, blindConflicts=[];
let seed=19477;
const next = mod => {seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%mod;};
for(let k=1;k<=4;k++){
  const all=[...lagrangians(k)];
  check(all.length===countL(k));
  const dim=2*k+1;
  const base=Array(dim).fill(0);
  for(let i=0;i<k;i++){base[i]=1<<(i+k);base[i+k]=1<<i;}
  const force=u=>Array.from({length:dim},(_,i)=>i===dim-1?u:((u>>i&1)<<(dim-1)));
  const frame=Array.from({length:dim},(_,i)=>1<<i);
  check(split(base,frame).left.length===k);
  for(let z=0;z<1<<(2*k);z++){
    const u=Array.from({length:2*k},(_,i)=>1<<i).filter(v=>v&z);
    check(mathCount(k,u)===oracle(k,u,all));
    trials++;
  }
  for(let t=0;t<50;t++){
    const u=Array.from({length: next(2*k+2)},()=>next(1<<(2*k)));
    check(mathCount(k,u)===oracle(k,u,all));
    trials++;
  }
  const conflicting=[1,1<<k];
  check(mathCount(k,conflicting)===0 && oracle(k,conflicting,all)===0);
  // All linear combinations, including original rank-saturating row,
  // pass the maximum-rank cap by odd ambient dimension.
  const forms=[base,...conflicting.map(force)];
  const ranks=Array.from({length:8},(_,m)=>rank(Array.from({length:dim},(_,i)=>
    forms.reduce((v,A,j)=>v^((m>>j&1)?A[i]:0),0))));
  check(Math.max(...ranks)===2*k);
  blindConflicts.push({k,old_candidate_leaves:all.length,filtered_candidate_leaves:0,max_combination_rank:Math.max(...ranks)});
}
// One-shot radical forcing leaves three candidates at k=2. Both secondary
// forms pair the forced f1 with one of e2,f2; closure rules them all out.
const a2=[...lagrangians(2)];
const first=a2.filter(L=>L.every(v=>!(v&1)));
const secondary=(x,y,j)=>((x>>2&1)*(y>>j&1))^((x>>j&1)*(y>>2&1));
const last=first.filter(L=>L.every(x=>L.every(y=>!secondary(x,y,1)&&!secondary(x,y,3))));
check(first.length===3 && last.length===0);
console.log(JSON.stringify({trials,blindConflicts,closureControl:[first.length,last.length]}));
