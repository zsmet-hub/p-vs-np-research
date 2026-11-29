// Small exact full-solution-set fixture; word masks limited to <=24 coordinates.
"use strict";
function bits(x) {
  return Array.from({length: 24}, (_,i) => 2**i).filter(b => x & b);
}
function sat(x, fs) {
  for (const f of fs) {
    let p = 0; for (const s of f) p ^= Number((x & s) === s);
    if (p) return false;
  }
  return true;
}
function tree(groups) {
  const eqs = [];
  while (groups.length > 1) {
    const g = groups.splice(0, Math.min(3, groups.length)), row = [];
    for (let i=0;i<g.length;i++)
      for (let j=i+1;j<g.length;j++)
        for (const p of g[i]) for (const q of g[j]) row.push(p|q);
    groups.push(g.flat());
    eqs.push(row);
  }
  return eqs;
}
function lift(n, input) {
  const F = [...input]; while(F.length<2) F.push([]);
  const m = F.length, d=2*m+n-3, N=2*(n+d+1);
  if (N>24) throw Error("Fixture only supports up to 24 coordinates");
  const a=1,b=2, groups=[[a,b]], eqs=[];
  const U = i => 1 << (2+2*i);
  for (let i=0;i<n+d;i++) {
    const u=U(i),v=u<<1;
    groups.push([u,v]);
    if(i<n) eqs.push([u|v,u|a],[u|v,v|b]);
    else eqs.push([u|v,a|u,a|v]);
  }
  eqs.push(...tree(groups));
  eqs.push(...F.map(f=>f.map(s => {
    if (!s) return a|b;
    const inds=bits(s).map(x=>Math.log2(x));
    return inds.length===1 ? a|U(inds[0]) : U(inds[0])|U(inds[1]);
  })));
  return {N,eqs,U};
}
function check(n,F) {
  const {N,eqs,U} = lift(n,F);
  if (N!==eqs.length) throw Error("Not square");
  if (eqs.some(row => row.some(x=>bits(x).length!==2)|| new Set(row).size!==row.length))
    throw Error("Not pure squarefree");
  const expected = new Set([0,...bits((1<<N)-1)]);
  for (let x=0;x<1<<n;x++) if(sat(x,F))
    expected.add(bits(x).map(bit=>3*U(Math.log2(bit))).reduce((p,q)=>p|q,3));
  let num=0;
  for (let y=0;y<1<<N;y++) {
    const ok=sat(y,eqs);
    if(ok!==expected.has(y)) throw Error("Incorrect lifted roots");
    num += Number(ok);
  }
  if (num === N+1 && new Set(eqs.flat()).size !== N*(N-1)/2)
    throw Error("No-instance support coverage failed");
  return 1<<N;
}
const start = performance.now();
let cases=0, assignments=0;
const fs=Array.from({length:16},(_,i)=>[0,1,2,3].filter((_,j)=>(i>>j)&1));
for(const f of fs) for(const g of fs) { assignments+=check(2,[f,g]); cases++; }
for(const [n,F] of [[0,[]],[0,[[0]]],[1,[[1]]],[1,[[0,1],[1]]],
                     [3,[[3,4],[1,2,0],[5,6]]],[3,[[0],[1],[4]]]]) {
  assignments+=check(n,F); cases++;
}
let treeAssignments=0;
for(let n=1;n<=16;n++) {
  const f=tree(Array.from({length:n},(_,i)=>[1<<i]));
  if(f.length!==Math.floor(n/2)) throw Error("Wrong tree size");
  for(let x=0;x<1<<n;x++) {
    if(sat(x,f)!==((x&(x-1))===0)) throw Error("Pure cardinality guard failed");
    treeAssignments++;
  }
}
console.log(JSON.stringify({cases,assignments,treeAssignments,ms:performance.now()-start}));
