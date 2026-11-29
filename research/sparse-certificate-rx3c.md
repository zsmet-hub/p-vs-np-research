# Reproduction script for the six-element affine certificate check

Copy the script into a local JavaScript file and run it with Node.js. The packed 31-bit format is specific to the fixture's fixed size.

```js
function test() {
  const n=6;
  const triples=[];
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) for(let k=j+1;k<n;k++) triples.push([i,j,k]);
  const count={regular:0,coverable:0,uncoverable:0,incidenceSubsets:0,kernelSolutions:0};
  const check=(condition,reason)=>{if(!condition) throw Error(reason)};
  const masks=(indices)=>indices.reduce((acc,i)=>acc | (1<<i),0);
  const popcount=(value)=>{let count=0; while(value){value&=value-1;count++} return count};
  function visit(start,sets) {
    if(sets.length<n) {
      for(let i=start;i<=triples.length-(n-sets.length);i++) visit(i+1,[...sets,triples[i]]);
      return;
    }
    const byElement=Array.from({length:n},(_,i)=>sets.flatMap((s,j)=>s.includes(i)?[j]:[]));
    if(byElement.some(row=>row.length!==3)) return;
    count.regular++;
    const N=5*n, equations=[];
    for(let i=0;i<2*n-1;i++) equations.push(masks([3*n+i,3*n+i+1]));
    for(let i=0;i<n;i++){
      const [x,y,z]=byElement[i], a=n+2*i, d=a+1, s=3*n+2*i, t=s+1;
      equations.push(masks([x,y,a]),masks([a,z,s]),masks([a,d,t]));
    }
    check(equations.every(r=>popcount(r)<=3),'weight of constraint');
    for(let i=0;i<N;i++) check(equations.filter(r=>(r&(1<<i))!==0).length<=3,'variable degree');
    const rhs=1<<N;
    const matrix=[...equations,(1<<(3*n))|rhs];
    const pivots=[];
    for(let i=0;i<N;i++){
      const p=matrix.findIndex((r,j)=>j>=pivots.length&&(r&(1<<i)));
      if(p<0) continue;
      const j=pivots.length;
      [matrix[j],matrix[p]]=[matrix[p],matrix[j]];
      for(let k=0;k<matrix.length;k++) if(k!==j&&(matrix[k]&(1<<i))) matrix[k]^=matrix[j];
      pivots.push(i);
    }
    check(!matrix.includes(rhs),'attainability');
    const free=Array.from({length:N},(_,i)=>i).filter(i=>!pivots.includes(i));
    let best=Infinity, projected=new Set();
    for(let m=0;m<(1<<free.length);m++){
      let x=0;
      free.forEach((f,i)=>{if(m&(1<<i)) x|=1<<f});
      pivots.forEach((p,i)=>{if(((matrix[i]&rhs)?1:0)^(popcount(matrix[i]&x)%2)) x|=1<<p});
      const z=x&((1<<n)-1);
      check(!projected.has(z),'unique extension');
      check(popcount(x)===3*n+popcount(z),'weight identity');
      check(equations.every(e=>!(popcount(e&x)%2)),'homogeneous equations');
      projected.add(z);
      best=Math.min(best,popcount(x));
      count.kernelSolutions++;
    }
    let cover=false;
    for(let m=0;m<(1<<n);m++){
      const totals=byElement.map(row=>popcount(m&masks(row)));
      check(projected.has(m)===totals.every(t=>t%2===1),'bijection');
      if(totals.every(t=>t===1)) cover=true;
      count.incidenceSubsets++;
    }
    check(cover===(best<=3*n+n/3),'exact cover threshold');
    count[cover?'coverable':'uncoverable']++;
  }
  visit(0,[]);
  return count;
}

console.log(JSON.stringify(test()));
```
