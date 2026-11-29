// Exactly optimize two cut metrics over every variable order via subset DP.
const pop=x=>x?1+pop(x&(x-1)):0;
function optimal(m) {
 const n=1+2*m, nmask=(1<<n)-1;
 const v=new Array(1<<n).fill(Infinity), c=[...v];v[0]=c[0]=0;
 for(let p=1;p<=nmask;p++){
   const q=nmask^p;
   let crossed=0, live=0, suffixRank=0, forgottenRank=0, splitRank=0;
   for(let j=0;j<m;j++){
      const a=1<<(1+2*j), b=a<<1;
      if(Boolean(p&1)!==Boolean(p&a)){crossed++;live|=p&(1|a);}
      if(q&(a|b))suffixRank++;
      if((p&(a|b))&&(q&(a|b)))splitRank++;
   }
   for(let j=0;j<m;j++) if((p&~live)&(3<<(1+2*j)))forgottenRank++;
   const cutV=pop(live)+forgottenRank+suffixRank-m;
   const cutC=crossed+splitRank;
   for(let t=p;t;t&=t-1){
      const prev=p^(t&-t);
      v[p]=Math.min(v[p],Math.max(v[prev],cutV));
      c[p]=Math.min(c[p],Math.max(c[prev],cutC));
   }
 }
 if(v[nmask]>2||c[nmask]<Math.ceil(m/2))throw Error("Unexpected width");
 return {m,variables:n,prefixSubsets:1<<n,optimalRefinedFrontier:v[nmask],optimalClauseSyndrome:c[nmask]};
}
const run=Array.from({length:7},(_,i)=>optimal(i+1));
console.log(JSON.stringify(run,null,2));
