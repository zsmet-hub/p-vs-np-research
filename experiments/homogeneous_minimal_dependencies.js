function rank(vectors) {
  const basis = new Map();
  for (let value of vectors) {
    while (value) {
      const pivot = value & -value;
      if (!basis.has(pivot)) {
        basis.set(pivot, value);
        break;
      }
      value ^= basis.get(pivot);
    }
  }
  return basis.size;
}

function choose(n,k) { if(k>n)return 0; let a=1; for(let i=1;i<=k;i++)a=a*(n+1-i)/i; return a; }
function validate() {
  const result = {tuples: 0, deficient: 0, minimal: 0, byDegree: {}};
  const weight = value => value.toString(2).replace(/0/g, "").length;
  for (let n = 2; n <= 5; n++) {
    const masks = Array.from({length:1 << n}, (_, i) => i);
    for (let degree = 2; degree <= n; degree++) {
      const candidates = masks.filter(mask => weight(mask) >= degree);
      const monomials = masks.filter(mask => weight(mask) === degree);
      const counts = result.byDegree[degree] ??= {tuples:0, deficient:0};
      let min = 0;
      function scan(tuple, start) {
        if (tuple.length) {
          const columns = Array.from({length:n}, (_, i) =>
            tuple.reduce((mask, point, j) => mask | (((point >> i) & 1) << j), 0));
          const countsByType = new Map();
          for (const column of columns) {
            countsByType.set(column, (countsByType.get(column) ?? 0) + 1);
          }
          const repeated = [...countsByType]
            .filter(([, occurrences]) => occurrences >= degree).map(([type]) => type);
          const d = rank(monomials.map(monomial => tuple.reduce((mask, point, j) =>
            mask | (Number((point & monomial) === monomial) << j), 0)));
          const r = rank(repeated);
          if (r > d || (d === r && r !== tuple.length)) throw Error("Rank lemma");
          if (tuple.length <= degree + 1 && d !== tuple.length) throw Error("Premature dependency");
          if (tuple.length === degree + 2) {
            const union = tuple.reduce((a,b)=>a|b,0);
            const sizes = tuple.map(weight).sort((a,b)=>a-b);
            const facets = sizes[0] === degree && sizes.at(-2) === degree &&
              sizes.at(-1) === degree+1 && weight(union) === degree+1;
            const boundary = sizes.every(s=>s===degree+1) && weight(union)===degree+2;
            if ((d === degree+1) !== (facets || boundary)) throw Error("Minimal classification");
            if (d < tuple.length) min++;
          }
          if (d < tuple.length) { result.deficient++; counts.deficient++; }
          result.tuples++;
          counts.tuples++;
        }
        if (tuple.length === Math.max(5, degree+2)) return;
        for (let i = start; i < candidates.length; i++) scan([...tuple, candidates[i]], i+1);
      }
      scan([], 0);
      if(min !== choose(n,degree+1)+choose(n,degree+2)) throw Error("Minimal count");
      result.minimal += min;
    }
  }
  return result;
}

console.log(JSON.stringify(validate()));
