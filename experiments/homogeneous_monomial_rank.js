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

function validate() {
  const result = {tuples: 0, deficient: 0, byDegree: {}};
  const weight = value => value.toString(2).replace(/0/g, "").length;
  for (let n = 2; n <= 5; n++) {
    const masks = Array.from({length:1 << n}, (_, i) => i);
    for (let degree = 2; degree <= n; degree++) {
      const candidates = masks.filter(mask => weight(mask) >= degree);
      const monomials = masks.filter(mask => weight(mask) === degree);
      const counts = result.byDegree[degree] ??= {tuples:0, deficient:0};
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
          if (d < tuple.length) { result.deficient++; counts.deficient++; }
          result.tuples++;
          counts.tuples++;
        }
        if (tuple.length === 5) return;
        for (let i = start; i < candidates.length; i++) scan([...tuple, candidates[i]], i+1);
      }
      scan([], 0);
    }
  }
  return result;
}

console.log(JSON.stringify(validate()));
