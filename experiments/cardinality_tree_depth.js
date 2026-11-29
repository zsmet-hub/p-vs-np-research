function makeFixture(tree) {
  const rows = [];
  function visit(item) {
    if (typeof item === "number") return {leaf:item, leaves:[item]};
    const children = item.map(visit);
    const row = [];
    for (let i = 0; i < children.length; i++) {
      for (let j = i+1; j < children.length; j++) {
        for (const u of children[i].leaves) for (const v of children[j].leaves) {
          row.push((1<<u) | (1<<v));
        }
      }
    }
    rows.push(row);
    return {children, leaves:children.flatMap(child => child.leaves)};
  }
  return {root:visit(tree),rows};
}

function degreeTable(n, rows, targets) {
  const pop = [0];
  for (let mask = 1; mask < 1<<n; mask++) pop.push(pop[mask>>1] + (mask&1));
  const bits = pop.map((_,i) => 1n<<BigInt(i));
  const basis = new Map();
  const degrees = new Map();
  function reduce(a) {
    while (a) {
      const p = a & -a;
      if (!basis.has(p)) return a;
      a ^= basis.get(p);
    }
    return a;
  }
  for (let cap = 2; cap <= n+2; cap++) {
    for (let m = 0; m < 1<<n; m++) {
      if (pop[m] !== cap-2) continue;
      for (const row of rows) {
        const a = reduce(row.reduce((sum, monomial) => sum ^ bits[monomial|m],0n));
        if (a) basis.set(a & -a,a);
      }
    }
    for (const target of targets) {
      if (!degrees.has(target) && !reduce(bits[target])) degrees.set(target,cap);
    }
    if (degrees.size === targets.length) return degrees;
  }
  throw Error("Missing static certificate");
}

function pathTo(node, leaf) {
  if (!node.children) return [node];
  const child = node.children.find(candidate => candidate.leaves.includes(leaf));
  return [node,...pathTo(child,leaf)];
}

function validateTrees() {
  let state = 821991;
  function random(modulus) {
    state = (Math.imul(1664525,state)+1013904223)>>>0;
    return (state>>>8)%modulus;
  }
  const cases = [[0,1],[[0,1],[2,3]],[[0,1,2],[3,4,5],[6,7,8]]];
  for (let trial = 0; trial < 72; trial++) {
    const n = 3+random(8);
    const pool = Array.from({length:n},(_,i)=>i);
    while (pool.length > 1) {
      const arity = 2+(pool.length>=3 ? random(2) : 0);
      const children = [];
      for (let i = 0; i < arity; i++) children.push(pool.splice(random(pool.length),1)[0]);
      pool.push(children);
    }
    cases.push(pool[0]);
  }
  const result = {trees:cases.length,pairs:0,degreeHistogram:{}};
  for (const tree of cases) {
    const {root,rows} = makeFixture(tree);
    const n = root.leaves.length;
    const pairs = [];
    for (let x = 0; x<n; x++) for(let y=x+1; y<n; y++) pairs.push([x,y]);
    const maskFor = ([x,y]) => (1<<x)|(1<<y);
    const degrees = degreeTable(n,rows,pairs.map(maskFor));
    for (const pair of pairs) {
      const paths = pair.map(v=>pathTo(root,v));
      let index = 0;
      while (paths[0][index+1] === paths[1][index+1]) index++;
      const [deep,other] = paths[0].length >= paths[1].length
        ? [paths[0],paths[1]] : [paths[1],paths[0]];
      const d = deep.length-1-index;
      const chosen = [deep.at(-1).leaf];
      for (let i = deep.length-2; i>index; i--) {
        chosen.push(deep[i].children.find(c=>c!==deep[i+1]).leaves[0]);
      }
      chosen.push(other.at(-1).leaf);
      let seen = 0;
      const comb = [];
      for (const leaf of chosen) {
        if (seen) comb.push(chosen.filter(v=>seen&(1<<v)).map(v=>(1<<v)|(1<<leaf)));
        seen |= 1<<leaf;
      }
      const restricted = rows.map(row=>row.filter(m=>(m&seen)===m)).filter(row=>row.length);
      const canonical = rs=>rs.map(row=>row.slice().sort((a,b)=>a-b).join(",")).sort().join("/");
      if (canonical(comb)!==canonical(restricted)) throw Error("Comb restriction");
      const target = maskFor(pair);
      const degree = degrees.get(target);
      const lower = degreeTable(n,restricted,[target]).get(target);
      if (degree < Math.max(lower,2,Math.ceil(Math.log2(d+1))) || degree > 5+Math.ceil(Math.log2(Math.max(1,d-1)))) {
        throw Error("Degree bounds");
      }
      result.pairs++;
      result.degreeHistogram[degree] = (result.degreeHistogram[degree] ?? 0)+1;
    }
  }
  return result;
}

console.log(JSON.stringify(validateTrees()));
