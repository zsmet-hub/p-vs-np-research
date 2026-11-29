# Exhaustive test of the graph-coloring quadratic encoding

Copy the script into a JavaScript file and run it with Node.js. The fixed test scans all simple labelled graphs with zero through five vertices. It compares two independent brute-force counts, calculates quadratic row rank from evaluations, and checks the polar radical directly on basis vectors.

```js
function binaryRank(rows) {
  const pivots = new Map();
  for (let row of rows) {
    while (row) {
      const pivot = row & -row;
      if (!pivots.has(pivot)) {
        pivots.set(pivot, row);
        break;
      }
      row ^= pivots.get(pivot);
    }
  }
  return pivots.size;
}

function checkColoringEncodings() {
  const result = {graphs: 0, noncolorable: 0, bitInputs: 0, colorInputs: 0};
  for (let n = 0; n <= 5; n++) {
    const possibleEdges = [];
    const pairs = [];
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) possibleEdges.push([i,j]);
    }
    for (let i = 0; i < 2*n; i++) {
      for (let j = i + 1; j < 2*n; j++) pairs.push([i,j]);
    }

    for (let graph = 0; graph < 2**possibleEdges.length; graph++) {
      const edges = possibleEdges.filter((_, i) => graph & (1 << i));
      const bit = (value, i) => (value >> i) & 1;
      const equations = Array.from({length:n}, (_, i) => {
        return x => bit(x, 2*i) & bit(x, 2*i+1);
      });
      for (const [u,v] of edges) {
        equations.push(x => {
          const equalA = 1 ^ bit(x, 2*u) ^ bit(x, 2*v);
          const equalB = 1 ^ bit(x, 2*u+1) ^ bit(x, 2*v+1);
          return equalA & equalB;
        });
      }
      const polar = (f, x, y) => f(x ^ y) ^ f(x) ^ f(y) ^ f(0);
      const rows = equations.map(f => pairs.reduce((mask, [i,j], k) => {
        return mask | (BigInt(polar(f, 1<<i, 1<<j)) << BigInt(k));
      }, 0n));
      if (binaryRank(rows) !== equations.length) throw Error("Quadratic rank");
      let quadraticSolutions = 0;
      for (let x = 0; x < 4**n; x++) {
        if (equations.every(f => f(x) === 0)) quadraticSolutions++;
        if (x !== 0 && equations.every(f => {
          for (let i = 0; i < 2*n; i++) {
            if (polar(f, x, 1 << i)) return false;
          }
          return true;
        })) throw Error("Nonzero radical");
        result.bitInputs++;
      }
      let graphSolutions = 0;
      for (let x = 0; x < 3**n; x++) {
        const color = i => Math.floor(x/3**i)%3;
        if (edges.every(([u,v]) => color(u) !== color(v))) graphSolutions++;
        result.colorInputs++;
      }
      if (quadraticSolutions !== graphSolutions) throw Error("Count mismatch");
      if (graphSolutions === 0) result.noncolorable++;
      result.graphs++;
    }
  }
  return result;
}

console.log(JSON.stringify(checkColoringEncodings()));
```
