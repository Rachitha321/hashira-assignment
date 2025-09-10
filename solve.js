// solve.js
// Node.js 18+ recommended (BigInt support)
// Usage: node solve.js input.json

const fs = require('fs');

// ---------- BigInt helpers ----------
function gcdBig(a, b) {
  a = a < 0n ? -a : a;
  b = b < 0n ? -b : b;
  while (b !== 0n) {
    let t = a % b;
    a = b;
    b = t;
  }
  return a;
}
function lcmBig(a, b) {
  if (a === 0n || b === 0n) return 0n;
  return (a / gcdBig(a, b)) * b;
}

// ---------- Rational class (BigInt numerator / denominator) ----------
class Rational {
  constructor(numer, denom = 1n) {
    if (denom === 0n) throw new Error("denominator zero");
    if (denom < 0n) { numer = -numer; denom = -denom; }
    const g = gcdBig(numer < 0n ? -numer : numer, denom);
    this.n = numer / g;
    this.d = denom / g;
  }
  static fromBig(n) { return new Rational(n, 1n); }
  isZero() { return this.n === 0n; }
  add(r) { return new Rational(this.n * r.d + r.n * this.d, this.d * r.d); }
  sub(r) { return new Rational(this.n * r.d - r.n * this.d, this.d * r.d); }
  mul(r) { return new Rational(this.n * r.n, this.d * r.d); }
  div(r) {
    if (r.n === 0n) throw new Error("div by zero rational");
    return new Rational(this.n * r.d, this.d * r.n);
  }
  neg() { return new Rational(-this.n, this.d); }
  toString() { return this.d === 1n ? `${this.n}` : `${this.n}/${this.d}`; }
}

// ---------- parse a value string in base `base` into BigInt ----------
function parseInBase(str, base) {
  base = BigInt(base);
  let val = 0n;
  for (let ch of str.toLowerCase()) {
    let digit;
    if (ch >= '0' && ch <= '9') digit = BigInt(ch.charCodeAt(0) - 48);
    else digit = BigInt(ch.charCodeAt(0) - 87); // 'a' -> 10
    if (digit >= base) throw new Error(`digit ${ch} out of range for base ${base}`);
    val = val * base + digit;
  }
  return val;
}

// ---------- Vandermonde & Gaussian elimination on rationals ----------
function powBigInt(x, exp) {
  // exp small (degree), compute iteratively
  let r = 1n;
  for (let i = 0; i < exp; ++i) r *= x;
  return r;
}

function solveForCoefficients(points, degree) {
  // points: array of {x: BigInt, y: BigInt}, degree = m
  const n = degree + 1;
  // Build augmented matrix A|b, with rationals
  const A = Array.from({ length: n }, () => Array(n).fill(null));
  const b = Array(n).fill(null);

  for (let i = 0; i < n; ++i) {
    const xi = points[i].x;
    b[i] = Rational.fromBig(points[i].y);
    for (let j = 0; j < n; ++j) {
      A[i][j] = Rational.fromBig(powBigInt(xi, j));
    }
  }

  // Gaussian elimination (exact rationals)
  for (let col = 0; col < n; ++col) {
    // find pivot row with non-zero A[r][col]
    let piv = -1;
    for (let r = col; r < n; ++r) {
      if (!A[r][col].isZero()) { piv = r; break; }
    }
    if (piv === -1) throw new Error("Singular matrix / cannot pivot");

    if (piv !== col) {
      [A[col], A[piv]] = [A[piv], A[col]];
      [b[col], b[piv]] = [b[piv], b[col]];
    }

    // Normalize pivot row (divide row by A[col][col])
    const pivotVal = A[col][col];
    // divide entire row by pivotVal
    for (let j = col; j < n; ++j) A[col][j] = A[col][j].div(pivotVal);
    b[col] = b[col].div(pivotVal);

    // eliminate other rows
    for (let r = 0; r < n; ++r) {
      if (r === col) continue;
      const factor = A[r][col];
      if (factor.isZero()) continue;
      for (let j = col; j < n; ++j) {
        A[r][j] = A[r][j].sub(factor.mul(A[col][j]));
      }
      b[r] = b[r].sub(factor.mul(b[col]));
    }
  }

  // After elimination, solution is b (since left side is identity)
  return b.map(r => r); // array of Rational
}

// ---------- Main ----------
const inputFile = process.argv[2] || 'input.json';
const raw = fs.readFileSync(inputFile, 'utf8');
const obj = JSON.parse(raw);

// read keys
if (!obj.keys || typeof obj.keys.k === 'undefined') {
  console.error("JSON missing 'keys' or 'keys.k'");
  process.exit(1);
}
const n = Number(obj.keys.n);
const k = Number(obj.keys.k);
const degree = k - 1;

// collect (x,y) points
const pts = [];
for (const key of Object.keys(obj)) {
  if (key === 'keys') continue;
  const x = BigInt(key);
  const entry = obj[key];
  const base = Number(entry.base);
  const valStr = entry.value;
  const y = parseInBase(valStr, base);
  pts.push({ x, y });
}
pts.sort((a,b)=> (a.x < b.x ? -1 : a.x > b.x ? 1 : 0));

if (pts.length < k) {
  console.error(`Not enough points: have ${pts.length}, need ${k}`);
  process.exit(1);
}

// choose first k points (sorted by x)
const choose = pts.slice(0, k);

// solve
const coeffs = solveForCoefficients(choose, degree);

// print coefficients c0..cm (P(x) = c0 + c1*x + ... + cm*x^m)
console.log(`Degree m = ${degree}; using points x = [${choose.map(p=>p.x).join(', ')}]`);
for (let i = 0; i < coeffs.length; ++i) {
  console.log(`c${i} = ${coeffs[i].toString()}`);
}

// Optionally: scale to integer coefficients by LCM of denominators
let L = 1n;
for (const r of coeffs) L = lcmBig(L, r.d);
console.log(`\nLCM of denominators = ${L}`);
console.log("Integer coefficients for polynomial Q(x) = L * P(x):");
for (let i=0;i<coeffs.length;i++){
  const val = (coeffs[i].n * (L / coeffs[i].d));
  console.log(`Q_coeff_${i} = ${val}`);
}
