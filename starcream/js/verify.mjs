/**
 * Zero-dependency exact-BigInt verifier for StarcreamCertificate/v1.
 * Exact parity with starcream/verifier.py (Python int/Fraction):
 *  - Strict recursive-descent JSON parser rejecting duplicate object keys, non-standard
 *    constants, and float-formatted literals (e.g. 1.0 or 1e0) in integer COO indices.
 *  - Canonical base-10 integer string regex: /^(?:0|-?[1-9][0-9]{0,1023})$/
 *  - Strict boolean check on nonnegative entries
 *  - Dense & validated sparse COO operator support
 *  - Exact BigInt rational LDL positive-definiteness check on C inside verify()
 *  - Supports kind: "distance" | "lower" | "infeasible" | "feasible"
 */

export const CERT_SCHEMA = "StarcreamCertificate/v1";
export const MODEL_KIND = "lifted-linear-v1";
export const INT_RE = /^(?:0|-?[1-9][0-9]{0,1023})$/;

export class VerificationError extends Error {
  constructor(message) {
    super(message);
    this.name = "VerificationError";
  }
}

class JsonFloat {
  constructor(value) {
    this.value = value;
  }
}

function check(ok, msg = "Certificate verification failed") {
  if (!ok) throw new VerificationError(msg);
}

/**
 * Strict RFC 8259 JSON parser:
 *  - Rejects duplicate keys in any object at any depth (matching Python load_json_strict).
 *  - Parses float literals (containing '.', 'e', or 'E') as JsonFloat instances so 1.0
 *    is never mistaken for a raw JSON integer index in COO matrices.
 */
export function parseJsonStrict(text) {
  check(typeof text === "string", "JSON input must be a string");
  let pos = 0;
  const len = text.length;

  function skipWs() {
    while (pos < len) {
      const ch = text.charCodeAt(pos);
      if (ch === 32 || ch === 9 || ch === 10 || ch === 13) pos++;
      else break;
    }
  }

  function parseString() {
    check(text[pos] === '"', "Expected '\"'");
    const start = pos;
    pos++;
    while (pos < len) {
      const ch = text[pos];
      if (ch === "\\") {
        pos += 2;
        check(pos <= len, "Unterminated escape in JSON string");
      } else if (ch === '"') {
        pos++;
        try {
          return JSON.parse(text.slice(start, pos));
        } catch (err) {
          throw new VerificationError(`Invalid JSON string: ${err.message}`);
        }
      } else {
        check(ch.charCodeAt(0) >= 0x20, "Unescaped control char in JSON string");
        pos++;
      }
    }
    throw new VerificationError("Unterminated JSON string");
  }

  function parseNumber() {
    const start = pos;
    if (text[pos] === "-") pos++;
    if (text[pos] === "0") {
      pos++;
    } else if (text[pos] >= "1" && text[pos] <= "9") {
      while (pos < len && text[pos] >= "0" && text[pos] <= "9") pos++;
    } else {
      throw new VerificationError(`Invalid JSON number at position ${start}`);
    }
    let isFloat = false;
    if (text[pos] === ".") {
      isFloat = true;
      pos++;
      check(pos < len && text[pos] >= "0" && text[pos] <= "9", "Invalid fraction in JSON number");
      while (pos < len && text[pos] >= "0" && text[pos] <= "9") pos++;
    }
    if (text[pos] === "e" || text[pos] === "E") {
      isFloat = true;
      pos++;
      if (text[pos] === "+" || text[pos] === "-") pos++;
      check(pos < len && text[pos] >= "0" && text[pos] <= "9", "Invalid exponent in JSON number");
      while (pos < len && text[pos] >= "0" && text[pos] <= "9") pos++;
    }
    const raw = text.slice(start, pos);
    const num = Number(raw);
    check(Number.isFinite(num), `Non-finite JSON number: ${raw}`);
    return isFloat ? new JsonFloat(num) : num;
  }

  function parseValue() {
    skipWs();
    check(pos < len, "Unexpected end of JSON input");
    const ch = text[pos];
    if (ch === "{") {
      pos++;
      const obj = Object.create(null);
      const out = {};
      skipWs();
      if (text[pos] === "}") {
        pos++;
        return out;
      }
      while (true) {
        skipWs();
        check(text[pos] === '"', `Expected string key at position ${pos}`);
        const key = parseString();
        check(!(key in obj), `Duplicate JSON key: ${JSON.stringify(key)}`);
        obj[key] = true;
        skipWs();
        check(text[pos] === ":", `Expected ':' at position ${pos}`);
        pos++;
        out[key] = parseValue();
        skipWs();
        if (text[pos] === "}") {
          pos++;
          return out;
        }
        check(text[pos] === ",", `Expected ',' or '}' at position ${pos}`);
        pos++;
      }
    }
    if (ch === "[") {
      pos++;
      const arr = [];
      skipWs();
      if (text[pos] === "]") {
        pos++;
        return arr;
      }
      while (true) {
        arr.push(parseValue());
        skipWs();
        if (text[pos] === "]") {
          pos++;
          return arr;
        }
        check(text[pos] === ",", `Expected ',' or ']' at position ${pos}`);
        pos++;
      }
    }
    if (ch === '"') return parseString();
    if (ch === "t" && text.startsWith("true", pos)) {
      pos += 4;
      return true;
    }
    if (ch === "f" && text.startsWith("false", pos)) {
      pos += 5;
      return false;
    }
    if (ch === "n" && text.startsWith("null", pos)) {
      pos += 4;
      return null;
    }
    if (ch === "-" || (ch >= "0" && ch <= "9")) return parseNumber();
    throw new VerificationError(`Unexpected token '${ch}' at position ${pos}`);
  }

  const val = parseValue();
  skipWs();
  check(pos === len, `Trailing characters after JSON at position ${pos}`);
  return val;
}

export function parseIntStrict(val) {
  check(typeof val === "string" && INT_RE.test(val), `Invalid canonical integer string: ${JSON.stringify(val)}`);
  return BigInt(val);
}

export function parseBoolList(vals, n) {
  check(Array.isArray(vals) && vals.length === n, `Expected nonnegative list of length ${n}`);
  for (let i = 0; i < n; i++) {
    check(typeof vals[i] === "boolean", "nonnegative entries must be strict JSON booleans");
  }
  return vals;
}

function parseVec(vals, n, name = "vector") {
  check(Array.isArray(vals), `${name} must be a JSON array`);
  if (n !== null && n !== undefined) {
    check(vals.length === n, `${name} length mismatch: expected ${n}, got ${vals.length}`);
  }
  return vals.map(parseIntStrict);
}

function parseDenseMat(mat, r, c, name = "matrix") {
  check(Array.isArray(mat) && mat.length === r, `${name} row count mismatch: expected ${r}`);
  return mat.map((row, i) => parseVec(row, c, `${name}[${i}]`));
}

function isStrictJsonInt(val) {
  return typeof val === "number" && Number.isSafeInteger(val) && !(val instanceof JsonFloat);
}

function parseOperator(raw, r, c, name = "matrix") {
  if (Array.isArray(raw)) {
    const dense = parseDenseMat(raw, r, c, name);
    return {
      matvec(x) {
        check(x.length === c, "matvec dimension mismatch");
        return dense.map((row) => {
          let s = 0n;
          for (let j = 0; j < c; j++) s += row[j] * x[j];
          return s;
        });
      },
      rmatvec(y) {
        check(y.length === r, "rmatvec dimension mismatch");
        const out = new Array(c).fill(0n);
        for (let i = 0; i < r; i++) {
          const yi = y[i];
          if (yi === 0n) continue;
          const row = dense[i];
          for (let j = 0; j < c; j++) out[j] += row[j] * yi;
        }
        return out;
      },
    };
  }
  check(raw !== null && typeof raw === "object" && !Array.isArray(raw), `${name} must be dense array or COO object`);
  check(raw.format === "coo", `${name} sparse format must be 'coo'`);
  check(isStrictJsonInt(raw.rows) && raw.rows === r, `${name}.rows mismatch`);
  check(isStrictJsonInt(raw.cols) && raw.cols === c, `${name}.cols mismatch`);
  check(Array.isArray(raw.entries), `${name}.entries must be a JSON array`);
  const seen = new Set();
  const entries = [];
  for (let idx = 0; idx < raw.entries.length; idx++) {
    const item = raw.entries[idx];
    check(Array.isArray(item) && item.length === 3, `${name}.entries[${idx}] must be [i, j, val]`);
    const [i, j, valRaw] = item;
    check(isStrictJsonInt(i) && i >= 0 && i < r, `${name}.entries[${idx}] invalid integer row index`);
    check(isStrictJsonInt(j) && j >= 0 && j < c, `${name}.entries[${idx}] invalid integer col index`);
    const key = `${i}:${j}`;
    check(!seen.has(key), `${name}.entries[${idx}] duplicate coordinate ${key}`);
    seen.add(key);
    entries.push([i, j, parseIntStrict(valRaw)]);
  }
  return {
    matvec(x) {
      check(x.length === c, "matvec dimension mismatch");
      const out = new Array(r).fill(0n);
      for (const [i, j, val] of entries) out[i] += val * x[j];
      return out;
    },
    rmatvec(y) {
      check(y.length === r, "rmatvec dimension mismatch");
      const out = new Array(c).fill(0n);
      for (const [i, j, val] of entries) out[j] += val * y[i];
      return out;
    },
  };
}

function absBig(x) {
  return x < 0n ? -x : x;
}

function gcdBig(a, b) {
  let x = absBig(a);
  let y = absBig(b);
  while (y !== 0n) {
    const t = x % y;
    x = y;
    y = t;
  }
  return x;
}

function rat(n, d = 1n) {
  if (d < 0n) {
    n = -n;
    d = -d;
  }
  if (n === 0n) return { n: 0n, d: 1n };
  const g = gcdBig(n, d);
  return { n: n / g, d: d / g };
}

function ratSub(a, b) {
  return rat(a.n * b.d - b.n * a.d, a.d * b.d);
}

function ratMul(a, b) {
  return rat(a.n * b.n, a.d * b.d);
}

function ratDiv(a, b) {
  check(b.n !== 0n, "Division by zero in rational LDL");
  return rat(a.n * b.d, a.d * b.n);
}

function dot(a, b) {
  check(a.length === b.length, "Dot product dimension mismatch");
  let s = 0n;
  for (let i = 0; i < a.length; i++) s += a[i] * b[i];
  return s;
}

export function checkSymmetricPD(C) {
  const n = C.length;
  check(n > 0 && C.every((row) => row.length === n), "Covariance matrix must be non-empty square");
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      check(C[i][j] === C[j][i], `Covariance matrix is not symmetric at (${i}, ${j})`);
    }
  }
  const M = C.map((row) => row.map((v) => rat(v, 1n)));
  for (let k = 0; k < n; k++) {
    const pivot = M[k][k];
    check(pivot.n > 0n, `Covariance matrix is not positive definite at pivot ${k}`);
    for (let i = k + 1; i < n; i++) {
      const factor = ratDiv(M[i][k], pivot);
      for (let j = k + 1; j < n; j++) {
        M[i][j] = ratSub(M[i][j], ratMul(factor, M[k][j]));
      }
    }
  }
}

function nowMs() {
  return typeof performance !== "undefined" ? performance.now() : Date.now();
}

function bigRatToFloat(num, den) {
  const scale = 1000000000000n;
  const scaled = (num * scale) / den;
  return Number(scaled) / 1e12;
}

export function verify(model, cert, opts = {}) {
  const t0 = nowMs();
  check(model && typeof model === "object" && !Array.isArray(model), "Model must be JSON object");
  check(cert && typeof cert === "object" && !Array.isArray(cert), "Certificate must be JSON object");
  check(cert.schema === CERT_SCHEMA, `Unsupported certificate schema: ${cert.schema}`);
  check(model.kind === MODEL_KIND, `Unsupported model kind: ${model.kind}`);

  if (opts.modelSha256 !== undefined && opts.modelSha256 !== null) {
    check(
      typeof cert.model_sha256 === "string" && cert.model_sha256 === opts.modelSha256,
      `model_sha256 mismatch: expected ${opts.modelSha256}, got ${cert.model_sha256}`
    );
  } else {
    check(typeof (cert.model_sha256 ?? "") === "string", "model_sha256 must be a string");
  }

  const v = parseVec(model.v, null, "v");
  const d = parseVec(model.d, null, "d");
  const g = parseVec(model.g, null, "g");
  const n = v.length;
  const m = d.length;
  const k = g.length;
  check(n > 0 && m > 0, "Model must have at least 1 variable and 1 data entry");

  const A = parseOperator(model.A, m, n, "A");
  const B = parseOperator(model.B, k, n, "B");
  const eps = parseIntStrict(model.epsilon);
  check(eps >= 0n, "epsilon must be non-negative");
  const pos = parseBoolList(model.nonnegative, n);
  const domain = model.domain ?? "unspecified";
  check(typeof domain === "string", "domain must be a string");

  const kind = cert.kind;

  if (kind === "feasible") {
    check(model.primal_exact === true, "feasible certificate requires primal_exact == true");
    check(model.error_set === "box", "feasible certificate requires error_set == 'box'");
    const den = parseIntStrict(cert.x_denominator);
    check(den > 0n, "x_denominator must be positive");
    const xInt = parseVec(cert.x, n, "x");
    for (let j = 0; j < n; j++) {
      check(!pos[j] || xInt[j] >= 0n, `Primal non-negativity violation at index ${j}`);
    }
    const Bx = B.matvec(xInt);
    for (let i = 0; i < k; i++) {
      check(Bx[i] <= g[i] * den, `Primal B*x <= g violation at row ${i}`);
    }
    const radii = parseVec(model.radii, m, "radii");
    check(radii.every((r) => r >= 0n), "All radii must be non-negative");
    const Ax = A.matvec(xInt);
    for (let i = 0; i < m; i++) {
      check(absBig(Ax[i] - d[i] * den) + eps * den <= radii[i] * den, `Primal data-box violation at row ${i}`);
    }
    return {
      ok: true,
      kind: "feasible",
      domain,
      model_sha256: cert.model_sha256 ?? "",
      claim: null,
      claim_float: null,
      margin: null,
      variance: null,
      elapsed_ms: Number((nowMs() - t0).toFixed(4)),
    };
  }

  check(kind === "distance" || kind === "lower" || kind === "infeasible", `Unsupported certificate kind: ${kind}`);
  const w = parseVec(cert.w, m, "w");
  const lam = parseVec(cert.multipliers, k, "multipliers");
  check(lam.every((li) => li >= 0n), "Dual multipliers must be non-negative");

  const ATw = A.rmatvec(w);
  const BTlam = B.rmatvec(lam);
  for (let j = 0; j < n; j++) {
    const slack = v[j] + BTlam[j] - ATw[j];
    if (pos[j]) {
      check(slack >= 0n, `Dual cone violation (slack < 0) at variable ${j}`);
    } else {
      check(slack === 0n, `Dual cone violation (slack != 0 for free variable) at variable ${j}`);
    }
  }

  let l1w = 0n;
  for (const wi of w) l1w += absBig(wi);
  let margin = dot(w, d) - dot(lam, g) - eps * l1w;

  if (kind === "infeasible") {
    check(model.error_set === "box", "infeasible certificate requires error_set == 'box'");
    check(v.every((vi) => vi === 0n), "infeasible certificate requires v == 0");
    const radii = parseVec(model.radii, m, "radii");
    check(radii.every((r) => r >= 0n), "All radii must be non-negative");
    let radTerm = 0n;
    for (let i = 0; i < m; i++) radTerm += absBig(w[i]) * radii[i];
    const netMargin = margin - radTerm;
    check(netMargin > 0n, "Infeasibility certificate requires positive net margin");
    return {
      ok: true,
      kind: "infeasible",
      domain,
      model_sha256: cert.model_sha256 ?? "",
      claim: null,
      claim_float: null,
      margin: netMargin.toString(),
      variance: null,
      elapsed_ms: Number((nowMs() - t0).toFixed(4)),
    };
  }

  const [num, den] = parseVec(cert.claim, 2, "claim");
  check(den > 0n, "claim denominator must be positive");
  let variance = null;

  if (kind === "distance") {
    check(model.error_set === "ellipsoid", "distance certificate requires error_set == 'ellipsoid'");
    check(v.every((vi) => vi === 0n), "distance certificate requires v == 0");
    const C = parseDenseMat(model.C, m, m, "C");
    checkSymmetricPD(C);
    const Cw = C.map((row) => dot(row, w));
    variance = dot(w, Cw);
    check(variance > 0n, "Quadratic form w^T C w must be positive");
    check(margin > 0n, "Dual margin must be positive for distance bound");
    check(num >= 0n, "Distance claim numerator must be non-negative");
    check(margin * margin * den >= num * variance, "Exact Cauchy-Schwarz distance bound failed");
  } else {
    check(model.error_set === "box", "lower certificate requires error_set == 'box'");
    const radii = parseVec(model.radii, m, "radii");
    check(radii.every((r) => r >= 0n), "All radii must be non-negative");
    let radTerm = 0n;
    for (let i = 0; i < m; i++) radTerm += absBig(w[i]) * radii[i];
    margin = margin - radTerm;
    check(margin * den >= num, "Exact lower bound failed");
  }

  return {
    ok: true,
    kind,
    domain,
    model_sha256: cert.model_sha256 ?? "",
    claim: [num.toString(), den.toString()],
    claim_float: bigRatToFloat(num, den),
    margin: margin.toString(),
    variance: variance === null ? null : variance.toString(),
    elapsed_ms: Number((nowMs() - t0).toFixed(4)),
  };
}

export function runNegativeTests(model, cert) {
  const clone = (x) => JSON.parse(JSON.stringify(x));
  const cases = [];
  if (cert.kind === "distance" || cert.kind === "lower") {
    const cFloat = clone(cert);
    cFloat.claim = [1.5, "1"];
    cases.push(["float_claim", model, cFloat]);

    const cUnder = clone(cert);
    cUnder.claim = ["1_000", "1"];
    cases.push(["underscore_int", model, cUnder]);

    const cNl = clone(cert);
    cNl.claim = ["5\n", "1"];
    cases.push(["trailing_newline", model, cNl]);

    const cNeg0 = clone(cert);
    cNeg0.claim = ["-0", "1"];
    cases.push(["negative_zero", model, cNeg0]);

    const cInf = clone(cert);
    cInf.claim = [(BigInt(cert.claim[0]) + BigInt(cert.claim[1]) * 1000000n + 1n).toString(), cert.claim[1]];
    cases.push(["inflated_claim", model, cInf]);
  }
  const mStrBool = clone(model);
  mStrBool.nonnegative = model.nonnegative.map(() => "false");
  cases.push(["string_boolean_nonnegative", mStrBool, cert]);

  if (cert.kind === "distance" && Array.isArray(model.C)) {
    if (model.C.length >= 2) {
      const mAsym = clone(model);
      mAsym.C[0][1] = (BigInt(mAsym.C[0][1]) + 1n).toString();
      cases.push(["asymmetric_covariance", mAsym, cert]);
    }
    const mZero = clone(model);
    mZero.C = model.C.map((r) => r.map(() => "0"));
    cases.push(["non_pd_covariance", mZero, cert]);
  }

  let rejected = 0;
  for (const [label, mT, cT] of cases) {
    let failed = false;
    try {
      verify(mT, cT);
    } catch (e) {
      if (e instanceof VerificationError) failed = true;
      else throw e;
    }
    if (!failed) throw new Error(`Negative test ${label} unexpectedly passed in JS!`);
    rejected++;
  }

  // Parser-level negative tests (exact parity with Python load_json_strict)
  for (const [label, badJson] of [
    ["duplicate_json_key", '{"d":["1"],"d":["2"]}'],
    ["float_coo_index", '{"format":"coo","rows":1,"cols":1,"entries":[[0,0.0,"1"]]}'],
  ]) {
    let failed = false;
    try {
      const parsed = parseJsonStrict(badJson);
      if (label === "float_coo_index") {
        parseOperator(parsed, 1, 1, "A");
      }
    } catch (e) {
      if (e instanceof VerificationError) failed = true;
      else throw e;
    }
    if (!failed) throw new Error(`Parser negative test ${label} unexpectedly passed in JS!`);
    rejected++;
  }
  return { rejected, total: cases.length + 2 };
}

// Node.js CLI entry point
const isNodeMain =
  typeof process !== "undefined" &&
  process.argv?.[1] &&
  import.meta.url === `file://${process.argv[1]}`;

if (isNodeMain) {
  const fs = await import("node:fs");
  const crypto = await import("node:crypto");
  const args = process.argv.slice(2);
  const runNeg = args.includes("--negative-tests");
  const positional = args.filter((a) => !a.startsWith("--"));
  if (positional.length !== 2) {
    console.error("Usage: node verify.mjs <model.json> <cert.json> [--negative-tests]");
    process.exit(2);
  }
  const [mPath, cPath] = positional;
  const mBytes = fs.readFileSync(mPath);
  const cBytes = fs.readFileSync(cPath);
  const sha = crypto.createHash("sha256").update(mBytes).digest("hex");
  const model = parseJsonStrict(mBytes.toString("utf8"));
  const cert = parseJsonStrict(cBytes.toString("utf8"));
  const res = verify(model, cert, { modelSha256: sha });
  if (runNeg) {
    const neg = runNegativeTests(model, cert);
    res.negative_tests_rejected = neg.rejected;
    res.negative_tests_total = neg.total;
  }
  console.log(JSON.stringify(res));
}
