// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// Browser-runtime smoke check: run tools/pyodide_smoke/smoke_case.py under Pyodide (CPython on
// wasm32, where numpy's index type intp is 32-bit) and under the native Python, and compare.
//
//   cd tools/pyodide_smoke && npm ci && node run.mjs [--python <exe>] [--cache <dir>]
//
// The Pyodide runtime comes from the npm package pinned in package-lock.json. Its numpy and scipy
// wheels are fetched from the Pyodide CDN, and the pure-Python array-api-compat wheel (pins.json)
// from PyPI's file host; each is checked against a pinned SHA-256 before use and kept in the
// cache directory, so a second run needs no network. meshine and galerkin are copied from the
// checkout's source trees into the runtime's in-memory file system: both are pure Python and
// their wheels hold the same files, so no wheel is built.

import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import { existsSync, mkdirSync, readdirSync, readFileSync, renameSync, writeFileSync } from "node:fs";
import { createRequire } from "node:module";
import { dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";

const HERE = dirname(fileURLToPath(import.meta.url));
const ROOT = resolve(HERE, "..", "..");
const SOURCES = { meshine: "packages/meshine/src/meshine", galerkin: "packages/galerkin/src/galerkin" };
const PYODIDE_PACKAGES = ["numpy", "scipy"];
// Relative tolerance for the floating-point results; docs/development.md gives the measurement
// behind it. Counts, connectivity digests and region ids are compared exactly.
const RTOL = 1e-11;

function option(name, fallback) {
  const i = process.argv.indexOf(name);
  return i >= 0 && process.argv[i + 1] ? process.argv[i + 1] : fallback;
}

const sha256 = (bytes) => createHash("sha256").update(bytes).digest("hex");

async function cached(cacheDir, fileName, url, digest) {
  // Return the file's bytes from the cache, fetching it first when absent or wrong.
  const path = join(cacheDir, fileName);
  if (existsSync(path)) {
    const bytes = readFileSync(path);
    if (sha256(bytes) === digest) return { bytes, fetched: false };
    console.log(`cache: ${fileName} does not match its pinned SHA-256; fetching it again`);
  }
  const response = await fetch(url);
  if (!response.ok) throw new Error(`${url}: HTTP ${response.status}`);
  const bytes = Buffer.from(await response.arrayBuffer());
  const found = sha256(bytes);
  if (found !== digest) throw new Error(`${url}: SHA-256 ${found}, pinned ${digest}`);
  writeFileSync(`${path}.part`, bytes);
  renameSync(`${path}.part`, path);
  return { bytes, fetched: true };
}

function closure(lock, names) {
  const seen = new Set();
  const visit = (name) => {
    if (seen.has(name)) return;
    if (!lock.packages[name]) throw new Error(`pyodide-lock.json has no package ${name}`);
    seen.add(name);
    lock.packages[name].depends.forEach(visit);
  };
  names.forEach(visit);
  return [...seen].sort();
}

function copyTree(FS, from, to) {
  FS.mkdirTree(to);
  let files = 0;
  for (const entry of readdirSync(from, { withFileTypes: true })) {
    if (entry.name === "__pycache__") continue;
    if (entry.isDirectory()) files += copyTree(FS, join(from, entry.name), `${to}/${entry.name}`);
    else if (entry.isFile()) {
      FS.writeFile(`${to}/${entry.name}`, readFileSync(join(from, entry.name)));
      files += 1;
    }
  }
  return files;
}

function compare(native, wasm) {
  const failures = [];
  const rows = [];
  for (const key of Object.keys(native.exact)) {
    // JSON text, so a list (the edge table) is compared entry by entry
    const a = JSON.stringify(native.exact[key]), b = JSON.stringify(wasm.exact[key]);
    const ok = a === b;
    rows.push([key, a, b, ok ? "same" : "DIFFERENT"]);
    if (!ok) failures.push(`${key}: native ${a}, Pyodide ${b}`);
  }
  for (const key of Object.keys(native.close)) {
    const a = native.close[key], b = wasm.close[key];
    const rel = Math.abs(a - b) / Math.max(Math.abs(a), Math.abs(b));
    const ok = Number.isFinite(a) && Number.isFinite(b) && a !== 0 && rel <= RTOL;
    rows.push([key, a, b, `rel ${rel.toExponential(2)}${ok ? "" : ` > ${RTOL}`}`]);
    if (!ok) failures.push(`${key}: native ${a}, Pyodide ${b}, relative difference ${rel.toExponential(3)} > ${RTOL}`);
  }
  const missing = [...Object.keys(wasm.exact), ...Object.keys(wasm.close)]
    .filter((key) => !(key in native.exact) && !(key in native.close));
  if (missing.length) failures.push(`only in the Pyodide output: ${missing.join(", ")}`);
  for (const row of rows) console.log(`  ${row[0].padEnd(24)} ${String(row[1]).slice(0, 24).padEnd(24)} ${String(row[2]).slice(0, 24).padEnd(24)} ${row[3]}`);
  return failures;
}

async function main() {
  const python = option("--python", process.env.PYTHON || "python");
  const cacheDir = resolve(option("--cache", join(HERE, ".cache")));
  mkdirSync(cacheDir, { recursive: true });
  const t0 = performance.now();
  const seconds = (since) => ((performance.now() - since) / 1000).toFixed(1);

  const require = createRequire(import.meta.url);
  const pyodideDir = dirname(require.resolve("pyodide/package.json"));
  const { version } = JSON.parse(readFileSync(join(pyodideDir, "package.json"), "utf8"));
  const lock = JSON.parse(readFileSync(join(pyodideDir, "pyodide-lock.json"), "utf8"));
  const pins = JSON.parse(readFileSync(join(HERE, "pins.json"), "utf8"));
  console.log(`Pyodide ${version}: Python ${lock.info.python}, ${lock.info.platform}, ${lock.info.arch}`);

  let t = performance.now();
  let fetched = 0;
  for (const name of closure(lock, PYODIDE_PACKAGES)) {
    const { file_name: fileName, sha256: digest } = lock.packages[name];
    const got = await cached(cacheDir, fileName, `https://cdn.jsdelivr.net/pyodide/v${version}/full/${fileName}`, digest);
    fetched += got.fetched;
    console.log(`  ${name} ${lock.packages[name].version}: ${fileName} (${got.bytes.length} bytes, ${got.fetched ? "fetched" : "cached"})`);
  }
  const compat = pins["array-api-compat"];
  const compatWheel = await cached(cacheDir, compat.url.split("/").pop(), compat.url, compat.sha256);
  fetched += compatWheel.fetched;
  console.log(`  array-api-compat ${compat.version}: ${compatWheel.bytes.length} bytes, ${compatWheel.fetched ? "fetched" : "cached"}`);
  console.log(`packages: ${fetched} fetched, ${seconds(t)} s`);

  t = performance.now();
  const { loadPyodide } = await import("pyodide");
  const pyodide = await loadPyodide({ packageCacheDir: cacheDir });
  await pyodide.loadPackage(PYODIDE_PACKAGES, { messageCallback: () => {} });
  const sitePackages = pyodide.runPython("import site; site.getsitepackages()[0]");
  pyodide.unpackArchive(new Uint8Array(compatWheel.bytes), "wheel", { extractDir: sitePackages });
  let files = 0;
  for (const [name, path] of Object.entries(SOURCES)) files += copyTree(pyodide.FS, join(ROOT, path), `/openphysics/${name}`);
  pyodide.FS.writeFile("/openphysics/smoke_case.py", readFileSync(join(HERE, "smoke_case.py")));
  console.log(`runtime: loaded, ${files} source files copied, ${seconds(t)} s`);

  t = performance.now();
  const wasm = JSON.parse(await pyodide.runPythonAsync(`
import json, sys
sys.path.insert(0, "/openphysics")
import smoke_case
json.dumps(smoke_case.run())
`));
  console.log(`case under Pyodide: ${seconds(t)} s  ${JSON.stringify(wasm.runtime)}`);

  t = performance.now();
  const child = spawnSync(python, [join(HERE, "smoke_case.py")], {
    cwd: ROOT, encoding: "utf8",
    env: { ...process.env, PYTHONPATH: Object.values(SOURCES).map((p) => resolve(ROOT, p, "..")).join(process.platform === "win32" ? ";" : ":"), PYTHONDONTWRITEBYTECODE: "1" },
  });
  if (child.error || child.status !== 0) {
    throw new Error(`native run failed (${python}): ${child.error ? child.error.message : child.stderr}`);
  }
  const native = JSON.parse(child.stdout);
  console.log(`case under native Python: ${seconds(t)} s  ${JSON.stringify(native.runtime)}`);

  const failures = [];
  // The point of the check: the runtime under test has a 32-bit index type.
  if (wasm.runtime.intp_bits !== 32) failures.push(`Pyodide intp is ${wasm.runtime.intp_bits}-bit, expected 32`);
  if (native.exact.segments_split < 1) failures.push("the case split no segment: it no longer exercises refinement");
  console.log(`  ${"quantity".padEnd(24)} ${"native".padEnd(24)} ${"Pyodide".padEnd(24)}`);
  failures.push(...compare(native, wasm));
  console.log(`node digests: native ${native.info.nodes_sha256.slice(0, 16)}, Pyodide ${wasm.info.nodes_sha256.slice(0, 16)} (not compared)`);
  console.log(`total ${seconds(t0)} s`);
  if (failures.length) {
    console.error(`FAILED:\n  ${failures.join("\n  ")}`);
    process.exit(1);
  }
  console.log("passed");
}

main().catch((error) => {
  console.error(error && error.stack ? error.stack : String(error));
  if (error && error.type) console.error(`Python exception type: ${error.type}`);
  process.exit(1);
});
