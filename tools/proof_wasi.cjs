// Run the 32-bit Rust test binary with Node's built-in WASI preview 1.
const { readFileSync } = require("node:fs");
const { WASI } = require("node:wasi");

const wasi = new WASI({ version: "preview1", args: process.argv.slice(2) });
const binary = new WebAssembly.Module(readFileSync(process.argv[2]));
const instance = new WebAssembly.Instance(binary, { wasi_snapshot_preview1: wasi.wasiImport });
process.exitCode = wasi.start(instance);
