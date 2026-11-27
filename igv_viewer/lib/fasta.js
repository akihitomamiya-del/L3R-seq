// FASTA file sanitization and FAI index generation.
const fs = require("fs");
const path = require("path");
const { FASTA_WRAP_WIDTH } = require("../config");
const { statSafe } = require("./helpers");

// Sanitize a FASTA file: strip \r, ensure trailing newline, wrap long
// sequence lines, and regenerate the .fai index if stale.
function sanitizeFasta(fastaPath) {
  const stat = statSafe(fastaPath);
  if (stat && stat.size > 10 * 1024 * 1024) return;

  let data;
  try { data = fs.readFileSync(fastaPath); } catch { return; }

  let dirty = false;

  if (data.includes(0x0d)) {
    data = Buffer.from(data.toString("binary").replace(/\r/g, ""), "binary");
    dirty = true;
  }

  if (data.length > 0 && data[data.length - 1] !== 0x0a) {
    data = Buffer.concat([data, Buffer.from("\n")]);
    dirty = true;
  }

  const lines = data.toString().split("\n");
  let rewrapped = false;
  const out = [];
  for (const line of lines) {
    if (line.startsWith(">") || line.length <= FASTA_WRAP_WIDTH) {
      out.push(line);
    } else {
      for (let i = 0; i < line.length; i += FASTA_WRAP_WIDTH) {
        out.push(line.slice(i, i + FASTA_WRAP_WIDTH));
      }
      rewrapped = true;
    }
  }
  if (rewrapped) {
    data = Buffer.from(out.join("\n"));
    dirty = true;
  }

  if (dirty) {
    try {
      fs.writeFileSync(fastaPath, data);
    } catch (e) {
      // Read-only references folder: leave the file, do not stop the server.
      console.warn(`  [warn] cannot rewrite ${path.basename(fastaPath)}: ${e.message}`);
      return;
    }
    console.log(`  Fixed FASTA: ${path.basename(fastaPath)}`);
  }

  const faiPath = fastaPath + ".fai";
  let needFai = !fs.existsSync(faiPath);
  if (!needFai) {
    const faStat = statSafe(fastaPath);
    const faiStat = statSafe(faiPath);
    if (faStat && faiStat && faStat.mtimeMs > faiStat.mtimeMs) needFai = true;
  }
  if (needFai || dirty) {
    const text = data.toString();
    const faiLines = [];
    let seqName = null, seqLen = 0, offset = 0, lineBases = 0, lineWidth = 0;
    let firstSeqLine = true;
    // `pos` is the byte offset of the current line. (The offset of a sequence
    // used to be looked up with text.indexOf(headerLine), which finds the
    // FIRST line starting with that text and counts characters, not bytes:
    // ">nad5" after ">nad5a", or a non-ASCII header, gave a wrong index.)
    let pos = 0;
    for (const line of text.split("\n")) {
      const lineBytes = Buffer.byteLength(line) + 1;
      if (line.startsWith(">")) {
        if (seqName) faiLines.push(`${seqName}\t${seqLen}\t${offset}\t${lineBases}\t${lineWidth}`);
        seqName = line.slice(1).split(/\s/)[0];
        seqLen = 0; firstSeqLine = true;
        offset = pos + lineBytes;
      } else if (seqName && line.length > 0) {
        seqLen += line.length;
        if (firstSeqLine) { lineBases = line.length; lineWidth = line.length + 1; firstSeqLine = false; }
      }
      pos += lineBytes;
    }
    if (seqName) faiLines.push(`${seqName}\t${seqLen}\t${offset}\t${lineBases}\t${lineWidth}`);
    try {
      fs.writeFileSync(faiPath, faiLines.join("\n") + "\n");
    } catch (e) {
      console.warn(`  [warn] cannot write ${path.basename(faiPath)}: ${e.message}`);
      return;
    }
    console.log(`  Rebuilt FAI:  ${path.basename(faiPath)}`);
  }
}

module.exports = { sanitizeFasta };
