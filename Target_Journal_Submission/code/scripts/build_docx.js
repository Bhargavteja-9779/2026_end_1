// Build the journal submission DOCX from the markdown manuscript.
//
// Reads manuscript/manuscript_submission.md and writes submission/Final_Manuscript.docx.
// The markdown subset used by the manuscript is: ATX headings, paragraphs, pipe tables,
// "- " bullets, "---" rules, $$ display math $$, and inline **bold**, *italic*, `code`
// and $inline math$.
//
// Formatting follows ordinary manuscript-submission convention — US Letter, 12 pt serif,
// double-spaced body, continuous line numbers — because this journal's own requirements
// could not be read (its guidelines return HTTP 403 to automated requests). That is
// recorded in the submission checklist; a human must confirm the house style.

const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType,
  Table, TableRow, TableCell, WidthType, ShadingType, BorderStyle,
  LineNumberRestartFormat, convertInchesToTwip,
} = require("docx");

const PKG = path.resolve(__dirname, "..", "..");
// Usage: node build_docx.js [input.md] [output.docx] [--no-line-numbers]
// Defaults build the manuscript; the cover letter passes its own paths and drops the
// line numbers, which belong on a manuscript and not on a letter.
const argv = process.argv.slice(2).filter((a) => !a.startsWith("--"));
const NO_LINES = process.argv.includes("--no-line-numbers");
const SRC = argv[0] ? path.resolve(argv[0]) : path.join(PKG, "manuscript", "manuscript_submission.md");
const OUT = argv[1] ? path.resolve(argv[1]) : path.join(PKG, "submission", "Final_Manuscript.docx");
const LINE = NO_LINES ? 276 : 480;   // letters single-spaced, manuscripts double

const SERIF = "Times New Roman";
const PAGE_W = 12240, PAGE_H = 15840;           // US Letter in DXA
const TEXT_W = PAGE_W - 2 * convertInchesToTwip(1);


// Translate the small, closed set of LaTeX used in this manuscript into Unicode.
// Rendering the raw source as italic text leaves "K \in \{3,4,5,6,9\}" on the page,
// which is worse than no maths at all. The 21 commands below are the complete set the
// manuscript uses (enumerated from the source, not guessed); anything else is passed
// through unchanged and would be visible for a human to catch.
const SUP = { "0":"\u2070","1":"\u00b9","2":"\u00b2","3":"\u00b3","4":"\u2074",
              "5":"\u2075","6":"\u2076","7":"\u2077","8":"\u2078","9":"\u2079",
              "+":"\u207a","-":"\u207b","n":"\u207f","i":"\u2071" };
const SUB = { "0":"\u2080","1":"\u2081","2":"\u2082","3":"\u2083","4":"\u2084",
              "5":"\u2085","6":"\u2086","7":"\u2087","8":"\u2088","9":"\u2089",
              "+":"\u208a","-":"\u208b","a":"\u2090","e":"\u2091","o":"\u2092",
              "x":"\u2093","j":"\u2c7c","k":"\u2096","n":"\u2099" };
// Only genuine Unicode subscripts belong above. Four entries here were wrong and
// corrupted the maths silently: "g" mapped to U+1D67, which is subscript *gamma*, so
// the per-cohort variance s_g printed as s-gamma; "d" mapped to U+1D48, which is a
// SUPERscript d; and "A" and "B" mapped to themselves, rendering full size as if they
// were not subscripts at all. Anything absent now falls through to a real Word
// subscript run in mathRuns(), which is correct for every character.
const SYM = {
  "\\tau":"\u03c4", "\\theta":"\u03b8", "\\mu":"\u03bc", "\\alpha":"\u03b1",
  "\\Delta":"\u0394", "\\in":"\u2208", "\\ge":"\u2265", "\\le":"\u2264",
  "\\lesssim":"\u2272", "\\sim":"~", "\\pm":"\u00b1", "\\cdot":"\u00b7",
  "\\times":"\u00d7", "\\sum":"\u2211", "\\dots":"\u2026", "\\approx":"\u2248",
  "\\log":"log", "\\sqrt":"\u221a",
  // Greek letters the manuscript uses or could use. A missing entry leaves the raw
  // command on the page, which is why check_rendered_docx.py scans for "\\word".
  "\\Phi":"\u03a6", "\\Sigma":"\u03a3", "\\Omega":"\u03a9", "\\Lambda":"\u039b",
  "\\Gamma":"\u0393", "\\Theta":"\u0398", "\\beta":"\u03b2", "\\sigma":"\u03c3",
  "\\epsilon":"\u03b5", "\\rho":"\u03c1", "\\nu":"\u03bd", "\\lambda":"\u03bb",
  "\\gamma":"\u03b3", "\\delta":"\u03b4", "\\pi":"\u03c0", "\\phi":"\u03c6",
  "\\ell":"\u2113", "\\neq":"\u2260", "\\to":"\u2192", "\\infty":"\u221e", "\\propto":"\u221d",
};

function tex2uni(src) {
  let t = src;
  t = t.replace(/\\(?:operatorname|mathrm|text)\s*\{([^{}]*)\}/g, "$1");
  t = t.replace(/\\frac\s*\{([^{}]*)\}\s*\{([^{}]*)\}/g, "($1)/($2)");
  // \sqrt{x} must become a radical with its argument bracketed. Letting the SYM sweep
  // turn \sqrt into the glyph on its own left the braces behind, so the paper's central
  // formula rendered as "s\u221a{1 + 1/K}".
  t = t.replace(/\\sqrt\s*\{([^{}]*)\}/g, "\u221a($1)");
  t = t.replace(/\\hat\s*\{?(\\?[A-Za-z]+)\}?/g, (m, g) => (SYM[g] || g) + "\u0302");
  t = t.replace(/\\bar\s*\{?(\\?[A-Za-z]+)\}?/g, (m, g) => (SYM[g] || g) + "\u0304");
  for (const [k, v] of Object.entries(SYM)) t = t.split(k.replace(/\\\\/g, "\\")).join(v);
  // super/subscripts, braced first then single characters
  const map = (txt, tbl) => [...txt].every((c) => tbl[c]) ? [...txt].map((c) => tbl[c]).join("") : null;
  // Scripts are NOT flattened to Unicode here. Unicode has no subscript for an uppercase
  // letter, so "_K" used to survive as a literal underscore and "t_{K-1,1-\u03b1/2}" as
  // "t_(K-1,1-\u03b1/2)" - LaTeX leaking into the rendered page. mathRuns() below emits
  // real Word subscript/superscript runs instead, which Unicode cannot express.
  t = t.replace(/\\([{}])/g, "$1").replace(/\\,|\\;|\\!/g, " ").replace(/\\\\/g, " ");
  return t.replace(/\s+/g, " ").trim();
}

// Turn a maths fragment into runs, with scripts as real Word sub/superscript runs.
// `map` to Unicode is still tried first for a single digit, because "s\u00b2" reads better
// inline than a formatted run; anything else becomes a formatted run.
function mathRuns(src, base, mk) {
  const t = tex2uni(src);
  const out = [];
  const re = /([_^])(?:\{([^{}]*)\}|(.))/g;
  let last = 0, m;
  while ((m = re.exec(t)) !== null) {
    const lead = t.slice(last, m.index);
    if (lead) out.push(mk(lead, { italics: true }));
    const body = m[2] !== undefined ? m[2] : m[3];
    const tbl = m[1] === "^" ? SUP : SUB;
    const uni = [...body].every((c) => tbl[c]) ? [...body].map((c) => tbl[c]).join("") : null;
    if (uni && body.length === 1) out.push(mk(uni, { italics: true }));
    else out.push(mk(body, { italics: true, [m[1] === "^" ? "superScript" : "subScript"]: true }));
    last = m.index + m[0].length;
  }
  const tail = t.slice(last);
  if (tail) out.push(mk(tail, { italics: true }));
  return out;
}

// ---------------------------------------------------------------- inline runs
// Splits a line into runs, honouring **bold**, *italic*, `code` and $math$.
// Math is rendered as italic serif text rather than OMML: the manuscript's maths is
// simple (symbols and one fraction), and a wrong OMML tree renders worse in Word than
// clean italic text does.
function runs(text, base = {}) {
  const out = [];
  const re = /(\*\*[^*]+\*\*|\*[^*\n]+\*|`[^`]+`|\$\$?[^$]+\$\$?)/g;
  let last = 0, m;
  const mkRun = (t, opts) => new TextRun({ text: t, font: SERIF, size: 24, ...base, ...opts });
  const push = (t, opts) => { if (t) out.push(mkRun(t, opts)); };
  while ((m = re.exec(text)) !== null) {
    push(text.slice(last, m.index), {});
    const tok = m[0];
    // Emphasis can wrap maths ("**Naive $t$ prediction interval**"). Matching the bold
    // span first would otherwise emit the "$t$" literally, so recurse into it.
    if (tok.startsWith("**")) out.push(...runs(tok.slice(2, -2), { ...base, bold: true }));
    else if (tok.startsWith("`")) push(tok.slice(1, -1), { font: "Consolas", size: 20 });
    else if (tok.startsWith("$$")) out.push(...mathRuns(tok.slice(2, -2), base, mkRun));
    else if (tok.startsWith("$")) out.push(...mathRuns(tok.slice(1, -1), base, mkRun));
    else out.push(...runs(tok.slice(1, -1), { ...base, italics: true }));
    last = m.index + tok.length;
  }
  push(text.slice(last), {});
  return out.length ? out : [new TextRun({ text: "", font: SERIF, size: 24 })];
}

// Strip markdown emphasis for places that take plain strings (table cells keep bold).
const clean = (s) => s.replace(/\*\*/g, "").replace(/`/g, "").replace(/\$/g, "");

// ------------------------------------------------------------------- tables
function buildTable(rows) {
  const cells = rows.map((r) =>
    r.replace(/^\||\|$/g, "").split("|").map((c) => c.trim()));
  const ncol = Math.max(...cells.map((r) => r.length));
  const colW = Math.floor(TEXT_W / ncol);
  const widths = Array(ncol).fill(colW);

  const body = cells.filter((r) => !r.every((c) => /^:?-{2,}:?$/.test(c) || c === ""));
  return new Table({
    columnWidths: widths,
    width: { size: colW * ncol, type: WidthType.DXA },
    rows: body.map((r, i) => new TableRow({
      tableHeader: i === 0,
      children: Array.from({ length: ncol }, (_, j) => new TableCell({
        width: { size: colW, type: WidthType.DXA },
        shading: i === 0 ? { type: ShadingType.CLEAR, fill: "EFEFEF" } : undefined,
        margins: { top: 60, bottom: 60, left: 100, right: 100 },
        children: [new Paragraph({
          spacing: { line: 240, before: 20, after: 20 },
          children: runs(r[j] || "", i === 0 ? { bold: true } : {}),
        })],
      })),
    })),
  });
}

// -------------------------------------------------------------------- parse
const lines = fs.readFileSync(SRC, "utf8").split("\n");
const children = [];
let i = 0;

const para = (text, opts = {}) => new Paragraph({
  spacing: { line: LINE, after: NO_LINES ? 180 : 120 },
  alignment: AlignmentType.LEFT,
  children: runs(text),
  ...opts,
});

while (i < lines.length) {
  const ln = lines[i];

  if (ln.trim() === "" ) { i++; continue; }

  if (ln.trim() === "---") {                            // horizontal rule
    children.push(new Paragraph({
      spacing: { before: 120, after: 120 },
      border: { bottom: { style: BorderStyle.SINGLE, size: 6, color: "999999", space: 1 } },
      children: [new TextRun("")],
    }));
    i++; continue;
  }

  if (ln.startsWith("|")) {                             // pipe table
    const block = [];
    while (i < lines.length && lines[i].startsWith("|")) block.push(lines[i++]);
    children.push(buildTable(block));
    children.push(new Paragraph({ spacing: { after: 160 }, children: [new TextRun("")] }));
    continue;
  }

  const h = ln.match(/^(#{1,3})\s+(.*)$/);
  if (h) {
    const level = h[1].length;
    const txt = clean(h[2]);
    children.push(new Paragraph({
      heading: level === 1 ? HeadingLevel.TITLE
             : level === 2 ? HeadingLevel.HEADING_1 : HeadingLevel.HEADING_2,
      spacing: { before: level === 1 ? 0 : 280, after: 140, line: 276 },
      keepNext: true,
      alignment: level === 1 ? AlignmentType.CENTER : AlignmentType.LEFT,
      children: [new TextRun({
        text: txt, font: SERIF, bold: true,
        size: level === 1 ? 32 : level === 2 ? 26 : 24,
        italics: level === 3,
      })],
    }));
    i++; continue;
  }

  if (ln.startsWith("- ")) {                            // bullet list
    while (i < lines.length && lines[i].startsWith("- ")) {
      let t = lines[i].slice(2);
      while (i + 1 < lines.length && /^\s{2,}\S/.test(lines[i + 1])) t += " " + lines[++i].trim();
      children.push(new Paragraph({
        numbering: { reference: "bullets", level: 0 },
        spacing: { line: 360, after: 80 },
        children: runs(t),
      }));
      i++;
    }
    continue;
  }

  if (ln.trim().startsWith("$$")) {                     // display math
    // A one-line "$$ ... $$" closes on the same line. Treating it as the OPENING of a
    // multi-line block swallows every following paragraph up to the next display
    // equation and renders it as one centred italic blob - which is what happened, and
    // which the schema validator and a word count both pass happily. Hence this check.
    const t = ln.trim();
    const block = [];
    if (t.length > 4 && t.endsWith("$$")) {
      block.push(t.slice(2, -2));
      i++;
    } else {
      block.push(lines[i++].trim().replace(/^\$\$/, ""));
      while (i < lines.length && !lines[i].includes("$$")) block.push(lines[i++].trim());
      if (i < lines.length) block.push(lines[i++].replace(/\$\$/, "").trim());
    }
    children.push(new Paragraph({
      alignment: AlignmentType.CENTER,
      spacing: { before: 160, after: 160, line: 276 },
      // Display maths takes the same run-splitter as inline maths. Calling tex2uni
      // directly here was the reason the centred equations kept their LaTeX braces
      // while the inline maths beside them rendered correctly.
      children: mathRuns(block.join(" "), {},
        (t, opts) => new TextRun({ text: t, font: SERIF, size: 24, ...opts })),
    }));
    continue;
  }

  // paragraph: join wrapped lines
  let buf = ln;
  while (i + 1 < lines.length && lines[i + 1].trim() !== ""
         && !/^[#|-]/.test(lines[i + 1]) && lines[i + 1].trim() !== "---"
         && !lines[i + 1].trim().startsWith("$$")) {
    buf += " " + lines[++i].trim();
  }
  children.push(para(buf));
  i++;
}

// ------------------------------------------------------------------ document
const doc = new Document({
  creator: "Author manuscript",
  title: "What does leave-one-cohort-out cross-validation estimate?",
  styles: {
    default: {
      document: { run: { font: SERIF, size: 24 } },
      title: { run: { font: SERIF, size: 32, bold: true },
               paragraph: { spacing: { before: 0, after: 200 }, keepNext: true } },
      heading1: { run: { font: SERIF, size: 26, bold: true },
                  paragraph: { spacing: { before: 280, after: 140 }, keepNext: true } },
      heading2: { run: { font: SERIF, size: 24, bold: true, italics: true },
                  paragraph: { spacing: { before: 240, after: 120 }, keepNext: true } },
    },
  },
  numbering: {
    config: [{
      reference: "bullets",
      levels: [{ level: 0, format: "bullet", text: "\u2022",
                 alignment: AlignmentType.LEFT,
                 style: { paragraph: { indent: { left: 440, hanging: 220 } } } }],
    }],
  },
  sections: [{
    properties: {
      page: { size: { width: PAGE_W, height: PAGE_H },
              margin: { top: convertInchesToTwip(1), bottom: convertInchesToTwip(1),
                        left: convertInchesToTwip(1), right: convertInchesToTwip(1) } },
      // Continuous line numbers: referees ask for them and most journals require them.
      ...(NO_LINES ? {} : { lineNumbers: { countBy: 1, restart: LineNumberRestartFormat.CONTINUOUS, distance: 360 } }),
    },
    children,
  }],
});

fs.mkdirSync(path.dirname(OUT), { recursive: true });
Packer.toBuffer(doc).then((b) => {
  fs.writeFileSync(OUT, b);
  console.log("wrote", OUT, (b.length / 1024).toFixed(1), "KB");
});
