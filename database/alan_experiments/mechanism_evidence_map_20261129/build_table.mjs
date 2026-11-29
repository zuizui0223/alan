import fs from "node:fs/promises";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { strict as assert } from "node:assert";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const workspace = path.dirname(fileURLToPath(import.meta.url));
const input = process.argv[2] ?? path.join(workspace, "table_content.json");
const outputDirectory = process.argv[3] ?? path.resolve("output");
const qaDirectory = process.argv[4] ?? path.join(process.cwd(), "table-qa");
const { rows, sources, notes } = JSON.parse(await fs.readFile(input, "utf8"));
assert(rows?.length && sources?.length && notes?.length, "Expected evidence, sources and notes.");
const sourcesById = new Map(sources.map(source => [source.id, source]));
assert.equal(sourcesById.size, sources.length, "Duplicate source identifiers.");
assert.equal(new Set(rows.map(row => row.id)).size, rows.length, "Duplicate row identifiers.");
for (const row of rows) {
  assert(Array.isArray(row.refs), `Missing source list for ${row.id}.`);
  row.refs.forEach(ref => assert(sourcesById.has(ref), `Unknown source ${ref} in ${row.id}.`));
}

await fs.mkdir(outputDirectory, { recursive: true });
await fs.mkdir(qaDirectory, { recursive: true });
const font = "Noto Sans CJK JP";
const ink = "#182B3B";
const navy = "#22394B";
const slate = "#4E6477";
const rule = "#D8E0E5";
const blue = "#15557C";
const workbook = Workbook.create();
const map = workbook.worksheets.add("表3　証拠マップ");
const guide = workbook.worksheets.add("判定基準と注記");
const references = workbook.worksheets.add("出典");
map.tabColor = navy;
guide.tabColor = "#AB814A";
references.tabColor = "#668091";
const dataRow = 5;
const headerRow = dataRow - 1;

function lineCount(text, width, fontPixels = 14) {
  // Wide glyphs and long digit/Latin strings wrap differently in Japanese Excel.
  const usableWidth = width - 14;
  return String(text ?? "").split("\n").reduce((total, paragraph) => {
    let count = 1;
    let space = 0;
    for (const char of paragraph) {
      const wide = /[\p{Script=Han}\p{Script=Hiragana}\p{Script=Katakana}\u3000-\u303f\uff00-\uffef]/u.test(char);
      const advance = wide ? fontPixels : /[W@%]/u.test(char) ? 0.87 * fontPixels : 0.59 * fontPixels;
      if (space && space + advance > usableWidth) {
        count += 1;
        space = 0;
      }
      space += advance;
    }
    return total + count;
  }, 0);
}

function paintHeading(sheet, title, context, count) {
  const heading = sheet.getRangeByIndexes(1, 0, 1, count);
  heading.merge();
  heading.values = [[title]];
  heading.format.font = { name: font, size: 15, bold: true, color: navy };
  heading.format.verticalAlignment = "center";
  heading.format.rowHeightPx = 38;
  const sub = sheet.getRangeByIndexes(2, 0, 1, count);
  sub.merge();
  sub.values = [[context]];
  sub.format.font = { name: font, size: 10, color: slate };
  sub.format.verticalAlignment = "center";
  sub.format.rowHeightPx = 27;
  sub.format.borders = { top: { color: "#7392A2", style: "thin" } };
}

function writeSheet(sheet, title, sub, headers, values, widths, name, frozenColumns) {
  const last = headerRow + values.length;
  const cols = headers.length;
  assert.equal(cols, widths.length);
  sheet.showGridLines = false;
  const area = sheet.getRangeByIndexes(0, 0, last, cols);
  area.format.font = { name: font, size: 10, color: ink };
  area.format.verticalAlignment = "center";
  sheet.getRange("A1").format.rowHeightPx = 10;
  for (let c = 0; c < cols; c++) {
    sheet.getRangeByIndexes(0, c, last, 1).format.columnWidthPx = widths[c];
  }
  paintHeading(sheet, title, sub, cols);
  const grid = sheet.getRangeByIndexes(headerRow - 1, 0, values.length + 1, cols);
  grid.values = [headers, ...values];
  const table = sheet.tables.add(grid, true, name);
  table.style = "TableStyleLight1";
  table.showFilterButton = true;
  const titleRow = sheet.getRangeByIndexes(headerRow - 1, 0, 1, cols);
  titleRow.format = {
    fill: navy,
    font: { name: font, size: 10, bold: true, color: "#FFFFFF" },
    horizontalAlignment: "center", verticalAlignment: "center", wrapText: true,
  };
  titleRow.format.borders = { insideVertical: { style: "thin", color: "#FFFFFF" } };
  titleRow.format.rowHeightPx = 39;
  const data = sheet.getRangeByIndexes(dataRow - 1, 0, values.length, cols);
  data.format.wrapText = true;
  data.format.verticalAlignment = "center";
  for (const [index, row] of values.entries()) {
    const rowRange = sheet.getRangeByIndexes(dataRow - 1 + index, 0, 1, cols);
    rowRange.format.fill = index % 2 ? "#F3F6F8" : "#FFFFFF";
    rowRange.format.borders = { bottom: { color: rule, style: "thin" } };
    const lines = Math.max(...row.map((text, c) => lineCount(text, widths[c])));
    rowRange.format.rowHeightPx = Math.min(540, Math.max(39, lines * 23 + 17));
  }
  sheet.freezePanes.freezeRows(headerRow);
  if (frozenColumns) sheet.freezePanes.freezeColumns(frozenColumns);
}

const rowHeaders = ["行ID", "経路", "検証した段階", "証拠判定", "系列・独立単位", "推定値と方向", "解釈の制約", "湿潤種の記録率低下との接続", "出典ID"];
const rowValues = rows.map(row => [
  row.id, row.pathway, row.stage, row.grade, row.unit, row.estimate, row.limits, row.wet, row.refs.join("・"),
]);
writeSheet(map, "表3　夜間照明が湿潤な生育地の植物に影響し得る経路",
  "各行は一つの検証段階を示す。判定の定義は「判定基準と注記」、資料の所在は「出典」に記載した。",
  rowHeaders, rowValues, [67, 174, 235, 175, 230, 410, 351, 306, 142], "EvidenceMap", 2);
map.getRange(`A${dataRow}:A${headerRow + rows.length}`).format.font = { name: font, bold: true, size: 10, color: blue };
map.getRange(`I${dataRow}:I${headerRow + rows.length}`).format.font = { name: font, size: 10, color: blue };
const gradeRange = map.getRange(`D${dataRow}:D${headerRow + rows.length}`);
gradeRange.format.font = { name: font, size: 10, bold: true, color: navy };
const gradeStyles = {
  "支持": { fill: "#D5ECE9", text: "#075B66" },
  "示唆": { fill: "#F5E9BF", text: "#725217" },
  "不一致": { fill: "#F6E3E3", text: "#873D44" },
  "空白": { fill: "#E9EEF0", text: "#495761" },
  "対象外": { fill: "#F4F5F5", text: "#697378" },
};
const gradeLabels = [...new Set(rows.map(row => row.grade))];
const quoted = value => `"${String(value).replaceAll('"', '""')}"`;
for (const grade of gradeLabels) {
  const style = gradeStyles[grade] ?? { fill: "#E1EAF1", text: "#2E4C64" };
  gradeRange.conditionalFormats.addCustom(`$D${dataRow}=${quoted(grade)}`, {
    fill: style.fill, font: { bold: true, color: style.text },
  });
}

const guideValues = notes.map(note => [note.label, note.text]);
writeSheet(guide, "判定基準と注記",
  "表3で用いる判定と、異なる研究を比較する際の解釈を示す。",
  ["項目", "定義・解釈"], guideValues, [224, 790], "ReadingGuide", 0);
guide.getRange(`A${dataRow}:A${headerRow + notes.length}`).format.font = { name: font, size: 10, bold: true, color: navy };

const referenceValues = sources.map(source => [source.id, source.label, source.path || "", source.url || ""]);
writeSheet(references, "出典",
  "表3の出典IDに対応する資料と所在を示す。URLから該当資料を開ける。",
  ["出典ID", "資料名", "参照箇所・ファイル", "URL"], referenceValues,
  [93, 307, 525, 600], "EvidenceSources", 1);
references.getRange(`A${dataRow}:A${headerRow + sources.length}`).format.font = { name: font, size: 10, bold: true, color: blue };
references.getRange(`D${dataRow}:D${headerRow + sources.length}`).format.font = { name: font, size: 10, color: blue };
for (const [i, source] of sources.entries()) {
  if (!source.url) continue;
  const location = new URL(source.url);
  assert(["http:", "https:"].includes(location.protocol), `Unexpected protocol for ${source.id}`);
  references.getCell(dataRow - 1 + i, 3).formulas = [[`=HYPERLINK(${quoted(source.url)},${quoted(source.url)})`]];
}

workbook.recalculate();
const expected = [rowValues, guideValues, referenceValues];
for (const [idx, sheet] of [map, guide, references].entries()) {
  const values = expected[idx];
  const actual = sheet.getRangeByIndexes(dataRow - 1, 0, values.length, values[0].length).values;
  assert.deepEqual(actual, values, `Cell values differ from evidence data on ${sheet.name}.`);
  const inspect = await workbook.inspect({ kind: "region", sheetId: sheet.name,
    range: "A4:B6", include: "values,formulas", tableMaxRows: 3, tableMaxCols: 2, maxChars: 600 });
  await fs.writeFile(path.join(qaDirectory, `inspect-${idx}.ndjson`), inspect.ndjson);
}
const errors = await workbook.inspect({ kind: "match", searchTerm: "#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!",
  options: { useRegex: true, maxResults: 50 }, summary: "Excel error scan" });
await fs.writeFile(path.join(qaDirectory, "error-scan.ndjson"), errors.ndjson);
const previews = [
  [map, `A1:I${Math.min(dataRow + 2, headerRow + rows.length)}`, "evidence"],
  [guide, `A1:B${Math.min(dataRow + 4, headerRow + notes.length)}`, "notes"],
  [references, `A1:D${Math.min(dataRow + 2, headerRow + sources.length)}`, "sources"],
];
for (const [sheet, range, name] of previews) {
  const render = await workbook.render({ sheetName: sheet.name, range, scale: 1, format: "png" });
  await fs.writeFile(path.join(qaDirectory, `${name}.png`), new Uint8Array(await render.arrayBuffer()));
}
const destination = path.join(outputDirectory, "ALAN_Table3_evidence.xlsx");
const file = await SpreadsheetFile.exportXlsx(workbook);
const verifiedExport = path.join(qaDirectory, "ALAN_Table3_evidence.xlsx");
await file.save(verifiedExport);
await fs.copyFile(verifiedExport, destination);
console.log(JSON.stringify({ destination, rows: rows.length, sources: sources.length, notes: notes.length, grades: gradeLabels.length }));
