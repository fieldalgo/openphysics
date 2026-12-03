# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests of tools/studio_browser/download_wait.mjs, the read of a file the browser downloads.

On macOS a session download was read the moment its name appeared in the downloads folder and
failed with "Unexpected end of JSON input" (2026-12-03). readSettled returns a file only once its
size and modification time are the same at two polls 100 ms apart and its content is complete
(JSON that parses, a PNG ending in IEND); until its deadline it waits, and then it throws. Each test
runs node on a small driver that writes a file in pieces while the reader polls it:

(a) a JSON file of about 200 kB written in 8 pieces 150 ms apart, each cut inside a string, is read
    whole, and not before its last piece;
(b) the same writer read at the first poll that finds the file, as the workspace check did, fails as
    on macOS: the test reproduces the race;
(c) a file that stops while incomplete (JSON cut short, a PNG without IEND) makes the reader throw at
    its deadline, naming the path;
(d) a complete file is read at the second poll;
(e) a file whose every prefix is valid JSON (digits written 40 ms apart) is read whole: parsing alone
    would accept a prefix, so this needs the stability check.
"""

import json
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HELPER = ROOT / "tools" / "studio_browser" / "download_wait.mjs"

DRIVER = r"""
import {appendFile, readFile, stat, writeFile} from 'node:fs/promises';
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';
const [helper, folder, scenario] = process.argv.slice(2);
const {readSettled} = await import(pathToFileURL(helper).href);
const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));
const path = join(folder, 'download.json');
const result = {};
// write `text` in `pieces` parts `gap` ms apart; resolves with the time of the last write
const writeInPieces = async (file, text, pieces, gap) => {
  const size = Math.ceil(text.length / pieces);
  for (let k = 0; k < pieces; k++) {
    if (k) await sleep(gap);
    await (k ? appendFile : writeFile)(file, text.slice(k * size, (k + 1) * size));
  }
  return Date.now();
};
const big = JSON.stringify({version: 17, runs: Array.from({length: 400}, (_, i) => ({job: 'job-' + i, text: 'x'.repeat(480)}))});
if (scenario === 'pieces') {
  const written = writeInPieces(path, big, 8, 150);
  await sleep(20);
  const text = await readSettled(path, {kind: 'json', deadline: Date.now() + 10000});
  const read = Date.now(), last = await written;
  result.equal = text === big; result.bytes = text.length; result.afterLast = read >= last;
  result.cutInsideString = [1, 2, 3, 4, 5, 6, 7].every(k => { try { JSON.parse(big.slice(0, k * Math.ceil(big.length / 8))); return false; } catch { return true; } });
} else if (scenario === 'old') {
  const written = writeInPieces(path, big, 8, 150);
  let found = false;
  for (let i = 0; i < 100 && !found; i++) { try { await stat(path); found = true; } catch { await sleep(10); } }
  try { JSON.parse(await readFile(path, 'utf8')); result.error = null; } catch (error) { result.error = error.message; }
  await written;
} else if (scenario === 'stopped') {
  await writeFile(path, big.slice(0, 1000));
  const png = join(folder, 'field.png');
  await writeFile(png, Buffer.concat([Buffer.from([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]), Buffer.alloc(64)]));
  for (const [file, kind] of [[path, 'json'], [png, 'png']]) {
    const start = Date.now();
    try { await readSettled(file, {kind, deadline: start + 500}); result[kind] = {returned: true}; }
    catch (error) { result[kind] = {returned: false, message: error.message, ms: Date.now() - start}; }
  }
} else if (scenario === 'complete') {
  await writeFile(path, big);
  const start = Date.now();
  const text = await readSettled(path, {kind: 'json', deadline: start + 10000});
  result.equal = text === big; result.ms = Date.now() - start;
} else if (scenario === 'prefixes') {
  const digits = '12345678901234567890';
  const written = writeInPieces(path, digits, digits.length, 40);
  await sleep(10);
  result.text = await readSettled(path, {kind: 'json', deadline: Date.now() + 10000});
  result.expected = digits; await written;
}
console.log(JSON.stringify(result));
"""


def run(tmp_path, scenario):
    node = shutil.which("node")
    assert node, "node is needed to run the download wait checks"
    driver = tmp_path / "driver.mjs"
    driver.write_text(DRIVER, encoding="utf-8")
    folder = tmp_path / "downloads"
    folder.mkdir()
    done = subprocess.run([node, str(driver), str(HELPER), str(folder), scenario],
                          capture_output=True, text=True, encoding="utf-8", timeout=60)
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout.strip().splitlines()[-1])


def test_a_file_written_in_pieces_is_read_whole_after_its_last_piece(tmp_path):
    result = run(tmp_path, "pieces")
    assert result["cutInsideString"] is True
    assert result == {"equal": True, "bytes": result["bytes"], "afterLast": True, "cutInsideString": True}
    assert result["bytes"] > 150_000


def test_reading_at_the_first_listing_fails_as_on_macos(tmp_path):
    result = run(tmp_path, "old")
    assert result["error"] is not None and "JSON" in result["error"], result


def test_a_file_that_stops_incomplete_is_refused_at_the_deadline(tmp_path):
    result = run(tmp_path, "stopped")
    for kind, name in (("json", "download.json"), ("png", "field.png")):
        assert result[kind]["returned"] is False, (kind, result)
        assert "download not complete by the deadline" in result[kind]["message"], result[kind]
        assert name in result[kind]["message"] and "last size" in result[kind]["message"], result[kind]
        assert 500 <= result[kind]["ms"] < 3000, result[kind]


def test_a_complete_file_is_read_at_the_second_poll(tmp_path):
    result = run(tmp_path, "complete")
    assert result["equal"] is True
    assert 100 <= result["ms"] < 1000, result


def test_a_file_whose_prefixes_parse_is_read_whole(tmp_path):
    result = run(tmp_path, "prefixes")
    assert result["text"] == result["expected"], result
