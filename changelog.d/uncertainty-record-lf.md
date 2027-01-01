# Fixed

## English

- `simcase`: **an uncertainty study writes the same `uncertainty.json` and `samples.jsonl` bytes on Windows.** Both were written in text mode, so Windows turned every line ending into CRLF: the record no longer matched the stored one byte for byte. They are now written with LF line endings on every platform.

## 한국어

- `simcase`: **불확도 연구가 Windows에서도 같은 바이트의 `uncertainty.json`과 `samples.jsonl`을 씁니다.** 둘 다 텍스트 모드로 써서 Windows가 줄 끝을 모두 CRLF로 바꾸었고, 기록이 저장된 것과 바이트까지 같지 않았습니다. 이제 어느 플랫폼에서나 LF 줄 끝으로 씁니다.
