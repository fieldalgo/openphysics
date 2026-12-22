# Added

## English

- Studio server: **the file listing route reads IGES files.** `POST /api/model3d/cad/step-list` sends a text whose first line is an IGES Start card (column 73 `S`, `C` or `B`, sequence number 1 in columns 74 to 80) to the CAD worker's `--iges-list` request instead of `--step-list`, and passes the reply's `"format": "iges"` on. The format is decided from the text, not from the file name. This needs a worker with `--iges-list`; the worker refuses the Compressed ASCII and Binary forms itself.

## 한국어

- Studio 서버: **파일 목록 경로가 IGES 파일을 읽습니다.** `POST /api/model3d/cad/step-list`는 첫 줄이 IGES 시작 카드(73열 `S`·`C`·`B`, 74–80열에 순번 1)인 텍스트를 CAD 작업기의 `--step-list` 대신 `--iges-list` 요청으로 보내고, 응답의 `"format": "iges"`를 그대로 넘깁니다. 형식은 파일 이름이 아니라 텍스트로 정합니다. `--iges-list`가 있는 작업기가 필요하며, 압축 ASCII와 바이너리 형식은 작업기가 직접 거절합니다.
