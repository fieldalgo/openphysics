# Added

## English

- CAD worker (stage 8b): **IGES files are read through the pinned kernel.** The new `--iges-list` request lists an IGES file's solids in the form of `--step-list`, with `"format": "iges"`. An import command whose file is IGES reads its solid the same way. The kernel restates manifold solid B-reps (186) and trimmed or bounded surfaces (144, 143) as a STEP exchange, and the worker's STEP path (healing, the closed and valid checks, repair, the cache) reads that unchanged.
  - A solid is named by its 186 directory entry number, and each of its faces by its 510 entry (`<import>/face/<DE>`). A body sewn from surfaces keeps the translation's numbers and is listed with `"naming": "translation"` (a 186 solid with `"naming": "de"`); `names` holds the product names, as in `--step-list`. The kernel restates every IGES file under a root product of its own; the listing leaves it out of `occurrence` and `names`, so a solid in none of the file's products (402, 308) is listed with `[]` for both, as a STEP solid outside every product, and an import puts the root back.
  - Compressed ASCII and Binary files are refused with `CAD_IMPORT` `format` (`{"format": "iges", "form": "compressed"}` or `"binary"`). A model space scale other than 1 (Global field 13, which the kernel does not apply) is refused with `CAD_IMPORT` `units` `{"scale"}`. A transformation matrix (124) that mirrors or scales is refused with `CAD_IMPORT` `placement`, as contract version 16 section 4.2's. Each listed solid gives the unit it was read in (`unit`, from Global fields 14 and 15). Levels are not read.
  - Conic arcs (104) written with form 0 get the form their coefficients give, in the text handed to the kernel only. The kernel reads form 1 alone.
  - Measured on IGES written from NIST CTC-01, CTC-05 and FTC-11 by the kernel's and cadmpeg's IGES writers: volumes and areas agree with the STEP read within 1.3e-12 and 8.2e-8. These are the kernel's measures; the worker's validity check still refuses cadmpeg's CTC-05 file and the kernel writer's CTC-01 file as `invalid`. Without the conic forms, the cadmpeg file of CTC-01 read 125 of its 139 faces.
  - Studio and the document format do not offer IGES yet; contract version 16 section 4.6 decides that.

## 한국어

- CAD 작업기(8b단계): **고정 커널로 IGES 파일을 읽습니다.** 새 `--iges-list` 요청은 IGES 파일의 솔리드를 `--step-list`와 같은 꼴로, `"format": "iges"`를 붙여 나열합니다. 파일이 IGES인 가져오기 명령도 같은 방식으로 솔리드를 읽습니다. 커널은 다양체 솔리드 B-rep(186)과 다듬은·경계 곡면(144, 143)을 STEP 교환으로 다시 쓰고, 작업기의 STEP 경로(치유, 닫힘·유효 검사, 수리, 캐시)가 그것을 그대로 읽습니다.
  - 솔리드는 186 디렉터리 항목 번호로, 그 면은 510 항목 번호로 이름을 짓습니다(`<import>/face/<DE>`). 곡면을 꿰매 만든 바디는 번역의 번호를 쓰고 `"naming": "translation"`으로 나열됩니다(186 솔리드는 `"naming": "de"`). `names`는 `--step-list`처럼 제품 이름을 담습니다. 커널은 모든 IGES 파일을 자기가 만든 루트 제품 아래에 다시 씁니다. 목록은 그 루트를 `occurrence`와 `names`에서 빼므로, 파일의 제품(402, 308) 어디에도 속하지 않은 솔리드는 STEP의 제품 밖 솔리드처럼 두 키 모두 `[]`로 나열되고, 가져오기가 루트를 다시 붙입니다.
  - Compressed ASCII와 Binary 파일은 `CAD_IMPORT` `format`(`{"format": "iges", "form": "compressed"}` 또는 `"binary"`)으로 거부합니다. 모델 공간 축척이 1이 아니면(Global 13번 필드, 커널이 적용하지 않음) `CAD_IMPORT` `units` `{"scale"}`로 거부합니다. 대칭하거나 축척하는 변환 행렬(124)은 계약 버전 16 4.2절처럼 `CAD_IMPORT` `placement`로 거부합니다. 나열된 솔리드마다 읽은 단위를 줍니다(`unit`, Global 14·15번 필드). 레벨은 읽지 않습니다.
  - form 0으로 쓴 원뿔 곡선(104)은 계수가 주는 form으로 바꿉니다. 커널에 넘기는 텍스트에서만 바꾸며, 커널은 form 1만 읽습니다.
  - 커널과 cadmpeg의 IGES 작성기로 NIST CTC-01, CTC-05, FTC-11을 쓴 IGES에서 쟀습니다. 부피와 면적이 STEP 읽기와 1.3e-12, 8.2e-8 안에서 맞습니다. 이는 커널의 측정이며, 작업기의 유효성 검사는 cadmpeg의 CTC-05 파일과 커널 작성기의 CTC-01 파일을 여전히 `invalid`로 거부합니다. 원뿔 곡선 form을 고치지 않으면 CTC-01의 cadmpeg 파일은 139면 중 125면만 읽혔습니다.
  - Studio와 문서 형식은 아직 IGES를 내놓지 않습니다. 계약 버전 16 4.6절이 정합니다.
