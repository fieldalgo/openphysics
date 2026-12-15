# Studio CAD: 지원 범위와 한도

[English](../../../../../packages/simcase/cad_support.md) | **한국어**

[실험 워크스페이스](workspace.md#치수-스케치-cad-문서) · [CAD 문서 버전 9](cad_document_v9.md) · [제3자 구성 요소](../../third-party.md#소스에서-빌드하는-실행-파일)

Studio CAD가 만들고 푸는 범위와 모든 한도·기본값을 한곳에 모은 페이지입니다. 읽기와 작업기는 이
절이, 메시·연구·실행은 트랙 C의 절이 다룹니다. 각 한도에는 그 한도를 넘는 문서나 실행이 받는
거부 코드를 적었습니다. 규범은 버전 4~12 계약이며, 이 페이지는 계약을 따릅니다.

## 모델 만들기: 읽기와 작업기

작업기(`openphysics-cad-worker`)는 선택 기능이며 소스에서 빌드합니다
([워크스페이스](workspace.md#치수-스케치-cad-문서), [고지](../../third-party.md#소스에서-빌드하는-실행-파일)).
Studio와 작업기는 같은 문서 문법을 읽습니다. 작업기는 SolidCraft v0.55.0으로 문서를 다시 만들고
바디·면과, 메시용 PLC를 돌려줍니다(작업기 프로토콜 8). 실행 사이에 상태를 두지 않으므로 실행마다,
그리고 훑기의 점마다 문서 전체를 다시 만듭니다.

### 기능

| 기능 | 버전 | 받는 것 |
|---|---|---|
| 기본 평면, 작업 평면, 평면 면 위의 스케치(점, 선, 호, 원, 구속) | v4, v5 | 기능보다 먼저 풉니다. 구속이 넘치거나 모자란 스케치는 `CAD_SKETCH_CONSTRAINTS` |
| 돌출, 회전, 구멍, 불리언(`new`, `join`, `cut`, `intersect`) | v5 | 스케치 하나의 닫힌 영역. 구멍은 점만 있는 스케치 |
| 옆면 나누기, 편집을 따라가는 면 참조 | v4, v5 | |
| 문서에 담긴 파일에서 닫힌 솔리드 STEP 가져오기 | v7 | 커널이 읽는 AP203, AP214, AP242(1~4판): 닫히고 유효하게 읽히거나 아래 복구로 유효해지는 솔리드 |
| 모서리 필렛과 모따기, 면 오프셋과 삭제 | v7 | 모서리는 두 면으로 지정 |
| 셸, 직선·원형·거울 패턴, 구배 | v8 | |
| 선과 호로 된 접하는 경로나 나선을 따르는 스윕, 닫힌 단면을 지나는 로프트 | v9 | |

### 문서 크기 한도

| 한도 | 값 | 거부 |
|---|---|---|
| 파일 텍스트를 뺀 문서(압축 JSON) | 131,072바이트 | `CAD_SIZE` |
| 문서에 담는 파일 | 64개, 모두 합쳐 10 MiB 이하 | `CAD_RANGE`, `CAD_SIZE` |
| 명령 | 128개 | `CAD_RANGE` |
| 스케치 하나의 점; 선·호·원(각각); 구속 | 64; 64; 192 | `CAD_RANGE` |
| 작업 평면 | 32개 | `CAD_RANGE` |
| 재료, 바디 설정, 접촉면 | 각 128개 | `CAD_RANGE` |
| 조건·셸·구배 하나의 면; 필렛·모따기 하나의 모서리 | 128; 64 | `CAD_RANGE` |
| 불리언 하나의 도구; 패턴 하나의 기능 | 32; 64 | `CAD_RANGE` |
| 로프트 하나의 단면 | 2~16, 같은 스케치를 두 번 쓰지 않음 | `CAD_SCHEMA` |
| 모든 패턴을 합친 기능 적용 수 | 256 | `CAD_PATTERN` `reason` `limit` |
| ID | `A-Z a-z 0-9 _ - .`로 된 1~64자 | `CAD_SCHEMA` |

### 값

| 값 | 범위 | 거부 |
|---|---|---|
| 길이(치수, 깊이, 지름, 피치) | 문서 단위로 0.00001~1,000,000 mm | `CAD_RANGE` |
| 필렛, 모따기, 오프셋 크기 | 0.001~1000 mm | `CAD_RANGE` |
| 나선 바퀴 수 | 0.1~20 | `CAD_RANGE` |
| 이어지는 스윕 경로 곡선의 접함 | 0.01도 이내 | `CAD_SWEEP` `corner` |

### STEP 파일

- 파일은 실행마다 한 번 읽습니다. 작업기는 파일의 SHA-256을 키로 파일의 솔리드 목록을 캐시
  (`OPENPHYSICS_CAD_STEP_CACHE`, 서버가 정함)에 두어, 솔리드가 많은 파일에서도 고른 솔리드만 다시
  읽습니다. 파일 하나에서 솔리드는 10,000개까지 나열합니다.
- **복구.** 유효성 검사에 실패한 닫힌 솔리드는 거부하기 전에 복구합니다. 먼저 모서리 곡선에서
  0.001 mm 이내로 벗어난 꼭짓점을 그 곡선들이 공유하는 점으로 옮기고, 그다음 커널 복구를 gap
  0.001 mm로 한 번 돌립니다(버전 7 4절). 그래도 유효하지 않으면 `CAD_IMPORT` `invalid`입니다.
- **알려진 열린 항목.** 커널 복구는 꼭짓점 오프셋의 절반을 닫은 틈으로 보고합니다. 그래서 작업기
  자체 내보내기와 같은 배치의 파일에서는 모서리에서 0.002 mm까지 벗어난 꼭짓점도 받아들입니다
  (0.00199 mm 수용, 0.00201 mm 거부). U7 파일에서는 0.0011 mm가 거부됩니다.

### 알려진 안 되는 경우

| 경우 | 결과 |
|---|---|
| 값이 스케치를 깨는(구속을 만족할 수 없는) 문서나 훑기의 점 | 그 문서나 점에 `CAD_SKETCH_CONSTRAINTS` |
| 고정 커널이 피부를 만들지 못하는 로프트(인수 사례 T-156) | `CAD_LOFT` `kernel` |
| 단면 중심이 로프트를 따라 되돌아가는 로프트 | `CAD_LOFT` `order` |
| 프로필이 굽은 곳의 중심을 넘는 스윕; 바퀴가 겹치는 나선 | `CAD_SWEEP` `self_intersection`, `helix` `overlap` |
| 오프셋한 원판 면의 넓이(인수 사례 W3) | 커널 적분이 상대 1.7e-9 틀려 코퍼스 기준 1e-9을 넘음. 열린 항목 |
| 나선 벽이 아닌 자유 곡면을 가진 바디의 경계 상자 | 면 그물의 커널 상자. 나선 벽과 평면으로 된 바디만 정확함(그 밖에는 기울어진 축 나선에서 최대 1.6e-4 mm 틀림) |

## 메시·연구·실행: 서버

서버는 실행마다 작업기의 PLC를 meshloom으로 메시하고, 자식 프로세스에서 galerkin으로 풀고, 실행
기록을 씁니다. 아래 한도는 모두 그 한도가 지키는 일보다 먼저, 실행이 거치는 순서대로 검사합니다.
추정 경로(`POST /api/model3d/cad/estimate`)는 실행을 시작하기 전에 같은 거부를 답합니다.

### 연구

| 연구 | 도입 | 기록 |
|---|---|---|
| 정상 열(연구 없는 실행) | v6 | `cad-steady-heat-v4` |
| 과도 열(`time.steps` 1~10,000, 저장 시각 최대 201개) | v10 | `cad-transient-heat-v2` |
| 전기(전위 전극)와 Joule 가열(정상 또는 과도) | v10 | `cad-electric-v2`, `cad-joule-v2` |
| 선형 구조, 열 연구의 온도를 받는 열-구조 | v11 | `cad-structural-v2` |
| 위 연구 하나를 값 2~16개로 바꾸는 매개변수 훑기 | v12 | `cad-sweep-v2` |

버전 13부터 붙잡힌 면(`fixed_temperature`, `potential`)의 열량·전류를 모든 바디에 걸쳐 조립한 잔차에서 읽으므로
실행은 위 기록 이름을 씁니다. 예전 이름(`cad-steady-heat-v3`, `cad-transient-heat-v1`, `cad-electric-v1`,
`cad-joule-v1`, `cad-structural-v1`, `cad-sweep-v1`)의 기록도 쓰인 그대로 읽고 내보냅니다. 값은 붙잡힌 면이
접합 접촉과 모서리나 꼭짓점에서 만나는 곳에서만 다릅니다.

### 메시

| 설정이나 검사 | 값 | 거부 |
|---|---|---|
| 목표 크기 `h_mm`, 곡선 허용오차 `curve_tolerance_mm` | 양수, 양수이고 `h_mm` 이하 | `CAD_MESH_SIZE` |
| 시간: 작업기의 메시용 재생에서 센 구멍 도구와 패턴 복사본의 해석 곡면 수 F | 400 이하 | `CAD_MESH_LIMIT` `reason` `time`, `params` `{estimate: F, limit: 400}` |
| 요소: 예상 사면체 수(버전 6 8절) | 600,000 이하 | `CAD_MESH_LIMIT` `reason` `elements` |
| 메모리: 메시 전 보정한 풀이 최대 메모리 | 메모리 한도 이하 | `CAD_MESH_LIMIT` `reason` `memory` |
| 메시 품질: 양의 부피, 모든 바디와 면이 있음, 면 넓이 10⁻⁶ 이내, 바디 부피 10⁻⁶에 곡면 편차를 더한 값 이내, 슬리버 없음(`V / h³` 10⁻¹² 이상), 격자로 표본을 뜬 원뿔 면의 각 15도 이상 | 버전 6과 9대로 | `CAD_MESH_QUALITY` `reason` `orientation`, `missing`, `area`, `volume`, `sliver`, `angle`, `mesher` |
| 한도보다 긴 작업기 재생 | 20 s | `CAD_WORKER` `timeout` |

메시 전 검사는 시간(작업기 안, 재생 중), 요소, 메모리 순서입니다. 메시는 키(문서의 형상과 메시
설정, 버전, 설정)로 보관하고, 같은 키의 실행이나 훑기 점이 다시 씁니다.

### 실행과 한도

| 한도 | 값 | 거부 |
|---|---|---|
| 풀이 하나의 메모리 한도 | 8,192 MB, 또는 `OPENPHYSICS_CAD_MEMORY_LIMIT_MB` | 메시 전 `CAD_MESH_LIMIT` `memory`, 메시 뒤 `CAD_RESULT_LIMIT` `memory`, `params` `{values, limit}`(MB) |
| 과도 풀이의 온도 이력 (steps + 1) × N | 2 × 10⁷ 값 | `CAD_RESULT_LIMIT` `solve` |
| 과도 기록의 저장 온도 saved × N | 5 × 10⁶ 값 | `CAD_RESULT_LIMIT` `record` |
| 연구 실행 하나와 훑기 점 하나의 시간 | 900 s | `CAD_RUN_TIMEOUT`(훑기는 그 점을 기록하고 계속) |
| 동기 정상 열 경로의 시간 | 180 s | `CAD_HEAT_TIMEOUT` |
| 동시 실행 | 계산 슬롯 하나 | `CAD_HEAT_BUSY` |
| CAD 요청 본문(문서와 파일) | 128 KiB + 20 MiB | HTTP 413 |
| 내보내기 요청 본문(맵을 담은 기록) | 256 MiB | HTTP 413 |

메모리 모형은 사면체 T개, 절점 N개일 때 MB 단위로 145 + k T / 1000이고, k는 정상 열 1.851, 과도 열
2.493(10걸음을 넘는 걸음마다 절점당 8 × 10⁻⁶ 추가), 전기 3.262, 구조 9.061입니다. Joule과 열-구조
실행은 풀이 중 가장 큰 값을 씁니다. 메시 전에는 T를 예상 사면체의 1.85배로, N을 0.35 T로 잡습니다.
요소 한도 안에서 8,192 MB에 닿는 것은 구조 실행뿐이며, 예상 사면체 약 480,000개를 넘으면 메시 전에
거부됩니다. 추정 경로는 예상 시간 2.2 + Σ k T / 1000 s(k = 0.169, 0.370, 0.281, 0.282)에 10걸음을
넘는 과도 걸음마다 0.001 T / 1000 s를 더한 값도 줍니다. 이 값은 추정일 뿐 이것으로 거부하지 않습니다.
두 모형 모두 측정한 실행들의 상한 포락선입니다(버전 12 15절).

**훑기.** 점은 값 순서대로 실행하며, 점 하나가 실행 하나(문서 검사, 메시, 크기 검사, 풀이)입니다.
거부된 점은 코드·경로·params와 함께 기록하고 다음 점을 실행합니다. 취소하면 끝난 점은 남기고 실행
중인 점과 나머지를 `cancelled`로 표시하며, 끝난 점이 없으면 아무것도 남기지 않습니다
(`CAD_RUN_CANCELLED`). 상태는 실행 중인 점(`points` 중 `point`)을 알려 줍니다.

**측정 비용.** 모든 기록에 `measured`가 붙습니다. 경과 초, 단계(`mesh`, `electric`, `heat`,
`structure`)별 초, 풀이 자식 프로세스 자신의 최대 상주 메모리이며, Linux가 아닌 플랫폼에서는
null입니다. 기록의 의미에는 속하지 않습니다.

### 내보내기

| 내보내기 | 경로 | 거부 |
|---|---|---|
| 메시(Gmsh MSH 4.1) | `POST /api/model3d/cad/export/msh`, 기록이나 문서에서 | `CAD_EXPORT` `maps`, `name` |
| 결과 VTU, 또는 시계열 ZIP 하나 | `POST /api/model3d/cad/export/vtu` | `CAD_EXPORT` `maps`, `meshio`; `/time_index`의 `CAD_SCHEMA` |
| 요약·훑기·시계열 표 CSV | `POST /api/model3d/cad/export/csv` | `CAD_EXPORT` `maps`, `kind`; `/table`의 `CAD_SCHEMA` |
| 재현 묶음(매니페스트, 문서, 기록) | `POST /api/model3d/cad/export/bundle` | `CAD_EXPORT` `kind` |

VTU 내보내기에는 선택 extra `simcase[export]`(meshio)가 필요합니다.

### 서버 쪽의 알려진 한계

| 경우 | 결과 |
|---|---|
| 같은 문서·설정·커널을 세대가 다른 프로세서에서 실행 | 메시가 다를 수 있습니다(과도 사례 하나의 h 0.5에서 확인). 메시 키에 프로세서가 들어 있지 않아, 두 기계의 기록은 `run`과 `measured` 말고도 다를 수 있습니다. 열린 항목. |
| galerkin 직접 경로를 타는 작은 구조 모델 | 메모리를 측정하지 않았습니다. 구조 기울기는 반복 경로와 길쭉한 외팔보 둘에서 왔습니다. |
| 사면체 112,414개 초과, 과도 100걸음 초과, 다른 프로세서 | 메모리·시간 모형의 측정 범위 밖입니다. |
| 느린 프로세서에서 F = 400인 모델 | 메시용 재생을 측정한 값은 12.2 s(버전 9, 구멍 400개)와 14.9~16.0 s(6c 단계, 16점 구멍을 25번 패턴)로, 작업기 한도 20 s 안입니다. 더 느린 기계에서는 `CAD_WORKER` `timeout`이 날 수 있습니다. |
| 풀이 중 취소한 정상 열 훑기 점 | 정상 열 자식 프로세스는 끝까지(최대 180 s) 돌고 답은 버립니다. |

<!-- BEGIN generated by tools/cad_support_page.py; do not edit by hand -->
## 지원하는 규모와 정확도

`tools/cad_support_page.py`가 `tests/simcase/data/cad_support_inventory.json`에서 만듭니다. 손으로 고치지 마십시오. 아래의 모든 수는 등록된 사례의 기록이나 기록된 실행에서 옮긴 것이며, 그 출처는 마지막 표에 커밋과 함께 적습니다. 관측 차수와 시간 모형의 범위는 그 수에서 계산합니다. 등록된 사례가 없는 스터디는 그렇다고 적습니다. 풀기 전의 한도, 풀이 중 메모리 상한, 그리고 그것들이 약속하지 않는 것은 [버전 12 8절](cad_document_v12.md#8-메시와-한도)과 버전 14 9절에 있습니다.

### 스터디별 등록 사례

| 스터디 | 모델 | 등록 사례 | 기준 | h (mm) | 사면체 | 부품 / 인스턴스 |
|---|---|---|---|---|---|---|
| 정상 열 | 부품 문서 | 등록된 사례 없음 | — | — | — | — |
| 정상 열 | 조립체 | AS2, AS4, AS4R, AS5, AS8, AS30 | 닫힌 꼴 | 2 | 1,978–3,848 | 1 / 2 |
| 과도 열 | 부품 문서 | TH1b, TH1c, TH1d, TH2, TH2b, TH3c, TH3d, TH4, TH4b | 닫힌 꼴 | 0.25–2 | 1,017–318,822 | 1 / 1 |
| 과도 열 | 조립체 | 등록된 사례 없음 | — | — | — | — |
| 전기 | 부품 문서 | EJ1, EJ4, EJ5 | 닫힌 꼴 | 1–2 | 1,017–6,623 | 1 / 1 |
| 전기 | 조립체 | AS6, AS29 | 닫힌 꼴 | 2 | 1,978–1,990 | 1 / 2 |
| 줄 열 | 부품 문서 | EJ3 | 닫힌 꼴 | 2 | 1,017 | 1 / 1 |
| 줄 열 | 조립체 | 등록된 사례 없음 | — | — | — | — |
| 연성 줄 열 | 부품 문서 | CJ1 | 닫힌 꼴 | 2 | 1,017 | 1 / 1 |
| 연성 줄 열 | 조립체 | CA1 | 닫힌 꼴 | 2 | 1,990 | 1 / 2 |
| 구조 | 부품 문서 | CP2, EL1, EL2, EL3, EL4, EL5, EL6, EL7, RS1 | 닫힌 꼴 | 0.25–2 | 1,017–71,294 | 1 / 1 |
| 구조 | 조립체 | AS3, AS7 | 닫힌 꼴 | 2 | 1,990–2,034 | 1 / 2 |
| 열-구조 | 부품 문서 | CT1, CT2, TE1, TE2, TE3, TE4 | 닫힌 꼴 | 0.5–2 | 1,017–112,363 | 1 / 1 |
| 열-구조 | 조립체 | 등록된 사례 없음 | — | — | — | — |
| 연성 열탄성 | 부품 문서 | C3F, CE7, CE8, CE9 | 닫힌 꼴 | 0.25–2 | 1,017–8,199 | 1 / 1 |
| 연성 열탄성 | 조립체 | 등록된 사례 없음 | — | — | — | — |
| 스윕 | 부품 문서 | SW4, SW7, SW8 | 닫힌 꼴 | 2 | 1,017 | 1 / 1 |
| 스윕 | 조립체 | 등록된 사례 없음 | — | — | — | — |

### 기준에 대한 오차

사례마다 크기별(거친 것부터) 기준에 대한 오차와 사례가 단언하는 한계를 양의 단위로 나란히 적고, 이웃한 크기 사이 오차의 관측 차수를 적습니다.

| 사례 | 스터디 | 모델 | 양 | h (mm): 오차 / 한계 | 관측 차수 | 출처 |
|---|---|---|---|---|---|---|
| AS2.face_area_mm2 | 정상 열 | 조립체 | 면 면적 | 2: 2.84e-14 / 1.00e-7 mm2 | — | S1 |
| AS2.face_centroid_mm | 정상 열 | 조립체 | 면 중심 | 2: 2.13e-14 / 1.00e-9 mm | — | S1 |
| AS2.face_normal | 정상 열 | 조립체 | 면 법선 | 2: 7.27e-15 / 1.00e-12 | — | S1 |
| AS4.balance_w | 정상 열 | 조립체 | 열 수지 | 2: 3.55e-14 / 3.20e-8 W | — | S1 |
| AS4.conditions_w | 정상 열 | 조립체 | 고정 면을 지나는 열 흐름률 | 2: 2.84e-14 / 3.20e-8 W | — | S1 |
| AS4.interfaces_w | 정상 열 | 조립체 | 경계면 열 흐름률 | 2: 0 / 3.20e-8 W | — | S1 |
| AS4.maximum_k | 정상 열 | 조립체 | 최고 온도 | 2: 0 / 3.20e-7 K | — | S1 |
| AS4.minimum_k | 정상 열 | 조립체 | 최저 온도 | 2: 5.68e-14 / 3.20e-7 K | — | S1 |
| AS4R.balance_w | 정상 열 | 조립체 | 열 수지 | 2: 2.84e-14 / 3.20e-8 W | — | S1 |
| AS4R.conditions_w | 정상 열 | 조립체 | 고정 면을 지나는 열 흐름률 | 2: 3.55e-14 / 3.20e-8 W | — | S1 |
| AS4R.interfaces_w | 정상 열 | 조립체 | 경계면 열 흐름률 | 2: 0 / 3.20e-8 W | — | S1 |
| AS4R.maximum_k | 정상 열 | 조립체 | 최고 온도 | 2: 0 / 3.20e-7 K | — | S1 |
| AS4R.minimum_k | 정상 열 | 조립체 | 최저 온도 | 2: 5.68e-14 / 3.20e-7 K | — | S1 |
| AS5.conditions_w | 정상 열 | 조립체 | 고정 면을 지나는 열 흐름률 | 2: 3.15e-14 / 3.20e-8 W | — | S1 |
| AS8.conditions_w | 정상 열 | 조립체 | 고정 면을 지나는 열 흐름률 | 2: 2.13e-14 / 6.40e-8 W | — | S1 |
| AS8.interfaces_w | 정상 열 | 조립체 | 경계면 열 흐름률 | 2: 0 / 6.40e-8 W | — | S1 |
| AS8.minimum_k | 정상 열 | 조립체 | 최저 온도 | 2: 5.68e-14 / 3.20e-7 K | — | S1 |
| AS30.balance_w | 정상 열 | 조립체 | 열 수지 | 2: 5.60e-14 / 1.25e-8 W | — | S1 |
| AS30.conditions_w | 정상 열 | 조립체 | 고정 면을 지나는 열 흐름률 | 2: 4.44e-14 / 1.25e-8 W | — | S1 |
| AS30.interfaces_w | 정상 열 | 조립체 | 경계면 열 흐름률 | 2: 1.99e-14 / 1.25e-8 W | — | S1 |
| TH1b.balance | 과도 열 | 부품 문서 | 열 수지(저장 변화 대비) | 1: 2.17e-15 / 1.00e-9 | — | S1 |
| TH1c.stored_j | 과도 열 | 부품 문서 | 저장 열 | 0.25: 1.36e-2 / 1.52e-1 J | — | S1 |
| TH1c.temperature_k_on_faces | 과도 열 | 부품 문서 | 면 온도 | 0.25: 9.69e-2 / 1.86e-1 K | — | S1 |
| TH1d.stored_j | 과도 열 | 부품 문서 | 저장 열 | 0.25: 1.36e-2 / 3.59e-1 J | — | S1 |
| TH1d.temperature_k_on_faces | 과도 열 | 부품 문서 | 면 온도 | 0.25: 9.69e-2 / 2.75e-1 K | — | S1 |
| TH2.balance | 과도 열 | 부품 문서 | 열 수지(저장 변화 대비) | 2: 1.48e-15 / 1.00e-9 | — | S1 |
| TH2b.balance | 과도 열 | 부품 문서 | 열 수지(저장 변화 대비) | 2: 4.83e-15 / 1.00e-9 | — | S1 |
| TH3c.stored_j | 과도 열 | 부품 문서 | 저장 열 | 0.25: 1.61e-3 / 3.46e-2 J | — | S1 |
| TH3d.stored_j | 과도 열 | 부품 문서 | 저장 열 | 0.25: 1.61e-3 / 8.70e-2 J | — | S1 |
| TH4.balance | 과도 열 | 부품 문서 | 열 수지(저장 변화 대비) | 1: 6.72e-15 / 1.00e-9 | — | S1 |
| TH4.mean_temperature_k | 과도 열 | 부품 문서 | 평균 온도 | 1: 1.05e-1 / 2.26e-1 K | — | S1 |
| TH4.mesh_area | 과도 열 | 부품 문서 | 메시 면적 | 1: 5.58e-1 / 1.24e0 mm2 | — | S1 |
| TH4.mesh_volume | 과도 열 | 부품 문서 | 메시 부피 | 1: 1.54e0 / 3.10e0 mm3 | — | S1 |
| TH4b.balance | 과도 열 | 부품 문서 | 열 수지(저장 변화 대비) | 1: 7.56e-15 / 1.00e-9 | — | S1 |
| TH4b.mean_temperature_k | 과도 열 | 부품 문서 | 평균 온도 | 1: 1.78e-1 / 3.72e-1 K | — | S1 |
| TH4b.mesh_area | 과도 열 | 부품 문서 | 메시 면적 | 1: 5.58e-1 / 1.24e0 mm2 | — | S1 |
| TH4b.mesh_volume | 과도 열 | 부품 문서 | 메시 부피 | 1: 1.54e0 / 3.10e0 mm3 | — | S1 |
| EJ1.conditions_a | 전기 | 부품 문서 | 고정 면을 지나는 전류 | 2: 1.35e-13 / 2.50e-8 A | — | S1 |
| EJ1.potential_nodal_max_error_v | 전기 | 부품 문서 | 절점 전위 | 2: 1.46e-16 / 1.00e-9 V | — | S1 |
| EJ1.power_w | 전기 | 부품 문서 | Joule 전력 | 2: 5.77e-15 / 2.50e-9 W | — | S1 |
| EJ4.conditions_a | 전기 | 부품 문서 | 고정 면을 지나는 전류 | 1: 1.54e-2 / 3.10e-2 A | — | S1 |
| EJ5.conditions_a | 전기 | 부품 문서 | 고정 면을 지나는 전류 | 2: 1.78e-15 / 1.33e-8 A | — | S1 |
| EJ5.interfaces_a | 전기 | 부품 문서 | 경계면 전류 | 2: 1.78e-15 / 1.33e-8 A | — | S1 |
| EJ5.potential_v_on_contact | 전기 | 부품 문서 | 접촉면 전위 | 2: 4.34e-18 / 1.00e-11 V | — | S1 |
| EJ5.power_w | 전기 | 부품 문서 | Joule 전력 | 2: 2.78e-17 / 1.33e-10 W | — | S1 |
| AS6.conditions_a | 전기 | 조립체 | 고정 면을 지나는 전류 | 2: 2.20e-13 / 2.00e-8 A | — | S1 |
| AS6.interfaces_a | 전기 | 조립체 | 경계면 전류 | 2: 2.59e-13 / 2.00e-8 A | — | S1 |
| AS6.power_w | 전기 | 조립체 | Joule 전력 | 2: 2.20e-14 / 2.00e-9 W | — | S1 |
| AS6.resistance_ohm | 전기 | 조립체 | 저항 | 2: 5.55e-17 / 5.00e-12 ohm | — | S1 |
| AS29.conditions_a | 전기 | 조립체 | 고정 면을 지나는 전류 | 2: 6.82e-13 / 5.00e-7 A | — | S1 |
| AS29.interfaces_a | 전기 | 조립체 | 경계면 전류 | 2: 2.00e-15 / 5.00e-8 A | — | S1 |
| AS29.power_w | 전기 | 조립체 | Joule 전력 | 2: 3.41e-13 / 5.00e-7 W | — | S1 |
| AS29.resistance_ohm | 전기 | 조립체 | 저항 | 2: 1.30e-18 / 2.00e-12 ohm | — | S1 |
| EJ3.balance | 줄 열 | 부품 문서 | 열 수지(저장 변화 대비) | 2: 5.68e-15 / 1.00e-9 | — | S1 |
| EJ3.stored_j | 줄 열 | 부품 문서 | 저장 열 | 2: 5.86e-14 / 1.00e-8 J | — | S1 |
| EJ3.temperature_k_in_body | 줄 열 | 부품 문서 | 몸체 안 온도 | 2: 0 / 3.03e-7 K | — | S1 |
| CJ1.current_a | 연성 줄 열 | 부품 문서 | 전류 | 2: 4.24e-11 / 1.36e-7 A | — | S1 |
| CA1.current_a | 연성 줄 열 | 조립체 | 전류 | 2: 2.77e-11 / 1.37e-7 A | — | S1 |
| CA1.interface_current_a | 연성 줄 열 | 조립체 | 접촉면 전류 | 2: 2.78e-11 / 1.37e-7 A | — | S1 |
| CA1.interface_w | 연성 줄 열 | 조립체 | 접촉면 열 | 2: 1.34e-14 / 8.00e-10 W | — | S1 |
| CA1.temperature_k_in_body | 연성 줄 열 | 조립체 | 몸체 안 온도 | 2: 2.86e-10 / 1.00e-6 K | — | S1 |
| CP2.difference_load_work_j | 구조 | 부품 문서 | 차이: 하중의 일 | 2: 2.22e-16 / 2.00e-10 J | — | S1 |
| CP2.difference_max_displacement_mm | 구조 | 부품 문서 | 차이: 최대 변위 | 2: 3.82e-17 / 2.03e-11 mm | — | S1 |
| CP2.difference_max_von_mises_pa | 구조 | 부품 문서 | 차이: 최대 von Mises 응력 | 2: 0 / 2.00e-1 Pa | — | S1 |
| CP2.difference_reactions_n | 구조 | 부품 문서 | 차이: 반력 | 2: 0 / 1.00e-5 N | — | S1 |
| EL1.displacement_nodal_max_error_mm | 구조 | 부품 문서 | 절점 변위 | 2: 6.10e-20 / 2.00e-14 mm | — | S1 |
| EL1.face_mean_displacement_mm | 구조 | 부품 문서 | 면 평균 변위 | 2: 2.43e-17 / 2.00e-11 mm | — | S1 |
| EL1.load_work_j | 구조 | 부품 문서 | 하중의 일 | 2: 2.22e-16 / 2.00e-10 J | — | S1 |
| EL1.loads_n | 구조 | 부품 문서 | 가한 하중 | 2: 0 / 1.00e-5 N | — | S1 |
| EL1.principal_stress_pa | 구조 | 부품 문서 | 주응력 | 2: 3.01e-6 / 2.00e-1 Pa | — | S1 |
| EL1.reactions_n | 구조 | 부품 문서 | 반력 | 2: 9.09e-12 / 1.00e-5 N | — | S1 |
| EL1.strain_energy_j | 구조 | 부품 문서 | 변형 에너지 | 2: 2.36e-16 / 1.00e-10 J | — | S1 |
| EL1.von_mises_pa | 구조 | 부품 문서 | von Mises 응력 | 2: 3.25e-6 / 2.00e-1 Pa | — | S1 |
| EL2.displacement_nodal_max_error_mm | 구조 | 부품 문서 | 절점 변위 | 1: 3.78e-19 / 6.00e-15 mm | — | S1 |
| EL2.principal_stress_pa | 구조 | 부품 문서 | 주응력 | 1: 3.28e-6 / 4.23e-2 Pa | — | S1 |
| EL2.von_mises_pa | 구조 | 부품 문서 | von Mises 응력 | 1: 2.36e-6 / 5.70e-2 Pa | — | S1 |
| EL3.face_mean_displacement_mm | 구조 | 부품 문서 | 면 평균 변위 | 1: 2.37e0 / 4.76e0 % | — | S1 |
| EL4.face_mean_displacement_mm | 구조 | 부품 문서 | 면 평균 변위 | 1: 2.29e0 / 4.61e0 % | — | S1 |
| EL5.radial_displacement_max_error_mm | 구조 | 부품 문서 | 반경 변위 | 0.5: 3.12e-1 / 6.23e-1 % | — | S1 |
| EL5.radial_displacement_mean_mm | 구조 | 부품 문서 | 평균 반경 변위 | 0.5: 1.51e-1 / 3.01e-1 % | — | S1 |
| EL6.radial_displacement_max_error_mm | 구조 | 부품 문서 | 반경 변위 | 0.5: 2.22e0 / 4.44e0 % | — | S1 |
| EL6.radial_displacement_mean_mm | 구조 | 부품 문서 | 평균 반경 변위 | 0.5: 1.01e0 / 2.02e0 % | — | S1 |
| EL7.face_mean_displacement_mm | 구조 | 부품 문서 | 면 평균 변위 | 0.25: 4.00e-2 / 1.73e-1 % | — | S1 |
| RS1.face_mean_displacement_mm | 구조 | 부품 문서 | 면 평균 변위 | 2: 2.43e-17 / 2.00e-11 mm | — | S1 |
| AS3.conditions_w | 구조 | 조립체 | 고정 면을 지나는 열 흐름률 | 2: 1.61e-14 / 2.00e-9 W | — | S1 |
| AS3.load_work_j | 구조 | 조립체 | 하중의 일 | 2: 5.20e-18 / 1.25e-11 J | — | S1 |
| AS3.max_displacement_mm | 구조 | 조립체 | 최대 변위 | 2: 0 / 1.25e-15 mm | — | S1 |
| AS3.max_von_mises_pa | 구조 | 조립체 | 최대 von Mises 응력 | 2: 1.57e-7 / 5.00e-2 Pa | — | S1 |
| AS3.maximum_k | 구조 | 조립체 | 최고 온도 | 2: 0 / 5.00e-9 K | — | S1 |
| AS3.minimum_k | 구조 | 조립체 | 최저 온도 | 2: 0 / 5.00e-9 K | — | S1 |
| AS7.load_work_j | 구조 | 조립체 | 하중의 일 | 2: 1.78e-15 / 6.00e-10 J | — | S1 |
| AS7.max_displacement_mm | 구조 | 조립체 | 최대 변위 | 2: 5.55e-17 / 6.01e-11 mm | — | S1 |
| AS7.max_von_mises_pa | 구조 | 조립체 | 최대 von Mises 응력 | 2: 5.42e-6 / 2.00e-1 Pa | — | S1 |
| AS7.reactions_n | 구조 | 조립체 | 반력 | 2: 3.27e-11 / 1.00e-5 N | — | S1 |
| CT1.displacement_nodal_max_error_mm | 열-구조 | 부품 문서 | 절점 변위 | 2: 6.78e-20 / 2.73e-14 mm | — | S1 |
| CT1.face_mean_displacement_mm | 열-구조 | 부품 문서 | 면 평균 변위 | 2: 2.43e-17 / 2.73e-11 mm | — | S1 |
| CT1.thermal_strain_extremes | 열-구조 | 부품 문서 | 열 변형률 극값 | 2: 0 / 1.37e-12 | — | S1 |
| CT1.von_mises_pa | 열-구조 | 부품 문서 | von Mises 응력 | 2: 4.19e-6 / 2.73e-1 Pa | — | S1 |
| CT2.principal_stress_pa | 열-구조 | 부품 문서 | 주응력 | 2: 2.22e-6 / 2.46e-1 Pa | — | S1 |
| CT2.reactions_n | 열-구조 | 부품 문서 | 반력 | 2: 5.46e-12 / 1.23e-5 N | — | S1 |
| CT2.thermal_strain_extremes | 열-구조 | 부품 문서 | 열 변형률 극값 | 2: 0 / 1.37e-12 | — | S1 |
| CT2.von_mises_pa | 열-구조 | 부품 문서 | von Mises 응력 | 2: 2.24e-6 / 2.46e-1 Pa | — | S1 |
| TE1.displacement_nodal_max_error_mm | 열-구조 | 부품 문서 | 절점 변위 | 2: 7.12e-20 / 2.40e-14 mm | — | S1 |
| TE1.face_mean_displacement_mm | 열-구조 | 부품 문서 | 면 평균 변위 | 2: 2.08e-17 / 2.40e-11 mm | — | S1 |
| TE1.reactions_n | 열-구조 | 부품 문서 | 반력 | 2: 2.53e-12 / 1.20e-5 N | — | S1 |
| TE1.von_mises_pa | 열-구조 | 부품 문서 | von Mises 응력 | 2: 3.89e-6 / 2.40e-1 Pa | — | S1 |
| TE2.displacement_nodal_max_error_mm | 열-구조 | 부품 문서 | 절점 변위 | 2: 3.73e-20 / 1.56e-14 mm | — | S1 |
| TE2.principal_stress_pa | 열-구조 | 부품 문서 | 주응력 | 2: 2.99e-6 / 2.40e-1 Pa | — | S1 |
| TE2.reactions_n | 열-구조 | 부품 문서 | 반력 | 2: 5.46e-12 / 1.20e-5 N | — | S1 |
| TE3.overlap_mm | 열-구조 | 부품 문서 | 겹침 | 2: 1.56e-17 / 1.20e-11 mm | — | S1 |
| TE3.von_mises_pa | 열-구조 | 부품 문서 | von Mises 응력 | 2: 3.99e-6 / 2.40e-1 Pa | — | S1 |
| TE4.face_mean_displacement_mm | 열-구조 | 부품 문서 | 면 평균 변위 | 0.5: 2.63e0 / 5.33e0 % | — | S1 |
| C3F.current_a | 연성 열탄성 | 부품 문서 | 전류 | 2: 3.85e-11 / 8.25e-8 A | — | S1 |
| C3F.principal_stress_pa | 연성 열탄성 | 부품 문서 | 주응력 | 2: 5.14e-4 / 1.30e2 Pa | — | S1 |
| C3F.temperature_k_in_body | 연성 열탄성 | 부품 문서 | 몸체 안 온도 | 2: 2.57e-10 / 1.00e-6 K | — | S1 |
| C3F.thermoelastic_w_each_interval | 연성 열탄성 | 부품 문서 | 구간별 열탄성 열 | 2: 7.40e-32 / 2.00e-10 W | — | S1 |
| CE7.face_mean_displacement_mm | 연성 열탄성 | 부품 문서 | 면 평균 변위 | 2: 3.12e-12 / 2.00e-10 mm | — | S1 |
| CE7.stored_j | 연성 열탄성 | 부품 문서 | 저장 열 | 2: 3.87e-10 / 2.00e-8 J | — | S1 |
| CE7.temperature_k_in_body | 연성 열탄성 | 부품 문서 | 몸체 안 온도 | 2: 1.93e-10 / 3.10e-7 K | — | S1 |
| CE7.thermoelastic_w_each_interval | 연성 열탄성 | 부품 문서 | 구간별 열탄성 열 | 2: 7.03e-11 / 1.80e-9 W | — | S1 |
| CE7.von_mises_pa | 연성 열탄성 | 부품 문서 | von Mises 응력 | 2: 1.48e-7 / 1.00e-2 Pa | — | S1 |
| CE8.face_mean_displacement_mm | 연성 열탄성 | 부품 문서 | 면 평균 변위 | 0.25: 9.66e-6 / 1.18e-4 mm | — | S1 |
| CE8.temperature_k_on_faces | 연성 열탄성 | 부품 문서 | 면 온도 | 0.25: 6.62e-3 / 2.90e-2 K | — | S1 |
| CE9.principal_stress_pa | 연성 열탄성 | 부품 문서 | 주응력 | 2: 5.96e-8 / 3.80e-2 Pa | — | S1 |
| CE9.stored_j | 연성 열탄성 | 부품 문서 | 저장 열 | 2: 0 / 3.80e-8 J | — | S1 |
| CE9.temperature_k_in_body | 연성 열탄성 | 부품 문서 | 몸체 안 온도 | 2: 0 / 3.19e-7 K | — | S1 |
| CE9.thermoelastic_w_each_interval | 연성 열탄성 | 부품 문서 | 구간별 열탄성 열 | 2: 4.07e-31 / 3.80e-9 W | — | S1 |
| SW4.load_work_j | 스윕 (구조) | 부품 문서 | 하중의 일 | 2: 8.88e-16 / 8.00e-10 J | — | S1 |
| SW4.max_displacement_mm | 스윕 (구조) | 부품 문서 | 최대 변위 | 2: 1.53e-16 / 8.11e-11 mm | — | S1 |
| SW7.conditions_w | 스윕 (과도 열) | 부품 문서 | 고정 면을 지나는 열 흐름률 | 2: 2.84e-14 / 9.43e-8 W | — | S1 |
| SW8.conditions_a | 스윕 (전기) | 부품 문서 | 고정 면을 지나는 전류 | 2: 1.14e-13 / 5.00e-8 A | — | S1 |
| SW8.power_w | 스윕 (전기) | 부품 문서 | Joule 전력 | 2: 5.77e-15 / 2.50e-9 W | — | S1 |
| SW8.resistance_ohm | 스윕 (전기) | 부품 문서 | 저항 | 2: 9.54e-18 / 4.00e-12 ohm | — | S1 |

### 잰 가장 큰 실행

| 스터디 | 모델 | 모양이나 사례 | 사면체 | 벽시계 시간(s) | 최대 메모리(MB) | 플랫폼 | 출처 |
|---|---|---|---|---|---|---|---|
| 정상 열 | 조립체 | AS8.conditions_w | 3,848 | 2.1 | 119.2 | Linux | S1 |
| 과도 열 | 부품 문서 | TH3d.stored_j | 318,822 | 313.2 | 1,595.9 | Linux | S1 |
| 전기 | 부품 문서 | EJ4.conditions_a | 6,623 | 3.2 | 129.0 | Linux | S1 |
| 전기 | 조립체 | AS6.conditions_a | 1,990 | 2.2 | 120.2 | Linux | S1 |
| 줄 열 | 부품 문서 | EJ3.balance | 1,017 | 2.2 | 118.1 | Linux | S1 |
| 연성 줄 열 | 부품 문서 | CJ1.current_a | 1,017 | 172.0 | 134.1 | Linux | S1 |
| 연성 줄 열 | 조립체 | CA1.current_a | 1,990 | 97.5 | 129.0 | Linux | S1 |
| 구조 | 부품 문서 | EL7.face_mean_displacement_mm | 71,294 | 17.9 | 637.0 | Linux | S1 |
| 구조 | 조립체 | AS3.conditions_w | 2,034 | 2.0 | 128.4 | Linux | S1 |
| 열-구조 | 부품 문서 | TE4.face_mean_displacement_mm | 112,363 | 29.8 | 1,108.0 | Linux | S1 |
| 연성 열탄성 | 부품 문서 | CE8.face_mean_displacement_mm | 8,199 | 436.6 | 494.9 | Linux | S1 |
| 스윕 | 부품 문서 | SW4.load_work_j | 1,017 | 3.7 | 122.1 | Linux | S1 |

### 시간 모형의 오차

스터디마다, 둘 다 주는 기록된 실행에서 기록된 벽시계 시간을 추정 시간으로 나눈 값입니다(7c단계 3.2절).

추정이 있는 기록된 실행 없음

### 한도

| 한도 | 값 | 출처 |
|---|---|---|
| 조립체당 인스턴스 | 64 | S3 |
| 조립체당 부품 정의 | 32 | S3 |
| 조립체당 바디 | 256 | S3 |
| 실행당 사면체 | 600,000 | S2 |
| 실행당 메모리(MB) | 8,192 | S2 |
| 스터디 실행당 시간(s) | 900 | S2 |

### 유효 범위

- 잰 모양: —
- 잰 플랫폼: Linux

| 출처 | 파일 | 커밋 | 기계 |
|---|---|---|---|
| S1 | `tests/simcase/data/cad_support_measurements.json` | `f7f4455e0` | — |
| S2 | `docs/packages/simcase/cad_document_v12.md` | `9199d4c7c` | — |
| S3 | `docs/packages/simcase/cad_document_v13.md` | `9199d4c7c` | — |
<!-- END generated by tools/cad_support_page.py -->
