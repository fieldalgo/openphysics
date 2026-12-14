# Added

## English

- Studio CAD: the server's **sweep points, record summaries and CSV tables** (CAD document version 12, draft), twins of Studio's functions. `cad_sweep.sweep_point` writes one swept value into a document: a dimension, a feature field (a helix path's pitch and turns included), a material property, a condition value or a body's heat source density, in the writers' key order. `record_summary` gives a record's summary names and values in the contract's order. `summary_csv`, `sweep_csv` and `time_series_csv` write the tables with numbers as ECMAScript writes them, checked against Node on 4,500 random doubles.

## 한국어

- Studio CAD: Studio 함수와 짝을 이루는 서버의 **훑기 점, 기록 요약, CSV 표**(CAD 문서 버전 12 초안). `cad_sweep.sweep_point`는 훑는 값 하나를 문서에 씁니다. 대상은 치수, 피처 필드(나선 경로의 피치·바퀴 수 포함), 재료 물성, 조건 값, 바디의 열원 밀도이며, 작성기의 키 순서를 따릅니다. `record_summary`는 기록의 요약 이름과 값을 계약 순서로 줍니다. `summary_csv`, `sweep_csv`, `time_series_csv`는 숫자를 ECMAScript 방식으로 쓰며, 무작위 double 4,500개로 Node와 비교해 확인했습니다.
