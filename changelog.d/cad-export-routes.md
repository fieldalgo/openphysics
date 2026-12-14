# Added

## English

- Studio CAD: the **export routes** (CAD document version 12, draft). `POST /api/model3d/cad/export/msh` answers a record's mesh, or a document's mesh made as its run makes it, as Gmsh MSH 4.1. `/vtu` answers a record's results as VTU, or a transient record's saved times as one ZIP. `/csv` answers a summary, sweep or time series table with the same bytes as Studio. `/bundle` answers the reproduction bundle: `manifest.json`, `document.json` and `record.json` in one ZIP, written as `JSON.stringify` writes them. Each file is named `<model name>-<study ID or steady>`. A record without maps is refused for MSH and VTU with `CAD_EXPORT` reason `maps`.

## 한국어

- Studio CAD: **내보내기 경로** 추가(CAD 문서 버전 12 초안). `POST /api/model3d/cad/export/msh`는 기록의 메시, 또는 문서를 실행과 같이 메시한 결과를 Gmsh MSH 4.1로 답합니다. `/vtu`는 기록의 결과를 VTU로, 과도 기록의 저장 시각들은 ZIP 하나로 답합니다. `/csv`는 요약·스윕·시계열 표를 Studio와 같은 바이트로 답합니다. `/bundle`은 재현 묶음(`manifest.json`, `document.json`, `record.json`을 `JSON.stringify`와 같은 바이트로 담은 ZIP)을 답합니다. 파일 이름은 `<모델 이름>-<연구 ID 또는 steady>`입니다. 맵이 없는 기록은 MSH와 VTU에서 `CAD_EXPORT` 사유 `maps`로 거부합니다.
