# Added

## English

- Studio CAD: **`POST /api/model3d/cad/estimate`** (CAD document version 12, draft) answers `{doc, study, h_mm, curve_tolerance_mm}` before any meshing with the calibrated tetrahedra, nodes, peak memory in MB and wall time in s, and the limits (600,000 tetrahedra, the memory limit, 900 s), or with the refusal the run would give before meshing. A sweep gives one entry per point and the sum of their times.

## 한국어

- Studio CAD: **`POST /api/model3d/cad/estimate`** 추가(CAD 문서 버전 12 초안). `{doc, study, h_mm, curve_tolerance_mm}`에 메시 전에 보정된 사면체·절점 수, 최대 메모리(MB), 벽시계 시간(s)과 한도(사면체 600,000개, 메모리 한도, 900 s)를 답하거나, 실행이 메시 전에 낼 거부를 답합니다. 스윕은 점마다 항목 하나와 시간 합을 줍니다.
