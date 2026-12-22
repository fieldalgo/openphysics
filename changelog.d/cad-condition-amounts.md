# Added

## English

- Studio CAD: **a finished run answers what each condition asked for and what the mesh gave it.** A round face is meshed as flat triangles, so a heat flux, a convection coefficient, a heat source density or a pressure on a flat round end gives less in total than its value times the exact area or volume: 90 % on an end cut in 8 pieces, 95 % in 12. Beside the record, `amounts` gives the asked and the applied heat (W), area (mm²) or force (N) and marks a difference above 1 %; `POST /api/model3d/cad/amounts` gives the same for a saved record. The solve, its numbers and the record do not change. A total force keeps its sum and has no entry, nor has a pressure on a curved face, whose projected area is what counts. Studio does not show the amounts yet. [Version 16 section 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- Studio CAD: **끝난 실행이 조건마다 뜻한 양과 메시가 실제로 준 양을 함께 답합니다.** 둥근 면은 평평한 삼각형으로 메시되므로, 열유속, 대류 계수, 발열 밀도, 평평한 둥근 끝면의 압력은 값에 정확한 넓이나 부피를 곱한 것보다 적게 들어갑니다. 8조각인 끝면은 90 %, 12조각이면 95 %입니다. 기록 옆의 `amounts`가 뜻한 열(W), 넓이(mm²), 힘(N)과 들어간 양을 주고, 1 % 넘게 다르면 표시합니다. 저장한 기록은 `POST /api/model3d/cad/amounts`가 같은 답을 줍니다. 풀이와 그 숫자, 기록은 바뀌지 않습니다. 총힘은 합이 지켜지므로 항목이 없고, 둥근 면의 압력도 투영 면적이 기준이라 항목이 없습니다. Studio 화면에는 아직 나오지 않습니다. [버전 16 16절](packages/simcase/cad_document_v16.md).
