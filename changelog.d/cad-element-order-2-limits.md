# Added

## English

- `simcase` Studio: **CAD runs at `element_order` 2 have their own size limit and memory and time model** (CAD document version 16 section 15.6, draft). Before meshing, a study at order 2 estimates its unknowns as 3 (N + (N + T)) from the expected tetrahedra T and nodes N. Above the solver's 820,000 it is refused with `CAD_MESH_LIMIT` `unknowns`. After meshing, the counted unknowns, 3 × (nodes + edges), are refused with `CAD_RESULT_LIMIT` `unknowns`. The memory and time models take order 2 slopes: 43.771 MB and 4.925 s per 1000 tetrahedra for the structure, and 20.759 MB and 0.665 s more for a thermo_structural study's own heat. They were fitted by version 12's rule to 33 runs: five fixtures at three sizes, as structural, cantilever and thermo_structural studies (`data/cad_memory_calibration_p2.json`). Every run is at or below its line. The estimate route gives `element_order`, `quadratic_nodes`, `unknowns` and the unknowns' limit at order 2. Order 1 keeps version 12's kinds, slopes and answers.

## 한국어

- `simcase` Studio: **`element_order` 2인 CAD 실행에 자체 크기 한도와 메모리·시간 모델이 생깁니다**(CAD 문서 버전 16 15.6절, 초안). 메시 전에 order 2 해석은 예상 사면체 T와 절점 N으로 미지수를 3 (N + (N + T))로 추정합니다. 이것이 풀이기의 820,000을 넘으면 `CAD_MESH_LIMIT` `unknowns`로 거부합니다. 메시 후에는 센 미지수 3 × (절점 + 변)이 넘을 때 `CAD_RESULT_LIMIT` `unknowns`로 거부합니다. 메모리·시간 모델은 order 2 기울기를 씁니다. 구조는 사면체 1000개당 43.771 MB와 4.925 s이고, thermo_structural 해석의 자체 열은 20.759 MB와 0.665 s를 더합니다. 기울기는 버전 12의 규칙으로 33회 실행에 맞췄습니다. 고정물 다섯 개를 세 크기로, structural·외팔보·thermo_structural 해석으로 돌렸습니다(`data/cad_memory_calibration_p2.json`). 모든 실행이 선 아래에 있습니다. 추정 경로는 order 2에서 `element_order`, `quadratic_nodes`, `unknowns`와 미지수 한도를 함께 줍니다. order 1은 버전 12의 종류, 기울기, 답을 그대로 씁니다.
