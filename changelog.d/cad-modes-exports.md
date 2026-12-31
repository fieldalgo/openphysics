# Added

## English

- `simcase.export`: a natural-frequency record of a CAD study (`cad-modes-v1`, [CAD document version
  17](docs/packages/simcase/cad_document_v17.md)) exports like the other CAD records. `export_cad_record` (VTU, the
  bytes of Studio's VTU route with `time_index` −1) and `export_cad_xdmf` write one file with every mode as a point
  vector `mode_<n>` (n from 1, dimensionless, the record's scale) on the record's nodes, ten-node cells at element
  order 2, and the frequencies as the field data `frequency_hz` beside `units` and `conventions`; Studio's MSH route
  writes its mesh. `inject_field_data` takes further field data with `extra`. See [the simcase
  overview](docs/packages/simcase/overview.md#xdmf-and-abaqus-and-nastran-meshes).

## 한국어

- `simcase.export`: CAD 연구의 고유 진동수 기록(`cad-modes-v1`, [CAD 문서 버전 17](packages/simcase/cad_document_v17.md))을
  다른 CAD 기록처럼 내보냅니다. `export_cad_record`(VTU, `time_index` −1일 때 Studio의 VTU 경로와 같은 바이트)와
  `export_cad_xdmf`는 모든 모드를 기록의 노드에서 점 벡터 `mode_<n>`(n은 1부터, 무차원, 기록의 크기)으로, 요소 차수
  2에서는 10절점 셀로 담고, 진동수를 `units`, `conventions` 옆의 필드 데이터 `frequency_hz`로 담은 파일 하나를 씁니다.
  Studio의 MSH 경로는 그 메시를 씁니다. `inject_field_data`는 `extra`로 다른 필드 데이터를 받습니다.
  [simcase 개요](packages/simcase/overview.md#xdmf와-abaqusnastran-메시)를 보십시오.
