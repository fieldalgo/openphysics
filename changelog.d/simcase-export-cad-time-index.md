# Changed

## English

- `simcase.export.export_cad_record` takes `time_index=None` (CAD document version 12, draft) and writes exactly what the server's VTU export answers. For a record with saved times it takes 0 to their number minus 1, and without an index writes the series as one ZIP of `fields_<k>.vtu` and `fields.pvd`. For a record without saved times it takes only -1. Any other index raises `simcase.export.Refused` with `CAD_SCHEMA` at `/time_index` instead of an `IndexError`. `simcase.export` is now listed in `simcase.__all__`.

## 한국어

- `simcase.export.export_cad_record`가 `time_index=None`을 받고(CAD 문서 버전 12 초안) 서버의 VTU 내보내기와 같은 바이트를 씁니다. 저장 시각이 있는 기록은 0부터 (시각 수 − 1)까지 받고, 색인이 없으면 시계열을 `fields_<k>.vtu`와 `fields.pvd`를 담은 ZIP 하나로 씁니다. 저장 시각이 없는 기록은 -1만 받습니다. 그 밖의 색인은 `IndexError` 대신 `simcase.export.Refused`(`CAD_SCHEMA`, `/time_index`)로 거부합니다. `simcase.export`가 이제 `simcase.__all__`에 들어 있습니다.
