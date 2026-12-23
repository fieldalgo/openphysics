# Added

## English

- Studio, 2D physics page: **the field export's engine** (`simcase.studio.physics2d_export`), not yet on the page. It writes a finished run's full-precision arrays (`simcase.run(document).arrays()`, never the record's float32) as VTU through `simcase.export.write_vtu` (one instant, or every instant as a ZIP of `fields_<k>.vtu` and `fields.pvd`; conjugate heat as `heat.vtu` and `flow.vtu`), with quadratic triangles for a P2 layout, the boundary edges as lines with `region` and `boundary` cell data, and the `units` and `conventions` FieldData; or as the `nodes`, `triangles` and `domain` CSV tables (numbers as Python's `repr`, so NaN, inf and -0.0 read back; headers `name [unit]`). A run's arrays are kept by its process as an uncompressed npz of at most 256 MB, refused when the disk has less than twice that free, checked against the record's `result_sha256` before anything is written; stale snapshot directories of a server that is gone are removed at start-up. Each adapter names its arrays in an `EXPORT` table that the summary's field locations and time axes check.

## 한국어

- Studio, 2D 물리 페이지: **장 내보내기의 엔진**(`simcase.studio.physics2d_export`)을 더했습니다. 아직 페이지에는 없습니다. 끝난 실행의 전정밀도 배열(`simcase.run(document).arrays()`; 기록의 float32가 아님)을 `simcase.export.write_vtu`로 VTU(한 시각, 또는 모든 시각을 `fields_<k>.vtu`와 `fields.pvd`의 ZIP으로; 공액 열전달은 `heat.vtu`와 `flow.vtu`)로 씁니다. P2 배치는 2차 삼각형, 경계 모서리는 `region`·`boundary` 셀 데이터가 붙은 선이고 `units`·`conventions` FieldData가 붙습니다. 또는 `nodes`, `triangles`, `domain` CSV 표로 씁니다(수는 Python `repr`이라 NaN, inf, -0.0도 그대로 읽힘; 머리글 `name [unit]`). 실행의 배열은 그 프로세스가 최대 256 MB의 비압축 npz로 남기고, 디스크 여유가 그 두 배보다 적으면 거절하며, 무엇이든 쓰기 전에 기록의 `result_sha256`과 대조합니다. 사라진 서버의 오래된 스냅숏 디렉터리는 시작할 때 지웁니다. 각 어댑터는 `EXPORT` 표로 배열을 밝히고, 요약의 장 위치와 시간 축이 그것을 검사합니다.
